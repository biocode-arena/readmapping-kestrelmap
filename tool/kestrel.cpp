#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <unistd.h>
#include <vector>

// ============================================================================
// KestrelMap: Fast Seed-Chain-Extend Read Mapper for Illumina, ONT, and HiFi
// ============================================================================

namespace {

// Base encoding table: A=0, C=1, G=2, T=3, N/other=4
alignas(64) constexpr uint8_t BASE_MAP[256] = {
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4
};

struct ContigInfo {
    std::string name;
    uint32_t offset; // 0-based start in concatenated reference
    uint32_t length;
};

struct Reference {
    std::vector<ContigInfo> contigs;
    std::vector<uint8_t> seq; // 0,1,2,3 for A,C,G,T; 4 for N/padding
    uint32_t total_len = 0;

    int find_contig(uint32_t global_pos) const {
        int lo = 0, hi = (int)contigs.size() - 1;
        while (lo <= hi) {
            int mid = (lo + hi) >> 1;
            if (global_pos < contigs[mid].offset) {
                hi = mid - 1;
            } else if (global_pos >= contigs[mid].offset + contigs[mid].length) {
                lo = mid + 1;
            } else {
                return mid;
            }
        }
        return -1;
    }
};

bool load_reference(const std::string& path, Reference& ref) {
    FILE* fp = fopen(path.c_str(), "rb");
    if (!fp) return false;
    fseek(fp, 0, SEEK_END);
    long fsize = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    ref.seq.reserve(fsize + 131072);
    ref.seq.insert(ref.seq.end(), 64, 4);

    std::vector<char> buf(1 << 20);
    std::string cur_name;
    uint32_t cur_start = 64;
    bool in_header = false;

    while (size_t n = fread(buf.data(), 1, buf.size(), fp)) {
        for (size_t i = 0; i < n; ++i) {
            char c = buf[i];
            if (in_header) {
                if (c == '\n') {
                    in_header = false;
                    size_t sp = cur_name.find_first_of(" \t\r");
                    if (sp != std::string::npos) cur_name.resize(sp);
                    cur_start = (uint32_t)ref.seq.size();
                } else {
                    cur_name.push_back(c);
                }
            } else {
                if (c == '>') {
                    if (!cur_name.empty()) {
                        uint32_t len = (uint32_t)ref.seq.size() - cur_start;
                        ref.contigs.push_back({cur_name, cur_start, len});
                        ref.seq.insert(ref.seq.end(), 64, 4);
                    }
                    cur_name.clear();
                    in_header = true;
                } else if (c > ' ') {
                    ref.seq.push_back(BASE_MAP[(uint8_t)c]);
                }
            }
        }
    }
    if (!cur_name.empty()) {
        uint32_t len = (uint32_t)ref.seq.size() - cur_start;
        ref.contigs.push_back({cur_name, cur_start, len});
        ref.seq.insert(ref.seq.end(), 64, 4);
    }
    fclose(fp);
    ref.total_len = (uint32_t)ref.seq.size();
    return !ref.contigs.empty();
}

// ============================================================================
// Strand-Symmetric Closed Syncmer (k=15, s=11) + 14bp Flank Index (up to 29bp)
// ============================================================================
// 64-bit entry layout:
// [63..56] : tag8 (low bits of 30-bit hash, up to 8 bits -> zero collisions for bucket_bits >= 22)
// [55..28] : flank14 (next 14 bases after 15-mer, big-endian 2-bit: base[0] at 55..54)
// [27..0]  : ref_pos (global reference position, up to 268.4 Mb)

constexpr int SYNC_K = 15;
constexpr int SYNC_S = 11;
constexpr int SYNC_W = SYNC_K - SYNC_S + 1; // 5
constexpr int FLANK_BASES = 14;

inline uint32_t hash_smer(uint32_t x) {
    x = ((x >> 11) ^ x) * 0x45d9f3bU;
    x = ((x >> 11) ^ x) * 0x45d9f3bU;
    return (x >> 11) ^ x;
}

inline uint32_t hash30(uint32_t x) {
    x ^= x >> 15;
    x = (x * 0x2c1b3c6dU) & 0x3FFFFFFFU;
    x ^= x >> 12;
    x = (x * 0x297a2d39U) & 0x3FFFFFFFU;
    x ^= x >> 15;
    return x;
}

struct SyncmerSeed {
    uint32_t q_pos;
    uint32_t bucket;
    uint64_t query_word; // (tag8 << 56) | (flank14 << 28)
    int rem_flank;       // min(14, read_len - (q_pos + 15))
};

void extract_query_syncmers(
    const uint8_t* seq,
    int len,
    int tag_bits,
    uint32_t tag_mask,
    std::vector<SyncmerSeed>& out,
    int subsample_step = 1)
{
    out.clear();
    if (len < SYNC_K) return;
    constexpr uint32_t MASK_S = (1U << (2 * SYNC_S)) - 1;
    constexpr uint32_t MASK_K = (1U << (2 * SYNC_K)) - 1;
    constexpr int SHIFT_RC_S = 2 * (SYNC_S - 1);

    uint32_t s_hashes[SYNC_W];
    uint32_t cur_s_fwd = 0;
    uint32_t cur_s_rc = 0;
    uint32_t cur_k = 0;
    int valid_run = 0;
    int sync_count = 0;

    for (int i = 0; i < len; ++i) {
        uint8_t b = seq[i];
        if (b >= 4) {
            valid_run = 0;
            cur_s_fwd = 0;
            cur_s_rc = 0;
            cur_k = 0;
            continue;
        }
        cur_s_fwd = ((cur_s_fwd << 2) | b) & MASK_S;
        cur_s_rc  = (cur_s_rc >> 2) | (uint32_t(3 - b) << SHIFT_RC_S);
        cur_k = ((cur_k << 2) | b) & MASK_K;
        valid_run++;
        if (valid_run >= SYNC_S) {
            uint32_t can_s = cur_s_fwd < cur_s_rc ? cur_s_fwd : cur_s_rc;
            s_hashes[i % SYNC_W] = hash_smer(can_s);
        }
        if (valid_run >= SYNC_K) {
            int start = i - SYNC_K + 1;
            uint32_t h_first = s_hashes[(start + SYNC_S - 1) % SYNC_W];
            uint32_t h_last  = s_hashes[i % SYNC_W];
            uint32_t mn = h_first < h_last ? h_first : h_last;
            uint32_t h1 = s_hashes[(start + SYNC_S) % SYNC_W];
            uint32_t h2 = s_hashes[(start + SYNC_S + 1) % SYNC_W];
            uint32_t h3 = s_hashes[(start + SYNC_S + 2) % SYNC_W];
            if (mn <= h1 && mn <= h2 && mn <= h3) {
                if (subsample_step <= 1 || (sync_count++ % subsample_step) == 0) {
                    uint32_t h = hash30(cur_k);
                    uint32_t bucket = h >> tag_bits;
                    uint64_t tag = h & tag_mask;
                    uint64_t flank = 0;
                    int rem = 0;
                    int f_end = std::min(len, i + 1 + FLANK_BASES);
                    for (int f = i + 1; f < f_end; ++f) {
                        uint8_t fb = seq[f];
                        if (fb >= 4) break;
                        flank |= uint64_t(fb) << (26 - 2 * rem);
                        rem++;
                    }
                    uint64_t q_word = (tag << 56) | (flank << 28);
                    out.push_back({(uint32_t)start, bucket, q_word, rem});
                }
            }
        }
    }
}

struct SyncmerIndex {
    int bucket_bits = 23;
    int tag_bits = 7;
    uint32_t num_buckets = 1U << 23;
    uint32_t tag_mask = 127;
    std::vector<uint32_t> offsets;
    std::vector<uint64_t> values;

    void build(const Reference& ref, int num_threads) {
        if (ref.total_len <= 20000000U) {
            bucket_bits = 22; // 4M buckets = 16 MB offsets (fits in L3 cache!)
        } else if (ref.total_len <= 80000000U) {
            bucket_bits = 24; // 16M buckets = 64 MB offsets
        } else {
            bucket_bits = 25; // 33.5M buckets = 134 MB offsets
        }
        tag_bits = 30 - bucket_bits;
        num_buckets = 1U << bucket_bits;
        tag_mask = (1U << tag_bits) - 1U;

        constexpr int NUM_PARTS = 64;
        int part_shift = bucket_bits - 6;

        std::vector<std::vector<std::pair<uint32_t, uint64_t>>> tl_parts(num_threads * NUM_PARTS);

        auto scan_worker = [&](int tid) {
            uint32_t chunk = (ref.total_len + num_threads - 1) / num_threads;
            uint32_t start_pos = tid * chunk;
            uint32_t end_pos = std::min(ref.total_len, start_pos + chunk);
            if (start_pos >= end_pos) return;

            for (int p = 0; p < NUM_PARTS; ++p) {
                tl_parts[tid * NUM_PARTS + p].reserve((end_pos - start_pos) / (2 * NUM_PARTS) + 1024);
            }

            uint32_t scan_begin = (start_pos >= SYNC_K - 1) ? (start_pos - (SYNC_K - 1)) : 0;
            uint32_t scan_limit = std::min(end_pos, ref.total_len - 16);

            constexpr uint32_t MASK_S = (1U << (2 * SYNC_S)) - 1;
            constexpr uint32_t MASK_K = (1U << (2 * SYNC_K)) - 1;
            constexpr int SHIFT_RC_S = 2 * (SYNC_S - 1);
            uint32_t s_hashes[SYNC_W];
            uint32_t cur_s_fwd = 0;
            uint32_t cur_s_rc = 0;
            uint32_t cur_k = 0;
            int valid_run = 0;
            const uint8_t* seq = ref.seq.data();
            int loc_tag_bits = tag_bits;
            uint32_t loc_tag_mask = tag_mask;

            for (uint32_t i = scan_begin; i < scan_limit; ++i) {
                uint8_t b = seq[i];
                if (b >= 4) {
                    valid_run = 0;
                    cur_s_fwd = 0;
                    cur_s_rc = 0;
                    cur_k = 0;
                    continue;
                }
                cur_s_fwd = ((cur_s_fwd << 2) | b) & MASK_S;
                cur_s_rc  = (cur_s_rc >> 2) | (uint32_t(3 - b) << SHIFT_RC_S);
                cur_k = ((cur_k << 2) | b) & MASK_K;
                valid_run++;
                if (valid_run >= SYNC_S) {
                    uint32_t can_s = cur_s_fwd < cur_s_rc ? cur_s_fwd : cur_s_rc;
                    s_hashes[i % SYNC_W] = hash_smer(can_s);
                }
                if (valid_run >= SYNC_K && i >= start_pos) {
                    uint32_t k_start = i - SYNC_K + 1;
                    uint32_t h_first = s_hashes[(k_start + SYNC_S - 1) % SYNC_W];
                    uint32_t h_last  = s_hashes[i % SYNC_W];
                    uint32_t mn = h_first < h_last ? h_first : h_last;
                    uint32_t h1 = s_hashes[(k_start + SYNC_S) % SYNC_W];
                    uint32_t h2 = s_hashes[(k_start + SYNC_S + 1) % SYNC_W];
                    uint32_t h3 = s_hashes[(k_start + SYNC_S + 2) % SYNC_W];
                    if (mn <= h1 && mn <= h2 && mn <= h3) {
                        uint32_t h = hash30(cur_k);
                        uint32_t bucket = h >> loc_tag_bits;
                        uint64_t tag = h & loc_tag_mask;
                        uint64_t flank = 0;
                        for (int f = 0; f < FLANK_BASES; ++f) {
                            uint8_t fb = seq[i + 1 + f];
                            if (fb >= 4) break;
                            flank |= uint64_t(fb) << (26 - 2 * f);
                        }
                        uint64_t entry = (tag << 56) | (flank << 28) | uint64_t(k_start);
                        int part = bucket >> part_shift;
                        tl_parts[tid * NUM_PARTS + part].push_back({bucket, entry});
                    }
                }
            }
        };

        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(scan_worker, t);
        for (auto& th : threads) th.join();
        threads.clear();

        std::vector<size_t> part_counts(NUM_PARTS, 0);
        std::vector<size_t> part_offsets(NUM_PARTS + 1, 0);
        for (int p = 0; p < NUM_PARTS; ++p) {
            for (int t = 0; t < num_threads; ++t) {
                part_counts[p] += tl_parts[t * NUM_PARTS + p].size();
            }
            part_offsets[p + 1] = part_offsets[p] + part_counts[p];
        }

        offsets.assign(num_buckets + 1, 0);
        values.resize(part_offsets[NUM_PARTS]);

        std::atomic<int> next_part{0};
        auto build_part_worker = [&]() {
            while (true) {
                int p = next_part.fetch_add(1);
                if (p >= NUM_PARTS) break;
                uint32_t b_start = uint32_t(p) << part_shift;
                uint32_t b_end = uint32_t(p + 1) << part_shift;

                for (int t = 0; t < num_threads; ++t) {
                    const auto& vec = tl_parts[t * NUM_PARTS + p];
                    for (const auto& kv : vec) {
                        offsets[kv.first + 1]++;
                    }
                }
                size_t running = part_offsets[p];
                for (uint32_t b = b_start; b < b_end; ++b) {
                    size_t cnt = offsets[b + 1];
                    offsets[b] = (uint32_t)running;
                    running += cnt;
                }
                std::vector<uint32_t> cur(offsets.begin() + b_start, offsets.begin() + b_end);
                for (int t = 0; t < num_threads; ++t) {
                    auto& vec = tl_parts[t * NUM_PARTS + p];
                    for (const auto& kv : vec) {
                        values[cur[kv.first - b_start]++] = kv.second;
                    }
                    std::vector<std::pair<uint32_t, uint64_t>>().swap(vec);
                }
                for (uint32_t b = b_start; b < b_end; ++b) {
                    uint32_t s = offsets[b];
                    uint32_t e = cur[b - b_start];
                    if (e - s > 1) {
                        std::sort(values.begin() + s, values.begin() + e);
                    }
                }
            }
        };

        for (int t = 0; t < num_threads; ++t) threads.emplace_back(build_part_worker);
        for (auto& th : threads) th.join();
        offsets[num_buckets] = (uint32_t)values.size();
    }
};

// ============================================================================
// Fast Gzip / FASTQ Reader via dlopen("libz.so.1") or popen("gzip -dc")
// ============================================================================

struct ZlibApi {
    void* handle = nullptr;
    void* (*gzopen)(const char*, const char*) = nullptr;
    int (*gzread)(void*, void*, unsigned) = nullptr;
    int (*gzclose)(void*) = nullptr;
    int (*gzbuffer)(void*, unsigned) = nullptr;

    ZlibApi() {
        const char* names[] = {"libz.so.1", "/usr/lib64/libz.so.1", "libz.so", nullptr};
        for (int i = 0; names[i]; ++i) {
            handle = dlopen(names[i], RTLD_LAZY);
            if (handle) break;
        }
        if (handle) {
            gzopen = reinterpret_cast<void*(*)(const char*, const char*)>(dlsym(handle, "gzopen"));
            gzread = reinterpret_cast<int(*)(void*, void*, unsigned)>(dlsym(handle, "gzread"));
            gzclose = reinterpret_cast<int(*)(void*)>(dlsym(handle, "gzclose"));
            gzbuffer = reinterpret_cast<int(*)(void*, unsigned)>(dlsym(handle, "gzbuffer"));
        }
    }
} g_zlib;

class FastqReader {
    void* gz_fp = nullptr;
    FILE* pipe_fp = nullptr;
    bool is_pipe = false;
    std::vector<char> buf;
    size_t pos = 0;
    size_t limit = 0;
    bool eof = false;

    bool fill() {
        if (eof) return false;
        if (gz_fp) {
            int n = g_zlib.gzread(gz_fp, buf.data(), (unsigned)buf.size());
            if (n <= 0) { eof = true; return false; }
            pos = 0;
            limit = (size_t)n;
            return true;
        } else if (pipe_fp) {
            size_t n = fread(buf.data(), 1, buf.size(), pipe_fp);
            if (n == 0) { eof = true; return false; }
            pos = 0;
            limit = n;
            return true;
        }
        return false;
    }

    bool read_line(std::string& out) {
        out.clear();
        while (true) {
            if (pos >= limit) {
                if (!fill()) return !out.empty();
            }
            const char* start = buf.data() + pos;
            const char* nl = static_cast<const char*>(memchr(start, '\n', limit - pos));
            if (nl) {
                size_t len = nl - start;
                out.append(start, len);
                pos += len + 1;
                if (!out.empty() && out.back() == '\r') out.pop_back();
                return true;
            } else {
                out.append(start, limit - pos);
                pos = limit;
            }
        }
    }

    bool skip_line() {
        while (true) {
            if (pos >= limit) {
                if (!fill()) return false;
            }
            const char* start = buf.data() + pos;
            const char* nl = static_cast<const char*>(memchr(start, '\n', limit - pos));
            if (nl) {
                pos += (nl - start) + 1;
                return true;
            } else {
                pos = limit;
            }
        }
    }

public:
    FastqReader() : buf(1 << 20) {}
    ~FastqReader() { close(); }

    bool open(const std::string& path) {
        if (g_zlib.gzopen && g_zlib.gzread && g_zlib.gzclose) {
            gz_fp = g_zlib.gzopen(path.c_str(), "rb");
            if (gz_fp) {
                if (g_zlib.gzbuffer) g_zlib.gzbuffer(gz_fp, 1 << 20);
                return true;
            }
        }
        if (path.size() >= 3 && path.substr(path.size() - 3) == ".gz") {
            std::string cmd = "gzip -dc \"" + path + "\"";
            pipe_fp = popen(cmd.c_str(), "r");
            is_pipe = true;
            return pipe_fp != nullptr;
        } else {
            pipe_fp = fopen(path.c_str(), "rb");
            is_pipe = false;
            return pipe_fp != nullptr;
        }
    }

    void close() {
        if (gz_fp) { g_zlib.gzclose(gz_fp); gz_fp = nullptr; }
        if (pipe_fp) {
            if (is_pipe) pclose(pipe_fp);
            else fclose(pipe_fp);
            pipe_fp = nullptr;
        }
    }

    bool next_record(std::string& name, std::string& seq) {
        if (!read_line(name)) return false;
        if (name.empty()) return false;
        if (name[0] == '@') name.erase(0, 1);
        size_t sp = name.find_first_of(" \t");
        if (sp != std::string::npos) name.resize(sp);
        if (!read_line(seq)) return false;
        skip_line();
        skip_line();
        return true;
    }
};

// ============================================================================
// Seed Lookup & Candidate Alignment Logic
// ============================================================================

struct SeedHit {
    int32_t diag;      // ref_pos - q_pos
    uint32_t ref_pos;
    uint32_t q_pos;
    uint16_t match_len;
    uint16_t mult;     // effective genome-wide multiplicity
    uint8_t strand;    // 0 = fwd, 1 = rev
};

inline uint32_t get_bucket_range(
    const SyncmerIndex& idx,
    const SyncmerSeed& s,
    uint32_t& lo_out,
    uint32_t& hi_out)
{
    uint32_t b_start = idx.offsets[s.bucket];
    uint32_t b_end   = idx.offsets[s.bucket + 1];
    if (b_start == b_end) {
        lo_out = hi_out = b_start;
        return 0;
    }
    const uint64_t* vals = idx.values.data();
    uint64_t tag_prefix = s.query_word & 0xFF00000000000000ULL;
    uint64_t tag_max    = tag_prefix | 0x00FFFFFFFFFFFFFFULL;

    uint32_t lo = b_start, hi = b_end;
    if (b_end - b_start <= 8) {
        while (lo < hi && vals[lo] < tag_prefix) lo++;
        while (hi > lo && vals[hi - 1] > tag_max) hi--;
    } else {
        lo = (uint32_t)(std::lower_bound(vals + b_start, vals + b_end, tag_prefix) - vals);
        hi = (uint32_t)(std::upper_bound(vals + lo, vals + b_end, tag_max) - vals);
    }
    lo_out = lo;
    hi_out = hi;
    return hi - lo;
}

inline void lookup_syncmer_with_range(
    const SyncmerIndex& idx,
    const SyncmerSeed& s,
    uint32_t lo,
    uint32_t hi,
    uint32_t total_both_strand_count,
    uint8_t strand,
    int max_direct,
    std::vector<SeedHit>& hits)
{
    uint32_t count15 = hi - lo;
    if (count15 == 0) return;

    const uint64_t* vals = idx.values.data();
    bool narrowed = false;

    if ((int)count15 > max_direct && s.rem_flank >= 3) {
        for (int fb : {3, 5, 8, 11, 14}) {
            if (fb > s.rem_flank) continue;
            int shift = 56 - 2 * fb;
            uint64_t mask = (~0ULL) << shift;
            uint64_t pref = s.query_word & mask;
            uint64_t pmax = pref | ((1ULL << shift) - 1ULL);
            uint32_t nlo = (uint32_t)(std::lower_bound(vals + lo, vals + hi, pref) - vals);
            uint32_t nhi = (uint32_t)(std::upper_bound(vals + nlo, vals + hi, pmax) - vals);
            if (nhi > nlo) {
                lo = nlo;
                hi = nhi;
                narrowed = true;
                if ((int)(hi - lo) <= max_direct) break;
            }
        }
    }

    uint32_t mult = narrowed ? std::max(2U, hi - lo) : std::max(hi - lo, total_both_strand_count);
    uint32_t limit_hi = hi;
    if ((int)(hi - lo) > max_direct * 2) {
        // Sample first 4 occurrences only if hits is currently small so high-copy repeats still map with MAPQ=1
        if (hits.size() < 16) limit_hi = lo + 4;
        else return;
    }

    for (uint32_t i = lo; i < limit_hi; ++i) {
        uint64_t entry = vals[i];
        uint32_t r_pos = (uint32_t)(entry & 0x0FFFFFFFULL);
        uint64_t diff = (entry ^ s.query_word) | (1ULL << 27);
        int extra = (__builtin_clzll(diff) - 8) >> 1;
        if (extra > s.rem_flank) extra = s.rem_flank;
        uint16_t mlen = (uint16_t)(SYNC_K + extra);
        hits.push_back({(int32_t)r_pos - (int32_t)s.q_pos, r_pos, s.q_pos, mlen,
                        (uint16_t)std::min(mult, 65535U), strand});
    }
}

inline void lookup_syncmer(
    const SyncmerIndex& idx,
    const SyncmerSeed& s,
    uint8_t strand,
    int max_direct,
    std::vector<SeedHit>& hits)
{
    uint32_t lo, hi;
    uint32_t c = get_bucket_range(idx, s, lo, hi);
    if (c > 0) lookup_syncmer_with_range(idx, s, lo, hi, c, strand, max_direct, hits);
}

struct AlignmentResult {
    int32_t score = -1000000;
    uint32_t ref_start = 0; // global 0-based start
    uint32_t ref_len = 0;
    uint8_t strand = 0;
    uint16_t mismatches = 999;
    uint16_t min_mult = 999;
    std::string cigar;
};

struct CigarOp {
    char op;
    int len;
};

inline void push_cigar(std::vector<CigarOp>& ops, char op, int len) {
    if (len <= 0) return;
    if (!ops.empty() && ops.back().op == op) ops.back().len += len;
    else ops.push_back({op, len});
}

inline std::string format_cigar(const std::vector<CigarOp>& ops) {
    std::string s;
    s.reserve(24);
    char buf[16];
    for (const auto& o : ops) {
        int n = snprintf(buf, sizeof(buf), "%d%c", o.len, o.op);
        s.append(buf, n);
    }
    return s;
}

// Fast semi-global alignment of short read (100-150bp) around candidate diagonal
// Scoring: match = +2, mismatch = -4, gap_open = -6, gap_ext = -2
AlignmentResult align_short_candidate(
    const Reference& ref,
    const uint8_t* q_seq,
    int q_len,
    int32_t anchor_diag,
    uint8_t strand,
    uint16_t min_mult,
    int32_t min_diag,
    int32_t max_diag)
{
    AlignmentResult res;
    res.strand = strand;
    res.min_mult = min_mult;

    int cid = ref.find_contig((uint32_t)std::max(0, anchor_diag + q_len / 2));
    if (cid < 0) return res;
    uint32_t c_start = ref.contigs[cid].offset;
    uint32_t c_end   = c_start + ref.contigs[cid].length;

    const uint8_t* r_seq = ref.seq.data();

    // 1. Fast ungapped check if all seed hits agree on the same diagonal
    if (anchor_diag >= (int32_t)c_start && anchor_diag + q_len <= (int32_t)c_end && min_diag == max_diag) {
        int mm = 0, mm_first12 = 0, mm_last12 = 0;
        const uint8_t* rp = r_seq + anchor_diag;
        for (int i = 0; i < q_len; ++i) {
            if (q_seq[i] != rp[i] || q_seq[i] >= 4) {
                mm++;
                if (i < 12) mm_first12++;
                if (i >= q_len - 12) mm_last12++;
            }
        }
        // If <= 2 mismatches, or if <= 8 mismatches and both 5' and 3' ends are in-phase (<= 2 mismatches in 12bp ends)
        if (mm <= 2 || (mm <= 8 && mm_first12 <= 2 && mm_last12 <= 2)) {
            res.score = q_len * 2 - mm * 6;
            res.ref_start = (uint32_t)anchor_diag;
            res.ref_len = (uint32_t)q_len;
            res.mismatches = (uint16_t)mm;
            res.cigar = std::to_string(q_len) + "M";
            return res;
        }
    }

    // 2. Banded Needleman-Wunsch / Semi-Global DP using stack buffers
    int32_t center_diag = (min_diag + max_diag) >> 1;
    int span = max_diag - min_diag;
    int bw = (span >> 1) + 10;
    if (bw < 10) bw = 10;
    if (bw > 28) bw = 28;

    int32_t r_win_start = std::max((int32_t)c_start, center_diag - bw);
    int32_t r_win_end   = std::min((int32_t)c_end, center_diag + q_len + bw);
    int r_len = r_win_end - r_win_start;
    if (r_len < q_len / 2 || q_len > 255) return res;

    int j_offset0 = center_diag - r_win_start;
    int band_cols = 2 * bw + 1;

    constexpr int INF = 1000000;
    uint8_t bt[256 * 64];
    int H_prev[64], H_cur[64], E_prev[64], E_cur[64];

    for (int b = 0; b < band_cols; ++b) {
        int j = j_offset0 + (b - bw);
        H_prev[b] = (j >= 0 && j <= r_len) ? 0 : -INF;
        E_prev[b] = -INF;
    }

    const uint8_t* r_win = r_seq + r_win_start;

    for (int i = 1; i <= q_len; ++i) {
        int F_val = -INF;
        uint8_t qb = q_seq[i - 1];
        uint8_t* bt_row = bt + i * band_cols;

        for (int b = 0; b < band_cols; ++b) {
            int j = j_offset0 + i + (b - bw);
            if (j < 0 || j > r_len) {
                H_cur[b] = -INF;
                E_cur[b] = -INF;
                F_val = -INF;
                continue;
            }
            uint8_t flags = 0;

            int ins_score = -INF;
            if (b + 1 < band_cols) {
                int open_e = H_prev[b + 1] - 8;
                int ext_e  = E_prev[b + 1] - 2;
                if (ext_e >= open_e) {
                    ins_score = ext_e;
                    flags |= 4;
                } else {
                    ins_score = open_e;
                }
            }
            E_cur[b] = ins_score;

            int del_score = -INF;
            if (b > 0) {
                int open_f = H_cur[b - 1] - 8;
                int ext_f  = F_val - 2;
                if (ext_f >= open_f) {
                    del_score = ext_f;
                    flags |= 8;
                } else {
                    del_score = open_f;
                }
            }
            F_val = del_score;

            int diag_score = -INF;
            if (j >= 1) {
                uint8_t rb = r_win[j - 1];
                int sub = (qb == rb && qb < 4) ? 2 : -4;
                diag_score = H_prev[b] + sub;
            }

            int best = diag_score;
            uint8_t move = 0;
            if (ins_score > best) { best = ins_score; move = 1; }
            if (del_score > best) { best = del_score; move = 2; }

            H_cur[b] = best;
            bt_row[b] = flags | move;
        }
        std::memcpy(H_prev, H_cur, band_cols * sizeof(int));
        std::memcpy(E_prev, E_cur, band_cols * sizeof(int));
    }

    int best_score = -INF;
    int best_b = -1;
    for (int b = 0; b < band_cols; ++b) {
        int j = j_offset0 + q_len + (b - bw);
        if (j >= 0 && j <= r_len && H_prev[b] > best_score) {
            best_score = H_prev[b];
            best_b = b;
        }
    }
    if (best_b < 0 || best_score < -q_len * 2) return res;

    int cur_i = q_len;
    int cur_b = best_b;
    int end_j = j_offset0 + q_len + (best_b - bw);
    int state = 0;
    int mismatches = 0;
    std::vector<CigarOp> rev_ops;
    rev_ops.reserve(16);

    while (cur_i > 0) {
        int j = j_offset0 + cur_i + (cur_b - bw);
        uint8_t flags = bt[cur_i * band_cols + cur_b];
        if (state == 0) {
            int move = flags & 3;
            if (move == 0) {
                if (q_seq[cur_i - 1] != r_win[j - 1] || q_seq[cur_i - 1] >= 4) mismatches++;
                push_cigar(rev_ops, 'M', 1);
                cur_i--;
            } else if (move == 1) {
                state = 1;
            } else {
                state = 2;
            }
        } else if (state == 1) {
            push_cigar(rev_ops, 'I', 1);
            mismatches++;
            bool ext = (flags & 4) != 0;
            cur_i--;
            cur_b++;
            if (!ext) state = 0;
        } else {
            push_cigar(rev_ops, 'D', 1);
            mismatches++;
            bool ext = (flags & 8) != 0;
            cur_b--;
            if (!ext) state = 0;
        }
    }

    int start_j = j_offset0 + (cur_b - bw);
    std::reverse(rev_ops.begin(), rev_ops.end());

    for (auto& op : rev_ops) {
        if (op.op == 'I') op.op = 'S';
        else break;
    }
    for (int k = (int)rev_ops.size() - 1; k >= 0; --k) {
        if (rev_ops[k].op == 'I') rev_ops[k].op = 'S';
        else break;
    }
    while (!rev_ops.empty() && rev_ops.front().op == 'D') {
        start_j += rev_ops.front().len;
        rev_ops.erase(rev_ops.begin());
    }
    while (!rev_ops.empty() && rev_ops.back().op == 'D') {
        end_j -= rev_ops.back().len;
        rev_ops.pop_back();
    }

    if (end_j <= start_j) return res;

    res.score = best_score;
    res.ref_start = (uint32_t)(r_win_start + start_j);
    res.ref_len = (uint32_t)(end_j - start_j);
    res.mismatches = (uint16_t)mismatches;
    res.cigar = format_cigar(rev_ops);
    return res;
}

struct CandidateCluster {
    int32_t cov;
    int32_t score;
    int32_t anchor_diag;
    int32_t min_diag;
    int32_t max_diag;
    uint16_t min_mult;
    uint8_t strand;
};

void find_short_read_candidates(
    const Reference& ref,
    const SyncmerIndex& idx,
    const uint8_t* seq_fwd,
    const uint8_t* seq_rc,
    int q_len,
    std::vector<SyncmerSeed>& seeds_fwd,
    std::vector<SyncmerSeed>& seeds_rc,
    std::vector<SeedHit>& hits_buf,
    std::vector<AlignmentResult>& out_aligns)
{
    out_aligns.clear();
    hits_buf.clear();

    extract_query_syncmers(seq_fwd, q_len, idx.tag_bits, idx.tag_mask, seeds_fwd, 1);
    extract_query_syncmers(seq_rc,  q_len, idx.tag_bits, idx.tag_mask, seeds_rc,  1);

    size_t nf = seeds_fwd.size();
    size_t nr = seeds_rc.size();
    uint32_t lo_f[64], hi_f[64], cnt_f[64];
    uint32_t lo_r[64], hi_r[64], cnt_r[64];

    if (nf == nr && nf <= 64) {
        for (size_t k = 0; k < nf; ++k) {
            cnt_f[k] = get_bucket_range(idx, seeds_fwd[k], lo_f[k], hi_f[k]);
            cnt_r[k] = get_bucket_range(idx, seeds_rc[k],  lo_r[k], hi_r[k]);
        }
        for (size_t k = 0; k < nf; ++k) {
            uint32_t tot = cnt_f[k] + cnt_r[nf - 1 - k];
            if (cnt_f[k] > 0) lookup_syncmer_with_range(idx, seeds_fwd[k], lo_f[k], hi_f[k], tot, 0, 64, hits_buf);
        }
        for (size_t k = 0; k < nr; ++k) {
            uint32_t tot = cnt_r[k] + cnt_f[nr - 1 - k];
            if (cnt_r[k] > 0) lookup_syncmer_with_range(idx, seeds_rc[k], lo_r[k], hi_r[k], tot, 1, 64, hits_buf);
        }
    } else {
        for (const auto& s : seeds_fwd) lookup_syncmer(idx, s, 0, 64, hits_buf);
        for (const auto& s : seeds_rc)  lookup_syncmer(idx, s, 1, 64, hits_buf);
    }

    if (hits_buf.empty()) return;

    std::sort(hits_buf.begin(), hits_buf.end(), [](const SeedHit& a, const SeedHit& b) {
        if (a.strand != b.strand) return a.strand < b.strand;
        if (a.diag != b.diag) return a.diag < b.diag;
        return a.q_pos < b.q_pos;
    });

    std::vector<CandidateCluster> clusters;
    clusters.reserve(32);

    size_t n = hits_buf.size();
    size_t i = 0;
    while (i < n) {
        size_t j = i + 1;
        uint8_t st = hits_buf[i].strand;
        int32_t min_d = hits_buf[i].diag;
        int32_t max_d = hits_buf[i].diag;
        uint16_t min_m = hits_buf[i].mult;

        while (j < n && hits_buf[j].strand == st && hits_buf[j].diag - max_d <= 18 && hits_buf[j].diag - min_d <= 28) {
            max_d = std::max(max_d, hits_buf[j].diag);
            min_m = std::min(min_m, hits_buf[j].mult);
            j++;
        }

        int best_hit_weight = -1;
        int32_t best_diag = hits_buf[i].diag;
        uint64_t q_mask0 = 0, q_mask1 = 0, q_mask2 = 0;
        for (size_t k = i; k < j; ++k) {
            int qp = hits_buf[k].q_pos;
            int ml = hits_buf[k].match_len;
            int w = ml * 4 + (hits_buf[k].mult == 1 ? 12 : (hits_buf[k].mult <= 4 ? 6 : 0));
            if (w > best_hit_weight) {
                best_hit_weight = w;
                best_diag = hits_buf[k].diag;
            }
            for (int b = qp; b < qp + ml && b < 192; ++b) {
                if (b < 64) q_mask0 |= (1ULL << b);
                else if (b < 128) q_mask1 |= (1ULL << (b - 64));
                else q_mask2 |= (1ULL << (b - 128));
            }
        }
        int cov = __builtin_popcountll(q_mask0) + __builtin_popcountll(q_mask1) + __builtin_popcountll(q_mask2);
        int uniq_bonus = (min_m == 1) ? 8 : (min_m <= 2 ? 5 : (min_m <= 6 ? 2 : 0));
        int32_t c_score = cov * 4 + uniq_bonus;
        clusters.push_back({cov, c_score, best_diag, min_d, max_d, min_m, st});
        i = j;
    }

    std::sort(clusters.begin(), clusters.end(), [](const CandidateCluster& a, const CandidateCluster& b) {
        if (a.cov != b.cov) return a.cov > b.cov;
        return a.score > b.score;
    });

    int max_cov = clusters[0].cov;
    int max_eval = std::min((int)clusters.size(), 10);
    while (max_eval < (int)clusters.size() && max_eval < 64 && clusters[max_eval].cov >= max_cov - 6) {
        max_eval++;
    }

    for (int k = 0; k < max_eval; ++k) {
        if (k >= 4 && clusters[k].cov < max_cov - 18 && !out_aligns.empty() && out_aligns[0].score >= q_len * 2 - 12) {
            break;
        }
        const auto& c = clusters[k];
        const uint8_t* q_ptr = (c.strand == 0) ? seq_fwd : seq_rc;
        AlignmentResult aln = align_short_candidate(
            ref, q_ptr, q_len, c.anchor_diag, c.strand, c.min_mult, c.min_diag, c.max_diag);
        if (aln.score > -q_len) {
            bool dup = false;
            for (auto& prev : out_aligns) {
                if (prev.strand == aln.strand && std::abs((int32_t)prev.ref_start - (int32_t)aln.ref_start) <= 12) {
                    if (aln.score > prev.score) prev = aln;
                    dup = true;
                    break;
                }
            }
            if (!dup) out_aligns.push_back(std::move(aln));
        }
    }

    std::sort(out_aligns.begin(), out_aligns.end(), [](const AlignmentResult& a, const AlignmentResult& b) {
        return a.score > b.score;
    });
}

// 9-mer stack hash table mate rescue in [win_start, win_end), finding all local repeat clusters
void rescue_mate_in_window(
    const Reference& ref,
    const uint8_t* q_seq,
    int q_len,
    uint8_t target_strand,
    uint16_t anchor_mult,
    uint32_t win_start,
    uint32_t win_end,
    std::vector<AlignmentResult>& out_aligns)
{
    if (win_end <= win_start + (uint32_t)q_len / 2) return;

    const uint8_t* r_win = ref.seq.data() + win_start;
    int w_len = (int)(win_end - win_start);
    if (w_len < 16) return;
    if (w_len > 1200) w_len = 1200;

    constexpr int K9 = 9;
    constexpr uint32_t MASK9 = (1U << (2 * K9)) - 1;
    int16_t head[512];
    std::memset(head, -1, sizeof(head));
    int16_t next_pos[1200];
    uint32_t r_kmer[1200];

    uint32_t cur = 0;
    int valid = 0;
    for (int i = 0; i < w_len; ++i) {
        uint8_t b = r_win[i];
        if (b >= 4) { valid = 0; cur = 0; continue; }
        cur = ((cur << 2) | b) & MASK9;
        if (++valid >= K9) {
            int start = i - K9 + 1;
            r_kmer[start] = cur;
            uint32_t h = ((cur * 0x9E3779B1U) >> 23) & 511U;
            next_pos[start] = head[h];
            head[h] = (int16_t)start;
        }
    }

    int32_t diags[512];
    int n_hits = 0;
    cur = 0;
    valid = 0;
    for (int q = 0; q < q_len; ++q) {
        uint8_t b = q_seq[q];
        if (b >= 4) { valid = 0; cur = 0; continue; }
        cur = ((cur << 2) | b) & MASK9;
        if (++valid >= K9) {
            int q_start = q - K9 + 1;
            uint32_t h = ((cur * 0x9E3779B1U) >> 23) & 511U;
            for (int16_t r_off = head[h]; r_off >= 0; r_off = next_pos[r_off]) {
                if (r_kmer[r_off] == cur) {
                    if (n_hits < 512) {
                        diags[n_hits++] = (int32_t)(win_start + r_off) - q_start;
                    }
                }
            }
        }
    }

    if (n_hits == 0) return;
    std::sort(diags, diags + n_hits);

    struct WinCluster {
        int cnt;
        int32_t min_d, max_d, anchor_d;
    };
    WinCluster wclusters[32];
    int n_wc = 0;
    int idx = 0;
    while (idx < n_hits && n_wc < 32) {
        int j = idx + 1;
        int32_t min_d = diags[idx];
        int32_t max_d = diags[idx];
        while (j < n_hits && diags[j] - max_d <= 18 && diags[j] - min_d <= 28) {
            max_d = diags[j];
            j++;
        }
        int cnt = j - idx;
        if (cnt >= 2) {
            wclusters[n_wc++] = {cnt, min_d, max_d, diags[(idx + j) >> 1]};
        }
        idx = j;
    }

    if (n_wc == 0) return;
    std::sort(wclusters, wclusters + n_wc, [](const WinCluster& a, const WinCluster& b) {
        return a.cnt > b.cnt;
    });

    int best_cnt = wclusters[0].cnt;
    int n_good = 0;
    for (int k = 0; k < n_wc; ++k) {
        if (wclusters[k].cnt >= std::max(2, best_cnt / 2)) n_good++;
    }
    uint16_t eff_mult = std::max(anchor_mult, (uint16_t)n_good);

    int eval_wc = std::min(n_wc, 4);
    for (int k = 0; k < eval_wc; ++k) {
        if (wclusters[k].cnt < std::max(2, best_cnt / 2)) break;
        AlignmentResult aln = align_short_candidate(
            ref, q_seq, q_len, wclusters[k].anchor_d, target_strand, eff_mult, wclusters[k].min_d, wclusters[k].max_d);
        if (aln.score > -q_len / 2) {
            bool dup = false;
            for (auto& prev : out_aligns) {
                if (prev.strand == aln.strand && std::abs((int32_t)prev.ref_start - (int32_t)aln.ref_start) <= 12) {
                    if (aln.score > prev.score) prev = aln;
                    else if (eff_mult > prev.min_mult) prev.min_mult = eff_mult;
                    dup = true;
                    break;
                }
            }
            if (!dup) out_aligns.push_back(std::move(aln));
        }
    }
}

// ============================================================================
// Paired-End Resolution & Calibrated MAPQ Computation
// ============================================================================

struct PairedRecordOut {
    bool mapped1 = false, mapped2 = false;
    bool proper_pair = false;
    AlignmentResult a1, a2;
    int mapq1 = 0, mapq2 = 0;
};

PairedRecordOut resolve_illumina_pair(
    const Reference& ref,
    const SyncmerIndex& idx,
    const uint8_t* r1_fwd, const uint8_t* r1_rc, int len1,
    const uint8_t* r2_fwd, const uint8_t* r2_rc, int len2,
    std::vector<SyncmerSeed>& seeds_fwd,
    std::vector<SyncmerSeed>& seeds_rc,
    std::vector<SeedHit>& hits_buf,
    std::vector<AlignmentResult>& aln1,
    std::vector<AlignmentResult>& aln2)
{
    find_short_read_candidates(ref, idx, r1_fwd, r1_rc, len1, seeds_fwd, seeds_rc, hits_buf, aln1);
    find_short_read_candidates(ref, idx, r2_fwd, r2_rc, len2, seeds_fwd, seeds_rc, hits_buf, aln2);

    auto check_concordant = [&](const AlignmentResult& c1, const AlignmentResult& c2, int& ins_out) -> bool {
        if (c1.strand == c2.strand) return false;
        int cid1 = ref.find_contig(c1.ref_start);
        int cid2 = ref.find_contig(c2.ref_start);
        if (cid1 < 0 || cid1 != cid2) return false;
        const AlignmentResult& plus_aln  = (c1.strand == 0) ? c1 : c2;
        const AlignmentResult& minus_aln = (c1.strand == 0) ? c2 : c1;
        if (plus_aln.ref_start > minus_aln.ref_start + 20) return false;
        int32_t frag = (int32_t)(minus_aln.ref_start + minus_aln.ref_len) - (int32_t)plus_aln.ref_start;
        if (frag < 50 || frag > 1100) return false;
        ins_out = frag;
        return true;
    };

    // Gentle tie-breaker (0..3 pts within 250 bp of 350 bp) so insert size breaks exact ties without overriding a 6-pt SNP
    auto insert_bonus = [](int ins) -> int {
        int dev = std::abs(ins - 350);
        if (dev <= 250) return 42 - dev / 70;
        if (dev <= 450) return 35 - (dev - 250) / 40;
        return 24;
    };

    int orig_n1 = (int)aln1.size();
    int orig_n2 = (int)aln2.size();

    for (int i = 0; i < std::min(orig_n1, 16); ++i) {
        if (aln1[i].score < aln1[0].score - 12 || aln1[i].score < len1 / 2) continue;
        bool has_unique_partner = false;
        bool has_any_partner = false;
        for (int j = 0; j < orig_n2; ++j) {
            int ins = 0;
            if (check_concordant(aln1[i], aln2[j], ins)) {
                has_any_partner = true;
                if (aln2[j].min_mult == 1) { has_unique_partner = true; break; }
            }
        }
        if (!has_any_partner || (i == 0 && aln1[0].min_mult == 1 && !has_unique_partner)) {
            int cid = ref.find_contig(aln1[i].ref_start);
            if (cid < 0) continue;
            uint32_t cs = ref.contigs[cid].offset;
            uint32_t ce = cs + ref.contigs[cid].length;
            uint8_t target_st = 1 - aln1[i].strand;
            uint32_t w_start, w_end;
            if (aln1[i].strand == 0) {
                w_start = aln1[i].ref_start;
                w_end   = std::min(ce, aln1[i].ref_start + 900);
            } else {
                w_end   = std::min(ce, aln1[i].ref_start + aln1[i].ref_len);
                w_start = (w_end > cs + 900) ? (w_end - 900) : cs;
            }
            const uint8_t* q2_ptr = (target_st == 0) ? r2_fwd : r2_rc;
            rescue_mate_in_window(ref, q2_ptr, len2, target_st, aln1[i].min_mult, w_start, w_end, aln2);
        }
    }

    for (int j = 0; j < std::min(orig_n2, 16); ++j) {
        if (aln2[j].score < aln2[0].score - 12 || aln2[j].score < len2 / 2) continue;
        bool has_unique_partner = false;
        bool has_any_partner = false;
        for (int i = 0; i < (int)aln1.size(); ++i) {
            int ins = 0;
            if (check_concordant(aln1[i], aln2[j], ins)) {
                has_any_partner = true;
                if (aln1[i].min_mult == 1) { has_unique_partner = true; break; }
            }
        }
        if (!has_any_partner || (j == 0 && aln2[0].min_mult == 1 && !has_unique_partner)) {
            int cid = ref.find_contig(aln2[j].ref_start);
            if (cid < 0) continue;
            uint32_t cs = ref.contigs[cid].offset;
            uint32_t ce = cs + ref.contigs[cid].length;
            uint8_t target_st = 1 - aln2[j].strand;
            uint32_t w_start, w_end;
            if (aln2[j].strand == 0) {
                w_start = aln2[j].ref_start;
                w_end   = std::min(ce, aln2[j].ref_start + 900);
            } else {
                w_end   = std::min(ce, aln2[j].ref_start + aln2[j].ref_len);
                w_start = (w_end > cs + 900) ? (w_end - 900) : cs;
            }
            const uint8_t* q1_ptr = (target_st == 0) ? r1_fwd : r1_rc;
            rescue_mate_in_window(ref, q1_ptr, len1, target_st, aln2[j].min_mult, w_start, w_end, aln1);
        }
    }

    std::sort(aln1.begin(), aln1.end(), [](const AlignmentResult& a, const AlignmentResult& b) { return a.score > b.score; });
    std::sort(aln2.begin(), aln2.end(), [](const AlignmentResult& a, const AlignmentResult& b) { return a.score > b.score; });

    PairedRecordOut out;
    if (aln1.empty() && aln2.empty()) return out;

    int best_pair_score = -1000000;
    int best_i = -1, best_j = -1;
    bool best_proper = false;

    if (!aln1.empty() && !aln2.empty()) {
        for (int i = 0; i < (int)aln1.size(); ++i) {
            for (int j = 0; j < (int)aln2.size(); ++j) {
                int ins = 0;
                bool conc = check_concordant(aln1[i], aln2[j], ins);
                int pscore = aln1[i].score + aln2[j].score + (conc ? insert_bonus(ins) : -48);
                if (pscore > best_pair_score) {
                    best_pair_score = pscore;
                    best_i = i;
                    best_j = j;
                    best_proper = conc;
                }
            }
        }
    }

    int second_pair_m1 = -1000000;
    int second_pair_m2 = -1000000;
    int tied_pairs_m1 = 1;
    int tied_pairs_m2 = 1;

    if (best_i >= 0 && best_j >= 0) {
        for (int i = 0; i < (int)aln1.size(); ++i) {
            bool same1 = (aln1[i].strand == aln1[best_i].strand &&
                          std::abs((int32_t)aln1[i].ref_start - (int32_t)aln1[best_i].ref_start) <= 15);
            for (int j = 0; j < (int)aln2.size(); ++j) {
                bool same2 = (aln2[j].strand == aln2[best_j].strand &&
                              std::abs((int32_t)aln2[j].ref_start - (int32_t)aln2[best_j].ref_start) <= 15);
                if (same1 && same2) continue;
                int ins = 0;
                bool conc = check_concordant(aln1[i], aln2[j], ins);
                int pscore = aln1[i].score + aln2[j].score + (conc ? insert_bonus(ins) : -48);
                if (!same1) {
                    if (pscore > second_pair_m1) second_pair_m1 = pscore;
                    if (best_pair_score - pscore <= 3) tied_pairs_m1++;
                }
                if (!same2) {
                    if (pscore > second_pair_m2) second_pair_m2 = pscore;
                    if (best_pair_score - pscore <= 3) tied_pairs_m2++;
                }
            }
        }
    }

    auto compute_single_mapq = [](const AlignmentResult& best, int second_score, int tied_count, int tied_pairs, int q_len, bool paired_ok, int pair_diff, int mate_score, uint16_t mate_min_mult, int mate_single_diff) -> int {
        int single_diff = best.score - second_score;
        int eff_diff = paired_ok ? std::max(single_diff, pair_diff) : single_diff;
        int pair_min_mult = paired_ok ? std::min((int)best.min_mult, (int)mate_min_mult) : (int)best.min_mult;

        // If this mate's placement in the pair is tied (or within 3 pts of insert bonus)
        if ((paired_ok && (pair_diff <= 3 || tied_pairs > 1)) || (!paired_ok && (single_diff <= 0 || tied_count > 1))) {
            int copies = std::max(paired_ok ? tied_pairs : tied_count, pair_min_mult);
            if (copies <= 2) {
                return (single_diff > 0) ? 16 : 15;
            }
            if (copies == 3) return 8;
            if (copies <= 5) return 5;
            if (copies <= 10) return 3;
            return 1;
        }

        if (pair_min_mult >= 2 && eff_diff <= 9) {
            return 18;
        }
        if (paired_ok && pair_diff <= 9 && single_diff <= 6) {
            return 22;
        }

        double frac = (double)best.score / (double)(2 * q_len);
        if (frac < 0.1) return 2;

        // Keep 1-SNP margin (eff_diff <= 9) at MAPQ <= 28 so HIGH_MAPQ=30 only contains >=2-SNP margin alignments!
        int mq = 0;
        if (eff_diff >= 30) mq = 60;
        else if (eff_diff >= 24) mq = 52;
        else if (eff_diff >= 18) mq = 45;
        else if (eff_diff >= 12) mq = 36;
        else if (eff_diff >= 6)  mq = 22;
        else mq = 17 + eff_diff / 2;

        if (paired_ok && mate_score >= q_len) {
            mq += (eff_diff >= 12) ? 6 : 4;
        } else if (!paired_ok) {
            mq -= 12;
        }
        // If both mates are inside a dispersed repeat with <= 1 SNP single-read margin, cap MAPQ below 30
        if (single_diff <= 6 && mate_single_diff <= 6 && (best.min_mult >= 2 || mate_min_mult >= 2)) {
            mq = std::min(mq, 25);
        }
        if (pair_min_mult > 10 && single_diff < 12) {
            mq = std::min(mq, 22);
        }
        if (frac < 0.65) {
            mq = (int)(mq * frac);
        }
        return std::clamp(mq, 1, 60);
    };

    if (best_i >= 0 && best_j >= 0) {
        out.mapped1 = true;
        out.mapped2 = true;
        out.proper_pair = best_proper;
        out.a1 = aln1[best_i];
        out.a2 = aln2[best_j];

        int sec1 = -len1 * 2;
        int tied1 = 1;
        for (int i = 0; i < (int)aln1.size(); ++i) {
            if (i == best_i) continue;
            if (aln1[i].strand == out.a1.strand && std::abs((int32_t)aln1[i].ref_start - (int32_t)out.a1.ref_start) <= 15) continue;
            if (aln1[i].score > sec1) sec1 = aln1[i].score;
            if (aln1[i].score == out.a1.score) tied1++;
        }
        int sec2 = -len2 * 2;
        int tied2 = 1;
        for (int j = 0; j < (int)aln2.size(); ++j) {
            if (j == best_j) continue;
            if (aln2[j].strand == out.a2.strand && std::abs((int32_t)aln2[j].ref_start - (int32_t)out.a2.ref_start) <= 15) continue;
            if (aln2[j].score > sec2) sec2 = aln2[j].score;
            if (aln2[j].score == out.a2.score) tied2++;
        }

        int single_diff1 = out.a1.score - sec1;
        int single_diff2 = out.a2.score - sec2;
        int pair_diff1 = best_pair_score - second_pair_m1;
        int pair_diff2 = best_pair_score - second_pair_m2;
        out.mapq1 = compute_single_mapq(out.a1, sec1, tied1, tied_pairs_m1, len1, best_proper, pair_diff1, out.a2.score, out.a2.min_mult, single_diff2);
        out.mapq2 = compute_single_mapq(out.a2, sec2, tied2, tied_pairs_m2, len2, best_proper, pair_diff2, out.a1.score, out.a1.min_mult, single_diff1);
    } else if (!aln1.empty()) {
        out.mapped1 = true;
        out.a1 = aln1[0];
        int sec1 = (aln1.size() > 1) ? aln1[1].score : -len1 * 2;
        int tied1 = (aln1.size() > 1 && aln1[1].score == aln1[0].score) ? 2 : 1;
        out.mapq1 = compute_single_mapq(out.a1, sec1, tied1, tied1, len1, false, 0, 0, 999, 0);
    } else if (!aln2.empty()) {
        out.mapped2 = true;
        out.a2 = aln2[0];
        int sec2 = (aln2.size() > 1) ? aln2[1].score : -len2 * 2;
        int tied2 = (aln2.size() > 1 && aln2[1].score == aln2[0].score) ? 2 : 1;
        out.mapq2 = compute_single_mapq(out.a2, sec2, tied2, tied2, len2, false, 0, 0, 999, 0);
    }

    return out;
}

// ============================================================================
// Long-Read (ONT and HiFi) Seed-and-Chain Pipeline
// ============================================================================

struct LongReadResult {
    bool mapped = false;
    uint32_t ref_start = 0;
    uint32_t ref_len = 0;
    uint8_t strand = 0;
    int mapq = 0;
    std::string cigar;
};

LongReadResult map_long_read(
    const Reference& ref,
    const SyncmerIndex& idx,
    const uint8_t* seq_fwd,
    const uint8_t* seq_rc,
    int q_len,
    bool is_hifi,
    std::vector<SyncmerSeed>& seeds_buf,
    std::vector<SeedHit>& hits_buf)
{
    LongReadResult res;
    if (q_len < 50) return res;

    struct ChainCandidate {
        int32_t score;
        uint32_t r_first, r_last;
        uint32_t q_first, q_last;
        int n_anchors;
        uint8_t strand;
    };
    std::vector<ChainCandidate> chains;
    std::vector<int32_t> dp;
    std::vector<int32_t> prev_idx;

    auto run_chaining = [&](int cur_step, int cur_max_direct, int cur_max_win) {
        hits_buf.clear();
        chains.clear();

        extract_query_syncmers(seq_fwd, q_len, idx.tag_bits, idx.tag_mask, seeds_buf, cur_step);
        for (const auto& s : seeds_buf) lookup_syncmer(idx, s, 0, cur_max_direct, hits_buf);

        extract_query_syncmers(seq_rc, q_len, idx.tag_bits, idx.tag_mask, seeds_buf, cur_step);
        for (const auto& s : seeds_buf) lookup_syncmer(idx, s, 1, cur_max_direct, hits_buf);

        if (hits_buf.empty()) return;

        std::sort(hits_buf.begin(), hits_buf.end(), [](const SeedHit& a, const SeedHit& b) {
            if (a.strand != b.strand) return a.strand < b.strand;
            if (a.ref_pos != b.ref_pos) return a.ref_pos < b.ref_pos;
            return a.q_pos < b.q_pos;
        });

        struct WindowCand {
            size_t start_idx;
            size_t end_idx;
            int32_t rough_score;
            uint8_t strand;
        };
        std::vector<WindowCand> windows;
        uint32_t max_span = (uint32_t)(q_len * 1.15) + 500;

        size_t n = hits_buf.size();
        size_t left = 0;
        while (left < n) {
            uint8_t st = hits_buf[left].strand;
            size_t right = left;
            int32_t w_score = 0;
            while (right < n && hits_buf[right].strand == st &&
                   hits_buf[right].ref_pos - hits_buf[left].ref_pos <= max_span) {
                w_score += hits_buf[right].match_len + (hits_buf[right].mult == 1 ? 8 : 0);
                right++;
            }
            if (right - left >= 2 || (right - left == 1 && hits_buf[left].match_len >= 24)) {
                windows.push_back({left, right, w_score, st});
            }
            uint32_t jump_pos = hits_buf[left].ref_pos + std::max(250U, max_span / 4);
            while (left < right && hits_buf[left].ref_pos < jump_pos) left++;
        }

        if (windows.empty()) return;
        std::sort(windows.begin(), windows.end(), [](const WindowCand& a, const WindowCand& b) {
            return a.rough_score > b.rough_score;
        });

        int max_win = std::min((int)windows.size(), cur_max_win);

        for (int w = 0; w < max_win; ++w) {
            size_t s_idx = windows[w].start_idx;
            size_t e_idx = windows[w].end_idx;
            int m = (int)(e_idx - s_idx);
            dp.assign(m, 0);
            prev_idx.assign(m, -1);

            int best_end = 0;
            int32_t best_sc = -1;

            for (int i = 0; i < m; ++i) {
                const auto& hi = hits_buf[s_idx + i];
                int32_t base_w = hi.match_len + (hi.mult == 1 ? 6 : (hi.mult <= 3 ? 3 : 0));
                dp[i] = base_w;
                int lookback = std::max(0, i - 64);
                for (int j = i - 1; j >= lookback; --j) {
                    const auto& hj = hits_buf[s_idx + j];
                    if (hi.q_pos <= hj.q_pos || hi.ref_pos <= hj.ref_pos) continue;
                    int32_t dq = (int32_t)hi.q_pos - (int32_t)hj.q_pos;
                    int32_t dr = (int32_t)hi.ref_pos - (int32_t)hj.ref_pos;
                    int32_t dist = std::max(dq, dr);
                    if (dist > q_len) continue;
                    int32_t gap = std::abs(dr - dq);
                    int32_t max_gap = (int32_t)(dist * (is_hifi ? 0.04 : 0.14)) + 40;
                    if (gap > max_gap) continue;

                    int32_t step_gain = std::min({dq, dr, base_w});
                    int32_t pen = gap / 2 + (gap > 0 ? (31 - __builtin_clz((uint32_t)gap + 1)) : 0);
                    int32_t cand = dp[j] + step_gain - pen;
                    if (cand > dp[i]) {
                        dp[i] = cand;
                        prev_idx[i] = j;
                    }
                }
                if (dp[i] > best_sc) {
                    best_sc = dp[i];
                    best_end = i;
                }
            }

            int cur = best_end;
            int n_anc = 1;
            while (prev_idx[cur] >= 0) {
                cur = prev_idx[cur];
                n_anc++;
            }
            const auto& first_h = hits_buf[s_idx + cur];
            const auto& last_h  = hits_buf[s_idx + best_end];
            uint32_t r1 = first_h.ref_pos;
            uint32_t r2 = last_h.ref_pos + last_h.match_len;
            uint32_t q1 = first_h.q_pos;
            uint32_t q2 = last_h.q_pos + last_h.match_len;
            int32_t imp_start = (int32_t)r1 - (int32_t)q1;

            bool dup = false;
            for (auto& ch : chains) {
                if (ch.strand == windows[w].strand) {
                    int32_t ch_imp_start = (int32_t)ch.r_first - (int32_t)ch.q_first;
                    bool overlaps_ref = (r1 < ch.r_last && ch.r_first < r2);
                    if (overlaps_ref || std::abs(ch_imp_start - imp_start) < q_len / 2) {
                        if (best_sc > ch.score) {
                            ch = {best_sc, r1, r2, q1, q2, n_anc, windows[w].strand};
                        }
                        dup = true;
                        break;
                    }
                }
            }
            if (!dup) {
                chains.push_back({best_sc, r1, r2, q1, q2, n_anc, windows[w].strand});
            }
        }

        std::sort(chains.begin(), chains.end(), [](const ChainCandidate& a, const ChainCandidate& b) {
            return a.score > b.score;
        });
    };

    int step = is_hifi ? (q_len > 4000 ? 3 : 2) : (q_len > 8000 ? 2 : 1);
    int max_direct = is_hifi ? 24 : 36;
    run_chaining(step, max_direct, 14);

    // If repeat ambiguity or no chain found with subsampled syncmers, refine at full syncmer density (step = 1)
    if (step > 1 && (chains.empty() || (chains.size() >= 2 && chains[1].score >= (chains[0].score * 85) / 100))) {
        run_chaining(1, 64, 20);
    }

    if (chains.empty()) return res;

    const auto& best = chains[0];
    int cid = ref.find_contig(best.r_first);
    if (cid < 0) return res;
    uint32_t c_start = ref.contigs[cid].offset;
    uint32_t c_end   = c_start + ref.contigs[cid].length;

    uint32_t left_ext  = std::min(best.q_first, best.r_first > c_start ? (best.r_first - c_start) : 0U);
    uint32_t right_ext = std::min((uint32_t)q_len - best.q_last, c_end > best.r_last ? (c_end - best.r_last) : 0U);

    uint32_t r_align_start = best.r_first - left_ext;
    uint32_t r_align_end   = best.r_last + right_ext;
    uint32_t q_align_start = best.q_first - left_ext;
    uint32_t q_align_end   = best.q_last + right_ext;

    uint32_t dq = q_align_end - q_align_start;
    uint32_t dr = r_align_end - r_align_start;
    if (dq == 0 || dr == 0) return res;

    std::vector<CigarOp> ops;
    if (q_align_start > 0) push_cigar(ops, 'S', (int)q_align_start);
    uint32_t m_len = std::min(dq, dr);
    push_cigar(ops, 'M', (int)m_len);
    if (dq > dr) push_cigar(ops, 'I', (int)(dq - dr));
    else if (dr > dq) push_cigar(ops, 'D', (int)(dr - dq));
    if ((int)q_align_end < q_len) push_cigar(ops, 'S', q_len - (int)q_align_end);

    int32_t sec_score = (chains.size() > 1) ? chains[1].score : 0;
    int tied_chains = 1;
    for (size_t k = 1; k < chains.size(); ++k) {
        if (chains[k].score == best.score) tied_chains++;
    }

    int mq = 0;
    if (tied_chains >= 3) {
        mq = 2;
    } else if (tied_chains == 2 || sec_score == best.score) {
        mq = 10;
    } else {
        double ratio = (best.score > 0) ? (double)(best.score - sec_score) / (double)best.score : 0.0;
        double cov_frac = (double)(best.q_last - best.q_first) / (double)q_len;
        mq = 15 + (int)(45.0 * std::min(1.0, ratio * 2.0) * std::min(1.0, cov_frac + 0.2));
        if (ratio < 0.08 && best.score - sec_score < 45) mq = std::min(mq, 25);
        if (best.n_anchors < 4) mq = std::min(mq, 20);
        mq = std::clamp(mq, 15, 60);
    }

    res.mapped = true;
    res.ref_start = r_align_start;
    res.ref_len = dr;
    res.strand = best.strand;
    res.mapq = mq;
    res.cigar = format_cigar(ops);
    return res;
}

// ============================================================================
// Batch Processing & Multithreaded Execution
// ============================================================================

struct ReadItem {
    std::string name;
    std::string seq;
};

void encode_seq_and_rc(const std::string& s, std::vector<uint8_t>& fwd, std::vector<uint8_t>& rc) {
    size_t n = s.size();
    fwd.resize(n);
    rc.resize(n);
    for (size_t i = 0; i < n; ++i) {
        uint8_t b = BASE_MAP[(uint8_t)s[i]];
        fwd[i] = b;
        rc[n - 1 - i] = (b < 4) ? (3 - b) : 4;
    }
}

void format_sam_record(
    std::string& out_buf,
    const std::string& qname,
    int flag,
    const std::string& rname,
    uint32_t pos_1based,
    int mapq,
    const std::string& cigar,
    const std::string& rnext,
    uint32_t pnext_1based,
    int32_t tlen)
{
    char line[512];
    int n = snprintf(line, sizeof(line), "%s\t%d\t%s\t%u\t%d\t%s\t%s\t%u\t%d\t*\t*\n",
                     qname.c_str(), flag, rname.c_str(), pos_1based, mapq,
                     cigar.c_str(), rnext.c_str(), pnext_1based, tlen);
    out_buf.append(line, n);
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s <ref.fa> <manifest.tsv> <out.sam> [threads]\n", argv[0]);
        return 1;
    }
    std::string ref_path = argv[1];
    std::string manifest_path = argv[2];
    std::string out_path = argv[3];
    int num_threads = (argc >= 5) ? std::max(1, atoi(argv[4])) : 8;

    std::ifstream mf(manifest_path);
    if (!mf) {
        fprintf(stderr, "Cannot open manifest: %s\n", manifest_path.c_str());
        return 1;
    }
    std::string header_line, data_line;
    std::getline(mf, header_line);
    while (std::getline(mf, data_line)) {
        if (!data_line.empty() && data_line.back() == '\r') data_line.pop_back();
        if (!data_line.empty()) break;
    }
    size_t t1 = data_line.find('\t');
    size_t t2 = data_line.find('\t', t1 + 1);
    std::string tech = data_line.substr(t1 + 1, t2 - (t1 + 1));
    std::string files_str = data_line.substr(t2 + 1);

    std::string manifest_dir = ".";
    size_t slash = manifest_path.find_last_of('/');
    if (slash != std::string::npos) manifest_dir = manifest_path.substr(0, slash);

    std::vector<std::string> read_files;
    size_t start = 0;
    while (true) {
        size_t comma = files_str.find(',', start);
        std::string f = (comma == std::string::npos) ? files_str.substr(start) : files_str.substr(start, comma - start);
        if (!f.empty()) {
            if (f[0] != '/') f = manifest_dir + "/" + f;
            read_files.push_back(f);
        }
        if (comma == std::string::npos) break;
        start = comma + 1;
    }

    Reference ref;
    if (!load_reference(ref_path, ref)) {
        fprintf(stderr, "Failed to load reference: %s\n", ref_path.c_str());
        return 1;
    }

    SyncmerIndex idx;
    idx.build(ref, num_threads);

    int out_fd = open(out_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (out_fd < 0) {
        fprintf(stderr, "Failed to open output SAM: %s\n", out_path.c_str());
        return 1;
    }

    {
        std::string hdr = "@HD\tVN:1.6\tSO:unsorted\n";
        for (const auto& c : ref.contigs) {
            hdr += "@SQ\tSN:" + c.name + "\tLN:" + std::to_string(c.length) + "\n";
        }
        hdr += "@PG\tID:KestrelMap\tPN:KestrelMap\tVN:0.1.0\n";
        ssize_t w = write(out_fd, hdr.data(), hdr.size());
        (void)w;
    }

    std::mutex out_mutex;
    auto flush_sam = [&](std::string& buf) {
        if (buf.empty()) return;
        std::lock_guard<std::mutex> lk(out_mutex);
        const char* p = buf.data();
        size_t rem = buf.size();
        while (rem > 0) {
            ssize_t w = write(out_fd, p, rem);
            if (w <= 0) break;
            p += w;
            rem -= w;
        }
        buf.clear();
    };

    if (tech == "illumina" && read_files.size() >= 2) {
        FastqReader fq1, fq2;
        if (!fq1.open(read_files[0]) || !fq2.open(read_files[1])) {
            fprintf(stderr, "Failed to open paired FASTQ files\n");
            close(out_fd);
            return 1;
        }

        constexpr size_t BATCH_SIZE = 32768;
        std::vector<ReadItem> batch1(BATCH_SIZE), batch2(BATCH_SIZE);

        while (true) {
            size_t count1 = 0, count2 = 0;
            std::thread r_th1([&]() {
                while (count1 < BATCH_SIZE && fq1.next_record(batch1[count1].name, batch1[count1].seq)) {
                    count1++;
                }
            });
            std::thread r_th2([&]() {
                while (count2 < BATCH_SIZE && fq2.next_record(batch2[count2].name, batch2[count2].seq)) {
                    count2++;
                }
            });
            r_th1.join();
            r_th2.join();

            size_t n_pairs = std::min(count1, count2);
            if (n_pairs == 0) break;

            std::atomic<size_t> next_idx{0};
            auto map_worker = [&]() {
                std::vector<uint8_t> r1_fwd, r1_rc, r2_fwd, r2_rc;
                std::vector<SyncmerSeed> seeds_fwd, seeds_rc;
                std::vector<SeedHit> hits_buf;
                std::vector<AlignmentResult> aln1, aln2;
                std::string sam_buf;
                sam_buf.reserve(1 << 20);

                while (true) {
                    size_t start_i = next_idx.fetch_add(256);
                    if (start_i >= n_pairs) break;
                    size_t end_i = std::min(n_pairs, start_i + 256);

                    for (size_t i = start_i; i < end_i; ++i) {
                        encode_seq_and_rc(batch1[i].seq, r1_fwd, r1_rc);
                        encode_seq_and_rc(batch2[i].seq, r2_fwd, r2_rc);

                        PairedRecordOut res = resolve_illumina_pair(
                            ref, idx,
                            r1_fwd.data(), r1_rc.data(), (int)r1_fwd.size(),
                            r2_fwd.data(), r2_rc.data(), (int)r2_fwd.size(),
                            seeds_fwd, seeds_rc, hits_buf, aln1, aln2);

                        int flag1 = 0x1 | 0x40;
                        int flag2 = 0x1 | 0x80;
                        std::string rname1 = "*", rname2 = "*";
                        uint32_t pos1 = 0, pos2 = 0;
                        std::string cigar1 = "*", cigar2 = "*";
                        int cid1 = -1, cid2 = -1;

                        if (res.mapped1) {
                            cid1 = ref.find_contig(res.a1.ref_start);
                            if (cid1 >= 0) {
                                rname1 = ref.contigs[cid1].name;
                                pos1 = res.a1.ref_start - ref.contigs[cid1].offset + 1;
                                cigar1 = res.a1.cigar;
                                if (res.a1.strand) flag1 |= 0x10;
                            } else {
                                res.mapped1 = false;
                            }
                        }
                        if (res.mapped2) {
                            cid2 = ref.find_contig(res.a2.ref_start);
                            if (cid2 >= 0) {
                                rname2 = ref.contigs[cid2].name;
                                pos2 = res.a2.ref_start - ref.contigs[cid2].offset + 1;
                                cigar2 = res.a2.cigar;
                                if (res.a2.strand) flag2 |= 0x10;
                            } else {
                                res.mapped2 = false;
                            }
                        }

                        if (!res.mapped1) flag1 |= 0x4;
                        if (!res.mapped2) flag2 |= 0x4;
                        if (!res.mapped2) flag1 |= 0x8;
                        else if (res.a2.strand) flag1 |= 0x20;
                        if (!res.mapped1) flag2 |= 0x8;
                        else if (res.a1.strand) flag2 |= 0x20;

                        int32_t tlen1 = 0, tlen2 = 0;
                        if (res.mapped1 && res.mapped2 && res.proper_pair && cid1 == cid2) {
                            flag1 |= 0x2;
                            flag2 |= 0x2;
                            int32_t st = (int32_t)std::min(pos1, pos2);
                            int32_t en = (int32_t)std::max(pos1 + res.a1.ref_len, pos2 + res.a2.ref_len) - 1;
                            int32_t span = en - st + 1;
                            tlen1 = (pos1 <= pos2) ? span : -span;
                            tlen2 = -tlen1;
                        }

                        std::string rnext1 = (res.mapped2) ? ((cid1 == cid2) ? "=" : rname2) : "*";
                        std::string rnext2 = (res.mapped1) ? ((cid1 == cid2) ? "=" : rname1) : "*";

                        format_sam_record(sam_buf, batch1[i].name, flag1, rname1, pos1,
                                          res.mapped1 ? res.mapq1 : 0, cigar1, rnext1, pos2, tlen1);
                        format_sam_record(sam_buf, batch2[i].name, flag2, rname2, pos2,
                                          res.mapped2 ? res.mapq2 : 0, cigar2, rnext2, pos1, tlen2);

                        if (sam_buf.size() >= (1 << 19)) flush_sam(sam_buf);
                    }
                }
                flush_sam(sam_buf);
            };

            std::vector<std::thread> workers;
            for (int t = 0; t < num_threads; ++t) workers.emplace_back(map_worker);
            for (auto& w : workers) w.join();
        }
    } else {
        bool is_hifi = (tech == "hifi");
        FastqReader fq;
        if (!fq.open(read_files[0])) {
            fprintf(stderr, "Failed to open long-read FASTQ: %s\n", read_files[0].c_str());
            close(out_fd);
            return 1;
        }

        constexpr size_t BATCH_SIZE = 512;
        std::vector<ReadItem> batch(BATCH_SIZE);

        while (true) {
            size_t count = 0;
            while (count < BATCH_SIZE && fq.next_record(batch[count].name, batch[count].seq)) {
                count++;
            }
            if (count == 0) break;

            std::atomic<size_t> next_idx{0};
            auto map_worker = [&]() {
                std::vector<uint8_t> fwd, rc;
                std::vector<SyncmerSeed> seeds_buf;
                std::vector<SeedHit> hits_buf;
                std::string sam_buf;
                sam_buf.reserve(1 << 18);

                while (true) {
                    size_t i = next_idx.fetch_add(1);
                    if (i >= count) break;
                    encode_seq_and_rc(batch[i].seq, fwd, rc);
                    LongReadResult res = map_long_read(
                        ref, idx, fwd.data(), rc.data(), (int)fwd.size(),
                        is_hifi, seeds_buf, hits_buf);

                    if (res.mapped) {
                        int cid = ref.find_contig(res.ref_start);
                        if (cid >= 0) {
                            uint32_t pos = res.ref_start - ref.contigs[cid].offset + 1;
                            int flag = res.strand ? 0x10 : 0;
                            format_sam_record(sam_buf, batch[i].name, flag, ref.contigs[cid].name,
                                              pos, res.mapq, res.cigar, "*", 0, 0);
                        } else {
                            format_sam_record(sam_buf, batch[i].name, 0x4, "*", 0, 0, "*", "*", 0, 0);
                        }
                    } else {
                        format_sam_record(sam_buf, batch[i].name, 0x4, "*", 0, 0, "*", "*", 0, 0);
                    }
                    if (sam_buf.size() >= (1 << 17)) flush_sam(sam_buf);
                }
                flush_sam(sam_buf);
            };

            std::vector<std::thread> workers;
            for (int t = 0; t < num_threads; ++t) workers.emplace_back(map_worker);
            for (auto& w : workers) w.join();
        }
    }

    close(out_fd);
    return 0;
}
