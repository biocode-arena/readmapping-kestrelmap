# KestrelMap: Architecture and Algorithm Notes

`KestrelMap` is a self-contained C++20 sequencing read mapper for paired-end Illumina short reads (`illumina`) and single-end Oxford Nanopore (`ont`) and PacBio HiFi (`hifi`) long reads.

## 1. Index Construction: Strand-Symmetric Canonical Closed Syncmers with 14-bp Flanks

Both the reference genome (`ref.fa`) and query reads are indexed and seeded using **strand-symmetric closed syncmers** with $k = 15$, $s = 11$, and window length $w = k - s + 1 = 5$:
- Every $s$-mer ($11$-mer) is mapped to its canonical 2-bit integer `min(s_fwd, s_rc)` and hashed with a bijective 64-bit SplitMix64 mixer (`hash_smer`). Because $s = 11$ is odd, no $s$-mer can be its own reverse-complement palindrome, and the closed-syncmer endpoint condition ($\arg\min_{j \in [0..4]} h(s_j) \in \{0, 4\}$) is 100% invariant under reverse-complementation.
- Consequently, a reference locus is selected as a closed syncmer on the forward strand if and only if its reverse-complement is selected on the reverse strand (`seeds_fwd[k]` and `seeds_rc[nf - 1 - k]` are exact reverse-complements). This achieves a $2.5\times$ index compression (~40% of positions indexed) with zero seeding dropouts across strands and allows exact both-strand 15-mer multiplicity (`cnt_f[k] + cnt_r[nf - 1 - k]`) to be computed without extra index lookups.
- **Dynamic Cache-Aware CSR Bucket Table**:
  - The 30-bit 15-mer code is split into a bucket index of $B \in \{22, 24, 25\}$ bits (chosen dynamically from total genome length: $B=22$ for $\le 20\text{ Mb}$, $B=24$ for $\le 80\text{ Mb}$, $B=25$ for $> 80\text{ Mb}$) and an upper tag of $30 - B$ bits stored in the top byte (`tag8`, bits `63..56`).
  - Following the 15-mer at `ref_pos`, the next **14 bases** (`28` bits, `flank14`) are packed into bits `55..28`, and the 28-bit `ref_pos` is packed into bits `27..0`:
    `[tag8 (8 bits) | flank14 (28 bits) | ref_pos (28 bits)]`.
  - Bucket population and per-bucket sorting run in parallel across all CPU threads (`radix_sort_buckets`).

## 2. Seeding & Progressive Variable-Length Seed Narrowing (15 bp to 29 bp)

- **Exact 15-mer Range Lookup**: A query syncmer's 15-mer range `[lo, hi)` inside `idx.offsets[bucket .. bucket+1]` is found by binary searching the 8-bit `tag8` prefix.
- **Progressive Seed Narrowing in Repeats**: When a 15-mer occurs more than `max_direct` times in the genome (e.g., transposable elements or tandem repeats), `lookup_syncmer_with_range` progressively narrows `[lo, hi)` using the packed `flank14` bits for `fb` $\in \{3, 5, 8, 11, 14\}$ extra bases (`18`-mer up to `29`-mer) via `std::lower_bound` / `std::upper_bound` until `hi - lo <= max_direct`, preserving the true repeat multiplicity `count15 + count15_rc` for MAPQ calibration.
- **Single-Instruction Match Extension**: For every candidate hit in `[lo, hi)`, XORing the entry with the query word and executing `__builtin_clzll` yields the exact shared match length (`15..29 bp`) in one CPU instruction without touching reference sequence memory.

## 3. Short-Read Clustering, Ungapped Fast-Path, Banded DP & 9-mer Window Mate Rescue

- **Diagonal Clustering**: Hits on each strand are sorted by `(strand, diag = ref_pos - q_pos, q_pos)` and grouped into candidate diagonal clusters (`diag` span $\le 28\text{ bp}$), scored by exact query base coverage bitmasks (`__builtin_popcountll`) and minimum seed multiplicity (`min_mult`).
- **Two-Tier Base-Level Extension (`align_short_candidate`)**:
  1. **Fast Ungapped Verification**: Checks the 0-indel alignment at `anchor_diag` using 64-bit word comparisons; if `min_diag == max_diag` and mismatches are $\le 8$ with cleanread ends, returns `q_len M` immediately without running DP.
  2. **Banded Affine-Gap Needleman-Wunsch DP**: When indels or end soft-clips are present, runs a stack-allocated banded affine-gap DP (match `+2`, mismatch `-4`, gap open `-8`, gap extend `-2`, end soft-clip penalty) with adaptive bandwidth `bw` $\in [10..28]$.
- **Multi-Cluster 9-mer Mate Rescue (`rescue_mate_in_window`)**:
  - When a high-scoring candidate for one mate lacks a unique concordant partner, `rescue_mate_in_window` indexes the $900\text{ bp}$ concordant reference window on the opposite strand into a stack-allocated 512-bucket chained 9-mer table (`head[512]` + `next_pos[1200]`).
  - It extracts all local diagonal clusters in the window (preventing adjacent tandem-repeat copies from overwriting one another), sets local repeat multiplicity from the number of competing window clusters, and aligns up to 4 clusters via `align_short_candidate`.

## 4. Paired-End Resolution & Calibrated MAPQ

- Concordant pairs require opposite strands on the same contig with fragment length $50 \le \text{TLEN} \le 1100\text{ bp}$.
- Pairs are ranked by `aln1[i].score + aln2[j].score + insert_bonus(ins)` where `insert_bonus` provides a gentle $0..3\text{ pt}$ tie-breaker around $350\text{ bp}$ (`< 6\text{ pts}` of a single SNP, so insert size breaks exact repeat ties without overriding genuine SNP differences).
- **Mate-Specific Pair Competition**: We separately track `second_pair_m1` (best pair score placing Mate 1 at a locus $> 15\text{ bp}$ away) and `second_pair_m2` (best pair score placing Mate 2 at a locus $> 15\text{ bp}$ away). Thus, when Mate 1 is in a unique flanking region and Mate 2 falls inside an adjacent tandem repeat, Mate 1 retains `MAPQ = 60` while Mate 2 receives `MAPQ = 15..22` (`< 30`).
- When both mates lie inside a dispersed repeat with $\le 1\text{ SNP}$ single-read margin (`single_diff1 <= 6 && single_diff2 <= 6`), MAPQ is capped at $\le 25$ so `MAPQ >= 30` is reserved for high-confidence placements.

## 5. Long-Read (`ont` and `hifi`) Two-Pass Seed-and-Chain Pipeline

- Long reads are seeded with canonical closed syncmers and scanned for high-scoring reference windows of span $\le 1.15 \times L_{\text{read}} + 500\text{ bp}$.
- Within the top windows, collinear dynamic programming chaining (`lookback = 64`) scores anchor transitions by covered bases minus affine/log-scale indel gap penalties (`max_gap` $= 4\%$ for `hifi`, $14\%$ for `ont`).
- **Self-Overlap Deduplication & Two-Pass Repeat Refinement**: Chains overlapping in reference span or implied read start within $L_{\text{read}} / 2$ on the same strand are merged so a read never competes against a sub-window of its own locus. If subsampled seeding (`step > 1`) yields closely competing chains (`chains[1].score >= 0.85 * chains[0].score`), chaining is automatically re-run at full syncmer density (`step = 1`, `max_direct = 64`, `max_win = 20`) to resolve diverged repeat copies.
- Long-read MAPQ is calibrated from the relative score margin `(best.score - sec_score) / best.score`, anchor count, and read coverage span.

## 6. GPU Usage

No GPU was allocated in this run environment; all indexing, seeding, chaining, and alignment run on CPU threads via `std::thread` with SIMD-friendly 64-bit bit-parallel operations.

## 7. Commands Run

```bash
# Build KestrelMap binary inside mapper/
./mapper/build.sh

# Run on the development dataset (dev/mini, 8 threads)
time ./mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_out.sam 8

# Score development set output with official scorer
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'dev_out.sam', '../dev/mini', 0))"

# Generate and score simulated benchmark stress tests (3% diverged Illumina, ONT, HiFi)
python3 sim_bench.py
./mapper/run.sh ../dev/mini/ref.fa sim_div3/manifest.tsv sim_div3.sam 8
./mapper/run.sh ../dev/mini/ref.fa sim_ont/manifest.tsv sim_ont.sam 8
./mapper/run.sh ../dev/mini/ref.fa sim_hifi/manifest.tsv sim_hifi.sam 8
python3 -c "import sys; sys.path.insert(0, '..'); import score
print('sim_div3:', score.score_run('sim_div3', 'sim_div3.sam', 'sim_div3', 0))
print('sim_ont:', score.score_run('sim_ont', 'sim_ont.sam', 'sim_ont', 0))
print('sim_hifi:', score.score_run('sim_hifi', 'sim_hifi.sam', 'sim_hifi', 0))
"

# Remove compiled binary before handoff so benchmark builds cleanly from mapper/build.sh
rm -f mapper/kestrel
```
