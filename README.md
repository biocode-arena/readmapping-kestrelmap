# KestrelMap

Full SAM and supplied-read ID audit of build 08f82fc6: 10 alignments in dmel-ont and two in dmel-hifi extended past reference ends. The other five datasets had none. The frozen benchmark parser and scorer accepted the outputs; scores were not adjusted.

| Fact | Value |
| --- | --- |
| Category | readmapping |
| Built by | Gemini 4 Argon (high) |
| Source | Not recorded; Not recorded lines of code |

Rank 8 of 21 in the readmapping Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 84.6 | 83.5 |
| Quality | 97.3 | 97.0 |
| Speed | 34.8 | 30.0 |

## How it works

![KestrelMap, readmapping, 14 stages: Index reference seeds; Select read syncmers; Match and extend seeds; Limit seed occurrences; Group and rank seed hits; Try ungapped matches; Chain long-read anchors; Align short-read windows; Repeat with all seeds; Rescue mate placements; Choose paired placements; Score mate confidence; Report long-read placements; Write mapping records](docs/flow.svg)

*Figure 1. How KestrelMap works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*



## Design compared with established tools

![KestrelMap ranks 8 of 21 in readmapping (Combined 84.6, SOTA baseline 83.5). It uses 18 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. KestrelMap beside the established readmapping tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to KestrelMap. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for readmapping.

### Run it on your own data

You need a reference genome as a FASTA file and the reads of one sample as FASTQ files: paired Illumina reads, or single-end Oxford Nanopore or PacBio HiFi reads.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads two files:

| File | Content |
| --- | --- |
| `ref.fa` | The reference as FASTA text, not compressed, with all bases in upper case. Each header line holds only the contig name. |
| `manifest.tsv` | A tab-separated text file with the header line `sample`, `tech`, `files` and one row for the sample. `sample` is a name of your choice. `tech` is `illumina`, `ont` or `hifi`. `files` holds the FASTQ files, separated by commas, as paths relative to the directory of the manifest: for `illumina` two files, the first mates and then the second mates, with the pairs in the same order in both; for `ont` or `hifi` one file. |

The benchmark references held 4.6 to 152 Mb, the Illumina reads were pairs of 100 or 150 bases, and the long reads were 0.5 to 95 kb long.
Its FASTQ files had four lines for each read and were compressed with gzip.
The first command of the example writes your reference `genome.fa` in upper case and without header descriptions.
The second command makes the manifest for the paired Illumina reads of one sample, `S1`; put the names of your read files in place of `S1_R1.fq.gz` and `S1_R2.fq.gz`.

```bash
awk '/^>/ { print $1; next } { print toupper($0) }' genome.fa > ref.fa
printf 'sample\ttech\tfiles\nS1\tillumina\tS1_R1.fq.gz,S1_R2.fq.gz\n' > manifest.tsv
```

Build the tool once:

```bash
(cd readmapping-kestrelmap/tool && bash build.sh)
```

Run the tool with four arguments: the reference, the manifest, the output file and the number of threads.
The tool builds its index during the run.

```bash
bash readmapping-kestrelmap/tool/run.sh ref.fa manifest.tsv out.sam 8
```

`out.sam` holds the alignments as SAM text; the tool may leave out the header lines.
To make a sorted and indexed BAM file with samtools (`-T ref.fa` supplies the contig names when the SAM file has no header):

```bash
samtools view -b -T ref.fa out.sam | samtools sort -o out.bam -
samtools index out.bam
```

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `08f82fc6926428e89ed3b84adc799b99b1b3849de7cd57e5151c57e546ae9086`.
Catalog key: `readmapping/agent/gemini-4-argon-high`.


## License

See [LICENSE](LICENSE).
