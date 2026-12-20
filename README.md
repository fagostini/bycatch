<p align="center">
  <img src="assets/icon.svg" alt="" width="120">
</p>

<h1 align="center">bycatch</h1>

Measures how much of a FASTQ file comes from each organism in a pre-selected
reference set. Built for very large files (100 GB, gzipped, short or long reads):
it reads the whole file once and classifies one read (or read pair) in N.

The reference set may mix genomes from a few kb (phiX, mitochondria) to 3 Gb.
Sequence that two or more genomes have in common is recognised and never counts as evidence.

Performance figures, caveats, limits and ways to scale are in
[PERFORMANCE.md](PERFORMANCE.md). How build and scan costs grow, up to 121.6 Gb of genomes
and 1 B read pairs, is in [bench/scaling](bench/scaling/README.md). Accuracy on human RNA-seq and
16S amplicon data, against 7 other tools, is in [bench/assays](bench/assays/README.md).

**Contents:** [Quick start](#quick-start) · [Code layout](#code-layout) ·
[How it works](METHOD.md) · [Output files](OUTPUT.md)

## Quick start

```bash
cargo install bycatch                                       # from crates.io, once published
cargo install --git https://github.com/fagostini/bycatch    # latest main
cargo build --release                                       # from a clone
```

Write a genome list, one organism per line: `name<TAB>fasta_path`. FASTA files may
be gzipped. Blank lines and lines starting with `#` are ignored.

```text
human	data/hg38.fa.gz
fish	data/genomes/fish.fa.gz
ecoli	data/ecoli.fa
phix	data/phix.fa
```

An optional third column puts organisms in a **group**, such as a genus:
`cod<TAB>cod.fa.gz<TAB>Gadus`. A k-mer found only in genomes of one group then goes to
that group instead of `shared`, and reads it explains get a group row in the report (see
[Deciding the read's category](METHOD.md#3-deciding-the-reads-category)). No taxonomy is needed. Without a third column nothing
changes, and the index is identical to one built before groups existed.

Build the index (writes `idx.kmers`, `idx.table` and `idx.meta`):

```bash
target/release/bycatch build genomes.tsv --out idx --jobs 4
```

`--window W` (5–31, default 15) sets the minimizer window. A smaller window keeps more
k-mers, about 2 / (W + 1) of them, so short reads get more chances to hit: useful for
2×50 data, at the cost of a larger index (W = 7 roughly doubles it). The index records its
window, and scans and `add` use it. On simulated 2×50 cod-host sets, `--window 11` cut
unassigned host reads from 19 % to 13 % and raised macro F1 by 0.01–0.03, for a 30 %
larger index ([COMPARISON.md](COMPARISON.md), "How the defaults were chosen"). On real 2×50
reads the gain is larger: on the public Tier 2b set macro F1 rose from 0.616 to 0.700 and
unassigned host pairs fell from 7.4 % to 4.5 %; on NovaSeq reads cut to 50 nt (Tier 2c),
0.797 to 0.853 and 15.0 % to 7.9 % ([bench/public/README.md](bench/public/README.md)). On
the cod sets, 2×100 and 2×150 reads gained nothing. In the mammalian-host benchmark
([bench/mammal/README.md](bench/mammal/README.md)), the 2×50 tuning found `--rescue` and
`--window 11` tied on both hosts (F1 0.876 at 1e-3), and picked `--rescue`, listed first.

Scan a single-end file, a read pair, or stdin (`-`):

```bash
target/release/bycatch scan -i idx --host fish sample_R1.fastq.gz sample_R2.fastq.gz > report.tsv
```

| Option | Meaning |
|---|---|
| `-i, --index PREFIX` | index prefix given to `build --out` |
| `--host NAME` | organism the sample should be; all other assigned reads count as contamination |
| `--every N` | classify 1 read (or pair) in N, default 50; `--every 1` classifies all |
| `--max-reads M` | stop after classifying M reads (or pairs), or at the end of the file if that comes first |
| `--precision P` | stop once the contamination 95 % CI is within ± P percentage points (needs `--host`; checked every 4,096 fragments, from 10,000 on) |
| `--min-frac F` | the top organism must also hit at least this share of the fragment's minimizers, default 0.15; 0 turns it off; see [METHOD.md](METHOD.md#3-deciding-the-reads-category) |
| `--rescue` | look up every k-mer, not only minimizers, of fragments the rules leave unassigned; same rules decide; more reads of divergent strains and of 2×50 data assigned, about 1.2× the scan time; off by default, see [METHOD.md](METHOD.md#3-deciding-the-reads-category) |
| `-t, --threads T` | threads classifying reads, default 4 (plus one reading R1 and one reading R2) |
| `--reads FILE` | also write one line per classified read |
| `--unmatched-out FILE` | write a random sample of `unmatched` fragments as FASTA, for BLAST or sylph |
| `--depleted-out PREFIX` | write every read (or pair) not assigned to the host or its group to `PREFIX_R1.fastq.gz` / `PREFIX_R2.fastq.gz` (`PREFIX.fastq.gz` single-end), in input order; needs `--host` and `--every 1`, and cannot be combined with `--max-reads` or `--precision` |
| `--unmatched-n N` | fragments in `--unmatched-out`, default 1000 |
| `--mqc PREFIX` | write MultiQC files `PREFIX_bycatch_mqc.tsv`, `PREFIX_bycatch_contaminants_mqc.tsv` and `PREFIX_bycatch_stats_mqc.tsv` |
| `--name NAME` | sample name in the MultiQC files, default from the R1 file name |
| `R1 [R2]` | FASTQ or FASTA, plain or gzipped; with R2 each pair is classified as one fragment |

`build -j/--jobs` sets how many genomes are processed at once. Each needs about
1–2 GB of RAM per Gb of genome.

`--precision` and `--max-reads` both stop early, so the sample then comes from the start
of the file only (see [Reading and sampling](METHOD.md#1-reading-and-sampling)).

### A whole run

List the run's samples, one lane per line: `sample<TAB>lane<TAB>R1[<TAB>R2]`.

```bash
target/release/bycatch run -i idx --host fish -j 8 -t 2 samples.tsv --out run1
```

`run` takes the scan options above except `--reads`, `--unmatched-out`, `--unmatched-n`,
`--depleted-out`, `--mqc` and `--name`, plus
`-j/--jobs` (samples scanned at once, default 4; each holds a "seen" bitmap of one bit per
index entry, 1.4 GB for the 95-organism `count3`). It writes:

| File | Content |
|---|---|
| `run1.<sample>.<lane>.tsv` | the `scan` report of that sample and lane |
| `run1.matrix.tsv` | one row per sample and lane: sampled fragments, duplicate design effect, percent per organism and category, contamination and its CI |
| `run1.flags.tsv` | one row per sample, lane and non-host organism with ≥ 2 reads: its level, the run median, its prevalence, and flags |
| `run1_bycatch_mqc.tsv`, `run1_bycatch_contaminants_mqc.tsv`, `run1_bycatch_stats_mqc.tsv`, `run1_bycatch_flags_mqc.tsv` | MultiQC custom content, see [OUTPUT.md](OUTPUT.md#multiqc) |

Flags, MultiQC sections and every column of the reports are described in [OUTPUT.md](OUTPUT.md).

### Adding genomes

```bash
target/release/bycatch add -i idx new_genomes.tsv --out idx2
```

Reads only the new genomes and merges them into a copy of the index: their k-mers that
are markers of an old organism, or already shared, become `shared` (or their group's, if
both organisms are in one group). The result is
byte-identical to building from the old list followed by the new one (tested), and takes
the time of reading the new genomes plus one pass over the old index. The old index is
kept; `--out` must differ from it. Up to 1023 organisms and groups in all.

### Looking inside an index

```bash
target/release/bycatch info -i idx
```

Prints the format, k, w, entry size, id and prefix bits, number of entries and size on
disk, then one row per organism (minimizers, unique markers, unique fraction, group) and
one per group (unique markers, members).

### Shrinking an index built before the id-sized layout

```bash
target/release/bycatch repack -i idx --out idx_small
```

Rewrites the index in the current layout ([section 6](METHOD.md#6-entry-layout-and-prefix-table)) without reading genomes: for
`count3` (95 organisms) the table goes from 4.3 to 2.15 GB in 3.5 min, and reports are
byte-identical.

## Code layout

| File | Content |
|---|---|
| `src/bgzf.rs` | parallel BGZF reader |
| `src/kmer.rs` | 2-bit encoding, canonical k-mers, hash, low-complexity filter, minimizers |
| `src/index.rs` | build, add and repack (per-genome runs, merge, groups, id-sized layout, prefix table), `.meta` format, load, lookup with prefetch |
| `src/scan.rs` | sampling, reader threads, parallel classification (lookups prefetched per fragment), adapters, groups, duplicates, Wilson intervals, EM, `--precision`, report, `--depleted-out` |
| `src/run.rs` | `run`: many samples, matrix, background / elevated / index-hopping flags, MultiQC files |
| `src/main.rs` | command line |
| `tests/synthetic.rs` | end-to-end test on three random genomes sharing a block: scan, threads, adapters, `--precision`, `add`, `run`, MultiQC; groups, over 255 organisms, `--depleted-out`, a smaller window on 50 bp reads, BGZF input |

```bash
cargo test --release
```
