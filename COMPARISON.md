# bycatch compared with published contamination screening tools

As of 2026-12-08.

## Summary

bycatch is closest to Kraken2 and KrakenUniq. The other main approaches are Bracken
(abundance re-estimation), sylph (sketch-based profiling), alignment screens (FastQ Screen,
BBSplit) and FCS-GX (assembly screening).

bycatch keeps canonical 27-mer window minimizers (w = 15) in a sorted, memory-mapped index.
A k-mer found in two or more genomes is tagged `shared` and never votes, unless all those
genomes are in one user-defined group: then it goes to the group. A read (or pair) is
assigned to an organism when it has at least 2 marker hits, that organism (with its group)
holds at least 90 % of them, and its hits are at least 15 % of the pair's minimizers
(`--min-frac 0.15`). A `diversity` score flags organisms whose hits pile onto a few markers.

The current measured comparison is the pre-registered **mammalian-host benchmark**
([bench/mammal/README.md](bench/mammal/README.md), 2026-12-08). It covers human and mouse
hosts, a panel of 44 bacteria plus phiX and EBV, and eight tools: bycatch, Kraken2 with
Bracken, Kun-peng, deacon, sylph, sourmash, FastQ Screen and BBSplit. In short:

- **False positives.** On simulated human and mouse blanks (5 M pairs), bycatch, deacon and
  BBSplit made no bacterial call at their defaults. Kraken2 and Kun-peng at their default
  confidence of 0 made 1.2–2.2 per million on human and 23–27 per million on mouse. FastQ
  Screen made 2–9 per million.
- **Detection at realistic levels.** Each tool's own rule was applied to real mixes: a real
  host run spiked with real isolate reads at 1e-5 to 1e-3.
  - On mouse, bycatch at its default detected 1e-5 in every replicate and flagged no
    uncontaminated mix. deacon did the same.
  - On human, bycatch detected 1e-4 with no false flag.
  - Tools that detected 1e-5 on human (deacon, FastQ Screen) also flagged every
    uncontaminated mix. For deacon these flags are the EBV the human cell lines really carry.
  - Kraken2, Kun-peng and BBSplit detected 1e-3 on human.
  - sylph and sourmash detected only some contaminants at 1e-3.
- **Relatives not in the panel.** bycatch is the most cautious tool. It rarely calls reads of
  an off-panel species or genus bacterial (median LoD 1e-4 to 3e-4 for a congener, 1e-3 for
  another genus). Alignment tools and low-confidence Kraken2 and Kun-peng flag them
  at 3e-5 to 1e-3. Whether that is a strength depends on the question: bycatch reports what
  is in its panel, not "some bacterium".
- **Cost.** Against a human index, bycatch classified 20 M pairs in 36 s with 2.4 GB RAM,
  deacon in 30 s and Kraken2 in 82 s. FastQ Screen took 2.1 h, BBSplit 2.2 h with 45 GB
  RAM, and sylph did not finish in 1 h.
- **Short reads.** At 2×50, bycatch's macro F1 at 1e-2 falls more than the others' (0.81,
  or 0.87 with `--rescue`, against 0.90–0.94). The public sets show the same on real 2×50
  reads.

Earlier benchmarks (a cod-host panel and two head-to-head runs) used an older bycatch and are
summarised under "Earlier benchmarks" at the end.

## Tools at a glance

The tools compared in this document, described by design and documented features. Measured
speed, resources and accuracy are in "Mammalian-host benchmark" and "Public benchmark sets"
below, not in these tables. FastQ Screen and BBSplit, the alignment screens, are covered under
"FM-index and alignment tools".

### Strengths and weaknesses

| Tool | What it does | Strengths | Weaknesses |
|---|---|---|---|
| **bycatch** | Assigns each read or pair to one of the organisms in a fixed panel, without a taxonomy, and reports the share of each. | Exact canonical-minimizer matches, so no hash collisions. Explicit `shared` category instead of a tree; optional groups (e.g. a genus) collect what their members share. Host-depleted FASTQ output (`--depleted-out`). Categories for adapters, low-complexity reads and unmatched reads. `--every N` sampling and `--precision` early stop. Confidence intervals corrected for duplicates, plus an EM estimate. Run-level QC across samples (background, elevated samples, index hopping). MultiQC output. Memory-mapped index shared by concurrent scans. Genomes can be added to an index without a rebuild. | Hierarchy only through user-defined groups (one level, no taxonomy): reads shared outside a group are `shared`. Exact matching misses strains that differ from the reference. At most 1023 organisms and groups, and the index must fit in RAM. A new tool with a small user base. |
| **Kraken2** | Assigns reads to taxa by lowest common ancestor (LCA) on hashed minimizers, using the NCBI or a custom taxonomy. | The established standard, with a large user base and many prebuilt databases. LCA places shared reads at genus or family level. A `--confidence` threshold. Bracken re-estimates abundance from its output. | Needs a taxonomy to build. The compact hash table allows a small rate of collisions. The whole database is loaded into RAM, or memory-mapped. No sampling, intervals or run-level view. |
| **Kun-peng** | Kraken2-style LCA classifier, with a database split into chunks on disk. | Kraken2-compatible output and confidence threshold. Built for databases larger than RAM: chunks are loaded in turn. | Needs a taxonomy. A build writes large temporary files. Requires at least 3 threads. A young project. No sampling, intervals or run-level view. |
| **deacon** | Minimizer filter: a read either matches the index or not, and is kept or removed. | Writes host-depleted FASTQ/FASTA, compressed, and streams from stdin and to stdout. Absolute (`-a`) and relative (`-r`) match thresholds. Index set operations (`union`, `diff`). Designed for host depletion, with a prebuilt human pangenome index. | Does not name organisms. Separating host, contaminant and unknown takes two indexes and two passes. No abundance report beyond a JSON summary. |
| **sylph** | Sample-level profiler: containment ANI and abundance from FracMinHash sketches. | Very small databases. Scales to many thousands of genomes. Reports ANI and effective coverage. Statistical correction for low coverage. | No read-level output. Sketching samples only part of the k-mers, so it has a detection floor at low coverage. Abundance is relative to the genomes detected. |
| **sourmash** | Sample-level containment of FracMinHash sketches (`gather`). | Very small sketches. Mature, well documented, with a broad set of commands. Works with large public sketch collections. | No read-level output. Results are shares of k-mers, not reads. A minimum-overlap threshold (`--threshold-bp`) sets the detection floor. |

Hyper-Gen was considered and left out. It sketches whole genomes to estimate
genome-to-genome ANI, like Mash or skani, and has no read classification or containment
mode.

### Feature grid

Features some of the tools have and others lack. ✓ present, ✗ absent, NA not applicable
(sylph and sourmash work at sample level, not per read).

| Feature | bycatch | Kraken2 | Kun-peng | deacon | sylph | sourmash |
|---|---|---|---|---|---|---|
| Names an organism for each read | ✓ | ✓ | ✓ | ✗ | NA | NA |
| Per-read output | ✓ | ✓ | ✓ | ✓ | ✗ | ✗ |
| Per-read threshold relative to read length | ✓ | ✓ | ✓ | ✓ | NA | NA |
| Places reads shared between genomes on a taxonomy (LCA) | ✗ ¹ | ✓ | ✓ | ✗ | NA | NA |
| Builds without a taxonomy | ✓ | ✗ | ✗ | ✓ | ✓ | ✓ |
| Writes host-depleted reads | ✓ | ✗ ² | ✗ ² | ✓ | ✗ | ✗ |
| Adds genomes without a full rebuild | ✓ | ✗ | ✗ | ✓ | ✓ | ✓ |
| Kraken-style report, for Kraken tooling | ✗ | ✓ | ✓ | ✗ | ✗ | ✗ |
| ANI estimate | ✗ | ✗ | ✗ | ✗ | ✓ | ✓ |
| Prebuilt databases | ✗ | ✓ | ✓ ³ | ✓ | ✓ | ✓ |

¹ One level only: optional user-defined groups collect k-mers their members share.
² `--classified-out` / `--unclassified-out` split reads by any hit or none, not by taxon.
KrakenTools extracts reads by taxon.
³ It converts Kraken2 databases (`kun_peng hashshard`).

### Gaps in existing tools, and what bycatch does about them

Features useful for contamination screening that none of the five other tools provide, or
that they provide only in part. Features one of them already has (a taxonomy and LCA,
host-depleted output, databases larger than RAM) are not gaps; they are in the feature grid
and the table above.

| Missing feature | Tools lacking it | bycatch | How |
|---|---|---|---|
| An answer from a sample of the reads, stopping once it is precise enough | all five: each reads or sketches every read (FastQ Screen, not in this table, screens a fixed `--subset` of reads) | Addressed | `--every N` samples across the whole file. `--precision` stops once the confidence interval is narrow enough. |
| A confidence interval on the contamination fraction | all five (sylph gives intervals on ANI, not on abundance) | Addressed | 95 % Wilson intervals on every organism and on total contamination. |
| An estimate corrected for PCR and optical duplicates | all five | Addressed | Duplicates are found from read starts. The design effect widens the interval. |
| A run-level view: background contamination, outlier samples, index hopping | all five: each sample is judged alone | Addressed | `bycatch run`: one matrix per run, with `background`, `elevated` and `index_hopping` flags. |
| A contamination figure relative to a declared host | Kraken2, Kun-peng, sylph, sourmash report taxa, not host versus contaminant; deacon reports host versus not, without names | Addressed | `--host` gives the contamination percent, its interval and the organisms behind it. |
| Reasons for unassigned reads | Kraken2, Kun-peng and deacon give one "unclassified" bucket; sylph and sourmash have no read level | Addressed | Separate `shared`, `adapter`, `low_complexity`, `weak`, `conflict` and `unmatched` categories, plus `--unmatched-out` for follow-up with BLAST. |
| A warning when hits pile up on a few markers (a conserved gene such as 16S, a repeat, an amplicon) | all five (KrakenUniq, not compared here, counts distinct k-mers) | Addressed | The `diversity` score and `low_diversity` note. |
| Host depletion and contaminant identification in one pass | deacon depletes without names; Kraken2 and Kun-peng name reads but need KrakenTools to extract them | Addressed | `--depleted-out` writes the non-host reads during the same scan that reports the organisms. |
| Flagging a close relative of a panel organism that is not in the panel | all five | Partly addressed | Reads are still called the nearest panel organism, but `marker_density` and `identity_est` show their lower marker density. There is no automatic flag: read length and sequencing errors shift the density too. |


## Mammalian-host benchmark (2026-12-08)

Full results, design and deviations: [bench/mammal/README.md](bench/mammal/README.md). The
protocol was committed before any tool ran ([bench/mammal/PROTOCOL.md](bench/mammal/PROTOCOL.md)).
bycatch is our own tool; read the results with that in mind.

**Design.**
- **Hosts and index:** GRCh38 and GRCm39, each with the same 44 bacteria (reagent, skin,
  cell-culture, mouse-facility and pathogen species), phiX and EBV.
- **Truth is provenance**, not an aligner. Host reads come from another individual or strain
  than the index, or from real runs. Bacterial reads come from other strains than the indexed
  one, from off-panel relatives, or from real NovaSeq isolate runs.
- **Settings.** Every tool is scored at its default and at one setting from its own docs,
  picked by one rule on seed-1 data and committed before the scored runs.
- **Lengths:** 2×150, and 2×50 cut from the same reads.

**Main results, 2×150, defaults** (picks in the README):

| Tool | False positives per million, simulated blank (human / mouse) | LoD, own rule, real mixes (human / mouse) | Uncontaminated mixes flagged, of 3 (human / mouse) | Classify 20 M pairs, 16 threads (human) | Peak RAM GB |
|---|---|---|---|---|---|
| bycatch | 0 / 0 | 1e-4 / 1e-5 | 0 / 0 | 36 s | 2.4 |
| deacon | 0 / 0 | 1e-5 / 1e-5 | 3 (EBV) / 0 | 30 s | 4.5 |
| BBSplit | 0 / 0 | 1e-3 / 1e-4 | 0 / 0 | 2.2 h | 45 |
| Kraken2 c0 | 1.2 / 26.8 | 1e-3 / 1e-5 | 0 / 3 | 82 s | 5.0 |
| Kun-peng c0 | 2.2 / 22.6 | 1e-3 / 1e-5 | 0 / 3 | 159 s | 10.3 |
| FastQ Screen | 8.8 / 2.0 | 1e-5 / 1e-5 | 3 / 3 | 2.1 h | 3.4 |
| sylph | – | not reached / not reached | 0 / 0 | over 1 h | 1.2 |
| sourmash | – | not reached / not reached | 0 / 0 | 13 min | 1.7 |

- **Mouse tuning.** On the mouse host, Kraken2 and Kun-peng reach the tuning cap of 2 per
  million only at confidence 0.5. Their LoD on real mixes is then 1e-3, and their macro F1
  at 1e-2 falls from 0.94 to 0.78–0.79.
- **Real blanks (BLAST-checked).** The real human blanks carry EBV, and the mouse blanks
  carry some real bacteria. After a BLAST check of the calls, every default tool makes at
  most 5 bacterial calls per million on them.
- **Uniform rule on in-silico draws.** For reads of an indexed species (another strain, or
  a real isolate), every tool detects 1e-5 to 3e-5. For an off-panel congener, bycatch needs
  1e-4 to 3e-4. BBSplit and FastQ Screen `sens` need 3e-5. Kraken2 and Kun-peng at confidence 0 need
  3e-5 on human and 1e-4 on mouse.
- **Fraction estimates at 1e-3**, on the two replicates whose isolate pool is clean:
  - Kraken2 and Kun-peng with Bracken are within 0–12 %.
  - bycatch's EM estimate is within 2–20 %.
  - sylph is within 10–31 %, and sourmash within 17–55 %.
- **Recall on real isolates.** Over the 35 real isolate pools (2×150), bycatch calls a
  median 84 % of pairs bacterial, against 88–90 % for Kraken2, Kun-peng, BBSplit and FastQ
  Screen. The gap is widest on divergent isolates. For *L. murinus*, bycatch calls 26 % of
  pairs and Kraken2 63 %. For *H. seropedicae*, bycatch calls 2 % and Kraken2 25 %.
- **Truth caveat.** Every tool leaves most of the *M. hyorhinis* isolate run unassigned
  (about 91 %). A BLAST check of such reads finds many that are low-complexity or not
  bacterial, so all tools' recall on that run is capped.

## RNA-seq and 16S amplicon benchmark (2026-12-19)

Full results, design and deviations: [bench/assays/README.md](bench/assays/README.md). The
protocol was committed before any tool ran ([bench/assays/PROTOCOL.md](bench/assays/PROTOCOL.md)).
Same 8 tools, index (GRCh38 + 44 bacteria + phiX + EBV) and settings as the mammalian-host
benchmark; nothing was re-tuned. bycatch is our own tool; read the results with that in mind.

- **Real blanks are not clean.** One whole-blood RNA-seq blank carries real *E. coli* at
  about 3,200 calls per million for every tool, and the 16S blanks are 16–51 % human. The
  pre-registered thresholds come from that blank, so the tools cannot be told apart on the
  uniform-rule LoD (all 3e-4, post hoc 1e-4 on a cleaner blank) or on fraction error.
- **Blank calls are real bacteria (BLAST-checked).** 290 of 300 checked calls on the three
  RNA-seq blanks hit a bacterium, none human; blank 1's are *E. coli*. So these blanks measure
  real contamination, not false calls. bycatch makes the fewest calls on them (1,211 per
  million, against 1,458–1,591 for the other per-read tools).
- **Naming a spiked species in real RNA-seq mixes at 1e-5** (6 mixes, RNA and WGS spikes):
  bycatch 6, Kraken2 5, Kun-peng c0 and BBSplit 4, FastQ Screen, sylph and sourmash 0.
  FastQ Screen needs 1e-3.
- **rRNA reads:** bycatch default names the species for 75 % of bacterial rRNA pairs, against
  82 % for Kraken2 and Kun-peng and under 20 % for FastQ Screen.
- ***Mycoplasma*-infected cells:** on a clean threshold (post hoc) every per-read tool finds
  the 3 *M. hominis* runs and no control. Kraken2, Kun-peng and BBSplit name *M. hominis*;
  bycatch finds about 2,200 pairs per run but marks them `low_diversity` and does not report
  them, because RNA reads pile onto few genes.
- **16S mock community (genus level):** bycatch default has precision 1.00 and recall 0.88,
  like Kraken2 (0.94 / 0.88) and Kun-peng; its composition is further off (L1 0.56 against
  0.40–0.42) unless `--min-frac 0`. sylph and sourmash find nothing in amplicons.
- **phiX in 16S:** every per-read tool but deacon detects 1e-4. bycatch's own rule misses
  phiX in 3 of 12 mixes, where it marks it `low_diversity`, though its estimate is right.
- **Fixed after this benchmark (2026-12-20):** bycatch now detects skewed samples. When the
  organism with the most fragments is itself low-diversity, it writes `# skewed_coverage` and
  no `low_diversity` notes. Re-run on the 34 *Mycoplasma*, RNA-seq blank, 16S and mock sets,
  every one is marked skewed and no row is flagged, *M. hominis* and phiX included; a human
  WGS sample (diversity 0.85) is unchanged. The results above are from before the fix.

## Public benchmark sets (2026-12-01)

[bench/public/](bench/public/README.md) holds four small sets (20,000 pairs each, yeast
host, 39 Mb panel) built only from public data, with their truth and every tool's expected
output committed. `bash bench/public/check.sh` reruns bycatch on them in about 40 s. They are
the only committed sets with real native 2×50 reads.

They still add two results to the mammalian benchmark (bycatch at 294d444):
- **Close relatives.** At its default, bycatch called *S. paradoxus* reads the host least
  often: 10 %, against 20–78 % for the other per-read tools.
- **Real 2×50 reads.** These are bycatch's weak spot: macro F1 0.62 (0.70 with
  `--window 11`), against 0.79–0.87 for the others.

## How the defaults were chosen: `--min-frac` and `--window`

Both come from post-hoc studies on the cod-host fair benchmark (2026-11-25). Each study
picked its value on one seed and checked it on fresh seeds.
- **`--min-frac 0.15`** (now the default). The top organism must hit at least 15 % of the
  pair's minimizers. It removed most host reads that were wrongly called contaminant at
  2×100 and 2×150. In the low mix at 2×150, the host false-positive rate fell from 0.035 %
  to 0.011 %, and contamination F1 rose from 0.75 to 0.88. The EM estimate applies the same
  test. In the mammalian benchmark, `--min-frac 0` was the tuned pick at 2×150: it scored
  F1 0.937 at 1e-3 against 0.924 (mouse tuning), with no blank false positives either way.
- **`--window 11` for short reads.** At 2×50, it recovered a third of the unassigned host
  reads and raised macro F1 by 0.01–0.03, for a 30 % larger index. The default stays 15. In
  the mammalian benchmark at 2×50, `--rescue` and `--window 11` tied (F1 0.876 at 1e-3 on both
  hosts), and `--rescue`, listed first, was picked.
- **`marker_density` and `identity_est`.** These columns ship without an automatic flag:
  read length and sequencing errors move them as much as a real strain difference does.

Full tables are in git history (see "Earlier benchmarks").

## Not benchmarked: tuna (k-mer counter, reviewed 2026-11-27)

[tuna](https://github.com/vicLeva/tuna) (C++20, GPL-3.0, v1.5.1) counts every canonical k-mer
in FASTA/FASTQ files and writes `kmer<TAB>count` as TSV or KFF. Its peers are KMC3 and FastK,
and those are the only tools its own benchmarks cover. It has no reference index, no read
assignment and no host or contaminant concept, so no metric in `bench/fair/PROTOCOL.md`
applies. It was not run.

Method: reads are cut into superkmers (runs of k-mers that share a random minimizer, found
with a two-stack sliding-window minimum). Superkmers go to partitions in memory or on disk.
Each partition is then counted in a hash table. The input parser is a C++ port of helicase.

What this offers bycatch:

- **Accuracy: nothing.** tuna makes no calls, so it has no rule for shared k-mers, host
  hits or off-panel reads.
- **Minimizers: nothing new.** bycatch already emits one minimizer per window run, which is
  the superkmer idea. Its monotone deque and tuna's two-stack minimum are both amortised
  O(1) per k-mer.
- **Partitioning: not needed.** tuna partitions because a full count table does not fit in
  RAM (its human-reads run used 707 GB of temporary disk). bycatch looks up only panel
  markers in a memory-mapped index, so it has no table to spill.
- **Parsing: no gain (profiled 2026-11-27).** On a 2.22 M-pair real lane with the 95-organism
  index, 16 threads, `--every 1`: reading, inflating and parsing both files alone takes
  0.8 s wall, on threads of its own, against 5.8 s for the full scan. A faster parser
  would not shorten the scan.
- **Where scan time goes** (one thread, 1 M pairs, warm index, 9.4 µs per pair):
  - index lookups: about 5.9 µs (63 %), about 210 ns per minimizer (27.7 per pair). Each
    lookup is two random reads into a 45.8 GB memory map, so this is memory and TLB
    latency.
  - minimizers: 2.9 µs (31 %), about 12 ns per k-mer.
  - duplicate key 0.35 µs, sort and dedup 0.15 µs, adapter check about 0.1 µs (it runs
    only for the 3.6 % of pairs with no index hit).
- **Batch-sorted lookups (tuna-style partitioning): unlikely to help.** A batch of 10,000
  pairs gives about 280,000 lookups spread over 45.8 GB, roughly one per 160 KB. They
  still land on separate pages.
- **Faster minimizers: little left without changing the scheme.** A fixed ring buffer and
  a byte lookup table in place of the `VecDeque` gave byte-identical reports. The
  single-thread scan went from 25.9 s to 25.2 s (3 %), and the 14-thread scan was
  unchanged (5.8–6.6 s for both, within noise). The rest of the cost is likely the
  unpredictable branch of the monotone queue and the hash. Only a branchless or SIMD
  scheme would remove it, and that would mean a new hash or canonical rule, and every
  index rebuilt.
- **Panel building: possible.** tuna could count k-mers in host read sets to find frequent
  host k-mers to drop from a panel. bycatch does not need this today.

## Per-read k-mer classifiers

These tools work like bycatch: they call each read from exact k-mer or minimizer hits. They
differ mainly in how they handle k-mers shared between genomes.

| Tool | How it differs from bycatch | Performance (approximate, published) |
|---|---|---|
| Kraken2 (Wood 2019) | Minimizers (k = 35, ℓ = 31, spaced seeds) in a compact probabilistic hash table. A k-mer shared by several genomes goes to their lowest common ancestor (LCA) in a taxonomy, not to a single `shared` tag. Reads are assigned along the root-to-leaf path, with a `--confidence` threshold. | Very fast, millions of reads per minute, multithreaded. Standard database about 50–100 GB, or capped at 8/16 GB with lower sensitivity. Hash collisions cause a small false-positive rate. Many false positives at low abundance unless `--confidence` is about 0.1 or higher. |
| KrakenUniq (Breitwieser 2018) | Kraken 1 exact k-mers, plus a HyperLogLog count of distinct k-mers per taxon. This is the same idea as bycatch's `distinct_markers` and `diversity`. | Its distinct-k-mer count is the standard published way to reject 16S and repeat artefacts. Exact database, so large (about 1 byte per base or more). Slower than Kraken2. |
| Bracken (Lu 2017) | Runs after Kraken2. A Bayesian step moves reads stuck at higher taxonomy levels down to species. | Better species-level abundance than raw Kraken output. bycatch's EM estimate (`em_percent`) shares out `weak` and `conflict` reads, but not `shared` reads. |
| CLARK (Ounit 2015) | Keeps only discriminative k-mers per target and deletes shared ones. | Precise, but needs a lot of RAM. bycatch keeps shared k-mers, so common sequence is not mistaken for absent sequence. |
| ganon / ganon2 (Piro 2020, 2024) | Interleaved Bloom filters plus minimizers. Shared k-mers are resolved by a re-assignment step (EM-like) instead of LCA. | Smaller indexes and faster builds than Kraken2, with similar precision. Suited to frequent RefSeq updates. |
| Taxor, KMCP, Metabuli | Taxor uses a hierarchical interleaved Bloom filter (HIBF). KMCP checks k-mer coverage across genome chunks, close to bycatch's diversity check. Metabuli also matches amino acids, for divergent organisms. | KMCP is strong on low-abundance precision. Metabuli helps when the contaminant is a different strain or species from the reference. |

## FM-index and alignment tools

These tools tolerate more sequence divergence than exact 27-mers, at a cost in speed or
index size.

| Tool | How it differs from bycatch | Performance (approximate, published) |
|---|---|---|
| Centrifuge / Centrifuger (Kim 2016, Song 2024) | BWT/FM-index with variable-length exact matches, not a fixed k. Genomes are compressed against each other. | Index about 4–10× smaller than Kraken. Somewhat more tolerant of divergence. Slower per read. Centrifuger fixes most of Centrifuge's speed and precision problems. |
| FastQ Screen, BBSplit | Align reads with Bowtie2 or BBMap against each genome. | Tolerant of divergence: BBSplit has the best macro F1 on the public 2×50 tiers and flags off-panel congeners at 3e-5 in the mammalian benchmark. That tolerance also calls close relatives the host (BBSplit 78 % of *S. paradoxus* pairs, FastQ Screen 46 %; bycatch 10 %). Measured against a human index (20 M pairs, 16 threads): FastQ Screen 2.1 h and BBSplit 2.2 h with 45 GB RAM, against 36 s for bycatch. FastQ Screen flagged every uncontaminated real human and mouse mix. |
| NCBI FCS-GX (Astashyn 2024) | Built to screen assemblies, not reads. Very large multi-kingdom database (about 470 GB). | Strongest published taxonomy-wide contamination screen, but too heavy for routine read QC. |

## Sketch and abundance tools

These tools give a presence and abundance profile per sample, with no per-read calls.

| Tool | How it differs from bycatch | Performance (approximate, published) |
|---|---|---|
| sylph (Shaw & Yu 2024) | FracMinHash (c ≈ 200). Containment ANI is corrected statistically for low coverage. | Indexes of tens to hundreds of MB. Very fast with a microbial database, and reports an ANI estimate. With a mammalian host in its database it is slow: `profile` used one CPU and took about 50 min for 2 M pairs. It detected contaminants only at 1e-3 in the mammalian benchmark. |
| sourmash gather, Mash screen | FracMinHash or MinHash containment against reference sketches. | Small and fast. No read-level output and no per-read evidence. |


## Where bycatch stands

For a fixed list of up to 1023 genomes and groups, bycatch is exact, lean and needs no
taxonomy. Its index for GRCh38 plus 46 panel sequences is 2.4 GB and builds in 77 s. Its
95-organism index (about 119 Gb of sequence) is 45.8 GB (PERFORMANCE.md, measured 2026-11).
It is the most cautious tool: it makes the fewest false calls, on a host and on relatives
not in the panel. It falls behind on divergent contaminants, short reads, scale and ANI-style
statistics.

**What bycatch does better**

- **No false calls on a clean host, at the default.** Measured on simulated human and mouse
  blanks (0 per million), and on real human blanks.
- **Low-level detection without false flags.** On real mouse mixes it detected 1e-5 and
  flagged no uncontaminated mix. On human it detected 1e-4. Tools that detected 1e-5 on
  human also flagged every uncontaminated mix.
- **Fast against a mammalian host:** 20 M pairs in 36 s with 2.4 GB RAM. Only deacon is as
  fast, and deacon does not name organisms.
- **Exact matches,** so no hash false positives (unlike Kraken2), and an explicit `shared`
  category instead of a taxonomy.
- **Close relatives not in the panel** are rarely called the host or a panel organism
  (public sets: *S. paradoxus* called host 10 %, against 20–78 % for the other per-read
  tools at their defaults).
- **The `diversity` flag** does what KrakenUniq's distinct-k-mer count does.
- **A memory-mapped index** shared by all scans running at once.
- **`--every N` sampling** over the whole file. Of the tools above, only FastQ Screen samples
  (`--subset`, a fixed number of reads).
- **Run-level QC (`bycatch run`):** one matrix for all samples of a run, with flags for:
  - background contamination (present in most samples, as in decontam's prevalence idea)
  - samples well above the run median
  - possible index hopping from a sample on the same lane

  The classifiers above report each sample alone, and decontam needs a separate step and
  negative controls.
- **Reasons for unassigned reads:** `adapter` and `low_complexity` categories, and
  `--unmatched-out` for the rest, instead of one bucket of unclassified reads.
- **Confidence intervals** corrected for PCR and optical duplicates (design effect), and
  `--precision` to stop reading once the contamination is known well enough.
- **`bycatch add`** merges new genomes into an existing index without rereading the old ones;
  Kraken2 rebuilds its whole database.
- **MultiQC** custom-content files from `scan --mqc` and `run`.
- **`--depleted-out`** writes host-depleted FASTQ during the same scan that names the
  contaminants. deacon depletes without names, and Kraken2 needs KrakenTools to extract
  reads.

**What published tools do better**

- **Divergent contaminants.** Exact 27-mers miss reads from a strain that differs from the
  reference. Kraken2, Kun-peng and the aligners called a median 88–90 % of real isolate
  pairs bacterial, against bycatch's 84 % (mammalian benchmark). They also flag off-panel
  congeners at 3e-5 to 1e-4, where bycatch needs 1e-4 to 3e-4. See "Improving accuracy" below.
- **Short reads.** At 2×50 bycatch's macro F1 falls to 0.81 (0.87 with `--rescue`), against
  0.90–0.94 for the per-read tools in the mammalian benchmark. On real native 2×50 reads
  (public Tier 2b) it is 0.62, or 0.70 with `--window 11`, against 0.79–0.87.
- **Abundance.** Kraken2 and Kun-peng with Bracken estimated a 1e-3 spike within 0–12 %,
  bycatch's EM within 2–20 %.
- **Hierarchy.** Kraken2 and Bracken assign reads shared within a genus to the genus.
  bycatch does so only for groups named in the genome list; other shared reads stay `shared`.
- **Scale.** sylph or ganon handle thousands of genomes. bycatch is limited to 1023
  organisms and groups, and an index that fits in RAM.
- **Statistics.** sylph reports ANI and coverage. bycatch reports 95 % Wilson intervals and
  a Bracken-like EM estimate for `weak` and `conflict` reads ([METHOD.md](METHOD.md)), but
  it does not redistribute `shared` reads.

### Improving accuracy (item 1 implemented as `--rescue`, the rest suggestions)

bycatch's misses come from exact matching of a few minimizers per read. They hurt most
with divergent strains and 50-nt reads. The suggestions below trade some speed for recall
and keep the caution with close relatives. The numbers come from an offline prototype run
on 2026-11-30. It reimplements bycatch's minimizers and call rule, and it reproduces
bycatch's own call on every one of 2,000–3,000 checked pairs per set. Recall here is the
share of in-panel pairs called the right organism.

1. **Rescue pass, opt-in: implemented as `--rescue`** (off by default,
   [METHOD.md](METHOD.md#3-deciding-the-reads-category)). For pairs left `weak`,
   `conflict` or `unmatched` (in the code also `adapter` and `low_complexity`), look up
   every canonical 27-mer of the pair, not only its minimizers. Then apply the same call
   rule, with the `min_frac` denominator still the pair's minimizer count. The code matches
   the prototype on all 12,898 second-pass pairs of the public sets.

   | Set (public, panel A) | Pairs rescanned | Recall before → after | Cost on this set |
   |---|---|---|---|
   | Tier 1, 2×150 | 5.0 % | 0.848 → 0.861 | 1.24× |
   | Tier 2a, 2×101 real | 5.7 % | 0.724 → 0.756 | 1.32× |
   | Tier 2b, 2×50 real | 13.2 % | 0.481 → 0.582 | 1.68× |
   | Tier 2c, 2×50 NovaSeq | 18.7 % | 0.676 → 0.748 | 1.91× |

   - No in-panel pair was called the wrong organism, and no host pair a contaminant.
   - 0.3–1.8 % of off-panel pairs were newly named.
   - Measured cost on a real 2×150 cod lane (95-organism index, 16 threads): 1.16×
     (5.7 s against 4.9 s). The prototype had estimated about 1.3×.
   - Rescued hits stay out of `distinct_markers`, `diversity`, `marker_density` and
     `identity_est`, which assume minimizer sampling.
   - On 2×50 data its gain overlaps with `--window 11`: Tier 2b in-panel recall is 0.570
     with `--window 11` alone and 0.616 with both.
2. **`--window 11` for reads of 60 nt or less.** It needs no code. Public Tier 2b macro F1
   goes 0.616 → 0.700, and host pairs lost 7.4 → 4.5 %. The cost is about 30 % more index.
   - A small addition would help: `scan` warns when the reads are short (median ≤ 60 nt)
     and the index has w = 15.
3. **Several strains per species, in one group** (third column of the genome list). Reads of
   a divergent strain then match a closer reference, at no scan cost, while relatives in
   other groups stay apart. This needs a test first. Good cases: *B. subtilis* in Tier 2a
   (recall 0.38) and *L. monocytogenes*, each with strains other than the read sources.
4. **Later: verify candidates instead of enumerating mismatches.** Align a `weak` pair to its
   one candidate organism, and accept the call only above an identity floor (for example
   97 %). This costs microseconds per pair, but it needs the genome sequences next to the
   index.
5. **Not recommended: matches with one mismatch.** Looking up all 1-substitution variants
   of every k-mer recovers the most (Tier 2a 0.72 → 0.87), but it costs 20–70× in scan
   time. It also calls about 58 % of *S. paradoxus* pairs host, against 10 % now, which
   gives up bycatch's main advantage.


## Sources and caveats

The figures for the published tools in "Per-read k-mer classifiers", "FM-index and alignment
tools" and "Sketch and abundance tools" are approximate. They come from memory of the papers
cited, which were not opened or checked for this document. The figures for bycatch come from
[README.md](README.md), [METHOD.md](METHOD.md) and [PERFORMANCE.md](PERFORMANCE.md).

Kraken2, Kun-peng, deacon, sylph, sourmash, FastQ Screen and BBSplit were measured on
bycatch's data in the mammalian benchmark and on the public sets. The other tools were not
measured.

## Earlier benchmarks

These sections were removed on 2026-12-08, because the mammalian benchmark covers the same
tools and questions with the current bycatch. Their full text is at commit 6716d86.
- **Fair benchmark: cod-host panel (2026-11-24).** This was a pre-registered, 6-tool run on
  a 10-genome cod-host panel, with ART reads ([bench/fair/PROTOCOL.md](bench/fair/PROTOCOL.md)).
  Its per-mix tables, resources and deviations were removed. Its post-hoc `--min-frac` and
  `--window` studies are summarised above.
- **Measured head-to-head: Kraken2 and sourmash (2026-11-21).**
- **Measured head-to-head: Rust tools (2026-11-23):** deacon, Kun-peng and sylph.
