# How bycatch works

How the reference index is built and how reads are classified. Usage is in
[README.md](README.md), output files in [OUTPUT.md](OUTPUT.md).

## How the reference index is built

The index is one sorted array of entries. Each entry holds a 27-base k-mer and
the organism it belongs to, or a tag saying it belongs to several organisms. A prefix
table says where the k-mers starting with each bit prefix begin in that array.

### 1. From sequence to k-mers

Each genome is read record by record (`needletail`; gzip detected automatically).

- **Encoding.** Each base becomes 2 bits: A = 0, C = 1, G = 2, T = 3. Lowercase
  (soft-masked) bases count as normal bases, so repeats are kept.
- **Breaks.** Any other character (`N`, IUPAC codes) ends the current stretch. No
  k-mer spans it.
- **k-mers.** Every 27-base window is a k-mer: 54 bits. k = 27 is long enough to be
  specific in genomes of several Gb, and leaves 8 bits of a `u64` for the organism id.
- **Canonical form.** The k-mer and its reverse complement are both computed while
  sliding along the sequence; the numerically smaller one is used. A read from either
  strand therefore gives the same k-mers as the genome.

### 2. Minimizers: keeping about 1 k-mer in 8

Storing every k-mer would need ~24 GB per human genome. Instead only **window
minimizers** are kept:

- Each k-mer gets a hash: the splitmix64 finalizer of its 54-bit value. The hash is
  bijective (no two k-mers share a hash) and spreads values evenly, so `AAAA…`-like
  k-mers are not favoured the way they would be by plain numeric order.
- For every run of **w = 15 consecutive k-mers** (the default; `build --window` takes
  5–31 and the `.meta` file records it) the one with the smallest hash is selected.
  Neighbouring windows usually pick the same k-mer, so on average about 2/(w+1) ≈ 1
  k-mer in 8 is kept.
- Guarantee: any stretch of k + w − 1 = **41 bases** selects one k-mer, and a read
  covering the same 41 bases selects the same one. Reads and genome therefore always
  meet on the same k-mers. If the selected k-mer is low-complexity (below) it is
  dropped and no other takes its place, so such a stretch keeps none.
- A stretch between two `N`s that is shorter than one full window (27–40 bases) still
  contributes its single best k-mer.
- The minimum over a sliding window is kept in a monotone queue, so each base costs
  constant time.

### 3. Low-complexity filter

A selected k-mer is dropped if it contains **fewer than 8 different 3-mers** (out of
the 25 it holds). This removes homopolymers (`AAAA…`, NovaSeq poly-G) and short
tandem repeats (`ACACAC…`), which occur in every genome and in sequencing artefacts.

The same function (`kmer::minimizers`) is used for genomes and reads. If the two ever
disagreed, reads would look for k-mers the index never stored.

### 4. One sorted run per genome

For each genome, all minimizers go into one array, which is sorted (in parallel) and
deduplicated. A k-mer that occurs many times in one genome (a repeat) is now stored once.
The run is written to a temporary file `<out>.tmpN`. At most `--jobs` genomes are
in memory at once, so peak RAM depends on the largest genomes, not on how many there are.

### 5. Merge: unique markers and shared k-mers

The per-genome runs are merged in one pass (a k-way merge with a heap, reading every
run in order). For each distinct k-mer:

- found in **one** genome: entry `kmer | organism_id`. This is a **marker** of
  that organism.
- found in **two or more** genomes of **one group**: entry `kmer | group_id`, a marker
  of that group. Group ids follow the organism ids.
- found in **two or more** genomes otherwise: one entry `kmer | all-ones id`, the
  **shared** tag (255 with 8 id bits; [section 6](#6-entry-layout-and-prefix-table) says how many id bits an index uses).

Shared entries are kept rather than deleted, so the scan can tell "sequence common to
several references" apart from "sequence in none".

This step removes the effect of conserved and contaminating sequence inside the
references themselves: a gene conserved between mouse and human, or PhiX left over in
a bacterial assembly, becomes `shared` and counts for nobody.

### 6. Entry layout and prefix table

The 54-bit k-mer is split into a **prefix** (its top P bits) and the rest. Because the
entries are sorted, all k-mers with the same prefix sit next to each other; the prefix
table stores where each group starts.

- **Large indexes**: the organism id takes only the bits the organism and group count
  needs, I = ⌈log₂(organisms + groups + 1)⌉ (7 for 95, 5 for 23; the all-ones id is
  `shared`), and P = 22 + I. The prefix is no longer stored in the entry, so an entry
  holds the remaining 32 − I k-mer bits and the id: **4 bytes**. The table has 2ᴾ + 1
  offsets of 4 bytes: 2 GB for P = 29, 4 GB for P = 30 (8 id bits, 128 organisms or
  more). Used from 2ᴾ entries on, where table + 4 bytes per entry beats 8 bytes per entry
  (counted before merging, so k-mers shared by several genomes count once per genome).
  Every id bit saved halves the table; entries stay 4 bytes and lookups return the same
  results. Indexes built with P = 30 before this still load; `bycatch repack` converts them.
- **Smaller indexes**: P is chosen so there are about 8 entries per prefix, and entries
  keep the full k-mer: `kmer << 8 | id`, **8 bytes**. The table is about 1/16 of the
  entries' size and only speeds up lookups.
- **Over 255 organisms and groups**: the compact table would need 2³¹ slots or more
  (8 GB), so entries keep the full k-mer with I = 9 or 10 id bits, `kmer << I | id`,
  **8 bytes**, plus the small table, capped at P = 30. Up to 1023 organisms and groups. Such an index takes
  about twice the bytes per entry of a compact one. Indexes up to 255 are unchanged.

Offsets are stored as 32-bit values plus one 64-bit base per block of 2¹⁶ prefixes, so
indexes with more than 2³² entries still work with a 4 GB table.

For the 23-genome index (2.77 G entries) this gave 11.1 GB of entries + 4.3 GB of table
= 15.4 GB with P = 30, against 22.2 GB with 8-byte entries (−31 %); with 5 id bits
(P = 27) the table is 0.54 GB, ~11.6 GB in all (not measured). Classification is unchanged: the
same k-mers are stored with the same ids, in the same order, and reports on 16 real lane
pairs were byte-identical with both layouts.

The table also makes scans faster. Before, each lookup was a binary search over all
2.77 G entries, about 31 steps, each a likely cache miss. Now one table read narrows it to
a group of about 2–3 entries. On one paired-end lane pair (~660 Mb):

| Index | `--every 50` | `--every 1` |
|---|---|---|
| 8-byte entries, no table | 7.2 s | 196 s |
| 4-byte entries + prefix table | 3.5 s | 53 s |

Index size scales as a fixed table (2.15 GB for 65 to 127 organisms) plus 0.35 bytes per
base of genome, so about 145 Gb of genomes fit in the 55 GB of free RAM on the test
machine (75 Gb with 8-byte entries).
Details in [PERFORMANCE.md](PERFORMANCE.md).

### 7. Output files

- `<out>.kmers`: the sorted entries as raw 4- or 8-byte integers, nothing else (native
  byte order, so build and scan on the same kind of machine).
- `<out>.table`: the block bases (u64), then one u32 offset per prefix.
- `<out>.meta`: text. First line `contam2	27	w	P	B` (format, k, w, prefix bits,
  bytes per entry). Then one line per organism: `name	total_minimizers	unique_markers`.
  The organism id is the line order. With groups or over 255 ids the first line is
  `contam3	27	w	P	B	I` (I id bits), organism lines get a 4th column (their group,
  or `-`), and each group follows as a line `name	0	unique_markers	@group`; group ids
  continue the line order.

Indexes from earlier versions (`contam1`: 8-byte entries, no `.table` file) still load
and give the same results, but have no prefix table, so lookups are slower.

At the end `build` prints each organism's unique fraction. Below 0.5 it prints
`WARNING: low, reduced sensitivity`: the organism shares most of its k-mers with
another genome in the list (typically two strains of one species), and few of its reads
will be assigned. Members of a group usually get the warning too, by design: k-mers they
share with the rest of their group are the group's markers, not theirs.

Before taking minimizers, `build` and `add` set adapter sequence in the genomes to N: every
17-mer of the scanner's adapter list (see [Adapters, duplicates and the EM step](#5-adapters-duplicates-and-the-em-step)), widened by 16 bases on each side to
catch shorter remnants. Some assemblies still carry adapter at their ends (about 20 RefSeq
phage records, the *Picea abies* assembly); left in, they pulled adapter read-through reads to
that genome, and host reads with read-through became `conflict`.

## How reads are searched and classified

### 1. Reading and sampling

- The index file is memory-mapped, not loaded. Pages are read from disk on first use
  and stay in the page cache, shared by every scan running at the same time.
- Keep the index off encrypted home folders (ecryptfs): they cache every page twice,
  encrypted and decrypted, so a 48 GB index never stays in a 61 GB machine's page cache.
  A full scan of one lane took 966 s from there and 37.6 s from `/var/tmp`; with the
  index and the input warm in page cache, 3.3 s today (see [PERFORMANCE.md](PERFORMANCE.md)).
  FASTQ input is read once, front to back, so it can stay in the encrypted home.
- BGZF input (blocked gzip, bcl-convert's default) is inflated in parallel: batches of
  256 blocks on a quarter of `--threads` (1 to 4) per file, each block checked against its
  CRC32. Plain gzip, plain text and stdin are read as one stream.
- R1 is read in full on its own thread. Only record 1, 1 + N, 1 + 2N, … is classified
  (`--every N`); the rest is decompressed and skipped. Taking every Nth read, not the
  first reads, means every part of the run (all tiles, all of the file) is represented.
- With R2, a second thread reads R2 and passes on only the sequences of the same
  record numbers. R1 and R2 must have the same number of records; otherwise the scan
  stops with an error.
- The sampled fragments go in batches of 4,096 to a pool of `--threads` classifier
  threads, while the reader goes on decompressing. Results are folded in input order,
  so the report and the `--reads` file are the same with any number of threads.
- With `--max-reads M` the scan stops when the file has an (M+1)-th fragment to
  sample, so it reads about M × N records instead of the whole file. R2 is not read
  further, and the R1/R2 record counts are not compared; the same holds when
  `--precision` stops the scan. If the file ends first, nothing was cut short: the
  counts are compared and the report is the same as without the limit. The sample then comes from the start of the file
  only (the first tiles of the flow cell), not from all of it: prefer a larger N with no
  limit when the whole run must be represented.

### 2. Looking up k-mers

For a sampled read (or pair):

1. Compute its minimizers with the same function as the build. For a pair, the
   minimizers of R1 and R2 are pooled and duplicates removed, so the pair is one fragment.
2. Look up each minimizer: its top P bits pick a slot in the prefix table, which gives
   the start and end of that prefix's group of entries (a few entries on average). A
   binary search inside the group compares the stored k-mer bits. Each lookup gives one of:
   - not found;
   - `shared`;
   - a marker of organism X, plus its position in the index.
3. Count marker hits per organism, and the number of shared hits.

### 3. Deciding the read's category

| Condition | Category |
|---|---|
| no hit, but an adapter 17-mer anywhere in the read or mate | `adapter` |
| no hit and no minimizer at all (poly-G, simple repeats, shorter than 27 bp, mostly `N`) | `low_complexity` |
| no hit otherwise | `unmatched` |
| only `shared` hits | `shared` |
| top organism has **≥ 2** marker hits **and ≥ 90 %** of all marker hits **and** hits at least `--min-frac` (default 15 %) of the fragment's minimizers; its group's markers count with it toward the 90 %; a tie for top organism assigns neither | that organism |
| otherwise, a group's markers plus its members' pass the same three tests | that group |
| markers of one organism only (and/or its group's), or of one group only, but too few hits for the rules above | `weak` |
| anything else (markers of several organisms, or of an organism and another group) | `conflict` |

Shared hits never vote. Two hits are required because one k-mer can match by chance or
through a single sequencing error. The 90 % rule tolerates an odd marker from another
organism (an error creating a k-mer that exists elsewhere) without letting a chimera be
assigned. The same rule works for long reads: they lose k-mers to errors but have
hundreds of minimizers.

The 2-hit floor does not grow with read length. A 2×150 host read has ~25 minimizers,
and about 3 in 10,000 hit 2 stray markers of another organism and no host marker. Their
other minimizers match nothing, or only `shared` k-mers, so the 90 % rule does not stop
them. `--min-frac` also asks for a share of the fragment's minimizers, as Kraken2's
`--confidence` does. On simulated cod reads those false calls hit a median 11–18 % of
their minimizers, and true contaminant reads 83–88 %. The default 0.15 was picked on one
simulated set and checked on fresh ones ([COMPARISON.md](COMPARISON.md), "How the defaults were chosen"). `--min-frac 0` gives
the rule of earlier versions.

**`--rescue` (off by default).** A fragment the rules above leave `weak`, `conflict`,
`unmatched`, `adapter` or `low_complexity` gets a second look. Every canonical 27-mer of
the read and its mate is looked up, not only the minimizers. Low-complexity k-mers are
still dropped. A read error or a divergent strain shifts which k-mers are minimizers, but
the index markers can still sit among the read's other k-mers. The same rules then decide,
and the `--min-frac` denominator stays the fragment's minimizer count, so the bar does not
move. `shared` fragments are not looked at again.

Only the category changes. The marker columns, the divergence estimate and EM's error
rate keep their first-pass inputs, because a rescued fragment's hits count k-mers, not
minimizers.

What it changed:
- **Public sets** (`bench/public/`, panel A): in-panel recall rose by 0.013–0.10. The gain
  was largest on real 2×50 reads, 0.481 to 0.582. No host pair was called a contaminant
  and no contaminant was misnamed. 0.3–1.8 % of off-panel pairs got a panel organism's
  name, against 18.8 % for a 1-mismatch search.
- **Real cod lane** (2.22 M pairs, 95-organism index): scan time was 1.16× (5.7 s against
  4.9 s at 16 threads). `weak` fell from 3.0 % to 2.6 % of pairs and `conflict` from 1.7 %
  to 1.6 %. Most rescued pairs went to cod, and 452 to other organisms. That doubled the
  reported contamination, from 0.019 % to 0.040 %. The lane has no truth, so the share of
  those 452 that are real is not known.
- **Mammalian-host benchmark** (`bench/mammal/`, 2×50 reads cut from 2×150): host reads
  called host rose from 96.2 % to 98.8 % (human) and from 94.4 % to 97.9 % (mouse). Macro
  F1 at 1e-2 rose from 0.813 to 0.870. No host pair of the 5 M-pair simulated blanks was
  called bacterial, with or without it. It was the tuned pick at 2×50 on both hosts.

The result is a fraction of **fragments**. A 3 Gb genome does not count more than a
5 Mb genome because it has more k-mers; each read is judged on its own.

### 4. Distinct markers and the `low_diversity` flag

For every marker hit, the scan also records whether that index position was hit before
(one bit per index entry). This gives, per organism, the number of **distinct** markers hit.

Reads from a real genome spread over many different markers. Reads from a conserved gene
of an organism that is not in the index (e.g. a 16S rRNA amplicon matching *E. coli*), or
from one repeated region, hit the same few markers again and again.

The `diversity` column compares the two:

```math
\text{diversity} = \frac{\text{distinct}}{\text{markers} \times \left(1 - e^{-\text{hits} / \text{markers}}\right)}
```

The denominator is the number of distinct markers expected if the same number of hits
fell uniformly over the organism's markers. Real genomes measured 0.59–1.0; 16S artefacts
0.005–0.16. With at least 20 hits and diversity below 0.25, the organism's row gets the
note `low_diversity`. Heavy PCR duplication can also cause it, so the note means
"check this", not "false".

**Skewed samples.** In RNA-seq (expression) and amplicon data, real organisms pile up on few
markers too, so the note would mark them as well. If the organism with the most fragments
(usually the host) is itself below 0.25, the whole sample has skewed coverage: no row gets
`low_diversity`, and the report gets the trailing line `# skewed_coverage` with that
organism's diversity. Measured on public data: RNA-seq hosts 0.07–0.22, 16S amplicon samples
0.000–0.06, a human WGS sample 0.85. There, judge a call by its share and by a blank, not by
the note. `identity_est` does not separate the two cases: on conserved genes it is low for
real organisms too (0.935–0.985 for the ZymoBIOMICS members on 16S, 0.937–0.976 for off-mock calls).

### 5. Adapters, duplicates and the EM step

`adapter` looks for every 17-mer (not only minimizers) of reads with no other hit in a
built-in list: Illumina TruSeq read 1 and 2 and the P5 side, Nextera read 1 and 2 and the
mosaic end, the P5 and P7 flow-cell ends, MGI read 1 and 2. Exact matches only, so an insert
must leave at least 17 adapter bases in the read (insert ≤ 133 bp for 150 bp reads).

**Duplicates.** PCR and optical duplicates are copies of one molecule, so they carry less
information than independent reads. Sampled fragments are grouped by a hash of the first
32 bases of the read and of its mate, leaving out `adapter` fragments (dimers all start
alike) and fragments whose read or mate starts with a low-complexity 27-mer such as (GT)n;
D from the rest applies to all; with cluster sizes m, the design effect is
$D = \sum m^2 / \sum m$ (1 without duplicates, 2 if every fragment is there twice), and the interval
uses n / D fragments. At `--every 50` two copies are rarely both sampled, so D stays near 1:
sampling already removes most of the duplication. Above 2 M distinct keys only a hash
fraction of the clusters is kept, which bounds memory and keeps D unbiased. Errors in the
first 32 bases split a cluster, so D is a slight underestimate.

**EM step.** `conflict` fragments are split between the organisms they hit, in
proportion to abundance, as Bracken does for Kraken. Each marker hit of a fragment from
organism g is taken to be a marker of g with probability 1 − ε, else of another organism;
ε is the share of off-target hits among strictly assigned fragments (clamped to
0.0001–0.5). Only organisms with at least 2 hits in the fragment, and at least
`--min-frac` of its minimizers, are candidates, so host reads with a few stray markers stay
unassigned. A `weak` fragment never has a candidate (one that did would have been assigned
by the strict rule), so `weak` reads are not moved either; `shared` and `unmatched` fragments are not moved. On
simulated 150 nt reads (10 genomes) it cut the largest error from −0.13 to −0.07
percentage points. On a real cod lane it raised every trace organism about 1.6×; there
is no truth to tell whether that is closer. Without the 2-hit filter it raised them up to
15×, from 1-hit reads that are most likely noise. EM stops after 1000 rounds or when no organism's share moves by 10⁻¹²; it
normally settles long before. Treat `em_percent` as a second
estimate; the strict columns are unchanged.
