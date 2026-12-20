# bycatch: performance, caveats, limits and ways to scale

All numbers were measured on one laptop (8 cores / 16 threads, 61.9 GiB RAM, NVMe disk;
full details in [HARDWARE.md](HARDWARE.md))
with the current design: canonical 27-mers, window minimizers with w = 15, and a
memory-mapped, sorted index with a prefix table (4-byte entries for large indexes,
8-byte entries below). Rows marked *8-byte* were measured before the
compact layout existed.

The newest figures come from the mammalian-host benchmark (2026-12-08, bycatch 294d444,
[bench/mammal/README.md](bench/mammal/README.md)). Older figures keep the date they were
measured.

## 1. Measured performance

### Index build

Mammalian-host benchmark indexes (2026-12-08; host plus 44 bacteria, phiX and EBV;
`--jobs 4`; `bench/mammal/build_resources.tsv`):

| Index | Total size | Index size | Build time | Peak RAM |
|---|---|---|---|---|
| GRCh38 + panel, w = 15 | ~3.3 Gb | **2.38 GB** | 77 s | 3.3 GB |
| GRCh38 + panel, w = 11 | ~3.3 Gb | 2.81 GB | 83 s | 4.2 GB |
| GRCm39 + panel, w = 15 | ~2.9 Gb | **2.23 GB** | 71 s | 3.0 GB |
| GRCm39 + panel, w = 11 | ~2.9 Gb | 2.61 GB | 74 s | 3.7 GB |

Earlier indexes:

| Index | Genomes | Total size | Index size | Build time | Peak RAM |
|---|---|---|---|---|---|
| `real4` (8-byte) | human, mouse, *E. coli*, PhiX | ~5.8 Gb | 4.6 GB | 55 s | 7.9 GB (old in-memory build) |
| `real10` (8-byte) | 10 genomes, 3 mammals | ~9 Gb | 7.4 GB | 90 s | 8.1 GB (11.3 GB with the old build) |
| `all23` (8-byte) | 23 genomes, 13 of them ≥ 1 Gb | 31.4 Gb | 22.2 GB | 324 s | 14.2 GB (the old build would have needed ~46 GB) |
| `all23c` (compact) | same 23 genomes | 31.4 Gb | **15.4 GB** (11.1 GB entries + 4.3 GB table) | 333 s | 14.1 GB |
| `count3` (compact, adapter-masked) | 95 organisms: 23 above, 50 from a run's organism list, 11 microbes, 16 class representatives, RefSeq viruses (the lists overlap) | ~119 Gb | **47.9 GB** (43.6 GB entries + 4.3 GB table) | 49 min (`--jobs 3`) | 13.6 GB |
| `count3r` (`count3` repacked, 7 id bits) | same 95 | ~119 Gb | **45.8 GB** (43.6 GB entries + 2.15 GB table) | 3.5 min (`repack`) | 46.8 GB RSS, mostly the mapped old index |

- Index size grows **linearly** with total genome size: 0.06–0.12 minimizers per base.
  With 4-byte entries that is **0.35 bytes per base** plus a fixed table of 2ᴵ × 16.8 MB for
  I id bits, I being the bit length of the number of organisms plus groups (2.15 GB for
  64–127, 4.3 GB for 128–255; above 255, and for small indexes, entries are 8 bytes with a
  small table; `all23c` was built with 4.3 GB, 0.49 bytes per base overall); with 8-byte
  entries it was 0.71 bytes per base
  (2.77 G entries for 31.4 Gb). `count3` measured 0.37 bytes per base of entries.
- Repeat-rich genomes cost less per base, because a repeated k-mer is stored once:
  common toad 0.058 and nettle 0.064 minimizers per base, against about 0.10 for mammals.
- Shared entries are rare between different species: 35 M of 2.77 G entries (1.3 %).
  Every genome in `all23` keeps ≥ 90 % unique markers (the two songbirds are lowest, at 0.91).
  Not so within a family: in `count3`, grey and ringed seal kept 0.11, goat, sheep and muskox
  0.30–0.32, four birds-of-paradise 0.20–0.26; grouped under one name each they keep 0.66–0.88.
  Pairs such as cat and lion, dog and arctic fox, moose and reindeer still keep only 0.46–0.51.
- Peak build RAM depends on `--jobs` × the largest genomes being processed at once,
  not on the total. The build also writes temporary run files (`<out>.tmpN`) about as
  large as the final index, and deletes them at the end.

### Scan

Mammalian-host benchmark (2026-12-08): 20 M real 2×150 pairs (a human or mouse WGS run with a
1e-3 bacterial spike), `--every 1`, warm cache, w = 15 index above; 16-thread values are
medians of 3 (`bench/mammal/timing.tsv`). The other seven tools are in the same file.

| Host | `-t 16`, 20 M pairs | `-t 4`, 2 M pairs | `-t 1`, 2 M pairs | Peak RSS |
|---|---|---|---|---|
| human | 36.3 s (550,000 pairs/s) | 6.1 s | 15.7 s | 2.4 GB |
| mouse | 36.3 s | 5.8 s | 14.0 s | 2.2 GB |

Rechecked on 2026-11-25 after `--min-frac`, groups and `--depleted-out`: lane A with the
95-organism index, 16 threads, medians of 3. `--every 50` took 1.86 s before and 1.90 s
after; `--every 1` took 7.9 s before and 6.3 s after (noisy). No slowdown.

One paired-end lane pair (lane A) from a NovaSeq run of 246 samples (the benchmark run) (~0.37 GB gz R1+R2, ~660 Mb),
index warm in page cache:

| Index | `--every 50` | `--every 1` | Scan RSS (mostly shared page cache) |
|---|---|---|---|
| `all23` (8-byte, binary search over the whole array) | 7.2 s | 196 s | 21.9 GB |
| `all23c` (compact, prefix table) | **3.5 s** | **53 s** | 15.2 GB |

Both rows are from the first, single-threaded code. The 53 s and the 34.1 s "before" in
Runtime come from different stages of that code; the run logs are not kept. Current
figures are in Runtime.

`count3` (47.9 GB), R1 only of lane A (2.22 M reads), `-t 8`, index in
`/var/tmp`: **1.9 s** at `--every 50`, **37.6 s** at `--every 1` (not reproduced, see
below), 47.8 GB RSS. The same scans
with the index in the ecryptfs home took 43 s and 966 s (see Hard limits).

Re-measured 2026-11-20 with the index and the FASTQs read into page cache (`cat`) before
every run, inputs read in place from the run folder in the home directory, 3 runs each:

| Index and binary | R1 `--every 50` | R1 `--every 1` | R1 + R2 `--every 1` |
|---|---|---|---|
| `count3`, binary before prefetch and LTO | 1.0 s | 4.2–4.6 s | 8.3–9.0 s |
| `count3`, prefetch + LTO | 1.0 s | 3.3–3.4 s | 6.4–6.6 s |
| `count3r` (7 id bits), prefetch + LTO | 0.9 s | 3.3–3.5 s | 6.5–6.9 s |

All reports and `--reads` files byte-identical. The 37.6 s above was not reproduced
with a warm cache: with ~48 GB of index in 61 GB of RAM, a partly evicted index slows
a scan several-fold (one run today took 28 s instead of 4 s), so warm the index before
timing. Run-to-run spread is ±5 %; alternating the two layouts (6 runs each, other
index evicted) gave R1 3.28 vs 3.27 s and pair 5.09 vs 5.18 s.

The 16 lane pairs used for benchmarking gave byte-identical reports with both indexes.
The earlier runs below used the 8-byte index:

| Workload | Time | Notes |
|---|---|---|
| 16 lane pairs, 8 at a time, `--every 50` | 18.6 s | 348 MB/s of gzipped input overall |
| Whole project folder: 492 lane pairs, 181 GB gz, 8 at a time | 504 s (8.4 min) | no errors |
| Same folder with `bycatch run -j 8 -t 2` (compact index, current code) | 256 s (4.3 min) | no errors; 17.9 GB peak RSS, mostly the shared index |
| Single uncompressed R1, `--every 50` | ~630 MB/s | about 12–15 min per 100 GB gzipped file |
| 100 Mb of simulated long reads, `--every 1` | 16 s | mostly index lookups |

- **Memory per scan**: 340 MB private. Almost all of it is the "seen" bitmap, one bit
  per index entry (2.77 G entries / 8). The index itself (15.4 GB compact) is page
  cache shared by all scans running at once. `top` therefore shows ~15 GB RSS per
  process, but 8 parallel scans still need only ~15 GB + 8 × 340 MB. With `count3`
  (10.9 G entries) the bitmap is 1.4 GB per scan: keep `run -j` at about 4 on this machine.
- The first scan after a reboot reads the index from disk once. Later scans find it
  in page cache.

### Scaling

Measured in [bench/scaling](bench/scaling/README.md) on public data, against deacon and
Kun-peng, 16 threads, every run capped at 56 GB of RAM.

- **Build against genome size:** time grows in proportion to the bases (log-log slope 0.98).
  0.16 Gb takes 2 s, 4.7 Gb 96 s, 31.5 Gb 7 min and 121.6 Gb 28 min (`--jobs 4`). Peak RAM
  stays under 15 GB at every size. The index is 0.33 bytes per base plus the 2.15 GB table:
  41.8 GB at 121.6 Gb. deacon ran out of memory at 31.5 Gb; Kun-peng would have needed
  156 GB of disk at 31.5 Gb.
- **Scan against read count:** wall time is linear in pairs from 10 M to 1 B (R² 1.000),
  at constant memory (3 GB with the 4.7 Gb human index). 1 B pairs of human RNA-seq (2×151)
  takes 5.7 min at the default `--every 50` and 21 min at `--every 1`; 1 B pairs of 16S
  amplicon (2×301) takes 14 and 35 min.
- **Scan against index size:** 10 M pairs take 12–17 s at `--every 1` whatever the index
  size, from 0.16 to 121.6 Gb.

### Accuracy

From the mammalian-host benchmark (2026-12-08, [bench/mammal/README.md](bench/mammal/README.md)), at the default settings:

- **Host reads wrongly called bacterial:** none in 5 M simulated pairs per host (95 % upper
  bound 0.77 per million), at 2×150 and 2×50, and none in 6 M real human pairs.
- **Host reads called host** (simulated reads from another individual or strain than the
  index):

  | Host | 2×150 | 2×50 | 2×50 with `--rescue` |
  |---|---|---|---|
  | human (HG002 reads, GRCh38 index) | 99.5 % | 96.2 % | 98.8 % |
  | mouse (DBA/2J reads, GRCm39 index) | 99.5 % | 94.4 % | 97.9 % |

- **Lowest level detected on real mixes,** in all 3 replicates with no uncontaminated mix
  flagged: 1e-4 for human, 1e-5 for mouse.
- **Fraction estimate (EM) at 1e-3:** within 2–20 % on clean isolates. It was 73 % low for a
  divergent isolate (*L. murinus*, mouse), because exact 27-mers miss its reads (caveat 6).
  On an isolate run that no tool could assign (*M. hyorhinis*), every per-read tool's
  estimate was about 90 % low.

## 2. Caveats (how to read the results)

1. **Percentages are of fragments, not of bases or cells.** For long reads a 100 kb read
   and a 1 kb read count the same. For paired reads one pair counts once.
2. **Organisms not in the index do not disappear.** Their reads show as `unmatched`, or as
   false hits on conserved sequence (16S/23S rRNA, mitochondria, ubiquitous genes) to the
   closest organism in the index. Check the `diversity` column: those hits pile onto few
   markers and get the `low_diversity` note (real genomes measured 0.59–1.0, 16S amplicons 0.005–0.16).
3. **`low_diversity` can also flag a real contaminant** with heavy PCR duplication or very few
   reads, because duplicates hit the same markers again. The note means "check this", not "artefact".
   In RNA-seq and amplicon data every organism has skewed coverage: there the report says
   `# skewed_coverage` and gives no `low_diversity` notes (METHOD.md §4).
4. **Gaps in the host assembly look like contamination or `unmatched`.** For example, a trace
   of a second organism (0.03–0.04 %) found in every sample of one run may be real DNA
   of that organism or host sequence missing from the host assembly; the reads alone
   cannot tell the two apart. Very low signals (< 0.1 %)
   in every sample of a run should be read with this in mind. `bycatch run` flags such
   organisms as `background` (in ≥ 80 % of samples at a similar level).
5. **Close relatives cancel each other.** A k-mer present in two genomes becomes `shared` and
   counts for neither. Two strains of one species, or two species of one genus, lose most of
   their markers. `build` warns when an organism keeps less than 50 % unique markers.
   Put such genomes in one group (third column of the genome list): what they share then
   counts for the group, and what is unique still counts for each genome.
6. **Exact 27-mer matching needs close sequence identity.** A contaminant that is a different
   strain or species from the reference (more than a few % divergent) gives fewer hits and may
   end up as `weak` or `unmatched`. High-error long reads (ONT, ~5–10 %) also lose k-mers, but
   their length usually makes up for it. In the mammalian benchmark bycatch called a median
   84 % of real isolate pairs bacterial, against 88–90 % for Kraken2 and the aligners, and only
   2–26 % for two divergent isolates (*H. seropedicae*, *L. murinus*), where Kraken2 called
   25–63 %.
7. **Sampling noise.** With `--every N` the standard error of a fraction p is
   √(p(1−p)/n), where n is the number of sampled fragments. At n = 100,000 a 0.04 % contaminant
   is measured from ~40 reads (±16 %). Low-level results from small files need a smaller N.
   The report gives 95 % Wilson intervals (`ci95_low`, `ci95_high`, `# contamination_ci95`);
   they cover this sampling noise and duplicates (design effect D, about 1.00 at
   `--every 50` and 1.09 at `--every 1` on the benchmark run's lanes), not classification bias.
   With `--max-reads` or `--precision` the sampled reads come only from the start of the
   file (the first tiles), so the result may differ slightly from a sample spread over the
   whole file.
8. **Adapters and primer dimers** are reported as `adapter`, poly-G and simple repeats as
   `low_complexity` (exact 17-mers of a built-in Illumina/MGI list; other kits stay
   `unmatched`). On one lane of the benchmark run they were 0.55 % and 0.19 % of fragments; in the worst
   one 2.6 % and 0.4 %, next to 16 % `unmatched`. `--unmatched-out` writes a sample of the
   rest for BLAST or sylph. Reference genomes are adapter-masked at build; before that,
   adapter remnants in RefSeq phages and *Picea abies* turned 0.2 % of one lane into
   `viruses` hits and raised `conflict` from 0.8 % to 3.5 %. About 0.2 % of that lane's reads
   still carry adapter but hit a genome, likely adapter variants off the built-in list.
9. **Per-read output (`--reads`)** writes the R1 sequence only, even for paired input.

### Run-level flags on the benchmark run (492 lane pairs, host cod, `--every 50`)

| Organism | Flag | Lane pairs | Reading |
|---|---|---|---|
| mouse | `background` | 491 of 492 | ~0.02 % in every sample: the trace of caveat 4 |
| common frog | `background` | 434 | same pattern |
| *E. coli* | `elevated` | sample B (0.34–0.37 %), sample C (0.06–0.07 %), both lanes | run median 0 % |
| human | `elevated` | sample D, both lanes (0.04–0.05 %) | run median 0.002 % |

Single-lane `elevated` calls of 5–6 reads (reed warbler, honeybee, *M. tuberculosis*) are at
the edge of the rule; a call seen in both lanes of a sample is the stronger signal. No
`index_hopping` flag fired: no sample had ≥ 1 % of a non-host organism.

## 3. Hard limits

| Limit | Value | Cause |
|---|---|---|
| Organisms per index | 1023 (organisms plus groups) | 10 id bits beside a 54-bit k-mer in 8-byte entries; up to 255, the compact 4-byte layout |
| Index size | must fit in free RAM (page cache) | lookups are random; from disk the scan is orders of magnitude slower |
| On this machine | ~55 GB free → ~160 Gb of genomes | 2.15 GB table (64–127 organisms plus groups) + 0.33 bytes per base; measured up to 121.6 Gb (41.8 GB index, built in 28 min with 15 GB peak RAM, scanned at full speed: [bench/scaling](bench/scaling/README.md)); `count3r` (45.8 GB) uses most of it |
| Encrypted home (ecryptfs) | index must live elsewhere | ecryptfs caches each page twice (encrypted and decrypted), so the index needs twice its size in RAM; `count3` scans were 25× slower from there |
| Read length | ≥ 41 bp for at least one minimizer, ≥ ~100 bp for reliable calls | w = 15, k = 27, 2-hit rule |
| k-mer length | fixed at 27 | the 54-bit k-mer and up to 10 id bits must fit in a 64-bit entry |
| Paired files | R1 and R2 must have the same number of records in the same order | checked; a mismatch is an error |
| Classification threads | `--threads`, default 4 | plus one reader thread per input file; BGZF input is inflated on 1–4 more threads per file, other gzip on one |
| Prefix-table offsets | < 2³² entries per block of 2¹⁶ prefixes | never reached in practice; `build` checks it |

## 4. Ways to reduce index size, memory and runtime

### Index size and RAM

| Strategy | Effect on `all23c` (15.4 GB) | Cost | Recommendation |
|---|---|---|---|
| **Id bits sized to the organism count** (done; `repack` for old indexes) | table halves per id bit saved: −2.15 GB for `count3` (95 organisms), −3.8 GB for `all23c` (23) | none: byte-identical reports; `--every 1` pair +1.9 %, within noise | Default |
| **Drop `shared` entries** from the index | −1.3 % | `shared` reads become `unmatched` | Not worth it |
| **Group strains / close relatives** under one name | keeps markers unique; no extra space | cannot tell grouped organisms apart | Use when needed |
| **Leave out organelles and plasmids** | small | lose mitochondrial/chloroplast detection | Optional; also reduces 16S-like false hits from chloroplasts |
| **Larger window, w = 31** | entries halve, table stays: ~15.4 → ~9.8 GB (−36 %) | 50 nt reads become unusable (~1.5 minimizers per read); 150 nt reads keep ~8 | Only for libraries ≥ 150 nt |
| **Repeat masking** (RepeatMasker lowercase → N), measured on human | 306 M → 158 M minimizers (−48 %) | sensitivity 99.98 % → 52.3 %, uneven between species | Do not use |
| **Low-complexity masking (sdust)** | small (not measured) | little; `build` already drops k-mers with < 8 distinct 3-mers | Not worth it |
| **FracMinHash sketch** (sylph / sourmash style, s = 200) | 15.4 GB → ~1.3 GB (s = 1000: ~250 MB) | no per-read output; abundance estimates only; in the mammalian benchmark sylph and sourmash detected contaminants only at 1e-3, and sylph took over 1 h for 20 M pairs | For many microbial species; not for traces in a mammalian host |
| **Two-stage screen**: FracMinHash over many genomes, then the current classifier on the few organisms found | small stage-2 index | two steps | Best long-term design if the reference list grows |
| Alignment (FastQ Screen, BBSplit) | larger (Bowtie2 ~1.5 bytes per base; BBSplit 14 GB for GRCh38 + panel) | about 200× slower against a human index (2.1–2.2 h against 36 s for 20 M pairs; BBSplit 45 GB RAM) | Only as an independent cross-check |

### Scan memory

- The per-scan 340 MB bitmap scales with the number of index entries (not bytes), so
  the compact layout does not change it. A sparse set of seen positions would use less when few reads are sampled,
  but 340 MB is not a problem today.
- Running many scans in parallel costs one copy of the index in page cache, not one per scan.

### Runtime

- **At `--every 50` decompression sets most of the speed** (with the compact index).
  - BGZF input, bcl-convert's default, is now inflated on several threads.
  - On lane A that cut `--every 50` from 1.90 s to 1.66 s (medians of 3). After that,
    parsing every record on the reader thread is the limit.
  - `--every 1` is unchanged at 6.0 s.

  Options, in order of effect:
  - run several files in parallel (8 at a time in the 492-pair run above);
  - for plain (non-BGZF) gzip, decompress with a parallel tool and pipe in:
    `rapidgzip -dc R1.fastq.gz | bycatch scan ... -` (only for single-end; paired input
    needs two files);
  - the `zlib-rs` backend is already in use.
- **At `--every 1` index lookups set the speed** (53 s against 3.5 s per lane pair with the
  compact index and one thread; the prefix table already cut it from 196 s). Classification
  now runs on `--threads` workers. Measured before 2026-11-20 (before prefetch and LTO),
  with the 10-genome index unless stated, `--every 1`, warm cache:

  | Input | before (1 thread) | `-t 1` | `-t 4` | `-t 16` |
  |---|---|---|---|---|
  | 500,000 simulated 150 nt reads | 35.9 s | 16.6 s | 4.3 s | 2.2 s |
  | 20,000 simulated long reads | 21.9 s | 21.0 s | 5.3 s | 2.8 s |
  | One real lane pair (lane A, 2.22 M pairs, `all23c`) | 34.1 s | 30.4 s | 9.3 s | 5.1 s (`-t 8`: 6.0 s) |

  Current code, 10 M simulated pairs at 2×150, `--every 1` (16-thread values are medians
  of 3):

  | Index | `-t 1` | `-t 4` | `-t 16` |
  |---|---|---|---|
  | fair benchmark, cod + 9 (3.2 GB), 2026-11-24 | 78.6 s | 29.4 s | 20.0 s |
  | public panel A, yeast + 9 (40 MB), 2026-12-01 | 65 s | 27 s | 17.4 s |

  These gain about 4× from 1 to 16 threads, against 6× for lane A on the 15.4 GB
  `all23c`, probably because lookups into a larger index miss the cache more often, and
  that time spreads well over threads.

  `-t 1` is faster than before because decompression now runs on its own thread. Above
  8 threads the gain flattens: R1 decompression alone takes 2.7 s, and random lookups
  compete for memory bandwidth. Reports and `--reads` files were byte-identical to the old
  ones (apart from the new columns) and between thread counts; so were the reports of all
  16 benchmark lane pairs at `--every 50`.
  `classify` now prefetches the table slots of all of a fragment's minimizers, then the
  first entry of each range, before searching any, so the cache misses overlap. With
  fat LTO (`[profile.release]`) on top, measured on `count3`, lane A, `-t 8`, warm
  cache, best of 3: R1 `--every 1` 4.2 → 3.3 s, the pair `--every 1` 8.3 → 6.4 s;
  `--every 50` unchanged at 1.0 s (decompression bound). Reports and `--reads` files
  byte-identical. Tried and dropped, both measured slower: a plain load before the
  bitmap's `fetch_or`, and a calloc'd (lazily zeroed) bitmap.
- **Build time** (5.4 min for 31 Gb) is dominated by parsing and sorting each genome.
  `--jobs` above 4 helps if RAM allows. Adding genomes does not need a rebuild:
  `bycatch add` reads only the new genomes plus one pass over the old index (decoding
  `all23c`'s 2.77 G entries takes about 70 s).
