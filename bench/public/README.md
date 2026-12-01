# Public benchmark sets

Small, shareable sets for comparing contamination screeners. Each has a known truth and is built only from public data.

- The FASTQ pairs and truth tables are in this repository.
- Every input is pinned: assembly and run accessions in `genomes.tsv`, SHA256 sums in `SHA256SUMS.refs` and `*/data/SHA256SUMS`.
- Eight tools were run with exact commands: bycatch, Kraken2, Kun-peng, deacon, sylph, sourmash, FastQ Screen and BBSplit.
- Their expected outputs are committed: count tables, reports, FastQ Screen summaries and MultiQC data.

The rules were pre-registered in [`PROTOCOL.md`](PROTOCOL.md) before any tool ran. Any later change is listed under [Deviations](#deviations).

bycatch is our own tool. Read the results with that in mind. They are reported at each tool's default and at the setting the cod-host fair benchmark picked; no setting was tuned on these sets.

## Quick check

```bash
bash bench/public/check.sh            # tiers 1, 2a, 2b, 2c
```

`check.sh` does the following:
- checks the committed sets against their SHA256 sums
- downloads the panel genomes if they are missing (`download.sh`, NCBI, about 40 MB) and checks their SHA256
- builds bycatch at this commit, then its panel A and B indexes at windows 15 and 11
- scans every set
- compares the report, the count table and the MultiQC custom content with `<tier>/expected/<panel>/`
- if `multiqc` is on `PATH` (`env.yml`), runs MultiQC on the bycatch and FastQ Screen outputs and compares `multiqc_data/`

It takes about 40 s on the machine below, plus the download, and exits 0 only when every file matches.

`check.sh` does not rerun the other seven tools. For that, follow the full run below.

## Layout

| Path | What |
|---|---|
| `genomes.tsv` | every organism: role, NCBI taxid, indexed assembly (`index`, `index_b`), Tier 1 source assembly, Tier 2 run accessions, `relative_of` |
| `tier{1,2a,2b,2c}/data/` | `public_R1.fastq.gz`, `public_R2.fastq.gz` (20,000 pairs), `truth.tsv`, `SHA256SUMS`; Tier 2 also `provenance.tsv.gz` (read name to ENA/SRA run and spot) |
| `tier*/low/SHA256SUMS` | the 200,000-pair low-level sets (not committed; rebuilt by script) |
| `tier*/expected/{A,B}/` | per panel: `counts/<tool>_<setting>.tsv`, `bycatch_w*.report.tsv`, bycatch `*_mqc.tsv`, `fastqscreen/*_screen.txt`, `multiqc/*.txt` |
| `results/` | `scores.tsv`, `relatives.tsv`, `minimizers.tsv`, `minimizer_auc.tsv`, `versions.tsv` |
| `env*.yml`, `env*.lock.yml` | conda environments (main; FastQ Screen; BBSplit; sra-tools) with exact locks |

Read names are `<organism>_<n>`, so the truth of each pair is in its name. `truth.tsv` has organism, pairs and class (`host`, `in_panel`, `off_panel`, `footnote`).

## Panel and sets

The host is *S. cerevisiae* S288C. Panel A has 10 sequences, about 39 Mb: yeast, *E. coli*, *B. subtilis*, *S. aureus*, *E. faecalis*, *L. monocytogenes*, *C. acnes*, *B. thetaiotaomicron*, human mtDNA and phiX. phiX is indexed but left out of the scores, as in the fair benchmark. Panel B adds three close relatives, indexed from strains other than the read sources:
- *S. paradoxus*, a relative of the host
- *S. enterica* and *E. hormaechei*, relatives of *E. coli*

Every set has 20,000 pairs, seed 2: 90 % host, 7 % in panel and 3 % off panel, each split evenly over the organisms with reads in that tier.

| Tier | Reads | Length | In panel with reads | Off panel |
|---|---|---|---|---|
| 1 | ART HS25, simulated from strains other than the indexed ones, plus adapter read-through and 2 % poly-G | 2×150 | 9 (phiX included) | *S. enterica*, *P. aeruginosa*, *S. paradoxus* |
| 2a | real, ZymoBIOMICS D6300 isolates, ENA PRJEB29504 (Nicholls et al. 2019, GigaScience), HiSeq 1500 | 2×101 | *E. coli*, *B. subtilis*, *S. aureus*, *E. faecalis*, *L. monocytogenes* | *S. enterica*, *P. aeruginosa* |
| 2b | real, native 50-cycle runs from several studies (HiSeq 2000–4000; *S. enterica* NextSeq 500) | 2×50 | *E. coli*, *S. aureus*, *L. monocytogenes* | *P. aeruginosa*, *S. enterica* |
| 2c | real, NovaSeq 6000 (2-colour), every read cut to its first 50 cycles | 2×50 | *E. coli*, *S. aureus*, *B. thetaiotaomicron* | *P. aeruginosa*, *E. hormaechei*, *P. mirabilis* |

**Truth for the real tiers.** Only pairs that map back to their own source are kept:
- Tier 2a: bowtie2 `--end-to-end`, against the isolate's Zymo reference.
- Tiers 2b and 2c: bowtie2 `--local`, against a SKESA assembly of the same run. Contigs are kept at ≥ 1 kb, with coverage ≥ 0.25 × the median, and with phiX contigs removed.

In every real tier, a kept pair must be concordant, with MAPQ ≥ 10 on both mates. This removes the run's own contamination and index hopping. It also drops reads that do not map, which makes the real tiers a little easier than raw data. PROTOCOL.md lists the other limits stated in advance.

**Licence and credit.** The reads and assemblies are INSDC data, with no use restrictions. Tier 2a credits Nicholls et al. 2019 (ENA PRJEB29504). The other runs are named in `genomes.tsv`. Tier 2c contaminants come from ENA PRJEB98220.

## Full run

Run the stages in order from `bench/public/`. Large files go to `$WORK` (default `/var/tmp/bench_public`). Each script is resumable.

| Stage | Command | Time on the machine below |
|---|---|---|
| environments | `conda env create -p $WORK/env -f env.lock.yml` (same for `env_fqscreen`, `env_bbsplit`, `env_sra`); `cargo install` deacon 0.20.0 and Kun-peng 0.7.5 into `$WORK/bin` | 15 min |
| genomes | `bash download.sh` | 5 min |
| sets | `bash simulate_tier1.sh`, `bash fetch_tier2.sh`, `bash fetch_tier2b.sh 2b`, `bash fetch_tier2b.sh 2c` | about 3 h, most of it downloads and SKESA |
| indexes | `bash build_indexes.sh` | 5 min |
| accuracy | `bash run_tools.sh`, then `bash collect_expected.sh` | 1 h |
| runtime | `bash timing_inputs.sh`, `bash run_timing.sh 1`, `bash run_timing.sh 2`, `bash run_timing.sh 3`, `bash run_timing.sh 4`, then `python3 summarize_timing.py $WORK/times` | about 1 h for the inputs (download), 7 h for the runs |

The Tier 2 builds give byte-identical sets only while ENA serves the same bytes; `SHA256SUMS` shows whether they do.

### Commands per tool

These are the exact commands, as run by `build_indexes.sh` and `run_tools.sh`, with the panel FASTAs in `genomes.tsv` order. The host is `yeast`.

| Tool | Version | Index | Classify (each set, 16 threads) |
|---|---|---|---|
| bycatch | this repository (`results/versions.tsv`) | `bycatch build genomes.list --out bc_w15 --jobs 4 --window 15` (and `--window 11`) | `bycatch scan -i bc_w15 --host yeast --every 1 -t 16 --reads reads.tsv --mqc OUT --name NAME R1 R2 > report.tsv`; window 11 also on 2b and 2c |
| Kraken2 | 2.17.2 | `kraken2-build --add-to-library` (headers `kraken:taxid\|<species taxid>`, NCBI taxdump), `kraken2-build --build` | `kraken2 --db k2 --paired --threads 16 --confidence {0,0.2} --report kreport --report-minimizer-data --output k.out R1 R2` |
| Kun-peng | 0.7.5 | `kun_peng build` on a custom library with the same taxids | `kun_peng classify -p 16 -T {0,0.2} -P --db kp --chunk-dir CH --output-dir OUT R1 R2` |
| deacon | 0.20.0 | `deacon index build` per genome; host index = yeast; contaminant index = `index union` of the others, then `index diff` minus yeast | `deacon filter -q -t 16 -a {2,3} -r 0.01 --discard-quality -o kept.fa -O /dev/null {host,contam}.idx R1 R2` |
| sylph | 0.9.0 | `sylph sketch -t 16 -o sylph <fastas>` | `sylph sketch -t 16 -1 R1 -2 R2 -d rd`, then `sylph profile -t 16 sylph.syldb rd/*.sylsp` (30 min limit) |
| sourmash | 4.9.4 | `sourmash sketch dna -p k=31,scaled=1000` per genome | `sourmash sketch dna -p k=31,scaled=1000,abund --merge S -o reads.sig.zip R1 R2`, then `sourmash gather --threshold-bp {50000,2000} reads.sig.zip sm/*.sig.zip` |
| FastQ Screen | 0.16.0, Bowtie2 2.5.5 | `bowtie2-build --threads 16` per genome, one `DATABASE` line each | `fastq_screen --aligner bowtie2 --threads 16 --tag --force --conf fastq_screen.conf R1 R2` (defaults: `-k 2 --very-fast-local`) |
| BBSplit | BBMap 40.06 | `bbsplit.sh build=1 ref=<fastas> path=bbs` | `bbsplit.sh -Xmx16g build=1 path=bbs in1=R1 in2=R2 basename=bbs_%_#.fq outu1=u_1.fq outu2=u_2.fq ambiguous2={split,best} threads=16 refstats=refstats.txt` |

Per-read outputs become count tables with `bench/fair/calls.py`, `calls_fqscreen.py`, `calls_bbsplit.py` and `taxmap.py`. They are scored with `bench/fair/score.py --panel genomes.tsv` (`score_public.py`), and the close-relative outcomes with `relatives.py`. sylph and sourmash report at sample level only.

## Expected results

All numbers come from `results/scores.tsv`, which `check.sh` reproduces for bycatch.

### Close relatives

Each relative pair gets exactly one outcome:
- **named:** its own name, possible only in panel B
- **unresolved:** left unassigned, or a call above species level
- **called host**
- **called its relative:** *S. enterica* or *E. hormaechei* called *E. coli*
- **other:** any other panel organism

The figures are percent of the relative's pairs. Tier 1 has 200 pairs per relative; Tiers 2a and 2b have 300 *S. enterica* pairs; Tier 2c has 200 *E. hormaechei* pairs. Where a cell has two figures, the first is at the tool's default and the second at the fair pick.

**Relative not in the panel (panel A).** The best outcome is unresolved; calling it host or *E. coli* is a confident error.

| Tool | *S. paradoxus* called host, Tier 1 | *S. enterica* called *E. coli*, Tier 1 / 2a / 2b | *E. hormaechei* called *E. coli*, Tier 2c |
|---|---|---|---|
| bycatch w15 | 10 | 2 / 4 / 2 | 0 |
| deacon a2 / a3 | 20 / 12 | 0 (1–4 other) | 0 |
| Kraken2 c0 / c0.2 | 62 / 9 | 16 / 12 / 6 and 2 / 4 / 5 | 4 / 2 |
| Kun-peng c0 / c0.2 | 66 / 4 | 22 / 18 / 9 and 2 / 3 / 5 | 7 / 2 |
| FastQ Screen | 46 | 12 / 10 / 7 | 6 |
| BBSplit split / best | 78 / 78 | 28 / 37 / 40 | 32 |

**Relative in the panel (panel B): share named.**

| Tool | *S. paradoxus*, Tier 1 | *S. enterica*, Tier 1 / 2a / 2b | *E. hormaechei*, Tier 2c |
|---|---|---|---|
| bycatch w15 (w11) | 91 | 99 / 95 / 77 (87) | 33 (46) |
| Kraken2 c0 / c0.2 | 98 / 92 | 99 / 96 / 92 | 67 / 61 |
| Kun-peng c0 / c0.2 | 98 / 92 | 97 / 97 / 94 | 64 / 36 |
| FastQ Screen | 54 | 79 / 83 / 86 | 63 |
| BBSplit split | 96 | 97 / 97 / 96 | 86 |

deacon has no per-organism output. In panel B its correct `contaminant` call for an indexed relative lands in "other": 78–100 % in Tier 1 and 2a, 22–69 % on the 2×50 tiers.

On 2×50 reads, bycatch leaves more relative pairs unresolved than the alignment tools do (Tier 2c, panel B: 54–66 %). It never names them wrongly.

### Accuracy, panel A

Each cell gives macro F1 / contamination F1 / host pairs lost (%). deacon calls only host or contaminant, so it has no macro F1. In panel A, no tool called more than 1 of 18,000 host pairs a contaminant on any tier.

| Tool, setting | Tier 1 | Tier 2a | Tier 2b | Tier 2c |
|---|---|---|---|---|
| bycatch w15 | 0.909 / 0.916 / 1.3 | 0.818 / 0.835 / 0.9 | 0.616 / 0.647 / 7.4 | 0.797 / 0.806 / 15.0 |
| bycatch w11 | | | 0.700 / 0.722 / 4.5 | 0.853 / 0.860 / 7.9 |
| Kraken2 c0 | 0.933 / 0.935 / 0.8 | 0.910 / 0.910 / 1.7 | 0.788 / 0.799 / 3.9 | 0.883 / 0.887 / 13.9 |
| Kraken2 c0.2 | 0.908 / 0.914 / 2.2 | 0.817 / 0.835 / 3.6 | 0.744 / 0.760 / 4.9 | 0.872 / 0.876 / 15.6 |
| Kun-peng c0 | 0.914 / 0.915 / 0.7 | 0.916 / 0.915 / 0.4 | 0.819 / 0.827 / 2.7 | 0.893 / 0.896 / 3.6 |
| Kun-peng c0.2 | 0.866 / 0.878 / 3.2 | 0.787 / 0.811 / 2.4 | 0.727 / 0.746 / 6.0 | 0.849 / 0.855 / 10.4 |
| deacon a2 | – / 0.927 / 1.1 | – / 0.841 / 1.0 | – / 0.569 / 11.3 | – / 0.740 / 23.2 |
| deacon a3 | – / 0.922 / 1.3 | – / 0.813 / 1.5 | – / 0.374 / 37.0 | – / 0.518 / 52.1 |
| FastQ Screen | 0.929 / 0.930 / 0.7 | 0.889 / 0.891 / 0.4 | 0.816 / 0.825 / 2.0 | 0.890 / 0.893 / 2.3 |
| BBSplit split | 0.921 / 0.919 / 2.1 | 0.915 / 0.912 / 0.3 | 0.866 / 0.867 / 2.4 | 0.901 / 0.901 / 1.3 |

### Accuracy, panel B

The same columns, with the three relatives indexed.

| Tool, setting | Tier 1 | Tier 2a | Tier 2b | Tier 2c |
|---|---|---|---|---|
| bycatch w15 | 0.920 / 0.929 / 2.8 | 0.847 / 0.856 / 3.8 | 0.677 / 0.692 / 9.9 | 0.717 / 0.746 / 21.1 |
| bycatch w11 | | | 0.755 / 0.765 / 5.7 | 0.793 / 0.802 / 13.0 |
| Kraken2 c0 | 0.946 / 0.949 / 1.0 | 0.932 / 0.902 / 2.7 | 0.831 / 0.833 / 4.5 | 0.862 / 0.826 / 16.2 |
| Kraken2 c0.2 | 0.918 / 0.926 / 2.9 | 0.846 / 0.858 / 5.5 | 0.794 / 0.797 / 6.2 | 0.839 / 0.827 / 19.2 |
| Kun-peng c0 | 0.879 / 0.843 / 2.7 | 0.941 / 0.919 / 1.1 | 0.863 / 0.863 / 3.6 | 0.866 / 0.830 / 6.5 |
| Kun-peng c0.2 | 0.842 / 0.819 / 5.6 | 0.825 / 0.843 / 5.6 | 0.774 / 0.773 / 9.0 | 0.768 / 0.788 / 16.3 |
| deacon a2 | – / 0.932 / 1.1 | – / 0.864 / 1.0 | – / 0.621 / 11.3 | – / 0.685 / 23.2 |
| deacon a3 | – / 0.932 / 1.3 | – / 0.843 / 1.5 | – / 0.418 / 37.0 | – / 0.476 / 52.1 |
| FastQ Screen | 0.864 / 0.865 / 51.1 | 0.887 / 0.883 / 38.1 | 0.833 / 0.839 / 22.7 | 0.848 / 0.836 / 28.3 |
| BBSplit split | 0.940 / 0.943 / 2.4 | 0.954 / 0.935 / 1.7 | 0.912 / 0.926 / 2.8 | 0.920 / 0.869 / 4.4 |

FastQ Screen loses 23–51 % of host pairs in panel B, because a pair that maps to both yeast and *S. paradoxus* is left unassigned (multi-genome rule).

**Sketch tools (sample level).** At 20,000 pairs, sylph reports almost nothing: in-panel abundance 0.8 % in Tier 1 against a true 7 %, and 0 % on the real tiers. sourmash at `--threshold-bp 50000` reports nothing; at 2000 it detects every in-panel organism but underestimates the in-panel share (2.4–5.1 % against 7 %). Both tools need far more reads than these sets hold. The sets test the per-read tools.

**Weak evidence (low-level sets, 200,000 pairs).** Each organism row in the bycatch and Kraken2 reports is labelled a true positive or a false call. The table gives how well one evidence column separates the two (AUC, `results/minimizer_auc.tsv`). There are only 5–12 false rows, so these AUCs are rough.

| Tool | Best column | AUC | Rows true / false |
|---|---|---|---|
| bycatch w15 | `diversity` | 0.84 | 85 / 8 |
| bycatch w11 | `diversity` | 0.76 | 28 / 5 |
| Kraken2 c0 | distinct minimizers per read | 0.79 | 85 / 12 |
| Kraken2 c0.2 | reads | 0.61 | 85 / 10 |

## Runtime

The 20,000-pair sets are for accuracy only: at that size, startup dominates. Runtime was measured on inputs rebuilt by `timing_inputs.sh`, which are never committed:
- **L150:** 10 M pairs, Tier 1 design, 2×150, seed 9
- **L50:** the same at 2×50
- **real:** the whole Tier 2b host run SRR5584874 (33.6 M pairs, 2×50) plus the Tier 2b contaminant pools at 1 %, 33.9 M pairs in total
- **small:** the first 1,000 pairs of L150, for startup and load cost

Protocol: `/usr/bin/time -v`, warm page cache, outputs to `/dev/null`, panel A index, tool defaults. The figure is the median of 3 runs at 16 threads; the 3 runs never differed by more than about 10 %. Thread scaling used 1 run. Peak memory is the largest of the runs.

**Machine:** ThinkPad T14s Gen 6, AMD Ryzen AI 7 PRO 360, 8 cores / 16 threads (hybrid: 6 logical CPUs up to 5.1 GHz, 10 up to 3.3 GHz). 61.9 GiB RAM, NVMe SSD, ext4, Linux Mint 22.3, kernel 7.0, `powersave` governor with boost, on AC power. Full details are in [`../../HARDWARE.md`](../../HARDWARE.md).

**Median wall time at 16 threads (peak memory)**

| Tool | Startup (1,000 pairs) | L150 | L50 | real | Pairs/s, real |
|---|---|---|---|---|---|
| bycatch | 0.01 s | 17.4 s (0.16 GB) | 9.5 s | 34.7 s (0.16 GB) | 978,000 |
| deacon (host + contaminant pass) | 0.07 s | 16.2 s (0.06 GB) | 8.9 s | 32.0 s | 1,061,000 |
| sylph | 0.06 s | 22.4 s (0.15 GB) | 5.9 s | 28.8 s | 1,180,000 |
| Kraken2 | 0.08 s | 42.1 s (0.77 GB) | 16.1 s | 85.0 s (0.59 GB) | 399,000 |
| Kun-peng | 0.09 s | 60.4 s (6.7 GB) | 27.3 s | 106 s (8.7 GB) | 320,000 |
| sourmash | 1.8 s | 111 s (0.19 GB) | 67 s | 242 s | 141,000 |
| BBSplit | 4.5 s | 608 s (10.9 GB) | 64 s | 271 s (10.9 GB) | 127,000 |
| FastQ Screen | 4.6 s | 1,105 s (0.36 GB) | 554 s | 2,065 s (1.4 GB) | 16,000 |

Pairs/s is pairs / (wall − startup).

**Thread scaling, L150, wall time**

| Tool | 1 thread | 4 threads | 16 threads |
|---|---|---|---|
| bycatch | 65 s | 27 s | 17 s |
| deacon | 35 s | 15 s | 16 s |
| sylph | 23 s | 23 s | 22 s |
| Kraken2 | 122 s | 48 s | 42 s |
| Kun-peng | n/a | 107 s | 60 s |
| sourmash | 115 s | 113 s | 111 s |
| BBSplit | 2,611 s | 1,011 s | 608 s |
| FastQ Screen | 3,301 s | 1,302 s | 1,105 s |

- Kun-peng cannot run with fewer than 3 threads: it stops with `assertion failed: n_threads > 2`.
- sylph and sourmash use one core whatever thread count they get.
- sylph on L150 times sketching and `profile`, as in the accuracy runs.

**Index build, panel A**

| Tool | Time | Index size |
|---|---|---|
| bycatch | 0.6 s | 40 MB |
| deacon | 1 s | 38 MB |
| sylph | 0.05 s | 2 MB |
| sourmash | 7 s | < 1 MB |
| Kun-peng | 4.6 s | 626 MB |
| Kraken2 | 14 s | 68 MB |
| FastQ Screen (bowtie2) | 28 s | 139 MB |
| BBSplit | 3.3 s | 202 MB |

A 39 Mb panel fits in cache. These timings measure the cost per read, not the cost of a large index. For that, see the cod-panel timings in [`COMPARISON.md`](../../COMPARISON.md).

## Deviations

These are the changes from PROTOCOL.md made after it was committed. Each is also recorded in PROTOCOL.md Addendum B, or here only.

1. **Tier 2b was redefined, and Tier 2c added, before any tool ran on Tier 2 (Addendum B).** ENA's `base_count` made 2×100 runs look like 2×50, and the planned host run turned out to be DNBSEQ. Read length and instrument are now taken from the files. Several picks were swapped:
   - *P. aeruginosa* ERR1577342 returned HTTP 403.
   - Its replacement, DRR030181, had mates out of order, so ERR2036985 was used.
   - Three Tier 2c runs have fewer than 2 M pairs, because ENA's `read_count` counts reads there.
2. **Tiers 2b and 2c use bowtie2 `--local` for the truth filter**, so reads with poly-G or adapter tails stay in. Tier 2a keeps `--end-to-end`.
3. **Host head.** Tiers 2a and 2b stream 300,000 host pairs, not 200,000; Tier 2c streams 400,000. The low-level sets need about 199,800 host pairs after the filter.
4. **phiX in the Tier 2b truth.** The host and *P. aeruginosa* runs contain phiX spike-in, which SKESA assembled. Every read-level tool called about 0.3 % of "host" pairs phiX. Contigs that are mostly phiX are now dropped before the filter (`dephix.py`). Tier 2b and its low-level set were rebuilt, and every tool was rerun on them.
5. **BBSplit 40.06 writes no `AMBIGUOUS_<ref>` files in `ambiguous2=split` mode.** The converter calls a pair that appears in no output file `ambiguous`, as Addendum A intends. As a result, `split` and `best` differ only slightly.
6. **The runtime "real" input is SRR5584874, fetched from NCBI SRA with `fasterq-dump`**, not the PRJEB43186 run named in PROTOCOL.md "Runtime". That run was dropped with Addendum B. ENA returned HTTP 403 and then a truncated file. ENA lists SRR5584874 as HiSeq 4000, but its read headers carry `HWI-ST` instrument ids, which point to a HiSeq 2000/2500.
7. **Runtime commands:**
   - In the timing runs, deacon writes interleaved output to `/dev/null`. It refuses the same path for `-o` and `-O`.
   - Kun-peng has no 1-thread figure; see the thread-scaling notes.
   - The deacon, FastQ Screen and sourmash index builds were timed in seconds by the shell, not with `/usr/bin/time`.
8. **deacon in the close-relative table.** deacon names no organism, so its correct `contaminant` call for an indexed relative is counted as "other". The relatives section explains this.
