# Scaling benchmark: protocol

Written before any timed run. Any later change is listed under [Deviations](#deviations), with its date and reason.

## Question

How do index build and scan costs grow?
- **Build:** wall time, CPU time, peak RAM, index size and peak disk, as the reference grows from 0.3 to about 121 Gb of genomes.
- **Scan:** wall time and throughput, as a sample grows from 10 M to 1 B read pairs. Tested on two kinds of public data: 16S amplicon and human RNA-seq.
- **Scan against index size:** scan time for a fixed 10 M-pair input, at each reference size.

Tools: bycatch, deacon and Kun-peng. Accuracy is not scored; bench/mammal and bench/public cover it.

A "read" is a read pair (one cluster), as the instruments and all three tools count it. 1 B = 10⁹ pairs.

## Machine

The machine is the laptop described in [HARDWARE.md](../../HARDWARE.md). `bench/hwinfo.sh` runs at the start of each timing stage and its output is kept with the times (`results/hwinfo_*.tsv`). Runs are on AC power, one at a time, with nothing else heavy running. All large files go in `WORK=/var/tmp/bench_scaling`, never in the encrypted home.

## Genome series

`genomes.tsv` lists 93 organisms in nested steps. Each step holds every genome of the steps before it. `pick_genomes.py` builds the list from three inputs: `../mammal/genomes.tsv`, `fixed.tsv` and `refseq_vertebrates.tsv`.

| Step | Adds | Genomes | Total Gb |
|---|---|---|---|
| S0 | the 44 bacteria, phiX and EBV of the mammal panel | 46 | ~0.2 |
| S1 | 4 fungi, *C. elegans*, *A. thaliana* | 52 | 0.28 |
| S2 | *D. melanogaster*, chicken | 54 | 1.48 |
| S3 | GRCh38 | 55 | 4.58 |
| S4 | mouse, dog, cow | 58 | 12.56 |
| S5–S7 | RefSeq vertebrates | 64 / 73 / 93 | 31.3 / 62.2 / 121.5 |

S5–S7 draw from every RefSeq chromosome-level vertebrate reference (`datasets summary genome taxon 7742 --reference --assembly-source refseq`, read 2026-12-17). A candidate must be 2–10 Gb, and its taxid must not be in the list already. Candidates are taken in the order of sha256(accession) until each step reaches 30, 60 and 120 Gb. The order depends only on the accessions, so the pick favours no clade.

The 10 Gb cap keeps any single genome small enough for a build on this machine: without it the series would include a 40 Gb lungfish. The total stays below 128 organisms, so bycatch keeps the same 7 id bits and the same 2.15 GB table across S1–S7; only genome size changes.

Eukaryotes keep chromosomes, unlocalized and unplaced scaffolds, with no alt loci or patches, as in bench/mammal. All genomes are stored gzipped. `genome_sizes.tsv` gives the bases actually indexed, and `SHA256SUMS.genomes` pins the files.

## Read inputs

`reads.tsv` names the two sources, both from public projects:

| Set | Source | Base B |
|---|---|---|
| `rnaseq` | SRR13125737: human RNA-seq, NovaSeq 6000, 2×151, 122.3 M pairs | its first 100 M pairs |
| `16s` | PRJNA596776: 47 MiSeq 2×301 16S V3–V4 runs, 23.0 M pairs | the first 20 M pairs, runs in accession order |

`fetch_reads.sh` makes all the inputs:
- the base file, recompressed with `pigz -6` so every input has the same gzip settings
- the cuts it needs: the first N pairs, for each N < B and each remainder N mod B
- `t1k`: the first 1,000 pairs, for startup cost

`SHA256SUMS.reads` pins them.

**Series:** N = 10 M, 30 M, 100 M, 300 M and 1 B pairs.
- When N < B, the tools read the cut file.
- When N = B, they read the base file.
- When N > B, bycatch and deacon read two named pipes. Each pipe is fed by `cat` of floor(N/B) copies of the base file, then the cut of N mod B. Concatenated gzip members form one valid gzip stream, so a tool inflates exactly what it would from a real file of N pairs. This needs bycatch from commit ae5a881 or later, which reads a pipe from its first byte.
- Kun-peng cannot read a pipe: it seeks in its input. For N > B it gets the same files as a list of file pairs in one call.

Repeated input is a caveat: from 300 M pairs on, the same reads come back. None of the three tools caches results per read, so the time per pair should not change. bycatch's duplicate design effect in its report does change, but this benchmark does not use it.

## Tools and commands

Versions are in `results/versions.tsv`: bycatch ae5a881, deacon 0.20.0 (bioconda), Kun-peng 0.8.5 (GitHub release binary). The conda environment is `env.yml`, solved as `env.lock.yml`.

| Tool | Build | Scan |
|---|---|---|
| bycatch | `bycatch build genomes.list --out bc --jobs 4` (w = 15) | `scan -i bc --host hsapiens --every 1 -t 16 R1 R2`; also the default `--every 50` |
| deacon | `deacon index build -t 16` per genome, then `deacon index union` of all | `deacon filter -q -t 16 -a 2 -r 0.01 --discard-quality -o /dev/null dc.idx R1 R2` |
| Kun-peng | `kun_peng add-library` of every genome, with Kraken-style `kraken:taxid` headers, then `kun_peng build-db -p 16` | `kun_peng classify -p 16 -P --db kp --chunk-dir … --output-dir … R1 R2 …` |

Notes:
- deacon gets one index, the union of every genome. This differs from bench/mammal, which used a host index plus contaminant-minus-host. One index makes each step the same kind of work, and the scan a single pass.
- Kun-peng is built natively. Its Kraken2 conversion route (bench/mammal) would need a Kraken2 build, which needs more RAM than this machine has well before 121 Gb. The 0.7.5 wrong-taxa fault recorded in bench/mammal does not affect timing.
- Writing the Kraken-style header copies is preparation and is not timed.

## Stages

| Stage | Script | What |
|---|---|---|
| 0 | `setup.sh` | builds bycatch into `$WORK/bin`, fetches Kun-peng and the NCBI taxdump, writes `versions.tsv` |
| 1 | `download.sh` | genomes, `genome_sizes.tsv`, `SHA256SUMS.genomes` |
| 2 | `fetch_reads.sh` | read inputs (NCBI SRA: `prefetch` + `fasterq-dump`) |
| 3 | `build_step.sh S0` … `S3` | builds, then the scan against index size |
| 4 | `scan_series.sh rnaseq`, `scan_series.sh 16s` | scan scaling, on the S3 indexes |
| 3 (cont.) | `build_step.sh S4` … `S7` | builds, then the scan against index size |
| 5 | `summarize_scaling.py` | tables, fits, figure |

**Build scaling (stage 3).**
- Each step first deletes the previous step's indexes, then builds the three tools one at a time: 3 repeats for S0–S3, 1 for S4–S7.
- Each run records wall time, CPU time, peak RSS (`/usr/bin/time -v`), the size of the final index, and the peak size of the output and temporary directories (polled every 5 s).
- Then each tool scans the 10 M-pair RNA-seq cut against its index: 16 threads, warm cache, 3 repeats.

**Scan scaling (stage 4).**
- Uses the S3 indexes, which hold GRCh38, the mammal bacteria panel and S1–S2.
- 16 threads, 3 repeats for N ≤ 100 M and 1 repeat above.
- Each tool also runs `t1k` once, for its startup cost.
- bycatch `--every 1` also runs at 1, 4 and 8 threads on the 10 M cut.
- **Pipe control:** at N = 10 M and 100 M (`rnaseq`), bycatch and deacon also read the same input through the pipes.

**Warm cache.** Before every run, the tool's index and its input files are read with `cat`. When the input comes through pipes, the base files are read instead.

## Guards

- Every build and scan runs under `systemd-run --user --scope -p MemoryMax=56G -p MemorySwapMax=0`, so a run that outgrows RAM is killed (exit 137) instead of swapping.
- A build is skipped when its projected peak disk would leave less than 20 GB free. The projection is the tool's peak disk at its last step, scaled by genome bases.
- A Kun-peng scan above 100 M pairs is skipped on the same rule, scaled from its peak at 100 M. Its chunk files and per-read output grow with N. (Changed: see deviation 3.)
- A skip, an out-of-memory kill or any failure is a result. It is reported as "did not fit" with its cause, and that tool is not run at larger steps or larger N.

## Outputs

These are committed under `results/`:
- `build_scaling.tsv`: per tool and step, the median wall time, CPU time, peak RSS, index size and peak disk, or the reason the build did not run
- `scan_vs_index.tsv`: per tool and step, median wall time and pairs/s on 10 M pairs
- `scan_scaling.tsv`: per tool, set and N, median wall time, CPU time, peak RSS and pairs/s; the startup cost; and the pipe-against-file ratio
- `fits.tsv`:
  - build cost against genome bases: log-log slope and R²
  - scan wall time against N: wall = a + b·N, giving startup a, throughput 1/b and R²
- `scaling.svg`, `hwinfo_*.tsv`, `versions.tsv`

Raw `.time` files, indexes and reads stay in `WORK` and are deleted after stage 5.

## Checks

- **Pipe control:** pipe and file wall times differ by at most 5 %. Otherwise the producer is the bottleneck, and the pipe results are flagged.
- **Complete input:** bycatch's `# total_fragments` equals N for every run.
- **Repeats:** reports are identical across repeats.
- **Index size:** each step's bycatch index size agrees with `bycatch info` and with PERFORMANCE.md's rule of 0.35 bytes per base plus the table.
- **Summary:** `summarize_scaling.py --selftest` passes.

## Deviations

1. **Kun-peng builds were empty; Kun-peng rerun (2026-12-17/18).** `common.sh` did not export `WORK`, so inside the timed `bash -c build_kp` the taxonomy path was `/taxdump`. `kun_peng build-db` panicked ("names.dmp not found"), and the function's final `rm` returned 0, so every Kun-peng index held only `seqid2taxid.map` and every Kun-peng scan failed in 0.02 s. Fixes: `WORK` is exported, both build functions run with `set -e`, and a `TOOLS=` variable reruns one tool without touching the others' times. `scan_series.sh` checks a `step` file in the index folder instead of the stage markers, so it can run again after S7. All Kun-peng builds and scans were rerun; bycatch and deacon results are from the first run and were not touched.
2. **Kun-peng index size (2026-12-17).** The size leaves out `taxonomy/`, hard links to the NCBI dump that `build-db` reads; it counts the `*.k2d` files and `seqid2taxid.map`. Peak disk still counts them.
3. **Kun-peng scan disk projection (2026-12-18).** The rule projected from 100 M pairs only, so the 100 M runs started unchecked. The RNA-seq run failed after 4 min (exit 1) and the 16S run filled the disk and aborted. Kun-peng's chunk files take about 1.4 GB per million RNA-seq pairs and 2.9 GB per million 16S pairs. Now every Kun-peng scan above 10 M pairs is projected from the largest N already run, with the same 20 GB margin. Both failed runs were discarded and the 100 M runs were then skipped on the projection: 141 GB (RNA-seq) and 287 GB (16S), with 138 GB free.
4. **Out of memory is exit 137 or 143 (2026-12-18).** Under `systemd-run --scope` the kernel kills the largest process (SIGKILL) and systemd then stops the scope with SIGTERM, so `/usr/bin/time` can report either. deacon's S5 build ended with 143; the kernel log shows the cgroup at its 56 GB limit. The summary reports both codes as out of memory.
5. **Checks not done as written.** Reports were written to the scratch folder and replaced by the next run, so "identical across repeats" was checked only through the fragment count, which equals N in every bycatch run. bycatch's S0 builds (2 s) ended before the first 5 s disk poll, so S0 has no peak disk.
