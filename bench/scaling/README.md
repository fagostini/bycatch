# Scaling benchmark

How the cost of an index build grows with the reference, and how the cost of a scan grows with the sample. bycatch, deacon and Kun-peng are timed on public data:
- a nested series of reference genomes, from 0.16 to 121.6 Gb
- 16S amplicon and human RNA-seq read pairs, from 10 M to 1 B pairs

Accuracy is not scored here; [bench/mammal](../mammal/README.md) and [bench/public](../public/README.md) cover it.

The rules were fixed in [`PROTOCOL.md`](PROTOCOL.md) before any timed run. Later changes are dated there under Deviations. The main one: a bug left every Kun-peng index empty in the first run, so all Kun-peng numbers come from a rerun.

bycatch is our own tool. Read the results with that in mind.

![Build wall time against genome size; scan wall time against read pairs for 16S and RNA-seq](results/scaling.svg)

## Setup in brief

- **Machine:** one laptop, 16 threads, 61 GB RAM ([HARDWARE.md](../../HARDWARE.md); `results/hwinfo_*.tsv`). Every run is capped at 56 GB of RAM with no swap. A run is skipped when its projected disk use would leave less than 20 GB free. A skip or an out-of-memory kill is a result ("did not fit"), and the tool is not run at larger sizes.
- **Genomes** (`genomes.tsv`): S0 is the mammal panel's 44 bacteria, phiX and EBV. S1–S4 add fungi, worm, plants, fly, chicken, human, mouse, dog and cow. S5–S7 add RefSeq vertebrates of 2–10 Gb, picked in an order set by their accession hashes. Each step holds the one before it.
- **Reads** (`reads.tsv`):
  - Human RNA-seq: one NovaSeq 2×151 run, base of 100 M pairs.
  - 16S V3–V4: MiSeq 2×301 runs from one project, base of 20 M pairs.
  - Above the base size, bycatch and deacon read the base repeated through named pipes. Kun-peng cannot read a pipe, so it gets the same files as a list.
- **Settings:** 16 threads, warm page cache. Builds are repeated 3 times up to S3 (4.7 Gb) and once above; scans 3 times up to 100 M pairs and once above. Tables give the median.
  - bycatch: `build --jobs 4`. Scans run twice, with `--every 1` (all pairs classified) and with the default `--every 50`.
  - deacon 0.20.0: `index build` per genome, then `index union`; `filter -a 2 -r 0.01`.
  - Kun-peng 0.8.5: `add-library` + `build-db`; `classify -P`.

## Results

From `results/*.tsv`, written by `summarize_scaling.py`.

### Index build against genome size

| Genome Gb | bycatch time | RAM | index | deacon time | RAM | index | Kun-peng time | RAM | index |
|---|---|---|---|---|---|---|---|---|---|
| 0.16 | 2.2 s | 0.13 GB | 0.16 GB | 3.2 s | 0.45 GB | 0.16 GB | 3.7 s | 0.46 GB | 0.29 GB |
| 0.44 | 6.7 s | 0.36 | 0.44 | 10 s | 1.0 | 0.42 | 5.5 s | 0.94 | 0.79 |
| 1.64 | 34 s | 1.5 | 1.6 | 20 s | 5.1 | 1.5 | 15 s | 2.8 | 2.9 |
| 4.74 | 96 s | 3.5 | 3.1 | 53 s | 18 | 4.1 | 51 s | 7.9 | 7.5 |
| 12.7 | 2.9 min | 9.9 | 6.3 | 39 min | 32 | 10.6 | 1.8 min | 6.0 | 19.5 |
| 31.5 | 7.0 min | 10.2 | 14.0 | out of memory | | | did not fit on disk | | |
| 62.3 | 14.3 min | 14.0 | 23.2 | – | | | – | | |
| 121.6 | 27.7 min | 14.7 | 41.8 | – | | | – | | |

- **bycatch** builds the whole series. Time grows in proportion to genome size (log-log slope 0.98, R² 0.99). Peak RAM levels off near 15 GB: it follows the largest genomes built at once (`--jobs 4`, single genomes up to 10 Gb), not the total. The index takes 0.33 bytes per base plus a 2.15 GB table from S4 on, as PERFORMANCE.md predicts.
- **deacon** ran out of memory at 31.5 Gb under the 56 GB cap. Its 12.7 Gb build took 39 min against 53 s at 4.7 Gb; CPU time about equalled wall time, so most of it ran on one thread. We did not look into why.
- **Kun-peng** was skipped at 31.5 Gb: its build was projected to need 156 GB of disk (5 bytes per base, with 171 GB free and a 20 GB margin). Its index is the largest of the three at every step, 1.5 bytes per base at 12.7 Gb.

### Scan against read count

Wall time, 16 threads, warm cache. Throughput is from the linear fit wall = a + b·N over 10 M–1 B pairs (`fits.tsv`), R² ≥ 0.9999 for each line.

| Tool | RNA-seq 10 M | 100 M | 1 B | pairs/s | 16S 10 M | 100 M | 1 B | pairs/s | RAM |
|---|---|---|---|---|---|---|---|---|---|
| bycatch `--every 1` | 12 s | 2.0 min | 21 min | 0.79 M | 19 s | 3.4 min | 35 min | 0.48 M | 3.0 GB |
| bycatch default (`--every 50`) | 3.1 s | 33 s | 5.7 min | 2.9 M | 7.7 s | 81 s | 13.7 min | 1.2 M | 2.9 GB |
| deacon | 10 s | 60 s | 8.6 min | 1.95 M | 15 s | 106 s | 17.3 min | 0.96 M | 9.0 GB |
| Kun-peng | 20 s | did not fit | – | – | 41 s | did not fit | – | – | 11–32 GB |

- **bycatch and deacon** scale linearly up to 1 B pairs, with constant memory. 16S pairs are slower than RNA-seq pairs for every tool: they are twice as long (2×301 against 2×151).
- **Startup** (1,000 pairs): bycatch 0.04 s, deacon 5.0 s (it loads its 9 GB index into memory), Kun-peng 1.9 s.
- **Kun-peng** writes chunk files that grow with the input: about 1.4 GB of disk per million RNA-seq pairs and 2.9 GB per million 16S pairs. At 30 M pairs it took 94 s (RNA-seq) and 213 s (16S), slower per pair than at 10 M, and peak RAM rose from 11 to 33 GB. 100 M pairs was projected at 141 and 287 GB of disk, with 138 GB free.
- **Pipes are not the bottleneck:** read through the pipes instead of the file, the same input was at most 4.3 % slower (bycatch default, 100 M pairs), within the 5 % limit.
- **Complete input:** bycatch's fragment count equals N in every run, 1 B pairs included.
- **Threads** (bycatch `--every 1`, 10 M pairs): 1, 4, 8 and 16 threads gave 0.18, 0.47, 0.66 and 0.83 M pairs/s on RNA-seq, and 0.12, 0.33, 0.43 and 0.53 M pairs/s on 16S. The laptop has 8 cores with 2 threads each: going from 8 to 16 threads adds about 25 %.

### Scan against index size

10 M RNA-seq pairs, `--every 1` for bycatch, against each step's index (`scan_vs_index.tsv`).

| Genome Gb | bycatch | RAM | deacon | RAM | Kun-peng | RAM |
|---|---|---|---|---|---|---|
| 0.16 | 16 s | 0.3 GB | 5.5 s | 0.3 GB | 13 s | 1.0 GB |
| 4.74 | 13 s | 3.0 | 10 s | 9.0 | 23 s | 10.6 |
| 12.7 | 12 s | 6.1 | 17 s | 18.0 | 21 s | 10.7 |
| 31.5 | 14 s | 13.5 | – | | – | |
| 121.6 | 15 s | 40.0 | – | | – | |

bycatch's scan time does not grow with index size: from 0.16 to 121.6 Gb it stays within 12–17 s. Its RAM is the mapped index. deacon's time grows with its index, from 5.5 s to 17 s; Kun-peng's from 13 s to 21 s.

## Rerun

Stages in order, from this folder; all large files go in `WORK` (default `/var/tmp/bench_scaling`):
1. `setup.sh`: builds bycatch, gets Kun-peng and the NCBI taxonomy. The conda environment is `env.yml` (solved: `env.lock.yml`).
2. `download.sh` (~36 GB of genomes) and `fetch_reads.sh` (reads from SRA; ~110 GB while unpacking).
3. `run_all.sh`: builds S0–S3, the two scan series on the S3 indexes, builds S4–S7, then `summarize_scaling.py`.

The whole run took about 7 h of machine time, plus under 1 h for Kun-peng's rerun. Set `TOOLS=kunpeng` (or another tool) to rerun one tool's builds and scans only.
