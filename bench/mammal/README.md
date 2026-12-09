# Mammalian-host benchmark

Bacterial contamination in human and mouse sequencing, as a screener sees it. The hosts are GRCh38 and GRCm39 with a panel of 44 bacteria plus phiX and EBV. Eight tools are scored at their default and at one tuned setting: bycatch, Kraken2 (with Bracken), Kun-peng, deacon, sylph, sourmash, FastQ Screen and BBSplit.

Every rule was fixed in [`PROTOCOL.md`](PROTOCOL.md) before any tool ran. Each later change is dated there and listed under [Deviations](#deviations).

bycatch is our own tool. Read the results with that in mind. Each tool's settings came only from its own documentation, and every tuned setting was picked by one rule on seed-1 data, then committed before any scored run.

## Quick check

```bash
bash bench/mammal/check.sh
```

`check.sh`:
- checks the two committed check sets (`check/`, 20,000 public pairs per host) against their SHA256 sums
- downloads the genomes if they are missing (`download.sh`, NCBI, about 6 GB) and checks their SHA256
- builds bycatch at this commit and its window-15 index for each host
- scans each set at the default setting
- compares the report and the count table with `check/expected/`

It takes about 3 min on the machine in `hwinfo_timing.tsv`, plus the download, and exits 0 only when every file matches. It does not rerun the other seven tools; their indexes take hours to build. A full rerun follows the stages in `PROTOCOL.md`: `download.sh`, `simulate.sh`, `fetch_real.sh`, `build_indexes.sh`, `tune_host.sh`, `run_stage.sh`, `run_timing.sh`, `blast_check.sh` and `score_mammal.py`.

## Design in brief

- **Truth is provenance.** Each read's label is the source it was drawn from: a simulated host individual or strain other than the indexed one, a real host run, a strain other than the indexed one, or a real NovaSeq isolate run. No aligner filters the truth.
- **Host-only blanks** measure false positives: a simulated blank (5 M pairs, clean truth) and three real runs per host. The real runs carry real contamination: the human blanks are lymphoblastoid lines carrying EBV, and the mouse blanks come from lab animals. So their calls are reported raw and after a BLAST check, not as pure false positives.
- **Detection limit (LoD)** in two arms:
  - Arm (a) uses 100 in-silico draws of 1 M pairs per level and the same count rule for every per-read tool.
  - Arm (b) uses each tool's own documented rule on 12 real mixed FASTQ pairs per host: real blank 1 with a real isolate at 0, 1e-5, 1e-4 or 1e-3, 3 replicates.
- **Lengths:** 2×150, and 2×50 cut from the same reads. Scores are compared within one length only.

## Results

All numbers come from `results/<host>/L<len>/*.tsv`, written by `score_mammal.py`. Count tables are in `counts/`, the tuning tables and picks in `tuning/`, the BLAST check in `results/<host>/blast/`, and resources in `build_resources.tsv` and `timing.tsv`.

### 1. False positives on the simulated blank (2×150)

Pairs called bacterial per million host pairs, 5 M pairs (`fp_blank.tsv`); the 95 % Wilson upper bound for 0 calls is 0.77.

| Tool and setting | human | mouse |
|---|---|---|
| bycatch default / `mf0` | 0 / 0 | 0 / 0 |
| deacon `-a 2` | 0 | 0 |
| BBSplit `minid=0.76` | 0 | 0 |
| Kraken2 `c0` | 1.2 | 26.8 |
| Kraken2 `c0.5` (mouse pick) | | 0.4 |
| Kun-peng `c0` | 2.2 | 22.6 |
| Kun-peng `c0.05` (human pick) / `c0.5` (mouse pick) | 0.2 | 0 |
| FastQ Screen default | 8.8 | 2.0 |
| FastQ Screen `sens` (pick) | 2.4 | 0.8 |

On the mouse host, Kraken2 and Kun-peng meet the ≤ 2 per million tuning cap only at confidence 0.5, and that costs recall (sections 3 and 4).

### 2. Calls on real blanks (2×150, defaults)

Bacterial calls per million over the three real blanks of each host, raw and BLAST-adjusted (`results/<host>/blast/blast_adjusted.tsv`). The adjusted rate is the raw rate times the share of checked calls whose top BLAST hit is a bacterium.

| Tool | human raw | human adjusted | mouse raw | mouse adjusted |
|---|---|---|---|---|
| bycatch | 0 | 0 | 1.0 | 0.8 |
| Kraken2 | 2.8 | 0.2 | 38.5 | 2.3 |
| Kun-peng | 6.7 | 0 | 38.4 | 3.8 |
| deacon | 1,723 | 0 | 1.8 | 1.7 |
| BBSplit | 0 | 0 | 5.2 | 5.0 |
| FastQ Screen | 2.5 | 0 | 14.7 | 3.8 |

- deacon's human calls are EBV: its contaminant index holds the footnote genomes, and 48 of 50 checked calls hit EBV (*Lymphocryptovirus humangamma4*).
- The mouse blanks hold real bacteria: 30 of 31 BBSplit calls and 5 of 6 bycatch calls are bacterial by BLAST.
- Most Kraken2, Kun-peng and FastQ Screen calls on the mouse blanks are mouse reads or low-complexity reads with no BLAST hit.

### 3. Detection limit, each tool's own rule on real mixes (arm b, 2×150)

The lowest level detected in all 3 replicates, with every higher level detected too (`lod_b.tsv`). "Level 0" counts the uncontaminated mixes flagged, out of 3. "–" means not reached by 1e-3.

| Tool and setting | human LoD | human level 0 | mouse LoD | mouse level 0 |
|---|---|---|---|---|
| bycatch default | 1e-4 | 0 | 1e-5 | 0 |
| bycatch `mf0` (pick) | 1e-4 | 0 | 1e-5 | 1 |
| deacon `-a 2` | 1e-5 | 3 | 1e-5 | 0 |
| FastQ Screen default | 1e-5 | 3 | 1e-5 | 3 |
| FastQ Screen `sens` (pick) | 1e-5 | 3 | 1e-5 | 3 |
| BBSplit | 1e-3 | 0 | 1e-4 | 0 |
| Kraken2 `c0` | 1e-3 | 0 | 1e-5 | 3 |
| Kraken2 `c0.5` (mouse pick) | | | 1e-3 | 0 |
| Kun-peng `c0` | 1e-3 | 0 | 1e-5 | 3 |
| Kun-peng `c0.05` / `c0.5` (picks) | 1e-3 | 0 | 1e-3 | 0 |
| sylph | – | 0 | – | 0 |
| sourmash `th50000` | – | 0 | – | 0 |

A LoD of 1e-5 is worth little when the same rule also flags the uncontaminated mixes. On mouse, only bycatch (default) and deacon reach 1e-5 with no level-0 flag. On human, no tool does; deacon's level-0 flags there are the real EBV in blank 1. At 2×50 the picture is the same, with three changes: deacon's mouse LoD becomes 1e-4, Kraken2 `c0` flags 2 of the 3 mouse level-0 mixes, and sourmash at its 2,000 bp pick reaches 1e-3 on both hosts.

sylph and sourmash detect two of three contaminants at 1e-3 at 2×150 and miss the third. The third contaminant is *M. hyorhinis* on human, whose real pool is mostly unassigned by every tool (see [Truth caveats](#truth-caveats)), and *L. murinus* on mouse.

### 4. Detection limit, uniform rule on in-silico draws (arm a)

Median LoD over the pools of each rung (`lod_a_summary.tsv`, 2×150): "strain" is another strain of an indexed species, "real" a real isolate run, "congener" an off-panel species of an indexed genus, and "genus" an off-panel genus.

| Tool and setting | human strain / real / congener / genus | mouse strain / real / congener / genus |
|---|---|---|
| bycatch default | 1e-5 / 1e-5 / 3e-4 / 1e-3 | 1e-5 / 1e-5 / 3e-4 / 1e-3 |
| bycatch `mf0` | 1e-5 / 1e-5 / 1e-4 / 1e-3 | 1e-5 / 1e-5 / 1e-4 / 1e-3 |
| deacon `-a 2` | 1e-5 / 1e-5 / 1e-4 / 1e-3 | 1e-5 / 1e-5 / 1e-4 / 1e-3 |
| BBSplit | 1e-5 / 1e-5 / 3e-5 / 3e-4 | 1e-5 / 1e-5 / 3e-5 / 3e-4 |
| FastQ Screen default | 3e-5 / 3e-5 / 1e-4 / 1e-3 | 1e-5 / 1e-5 / 1e-4 / 1e-3 |
| FastQ Screen `sens` | 1e-5 / 1e-5 / 3e-5 / 3e-4 | 1e-5 / 1e-5 / 3e-5 / 1e-4 |
| Kraken2 `c0` | 1e-5 / 1e-5 / 3e-5 / 3e-4 | 3e-5 / 3e-5 / 1e-4 / 1e-3 |
| Kraken2 `c0.5` | | 1e-5 / 1e-5 / 3e-4 / 1e-2 |
| Kun-peng `c0` | 1e-5 / 1e-5 / 3e-5 / 3e-4 | 3e-5 / 3e-5 / 1e-4 / 1e-3 |

Arm (a) sets each tool's threshold from its own blank draws, so a tool with blank calls needs more contaminant pairs. On the indexed species every tool reaches the 1e-5 floor or close to it. Off the panel, the k-mer and alignment tools that allow mismatches (BBSplit, FastQ Screen, Kraken2 and Kun-peng at low confidence) still flag congeners at 3e-5 to 1e-4. bycatch needs 1e-4 to 3e-4 for a congener and 1e-3 for an off-panel genus, mostly through its `Bacteria` group call. Results flagged by the consistency check are listed under [Deviations](#deviations).

### 5. Fraction estimates (real mixes)

The relative error |estimate − truth| / truth at 1e-3, per replicate (`mixes.tsv`, 2×150). An error of 1 means the tool reported nothing. Replicate 3 is *M. hyorhinis* on human, whose pool is mostly unassigned by every tool, so every estimate there is low. On mouse it is *L. murinus*: Kraken2 and BBSplit assign about 65 % of its pool's pairs, but bycatch assigns only 26 % (`ladder.tsv`), so bycatch's estimate is low. This is a recall gap of bycatch on this isolate, not a truth problem.

| Tool | human r1 / r2 / r3 | mouse r1 / r2 / r3 |
|---|---|---|
| bycatch default (EM) | 0.20 / 0.02 / 0.90 | 0.18 / 0.03 / 0.73 |
| Kraken2 `c0` + Bracken | 0.12 / 0.00 / 0.90 | 0.09 / 0.02 / 0.30 |
| Kun-peng `c0` + Bracken | 0.12 / 0.00 / 0.90 | 0.08 / 0.02 / 0.28 |
| sylph | 0.14 / 0.10 / 1 | 0.10 / 0.31 / 1 |
| sourmash `th50000` | 0.55 / 0.18 / 1 | 0.31 / 0.17 / 1 |

At 1e-4, sylph and sourmash report nothing at 2×150. At 2×50, sylph and sourmash at its default report nothing at any level.

### 6. Resources

Index size and build (`build_resources.tsv`), and classification of 20 M real pairs at 16 threads, median of 3 (`timing.tsv`). Human host; mouse is within about 20 %, except BBSplit (2.7 h) and Kun-peng's peak RAM (14.8 GB).

| Tool | index GB | build | classify 20 M pairs | peak RAM GB |
|---|---|---|---|---|
| bycatch | 2.4 | 77 s | 36 s | 2.4 |
| deacon | 2.7 | 19 s | 30 s | 4.5 |
| Kraken2 | 4.4 | 11 min | 82 s | 5.0 |
| Kun-peng | 4.4 | Kraken2 + 20 s | 159 s | 10.3 |
| sourmash | 0.02 | 95 s | 13 min | 1.7 |
| sylph | 0.1 | 8 s | over 1 h (timeout) | 1.2 |
| FastQ Screen | 4.8 (bowtie2) | 32 min | 2.1 h | 3.4 |
| BBSplit | 14.4 | 133 s | 2.2 h | 45 |

- Kun-peng cannot run on 1 thread: it asserts more than 2.
- `sylph profile` uses one CPU even at 4 threads: about 50 min for 2 M pairs.
- The machine is in `hwinfo_timing.tsv`.

### 7. Secondary: macro F1 at 1e-2 and the divergence ladder

Macro F1 over the 39 in-panel strain pools at f = 1e-2, from expected counts (`f1_1e-2.tsv`, 2×150, human). Kun-peng `c0` scores 0.944, Kraken2 `c0` 0.942, BBSplit 0.942, bycatch `mf0` 0.935, bycatch default 0.921, FastQ Screen default 0.896. The mouse values are within 0.002, except the confidence-0.5 picks (Kraken2 0.788, Kun-peng 0.782). At 2×50, bycatch falls to 0.813 (default) and 0.869 (`--rescue`). The share of each pool called bacterial, per rung, is in `ladder.tsv`.

## Truth caveats

- **Mostly-unassigned isolate pools.** Every tool leaves most of the real *M. hyorhinis* pool unassigned (about 91 % of it), and also more than half of the *H. seropedicae* and *M. osloensis* pools. A post-hoc BLAST of 10 pairs per such pool (human) found 11 of 30 bacterial, 4 other and 15 without a hit, mostly low-complexity sequence. These pools hold many reads that are not the labelled species, which caps every tool's recall on them equally.
- **Disputed labels.** Where every tool that names a pair agrees on one organism other than the label, BLAST finds a bacterium for 36 of 50 isolate pairs (human) and 39 of 50 (mouse). Those are real cross-contamination of the isolate runs. On the human real blanks, all 50 such pairs are EBV.

## Deviations

All are dated in `PROTOCOL.md`:
- **Kun-peng index:** the Kraken2 DB converted with `kun_peng hashshard`, because `kun_peng build` 0.7.5 assigned wrong taxa with this panel (stage 4).
- **FastQ Screen:** it takes at most 32 genomes, so it runs as two confs. Its presets cannot be overridden, so the settings are explicit option expansions (stages 1 and 4).
- **sylph at 2×150, tuning:** runs hit the 60 min limit, so the default is used by rule (stage 4c).
- **BLAST check:**
  - Kingdom is taken from the taxid lineage.
  - Blank calls are pooled over the three blanks.
  - Post hoc: no-hit reads are aligned to the host, since core_nt holds no human or mouse genome.
  - Post hoc: a category for mostly-unassigned pools (stage 7a).
- **Timing:** Kun-peng has no 1-thread run. sylph hit the 3600 s limit on every 20 M-pair run. One mouse sylph run was repeated because the BLAST check overlapped it (stage 6).
- **Group calls scored (2026-12-08, after B8):** PROTOCOL.md ("Calls") counts a bycatch `Bacteria` group call as bacterial, but the scorer counted only `bacterial` and `contaminant`, so bycatch's group calls were scored as not bacterial. Fixed in `insilico_mix.BACTERIAL`, then every count-based table was rescored from `counts/` with `rescore.py` (the real-mix tables are replayed, as their inputs are deleted; with the old rule it reproduces the committed tables). Changed: `ladder`, `lod_a`, `lod_a_summary`, `consistency` (all cells) and mouse 2×150 `real_blanks` (`mf0`, 10 to 11 calls on one run); the bycatch genus LoD falls from 1e-2 to 1e-3 for default and `mf0` at 2×150 and for `--rescue` at 2×50. No blank false-positive, F1, real-mix or consistency verdict changed. Tuning F1 rose by 0.002 to 0.005 for every bycatch setting; the picks are the same (`tuning/`). Found in the post-hoc group test (`posthoc_strains/README.md`).
- **Consistency check (flagged arm (a) results):** human 2×150 Kraken2 `c0` and FastQ Screen `sens`; mouse 2×150 Kraken2 `c0`, Kun-peng `c0`, BBSplit, bycatch `mf0` and deacon `-a 2`. Each miss falls on a mix at level 0 to 1e-4, where a replicate's slice of real blank 1 had more or fewer calls than the whole blank. Arm (a) therefore understates the variation of blank calls (stage 7b).

## Known limits

These are in `PROTOCOL.md`. In short:
- Kraken2, Kun-peng and sylph are built for broad databases. That use is not tested on a 46-genome panel.
- The 2×50 reads are cut from 2×150.
- RNA-seq, low-input, FFPE and host-depleted samples are not covered.
