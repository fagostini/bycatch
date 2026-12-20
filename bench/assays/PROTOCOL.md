# RNA-seq and 16S amplicon benchmark: protocol (pre-registered)

This file, `pick_assays.py`, `zymo.tsv` and `sources.tsv` (the picks) are committed before any tool runs on any set of this benchmark. Any later change is listed under "Deviations" in `README.md`, with its date and reason.

bycatch is our own tool. Every rule below is fixed before any result is seen.

## Why

bench/mammal scored contamination calls on human and mouse **WGS** and stated "Not covered: RNA-seq". bench/scaling timed 16S amplicon and human RNA-seq data but scored no calls. This benchmark asks, for those two kinds of library:
- **Human RNA-seq:** how often does each tool call bacteria in clean samples, how little bacterial material does it detect, does it find a real *Mycoplasma* infection, and how well does it estimate the fraction?
- **16S amplicon:** does each tool notice human DNA and phiX in a 16S library, and what does it make of the bacteria in a mock community of known composition?

## What is reused from bench/mammal

Unchanged, so that the scores compare with bench/mammal's human 2×150 results:
- **Tools and versions** (`../mammal/env*.lock.yml`, bycatch at this benchmark's commit): bycatch, Kraken2 + Bracken, Kun-peng (`hashshard` of the Kraken2 DB), deacon, sylph, sourmash, FastQ Screen, BBSplit. Commands: `../mammal/run_tools.sh`.
- **Calls and converters** (`../fair/calls*.py`, `taxmap.py`): every pair is host, a panel organism, `bacterial` (bacteria only, not one organism) or `unassigned`. phiX and EBV are footnotes.
- **The human index**: GRCh38 primary assembly + the 44-bacteria panel + phiX + EBV (`../mammal/genomes.tsv`), built by `../mammal/build_indexes.sh human`.
- **Settings: no new tuning.** Each tool runs at its default and at its bench/mammal human 2×150 pick (`../mammal/tuning/picks.tsv`). This tests whether settings chosen on WGS carry over to these libraries.
- **Read length:** every read is cut to its first 150 cycles (`../mammal/fetch_real.py`), as in bench/mammal; Bracken uses its `-l 150` database.
- **Metrics code:** Wilson interval, detection threshold T, LoD rule, fraction error and the consistency check from `../mammal/insilico_mix.py` and `score_mammal.py`.
- **BLAST check** (`../mammal/blast_check.sh`) on disputed labels and on calls in clean samples.

## Second index: `human16s`

For the mock community only: the human index plus the three mock species the panel lacks, *Salmonella enterica*, *Limosilactobacillus fermentum* (both already chosen in `../mammal/genomes.tsv` as off-panel read sources; that assembly is used) and *Listeria monocytogenes* (its RefSeq reference genome). The three join the `Bacteria` group like every panel bacterium. Built with the same script, given this genome list.

## Read sources (`pick_assays.py`, results in `sources.tsv`, log in `pick.log`)

All runs are public, open access, paired Illumina, and fetched from ENA as the head of each mate file. Read names carry their source (`<source>_<n>`), so every pair's truth is its provenance; **no read is filtered**.

| Role | Rule |
|---|---|
| `rna_blank` (3) | Human bulk RNA-seq of whole blood, NovaSeq 2×150/151, ≥ 25 M pairs. Studies were judged from their titles on 2026-12-18, before any tool ran, and are tried in the listed order (`BLANK_STUDIES`): no infection in the study design, no cell lines (they may carry *Mycoplasma*), no single-cell. The lowest-accession run per study whose first 100 reads have modal length 150–151 and NovaSeq instrument ids. |
| `rna_pool` | Per panel bacterium: the lowest-accession ENA run with RNA-Seq strategy, TRANSCRIPTOMIC source, paired, Illumina, ≥ 1 M pairs and modal length 100–301 (at most 15 tried). The library type (rRNA-depleted or not) is whatever the run is; it is not filtered. Species with none are listed. |
| `wgs_pool` | The bench/mammal real isolate runs (`../mammal/genomes.tsv` `real_run`), as there. |
| `myco_infected`, `myco_control` | Studies of human cells infected in vitro with a *Mycoplasma* species, with uninfected controls, whose sample titles name both groups (`MYCO`, read 2026-12-18): PRJNA1166329 (BPH-1 cells, *M. hominis*, in the panel; Mh vs Mock) and PRJNA742024 (HeLa cells, *M. pneumoniae* and *M. genitalium*, not in the panel; Mp and G37 vs PBS). Three other studies found (PRJNA1156321, PRJNA1108658, PRJNA792730) do not name their groups clearly and are not used. *Trichomonas*-only and co-infected samples are not used. Up to 3 runs per study and label, lowest accession first. |
| `16s_blank` (3) | The bench/scaling 16S project (PRJNA596776, MiSeq 2×301 V3–V4): the 3 lowest-accession runs with ≥ 300,000 pairs, modal length 250–301, and a 16S primer at the start of ≥ 50 % of R1. |
| `mock` | Illumina paired amplicon runs (≥ 50,000 pairs) whose sample title names the even ZymoBIOMICS Microbial Community Standard (D6300 or its DNA, D6305) and no other Zymo standard (Log, Gut, Fecal, II, ITS). Studies with ≥ 2 such runs, lowest study accession first, up to 3 studies and 3 runs each, with a 16S primer at the start of ≥ 50 % of R1. |
| `spike_human` | HG002 GIAB WGS (SRR14724532), bench/mammal's human real blank 1. |
| `spike_phix` | The lowest-accession paired Illumina WGS run of phiX174 (taxid 10847) with ≥ 1 M pairs and modal length 100–301. |

**Picks (2026-12-18, before any tool ran on any set):**
- 3 RNA-seq blanks (3 studies, NovaSeq, 36–77 M pairs).
- RNA pools for 29 of 44 panel bacteria. None for the 9 Mollicutes, *S. paucimobilis*, *A. xylosoxidans*, *C. amycolatum*, *H. hepaticus*, *M. intestinale*, *B. thetaiotaomicron* (`pick.log`). So *M. hyorhinis*, the culture species of the real mixes, has no RNA pool, and the RNA mixes take the fallback species.
- 7 *Mycoplasma*-infected runs (3 *M. hominis*, 2 *M. pneumoniae*, 2 *M. genitalium*) and 5 controls, from the 2 studies.
- 3 16S blanks; 7 mock runs from 3 studies (PRJEB67827, PRJEB73593, PRJNA762081); phiX spike ERR266411.

**Mock truth (`zymo.tsv`):** the 8 bacteria and their "16S only" theoretical composition from Zymo's instruction manual (Ver. 1.3.0, 2023). The two yeasts have no 16S gene and are not scored.

## Sets

| Set | Built from | Pairs |
|---|---|---|
| `rna_blank_<run>` × 3 | pairs 1–2 M of each blank run | 2,000,000 |
| blank 1 mix host | pairs 2,000,001–5,000,000 of blank 1 | (for the real mixes) |
| `contam_rna` | each `rna_pool` run's first 20,000 pairs, concatenated | 20,000 per species |
| `contam_wgs` | each `wgs_pool` run's first 20,000 pairs, concatenated | 20,000 per species |
| `rnamix_<src>_r<k>_<f>` | `../mammal/mix_real.py`: blank 1's mix host + one pool, f = 0, 1e-5, 1e-4, 1e-3, replicates r1–r3 with *R. pickettii* (reagent), *C. acnes* (skin), *M. hyorhinis* (culture), as in bench/mammal human; `src` = rna or wgs | 1,000,000 each, 24 (the 3 at f = 0 are shared) |
| `myco_<run>` | each infected or control run, pairs 1–2 M | 2,000,000 |
| `16s_blank_<run>` × 3 | each 16S run, pairs 1–300,000 | 300,000 |
| `16smix_<spike>_r<k>_<f>` | 16S blank k + human or phiX spike pairs replacing host pairs at random positions (seeded), f = 1e-4, 1e-3, 1e-2, 1e-1, r1–r3 (one per 16S blank) | 300,000 each, 24 |
| `mock_<run>` | each mock run, pairs 1–300,000 or the whole run | ≤ 300,000 |

If a real-mix species has no `rna_pool`, the next species of its category with one takes its place, as in bench/mammal.

## Runs

Every tool and setting (default and bench/mammal pick) on every set, 16 threads, with the human index; the mock sets with `human16s`. Count tables and each tool's own report are kept; per-read outputs only where the BLAST check needs them.

## Metrics (`score_assays.py`)

Per tool and setting. A **bacterial call** is any panel bacterium or `bacterial`.

**RNA-seq**
1. **Calls on clean RNA-seq:** bacterial calls per million pairs on each `rna_blank`, 95 % Wilson interval, with a hotspot table of the organisms called. Real blood may hold real bacterial RNA, so these are upper bounds; reported raw and after the BLAST check.
2. **LoD, arm (a), in-silico draws:** as bench/mammal, with the host count table of blank 1 instead of a simulated blank: 1,000,000-pair samples, k = round(f × 10⁶) pairs from one pool, levels 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 1e-2, 100 draws, seed 7; T = max(3, 99th percentile of 100 blank-only draws); LoD = lowest level from which every higher level is detected in ≥ 95 % of draws. Per pool, and the median over species; RNA and WGS pools apart.
3. **LoD, arm (b), each tool's own rule, on the real mixes,** with bench/mammal's rule per tool; and the fraction error |estimated − true| / true at each level.
4. **Mycoplasma runs:** a run is positive when the tool's bacterial calls per million pairs reach T (from the 1 M-pair blank-only draws of item 2; the runs hold 2 M pairs), and, separately, by each tool's own rule of item 3 (the only rule for sylph and sourmash). Per tool: positives among infected runs (sensitivity) and among control runs (false positives), and for *M. hominis* whether the species is named. The off-panel species (*M. pneumoniae*, *M. genitalium*) can only be found as `bacterial` or as a panel relative.
5. **Recall by read type:** the share of pool pairs called bacterial, for RNA and WGS pools of the same species, and within RNA pools for rRNA and other reads. rRNA pairs are those where either mate shares a 31-mer with SortMeRNA 4.3.4's default rRNA database (`smr_v4.3_default_db.fasta`: SILVA- and Rfam-derived 16S, 23S, 18S, 28S, 5S and 5.8S references), found with `bbduk.sh` k = 31 (BBMap, already in the environment). They are renamed `<species>__rrna_<n>` in `contam_rna` before any tool runs, so every tool's count table splits them; arm (a) merges the two halves of each species.

**16S (a): contaminants in a 16S library**
6. Per spike (human, phiX), level and tool: detected by the uniform rule (host or phiX calls ≥ T₁₆ = max(3, 99th percentile of those calls in 100 draws of 300,000 pairs from the three 16S blanks pooled)) and by each tool's own rule of item 3 with human or phiX in place of the panel bacteria; and the fraction error of the estimated human or phiX fraction (per-read: calls / pairs; own estimate where the tool gives one).
7. **Host calls on 16S reads:** pairs of the 16S blanks called host, per million.

**16S (b): mock community** (`human16s`)
8. Genus level, per run: recall (mock genera called), precision (called genera in the mock / all genera called), counting a genus as called when its calls reach 0.1 % of the run's bacterial calls, or by the tool's own rule for the sample-level tools. Also the L1 distance between the estimated genus composition and Zymo's 16S composition, and the share of pairs left unassigned.

**Secondary:** host pairs not called host on the RNA blanks, footnote calls, deacon's binary scores, the consistency check of arm (a) against the real mixes (99 % binomial interval).

**Blinding:** `score_assays.py` writes nothing to `results/` until every tool and setting has a done marker for every set.

## Known limits, stated in advance

- **k-mer tools and conserved genes.** bycatch counts no sequence shared between organisms, and 16S and rRNA reads are largely shared between bacteria, so it will leave many of them unassigned and may name few mock genera. Kraken2 and Kun-peng send shared reads to a higher taxon. sylph and sourmash compare genome-wide sketches, and an amplicon covers a tiny part of a genome, so they may detect little on 16S. All are reported, not excluded.
- **Poly-A RNA-seq holds little bacterial RNA,** so a real infection can leave few bacterial reads; the *Mycoplasma* runs show this as it is.
- **Real blood and real cell cultures carry their own bacteria and reagent contamination.** The blank rates are upper bounds; the control runs of the *Mycoplasma* studies may hold real *Mycoplasma*.
- **Spikes are mixed in silico** from real reads, not made in the lab.
- **The settings were tuned on WGS.** A tool whose best setting differs on RNA-seq or 16S is not helped here; that is the question asked.
- **No timing.** bench/scaling covers speed.

## Storage

Indexes, per-read scratch and count tables live on the internal disk (`WORK`, default `/var/tmp/bench_assays`). Downloaded heads, pools and sets live in `DATA`, set at run time (an external drive). Raw downloads are deleted once their pools are cut; `WORK` and `DATA` are deleted when the results are committed.
