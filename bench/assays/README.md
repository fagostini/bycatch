# RNA-seq and 16S amplicon benchmark (bench/assays)

Accuracy of the 8 bench/mammal tools on human RNA-seq and 16S amplicon data. The design, picks and metrics were fixed in `PROTOCOL.md` (commit b556771) before any tool ran on any set. Every tool ran at its default and at its bench/mammal human 2×150 pick; nothing was tuned on these data. bycatch is our own tool; read the results with that in mind.

**Data.** All public, cut to 2×150. Human RNA-seq: 3 whole-blood blanks (2 M pairs each), real mixes of blank 1 with bacterial RNA-seq or WGS reads at 0, 1e-5, 1e-4, 1e-3 (3 replicates each), and 12 runs from 2 studies of human cells infected with *Mycoplasma* or mock-treated. 16S V3–V4: 3 blanks (300k pairs), human or phiX spiked in at 1e-4 to 1e-1 (3 replicates), and 6 ZymoBIOMICS mock-community runs from 3 studies. Sets and their sources: `sources.tsv`, `SHA256SUMS.sets`.

## Results

All numbers are from `results/` (pre-registered) unless marked post hoc. Per-read tools: bycatch, Kraken2, Kun-peng, deacon, BBSplit, FastQ Screen. Sample-level tools: sylph, sourmash.

### Two properties of the data shape every RNA-seq result

- **Blank 1 carries real *E. coli*.** Every per-read tool calls 3,149–3,256 bacterial pairs per million on it (`rna_blanks.tsv`), nearly all *E. coli* (confirmed by BLAST, below); sylph also names *E. coli*. The other two blanks give 231–459 (SRR30751795) and 796–1,538 (SRR27537819) per million. The protocol takes T and the real-mix host from blank 1, so:
  - T is about 3,300 per million for every tool, and every arm (a) LoD sits at the same 3e-4 rung (`lod_a_summary.tsv`).
  - Every own rule that fires on any bacterial call fires on the level-0 mixes (3 of 3 for all tools but deacon; `lod_b.tsv`), so the "any call" LoD of arm (b) is 1e-5 for all of them and says nothing.
  - Fraction estimates are dominated by the blank: bycatch and Kraken2 estimate about 0.0031–0.0032 bacterial at every level, so the fraction error is about 313× at 1e-5, 31× at 1e-4 and 2.9× at 1e-3 for both (`mixes.tsv`).
- **The 16S blanks are 16–51 % human.** Every tool calls 160,000–508,000 human pairs per million on them (`s16_blanks.tsv`): off-target amplification of host DNA, common in low-biomass 16S libraries. A human spike of 1e-4 to 1e-1 on top of this is not detectable by the uniform rule for any tool (`s16_spike_lod.tsv`).

### RNA-seq: naming the spiked species in the real mixes

Detection of the spiked species by name (own rule), replicates of 3, at 1e-5 / 1e-4 / 1e-3 (`mixes.tsv`, `species_ok`):

| Tool | RNA spike | WGS spike |
|---|---|---|
| bycatch default | 3 / 3 / 2 | 3 / 3 / 3 |
| bycatch mf0 | 3 / 3 / 2 | 3 / 3 / 3 |
| Kraken2 c0 | 3 / 3 / 3 | 2 / 2 / 3 |
| Kun-peng c0 | 3 / 3 / 3 | 1 / 2 / 3 |
| Kun-peng c0.05 | 2 / 3 / 3 | 1 / 2 / 3 |
| BBSplit m0.76 | 3 / 3 / 3 | 1 / 3 / 3 |
| FastQ Screen default | 0 / 1 / 3 | 0 / 2 / 3 |
| FastQ Screen sens | 0 / 0 / 3 | 0 / 2 / 3 |
| sourmash | 0 / 0 / 1 | 0 / 0 / 2 |
| sylph | 0 / 0 / 0 | 0 / 0 / 2 |
| deacon | no species (host / non-host only) | |

bycatch names the spike at 1e-5 in all 6 mixes; the one miss is the 1e-3 RNA mix of *B. diazoefficiens*.

### RNA-seq: read type (rRNA vs other transcripts vs WGS)

Median share of a pool's pairs given its own species, over the panel species (`read_type.tsv`; rRNA pairs are those matching SortMeRNA's database, 19.3 % of the RNA pool pairs):

| Tool | rRNA | other RNA | WGS |
|---|---|---|---|
| Kraken2 c0 | 0.82 | 0.93 | 0.89 |
| Kun-peng c0 | 0.82 | 0.93 | 0.89 |
| BBSplit m0.76 | 0.78 | 0.93 | 0.86 |
| bycatch mf0 | 0.81 | 0.92 | 0.86 |
| bycatch default | 0.75 | 0.90 | 0.84 |
| FastQ Screen default | 0.17 | 0.81 | 0.81 |
| FastQ Screen sens | 0.09 | 0.71 | 0.72 |

Every tool assigns bacterial RNA at least as well as WGS reads. On rRNA, bycatch default names the species for 75 %, 7 points below Kraken2: conserved rRNA k-mers are shared between panel species and bycatch does not count shared sequence. FastQ Screen multi-maps rRNA and names the species for under 20 %.

### RNA-seq: *Mycoplasma*-infected runs

7 infected runs (3 *M. hominis*, in the panel; 2 *M. pneumoniae*, 2 *M. genitalium*, not in the panel) and 5 mock controls (`myco_summary.tsv`):

- **Uniform rule (pre-registered T from blank 1):** 0 of 7 infected runs positive for every tool. The *M. hominis* runs hold 1,080–1,380 bacterial calls per million, under T.
- **Uniform rule, post hoc (T from the cleanest blank, below):** 4–5 of 7 infected runs positive and 0 of 5 controls, for every per-read tool. All find the 3 *M. hominis* runs; Kraken2, Kun-peng and FastQ Screen sens also find both *M. genitalium* runs, the others one. No tool finds *M. pneumoniae*.
- **Own rules:** every per-read tool except deacon flags all 7 infected runs, but also 3–5 of the 5 controls, which hold 15–90 bacterial calls per million. sylph and sourmash flag none.
- **Naming *M. hominis*** in its 3 runs: Kraken2, Kun-peng and BBSplit name it in all 3 (BBSplit also in both *M. genitalium* runs), FastQ Screen default in 1, bycatch in none. bycatch finds about 2,200 *M. hominis* pairs per run but marks the row `low_diversity`, which its own rule does not report: RNA-seq reads pile onto a few highly expressed genes, so they hit few distinct markers.

### 16S (a): human and phiX in a 16S library

- **phiX:** every per-read tool except deacon detects 1e-4 by the uniform rule (`s16_spike_lod.tsv`). bycatch's own rule misses phiX in 3 of 12 mixes, at 1e-3 and 1e-2 (`s16_spikes.tsv`): there the phiX row is marked `low_diversity`, since phiX is 5.4 kb and its reads saturate its markers. Its EM estimate is right regardless (0.00101 at 1e-3, 0.0999 at 1e-1).
- **Human:** not detectable on top of the blanks' own 16–51 % human, by any tool and either rule; own-rule "detection" by the other tools is of the human already there. bycatch marks the host row `low_diversity` on the 16S blanks (off-target host amplicons hit few loci), which is correct.
- **Unassigned share on the 16S blanks** (`s16_blanks.tsv`): 1–3.5 % for Kraken2, Kun-peng c0, BBSplit and FastQ Screen sens; 12–16 % for bycatch default, 6–10 % for bycatch mf0.

### 16S (b): ZymoBIOMICS mock community, genus level

Median over 6 runs (`mock_summary.tsv`; L1 distance to Zymo's 16S composition, 0 = exact, 2 = disjoint):

| Tool | Recall | Precision | L1 |
|---|---|---|---|
| BBSplit m0.76 | 1.00 | 1.00 | 0.41 |
| Kun-peng c0 / c0.05 | 0.88 | 1.00 | 0.40 |
| Kraken2 c0 | 0.88 | 0.94 | 0.41 |
| bycatch mf0 | 0.88 | 1.00 | 0.42 |
| bycatch default | 0.88 | 1.00 | 0.56 |
| FastQ Screen default | 0.75 | 0.38 | 0.98 |
| FastQ Screen sens | 0.56 | 0.54 | 1.10 |
| sylph, sourmash | 0 | – | – |

bycatch default never names a genus outside the mock; bycatch mf0 adds *Klebsiella* in 2 of 6 runs, Kraken2 adds *Corynebacterium*, *Klebsiella*, *Ligilactobacillus* or *Sphingomonas* in 3 of 6. bycatch default's composition is further from Zymo's (L1 0.56); at `--min-frac 0` it is level with Kraken2 (0.42). Why default is further off was not examined. sylph and sourmash compare genome-wide sketches and find nothing in amplicons, as stated in the protocol.

### Secondary

- **Consistency:** arm (a) in-silico draws agree with the real mixes for all 189 tool × mix pairs (99 % binomial interval; `consistency.tsv`).
- **BLAST check of blank calls** (`results/blast/`): see below.

### BLAST check of the RNA-seq blank calls

`blast_check.sh` (bench/mammal's script and rules, unchanged): up to 50 bacterial calls per per-read tool at its default, pooled over the 3 blanks, plus reads that every naming tool names as one non-human organism (`disputed_blank`); 300 rows, 296 reads; R1 sent to NCBI `blastn -remote`, megablast, `core_nt`; the top hit's kingdom decides. Only the blank categories apply: per-read calls were kept only for the blanks.

| Tool | Bacterial calls per million (3 blanks) | Checked | Bacterium by BLAST | Adjusted per million |
|---|---|---|---|---|
| bycatch default | 1,211 | 43 | 43 | 1,211 |
| deacon a2 | 1,458 | 43 | 43 | 1,458 |
| Kraken2 c0 | 1,508 | 43 | 43 | 1,508 |
| BBSplit m0.76 | 1,548 | 42 | 41 | 1,511 |
| FastQ Screen default | 1,566 | 43 | 41 | 1,493 |
| Kun-peng c0 | 1,591 | 43 | 41 | 1,517 |

- 290 of 300 checked rows hit a bacterium, none a human sequence; 39 of 43 disputed reads are bacterial, 4 have no hit (`blast_summary.tsv`).
- On blank 1, 203 of 210 checked reads hit *E. coli* (taxid 562): the contamination is real. The calls on the other two blanks hit other bacteria.
- So the blank calls are real bacterial reads, not false calls, for every tool; the blanks are not clean enough to measure a false-call rate. bycatch makes the fewest calls on them.
- Kun-peng's and deacon's per-read files hold 5.77–5.78 M of the 6 M pairs; their rates use those counts, as in bench/mammal.

## Deviations

Changes made after the protocol commit, each dated, with its reason. All were made before any tool ran on any set.

1. **2026-12-18: bycatch at 1727685, not ae5a881.** `main` was merged into the branch (safe index writes, input guards). The human bycatch index built at ae5a881 is byte-identical to one built at 1727685, so it is kept; every scan uses 1727685.
2. **2026-12-18: mock study PRJEB67827 replaced by PRJNA1065643.** For PRJEB67827's three runs, ENA's `read_count` counts both mates. NCBI SRA gives 26,960, 42,353 and 43,619 pairs, below the protocol's 50,000-pair minimum, so the study does not qualify. `repick_mock.py` took the next study in `pick_mock`'s order after those already examined, by the same rule plus a pair-count check (read_count halved when base_count / read_count is below 1.5 × the modal R1 length), retrying ENA read errors up to 3 times. PRJNA768350 and PRJNA824056 failed the 16S primer check, PRJNA1034814 gave only read errors, and PRJNA1065643 qualified with 2 runs (positive controls labelled Zymo D6305; 119,602 and 92,338 pairs). The mock arm has **6 runs from 3 studies**, not 7. `sources.tsv` and `pick.log` (`mock_repick` lines) record the change.
3. **2026-12-18: two mock runs fetched from NCBI SRA.** ENA stopped serving SRR27587611 and SRR27587622 mid-download. They were fetched with `prefetch` + `fasterq-dump` (sra-tools 3.4.1, own environment) by `sra_fallback.sh` and cut by the same code and slices as every other run (`../mammal/fetch_real.py`). Same reads, other mirror; listed in `fetch_sources.tsv`.
4. **2026-12-18: blinding, one early look.** To check that the runs worked, three count tables of the first set (`contam_rna`: bycatch default, Kraken2 c0, deacon a2) were read right after they were written: the share of pairs called anything but host or unassigned, per read type (0.84–0.90). No setting, rule or set was changed after it, and no other table was read before every run finished.
5. **2026-12-18: completion check fixed.** `run_assays.sh` expected 16 count tables per set, but the tool settings give 11 (bycatch 2, Kun-peng 2, FastQ Screen 2, the other five 1 each). The check now counts the settings instead of a fixed number. No run was changed or repeated; the run pass already under way keeps the old check, and a second pass that skips every finished table marks the runs done.
6. **2026-12-19: read-type step skips sample profiles.** `score_assays.py` item 5 read sylph's and sourmash's tables as per-read count tables and stopped. It now skips them, as every other per-read step already did. No rule changed.

## Post hoc: arm (a) and the Mycoplasma uniform rule on the cleanest blank

Not pre-registered; added 2026-12-19 after reading the pre-registered results. RNA-seq blank 1 (SRR17119296, whole blood), which the protocol uses as arm (a)'s host pool and for T, carries real *E. coli*: every per-read tool calls it at about 3,000 per million pairs (median over tools 3,218 per million, against 326 and 947 for the other two blanks). T is then about 3,300 per million for every tool, every arm (a) LoD sits at the same 3e-4 floor, and no infected *Mycoplasma* run reaches T.

Rule: rerun the same code with the blank of lowest median bacterial calls per million over the per-read tools (`rna_blanks.tsv`): SRR30751795. Command: `score_assays.py results/posthoc_cleanest_blank SRR30751795`. Only arm (a) and the *Mycoplasma* tables are kept (`lod_a*.tsv`, `myco*.tsv`); the real mixes are built on blank 1 and are not rescored.
