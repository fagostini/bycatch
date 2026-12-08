# Mammalian-host benchmark: protocol (pre-registered)

This file, `panel.tsv`, `genomes.tsv`, `blanks.tsv` and `pick_sources.py` are committed before any tool runs on any set of this benchmark. Any later change is listed under "Deviations" in `README.md`, with its date and reason.

bycatch is our own tool. Every rule below is fixed before any result is seen. Each tool's settings come only from its own documentation or paper.

## Why a new benchmark

The cod-host benchmark (`bench/fair`) and the yeast-host public sets (`bench/public`) left three problems:

1. **The real-read truth came from an aligner.** The public real tiers kept only pairs that bowtie2 mapped with MAPQ ≥ 10. Those are the pairs that bowtie2-based tools (FastQ Screen) and other aligners (BBSplit) place best.
2. **The panels were small** (39 Mb for the public sets). Small panels hide what alignment costs against a 3 Gb host: index size, RAM, speed, repeats and multi-mapping.
3. **The scores did not fit the common use case.** Macro F1 at a 10 % contamination mix rewards naming every read. The common question is different: is a human or mouse sample contaminated with bacteria at all, at realistic levels (0.001–1 %), and how much?

This benchmark keeps the earlier rules: pre-registration, defaults plus one tuned setting, frozen versions, no tuning on scored data. It changes the hosts, the panel, the truth and the metrics.

## Hosts

| Host | Index | Simulated host reads | Real host reads (blanks) |
|---|---|---|---|
| human | GRCh38.p14 (GCF_000001405.40): the Primary Assembly unit (chromosomes, unlocalized and unplaced scaffolds, chrM). No alt loci, patches, decoys or chrEBV. | HG002 curated maternal and paternal assemblies (GCA_021951015.1, GCA_021950905.1) | 3 runs, `blanks.tsv` |
| mouse | GRCm39 (GCF_000001635.27): chromosomes (chrMT included), unlocalized and unplaced scaffolds; no alt loci or patches | DBA/2J v3 (GCA_921998315.2) | 3 runs, `blanks.tsv` |

The simulated host reads come from another individual or strain than the index, as in fair.

## Panel

`panel.tsv` holds the hand-picked species list. `genomes.tsv` holds the accessions that `pick_sources.py` picked from it on 2026-12-01. Columns:

| Column | Meaning |
|---|---|
| `role` | `host`; `in_panel` (indexed, scored); `footnote` (indexed, not counted as bacteria: phiX, EBV); `off_panel` (not indexed) |
| `category` | why it is there: reagent ("kitome"), skin, culture (Mycoplasma and *Acholeplasma*), mouse (facility and gut), gut, pathogen; for off-panel: `congener` (same genus as `parent`) or `genus` (a genus absent from the panel) |
| `taxid` | NCBI species taxid, used in Kraken2 and Kun-peng library headers |
| `index` | the assembly every tool indexes (in-panel, footnotes, hosts) |
| `sim` | the assembly reads are simulated from (off-panel; hosts) |
| `real_run` | the real NovaSeq isolate run for an in-panel species, `-` if none qualifies |

**The panel has 44 bacteria, phiX and EBV**, the same in both host indexes. It includes reagent and lab contaminants, skin flora, cell-culture Mycoplasma, mouse-facility bacteria and common pathogens.

**Pick rules (`pick_sources.py`, NCBI `datasets`, RefSeq, atypical assemblies excluded):**
- **Index of an in-panel species:** the RefSeq reference genome if it is a Complete Genome. Otherwise the lowest-accession RefSeq Complete Genome. Otherwise the reference genome at its own level (only *R. pneumotropicus*, contig level).
- **Off-panel source:** the RefSeq reference genome at any level. Otherwise the lowest-accession Complete Genome. Otherwise the lowest accession.
- Assemblies are used as downloaded, with no cleaning. Host-like sequence inside a bacterial assembly is part of the real problem.

**Genome list per tool.** Every tool gets the same FASTA files in `genomes.tsv` order: host first, then in-panel, then footnotes.

## Read sources: the divergence ladder

No read is ever simulated from an indexed assembly. Every in-panel species gets reads from three rungs:

| Rung | Source | What it tests |
|---|---|---|
| `strain` | another strain of the same species (rule below) | the usual case: a contaminant whose exact strain is not in the panel |
| `congener` | an off-panel species of the same genus (`parent` column), 19 genera | a relative of a panel organism |
| `genus` | a genus absent from the panel, 15 species | a bacterium the panel does not cover |

**Strain rule (`pick_strains.sh`, stage 1, before any tool run):**
- `strain_candidates.tsv` lists up to 20 lowest-accession RefSeq Complete or Chromosome assemblies of the species, the index excluded. When none exists, it lists assemblies at any level.
- skani measures the ANI of each candidate to the index.
- The pick is the candidate at the median ANI among those with 95 % ≤ ANI < 99.9 %. The upper bound keeps resequenced copies of the indexed strain out. With an even count, it is the lower of the two middle values. Ties in ANI go to the lower accession.
- Species with no candidate get no strain rung, and the protocol says so.
- The ANI of every rung source to its nearest indexed genome is reported. It describes the ladder only.

**Outcome of the strain rule (stage 1, 2026-12-01, before any tool run):** 39 of 44 species have a strain rung (`strains.tsv`; every candidate's ANI is in `strains_ani.tsv`). Their ANI to the index ranges from 95.06 % to 99.87 % (median 98.24 %). Five species have none:
- *C. bovis*, *H. hepaticus* and *M. orale*: the only candidate is at ANI ≥ 99.9 %.
- *M. intestinale* and *S. mitis*: every candidate is below 95 %.

One candidate (GCF_022654015.1) could not be downloaded within 5 minutes and counts as `NA`.

**Real isolate reads (`real_run`).** Per in-panel species:
- The lowest run accession in ENA with: `tax_tree(taxid)`, PAIRED, WGS, GENOMIC, read_count ≥ 1 M, and instrument NovaSeq 6000, X or X Plus.
- The run's sample must not be the BioSample of the indexed assembly.
- The first 100 reads must show a modal length of 100–301 nt. Where the headers carry an Illumina instrument id, it must be a NovaSeq id (`A#####` or `LH#####`). SRA often strips the id, and then the ENA instrument model decides, as in public Addendum B. Network errors are retried 3 times.
- At most 15 candidates are tried per species.

**Outcome of the isolate rule (2026-12-01):** 35 of 44 in-panel species have a real run. There is none for:
- *C. vibrioides*, *H. hepaticus* and *R. pneumotropicus*
- five of the six cell-culture species (no NovaSeq WGS in ENA; *M. hyorhinis* has one)
- *E. faecalis*: its first 15 candidates carry non-NovaSeq ids in their headers

These species are tested with simulated reads only. With the real-mix rule below, the mix species are *R. pickettii* (reagent), *C. acnes* (skin) and *M. hyorhinis* (culture) for the human host, and *R. pickettii*, *C. acnes* and *L. murinus* (mouse) for the mouse host.

**Real blanks (`blanks.tsv`).**
- **Human:** three GIAB reference samples, open-consent (PGP / CEPH), each NovaSeq 6000 WGS, PCR-free where the library is labelled:
  - HG002 SRR14724532
  - HG005 SRR14724528
  - HG001 SRR10965088 (PRJNA603060)
  The first two come from one study (PRJNA734598); HG001 comes from another. All three passed the checks.
- **Mouse:** three runs from three different studies. Each study is a WGS of whole animals: not cultured cells, tumours, xenografts or single-cell clones.
  - The candidate studies were judged from their titles on 2026-12-01 and are listed in order in `pick_sources.py` (`MOUSE_STUDIES`).
  - Within a study, the lowest run with ≥ 25 M pairs that passes the header and length check (150 or 151 nt).
  - Picked: DRR324402 (PRJDB12484), DRR463308 (PRJDB15772) and SRR10270348 (PRJNA577183). DRR463308 has a modal length of 150, but ENA's bases per pair is 208, so some of its reads are shorter. It is kept, since the rule checks the modal length.
- **Checks for every blank:** the first 100 reads must show a modal length of 150–151, with the same instrument rule as for isolates.
- **No open sample with a known bacterial spike-in exists.** Stage 0 searched ENA study titles for spike-in, spiked, Mycoplasma and contamination studies with a human or mouse host. The one candidate, PRJNA917836 (clinical oral WGS), holds only the reads that did not map to human, and has no truth. So this arm is not run.

## Pools

Read names are `<source>_<n>`, so the truth of every pair is in its name. Rung pools are named `<species>__strain`, `<species>__congener` and `<species>__genus`. Real isolate pools are `<species>__real`.

| Pool | Seed 2 (scored) | Seed 1 (tuning) |
|---|---|---|
| host blank, simulated | 5,000,000 pairs | 2,500,000 pairs |
| host blank, real, per blank run | 2,000,000 pairs | – |
| each rung source | 20,000 pairs | 10,000 pairs |
| each real isolate | 20,000 pairs | – |

**Simulation:**
- InSilicoSeq (`iss generate`), `--model novaseq`, paired.
- Each FASTA record gets an abundance proportional to its length (abundance file), so small contigs are not over-sampled.
- Then the fair damage model from `bench/fair/mix.py`: adapter read-through for inserts shorter than the read, with insert N(350, 100), and poly-G tails on 2 % of reads.

**Real reads:**
- Streamed from the ENA FASTQ URLs.
- Host blank pool: pairs 1–2 M of the run. The real mixes (below) use pairs 2–5 M of blank 1. The timing input uses pairs 5–25 M of blank 1.
- Isolate pool: the first 20,000 pairs.
- **No read is filtered. The truth is provenance only.**

**Stage 2 clarifications (2026-12-01, before any tool run):**
- **Length.** The InSilicoSeq NovaSeq model makes 151-nt reads, and real runs have 150–301 nt. Every read, simulated or real, is cut to its first 150 cycles. Real reads shorter than 150 nt are kept as they are. Of the picked runs, only the *P. aeruginosa* isolate (DRR1244982) has short reads: all of them, mean 124 nt, so the run was probably trimmed before upload. It passed the pick rule, because its modal length is in 100–301.
- **Case.** InSilicoSeq copies the assembly's soft-masking into the reads. Simulated reads are uppercased, as real reads are.
- **Real reads.** They are fetched by HTTP byte ranges of the head of each mate file, resumed after drops, because ENA cut long streams. Two isolate runs answered HTTP 403 at first and downloaded fine on retry, so no run was replaced.

**2×50.** Every pool, simulated or real, is also cut to its first 50 cycles per mate, as in public Tier 2c. Both lengths are scored, and scores are compared within one length only.

**Contaminant pools are shared.** All rung and isolate pools of one seed and length are concatenated into one FASTQ pair, and each host index classifies it once.

## Tools and commands

Versions are frozen in `env.lock.yml` (stage 1). They are the public-set versions unless stated:
- Kraken2 2.17.2, plus Bracken (version pinned in stage 1)
- Kun-peng 0.7.5
- deacon 0.20.0
- sylph 0.9.0
- sourmash 4.9.4
- FastQ Screen 0.16.0 with Bowtie2 2.5.5
- BBMap 40.06
- InSilicoSeq and skani (versions pinned in stage 1)
- bycatch at commit 294d444, built with `RUSTFLAGS="-C target-cpu=native"`

All classify runs use 16 threads. Each host gets its own index per tool: host + panel.

| Tool | Index | Classify |
|---|---|---|
| bycatch | `bycatch build genomes.list --out bc --jobs 4`. The genome list puts every in-panel bacterium in group `Bacteria` (third column; README "groups") and adds a window-11 index for 2×50. | `bycatch scan -i bc --host <host> --every 1 -t 16 --reads reads.tsv --mqc OUT R1 R2` |
| Kraken2 | headers `kraken:taxid\|<taxid>`, NCBI taxonomy, `kraken2-build` defaults | `kraken2 --paired --confidence C --report R --report-minimizer-data` |
| Bracken | `bracken-build -k 35 -l 150` (and `-l 50`) on the Kraken2 DB | `bracken -r <len> -l S -t 10` on each real-mix report |
| Kun-peng | `kun_peng hashshard` of the Kraken2 DB (changed in stage 4, see the stage 4 clarifications below) | `kun_peng classify -P -T C` |
| deacon | host index; contaminant index = `index union` of all non-host sequences, then `index diff` minus host | `deacon filter -a A -r 0.01` against each index |
| sylph | `sylph sketch` on the genomes | `sylph sketch -1 R1 -2 R2`, then `sylph profile` (60 min limit) |
| sourmash | `sketch dna -p k=31,scaled=1000` per genome | `gather --threshold-bp T` on the merged read sketch |
| FastQ Screen | `bowtie2-build` per genome, one `DATABASE` line each | `fastq_screen --aligner bowtie2 --tag --force [--bowtie2 OPTS]` on R1 and R2 |
| BBSplit | `bbsplit.sh build=1 ref=<fastas>` | `bbsplit.sh ambiguous2=all minid=M`. `all` writes a tied pair to every best reference, so a tie among bacteria can be told apart from a tie with the host. |

**The bacterial group for bycatch.** Every other tool can report a read as "bacterial, organism unknown": Kraken2 and Kun-peng through the taxonomy, FastQ Screen through multi-genome hits, BBSplit through ties. bycatch does it through a group. This is its documented way to give a hierarchy, and it is used once, fixed in advance.

## Calls

Every converter maps a pair to one of these:
- the host
- a panel organism (bacterium or footnote)
- `bacterial`: evidence only from bacteria, but not one organism
- `unassigned`: no evidence, or evidence shared with the host or a footnote

| Tool | `bacterial` when |
|---|---|
| bycatch | the read's call is the `Bacteria` group |
| Kraken2 / Kun-peng | the taxid lies inside Bacteria (taxid 2) but above every panel species |
| deacon | contaminant index only. deacon names no organism, so all its contaminant calls are `bacterial`, footnotes included, and it gets binary scores only. |
| FastQ Screen | the pair hits two or more genomes, all of them panel bacteria |
| BBSplit | the pair's mates land in the files of two or more references, all of them panel bacteria |

Hits that include the host stay `unassigned` (multi-genome) or count as host (deacon `both`), as in fair. The converters `calls.py`, `calls_fqscreen.py`, `calls_bbsplit.py` and `taxmap.py` get these rules, with self-tests, in stage 1, before any run.

**A bacterial call** is any panel bacterium or `bacterial`. phiX and EBV are footnotes: they are reported apart, never counted as bacteria and never as false positives.

## Metrics (`insilico_mix.py`, `score_mammal.py`)

All primary metrics are per host, read length and tool setting.

1. **Host false-positive rate.**
   - Bacterial calls per million pairs of the simulated host blank, with a 95 % Wilson interval. This is the primary figure, because its truth is clean.
   - A hotspot table lists the panel organisms the false calls go to.
   - The same rate on each real blank is reported next to it as "calls on real blanks", raw and after the BLAST check. Real samples carry real bacteria and real EBV.
2. **Limit of detection (LoD), arm (a): in-silico draws.**
   - A sample has 1,000,000 pairs: `k` = round(f × 10⁶) pairs drawn without replacement from one contaminant pool's count table, and 10⁶ − k from the simulated host blank's count table.
   - The levels f are 1e-5, 3e-5, 1e-4, 3e-4, 1e-3 and 1e-2, with 100 draws per level, seed 7.
   - **Detection threshold:** T = max(3, the 99th percentile of bacterial calls over 100 blank-only draws), for the same tool, setting, host and length.
   - **Detected:** bacterial calls ≥ T. A species-correct detection also needs calls of the right species ≥ max(3, the 99th percentile of that species' calls on blank draws).
   - **LoD:** the lowest level detected in ≥ 95 % of draws.
   - It is reported per pool (each strain, congener, genus and real isolate pool), and as the median over species within each rung.
3. **LoD, arm (b): each tool's own rule, on real mixes.**
   - The real mixes are real blank 1 plus one real isolate pool, 1,000,000 pairs.
   - Levels 0, 1e-5, 1e-4 and 1e-3, with 3 replicates. Each replicate uses its own host pairs and its own contaminant species, so there are 12 mixes per host and length.
   - The 3 species are the first in `panel.tsv` order with a real run in category reagent, then skin, then culture. For the mouse host, the third comes from category mouse. When a category has no species with a real run, the next category takes its place.
   - Each tool's own detection rule:
     - bycatch: the organism or group row is reported and not flagged
     - Kraken2: a Bracken species row (Bracken's own `-t 10` threshold). The Kraken2 docs give no fixed distinct-minimizer threshold, so distinct minimizers are reported but not used as a rule.
     - Kun-peng: its report row ≥ 10 reads
     - deacon: none (the uniform rule is used)
     - FastQ Screen: % one-genome hits > 0 for a bacterial genome
     - BBSplit: refstats row with ≥ 10 assigned pairs
     - sylph: any panel genome in `profile` (default ANI cut-off)
     - sourmash: any panel genome in `gather`
4. **Error of the estimated contamination fraction.** |estimated − true| / true at each level.
   - Arm (a): from bacterial calls.
   - Arm (b): from each tool's own estimate: bycatch's EM estimate, Kraken2 and Kun-peng through Bracken where it runs, sylph sequence abundance, sourmash `f_unique_weighted`.
5. **Recall along the ladder.** Per rung, the share of pairs called bacterial (any non-host call, for off-panel pools).
   - Species naming is scored for the `strain` rung and real isolates only.
   - For congener and genus pools, a host call is an error; naming the panel relative is reported apart, not counted as an error.

**Secondary:**
- macro F1 over in-panel species at f = 1e-2 (arm a), for continuity
- host pairs not called host
- footnote calls
- deacon binary scores

**Consistency check (pre-registered):** the per-read tools' bacterial calls on the 12 real mixes must fall within the 99 % binomial interval predicted from the pool count tables. A tool that fails gets a deviation note, and its arm (a) results get a flag.

## Tuning

Seed-1 pools only, and the pick is committed before any seed-2 run.

**Rule:** among a tool's settings, take the one with the highest contamination F1 at f = 1e-3, computed from seed-1 count tables as in arm (a) with all strain pools pooled, among the settings whose seed-1 simulated blank rate is ≤ 2 per million. Ties go to the default; with no eligible setting, the default is used. Sample-level tools (sylph, sourmash) take the lowest fraction error at 1e-3 on seed-1 real-format mixes built the same way.

| Tool | Settings (default first) | Source |
|---|---|---|
| bycatch | default; `--rescue`; `--min-frac 0`; `--min-frac 0.3`; 2×50 only: window-11 index | README |
| Kraken2 | `--confidence` 0, 0.05, 0.1, 0.2, 0.5 | Kraken2 manual |
| Kun-peng | `-T` 0, 0.05, 0.1, 0.2, 0.5 | Kun-peng README |
| deacon | `-a` 2, 1, 3 | deacon README |
| FastQ Screen | default (`--very-fast-local`); `--bowtie2 "-D 15 -R 2 -N 0 -L 20 -i S,1,0.75"` (the `--sensitive-local` values); `--bowtie2 "-D 20 -R 3 -N 0 -L 20 -i S,1,0.50"` (the `--very-sensitive-local` values) | FastQ Screen and Bowtie2 manuals |
| BBSplit | `minid` 0.76, 0.90, 0.97 | BBSplit / BBMap docs |
| sylph | `-m` 95, 90 | sylph manual |
| sourmash | `--threshold-bp` 50000, 2000 | sourmash docs |

**Stage 1 finding (2026-12-01, before any benchmark run).** FastQ Screen 0.16.0 builds its command as `bowtie2 <--bowtie2 options> -k 2 --very-fast-local ...`. The preset it appends after the user's options wins, so `--bowtie2 "--very-sensitive-local"` or `"--end-to-end ..."` changes nothing: on chr21, all three of the first settings gave the same hit rates. Explicit values do override the preset: the `--very-sensitive-local` expansion mapped 6,111 reads against 4,689. The settings are therefore the explicit expansions of the two more sensitive local presets. An end-to-end mode is not possible through FastQ Screen, and is dropped.

**Stage 4 clarifications (2026-12-02, before any Kun-peng or FastQ Screen result).** Two tool limits came up in a test on 20 k seed-1 pairs:
- **Kun-peng.** `kun_peng build` 0.7.5, the latest release, assigns wrong taxa with this panel. *M. tuberculosis* reads came back as human, EBV, *Mycoplasma* or *Achromobacter*, changing between builds, while the build's `seqid2taxid.map` was correct. Builds of up to 17 genomes were correct; the fault appears once *C. amycolatum* joins them. By user decision, the Kun-peng index is now Kun-peng's documented conversion of the Kraken2 DB, `kun_peng hashshard`. Kun-peng then classifies with the same k-mer table as Kraken2, so any difference between the two comes only from the classifier. On a 40 k-pair test, 99.5 % of the pairs Kun-peng classified got the same taxid as with Kraken2. Its build cost is the Kraken2 build plus `hashshard`, which takes about 20 s.
- **FastQ Screen.** FastQ Screen 0.16.0 accepts at most 32 genomes, because it stores 2 bits per genome in one 64-bit integer. The 47 genomes therefore run as two confs on the same reads: the host plus the next 31 genomes, then the other 15. FastQ Screen aligns each genome on its own, so concatenating the two runs' per-genome codes (`calls_fqscreen.py`, self-tested) gives the same calls as one 47-genome run. The run time equals one run's, since the host is aligned once.
- **Arm (a) details left open above,** fixed in `insilico_mix.py` before any pick:
  - The tuning F1 is per pair: a contaminant pair with a bacterial call is a true positive, a host pair with one a false positive, a contaminant pair without one a false negative. It is the mean over 100 draws.
  - F1 values are compared after rounding to 3 decimals, so near-ties go to the default.
  - The LoD is the lowest level from which every higher level is detected in ≥ 95 % of draws. A level that fails above a passing one therefore does not count.
  - A level needing more pairs than the pool holds is not scored.
- **Sample-level tuning details left open above,** fixed in `tune_mixes.sh` and `insilico_mix.py tune_sample` before any sylph or sourmash result was read:
  - The seed-1 real-format mixes follow the real-mix design (`mix_real.py`): 1,000,000 pairs at f = 1e-3, 3 replicates, replicate r with the r-th real-mix species of the host. The host is the seed-1 simulated blank, and the contaminant is that species' seed-1 strain pool. The blank holds 2.5 M pairs, so the replicates start at host pairs 0, 1 M and 1.5 M, and replicate 3 shares 0.5 M host pairs with replicate 2.
  - The estimate is the sum over panel bacteria of sylph `Sequence_abundance` / 100 or sourmash `f_unique_weighted`. It is 0 when no bacterium is reported. The score is the median fraction error over the 3 replicates, compared after rounding to 3 decimals; ties go to the default. A setting with a failed or timed-out run is not eligible.
  - sylph is slow with a mammalian host in its database. `profile` spends more than 27 min on one thread reassigning k-mers for a 1 M-pair sample, against 0.2 s with a panel-only database. The 60 min limit stands. A panel-only database is not an option, because `Sequence_abundance` is normalised to the detected genomes, so without the host the contaminant reads as 100 %.

**Human picks (stage 4c, 2026-12-03, committed before any seed-2 run):** `tuning/picks.tsv`, from the seed-1 tables in `tuning/`.
- **sylph at 2×150:** 4 of its 6 runs hit the 60 min limit; one run per setting finished. Neither setting is eligible, so the default (`-m 95`) is used by rule.
- **sylph at 2×50:** all runs finished in about 5 min. Both settings missed 2 of the 3 contaminants and tie, so the default is kept.
- **sourmash at 2×150:** both thresholds tie, so the default is kept. At 2×50, the default threshold of 50,000 bp reports no contaminant, and 2,000 bp is picked.

**Stage 4d notes (2026-12-03, before any seed-2 run):**
- **Per-read calls for the BLAST check.** The converters (`bench/fair/calls*.py`) gained an optional per-read output (`PER_READ`). It does not change the counts: identical tables were checked on a 20 k-pair real-blank test. `run_tools.sh` keeps these calls for the real isolate pairs of `contam_s2` and for every pair of a real blank.
- **deacon on real blanks.** deacon's contaminant index holds every non-host sequence, the footnotes included. So EBV reads, present in the lymphoblastoid real blanks, count as bacterial calls for deacon, as defined above. The BLAST-adjusted real-blank rate separates them.

**Stage 4f notes (2026-12-04):**
- sylph and sourmash, the sample-level tools, also ran on the three real blanks (default and pick), so that every tool has a real-blank result. The per-read tools had run on them in stages 4d and 4e.
- A script bug stopped the first run after sylph finished on the first mix: the per-read clean-up step failed on a folder that sylph and sourmash never create. sylph's log shows that run completed, so its table was kept, not rerun. The bug is fixed in `run_tools.sh`.
- sylph at L150 took about 27 min per 1 M-pair real mix, well under the 60 min limit, and no run failed. In tuning (stage 4c), 4 of 6 runs hit the limit. The tuning mixes differ in their contaminant (simulated strain-pool reads, not real isolate reads); the cause of the difference was not investigated. The pick rule stands as applied.

**Stage 5 notes (2026-12-06):**
- Mouse ran the same steps as human (5a-5f). Kraken2 and Kun-peng reached the blank cap (<= 2 per million on the seed-1 simulated blank) only at confidence 0.5, at both lengths; the rule picked that setting.
- No sylph run hit the 60 min limit for mouse, in tuning or on the real mixes.

**Stage 7a notes, BLAST check (2026-12-06):**
- **Calls on real blanks** are pooled over the three real blanks of a host: up to 50 pairs per tool and host, not per blank.
- **Kingdom from the taxid.** Without the local `taxdb` file, remote BLAST returns no kingdom field. The kingdom comes from the top hit's taxid lineage in the NCBI taxonomy dump used for the indexes (`refs/taxdump`).
- **Post hoc, host check for no-hit reads.** core_nt holds no human or mouse reference genome, so many host reads get no BLAST hit. No-hit reads are aligned to the host's bowtie2 index (the FastQ Screen one, end-to-end defaults). Those that align are reported as `no_hit_host`, in their own column. Added after the human BLAST results were seen.
- **Post hoc, mostly-unassigned pools.** Some real isolate pools are mostly unassigned by every tool (human: *M. hyorhinis*, about 91 %; *H. seropedicae* and *M. osloensis*, above 50 %). This casts doubt on their provenance labels. So 10 pairs from each pool where more than half the pairs are unassigned by every tool went to BLAST too (`posthoc_unassigned`). This category is trimmed first when a host reaches its cap of 300 pairs. Added after the human scores were seen, and reported apart from the pre-registered categories.
- Batches are 100 reads per request. One request took about 3.5 h in NCBI's queue.

**Stage 7b notes, consistency check (2026-12-08):** `results/<host>/L<len>/consistency.tsv`. Every miss falls on mixes at level 0 to 1e-4, where the calls on real blank 1 dominate the count:
- **Human, 2×150:** Kraken2 `c0` and FastQ Screen `sens` each miss on 3 of 12 mixes: r1 at levels 0, 1e-5 and 1e-4, all above the interval.
- **Mouse, 2×150:** Kraken2 `c0` misses 4 of 12 and Kun-peng `c0` 3 of 12, all on r2 and below the interval. BBSplit, bycatch `mf0` and deacon each miss once, on r1 at level 0: 1 call where the interval is 0 to 0.
- **2×50:** no misses.
- Each replicate uses a different slice of real blank 1. The misses show that a tool's calls on a real blank vary between slices more than binomial sampling predicts, since contamination in a real run is not spread evenly. Arm (a) samples pairs independently from the pooled count table, so it understates that variation. Per protocol, the arm (a) results of these tool settings are flagged (`README.md`).

**Blinding.** `score_mammal.py` writes nothing to `results/` until every tool and setting of that host has a `.done` marker. Tuning reads only seed-1 count tables.

## BLAST check (real pools only)

Candidates are chosen by these rules:
- **Disputed labels:** pairs in real isolate or real blank pools that every per-read tool which assigns them puts on one organism other than the label. Pairs left unassigned by all are not disputed.
- **Calls on real blanks:** for each tool at its default, up to 50 pairs it calls bacterial on each real blank, picked at random (seed 7).

At most 50 pairs per tool, category and host, and 600 in all. R1 goes to `blastn -remote -task megablast -db core_nt -max_target_seqs 5`. The top hit's kingdom (host, bacterium or other) decides. core_nt is no tool's index.

These are public reads only. The result gives the estimated label error and "BLAST-adjusted" real-blank rates, reported apart from the primary scores.

## Resources

Per tool and host:
- build wall time, CPU time, peak RSS, index size, and peak temporary disk (polled every 10 s)
- classify: 20 M pairs of real blank 1 plus a 1e-3 spike of the replicate-1 isolate, 2×150, 16 threads, warm cache, 3 repeats, median
- thread scaling at 1 and 4 threads on the first 2 M pairs of that input, 1 run each
- a 1,000-pair run for startup cost
- `bench/hwinfo.sh` is recorded first

**Stage 1 feasibility results (`feasibility.sh`, chr21 / chr1 indexes, 2026-12-01):**
- BBSplit peak RSS, extrapolated linearly from two index sizes: 36.8 GB for human, 33.0 GB for mouse. It runs with `-Xmx50g`.
- Kun-peng temporary disk, projected: 24 GB for human, 21 GB for mouse, under the 250 GB limit. Kun-peng runs.
- With `ambiguous2=all`, BBSplit writes no `AMBIGUOUS_` files, as expected.

**Stage 3 build notes (2026-12-02, before any tool run on a set):** build resources are in `build_resources.tsv` (`build_summary.py`), hardware in `hwinfo_build.tsv`.
- A job from another project shared the machine during three human builds: Kraken2, the bowtie2 panel and the bowtie2 host. All three were rebuilt on an idle machine, and the table holds only the idle runs. Foreign load was sampled every 60 s for the rest of stage 3; no other build overlapped it.
- Peak disk now counts only each build's own files. bycatch, sylph and Kun-peng were rebuilt for this, and the bycatch indexes came out byte-identical. sylph writes its 47 sketches in thread completion order, so its database bytes differ between builds, not its content.
- Peak disk is not reported for Bracken or bowtie2, whose output folders also hold other indexes.
- The `kun_peng build` run's temporary disk (22 GB human, 20 GB mouse) matched the stage 1 projection, but that build was replaced in stage 4 (see the stage 4 clarifications).

**Stage 6 timing notes (2026-12-08):** results in `timing.tsv` (`summarize_timing.py`), hardware in `hwinfo_timing.tsv`. Every tool ran at its default setting, one tool at a time.
- **Kun-peng cannot run on 1 thread.** It stops at once with `assertion failed: n_threads > 2`, on both hosts. Its 1-thread result is reported as failed, not replaced.
- **sylph hit the 3600 s limit on all six 20 M-pair runs** (3 per host). `sylph profile` used one CPU even at 4 threads: on 2 M pairs its CPU time equals its wall time, about 43-51 min. A 20 M-pair run would take several hours. Its 20 M-pair speed is reported as above 3600 s.
- **Overlap with the BLAST check.** The mouse BLAST check's final bowtie2 step (95 reads) ran during the mouse sylph 2 M-pair 4-thread run. That run was repeated alone, and the repeat is the one reported.
- **Other load.** Foreign CPU load was sampled every 60 s. Apart from the sampler itself (`ps`), it found only short system jobs (package updates, docker, journalctl), each under 10 s.

**Kun-peng.** A trial build on the panel plus human chr1 projects its temporary disk. If the projection for the full build is above 250 GB, or the build fails, Kun-peng is not run, and that is stated.

## Known limits, stated in advance

- **In-silico mixing assumes each pair is classified alone.** This holds for every per-read tool here, but the tools' own sample-level rules are tested only on the 12 real mixes per host and length. The consistency check tests the assumption.
- **Provenance truth keeps each isolate run's own contamination,** and any human or mouse reads in it. The noise is the same for every tool, and the BLAST check estimates its size.
- **The real blanks are lymphoblastoid lines (human, with EBV) and lab mice.** They may hold real bacterial DNA, so their rates are upper bounds.
- **The 2×50 reads are cut from 2×150**, not native 50-cycle runs.
- **The panel has 46 sequences.** Kraken2, Kun-peng and sylph are built for broad databases, and that use is not tested here. In a small panel, off-panel reads are pushed to the nearest panel genome.
- **The InSilicoSeq NovaSeq model is a model.** The real pools carry the real error profile.
- **Not covered:** RNA-seq, low-input, FFPE and host-depleted samples.
- **The mouse blank studies were chosen from their titles,** a judgement made before any tool ran.
