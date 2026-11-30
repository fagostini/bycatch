# Public benchmark sets: protocol (pre-registered)

This file, `genomes.tsv` and the script changes it relies on are committed before any tool runs on these sets. Anything done differently afterwards is listed under "Deviations" in `README.md`.

The cod-host fair benchmark (`bench/fair/`) uses a 10 Gb panel and cannot be rerun cheaply by others. These sets are small, built only from public data, and anyone can regenerate them or download them from this repository.

bycatch is our own tool. As in the fair benchmark, every rule below is fixed before any results are seen.

## Panel

`genomes.tsv` lists every organism.

| Column | Meaning |
|---|---|
| `role` | `host`, `in_panel`, `footnote` (indexed, but left out of the scoring, like phiX in fair) or `off_panel` (not indexed) |
| `taxid` | NCBI species taxid, used in Kraken2 and Kun-peng library headers |
| `index` | the assembly every tool indexes |
| `tier1` | the assembly Tier 1 reads are simulated from |
| `tier2a`, `tier2b` | the ENA run that Tier 2 reads come from (`-` = no reads in that tier) |

- The host is *S. cerevisiae* S288C.
- The indexed panel has 10 sequences, about 39 Mb: yeast, *E. coli*, *B. subtilis*, *S. aureus*, *E. faecalis*, *L. monocytogenes*, *C. acnes*, *B. thetaiotaomicron*, human mtDNA, phiX.
- Every accession was checked against NCBI and ENA on 2026-11-30.
- Tier 1 strains differ from the indexed ones in every case except phiX, where only one sequence exists.

## Sets

All sets have 20,000 pairs, seed 2. The mix is 90 % host, 7 % in panel (split evenly over the in-panel organisms with reads in that tier) and 3 % off panel (split evenly). Use `mix.py --panel genomes.tsv --tier T --mix 20000,0.07,0.03`. Read names `<organism>_<n>` are the truth.

| Tier | Reads | Length | In panel with reads | Off panel |
|---|---|---|---|---|
| 1 | ART HS25 simulated from the `tier1` assemblies, insert N(250, 80). `mix.py` adds adapter read-through and 2 % poly-G, as in fair. | 2×150 | 9 (phiX included, footnote) | senterica, paeruginosa, sparadoxus |
| 2a | Real reads, ENA PRJEB29504 (ZymoBIOMICS D6300 isolates, Nicholls et al. 2019, GigaScience), Illumina HiSeq 1500 | 2×101 | ecoli, bsubtilis, saureus, efaecalis, lmono | senterica, paeruginosa |
| 2b | Real reads, contaminants from ENA PRJEB98220 (NovaSeq 6000) and host from PRJEB43186 (NextSeq 500) | 2×50 | ecoli, saureus, bthetaiotaomicron | paeruginosa, ehormaechei, pmirabilis |

**Tier 2a, building the pools:**
- Take the first 200,000 pairs of each run, streamed from the ENA `fastq_ftp` URLs.
- Map with bowtie2 `--end-to-end` to that organism's assembly in the ZymoBIOMICS reference set `ZymoBIOMICS.STD.refseq.v2.zip` (SHA256 in `SHA256SUMS.refs`).
- Keep only pairs that are concordant with MAPQ ≥ 10 on both mates. This removes the run's own contamination and index-hopped reads.
- Mix with `--no-damage --provenance`.

**Tier 2b, picking the runs.** The rule was applied to ENA metadata on 2026-11-30, and the picks are in `genomes.tsv`:
- Per species, the lowest run accession in the study.
- At least 2 M pairs, and every mate exactly 50 nt (base_count = 100 × read_count).
- Instrument NovaSeq 6000 for the contaminants, NextSeq 500 for the host.

**Tier 2b, building the pools:**
- Take the first min(4 M, all) pairs of each run.
- Assemble each run with SKESA (version pinned in `env.yml`).
- Keep contigs ≥ 1 kb with k-mer coverage ≥ 0.25 × the median of those contigs.
- Map the first 200,000 pairs to that assembly and filter as in Tier 2a.
- Mix with `--no-damage --provenance`.

`<set>.provenance` maps each read name to its ENA spot.

## Tools and commands

Versions are frozen as in `bench/fair/PROTOCOL.md`, except bycatch, which runs at this commit. The commands are the same, with the cod panel replaced by this one.

- **bycatch:**
  - `bycatch build genomes.list --out idx --jobs 4`, then `bycatch scan -i idx --host yeast --every 1 -t 16 --reads reads.tsv --mqc public --name tier<T> R1 R2`.
  - This runs at the current defaults: `--min-frac 0.15`, window 15.
  - Tier 2b only: also with an index built using `--window 11`, the README's advice for 2×50 data.
- **Kraken2 2.17.2:** NCBI taxonomy, defaults. Confidence 0 (default) and 0.2 (fair pick). The flat-taxonomy DB of fair is not repeated.
- **Kun-peng 0.7.5:** NCBI taxonomy, defaults. `-T` 0 (default) and 0.2 (fair pick).
- **deacon 0.20.0:**
  - Host index: yeast.
  - Contaminant index: `index union` of the other 9 panel sequences, then `index diff` minus yeast.
  - `-a 2` (default) and `-a 3` (fair pick), `-r 0.01`.
- **sylph 0.9.0:** `profile`, 30 min limit, sample level only.
- **sourmash 4.9.4:** `gather`, `--threshold-bp` 50000 (default) and 2000 (fair pick), sample level only.
- **FastQ Screen 0.16.0 / Bowtie2 2.5.5:**
  - One bowtie2 index per panel sequence, with conf `DATABASE` lines in `genomes.tsv` order.
  - `fastq_screen --aligner bowtie2 --threads 16 --tag --force` on R1 and R2.

Category mapping is as in fair (`calls.py`, `calls_fqscreen.py`, `taxmap.py`). The host call is `yeast`, so it is `calls.py deacon … yeast`.

## Metrics

`score.py --panel genomes.tsv`:
- The metrics are the same as fair, with yeast as host and phiX as the footnote.
- A panel organism with no reads in a tier is left out of the macro F1. Pairs called as such an organism are reported in the extra column `absent_fp` as false positives: *C. acnes* and human mtDNA in both real tiers, and more in 2b.

**No threshold is tuned on these sets.** Each tool is reported at its default and at the setting the fair benchmark picked.

## Runtime

The 20,000-pair sets are **for accuracy only**: index loading and startup dominate at that size. Runtime uses inputs regenerated by script and never committed:
- Tier 1: 10 M pairs at 2×150 and at 2×50, seed 9.
- Tier 2b: the whole host run ERR5324288 (20.7 M pairs) plus the Tier 2b contaminant pools at 1 %.

Timing protocol, as in fair "Resources":
- 16 threads, warm cache, 3 repeats, median reported.
- Thread scaling at 1, 4 and 16 threads.
- Build reported apart from classify.
- Also new: a 1,000-pair run per tool, reported as its startup and load cost.

A 39 Mb panel fits in cache. These timings measure the cost per read, not the effects of a large index.

## Known limits, stated in advance

- **ART HS25 is a HiSeq 2500 error model** (Tier 1). The poly-G tails are added on top.
- **The head of a run is not a random sample of it** (Tier 2): it comes from early tiles.
- **The truth filters drop reads that do not map to their own assembly** (Tier 2): adapters, low-complexity stretches, repeats, low-coverage regions. That makes the real tiers somewhat easier than raw data.
- **Tier 2b mixes two studies and two instruments.** Its host comes from a mutation-accumulation study, probably of an S288C-like background, so it may sit closer to the indexed host than Tier 1's YJM789 does.
- **Tier 2b has only 3 in-panel organisms**, so its macro F1 is noisy.
- **Scores compare within a tier only**, because read lengths differ: 150, 101 and 50.
- **There is no human host.** It would need a human index in every tool, which conflicts with the goal of a small, cheap set.

## Addendum A: BBSplit, close relatives, distinct minimizers (2026-11-30)

This addendum was added after Tier 1 was built and before any tool ran on any set. The converter `calls_bbsplit.py`, the scorer `relatives.py` and the new `genomes.tsv` columns are committed with it.

### BBSplit

**Version:** BBMap 40.06 (bioconda), in its own env, `env_bbsplit.yml`.

**Commands:**
- Index: `bbsplit.sh build=1 ref=<panel FASTAs, genomes.tsv order> path=idx`.
- Run on the same inputs, with 16 threads:

      bbsplit.sh build=1 path=idx in1=R1 in2=R2 basename=bbs_%_#.fq outu1=u_1.fq outu2=u_2.fq
                 ambiguous2=split refstats=refstats.txt

**Cross-reference ties:**
- The primary setting is `ambiguous2=split`. A pair that maps equally well to two or more references goes to the `AMBIGUOUS_<ref>` files, and its call is `ambiguous`.
- A second run uses the default, `ambiguous2=best`. There, ties go to the first best reference, which is list order with the host first. That favours the host, and it is stated as a bias.

**Discordant mates:** if the mates of one pair land in the files of different references, the pair is called `discordant`.

**Denominator:** `ambiguous`, `discordant` and unmapped pairs all stay in the denominator. Each counts as neither host nor contamination, like `unassigned`. Their shares are reported in separate columns.

### Close relatives (all 8 tools)

The relatives are the rows with a `relative_of` entry in `genomes.tsv`:
- `sparadoxus`, a relative of the host
- `senterica` and `ehormaechei`, relatives of *E. coli*

Two panels:
- **Panel A** is the panel above, with the relatives left out.
- **Panel B** adds the relatives, indexed from strains other than the read sources (column `index_b`): *S. paradoxus* N44 GCA_002079085.1, *S. enterica* FDAARGOS_878 GCF_016028495.1, *E. hormaechei* FDAARGOS 1433 GCF_019048245.1.

Every tool builds an index for each panel and runs each tier against both. Each relative pair gets exactly one outcome (`relatives.py`):

| Outcome | Calls |
|---|---|
| named | its own name; possible only in panel B |
| unresolved | `unassigned`, `higher`, `ambiguous`, `discordant`, and bycatch's `shared`, `weak`, `conflict`, `adapter`, `low_complexity`, `unmatched` |
| called host | the host, or deacon `both` |
| called its panel relative | for example *S. enterica* called `ecoli` |
| other panel organism | any other panel organism, or deacon `contaminant` |

The shares are reported per tool, panel and tier, and they come before the F1 tables.

### Distinct minimizers (extends the Kraken2 comparison)

- Every Kraken2 run adds `--report <set>.kreport --report-minimizer-data`. This does not change any read's classification.
- **Low-level sets:** per tier, 200,000 pairs at the fair "low" mix (99.9 % host, 0.07 % in panel, 0.03 % off panel), seed 2. They are rebuilt by script; their SHA256 is committed, the FASTQ is not. Kraken2 and bycatch run on them with panels A and B.
- **Per organism row** of the Kraken2 report and the bycatch report, the table lists:
  - reads assigned
  - distinct minimizers (Kraken2) or `distinct_markers` and `diversity` (bycatch)
  - the truth: a true positive, or a false call (an organism with no reads in the set, or one that has reads but makes up less than half of the pairs called it)
- Rows are pooled over tiers, panels and sets. For each tool and evidence column, one AUC is reported: how well the column separates true rows from false rows. This is descriptive only: no threshold is chosen from it.

## Addendum B: Tier 2b replaced by Tier 2b (native 2×50) and Tier 2c (NovaSeq cropped to 50) (2026-11-30)

This addendum was added before any tool ran on any Tier 2 set. It replaces the Tier 2b definition above.

**Why.** The Tier 2b runs picked from ENA metadata are not 2×50.
- For PRJEB98220 and PRJEB43186, ENA's base_count is 100 × read_count. The rule read that as 2×50.
- The files themselves hold 2×100 reads.
- The host run ERR5324288 is MGI DNBSEQ (`V300…` headers), not NextSeq 500.

From now on, **read length and instrument are taken from the files, not from the metadata**:
- the modal length of the first 100 reads
- the instrument id in the read headers, where the headers carry one

**Tier 2b (native 2×50).** Real 50-cycle runs. Each organism comes from its own study.
- **Host:** *S. cerevisiae* SRR5584874 (HiSeq 4000), the newest instrument among the yeast runs checked to be 50 nt.
- **In panel:** *E. coli* ERR537636 (HiSeq 2500), *S. aureus* ERR1549008 (HiSeq 2000), *L. monocytogenes* ERR6705438 (HiSeq 2000).
- **Off panel:** *P. aeruginosa* DRR030181 (HiSeq 1000), *S. enterica* SRR19172186 (NextSeq 500, the only 2-colour run of 50 nt or shorter found). The first *P. aeruginosa* pick, ERR1577342, returned HTTP 403 from ENA for both files. It was replaced by the lowest accession among the verified 50-nt *P. aeruginosa* runs whose files can be downloaded. That run, DRR030181, was dropped too: 93 % of its pairs map discordantly to its own assembly, so its two files are not in mate order. The next run by the same rule, ERR2036985 (HiSeq 2000), is used.

**Pair counts for Tier 2c.** ENA's read_count for PRJEB98220 counts reads, not pairs. The pick rule's "≥ 2 M pairs" therefore held as "≥ 2 M reads" for this study, and three picks have fewer than 2 M pairs:
- *S. aureus* ERR15653522: 1.16 M pairs
- *P. aeruginosa* ERR15652952: about 1.07 M pairs
- *P. mirabilis* ERR15653424: about 1.52 M pairs

The picks are kept. At 2×100, that is still 50–80× coverage for assembly. The scripts now take the pair count from the files, never from read_count.

**Measured after building, before any tool run: Tier 2c has almost no poly-G.**
- The uncut 2×251 host run has poly-G tails on 6.95 % of reads, but none fall inside the first 50 cycles.
- The PRJEB98220 contaminant runs show almost no poly-G even uncut.
- So the cut set has 0.005 % reads with a run of 10 G. Tier 2c tests 2-colour base calls and binned qualities, not poly-G. Poly-G is tested in Tier 1 only, where it is simulated (about 5 % of reads).

**Host head for Tier 2c:** 400,000 pairs, not 300,000. The cut NovaSeq host reads pass the filter at only 60 %, and the low-level set needs 199,800 host pairs.
- In-panel reads are split over 3, off-panel over 2. *S. enterica* is also the *E. coli* relative for the close-relative test.
- These are mostly 4-colour instruments, so the set has hardly any poly-G.

**Tier 2c (NovaSeq, cropped to 50).** 2-colour chemistry.
- **Contaminants:** the PRJEB98220 runs picked before, all checked to be 2×100 NovaSeq.
  - In panel: *E. coli* ERR15653014, *S. aureus* ERR15653522, *B. thetaiotaomicron* ERR15652908.
  - Off panel: *P. aeruginosa* ERR15652952, *E. hormaechei* ERR15652977, *P. mirabilis* ERR15653424.
- **Host:** *S. cerevisiae* ERR10089777 (NovaSeq 6000, header `A00154`, 2×251). It is the first NovaSeq yeast WGS run, in accession order, whose headers show a NovaSeq instrument id and whose reads have a fixed length.
- Every read is cut to its first 50 cycles. The cut keeps the dark-cycle poly-G that falls in those cycles. It loses most adapter read-through, because inserts shorter than 50 bp are rare.

**Truth filter for 2b and 2c.** As specified for the old Tier 2b:
- Assemble with SKESA from up to 4 M pairs. For 2c, the assembly uses the full-length reads.
- Keep contigs ≥ 1 kb with coverage ≥ 0.25 × median.
- Map the first 200,000 pairs (host: 300,000), after any cut. Keep concordant pairs with MAPQ ≥ 10 on both mates.
- Deviation: bowtie2 `--local`, not `--end-to-end`, so reads with poly-G or adapter tails stay in when their genomic part maps. Tier 2a keeps `--end-to-end`, since it is already built.

**Close relatives.** *S. enterica* (2b) and *E. hormaechei* (2c) are the *E. coli* relatives with real reads. *S. paradoxus* is tested in Tier 1 only.

The sets, low-level sets, mixes and all other rules are as before. Scores compare within a tier only.

### Deviation found after the first run: phiX spike-in in the Tier 2b truth (2026-11-30)

**What was found.** In the first scoring of Tier 2b, every read-level tool called about 0.3 % of the "yeast" host pairs phiX: Kraken2, Kun-peng, bycatch, BBSplit and FastQ Screen, 51–58 pairs each. When all tools agree, the error is in the truth.
- The HiSeq 4000 host run SRR5584874 contains phiX spike-in reads. SKESA assembled them into a 5,386-bp circular contig, which passed the coverage rule, so the truth filter kept phiX pairs labelled as yeast.
- The *P. aeruginosa* assembly (ERR2036985) had the same contig.
- No Tier 2c assembly had one. Tier 2a uses published references, so it cannot have one.

**Fix.** Before the truth filter, any assembly contig with more than half of its 31-mers in phiX is dropped (`dephix.py`). The Tier 2b set and its low-level set were rebuilt and every tool was rerun on them. Only the first-run scores for Tier 2b were replaced. The fix affects every tool the same way, and nothing in it depends on any tool's output, except that tool agreement is what revealed the problem.
