# Post-hoc test: strain pangenomes and `--rescue` at 2×150

This test is **not** part of the pre-registered benchmark. It was planned on 2026-12-08, after
the benchmark's results were known. It asks whether two changes close bycatch's recall gap on
divergent isolates without losing its low false-positive rate.

This README was written before any of its runs. Results were added on 2026-12-08, at the end.

## Arms

All arms use the human host, 2×150 reads, seed-2 sets, and bycatch at the benchmark's frozen
binary.

| Arm | Index | Scan |
|---|---|---|
| `default` | the benchmark's genome list (GRCh38, 44 bacteria in group `Bacteria`, phiX, EBV) | default |
| `rescue` | same | `--rescue` |
| `pan` | each in-panel species is one organism: its indexed genome plus its extra strains, in one FASTA | default |
| `panrescue` | as `pan` | `--rescue` |

The `pan` arms keep the species names and the `Bacteria` group. Only each species' sequence
grows.

## Rule for the extra strains

The rule is fixed in `pick.py`, and its output is `extra_strains.tsv`.

**Candidates:** the benchmark's own list (`../strain_candidates.tsv`, up to 20 RefSeq
assemblies per species, Complete or Chromosome level, or any level when a species has none) with their ANI to the indexed genome (`../strains_ani.tsv`).

**Kept:** candidates with 95 ≤ ANI < 99.9. The upper bound drops near-copies of the indexed
genome, which add nothing.

**Left out:**
- the strain-rung read source (`../strains.tsv`), because its reads are scored;
- any assembly whose BioSample is the real isolate run's (NCBI dataset report, ENA run report).

**Result:** 484 extra genomes for 37 species. One *M. hyorhinis* assembly was left out for
sharing the real run's BioSample.

## Data

The benchmark's sets were deleted after stage 9, so `run.sh` rebuilds them in their own work
folder, with the benchmark's own scripts:
- the simulated human blank, seed 2 (5 M pairs)
- the 3 real human blanks (2 M pairs each)
- `contam_s2`: 39 strain, 19 congener and 15 genus pools, and 35 real isolate pools

`sets_vs_benchmark.txt` compares their SHA256 with `../SHA256SUMS.sets`. The baseline arms are
rerun on the rebuilt sets, so every comparison uses the same reads.

## Metrics

All metrics come from the benchmark's scorer (`../score_mammal.py`, `score()`), and are
summarised in `results/<host>_L<len>/summary.tsv`.

**Primary:**
- median share of real isolate pairs called bacterial
- bacterial calls per million on the simulated blank

**Secondary:**
- calls on the real blanks
- recall per isolate (*L. murinus*, *H. seropedicae*, *M. hyorhinis*)
- own-species share on strain and real pools
- congener and genus pools called bacterial or host
- median LoD per rung (arm (a), in-silico)
- macro F1 at 1e-2

**Costs:** index size, build time and RAM, and scan time (`/usr/bin/time -v` files in `$WORK/logs`).

**Success:** the change is worth making default, or documenting, if it raises real-isolate
recall with no bacterial call on the simulated blank, no more than the baseline on the real
blanks, and congener LoD no lower than 1e-4.

Lower congener LoD means more off-panel species named, so bycatch gets less cautious. The
1e-4 floor comes from the benchmark: the cautious tools sat at 1e-4 to 3e-4.

## Caveats, stated in advance

- **The data are not fresh.** The real isolate pools are the benchmark's. A result here
  should be confirmed on other isolate runs before any default changes.
- **Same-strain extras.** An extra strain may be the same strain as a real isolate under
  another BioSample, which would inflate recall. Per-isolate gains should be read with that
  in mind.

## Results (run 2026-12-08)

**Data check:** all 10 rebuilt set files match `../SHA256SUMS.sets` (`sets_vs_benchmark.txt`).
The `default` arm reproduces the benchmark's `bycatch_default` (macro F1 0.921402, same LoDs).

From `results/human_L150/summary.tsv` (human, 2×150, seed 2):

| Metric | `default` | `rescue` | `pan` | `panrescue` |
|---|---|---|---|---|
| Simulated blank, bacterial calls per M (95 % CI high) | 0 (0.77) | 0 (0.77) | 0 (0.77) | 0 (0.77) |
| Real blanks, bacterial calls in 6 M pairs | 0 | 0 | 0 | 0 |
| **Real isolates, median share called bacterial** | 0.843 | 0.848 | **0.930** | **0.933** |
| Real isolates, median own-species share | 0.841 | 0.846 | 0.930 | 0.933 |
| Strain rung, median own-species share | 0.876 | 0.886 | 0.986 | 0.986 |
| *L. murinus*, real | 0.264 | 0.309 | 0.399 | 0.462 |
| *H. seropedicae*, real | 0.017 | 0.024 | 0.020 | 0.029 |
| *M. hyorhinis*, real | 0.089 | 0.089 | 0.090 | 0.091 |
| Congener pools, median share called bacterial | 0.038 | 0.045 | 0.053 | 0.062 |
| Genus pools, median share called bacterial | 0.001 | 0.001 | 0.003 | 0.005 |
| Congener pools, median share called host | 0 | 0 | 0 | 0 |
| Median LoD: real, strain, congener, genus | 1e-5, 1e-5, 3e-4, 1e-2 | same | same | 1e-5, 1e-5, **1e-4**, 1e-2 |
| Macro F1 at 1e-2 | 0.921 | 0.926 | 0.978 | 0.979 |

**Costs:**
- The `pan` genomes add 2.0 GB of bacterial FASTA. The index grows from 2.38 GB to 2.49 GB (+5 %).
- Build: 98 s and 99 s, 3.5 GB peak RAM for both.
- Scan peak RAM: 2.49 GB (base) and 2.61 GB (pan).
- Scan time is the same within noise: 11–12 s on the 5 M-pair blank, 5–7 s on `contam_s2`, 16 threads.
- `--rescue` adds about 1.5 s on `contam_s2` and nothing measurable on the blanks.

**Against the success criterion:**
- `pan` and `panrescue` pass. Real-isolate recall rises from 0.843 to 0.930 and 0.933. Both blanks stay at 0 calls. Congener LoD is 3e-4 (`pan`) and 1e-4 (`panrescue`), at or above the 1e-4 floor.
- `rescue` alone passes but gains little at 2×150: +0.005 real recall, +0.005 F1.

**What the benchmark's other tools reached on the same reads** (`../results/human/L150`):
- Median real recall: Kraken2 c0 0.900, Kun-peng c0 0.901, FastQ Screen `sens` 0.894, BBSplit 0.876.
- Macro F1 at 1e-2: 0.939–0.944.
- `pan` puts bycatch above all of them on both measures. But those tools ran on the single-genome panel. They would gain from strain genomes too, so this does not change the ranking in the benchmark.

**Reading the gains:**
- The strain rung gains most (0.876 to 0.986).
- Per real isolate (`pan` minus `default`), gains range from 0 to +0.28. The largest are *L. reuteri* (+0.28), *C. amycolatum*, *H. influenzae*, *E. coli* and *A. baumannii* (+0.17 to +0.20).
- The 4 species with no extras (*R. pickettii*, *S. mitis*, *M. intestinale*, *C. bovis*) change by −0.004 to 0. The cause of that small loss was not checked.
- *H. seropedicae* has 2 extras and barely moves (0.017 to 0.020).
- *M. hyorhinis* has 17 extras and does not move (0.089 to 0.090). The benchmark already found every per-read tool about 90 % low on this run, so its reads are likely not mostly *M. hyorhinis*.
- *L. murinus* (12 extras) gains most with `panrescue` (0.26 to 0.46), but stays low.
- Off-panel species are called bacterial a little more often (congener 0.038 to 0.062). They are still never called host.
- The same-strain caveat above applies. Per-isolate gains may be inflated where an extra strain is the isolate itself under another BioSample.

**Conclusion:** strain pangenomes are worth documenting as the way to build a panel, at about 5 % index cost and no scan cost. `--rescue` is worth adding on top of a pangenome. It should be confirmed on fresh isolate runs before any default changes.

Count tables: `counts/`. Extra genome checksums: `SHA256SUMS.extra`.

## Extension: `--min-frac 0`, 2×50 and mouse (planned 2026-12-08, before its runs)

Also post hoc, planned after the results above were known. It asks whether the pangenome gain
holds on the mouse host and on 2×50 reads, and whether `--min-frac 0` adds to it.

**Arms:** the four above plus `mf0` (base index, `--min-frac 0`) and `panmf0` (pan index,
`--min-frac 0`).

**Cells:** human and mouse, each at 2×150 and 2×50: 4 cells × 6 arms.
- Mouse uses the benchmark's mouse index list (GRCm39 + the same panel) and its sets: `mouse__blank_s2` and the 3 real mouse blanks.
- `contam_s2` is the same reads for both hosts.
- 2×50 sets are the first 50 cycles of the 2×150 sets, as in `../finish_pools.sh`.
- The rebuilt L150 and L50 sets are checked against `../SHA256SUMS.sets`.
- The human 2×150 counts of the four first arms are kept, not rerun.

**Metrics and success criterion:** as above, per cell, each arm against `default` of the same
cell. Two further questions, stated in advance:
- Does `pan` pass the criterion in all 4 cells?
- Does `panmf0` pass the criterion against `pan` (more real-isolate recall, 0 calls on the
  simulated blank, real-blank calls no more than `pan`, congener LoD not below 1e-4)?

**Not tested:** `--window 11`, which needs its own pangenome builds.

Results go to `results/<host>_L<len>/` and `results/summary_all.tsv`. The 2×150 human results
above move to `results/human_L150/` and are rescored with the 2 extra arms.

## Extension results (run 2026-12-08)

**Data check:** all 36 rebuilt set files (L150 and L50) match `../SHA256SUMS.sets`. In every
cell, `default`, `rescue` and `mf0` reproduce the benchmark's numbers for the same settings
(macro F1, simulated-blank calls, real-blank calls).

**Correction to the rule section, found here:** the candidate list is not all complete genomes.
Of the 484 extras, 410 are Complete Genome, 56 Chromosome, 14 Contig and 4 Scaffold level. All 18
*R. pneumotropicus* extras are drafts, because the species has no complete assembly.

From `results/summary_all.tsv` (seed 2; real blanks: 3 runs × 2 M pairs per host):

| Cell | Arm | Simulated blank calls (of 5 M) | Real blank calls | Real isolates, median bacterial | Congener LoD | Macro F1 at 1e-2 |
|---|---|---|---|---|---|---|
| human 2×150 | `default` | 0 | 0 | 0.843 | 3e-4 | 0.921 |
| | `rescue` | 0 | 0 | 0.848 | 3e-4 | 0.926 |
| | `mf0` | 0 | 0 | 0.862 | 1e-4 | 0.936 |
| | `pan` | 0 | 0 | 0.930 | 3e-4 | 0.978 |
| | `panrescue` | 0 | 0 | 0.933 | 1e-4 | 0.979 |
| | `panmf0` | 0 | 0 | 0.950 | 1e-4 | 0.982 |
| human 2×50 | `default` | 0 | 0 | 0.692 | 3e-4 | 0.813 |
| | `rescue` | 0 | 0 | 0.786 | 3e-4 | 0.870 |
| | `pan` | 0 | 1 | 0.904 | 3e-4 | 0.953 |
| | `panrescue` | 0 | 1 | 0.916 | 3e-4 | 0.969 |
| mouse 2×150 | `default` | 0 | 6 | 0.843 | 3e-4 | 0.921 |
| | `rescue` | 0 | 6 | 0.848 | 3e-4 | 0.926 |
| | `mf0` | 0 | 10 | 0.862 | 1e-4 | 0.936 |
| | `pan` | 1 | 5 | 0.930 | 3e-4 | 0.978 |
| | `panrescue` | 1 | 8 | 0.933 | 1e-4 | 0.979 |
| | `panmf0` | 9 | 32 | 0.950 | 1e-4 | 0.982 |
| mouse 2×50 | `default` | 0 | 5 | 0.692 | 3e-4 | 0.813 |
| | `rescue` | 0 | 6 | 0.786 | 3e-4 | 0.870 |
| | `pan` | 0 | 7 | 0.904 | 3e-4 | 0.953 |
| | `panrescue` | 0 | 9 | 0.916 | 3e-4 | 0.969 |

`contam_s2` is the same reads for both hosts, so the isolate and pool columns differ between
hosts only where host k-mers take reads.

**At 2×50, `mf0` and `panmf0` equal `default` and `pan` read for read.** A 2×50 pair has about
12 minimizers, so 0.15 of them is under 2 hits, and the rule's "≥ 2 marker hits" already
decides (`src/scan.rs`, `call`). They are left out of the table.

**Against the success criterion (each arm against `default` of its cell):**
- `pan`: passes on human 2×150 only.
  - Human 2×50 fails by 1 real-blank call (1 vs 0).
  - Mouse 2×150 fails by 1 simulated-blank call.
  - Mouse 2×50 fails by 2 real-blank calls (7 vs 5).
- `panrescue`: passes on human 2×150 only, failing the other cells the same way.
- `rescue`: passes on human 2×150, human 2×50 and mouse 2×150. Mouse 2×50 fails by 1 real-blank call (6 vs 5).
- `mf0`: passes on human 2×150. Mouse 2×150 fails (10 real-blank calls vs 6). No effect at 2×50.

**`panmf0` against `pan`:** passes on human 2×150 (0.930 to 0.950, still 0 blank calls). Fails on
mouse 2×150 (9 simulated-blank and 32 real-blank calls, against 1 and 5). No effect at 2×50.

**Where the new blank calls come from:**
- Every new call on the simulated blanks, and most new real-blank calls, is *R. pneumotropicus*. This is the only in-panel species whose extras are all drafts.
- On the mouse simulated blank (`panmf0`), 9 pairs were called *R. pneumotropicus*.
  - The per-read output keeps one mate, which gives traceable exact 27-mer matches for 4 of the 9.
  - Every match falls on one 834-bp contig of the draft GCF_009910975.1 (`NZ_QXWN01000060.1`, GC 77 %).
  - Local BLAST against the species' pangenome puts 4 of the 9 on that contig, at 89–97 % identity.
- So the failures come from draft assemblies rather than from the pangenome idea. Re-running with Complete and Chromosome extras only would test that. It has not been run.

**What the benchmark's other tools reached on the same reads** (`../results/<host>/L<len>`; one genome per species):

| Cell | Median real recall | Macro F1 at 1e-2 |
|---|---|---|
| human or mouse 2×150 | 0.88–0.90 (BBSplit, Kraken2 c0, Kun-peng c0, FastQ Screen) | 0.90–0.94 |
| human or mouse 2×50 | 0.82–0.90 | 0.90–0.94 |

With `pan`, bycatch reaches 0.90–0.93 recall and F1 0.95–0.98 in every cell, including 2×50,
where `default` was the weakest tool. The other tools ran with single genomes and would also gain.

**Conclusion:**
- The pangenome closes the recall gap at both read lengths and on both hosts.
- It brings a few false calls from one species with draft-only assemblies.
- Next step: restrict extras to Complete and Chromosome assemblies, then rerun.
- `--min-frac 0` adds recall at 2×150 but costs false calls on mouse, and does nothing at 2×50. It should not become the default.

## Second extension: Complete and Chromosome extras only (planned 2026-12-08, before its runs)

Also post hoc, planned after the extension's results were known. It asks whether the
pangenome's new blank calls go away when draft assemblies are left out.

**Rule:** the extras of `extra_strains.tsv` (use = 1) whose level in `../strain_candidates.tsv`
is Complete Genome or Chromosome. This drops the 18 *R. pneumotropicus* extras, all Contig or
Scaffold, and no other species loses any: 466 extras for 36 species.

**Arms:** `panc` (default scan) and `pancrescue` (`--rescue`), in all 4 cells. `--min-frac 0` is
not tested again, as it does nothing at 2×50 and failed on mouse at 2×150.

**Criterion:** as above, each arm against `default` of its cell. Expected if drafts caused the
calls: the simulated-blank and real-blank excess over `default` goes away, while recall stays
near `pan` (*R. pneumotropicus* has no real isolate run, so its strain pool is the only scored
pool that can lose recall).

## Second extension results (run 2026-12-08)

From `results/summary_all.tsv`. Simulated-blank calls are of 5 M pairs; real-blank calls are of 6 M pairs (3 runs).

| Cell | Arm | Simulated blank | Real blanks | Real isolates, median bacterial | Congener LoD | Macro F1 at 1e-2 |
|---|---|---|---|---|---|---|
| human 2×150 | `default` | 0 | 0 | 0.843 | 3e-4 | 0.921 |
| | `pan` | 0 | 0 | 0.930 | 3e-4 | 0.978 |
| | `panc` | 0 | 0 | 0.930 | 3e-4 | 0.977 |
| | `pancrescue` | 0 | 0 | 0.933 | 1e-4 | 0.978 |
| human 2×50 | `default` | 0 | 0 | 0.692 | 3e-4 | 0.813 |
| | `pan` | 0 | 1 | 0.904 | 3e-4 | 0.953 |
| | `panc` | 0 | 0 | 0.904 | 3e-4 | 0.950 |
| | `pancrescue` | 0 | 0 | 0.916 | 3e-4 | 0.966 |
| mouse 2×150 | `default` | 0 | 6 | 0.843 | 3e-4 | 0.921 |
| | `pan` | 1 | 5 | 0.930 | 3e-4 | 0.978 |
| | `panc` | 0 | 5 | 0.930 | 3e-4 | 0.977 |
| | `pancrescue` | 0 | 7 | 0.933 | 3e-4 | 0.978 |
| mouse 2×50 | `default` | 0 | 5 | 0.692 | 3e-4 | 0.813 |
| | `pan` | 0 | 7 | 0.904 | 3e-4 | 0.953 |
| | `panc` | 0 | 4 | 0.904 | 3e-4 | 0.950 |
| | `pancrescue` | 0 | 5 | 0.916 | 3e-4 | 0.966 |

**Against the criterion:**
- `panc` passes in all 4 cells.
- `pancrescue` passes in 3 cells. It fails on mouse 2×150 by 1 real-blank call (7 vs 6).

**No *R. pneumotropicus* call is left on any blank.**
- All the mouse real-blank calls of `panc` and `pancrescue` come from one run (PRJNA577183).
- That run is the one where `default` also calls *C. vibrioides*, *E. coli* and others.
- The extra calls of `pancrescue` there are *S. epidermidis* (3, against 0 for `default`).

**The cost is the *R. pneumotropicus* strain pool.** With no extras, its own-species share falls back from the `pan` level:
- 0.998 to 0.898 at 2×150 (mouse cell)
- 0.981 to 0.737 at 2×50 (human cell)

Every other recall measure is within 0.004 of `pan`.

**Index:** `panc` is 2.49 GB (human) and 2.34 GB (mouse), the same as `pan` to within 2 MB.

**Conclusion:**
- A pangenome of Complete and Chromosome assemblies (95 ≤ ANI < 99.9) is the change worth documenting. It raises real-isolate recall from 0.84 to 0.93 at 2×150 and from 0.69 to 0.90 at 2×50, on both hosts, with no new blank calls.
- Draft assemblies should be left out, or screened for host sequence, before they are indexed.
- `--rescue` on top adds about 0.01 recall and 0.015 F1 at 2×50, at the cost of 1 extra real-blank call on mouse 2×150.
- All of this is post hoc on the benchmark's isolate runs. Confirm on fresh runs before changing any default.

**Correction (2026-12-14): rescored with group calls counted.** The numbers above use the scorer
as committed before the third test, which scored bycatch's `Bacteria` group calls as not
bacterial (see "A scoring fault" below). With group calls counted, as PROTOCOL.md says
(`results_groups/summary_all.tsv`), `panc` against `default`:
- Real isolates, median called bacterial: 0.84 to 0.95 at 2×150 and 0.70 to 0.92 at 2×50, on both hosts.
- Real blanks: human 0 to 0 at both lengths; mouse 6 to 7 at 2×150 and 5 to 6 at 2×50. All mouse calls are on the one run that `default` already flags, and the extra calls are `Bacteria` group calls.
- Simulated blanks: still 0 in every cell.
- Congener LoD at 2×150: 3e-4 to 1e-4, the criterion's floor.
- `pancrescue` on mouse 2×150: 9 real-blank calls, against 7 for `panc`.

So "no new blank calls" holds only under the old scorer. Under the protocol's rule, `panc` passes
on human and fails on mouse by 1 real-blank call per cell. The pangenome is still the change worth
documenting, but it is not free of new calls on the mouse run.

## Third test: a group fallback rule (planned 2026-12-08, before its runs)

Also post hoc. It asks whether bycatch can report more reads of off-panel relatives as
"bacterial, organism unknown" without new blank calls. The benchmark's widest gap to the other
tools is here: the genus rung's median LoD is 1e-2 for bycatch and 3e-4 to 1e-3 for the others
(human 2×150).

**The rule (`--group-fallback`, commit b911fbb on 294d444; merged into main on 2026-12-10, off by default).** It
applies after the strict rule (and `--rescue`, if given) leaves a fragment unassigned. The
fragment is assigned to a group when:
- it has at least 2 marker hits;
- every hit is the group's own marker or a member's;
- it has no `shared` k-mer (one held by genomes outside a single group, such as the host and a bacterium).

There is no `--min-frac` test and no 90 % test. The rule never names an organism, and organism
calls are unchanged. In this index the only group is `Bacteria` (every in-panel bacterium), so the
host can never be called by this rule.

**A scoring fault found while planning this test.** PROTOCOL.md ("Calls") makes a bycatch
`Bacteria` group call `bacterial`. But `../../fair/calls.py` writes the group's name, and
`score_mammal.is_bac` and `insilico_mix.Pool` count only `bacterial` and `contaminant`. So the
benchmark scored bycatch's group calls as not bacterial in every count-based metric. Group calls
made by `default` on the blanks: 0 in all cells, so the false-positive results do not change.
The ladder, LoD and F1 results can change. This test is scored both ways:
- `results/`: the scorer as committed before the fix below, as in the tests above (a rerun now gives `results_groups/` twice);
- `results_groups/`: the count tables with `Bacteria` mapped to `bacterial`, as PROTOCOL.md says.
Every arm, `default` included, is rescored in `results_groups/`, so arms are compared under one rule.

**Arms:** `grp` (base index, `--group-fallback`) and `pancgrp` (`panc` index, `--group-fallback`),
in all 4 cells. The earlier arms are reused from their count tables. The sets are rebuilt by the
same script and checked against the benchmark's checksums (`sets_vs_benchmark.txt`).

**Criterion (from `results_groups/`, each arm against `default` of its cell):** the rule is worth
documenting if it lowers the genus or congener median LoD (any bacterial call) with no bacterial
call on the simulated blank and no more real-blank calls than `default`. Species-level results
(own-species share, species LoD) must not change, as the rule names no organism.

## Third test results (run 2026-12-08)

From `results_groups/summary_all.tsv` (group calls counted as bacterial). Simulated-blank calls are
of 5 M pairs, real-blank calls of 6 M pairs (3 runs). LoDs are medians over pools, any bacterial call.

| Cell | Arm | Simulated blank | Real blanks | Congener called bacterial | Genus called bacterial | Congener LoD | Genus LoD |
|---|---|---|---|---|---|---|---|
| human 2×150 | `default` | 0 | 0 | 0.048 | 0.010 | 3e-4 | 1e-3 |
| | `grp` | 0 | 0 | 0.097 | 0.018 | 1e-4 | 1e-3 |
| | `panc` | 0 | 0 | 0.069 | 0.012 | 1e-4 | 1e-3 |
| | `pancgrp` | 0 | 0 | 0.141 | 0.020 | 1e-4 | 1e-3 |
| human 2×50 | `default` | 0 | 0 | 0.031 | 0.006 | 3e-4 | 1e-2 |
| | `grp` | same as `default` | | | | | |
| | `panc` | 0 | 0 | 0.047 | 0.006 | 3e-4 | 1e-3 |
| | `pancgrp` | same as `panc` | | | | | |
| mouse 2×150 | `default` | 0 | 6 | 0.048 | 0.010 | 3e-4 | 1e-3 |
| | `grp` | 0 | **11** | 0.097 | 0.018 | 1e-4 | 1e-3 |
| | `panc` | 0 | 7 | 0.069 | 0.012 | 1e-4 | 1e-3 |
| | `pancgrp` | 0 | **16** | 0.141 | 0.020 | 1e-4 | 1e-3 |
| mouse 2×50 | `default` | 0 | 5 | 0.031 | 0.006 | 3e-4 | 1e-2 |
| | `grp` | same as `default` | | | | | |
| | `panc` | 0 | 6 | 0.047 | 0.006 | 3e-4 | 1e-3 |
| | `pancgrp` | same as `panc` | | | | | |

Species-level results (own-species share, F1) are the same with and without the rule, as planned.

**Against the criterion: the rule fails.**
- At 2×150 it doubles the congener reads called bacterial and lowers the congener LoD from 3e-4 to
  1e-4. The genus LoD stays at 1e-3.
- On mouse 2×150 it adds real-blank calls: 11 against 6 (`grp`), 16 (`pancgrp`). The extra calls
  are all `Bacteria` group calls on one run (PRJNA577183, 5 and 10 calls; 1 more on PRJDB15772 for
  `pancgrp`). That run is the one where `default` already calls several panel bacteria.
- At 2×50 it changes nothing: a 2×50 pair has about 12 minimizers, so `--min-frac` never asks for
  more than the 2 hits the strict group rule already needs. This is why `--min-frac 0` did nothing
  at 2×50 either.

**The scoring fault matters more than the rule.** Counting group calls as PROTOCOL.md says, with no
change to bycatch:
- `default`, genus LoD at 2×150: 1e-2 (committed scorer) to 1e-3. The other tools: 3e-4 to 1e-3.
- `panc`, congener LoD at 2×150: 3e-4 to 1e-4; genus LoD at 2×50: 1e-2 to 1e-3.
- No blank changes for `default` (0 group calls on every blank). `panc` gains 2 group calls on
  the mouse run PRJNA577183 (7 against 6).

**Conclusion:**
- `--group-fallback` is not worth turning on by default: its gain at 2×150 comes with new calls on
  a real mouse blank, and at 2×50 it does nothing. It was merged into main later (2026-12-10) as an
  opt-in flag; the default is unchanged.
- The benchmark's own results under-scored bycatch on off-panel relatives. The scorer is fixed
  and `../results/` rescored (`../README.md`, "Deviations": group calls scored). That was a fault
  in the scorer, not in the runs: the count tables already held the group calls.
