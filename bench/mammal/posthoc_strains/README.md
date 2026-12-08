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

**Candidates:** the benchmark's own list (`../strain_candidates.tsv`, up to 20 complete RefSeq
genomes per species) with their ANI to the indexed genome (`../strains_ani.tsv`).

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
summarised in `results/summary.tsv`.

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

From `results/summary.tsv` (human, 2×150, seed 2):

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
