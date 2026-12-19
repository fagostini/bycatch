# RNA-seq and 16S amplicon benchmark (bench/assays)

Accuracy of the 8 bench/mammal tools on human RNA-seq and 16S amplicon data. The design, picks and metrics were fixed in `PROTOCOL.md` (commit b556771) before any tool ran on any set. Results follow once every run is done.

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
