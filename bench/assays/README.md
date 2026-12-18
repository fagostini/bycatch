# RNA-seq and 16S amplicon benchmark (bench/assays)

Accuracy of the 8 bench/mammal tools on human RNA-seq and 16S amplicon data. The design, picks and metrics were fixed in `PROTOCOL.md` (commit b556771) before any tool ran on any set. Results follow once every run is done.

## Deviations

Changes made after the protocol commit, each dated, with its reason. All were made before any tool ran on any set.

1. **2026-12-18: bycatch at 1727685, not ae5a881.** `main` was merged into the branch (safe index writes, input guards). The human bycatch index built at ae5a881 is byte-identical to one built at 1727685, so it is kept; every scan uses 1727685.
2. **2026-12-18: mock study PRJEB67827 replaced by PRJNA1065643.** For PRJEB67827's three runs, ENA's `read_count` counts both mates. NCBI SRA gives 26,960, 42,353 and 43,619 pairs, below the protocol's 50,000-pair minimum, so the study does not qualify. `repick_mock.py` took the next study in `pick_mock`'s order after those already examined, by the same rule plus a pair-count check (read_count halved when base_count / read_count is below 1.5 × the modal R1 length), retrying ENA read errors up to 3 times. PRJNA768350 and PRJNA824056 failed the 16S primer check, PRJNA1034814 gave only read errors, and PRJNA1065643 qualified with 2 runs (positive controls labelled Zymo D6305; 119,602 and 92,338 pairs). The mock arm has **6 runs from 3 studies**, not 7. `sources.tsv` and `pick.log` (`mock_repick` lines) record the change.
3. **2026-12-18: two mock runs fetched from NCBI SRA.** ENA stopped serving SRR27587611 and SRR27587622 mid-download. They were fetched with `prefetch` + `fasterq-dump` (sra-tools 3.4.1, own environment) by `sra_fallback.sh` and cut by the same code and slices as every other run (`../mammal/fetch_real.py`). Same reads, other mirror; listed in `fetch_sources.tsv`.
4. **2026-12-18: blinding, one early look.** To check that the runs worked, three count tables of the first set (`contam_rna`: bycatch default, Kraken2 c0, deacon a2) were read right after they were written: the share of pairs called anything but host or unassigned, per read type (0.84–0.90). No setting, rule or set was changed after it, and no other table was read before every run finished.
