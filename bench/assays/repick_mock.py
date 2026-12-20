#!/usr/bin/env python3
"""Deviation 2026-12-18 (README): replacement for mock study PRJEB67827. ENA's read_count counts both mates
for its runs (SRA: 26,960-43,619 pairs, below the 50,000-pair rule), so the study does not qualify.
The next study in pick_mock's order after those already examined, by the same rule, plus a pair-count check:
pairs = read_count, or read_count / 2 when base_count / read_count is below 1.5 x the modal R1 length
(each mate counted as a read). "read error" (an ENA hiccup) is retried up to 3 times.
Appends to pick.log; prints the new mock rows for sources.tsv."""
import collections, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pick_assays as pa

EXAMINED_UP_TO = "PRJNA762081"  # last study pick_mock examined on 2026-12-18
q = ('library_strategy=AMPLICON AND library_layout=PAIRED AND instrument_platform=ILLUMINA '
     'AND read_count>=50000 AND sample_title="*ymo*"')
cand = collections.defaultdict(list)
for r in pa.ena(q, pa.FIELDS):
    if pa.MOCK_YES.search(r["sample_title"]) and not pa.MOCK_NO.search(r["sample_title"]):
        cand[r["study_accession"]].append(r)
order = sorted(cand, key=lambda s: (len(s), s))
order = order[order.index(EXAMINED_UP_TO) + 1:]
log = open("pick.log", "a", buffering=1)


def pairs(r):
    urls = pa.pair_urls(r)
    _, s = pa.head(urls[0], 100)
    m = pa.modal(s) or 1
    n, b = int(r["read_count"]), int(r["base_count"])
    return n // 2 if b / n < 1.5 * m else n


for st in order:
    if len(cand[st]) < 2:
        continue
    got = []
    for r in pa.by_acc(cand[st]):
        for t in range(3):
            why = pa.check(r, range(100, 302), sixteen=True)
            if why != "read error":
                break
            time.sleep(20)
        if not why and pairs(r) < 50000:
            why = f"{pairs(r)} pairs (read_count counts mates)"
        log.write(f"mock_repick\t{st}\t{r['run_accession']}\t{r['sample_title']}\t{why or 'OK'}\n")
        if not why:
            r["read_count"] = str(pairs(r)); got.append(r)
        if len(got) == pa.MOCK_RUNS:
            break
    if len(got) >= 2:
        for r in got:
            print("\t".join(["mock", st, r["run_accession"], st, r["instrument_model"], r["read_count"], r["base_count"],
                             "-", r["sample_title"]]))
        break
else:
    sys.exit("no replacement study qualifies")
