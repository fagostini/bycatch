#!/usr/bin/env python3
"""Rescore results/ from the committed count tables, after the per-read tools' runs are gone.

Usage: rescore.py OUTDIR [--old]
The scorer needs three things deleted in stage 9: the tools' own reports ($WORK/out, for the real
mixes) and the mix truth files ($WORK/sets). Both are replayed from the committed
results/<host>/L<len>/mixes.tsv, whose rows they produced. The rest is rescored from counts/ and
$WORK/idx (bacteria lists). --old scores with the bacterial calls as before 2026-12-08 (no "Bacteria"),
which must reproduce the committed results byte for byte (checked by the caller with diff).
"""
import csv, os, sys, tempfile

P = os.path.dirname(os.path.abspath(__file__))
BENCH_WORK = os.environ.get("WORK", "/var/tmp/bench_mammal")
sys.path.insert(0, P)
import insilico_mix  # noqa: E402

if "--old" in sys.argv:
    insilico_mix.BACTERIAL = ("bacterial", "contaminant")
import score_mammal as sm  # noqa: E402

sm.BACTERIAL = insilico_mix.BACTERIAL


def mixes(host, L):
    with open(f"{P}/results/{host}/L{L}/mixes.tsv") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def replay_own(rows):
    """sm.own replacement: (detected set or None, estimate or None) from committed mixes.tsv rows."""
    by = {(r["tool_setting"], r["mix"]): r for r in rows}

    def own(t, host, L, s, bac, taxa, T):
        r = by[(t, s)]
        det = None if r["detected"] == "fail" else (set() if r["detected"] == "-" else set(r["detected"].split(",")))
        est = None if r["own_estimate"] in ("", "fail") else float(r["own_estimate"])
        return det, est
    return own


def main(out):
    work = tempfile.mkdtemp(prefix="rescore_", dir="/var/tmp")
    os.symlink(f"{P}/counts", f"{work}/counts")
    os.symlink(f"{BENCH_WORK}/idx", f"{work}/idx")
    sm.WORK = work
    try:
        for host in ("human", "mouse"):
            for L in (150, 50):
                rows = mixes(host, L)
                d = f"{work}/sets/L{L}"
                os.makedirs(d, exist_ok=True)
                for r in rows:  # truth: only the contaminant species is read, as <species>__real
                    with open(f"{d}/{r['mix']}.truth", "w") as f:
                        f.write(f"{r['species']}__real\t0\tcontaminant\n" if r["species"] != "-" else "")
                sm.own = replay_own(rows)
                sm.score(host, L, f"{out}/{host}/L{L}", "rescore")
    finally:
        for root, dirs, files in os.walk(work, topdown=False):
            for f in files:
                os.remove(os.path.join(root, f))
            for x in dirs:
                p = os.path.join(root, x)
                os.unlink(p) if os.path.islink(p) else os.rmdir(p)
        os.rmdir(work)


if __name__ == "__main__":
    main(sys.argv[1])
