#!/usr/bin/env python3
"""Post-hoc strain test: score the six arms with the benchmark's own scorer, then summarise.

Usage: score.py [--groups] OUTDIR     (WORK=/var/tmp/bench_mammal_ph unless set)
--groups: score copies of the count tables with the bycatch group call `Bacteria` mapped to
`bacterial`, as PROTOCOL.md ("Calls") says; the committed scorer counts it as not bacterial.
Per cell (host, read length): OUTDIR/<host>_L<len>/{fp_blank,real_blanks,hotspots,lod_a,lod_a_summary,ladder,f1_1e-2}.tsv
(score_mammal.score) and summary.tsv, one row per arm. OUTDIR/summary_all.tsv: all cells.
"""
import os, shutil, statistics, sys

os.environ.setdefault("WORK", "/var/tmp/bench_mammal_ph")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import score_mammal as sm  # noqa: E402

ARMS = ["bycatch_" + a for a in ("default", "rescue", "mf0", "pan", "panrescue", "panmf0", "panc", "pancrescue", "grp", "pancgrp")]
CELLS = [("human", 150), ("human", 50), ("mouse", 150), ("mouse", 50)]


def rows(path):
    lines = [l.rstrip("\n").split("\t") for l in open(path)]
    return [dict(zip(lines[0], r)) for r in lines[1:]]


def cell(out, host, L):
    sm.score(host, L, out, "posthoc")
    for f in ("mixes.tsv", "lod_b.tsv", "consistency.tsv"):  # no real mixes in this test
        os.remove(f"{out}/{f}")
    fp = {r["tool_setting"]: r for r in rows(f"{out}/fp_blank.tsv")}
    rb = rows(f"{out}/real_blanks.tsv")
    lad = rows(f"{out}/ladder.tsv")
    lod = {(r["tool_setting"], r["rung"]): r for r in rows(f"{out}/lod_a_summary.tsv")}
    f1 = {r["tool_setting"]: r["macro_f1"] for r in rows(f"{out}/f1_1e-2.tsv")}
    med = lambda t, rung, col: statistics.median(float(r[col]) for r in lad if r["tool_setting"] == t and r["rung"] == rung)
    one = lambda t, pool: float(next(r["bacterial"] for r in lad if r["tool_setting"] == t and r["pool"] == pool))
    hdr = ["arm", "sim_blank_fp_per_million", "sim_blank_ci95_high", "real_blank_calls_of_6M", "host_called_host",
           "real_median_bacterial", "real_median_own_species", "strain_median_own_species", "lmurinus_real",
           "hseropedicae_real", "mhyorhinis_real", "congener_median_bacterial", "genus_median_bacterial",
           "congener_median_host", "lod_real", "lod_strain", "lod_congener", "lod_genus", "macro_f1_1e-2"]
    lines = []
    for t in ARMS:
        x = fp[t]
        v = [t, x["per_million"], x["ci95_high"], sum(int(r["bacterial_calls"]) for r in rb if r["tool_setting"] == t),
             f"{1 - float(x['not_host_per_million']) / 1e6:.4f}",
             med(t, "real", "bacterial"), med(t, "real", "own_species"), med(t, "strain", "own_species"),
             one(t, "lmurinus__real"), one(t, "hseropedicae__real"), one(t, "mhyorhinis__real"),
             med(t, "congener", "bacterial"), med(t, "genus", "bacterial"), med(t, "congener", "host"),
             lod[(t, "real")]["median_lod_any"], lod[(t, "strain")]["median_lod_any"],
             lod[(t, "congener")]["median_lod_any"], lod[(t, "genus")]["median_lod_any"], f1[t]]
        lines.append([f"{y:.4f}" if isinstance(y, float) else str(y) for y in v])
    with open(f"{out}/summary.tsv", "w") as f:
        f.write("\n".join("\t".join(x) for x in [hdr] + lines) + "\n")
    return hdr, lines


def group_tables(work, dst):
    """Copy WORK's count tables to dst/counts with `Bacteria` -> `bacterial`; link idx, sets, stages."""
    shutil.rmtree(dst, ignore_errors=True)
    for d in ("idx", "sets", "stages"):
        os.makedirs(dst, exist_ok=True)
        os.symlink(f"{work}/{d}", f"{dst}/{d}")
    for root, _, files in os.walk(f"{work}/counts"):
        o = dst + root[len(work):]
        os.makedirs(o, exist_ok=True)
        for f in files:
            with open(f"{root}/{f}") as i, open(f"{o}/{f}", "w") as w:
                for line in i:
                    t = line.split("\t")
                    if len(t) == 3 and t[1] == "Bacteria":
                        t[1] = "bacterial"
                    w.write("\t".join(t))


def main(out, groups=False):
    if groups:
        sm.WORK = sm.WORK + "/grp"
        group_tables(os.path.dirname(sm.WORK), sm.WORK)
    allrows = []
    for host, L in CELLS:
        hdr, lines = cell(f"{out}/{host}_L{L}", host, L)
        allrows += [[host, str(L)] + x for x in lines]
    with open(f"{out}/summary_all.tsv", "w") as f:
        f.write("\n".join("\t".join(x) for x in [["host", "read_len"] + hdr] + allrows) + "\n")
    print(open(f"{out}/summary_all.tsv").read())


if __name__ == "__main__":
    main(sys.argv[-1], groups=sys.argv[1] == "--groups")
