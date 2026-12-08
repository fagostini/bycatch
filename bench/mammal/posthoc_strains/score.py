#!/usr/bin/env python3
"""Post-hoc strain test: score the four arms with the benchmark's own scorer, then summarise.

Usage: score.py OUTDIR     (WORK=/var/tmp/bench_mammal_ph unless set)
Writes OUTDIR/{fp_blank,real_blanks,lod_a,lod_a_summary,ladder,f1_1e-2}.tsv (score_mammal.score) and
OUTDIR/summary.tsv: one row per arm.
"""
import os, statistics, sys

os.environ.setdefault("WORK", "/var/tmp/bench_mammal_ph")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import score_mammal as sm  # noqa: E402

ARMS = ["bycatch_default", "bycatch_rescue", "bycatch_pan", "bycatch_panrescue"]


def rows(path):
    lines = [l.rstrip("\n").split("\t") for l in open(path)]
    return [dict(zip(lines[0], r)) for r in lines[1:]]


def main(out):
    sm.score("human", 150, out, "posthoc")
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
    with open(f"{out}/summary.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for t in ARMS:
            x = fp[t]
            v = [t, x["per_million"], x["ci95_high"], sum(int(r["bacterial_calls"]) for r in rb if r["tool_setting"] == t),
                 f"{1 - float(x['not_host_per_million']) / 1e6:.4f}",
                 med(t, "real", "bacterial"), med(t, "real", "own_species"), med(t, "strain", "own_species"),
                 one(t, "lmurinus__real"), one(t, "hseropedicae__real"), one(t, "mhyorhinis__real"),
                 med(t, "congener", "bacterial"), med(t, "genus", "bacterial"), med(t, "congener", "host"),
                 lod[(t, "real")]["median_lod_any"], lod[(t, "strain")]["median_lod_any"],
                 lod[(t, "congener")]["median_lod_any"], lod[(t, "genus")]["median_lod_any"], f1[t]]
            f.write("\t".join(f"{y:.4f}" if isinstance(y, float) else str(y) for y in v) + "\n")
    print(open(f"{out}/summary.tsv").read())


if __name__ == "__main__":
    main(sys.argv[1])
