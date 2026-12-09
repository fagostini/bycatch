#!/usr/bin/env python3
"""Close-relative outcomes (PROTOCOL.md Addendum A). Frozen before runs.

Usage: relatives.py genomes.tsv counts.tsv     -> per relative with reads: organism, pairs, and the
                                                  share named / unresolved / called host /
                                                  called its panel relative / other panel organism
       relatives.py --selftest
counts.tsv: true_organism, call, pairs (from bench/fair/calls*.py). Every relative pair lands in
exactly one outcome, so the five shares sum to 1.
"""
import csv, sys

HOSTLIKE = {"both"}  # deacon: hit host and contaminant index -> counted as host, as in score.py
OTHERLIKE = {"contaminant"}  # deacon: contaminant index only


def outcomes(genomes, counts):
    rows = list(csv.DictReader(open(genomes), delimiter="\t"))
    host = next(r["name"] for r in rows if r["role"] == "host")
    panel = {r["name"] for r in rows if r["role"] != "off_panel"}
    rel = {r["name"]: r["relative_of"] for r in rows if r["relative_of"] != "-"}
    out = {}
    for o, of in rel.items():
        calls = {c: v for (t, c), v in counts.items() if t == o}
        n = sum(calls.values())
        if not n:
            continue
        k = dict.fromkeys(("named", "unresolved", "host", "relative", "other"), 0)
        for c, v in calls.items():
            if c == o:
                k["named"] += v
            elif c == host or c in HOSTLIKE:
                k["host"] += v
            elif c == of:
                k["relative"] += v
            elif c in panel or c in OTHERLIKE:
                k["other"] += v
            else:  # unassigned, higher, ambiguous, discordant, bycatch special categories
                k["unresolved"] += v
        out[o] = (n, {x: v / n for x, v in k.items()})
    return out


def read_counts(path):
    c = {}
    for line in open(path):
        t, k, v = line.rstrip("\n").split("\t")
        c[(t, k)] = c.get((t, k), 0) + int(v)
    return c


def selftest():
    import os, tempfile
    g = os.path.join(tempfile.mkdtemp(), "g.tsv")
    with open(g, "w") as f:
        f.write("name\trole\trelative_of\nyeast\thost\t-\necoli\tin_panel\t-\n"
                "sparadoxus\tin_panel\tyeast\nsenterica\toff_panel\tecoli\n")
    c = {("sparadoxus", "sparadoxus"): 5, ("sparadoxus", "yeast"): 3, ("sparadoxus", "unassigned"): 2,
         ("senterica", "ecoli"): 6, ("senterica", "both"): 1, ("senterica", "higher"): 2, ("senterica", "contaminant"): 1}
    o = outcomes(g, c)
    assert o["sparadoxus"] == (10, {"named": .5, "unresolved": .2, "host": .3, "relative": 0, "other": 0}), o
    assert o["senterica"] == (10, {"named": 0, "unresolved": .2, "host": .1, "relative": .6, "other": .1}), o
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    else:
        print("organism\tpairs\tnamed\tunresolved\thost\trelative\tother")
        for o, (n, k) in outcomes(sys.argv[1], read_counts(sys.argv[2])).items():
            print(o, n, *(f"{k[x]:.4f}" for x in ("named", "unresolved", "host", "relative", "other")), sep="\t")
