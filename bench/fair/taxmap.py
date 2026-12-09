#!/usr/bin/env python3
"""Map every taxid of a DB's taxonomy to a call for calls.py. Frozen before runs.
Usage: taxmap.py nodes.dmp panel_taxids.tsv > taxmap.tsv
panel_taxids.tsv: organism  taxid
Call: the panel organism whose subtree holds the taxid; "higher" for ancestors of a panel
organism (genus Gadus, Eukaryota, root, ...); "unassigned" for anything else.
With --bacteria-root TAXID (bench/mammal: 2): a taxid inside that subtree (the root included) but
under no panel organism -> "bacterial" instead of "higher" or "unassigned"."""
import sys

args = sys.argv[1:]
broot = None
if "--bacteria-root" in args:
    i = args.index("--bacteria-root"); broot = args[i + 1]; del args[i:i + 2]
parent = {}
for line in open(args[0]):
    f = line.split("\t|\t")
    parent[f[0].strip()] = f[1].strip()
panel = dict(reversed(l.split()) for l in open(args[1]))  # taxid -> organism


def lineage(t):
    seen = [t]
    while parent.get(t, t) != t:
        t = parent[t]
        seen.append(t)
    return seen


ancestors = {a for t in panel for a in lineage(t)[1:]}
for t in parent:
    call = next((panel[a] for a in lineage(t) if a in panel), None)
    if call is None and broot and broot in lineage(t):
        call = "bacterial"
    print(f"{t}\t{call or ('higher' if t in ancestors else 'unassigned')}")
