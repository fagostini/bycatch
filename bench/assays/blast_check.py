#!/usr/bin/env python3
"""BLAST check for bench/assays (PROTOCOL.md "Inherited from bench/mammal": BLAST check).

Usage: blast_check.py pick  DIR     candidates of the 3 RNA-seq blanks -> DIR/candidates.tsv, DIR/query.fa
       blast_check.py score DIR     DIR/blast.tsv -> DIR/blast_summary.tsv, DIR/blast_adjusted.tsv
Reuses bench/mammal/blast_check.py unchanged: same categories, caps (50 per category and tool, 300 in all),
seed 7, kingdom from the top hit, no_hit_host post hoc. Only the real-blank categories apply here
(disputed_blank, blank_calls): per-read calls are kept only for the RNA-seq blanks (run_tools.sh), so
there is no disputed_isolate or posthoc_unassigned category.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "mammal"))
import blast_check as m

H = "human"


def blanks():
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sources.tsv")
    return [l.split("\t")[2] for l in open(p) if l.startswith("rna_blank\t")]


def use_blanks(out):
    # mammal's script reads its blanks from P/blanks.tsv; point P at a file listing the RNA-seq blanks
    os.makedirs(out, exist_ok=True)
    with open(f"{out}/blanks.tsv", "w") as f:
        f.writelines(f"{H}\t{b}\trna_blank\n" for b in blanks())  # mammal reads column 2 of 3
    m.P = out


def pick(out):
    use_blanks(out)
    real = m.calls
    # no contam_s2 in this benchmark: it yields no reads, so pick() makes no isolate categories
    m.calls = lambda p: iter(()) if "/contam_s2/" in p else real(p)
    m.pick(H, out)


def score(out):
    use_blanks(out)
    m.score(H, out)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "--selftest":
        assert len(blanks()) == 3, blanks()
        m.selftest()
    else:
        {"pick": pick, "score": score}[a[0]](a[1])
