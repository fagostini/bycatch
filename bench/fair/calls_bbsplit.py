#!/usr/bin/env python3
"""BBSplit output -> count table (true_organism, call, pairs). Frozen before runs (bench/public Addendum A).

Usage:
  calls_bbsplit.py OUT_DIR truth.tsv      # OUT_DIR holds bbs_<ref>_1.fq / bbs_<ref>_2.fq (basename=bbs_%_#.fq)
  calls_bbsplit.py --selftest

Pair call:
- either mate in an AMBIGUOUS_<ref> file (ambiguous2=split: tie across references) -> "ambiguous"
- otherwise the references whose files hold either mate: exactly one -> that reference,
  two or more -> "discordant"
- in no file (unmapped, outu) -> "unassigned" via the truth totals
Ambiguous, discordant and unassigned pairs stay in the denominator: score.py counts them as neither
host nor contamination.
"""
import collections, glob, os, re, sys

from calls import fill_missing, org, truth_of, write

FILE = re.compile(r"bbs_(?P<ref>.+)_(?P<mate>[12])\.fq(\.gz)?$")


def names(path):
    import gzip
    f = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    for i, line in enumerate(f):
        if i % 4 == 0:
            yield line[1:].split()[0].removesuffix("/1").removesuffix("/2")


def count(out_dir):
    refs, amb = collections.defaultdict(set), set()
    for path in glob.glob(os.path.join(out_dir, "bbs_*.fq*")):
        m = FILE.search(os.path.basename(path))
        if not m:
            continue
        ref = m["ref"]
        for n in names(path):
            if ref.startswith("AMBIGUOUS_"):
                amb.add(n)
            else:
                refs[n].add(ref)
    c = collections.Counter()
    for n in set(refs) | amb:
        call = "ambiguous" if n in amb else (next(iter(refs[n])) if len(refs[n]) == 1 else "discordant")
        c[(org(n), call)] += 1
    return c


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    files = {
        "bbs_yeast_1.fq": ["yeast_0", "yeast_1", "ecoli_2"], "bbs_yeast_2.fq": ["yeast_0", "yeast_1"],
        "bbs_ecoli_1.fq": ["ecoli_3"], "bbs_ecoli_2.fq": ["ecoli_3", "ecoli_2"],
        "bbs_AMBIGUOUS_yeast_1.fq": ["sparadoxus_4"], "bbs_AMBIGUOUS_ecoli_1.fq": ["sparadoxus_4"],
        "bbs_AMBIGUOUS_yeast_2.fq": ["sparadoxus_4"], "bbs_AMBIGUOUS_ecoli_2.fq": ["sparadoxus_4"],
    }
    for fn, rs in files.items():
        with open(os.path.join(d, fn), "w") as f:
            f.writelines(f"@{r}/{fn[-4]}\nACGT\n+\nIIII\n" for r in rs)
    c = count(d)
    assert c == {("yeast", "yeast"): 2, ("ecoli", "discordant"): 1, ("ecoli", "ecoli"): 1,
                 ("sparadoxus", "ambiguous"): 1}, c
    truth = [("yeast", 3, "host"), ("ecoli", 2, "in_panel"), ("sparadoxus", 1, "off_panel")]
    fill_missing(c, truth)
    assert c[("yeast", "unassigned")] == 1 and sum(c.values()) == 6, c  # unmapped pair kept in the denominator
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    else:
        c = count(sys.argv[1])
        fill_missing(c, truth_of(sys.argv[2]))
        write(c)
