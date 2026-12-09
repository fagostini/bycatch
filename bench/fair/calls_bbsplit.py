#!/usr/bin/env python3
"""BBSplit output -> count table (true_organism, call, pairs). Frozen before runs (bench/public Addendum A).

Usage:
  calls_bbsplit.py OUT_DIR truth.tsv [--bacteria FILE]      # OUT_DIR holds bbs_<ref>_1.fq / bbs_<ref>_2.fq (basename=bbs_%_#.fq)
  calls_bbsplit.py --selftest

Pair call:
- either mate in an AMBIGUOUS_<ref> file -> "ambiguous"
- otherwise the references whose files hold either mate: exactly one -> that reference,
  two or more -> "discordant"
- in the unmapped files (outu1/outu2 = u_1.fq/u_2.fq) -> "unassigned"
- in no output at all -> "ambiguous": BBSplit 40.06 with ambiguous2=split writes no AMBIGUOUS_
  files; pairs tied across references are left out of every output (checked: with
  ambiguous2=best no pair is missing)
With --bacteria FILE (bench/mammal, ambiguous2=all, one panel bacterium per line): a pair in the
files of two or more references, all of them listed in FILE -> "bacterial" (a tie or a split among
bacteria); with any other reference among them it stays "discordant". Without it nothing changes.
Ambiguous, discordant and unassigned pairs stay in the denominator: score.py counts them as neither
host nor contamination.
"""
import collections, glob, os, re, sys

from calls import keep, org, truth_of, write

FILE = re.compile(r"bbs_(?P<ref>.+)_(?P<mate>[12])\.fq(\.gz)?$")


def names(path):
    import gzip
    f = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    for i, line in enumerate(f):
        if i % 4 == 0:
            yield line[1:].split()[0].removesuffix("/1").removesuffix("/2")


def count(out_dir, bacteria=None):
    refs, amb, unmapped = collections.defaultdict(set), set(), set()
    for m in (1, 2):
        u = os.path.join(out_dir, f"u_{m}.fq")
        if os.path.exists(u):
            unmapped.update(names(u))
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
        if n in amb:
            call = "ambiguous"
        elif len(refs[n]) == 1:
            call = next(iter(refs[n]))
        else:
            call = "bacterial" if bacteria and refs[n] <= bacteria else "discordant"
        c[(org(n), call)] += 1
        keep(n, call)
    for n in unmapped - set(refs) - amb:
        c[(org(n), "unassigned")] += 1
        keep(n, "unassigned")
    return c


def fill_ambiguous(c, truth):
    """Pairs in no output file are the ones BBSplit left out as tied across references."""
    seen = collections.Counter()
    for (t, _), v in c.items():
        seen[t] += v
    for o, k, _ in truth:
        if k > seen[o]:
            c[(o, "ambiguous")] += k - seen[o]


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    files = {
        "bbs_yeast_1.fq": ["yeast_0", "yeast_1", "ecoli_2"], "bbs_yeast_2.fq": ["yeast_0", "yeast_1"],
        "bbs_ecoli_1.fq": ["ecoli_3"], "bbs_ecoli_2.fq": ["ecoli_3", "ecoli_2"],
        "bbs_AMBIGUOUS_yeast_1.fq": ["sparadoxus_4"], "bbs_AMBIGUOUS_ecoli_1.fq": ["sparadoxus_4"],
        "bbs_AMBIGUOUS_yeast_2.fq": ["sparadoxus_4"], "bbs_AMBIGUOUS_ecoli_2.fq": ["sparadoxus_4"],
        "u_1.fq": ["yeast_5"], "u_2.fq": ["yeast_5"],
    }
    for fn, rs in files.items():
        with open(os.path.join(d, fn), "w") as f:
            f.writelines(f"@{r}/{fn[-4]}\nACGT\n+\nIIII\n" for r in rs)
    c = count(d)
    assert c == {("yeast", "yeast"): 2, ("ecoli", "discordant"): 1, ("ecoli", "ecoli"): 1,
                 ("sparadoxus", "ambiguous"): 1, ("yeast", "unassigned"): 1}, c
    truth = [("yeast", 4, "host"), ("ecoli", 2, "in_panel"), ("sparadoxus", 1, "off_panel")]
    fill_ambiguous(c, truth)
    assert c[("yeast", "ambiguous")] == 1 and sum(c.values()) == 7, c  # pair in no output: tied, kept
    d = tempfile.mkdtemp()  # bench/mammal, ambiguous2=all: ties go to every best reference
    files = {"bbs_ba_1.fq": ["b_1", "b_2"], "bbs_ba_2.fq": ["b_1", "b_2"],
             "bbs_bb_1.fq": ["b_1"], "bbs_bb_2.fq": ["b_1"], "bbs_host_1.fq": ["b_2"], "bbs_host_2.fq": ["b_2"]}
    for fn, rs in files.items():
        with open(os.path.join(d, fn), "w") as f:
            f.writelines(f"@{r}/{fn[-4]}\nACGT\n+\nIIII\n" for r in rs)
    c = count(d, {"ba", "bb"})
    assert c == {("b", "bacterial"): 1, ("b", "discordant"): 1}, c
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    else:
        a = sys.argv[1:]
        bac = None
        if "--bacteria" in a:
            i = a.index("--bacteria"); bac = {l.strip() for l in open(a[i + 1]) if l.strip()}; del a[i:i + 2]
        c = count(a[0], bac)
        fill_ambiguous(c, truth_of(a[1]))
        write(c)
