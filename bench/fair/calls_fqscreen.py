#!/usr/bin/env python3
"""FastQ Screen --tag output -> count table (true_organism, call, pairs). Frozen before runs (addendum 2026-11-30).

Usage:
  calls_fqscreen.py R1.tagged.fastq[.gz] R2.tagged.fastq[.gz] truth.tsv [--bacteria FILE]
  calls_fqscreen.py --selftest

FastQ Screen is not pair-aware; R1 and R2 are screened apart. It appends "#FQST:<codes>" to each
header, one digit per DATABASE in conf order (0 = no hit, 1 = one hit, 2 = several hits in that
genome); the first read also carries "name1:name2:...:" before the codes.
Pair call = genomes hit by either mate: exactly one -> that organism, none or several -> "unassigned".
With --bacteria FILE (bench/mammal, one panel bacterium per line): several genomes hit, all of
them listed in FILE -> "bacterial". Without it nothing changes.
"""
import collections, gzip, sys

from calls import fill_missing, org, truth_of, write


def tagged(path):
    """Yield (read_id, codes, genome_names_or_None) per read."""
    f = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    for i, line in enumerate(f):
        if i % 4:
            continue
        head, tag = line.rstrip("\n").rsplit("#FQST:", 1)
        *names, codes = tag.split(":")
        yield head[1:].split()[0].removesuffix("/1").removesuffix("/2"), codes, names or None


def count(r1, r2, bacteria=None):
    c = collections.Counter()
    genomes = None
    for (id1, c1, n1), (id2, c2, n2) in zip(tagged(r1), tagged(r2), strict=True):
        assert id1 == id2, f"mates out of order: {id1} {id2}"
        if genomes is None:
            genomes = n1
            assert genomes and n2 == genomes, "first read must name the genomes"
        hit = [g for g, a, b in zip(genomes, c1, c2, strict=True) if a != "0" or b != "0"]
        if len(hit) == 1:
            call = hit[0]
        elif len(hit) > 1 and bacteria and set(hit) <= bacteria:
            call = "bacterial"
        else:
            call = "unassigned"
        c[(org(id1), call)] += 1
    return c


def selftest():
    import os, tempfile
    d = tempfile.mkdtemp()
    r1 = ["@cod_1#FQST:cod:human:mouse:100", "@human_1#FQST:010", "@mouse_1#FQST:110", "@cod_2#FQST:000"]
    r2 = ["@cod_1#FQST:cod:human:mouse:200", "@human_1#FQST:000", "@mouse_1#FQST:000", "@cod_2#FQST:001"]
    for name, heads in (("1.fq", r1), ("2.fq", r2)):
        with open(os.path.join(d, name), "w") as f:
            f.writelines(f"{h}\nACGT\n+\nIIII\n" for h in heads)
    c = count(os.path.join(d, "1.fq"), os.path.join(d, "2.fq"))
    assert c == {("cod", "cod"): 1, ("human", "human"): 1, ("mouse", "unassigned"): 1, ("cod", "mouse"): 1}, c
    # bench/mammal: several genomes, all bacteria -> bacterial; host among them -> unassigned
    r1 = ["@b_1#FQST:host:ba:bb:011", "@b_2#FQST:110"]
    r2 = ["@b_1#FQST:host:ba:bb:000", "@b_2#FQST:000"]
    for name, heads in (("1.fq", r1), ("2.fq", r2)):
        with open(os.path.join(d, name), "w") as f:
            f.writelines(f"{h}\nACGT\n+\nIIII\n" for h in heads)
    c = count(os.path.join(d, "1.fq"), os.path.join(d, "2.fq"), {"ba", "bb"})
    assert c == {("b", "bacterial"): 1, ("b", "unassigned"): 1}, c
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    else:
        a = sys.argv[1:]
        bac = None
        if "--bacteria" in a:
            i = a.index("--bacteria"); bac = {l.strip() for l in open(a[i + 1]) if l.strip()}; del a[i:i + 2]
        c = count(a[0], a[1], bac)
        fill_missing(c, truth_of(a[2]))
        write(c)
