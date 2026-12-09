#!/usr/bin/env python3
"""InSilicoSeq output -> benchmark pool (PROTOCOL.md "Pools").

Usage: sim_post.py IN_R1 IN_R2 NAME SEED OUT_PREFIX
       sim_post.py --selftest
Reads pairs in order; each pair is uppercased, cut to 150 nt and gets the fair damage model of
bench/fair/mix.py: adapter read-through for an insert drawn from N(350, 100) (minimum 20), and
poly-G tails on 2 % of reads. Read names become <NAME>_<n>. Writes OUT_PREFIX_R1.fq.gz and
OUT_PREFIX_R2.fq.gz (gzip -1) and returns the pair count on stdout.
"""
import gzip, os, random, subprocess, sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "fair"))
from mix import AD1, AD2, damage  # noqa: E402

L = 150
INSERT = (350, 100)


def fq(path):
    f = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    while True:
        h = f.readline()
        if not h:
            return
        s, _, q = f.readline().rstrip("\n"), f.readline(), f.readline().rstrip("\n")
        yield s, q


def post(r1, r2, name, seed, out):
    rng = random.Random(f"{name}-{seed}")
    g1 = subprocess.Popen(["gzip", "-1"], stdin=subprocess.PIPE, stdout=open(f"{out}_R1.fq.gz.part", "wb"), text=True)
    g2 = subprocess.Popen(["gzip", "-1"], stdin=subprocess.PIPE, stdout=open(f"{out}_R2.fq.gz.part", "wb"), text=True)
    n = 0
    for (s1, q1), (s2, q2) in zip(fq(r1), fq(r2), strict=True):
        # uppercase: InSilicoSeq copies soft-masking (lowercase repeats) from the assembly; real reads have none
        s1, q1, s2, q2 = s1[:L].upper(), q1[:L], s2[:L].upper(), q2[:L]
        if len(s1) < L or len(s2) < L:
            continue  # never seen with the NovaSeq model (151 nt); kept as a guard
        ins = max(20, round(rng.gauss(*INSERT)))
        s1, q1 = damage(s1, q1, L, AD1, ins, rng)
        s2, q2 = damage(s2, q2, L, AD2, ins, rng)
        g1.stdin.write(f"@{name}_{n}\n{s1}\n+\n{q1}\n")
        g2.stdin.write(f"@{name}_{n}\n{s2}\n+\n{q2}\n")
        n += 1
    for g in (g1, g2):
        g.stdin.close()
        assert g.wait() == 0
    for m in (1, 2):
        os.replace(f"{out}_R{m}.fq.gz.part", f"{out}_R{m}.fq.gz")
    return n


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    seq = "ACgt" * 38  # 152 nt, soft-masked
    for m in (1, 2):
        with open(f"{d}/in{m}.fq", "w") as f:
            for i in range(2000):
                f.write(f"@x_{i}/{m}\n{seq}\n+\n{'I' * 152}\n")
    n = post(f"{d}/in1.fq", f"{d}/in2.fq", "human", 2, f"{d}/out")
    assert n == 2000, n
    recs = list(fq(f"{d}/out_R1.fq.gz"))
    assert all(len(s) == L and len(q) == L and s == s.upper() for s, q in recs)
    names = [l for i, l in enumerate(gzip.open(f"{d}/out_R1.fq.gz", "rt")) if i % 4 == 0]
    assert names[0] == "@human_0\n" and names[-1] == "@human_1999\n"
    thru = sum(AD1[:10] in s for s, _ in recs) / n      # P(insert < 150) under N(350, 100) is about 2.3 %
    polyg = sum(s.endswith("G" * 10) for s, _ in recs) / n
    assert 0.01 < thru < 0.05 and 0.01 < polyg < 0.07, (thru, polyg)
    assert post(f"{d}/in1.fq", f"{d}/in2.fq", "human", 2, f"{d}/again") == n
    assert gzip.open(f"{d}/again_R1.fq.gz").read() == gzip.open(f"{d}/out_R1.fq.gz").read()  # deterministic
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    else:
        print(post(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]))
