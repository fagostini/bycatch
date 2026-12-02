#!/usr/bin/env python3
"""Stage 2e: one real mix (PROTOCOL.md "LoD, arm (b)").

Usage: mix_real.py HOST_PREFIX REPLICATE SPECIES_PREFIX LEVEL OUT_PREFIX
       mix_real.py --selftest
HOST_PREFIX: blank 1's mix-host slice (<...>__mixhost, 3,000,000 pairs). Replicate r (1-3) takes host
pairs (r-1)*1e6 .. r*1e6-1. SPECIES_PREFIX: a real isolate pool (<species>__real__pool, 20,000 pairs).
LEVEL: contaminant fraction; k = round(LEVEL * 1e6) isolate pairs, drawn without replacement, replace
the host pairs at k random positions (seed: host, replicate, level). Total stays 1,000,000 pairs.
Optional 6th argument HOST_START overrides the host slice start (seed-1 tuning mixes, stage 4c).
Writes OUT_PREFIX_R{1,2}.fq.gz and OUT_PREFIX.truth (organism, pairs, class).
"""
import gzip, os, random, subprocess, sys

N = 1_000_000


def recs(path):
    with gzip.open(path, "rt") as f:
        while True:
            h = f.readline()
            if not h:
                return
            yield h + f.readline() + f.readline() + f.readline()


def mix(host, rep, sp, level, out, n=N, lo=None):
    k = round(level * n)
    rng = random.Random(f"{os.path.basename(host)}-{rep}-{level}")
    bac1, bac2 = list(recs(f"{sp}_R1.fq.gz")), list(recs(f"{sp}_R2.fq.gz"))
    pick = rng.sample(range(len(bac1)), k)
    at = dict(zip(sorted(rng.sample(range(n), k)), pick))
    g = [subprocess.Popen(["gzip", "-1"], stdin=subprocess.PIPE, stdout=open(f"{out}_R{m}.fq.gz.part", "wb"), text=True)
         for m in (1, 2)]
    lo = (rep - 1) * n if lo is None else lo
    i = -1
    for j, (a, b) in enumerate(zip(recs(f"{host}_R1.fq.gz"), recs(f"{host}_R2.fq.gz"))):
        if j < lo:
            continue
        i = j - lo
        if i >= n:
            break
        if i in at:
            a, b = bac1[at[i]], bac2[at[i]]
        g[0].stdin.write(a)
        g[1].stdin.write(b)
    assert i >= n - 1, f"host slice too short: {i + 1} of {n}"  # i == n after break, n - 1 at file end
    for x in g:
        x.stdin.close()
        assert x.wait() == 0
    host_org = next(recs(f"{host}_R1.fq.gz"))[1:].split()[0].rsplit("_", 1)[0]
    bac_org = bac1[0][1:].split()[0].rsplit("_", 1)[0]
    with open(f"{out}.truth", "w") as t:
        t.write(f"{host_org}\t{n - k}\thost\n")
        if k:
            t.write(f"{bac_org}\t{k}\tin_panel\n")
    for m in (1, 2):
        os.replace(f"{out}_R{m}.fq.gz.part", f"{out}_R{m}.fq.gz")


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    for pre, name, cnt in ((f"{d}/h", "human__blank_X", 300), (f"{d}/b", "rp__real", 50)):
        for m in (1, 2):
            with gzip.open(f"{pre}_R{m}.fq.gz", "wt") as f:
                f.writelines(f"@{name}_{i}\nACGT\n+\nIIII\n" for i in range(cnt))
    mix(f"{d}/h", 2, f"{d}/b", 0.1, f"{d}/o", n=100)
    names = [l.strip()[1:] for i, l in enumerate(gzip.open(f"{d}/o_R1.fq.gz", "rt")) if i % 4 == 0]
    names2 = [l.strip()[1:] for i, l in enumerate(gzip.open(f"{d}/o_R2.fq.gz", "rt")) if i % 4 == 0]
    assert names == names2 and len(names) == 100
    host = [x for x in names if x.startswith("human")]
    assert len(host) == 90 and all(100 <= int(x.rsplit("_", 1)[1]) < 200 for x in host)  # replicate 2 slice
    assert len(set(x for x in names if x.startswith("rp"))) == 10
    assert open(f"{d}/o.truth").read() == "human__blank_X\t90\thost\nrp__real\t10\tin_panel\n"
    mix(f"{d}/h", 3, f"{d}/b", 0.1, f"{d}/s", n=100, lo=150)  # explicit host start
    sn = [l.strip()[1:] for i, l in enumerate(gzip.open(f"{d}/s_R1.fq.gz", "rt")) if i % 4 == 0]
    assert all(150 <= int(x.rsplit("_", 1)[1]) < 250 for x in sn if x.startswith("human"))
    mix(f"{d}/h", 1, f"{d}/b", 0, f"{d}/z", n=100)
    assert open(f"{d}/z.truth").read() == "human__blank_X\t100\thost\n"
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    else:
        mix(sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), sys.argv[5],
            lo=int(sys.argv[6]) if len(sys.argv) > 6 else None)
