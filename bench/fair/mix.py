#!/usr/bin/env python3
"""Mix ART pools into one synthetic paired set with exact, known proportions.
Usage: mix.py L seed mix outprefix      (mix: low | mid | high | thru)
Writes outprefix_R1.fq.gz, outprefix_R2.fq.gz, outprefix.truth (organism, pairs, class).
Read names are <organism>_<n>: the truth for every read.

Optional, for other panels (bench/public); without them nothing changes:
  --pools DIR             pool directory
  --panel genomes.tsv     host, in-panel and off-panel organisms from that file ...
  --tier T                ... those with a source in column tier<T> (not "-")
  --mix PAIRS,FIN,FOFF    a mix not in MIXES; the mix argument then only names it
  --pool-seed S           pool seed (default: seed, or 9 for thru)
  --no-damage             real reads: no adapter read-through, no poly-G added
  --provenance            also write outprefix.provenance: new read name, pool read name"""
import csv, random, subprocess, sys

POOLS = "/var/tmp/bench_fair/pools"
IN_PANEL = ["human", "mouse", "lsinapis", "drosophila", "arabidopsis", "yeast", "mtb", "ecoli", "phix"]
OFF_PANEL = ["pacific_cod", "dog", "frog"]
MIXES = {  # pairs, in-panel fraction, off-panel fraction; the rest is cod
    "low": (2_000_000, 0.0007, 0.0003),
    "mid": (500_000, 0.007, 0.003),
    "high": (500_000, 0.07, 0.03),
    "thru": (10_000_000, 0.007, 0.003),
}
AD1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"  # TruSeq read 1 adapter
AD2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"  # TruSeq read 2 adapter
POLYG_RATE = 0.02  # NovaSeq dark-cycle tails


def split(total, names):
    base, rem = divmod(total, len(names))
    return {n: base + (i < rem) for i, n in enumerate(names)}


def read_pool(path):
    with open(path) as f:
        lines = f.read().split("\n")
    return [(lines[i + 1], lines[i + 3], lines[i][1:].split()[0]) for i in range(0, len(lines) - 3, 4)]


def damage(seq, qual, L, adapter, insert, rng):
    if insert < L:  # adapter read-through: the insert ends inside the read
        tail = (adapter + "G" * L)[: L - insert]
        seq, qual = seq[:insert] + tail, qual[:insert] + qual[insert:][: len(tail)]
    if rng.random() < POLYG_RATE:
        start = rng.randrange(L // 2, L)
        seq, qual = seq[:start] + "G" * (L - start), qual[:start] + "#" * (L - start)
    return seq, qual


def panel_of(path, tier):
    """(host, in_panel, off_panel) of the organisms with a source in column tier<tier>."""
    rows = [r for r in csv.DictReader(open(path), delimiter="\t") if r[f"tier{tier}"] != "-"]
    host = [r["name"] for r in rows if r["role"] == "host"]
    assert len(host) == 1, f"{path} tier {tier}: need exactly one host with reads"
    pick = lambda roles: [r["name"] for r in rows if r["role"] in roles]
    return host[0], pick(("in_panel", "footnote")), pick(("off_panel",))


def parse(argv):
    pos, opt, i = [], {}, 0
    while i < len(argv):
        if argv[i] in ("--no-damage", "--provenance"):
            opt[argv[i][2:].replace("-", "_")] = True
        elif argv[i].startswith("--"):
            opt[argv[i][2:].replace("-", "_")] = argv[i + 1]
            i += 1
        else:
            pos.append(argv[i])
        i += 1
    return pos, opt


def main():
    global POOLS
    (L, seed, mix, out), opt = parse(sys.argv[1:])
    L, seed = int(L), int(seed)
    POOLS = opt.get("pools", POOLS)
    host, in_panel, off_panel = ("cod", IN_PANEL, OFF_PANEL)
    if "panel" in opt:
        host, in_panel, off_panel = panel_of(opt["panel"], opt["tier"])
    n, fin, foff = MIXES[mix] if "mix" not in opt else (int(opt["mix"].split(",")[0]),
                                                        *map(float, opt["mix"].split(",")[1:]))
    pool_seed = int(opt.get("pool_seed", 9 if mix == "thru" else seed))
    counts = split(round(n * fin), in_panel) | split(round(n * foff), off_panel)
    counts[host] = n - sum(counts.values())
    rng = random.Random(f"{L}-{seed}-{mix}")
    pairs = []
    for org, k in counts.items():
        r1 = read_pool(f"{POOLS}/{org}_L{L}_s{pool_seed}_1.fq")
        r2 = read_pool(f"{POOLS}/{org}_L{L}_s{pool_seed}_2.fq")
        assert len(r1) == len(r2) >= k, f"{org}: pool {len(r1)} < {k}"
        for j in rng.sample(range(len(r1)), k):
            pairs.append((org, r1[j], r2[j]))
        del r1, r2
    rng.shuffle(pairs)
    # shortcut: R1/R2 tails are cut independently of the true fragment ends; fine for k-mer tools.
    g1 = subprocess.Popen(["gzip", "-1"], stdin=subprocess.PIPE, stdout=open(f"{out}_R1.fq.gz", "wb"), text=True)
    g2 = subprocess.Popen(["gzip", "-1"], stdin=subprocess.PIPE, stdout=open(f"{out}_R2.fq.gz", "wb"), text=True)
    prov = open(f"{out}.provenance", "w") if opt.get("provenance") else None
    for i, (org, (s1, q1, h1), (s2, q2, _)) in enumerate(pairs):
        ins = max(20, round(rng.gauss(250, 80)))
        if not opt.get("no_damage"):
            s1, q1 = damage(s1, q1, L, AD1, ins, rng)
            s2, q2 = damage(s2, q2, L, AD2, ins, rng)
        name = f"{org}_{i}"
        g1.stdin.write(f"@{name}\n{s1}\n+\n{q1}\n")
        g2.stdin.write(f"@{name}\n{s2}\n+\n{q2}\n")
        if prov:
            prov.write(f"{name}\t{h1}\n")
    if prov:
        prov.close()
    for g in (g1, g2):
        g.stdin.close()
        assert g.wait() == 0
    with open(f"{out}.truth", "w") as t:
        for org, k in counts.items():
            cls = "host" if org == host else ("in_panel" if org in in_panel else "off_panel")
            t.write(f"{org}\t{k}\t{cls}\n")


if __name__ == "__main__":
    main()
