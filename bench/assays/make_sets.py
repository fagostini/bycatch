#!/usr/bin/env python3
"""Stage 1c: the benchmark sets from $DATA/pools (PROTOCOL.md "Sets"), into $DATA/sets/L150:
<set>_R1.fq.gz, <set>_R2.fq.gz and <set>.truth (source, pairs, class). Resumable per set.

Usage: make_sets.py            (WORK, DATA from the environment; run from anywhere)
       make_sets.py --selftest
Mixes use ../mammal/mix_real.py's mix(): k = round(f * n) pool pairs replace host pairs at seeded random positions.
"""
import csv, glob, gzip, os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "mammal"))
from mix_real import mix  # noqa: E402

RNA_LEVELS = (0, 1e-5, 1e-4, 1e-3)
S16_LEVELS = (1e-4, 1e-3, 1e-2, 1e-1)
MIX_CATS = ("reagent", "skin", "culture")  # replicate r takes the first species of category r with a pool
FALLBACK = ("reagent", "skin", "culture", "mouse", "gut", "pathogen")


def cls(source):
    if source.startswith("human__blank") or source.startswith("myco_"):
        return "host"
    if source.startswith(("s16_", "mock_")):
        return "sample"
    return "spike" if source.endswith("__spike") else "in_panel"


def truth(r1):
    n = {}
    with gzip.open(r1, "rt") as f:
        for i, line in enumerate(f):
            if i % 4 == 0:
                s = line[1:].split()[0].rsplit("_", 1)[0]
                n[s] = n.get(s, 0) + 1
    return "".join(f"{s}\t{k}\t{cls(s)}\n" for s, k in sorted(n.items()))


def done(out, s):  # finish() rewrites .truth last; mix() writes one before renaming its reads
    return all(os.path.exists(f"{out}/{s}{x}") for x in (".truth", "_R1.fq.gz", "_R2.fq.gz"))


def finish(out, s):
    with open(f"{out}/{s}.truth.part", "w") as t:
        t.write(truth(f"{out}/{s}_R1.fq.gz"))
    os.replace(f"{out}/{s}.truth.part", f"{out}/{s}.truth")
    print("set", s, flush=True)


def place(pools, out, src, s):
    """A single-source slice becomes a set (moved, not copied)."""
    if done(out, s):
        return
    for m in (1, 2):
        shutil.move(f"{pools}/{src}_R{m}.fq.gz", f"{out}/{s}_R{m}.fq.gz")
    finish(out, s)


def concat(pools, out, pattern, s):
    if done(out, s):
        return
    for m in (1, 2):
        with open(f"{out}/{s}_R{m}.fq.gz.part", "wb") as o:
            for f in sorted(glob.glob(f"{pools}/{pattern}_R{m}.fq.gz")):
                with open(f, "rb") as i:
                    shutil.copyfileobj(i, o)
        os.replace(f"{out}/{s}_R{m}.fq.gz.part", f"{out}/{s}_R{m}.fq.gz")
    finish(out, s)


def split_rrna(out, src, s, ref):
    """PROTOCOL.md "Metrics" 5: pairs with an rRNA k-mer (bbduk k=31 against SortMeRNA's default rRNA database)
    are renamed <species>__rrna_<n>, the others keep <species>__rna_<n>."""
    if done(out, s):
        return
    hit = f"{out}/{src}.rrna.names"
    subprocess.run([f"{os.environ['WORK']}/env_bbs/bin/bbduk.sh", f"in={out}/{src}_R1.fq.gz", f"in2={out}/{src}_R2.fq.gz", f"ref={ref}", "k=31",
                    f"outm={hit}.fq", "threads=16"],  # outm alone: matched pairs, interleaved
                   check=True, stderr=open(f"{out}/{src}.bbduk.log", "w"))
    names = {l[1:].split()[0] for i, l in enumerate(open(f"{hit}.fq")) if i % 4 == 0}
    for m in (1, 2):
        with gzip.open(f"{out}/{src}_R{m}.fq.gz", "rt") as i, gzip.open(f"{out}/{s}_R{m}.fq.gz.part", "wt", 1) as o:
            for k, line in enumerate(i):
                if k % 4 == 0 and line[1:].split()[0] in names:
                    line = line.replace("__rna_", "__rrna_", 1)
                o.write(line)
    for m in (1, 2):
        os.replace(f"{out}/{s}_R{m}.fq.gz.part", f"{out}/{s}_R{m}.fq.gz")
        os.remove(f"{out}/{src}_R{m}.fq.gz")
    os.remove(f"{out}/{src}.truth")
    os.remove(f"{hit}.fq")
    finish(out, s)


def mix_species(genomes, pools, kind):
    """3 species, category by category, first in genomes.tsv order with a <species>__<kind> pool."""
    rows = [r for r in csv.DictReader((l for l in open(genomes) if not l.startswith("#")), delimiter="\t")
            if r["role"] == "in_panel"]
    has = lambda r: os.path.exists(f"{pools}/{r['name']}__{kind}__pool_R1.fq.gz")
    got = []
    for c in MIX_CATS + FALLBACK:
        if len(got) == 3:
            break
        sp = next((r["name"] for r in rows if r["category"] == c and has(r) and r["name"] not in got), None)
        if sp:
            got.append(sp)
    return got


def main():
    data = os.environ["DATA"]
    pools, out = f"{data}/pools", f"{data}/sets/L150"
    os.makedirs(out, exist_ok=True)
    src = [r for r in csv.DictReader((l for l in open(f"{HERE}/sources.tsv") if not l.startswith("#")),
                                     delimiter="\t")]
    runs = lambda role: [r["run"] for r in src if r["role"] == role]
    # single-source sets
    for run in runs("rna_blank"):
        place(pools, out, f"human__blank_{run}__blank", f"human__blank_{run}")
    for r in src:
        if r["role"].startswith("myco_"):
            place(pools, out, f"myco_{r['run']}__blank", f"myco_{r['run']}")
    for run in runs("16s_blank"):
        place(pools, out, f"s16_{run}__blank", f"s16_{run}")
    for run in runs("mock"):
        place(pools, out, f"mock_{run}__blank", f"mock_{run}")
    # the mixes read the pools, so they come before the contaminant pools are concatenated away
    host = f"{pools}/human__blank_{runs('rna_blank')[0]}__mixhost"
    genomes = os.path.join(HERE, "..", "mammal", "genomes.tsv")
    picked = {}
    for kind, tag in (("rna", "rna"), ("real", "wgs")):
        sp = mix_species(genomes, pools, kind)
        picked[tag] = sp
        for r, s in enumerate(sp, start=1):
            for f in RNA_LEVELS:
                name = f"rnamix_r{r}_0" if f == 0 else f"rnamix_{tag}_r{r}_{f:g}"
                if not done(out, name):
                    mix(host, r, f"{pools}/{s}__{kind}__pool", f, f"{out}/{name}")
                    finish(out, name)
    b16 = runs("16s_blank")
    for spike in ("human", "phix"):
        for r, run in enumerate(b16, start=1):
            for f in S16_LEVELS:
                name = f"s16mix_{spike}_r{r}_{f:g}"
                if not done(out, name):
                    mix(f"{out}/s16_{run}", r, f"{pools}/{spike}__spike__pool", f, f"{out}/{name}", n=300000, lo=0)
                    finish(out, name)
    concat(pools, out, "*__rna__pool", "contam_rna_all")
    split_rrna(out, "contam_rna_all", "contam_rna", os.environ["RRNA_REF"])
    concat(pools, out, "*__real__pool", "contam_wgs")
    with open(f"{out}/mix_species.tsv", "w") as t:
        t.write("".join(f"{tag}\tr{r}\t{s}\n" for tag, sp in picked.items() for r, s in enumerate(sp, start=1)))


def selftest():
    assert cls("human__blank_SRR1") == "host" and cls("cacnes__rna") == "in_panel"
    assert cls("phix__spike") == "spike" and cls("mock_ERR1") == "sample" and cls("s16_SRR2") == "sample"
    assert f"{1e-05:g}" == "1e-05" and f"{0.001:g}" == "0.001"
    print("selftest ok")


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
