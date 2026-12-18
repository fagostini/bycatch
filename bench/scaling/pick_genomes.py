#!/usr/bin/env python3
"""Pick the nested genome series (PROTOCOL.md "Genome series"). Usage:
  pick_genomes.py MAMMAL_GENOMES_TSV FIXED_TSV VERTEBRATES_TSV > genomes.tsv
  pick_genomes.py --selftest

MAMMAL_GENOMES_TSV  bench/mammal/genomes.tsv: its in_panel and footnote rows (44 bacteria, phiX, EBV) are S0
FIXED_TSV           accession taxid organism bp level step, for the named eukaryotes of S1-S4
VERTEBRATES_TSV     accession taxid organism bp date: every RefSeq chromosome-level vertebrate reference
                    (datasets summary genome taxon 7742 --reference --assembly-source refseq)

S5-S7 are filled from vertebrates of 2-10 Gb whose taxid is not yet used, in the order of
sha256(accession), until the running total reaches the step's target. The order is fixed by the
accessions alone, so the pick is reproducible and favours no clade.
"""
import hashlib, sys

TARGETS = {"S5": 30e9, "S6": 60e9, "S7": 120e9}
MIN_BP, MAX_BP = 2e9, 10e9   # max: one genome must fit bycatch/deacon build RAM (~1-2 GB per Gb)
COLS = ["name", "step", "accession", "taxid", "organism", "bp"]


def name_of(org):  # "Canis lupus familiaris" -> "clupus"; unique enough within this list, checked below
    w = org.replace("[", "").replace("]", "").split()
    return (w[0][0] + w[1]).lower() if len(w) > 1 else w[0].lower()


def pick(s0, fixed, verts):
    rows = list(s0) + list(fixed)
    used = {r["taxid"] for r in rows}
    total = sum(r["bp"] for r in rows)
    cands = sorted((v for v in verts if MIN_BP <= v["bp"] <= MAX_BP and v["taxid"] not in used),
                   key=lambda v: hashlib.sha256(v["accession"].encode()).hexdigest())
    it = iter(cands)
    for step, target in TARGETS.items():
        while total < target:
            v = next(it)
            rows.append(dict(v, step=step, name=name_of(v["organism"])))
            total += v["bp"]
    names = [r["name"] for r in rows]
    assert len(set(names)) == len(names), "duplicate names"
    assert len(rows) < 128, f"{len(rows)} organisms: index layout would change at 128"
    return rows


def read(path, cols):
    out = []
    for l in open(path):
        if l.startswith("#") or not l.strip():
            continue
        f = l.rstrip("\n").split("\t")
        out.append(dict(zip(cols, f)))
    return out


def main(mammal, fixed, verts):
    s0 = []
    hdr = None
    for l in open(mammal):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        if hdr is None:
            hdr = {c: i for i, c in enumerate(f)}
            continue
        if f[hdr["role"]] in ("in_panel", "footnote"):
            s0.append({"name": f[0], "step": "S0", "accession": f[hdr["index"]], "taxid": f[hdr["taxid"]],
                       "organism": f[hdr["species"]], "bp": 0})  # bp filled after download
    fx = read(fixed, ["accession", "taxid", "organism", "bp", "level", "step"])
    for r in fx:
        r["bp"] = int(r["bp"])
        r["name"] = name_of(r["organism"])
    vs = read(verts, ["accession", "taxid", "organism", "bp", "date"])
    for v in vs:
        v["bp"] = int(v["bp"])
        v["organism"] = v["organism"].replace("_", " ")
    print("\t".join(COLS))
    for r in pick(s0, fx, vs):
        print("\t".join(str(r[c]) for c in COLS))


def selftest():
    s0 = [{"name": "b", "step": "S0", "accession": "A", "taxid": "1", "organism": "B b", "bp": 0}]
    fx = [{"name": "hsapiens", "step": "S3", "accession": "H", "taxid": "9606", "organism": "Homo sapiens", "bp": 3_000_000_000}]
    vs = [{"accession": f"V{i}", "taxid": str(100 + i), "organism": f"Genus{i} sp{i}", "bp": 3_000_000_000} for i in range(60)]
    vs.append({"accession": "X", "taxid": "9606", "organism": "Homo dup", "bp": 3_000_000_000})  # taxid used: skipped
    vs.append({"accession": "Y", "taxid": "7", "organism": "Small fish", "bp": 1_000_000_000})   # < 2 Gb: skipped
    vs.append({"accession": "Z", "taxid": "8", "organism": "Big lungfish", "bp": 40_000_000_000})  # > 10 Gb: skipped
    rows = pick(s0, fx, vs)
    tot = sum(r["bp"] for r in rows)
    assert 120e9 <= tot < 123e9, tot
    assert not {"X", "Y", "Z"} & {r["accession"] for r in rows}
    assert [r["step"] for r in rows].count("S5") == 9   # 3 + 9*3 = 30 Gb
    assert rows == pick(s0, fx, list(reversed(vs)))     # input order does not matter
    print("selftest ok")


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main(*sys.argv[1:])
