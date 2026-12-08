#!/usr/bin/env python3
"""Post-hoc strain test: pick the extra strains of each in-panel species (README.md "Rule").

Usage: pick.py OUT.tsv        (run from anywhere; reads ../genomes.tsv, ../strains.tsv, ../strains_ani.tsv)
       pick.py --selftest
Eligible: candidates of strains_ani.tsv with 95 <= ANI < 99.9 to the indexed genome, minus
  - the strain-rung read source (strains.tsv): its reads are scored, so it must not be indexed;
  - any assembly whose BioSample is the real isolate run's (NCBI dataset report, ENA run report).
Writes name, accession, ani, biosample, use (1 or the reason it is left out).
"""
import json, os, sys, time, urllib.request

P = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NCBI = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/dataset_report?page_size=100"
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields=sample_accession"


def get(url, tries=5):
    for t in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode()
        except Exception:
            if t == tries - 1:
                raise
            time.sleep(10 * (t + 1))


def table(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip() and not l.startswith("#")]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def eligible(ani_rows, pick):
    """(name, accession, ani) rows -> {name: [(acc, ani)]} by the ANI rule, read source left out."""
    out = {}
    for n, a, ani in ani_rows:
        if ani == "NA" or not 95 <= float(ani) < 99.9 or a == pick.get(n):
            continue
        out.setdefault(n, []).append((a, ani))
    return out


def decide(cands, run_bs, bs):
    """[(acc, ani)], real-run BioSample or None, {acc: BioSample} -> [(acc, ani, biosample, use)]."""
    return [(a, ani, bs.get(a, "NA"), "same_biosample_as_real_run" if run_bs and bs.get(a) == run_bs else "1")
            for a, ani in cands]


def main(out):
    g = {r["name"]: r for r in table(f"{P}/genomes.tsv")}
    pick = {r["name"]: r["accession"] for r in table(f"{P}/strains.tsv")}
    ani_rows = [l.rstrip("\n").split("\t") for l in open(f"{P}/strains_ani.tsv")]
    el = eligible(ani_rows, pick)
    with open(out + ".part", "w") as f:
        f.write("name\taccession\tani\tbiosample\tuse\n")
        for n, cands in el.items():
            run = g[n]["real_run"]
            run_bs = None
            if run != "-":
                run_bs = get(ENA.format(run)).splitlines()[1].split("\t")[-1]
            accs = [a for a, _ in cands]
            bs = {}
            for i in range(0, len(accs), 50):
                rep = json.loads(get(NCBI.format(",".join(accs[i:i + 50]))))
                for r in rep.get("reports", []):
                    bs[r["accession"]] = r.get("assembly_info", {}).get("biosample", {}).get("accession", "NA")
            for row in decide(cands, run_bs, bs):
                f.write("\t".join([n, *row]) + "\n")
            print(n, run_bs, sum(1 for r in decide(cands, run_bs, bs) if r[3] == "1"), "of", len(cands), file=sys.stderr)
    os.replace(out + ".part", out)


def selftest():
    el = eligible([("a", "x1", "96.0"), ("a", "x2", "99.95"), ("a", "x3", "NA"), ("a", "pick", "97"), ("b", "y", "94.9")],
                  {"a": "pick"})
    assert el == {"a": [("x1", "96.0")]}, el
    d = decide([("x1", "96"), ("x2", "97")], "SAMN1", {"x1": "SAMN1", "x2": "SAMN2"})
    assert [r[3] for r in d] == ["same_biosample_as_real_run", "1"], d
    assert decide([("x1", "96")], None, {})[0][3] == "1"
    print("selftest ok")


if __name__ == "__main__":
    selftest() if sys.argv[1] == "--selftest" else main(sys.argv[1])
