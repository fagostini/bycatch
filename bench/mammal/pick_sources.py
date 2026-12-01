#!/usr/bin/env python3
"""Stage 0: apply the pick rules of PROTOCOL.md to panel.tsv. Writes genomes.tsv, blanks.tsv and
strain_candidates.tsv. Needs network (NCBI datasets CLI, ENA portal API). Deterministic given the
state of NCBI and ENA on the day it runs; the date goes into the outputs.

Usage: pick_sources.py [--datasets PATH] [--only-genomes | --only-reads]
"""
import collections, datetime, gzip, json, re, subprocess, sys, urllib.parse, urllib.request

DS = "datasets"
ENA = "https://www.ebi.ac.uk/ena/portal/api/search"
NOVASEQ = ['Illumina NovaSeq 6000', 'Illumina NovaSeq X', 'Illumina NovaSeq X Plus']
# NovaSeq 6000 instrument ids start with A, NovaSeq X with LH (Illumina header field 1).
NOVA_ID = re.compile(r"^(A\d{5}|LH\d{5})$")
# Illumina header: instrument:run:flowcell:lane:tile:x:y. SRA often strips it ("@SRR1.1 1/1");
# then the ENA instrument_model decides (as in bench/public Addendum B).
ILLUMINA = re.compile(r"(?:^@|\s)([A-Za-z0-9_-]+):\d+:[A-Za-z0-9-]+:\d+:\d+:\d+:\d+")
FIXED = {  # footnotes and hosts: single obvious sequence, not picked by rule
    "phix": ("NC_001422.1", "-"), "ebv": ("NC_007605.1", "-"),
    # index = primary assembly unit of the RefSeq reference; sim = a different individual/strain
    "human": ("GCF_000001405.40", "GCA_021951015.1,GCA_021950905.1"),  # GRCh38.p14 / HG002 mat+pat
    "mouse": ("GCF_000001635.27", "GCA_921998315.2"),                   # GRCm39 / DBA_2J_v3
}
HUMAN_BLANKS = [  # (sample, candidate runs in order); rule in PROTOCOL.md "Real blanks"
    ("HG002", ["SRR14724532"]), ("HG005", ["SRR14724528"]), ("HG001", ["SRR10965088", "SRR8454589"])]
MOUSE_STUDIES = ["PRJDB12484", "PRJDB15772", "PRJNA577183", "PRJNA579175", "PRJNA599482", "PRJNA664888"]


def ds_lines(*args):
    out = subprocess.run([DS, *args, "--as-json-lines"], capture_output=True, text=True)
    return [json.loads(l) for l in out.stdout.splitlines() if l.strip()]


def taxid(species):
    r = ds_lines("summary", "taxonomy", "taxon", species)
    t = r[0]["taxonomy"]
    assert t.get("rank", "SPECIES").upper() == "SPECIES", (species, t.get("rank"))
    return t["tax_id"]


def assemblies(species, *flags):
    rows = ds_lines("summary", "genome", "taxon", species, "--assembly-source", "RefSeq",
                    "--exclude-atypical", *flags)
    return sorted(rows, key=lambda d: d["accession"])


def level(d):
    return d["assembly_info"]["assembly_level"]


def pick_index(species):
    """RefSeq reference if Complete Genome, else lowest-accession RefSeq complete, else the reference."""
    ref = assemblies(species, "--reference")
    if ref and level(ref[0]) == "Complete Genome":
        return ref[0]
    comp = assemblies(species, "--assembly-level", "complete")
    return comp[0] if comp else (ref[0] if ref else None)


def pick_sim(species):
    """Off-panel read source: RefSeq reference (any level), else lowest-accession complete, else any."""
    for flags in (("--reference",), ("--assembly-level", "complete"), ()):
        a = assemblies(species, *flags)
        if a:
            return a[0]
    return None


def ena(query, fields, limit=0):
    q = urllib.parse.urlencode({"result": "read_run", "query": query, "fields": fields,
                                "limit": limit, "format": "tsv"})
    with urllib.request.urlopen(f"{ENA}?{q}", timeout=300) as r:
        lines = r.read().decode().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, l.split("\t"))) for l in lines[1:]]


def peek(url, n=100):
    """First n reads of a gzipped FASTQ: modal length; instrument ok (False only if a non-NovaSeq id is seen)."""
    for _ in range(3):
        mode, ok, err = _peek(url, n)
        if not err.startswith("read error"):
            return mode, ok, err
    return mode, ok, err


def _peek(url, n):
    req = urllib.request.Request("https://" + url if not url.startswith("http") else url)
    try:
        with urllib.request.urlopen(req, timeout=120) as r, gzip.open(r, "rt") as f:
            heads, lens = [], []
            for i, line in enumerate(f):
                if i % 4 == 0: heads.append(line)
                elif i % 4 == 1: lens.append(len(line.rstrip("\n")))
                if len(lens) >= n: break
    except Exception as e:
        return None, False, "read error: " + str(e)
    if not lens:
        return None, False, "empty"
    mode = collections.Counter(lens).most_common(1)[0][0]
    ids = {m.group(1) for h in heads for m in [ILLUMINA.search(h)] if m}
    return mode, all(NOVA_ID.match(i) for i in ids), ""


def pair_urls(run):
    fs = [f for f in run["fastq_ftp"].split(";") if f]
    r1 = [f for f in fs if f.endswith("_1.fastq.gz")]
    r2 = [f for f in fs if f.endswith("_2.fastq.gz")]
    return (r1[0], r2[0]) if r1 and r2 else None


def check_run(run, lengths):
    urls = pair_urls(run)
    if not urls:
        return "not two mate files"
    m1, nova, err = peek(urls[0])
    if err:
        return err[:70]
    if m1 not in lengths:
        return f"modal length {m1}"
    if not nova:
        return "non-NovaSeq instrument id in headers"
    m2, _, err = peek(urls[1], 20)
    if err or m2 not in lengths:
        return f"R2 length {m2} {err[:40]}"
    return ""


FIELDS = "run_accession,study_accession,sample_accession,instrument_model,read_count,base_count,fastq_ftp,strain"


def pick_isolate(tid, exclude_samples, log):
    q = (f"tax_tree({tid}) AND library_layout=PAIRED AND library_strategy=WGS AND library_source=GENOMIC "
         f"AND read_count>=1000000 AND (" + " OR ".join(f'instrument_model="{m}"' for m in NOVASEQ) + ")")
    runs = sorted(ena(q, FIELDS), key=lambda r: r["run_accession"])
    tried = 0
    for r in runs:
        if r["sample_accession"] in exclude_samples:
            continue
        why = check_run(r, range(100, 302))
        log.write(f"isolate\t{tid}\t{r['run_accession']}\t{why or 'OK'}\n")
        if not why:
            return r
        tried += 1
        if tried >= 15:
            break
    return None


def pick_blanks(log):
    out = []
    for sample, runs in HUMAN_BLANKS:
        for acc in runs:
            r = ena(f"run_accession={acc}", FIELDS)[0]
            why = check_run(r, (150, 151))
            log.write(f"blank\thuman\t{acc}\t{why or 'OK'}\n")
            if not why:
                out.append(("human", sample, r)); break
    for st in MOUSE_STUDIES:
        if sum(h == "mouse" for h, _, _ in out) == 3:
            break
        q = (f"study_accession={st} AND library_layout=PAIRED AND library_strategy=WGS "
             f"AND read_count>=25000000 AND (" + " OR ".join(f'instrument_model="{m}"' for m in NOVASEQ) + ")")
        for r in sorted(ena(q, FIELDS), key=lambda r: r["run_accession"])[:5]:
            why = check_run(r, (150, 151))
            log.write(f"blank\tmouse\t{r['run_accession']}\t{why or 'OK'}\n")
            if not why:
                out.append(("mouse", st, r)); break
    return out


def main():
    global DS
    a = sys.argv[1:]
    if "--datasets" in a:
        DS = a[a.index("--datasets") + 1]
    do_g, do_r = "--only-reads" not in a, "--only-genomes" not in a
    today = datetime.date.today().isoformat()
    panel = [l.rstrip("\n").split("\t") for l in open("panel.tsv")][1:]
    log = open("pick_sources.log", "a")
    log.write(f"# run {today}\n")
    rows = {}
    if do_g:
        cand = open("strain_candidates.tsv", "w")
        cand.write("name\taccession\tlevel\tstrain\n")
        for name, sp, role, cat, parent in panel:
            if name in FIXED:
                idx, sim = FIXED[name]
                tid = {"phix": 10847, "ebv": 10376, "human": 9606, "mouse": 10090}[name]
                rows[name] = [name, sp, role, cat, parent, str(tid), idx, sim, "-", "-"]
                continue
            tid = taxid(sp)
            if role == "in_panel":
                d = pick_index(sp)
                bios = d["assembly_info"].get("biosample", {}).get("accession", "-")
                rows[name] = [name, sp, role, cat, parent, str(tid), d["accession"], "-", level(d), bios]
                # strain rung candidates: up to 20 lowest accessions, complete/chromosome first;
                # any level only when no complete/chromosome assembly besides the index exists
                cs = [c for c in assemblies(sp, "--assembly-level", "complete,chromosome")
                      if c["accession"] != d["accession"]]
                if not cs:
                    cs = [c for c in assemblies(sp) if c["accession"] != d["accession"]]
                for c in cs[:20]:
                    s = c["organism"].get("infraspecific_names", {}).get("strain", "-")
                    cand.write(f"{name}\t{c['accession']}\t{level(c)}\t{s}\n")
            else:
                d = pick_sim(sp)
                rows[name] = [name, sp, role, cat, parent, str(tid), "-", d["accession"] if d else "-",
                              level(d) if d else "-", "-"]
            log.write(f"genome\t{name}\t{rows[name][6]}\t{rows[name][7]}\n"); log.flush()
        cand.close()
        with open("genomes.tsv", "w") as f:
            f.write(f"# picked {today} by pick_sources.py; strain rung filled by pick_strains.sh (stage 1)\n")
            f.write("name\tspecies\trole\tcategory\tparent\ttaxid\tindex\tsim\tlevel\tindex_biosample\treal_run\n")
            for name, *_ in panel:
                f.write("\t".join(rows[name] + ["-"]) + "\n")
    if do_r:
        g = [l.rstrip("\n").split("\t") for l in open("genomes.tsv") if not l.startswith("#")]
        head, g = g[0], g[1:]
        for r in g:
            if r[2] == "in_panel":
                iso = pick_isolate(r[5], {r[9]}, log)
                r[10] = iso["run_accession"] if iso else "-"
                log.flush()
        with open("genomes.tsv", "w") as f:
            f.write(f"# picked {today} by pick_sources.py; strain rung filled by pick_strains.sh (stage 1)\n")
            f.write("\t".join(head) + "\n")
            for r in g:
                f.write("\t".join(r) + "\n")
        with open("blanks.tsv", "w") as f:
            f.write(f"# picked {today} by pick_sources.py\n")
            f.write("host\tsample_or_study\trun\tstudy\tinstrument\tpairs\tbases\n")
            for host, s, r in pick_blanks(log):
                f.write(f"{host}\t{s}\t{r['run_accession']}\t{r['study_accession']}\t{r['instrument_model']}\t"
                        f"{r['read_count']}\t{r['base_count']}\n")


if __name__ == "__main__":
    main()
