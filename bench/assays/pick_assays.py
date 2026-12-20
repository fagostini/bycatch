#!/usr/bin/env python3
"""Stage 0: apply the pick rules of PROTOCOL.md ("Read sources"). Writes sources.tsv and pick.log.
Needs network (ENA portal API). Deterministic given the state of ENA on the day it runs.

Usage: pick_assays.py            (from bench/assays)
       pick_assays.py --selftest
"""
import collections, csv, datetime, gzip, os, re, sys, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "mammal"))
from pick_sources import ena, pair_urls, NOVASEQ, ILLUMINA, NOVA_ID  # noqa: E402

FIELDS = ("run_accession,study_accession,sample_accession,instrument_model,read_count,base_count,"
          "fastq_ftp,sample_title")
NOVA = "(" + " OR ".join(f'instrument_model="{m}"' for m in NOVASEQ) + ")"

# Human RNA-seq blanks: bulk whole-blood RNA-seq of people without an infection in the study design,
# judged from study titles on 2026-12-18 before any tool ran; tried in this order, one run per study.
BLANK_STUDIES = ["PRJNA785930", "PRJNA1163403", "PRJNA1022793", "PRJNA1064226", "PRJNA1172411"]

# Mycoplasma infection studies: human cells infected in vitro, with uninfected controls; labels read
# from sample titles on 2026-12-18. Studies whose titles do not name the infected and control groups
# (PRJNA1156321, PRJNA1108658, PRJNA792730) are not used. Co-infection (Tv+Mh) and Tv-only are left out.
MYCO = [  # study, run, label, species (taxon name in the panel or off-panel list), sample title
    ("PRJNA1166329", r"BPH-1, Mh(\d)$", "infected", "mhominis"),
    ("PRJNA1166329", r"BPH-1, Mock(\d)$", "control", "-"),
    ("PRJNA742024", r"HeLaMp rep (\d)$", "infected", "mpneumoniae"),
    ("PRJNA742024", r"HeLaG37(\d) rep \d$", "infected", "mgenitalium"),
    ("PRJNA742024", r"HeLaPBS rep (\d)$", "control", "-"),
]
MYCO_MAX = 3  # per study and label, lowest accession first

SIXTEEN_S_STUDY = "PRJNA596776"  # the bench/scaling 16S project: MiSeq 2x301 V3-V4

# Zymo even mock (D6300 cells / D6305 DNA): sample title must name it, and not another Zymo standard.
MOCK_YES = re.compile(r"D630[05]|Microbial[ _]Community[ _](DNA[ _])?Standard|ZymoBIOMICS_Microbial_Community", re.I)
MOCK_NO = re.compile(r"\bII\b|Log|Gut|Fecal|D63[1-9]\d|ITS|18S|RNA extraction", re.I)
MOCK_STUDIES, MOCK_RUNS = 3, 3

# 16S primers at the start of R1 (IUPAC): 341F (V3-V4), 515F (V4), 27F (V1-V3), 338F, 799F
PRIMERS = ["CCTACGGGNGGCWGCAG", "GTGYCAGCMGCCGCGGTAA", "GTGCCAGCMGCCGCGGTAA", "AGAGTTTGATCMTGGCTCAG",
           "ACTCCTACGGGAGGCAGCAG", "AACMGGATTAGATACCCKG"]
IUPAC = {"N": "ACGT", "W": "AT", "M": "AC", "Y": "CT", "K": "GT", "R": "AG", "S": "CG", "B": "CGT", "D": "AGT",
         "H": "ACT", "V": "ACG"}


def primer_re(p):
    return re.compile("".join(f"[{IUPAC[c]}]" if c in IUPAC else c for c in p[:15]))


PRIMER_RES = [primer_re(p) for p in PRIMERS]


def head(url, n):
    """First n records of a gzipped FASTQ: (headers, sequences)."""
    u = url if url.startswith("http") else "https://" + url
    heads, seqs = [], []
    for _ in range(3):
        heads, seqs = [], []
        try:
            with urllib.request.urlopen(u, timeout=120) as r, gzip.open(r, "rt") as f:
                for i, line in enumerate(f):
                    if i % 4 == 0: heads.append(line)
                    elif i % 4 == 1: seqs.append(line.strip())
                    if len(seqs) >= n: break
            return heads, seqs
        except Exception:
            continue
    return heads, seqs


def modal(seqs):
    return collections.Counter(map(len, seqs)).most_common(1)[0][0] if seqs else None


def primed(seqs):
    """Share of reads with a 16S primer within their first 30 bases (headers may carry a few spacer bases)."""
    return sum(any(r.search(s[:35]) for r in PRIMER_RES) for s in seqs) / max(1, len(seqs))


def check(run, lengths, nova=False, sixteen=False):
    urls = pair_urls(run)
    if not urls:
        return "not two mate files"
    h, s = head(urls[0], 100)
    if not s:
        return "read error"
    if modal(s) not in lengths:
        return f"modal length {modal(s)}"
    if nova:
        ids = {m.group(1) for x in h for m in [ILLUMINA.search(x)] if m}
        if not all(NOVA_ID.match(i) for i in ids):
            return "non-NovaSeq instrument id in headers"
    if sixteen and primed(s) < 0.5:
        return f"16S primer in {primed(s):.0%} of R1"
    _, s2 = head(urls[1], 20)
    if not s2 or modal(s2) not in lengths:
        return f"R2 length {modal(s2)}"
    return ""


def by_acc(rows):
    return sorted(rows, key=lambda r: (len(r["run_accession"]), r["run_accession"]))


def pick_blanks(log):
    out = []
    for st in BLANK_STUDIES:
        if len(out) == 3:
            break
        q = f'study_accession={st} AND library_strategy="RNA-Seq" AND library_layout=PAIRED AND read_count>=25000000 AND {NOVA}'
        for r in by_acc(ena(q, FIELDS))[:5]:
            why = check(r, (150, 151), nova=True)
            log.write(f"blank\t{st}\t{r['run_accession']}\t{why or 'OK'}\n")
            if not why:
                out.append(("rna_blank", st, r, "-")); break
    return out


def pick_rna_pools(log):
    out = []
    gen = [r for r in csv.DictReader((l for l in open(os.path.join(HERE, "..", "mammal", "genomes.tsv"))
                                      if not l.startswith("#")), delimiter="\t") if r["role"] == "in_panel"]
    for g in gen:
        q = (f'tax_tree({g["taxid"]}) AND library_strategy="RNA-Seq" AND library_source=TRANSCRIPTOMIC '
             f'AND library_layout=PAIRED AND instrument_platform=ILLUMINA AND read_count>=1000000')
        tried, got = 0, None
        for r in by_acc(ena(q, FIELDS)):
            why = check(r, range(100, 302))
            log.write(f"rna_pool\t{g['name']}\t{r['run_accession']}\t{why or 'OK'}\n")
            if not why:
                got = r; break
            tried += 1
            if tried >= 15:
                break
        if got:
            out.append(("rna_pool", g["name"], got, g["taxid"]))
        else:
            log.write(f"rna_pool\t{g['name']}\t-\tnone\n")
    return out


def pick_myco(log):
    out = []
    for st in sorted({m[0] for m in MYCO}):
        rows = by_acc(ena(f"study_accession={st}", FIELDS))
        for s, pat, label, species in (m for m in MYCO if m[0] == st):
            n = 0
            for r in rows:
                if not re.search(pat, r["sample_title"]):
                    continue
                why = check(r, range(100, 302))
                log.write(f"myco\t{st}\t{r['run_accession']}\t{r['sample_title']}\t{why or 'OK'}\n")
                if not why and n < MYCO_MAX:
                    out.append((f"myco_{label}", species, r, st)); n += 1
    return out


def pick_16s(log):
    out = []
    q = f"study_accession={SIXTEEN_S_STUDY} AND library_layout=PAIRED AND read_count>=300000"
    for r in by_acc(ena(q, FIELDS)):
        why = check(r, range(250, 302), sixteen=True)
        log.write(f"16s_blank\t{SIXTEEN_S_STUDY}\t{r['run_accession']}\t{why or 'OK'}\n")
        if not why:
            out.append(("16s_blank", SIXTEEN_S_STUDY, r, "-"))
        if len(out) == 3:
            break
    return out


def pick_mock(log):
    q = ('library_strategy=AMPLICON AND library_layout=PAIRED AND instrument_platform=ILLUMINA '
         'AND read_count>=50000 AND sample_title="*ymo*"')
    cand = collections.defaultdict(list)
    for r in ena(q, FIELDS):
        if MOCK_YES.search(r["sample_title"]) and not MOCK_NO.search(r["sample_title"]):
            cand[r["study_accession"]].append(r)
    out = []
    for st in sorted(cand, key=lambda s: (len(s), s)):
        if len(cand[st]) < 2 or len({x[1] for x in out}) == MOCK_STUDIES:
            continue
        got = []
        for r in by_acc(cand[st]):
            why = check(r, range(100, 302), sixteen=True)
            log.write(f"mock\t{st}\t{r['run_accession']}\t{r['sample_title']}\t{why or 'OK'}\n")
            if not why:
                got.append(r)
            if len(got) == MOCK_RUNS:
                break
        if len(got) >= 2:
            out += [("mock", st, r, "-") for r in got]
    return out


HUMAN_SPIKE = "SRR14724532"  # HG002 GIAB WGS, NovaSeq 2x151: bench/mammal human real blank 1


def pick_spikes(log):
    """16S arm (a) contaminants: human WGS reads (fixed run) and the lowest phiX174 Illumina run."""
    out = [("spike_human", "human", ena(f"run_accession={HUMAN_SPIKE}", FIELDS)[0], "-")]
    q = ("tax_eq(10847) AND library_layout=PAIRED AND library_strategy=WGS AND instrument_platform=ILLUMINA "
         "AND read_count>=1000000")
    for r in by_acc(ena(q, FIELDS))[:15]:
        why = check(r, range(100, 302))
        log.write(f"spike_phix	10847	{r['run_accession']}	{why or 'OK'}\n")
        if not why:
            out.append(("spike_phix", "phix", r, "-")); break
    return out


def selftest():
    assert primed(["NNCCTACGGGAGGCAGCAGTAGG", "ACGT" * 10]) == 0.5
    assert primed(["GTGCCAGCAGCCGCGGTAATAC"]) == 1.0
    assert MOCK_YES.search("ZymoBIOMICS_D6300") and not MOCK_NO.search("ZymoBIOMICS_D6300")
    assert MOCK_NO.search("ZymoBIOMICS Microbial Community DNA Standard II")
    assert MOCK_NO.search("16S rRNA gene sequencing on Illumina ZymoBIOMICS Gut Microbiome Standard")
    assert re.search(MYCO[0][1], "BPH-1, Mh3") and not re.search(MYCO[0][1], "BPH-1, TvMh3")
    assert modal(["AC", "ACG", "ACG"]) == 3
    print("selftest ok")


def main():
    with open(os.path.join(HERE, "pick.log"), "w", buffering=1) as log:
        rows = (pick_blanks(log) + pick_rna_pools(log) + pick_myco(log) + pick_16s(log) + pick_mock(log)
                + pick_spikes(log))
    with open(os.path.join(HERE, "sources.tsv"), "w") as f:
        f.write(f"# picked {datetime.date.today()} by pick_assays.py\n")
        f.write("role\tname\trun\tstudy\tinstrument\tpairs\tbases\textra\tsample_title\n")
        for role, name, r, extra in rows:
            f.write(f"{role}\t{name}\t{r['run_accession']}\t{r['study_accession']}\t{r['instrument_model']}\t"
                    f"{r['read_count']}\t{r['base_count']}\t{extra}\t{r['sample_title']}\n")
    c = collections.Counter(x[0] for x in rows)
    print(dict(c))


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
