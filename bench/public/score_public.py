#!/usr/bin/env python3
"""Score every run of run_tools.sh (PROTOCOL.md, Addenda A and B). Rules are the pre-registered ones;
nothing here picks a threshold.

Usage: score_public.py WORK OUT_DIR
  WORK/counts/<set>/<panel>/<tool>_<setting>.tsv, truth.tsv   (run_tools.sh)
  WORK/out/<set>/<panel>/{kraken2_c*/kreport, bycatch_w*/report.tsv}
  WORK/idx/<panel>/panel.tsv (name, taxid, fasta), WORK/genomes_B.tsv (panel B view of genomes.tsv)
Writes to OUT_DIR:
  scores.tsv       one row per set, panel, tool, setting: score.py metrics (+ absent_fp) and the
                   shares of unassigned / ambiguous / discordant pairs; sample-level rows for sylph
                   and sourmash (in-panel estimate and detected organisms only)
  relatives.tsv    close-relative outcomes (relatives.py) per set, panel, tool, setting
  minimizers.tsv   one row per organism reported by Kraken2 or bycatch: evidence columns and the truth
                   (true low-level positive or false call)
  minimizer_auc.tsv  per tool and evidence column: AUC separating true from false rows (descriptive)
"""
import csv, glob, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "fair"))
sys.path.insert(0, HERE)
import score as S  # noqa: E402
from relatives import outcomes, read_counts  # noqa: E402

WORK, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
GENOMES = {"A": os.path.join(HERE, "genomes.tsv"), "B": os.path.join(WORK, "genomes_B.tsv")}
SAMPLE_LEVEL = ("sylph", "sourmash")


def truth_of(path):
    return [(o, int(k), c) for o, k, c in (l.rstrip("\n").split("\t") for l in open(path))]


def use(panel):
    """Reset score.py to its cod defaults, then switch to this panel."""
    S.PANEL = ["cod", "human", "mouse", "lsinapis", "drosophila", "arabidopsis", "yeast", "mtb", "ecoli", "phix"]
    S.HOST, S.FOOT = "cod", ["phix"]
    S.COLS = [c for c in S.COLS if c != "absent_fp"]
    S.use_panel(GENOMES[panel])


def fmt(x):
    return f"{x:.6g}" if isinstance(x, float) else str(x)


def sample_level(tool, path, truth, host):
    tot = sum(k for _, k, _ in truth)
    inp = sum(k for _, k, c in truth if c == "in_panel") / tot
    est, found = 0.0, set()
    if os.path.getsize(path):
        for x in csv.DictReader(open(path), delimiter="\t" if tool == "sylph" else ","):
            if tool == "sylph":
                name, frac = os.path.basename(x["Genome_file"]).removesuffix(".fa"), float(x["Sequence_abundance"]) / 100
            else:
                name, frac = x["name"], float(x["f_unique_weighted"])
            found.add(name)
            if name != host:
                est += frac
    return {"inpanel_est": est, "inpanel_true": inp, "inpanel_abs_err": abs(est - inp),
            "detected": float(len(found - {host}))}


# --- scores and relatives -------------------------------------------------------------------
score_rows, rel_rows = [], []
for cdir in sorted(glob.glob(f"{WORK}/counts/*/*/")):
    st, panel = cdir.rstrip("/").split("/")[-2:]
    use(panel)
    truth = truth_of(f"{cdir}truth.tsv")
    for f in sorted(glob.glob(f"{cdir}*.tsv")):
        run = os.path.basename(f)[:-4]
        if run == "truth":
            continue
        tool, _, setting = run.partition("_")
        setting = setting or "-"
        if tool in SAMPLE_LEVEL:
            r = sample_level(tool, f, truth, S.HOST)
        else:
            counts = read_counts(f)
            assert sum(counts.values()) == sum(k for _, k, _ in truth), f"{f}: counts do not sum to the pairs"
            r = S.score(counts, truth)
            n = sum(counts.values())
            for cat in ("unassigned", "ambiguous", "discordant"):
                r[f"{cat}_share"] = sum(v for (_, c), v in counts.items() if c == cat) / n
            for org, (pairs, k) in outcomes(GENOMES[panel], counts).items():
                rel_rows.append([st, panel, tool, setting, org, pairs] + [f"{k[x]:.4f}" for x in
                                ("named", "unresolved", "host", "relative", "other")])
        score_rows.append((st, panel, tool, setting, r))

cols = S.COLS + ["unassigned_share", "ambiguous_share", "discordant_share"]
with open(f"{OUT}/scores.tsv", "w") as o:
    o.write("\t".join(["set", "panel", "tool", "setting"] + cols) + "\n")
    for st, panel, tool, setting, r in score_rows:
        o.write("\t".join([st, panel, tool, setting] + [fmt(r[c]) if c in r else "" for c in cols]) + "\n")
with open(f"{OUT}/relatives.tsv", "w") as o:
    o.write("set\tpanel\ttool\tsetting\torganism\tpairs\tnamed\tunresolved\thost\trelative\tother\n")
    o.writelines("\t".join(map(str, r)) + "\n" for r in rel_rows)

# --- distinct minimizers / markers (Kraken2 and bycatch) --------------------------------------
# Per organism row of a report (host and footnote excluded): the evidence, and the truth:
#   true  = the organism has reads in the set and at least half of the pairs called it are its own
#   false = it has no reads in the set, or most pairs called it belong to other organisms
mrows = []
for cdir in sorted(glob.glob(f"{WORK}/counts/*/*/")):
    st, panel = cdir.rstrip("/").split("/")[-2:]
    use(panel)
    n_true = {o: k for o, k, _ in truth_of(f"{cdir}truth.tsv")}
    taxid = {l.split("\t")[1]: l.split("\t")[0] for l in open(f"{WORK}/idx/{panel}/panel.tsv")}
    odir = f"{WORK}/out/{st}/{panel}"
    for f in sorted(glob.glob(f"{cdir}kraken2_c*.tsv") + glob.glob(f"{cdir}bycatch_w*.tsv")):
        run = os.path.basename(f)[:-4]
        tool, setting = run.split("_", 1)
        counts = read_counts(f)
        ev = {}
        if tool == "kraken2":
            for line in open(f"{odir}/{run}/kreport"):
                x = line.rstrip("\n").split("\t")
                if x[6] in taxid:  # pct, clade reads, taxon reads, minimizers, distinct, rank, taxid, name
                    ev[taxid[x[6]]] = {"reads": int(x[1]), "minimizers": int(x[3]), "distinct": int(x[4])}
        else:
            rd = csv.DictReader(open(f"{odir}/{run}/report.tsv"), delimiter="\t")
            for x in rd:
                if x["category"] in S.PANEL and x["reads"] and int(x["reads"]):
                    ev[x["category"]] = {"reads": int(x["reads"]), "minimizers": int(x["marker_hits"] or 0),
                                         "distinct": int(x["distinct_markers"] or 0),
                                         "diversity": float(x["diversity"]) if x["diversity"] else float("nan")}
        for o, e in ev.items():
            if o == S.HOST or o in S.FOOT or e["reads"] == 0:
                continue
            called = sum(v for (_, c), v in counts.items() if c == o)
            own = counts.get((o, o), 0)
            label = "true" if n_true.get(o, 0) and called and own >= called / 2 else "false"
            mrows.append({"set": st, "panel": panel, "tool": tool, "setting": setting, "organism": o,
                          "true_pairs": n_true.get(o, 0), "called_pairs": called, "own_pairs": own,
                          "label": label, **e, "distinct_per_read": e["distinct"] / e["reads"]})

mcols = ["set", "panel", "tool", "setting", "organism", "true_pairs", "called_pairs", "own_pairs", "label",
         "reads", "minimizers", "distinct", "distinct_per_read", "diversity"]
with open(f"{OUT}/minimizers.tsv", "w") as o:
    o.write("\t".join(mcols) + "\n")
    for r in mrows:
        o.write("\t".join(fmt(r.get(c, "")) for c in mcols) + "\n")


def auc(pos, neg):
    """Mann-Whitney AUC: P(a true row scores above a false row), ties count half."""
    if not pos or not neg:
        return float("nan")
    return sum((p > q) + 0.5 * (p == q) for p in pos for q in neg) / (len(pos) * len(neg))


with open(f"{OUT}/minimizer_auc.tsv", "w") as o:
    o.write("tool\tsetting\tevidence\tn_true\tn_false\tauc\n")
    for tool, setting in sorted({(r["tool"], r["setting"]) for r in mrows}):
        rs = [r for r in mrows if r["tool"] == tool and r["setting"] == setting]
        for e in ("reads", "minimizers", "distinct", "distinct_per_read", "diversity"):
            vals = [(r[e], r["label"]) for r in rs if e in r and r[e] == r[e]]
            pos = [v for v, l in vals if l == "true"]
            neg = [v for v, l in vals if l == "false"]
            if vals:
                o.write(f"{tool}\t{setting}\t{e}\t{len(pos)}\t{len(neg)}\t{fmt(auc(pos, neg))}\n")
print(f"{len(score_rows)} runs scored, {len(rel_rows)} relative rows, {len(mrows)} minimizer rows")
