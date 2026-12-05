#!/usr/bin/env python3
"""Stage 7: scores per host and read length (PROTOCOL.md "Metrics").

Usage: score_mammal.py HOST LEN OUTDIR      (WORK from the environment, default /var/tmp/bench_mammal)
       score_mammal.py --selftest
Blinding: refuses to write unless the host's last scoring marker (stages/<4|5>f2_<host>.done) exists.

Reads $WORK/counts/L<len>/<host>/<set>/<tool>_<setting>.tsv (organism, call, pairs) and, for the real
mixes, each tool's own report under $WORK/out/. Writes into OUTDIR:
  fp_blank.tsv      1: bacterial calls per million on the simulated blank (seed 2), 95 % Wilson interval;
                    host pairs not called host; footnote (phiX, EBV) calls
  hotspots.tsv      1: the bacterial calls on the simulated blank, by called organism
  real_blanks.tsv   1: the same rate on each real blank (per-read tools); sylph/sourmash: panel bacteria
                    reported and the estimated bacterial fraction. BLAST adjustment: blast_check.sh
  lod_a.tsv         2/4 arm (a): insilico_mix.py lod on seed 2, per pool
  lod_a_summary.tsv 2 arm (a): median LoD over the pools of each rung ("-" = above 1e-2 counts as the top)
  mixes.tsv         3/4 arm (b): per real mix, each tool's own detection rule and own fraction estimate
  lod_b.tsv         3 arm (b): lowest level detected in all 3 replicates, with every higher level too;
                    detections on the 3 level-0 mixes
  ladder.tsv        5: per contaminant pool, share called bacterial, own species, host, unassigned
  f1_1e-2.tsv       secondary: macro F1 over in-panel strain pools at f = 1e-2 (expected counts)
  consistency.tsv   pre-registered check: per-read tools' bacterial calls on each real mix against the 99 %
                    interval predicted from real blank 1's and the isolate pool's count tables
Own detection rules (arm b), as fixed in PROTOCOL.md:
  bycatch   a panel bacterium or the Bacteria group with reads > 0 and no low_diversity note
  kraken2   a panel bacterium's species row in Bracken's output (Bracken -t 10)
  kunpeng   a panel bacterium's species row in its report with >= 10 reads (clade count)
  deacon    the uniform rule: bacterial calls >= T of arm (a) (deacon has no own rule)
  fqscreen  % one-genome hits (one hit or multiple hits) > 0 for a panel bacterium, in either mate's
            screen (the printed 2-decimal percentage, as a user reads it)
  bbsplit   refstats assignedReads >= 20 (10 pairs; BBSplit counts each mate) for a panel bacterium
  sylph     a panel bacterium in profile;  sourmash: a panel bacterium in gather
"""
import collections, csv, glob, math, os, re, sys
import numpy as np

P = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, P)
from insilico_mix import N, LEVELS, SEED, Pool, read_table, lod, sample_estimate  # noqa: E402

WORK = os.environ.get("WORK", "/var/tmp/bench_mammal")
PERREAD = ("bycatch", "kraken2", "kunpeng", "deacon", "bbsplit", "fqscreen")
MIX_LEVELS = (0.0, 1e-5, 1e-4, 1e-3)
FOOT = ("phix", "ebv")


def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), c + h


def is_bac(call, bac):
    return call in bac or call in ("bacterial", "contaminant")


def tsv(path, header, rows):
    with open(path, "w") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(fmt(x) for x in r) + "\n")


def fmt(x):
    if isinstance(x, float):
        return "nan" if x != x else f"{x:.6g}"
    return str(x)


def tables(cdir, set_):
    return {os.path.basename(p)[:-4]: p for p in sorted(glob.glob(f"{cdir}/{set_}/*.tsv"))}


def settings(cdir, set_, tools=PERREAD):
    return [t for t in tables(cdir, set_) if t.split("_")[0] in tools]


# ---------- own detection rules and estimates (arm b) ----------
def own_bycatch(d, bac):
    det, est = set(), 0.0
    for r in csv.DictReader((l for l in open(f"{d}/report.tsv") if not l.startswith("#")), delimiter="\t"):
        if r["category"] in bac or r["category"] == "Bacteria":
            if int(r["reads"]) > 0 and "low_diversity" not in r["note"]:
                det.add(r["category"])
            est += float(r["em_percent"] or 0) / 100
    return det, est


def own_bracken(path, taxa):
    det, est = set(), 0.0
    if not os.path.exists(path):
        return None, None
    for r in csv.DictReader(open(path), delimiter="\t"):
        o = taxa.get(r["taxonomy_id"])
        if o:
            det.add(o); est += float(r["fraction_total_reads"])
    return det, est


def own_kunpeng(d, taxa):
    det = set()
    for p in glob.glob(f"{d}/*.kreport2"):
        for l in open(p):
            f = l.rstrip("\n").split("\t")
            if len(f) >= 6 and f[3] == "S" and f[4] in taxa and int(f[1]) >= 10:
                det.add(taxa[f[4]])
    _, est = own_bracken(f"{d}/bracken.tsv", taxa)
    return det, est


def own_fqscreen(d, bac):
    det = set()
    for p in glob.glob(f"{d}/*/*/*_screen.txt"):
        for l in open(p):
            f = l.rstrip("\n").split("\t")
            if f[0] in bac and len(f) >= 8 and (float(f[5]) > 0 or float(f[7]) > 0):
                det.add(f[0])
    return det, None


def own_bbsplit(d, bac):
    det, ass, tot = set(), 0, 0
    for p in glob.glob(f"{d}/*/refstats.txt"):
        for l in open(p):
            if l.startswith("#"):
                continue
            f = l.rstrip("\n").split("\t")
            tot += int(f[7])
            if f[0] in bac:
                ass += int(f[7])
                if int(f[7]) >= 20:
                    det.add(f[0])
    return det, None


def own_sample(path, bac):
    est = sample_estimate(path, bac)
    if est is None:
        return None, None
    rows = [l for l in open(path) if not l.startswith("#")]
    det = set()
    if rows:
        sylph = "\t" in rows[0]
        for r in csv.DictReader(rows, delimiter="\t" if sylph else ","):
            o = os.path.basename(r["Genome_file"]).rsplit(".", 1)[0] if sylph else r["name"].split()[0]
            if o in bac:
                det.add(o)
    return det, est


def own(tool_setting, host, L, set_, bac, taxa, T):
    """-> (detected organisms or None if the run failed, own estimate or None)."""
    tool = tool_setting.split("_")[0]
    d = f"{WORK}/out/L{L}/{host}/{set_}/{tool_setting}"
    c = f"{WORK}/counts/L{L}/{host}/{set_}/{tool_setting}.tsv"
    if tool == "bycatch":
        return own_bycatch(d, bac)
    if tool == "kraken2":
        return own_bracken(f"{d}/bracken.tsv", taxa)
    if tool == "kunpeng":
        return own_kunpeng(d, taxa)
    if tool == "fqscreen":
        return own_fqscreen(d, bac)
    if tool == "bbsplit":
        return own_bbsplit(d, bac)
    if tool == "deacon":
        n = sum(v for o, cc in read_table(c).items() for k, v in cc.items() if is_bac(k, bac))
        return ({"contaminant"} if n >= T[tool_setting] else set()), None
    return own_sample(c, bac)  # sylph, sourmash


# ---------- metrics ----------
def calls_of(tab, bac):
    """organism -> (pairs, bacterial calls, host calls, own-species calls by organism prefix, footnote calls)."""
    out = {}
    for o, cc in tab.items():
        sp = o.split("__")[0]
        out[o] = (sum(cc.values()), sum(v for k, v in cc.items() if is_bac(k, bac)),
                  sum(v for k, v in cc.items() if k in ("host", "both") or k.startswith(("human", "mouse"))),
                  cc.get(sp, 0), sum(v for k, v in cc.items() if k in FOOT))
    return out


def binom_interval(n1, p1, n2, p2, q=(0.005, 0.995), draws=100_000, seed=SEED):
    rng = np.random.default_rng(seed)
    x = rng.binomial(n1, p1, draws) + rng.binomial(n2, p2, draws)
    return [float(np.quantile(x, v)) for v in q]


def lod_value(x):
    return math.inf if x in ("-", None, "") else float(x)


def score(host, L, out, prefix):
    cdir = f"{WORK}/counts/L{L}/{host}"
    X = f"{WORK}/idx/{host}"
    bac = {l.strip() for l in open(f"{X}/bacteria.txt") if l.strip()}
    taxa = {r.split("\t")[1].strip(): r.split("\t")[0] for r in open(f"{X}/panel_taxids.tsv") if r.split("\t")[0] in bac}
    blanks_real = [l.split("\t")[1] for l in open(f"{P}/blanks.tsv") if l.startswith(host + "\t")]
    os.makedirs(out, exist_ok=True)
    rows_fp, rows_hot, T = [], [], {}
    blank = tables(cdir, f"{host}__blank_s2")
    contam = tables(cdir, "contam_s2")
    # 1. simulated blank
    for t in settings(cdir, f"{host}__blank_s2"):
        cc = read_table(blank[t])[f"{host}__blank"]
        n = sum(cc.values()); b = sum(v for k, v in cc.items() if is_bac(k, bac))
        lo, hi = wilson(b, n)
        hostc = sum(v for k, v in cc.items() if k in (host, "both"))
        rows_fp.append((t, n, b, b / n * 1e6, lo * 1e6, hi * 1e6, (n - hostc) / n * 1e6,
                        sum(v for k, v in cc.items() if k in FOOT)))
        for k, v in sorted(cc.items(), key=lambda kv: -kv[1]):
            if is_bac(k, bac):
                rows_hot.append((t, k, v, v / n * 1e6))
    tsv(f"{out}/fp_blank.tsv", ["tool_setting", "pairs", "bacterial_calls", "per_million", "ci95_low", "ci95_high",
                                "not_host_per_million", "footnote_calls"], rows_fp)
    tsv(f"{out}/hotspots.tsv", ["tool_setting", "call", "pairs", "per_million"], rows_hot)
    # 1. real blanks
    rows_rb = []
    for b in blanks_real:
        s = f"{host}__blank_{b}"
        for t, p in tables(cdir, s).items():
            tool = t.split("_")[0]
            if tool in PERREAD:
                cc = read_table(p)[s]
                n = sum(cc.values()); k = sum(v for kk, v in cc.items() if is_bac(kk, bac))
                lo, hi = wilson(k, n)
                rows_rb.append((t, b, n, k, k / n * 1e6, lo * 1e6, hi * 1e6, "", ""))
            else:
                det, est = own_sample(p, bac)
                rows_rb.append((t, b, "", "", "", "", "", "fail" if det is None else ",".join(sorted(det)) or "-",
                                "fail" if est is None else est))
    tsv(f"{out}/real_blanks.tsv", ["tool_setting", "blank", "pairs", "bacterial_calls", "per_million", "ci95_low",
                                   "ci95_high", "sample_tool_detected", "sample_tool_fraction"], rows_rb)
    # 2/4 arm (a)
    rows_lod, by_rung = [], collections.defaultdict(list)
    for t in sorted(set(blank) & set(contam)):
        if t.split("_")[0] not in PERREAD:
            continue
        bp = Pool(read_table(blank[t])[f"{host}__blank"], bac)
        for o, cc in sorted(read_table(contam[t]).items()):
            sp = o.split("__")[0] if o.endswith(("__strain", "__real")) and not t.startswith("deacon") else None
            r = lod(bp, Pool(cc, bac), sp)
            T[t] = r["T"]
            rows_lod.append((t, o, r["T"], r["lod_any"], r["lod_species"],
                             *["" if r["err"][f] is None else r["err"][f] for f in LEVELS]))
            by_rung[(t, o.split("__")[1])].append((lod_value(r["lod_any"]), lod_value(r["lod_species"]) if sp else None))
    tsv(f"{out}/lod_a.tsv", ["tool_setting", "pool", "T", "lod_any", "lod_species"] + [f"frac_err_{f:g}" for f in LEVELS],
        rows_lod)
    med = lambda xs: (lambda m: "-" if math.isinf(m) else f"{m:g}")(float(np.median(xs))) if xs else ""
    tsv(f"{out}/lod_a_summary.tsv", ["tool_setting", "rung", "pools", "median_lod_any", "median_lod_species"],
        [(t, r, len(v), med([a for a, _ in v]), med([s for _, s in v if s is not None]))
         for (t, r), v in sorted(by_rung.items())])
    # 3/4 arm (b)
    rows_mix, det_at = [], collections.defaultdict(dict)
    for m in sorted(glob.glob(f"{cdir}/mix_{host}_r*")):
        s = os.path.basename(m)
        rep, lev = re.match(rf"mix_{host}_r(\d)_(.+)$", s).groups(); lev = float(lev)
        truth = [l.split("\t") for l in open(f"{WORK}/sets/L{L}/{s}.truth")]
        sp = next((o.split("__")[0] for o, _, c in truth if c.strip() != "host"), "")
        for t in tables(cdir, s):
            det, est = own(t, host, L, s, bac, taxa, T)
            ok = None if det is None else bool(det)
            spok = None if det is None else (sp in det if sp else False)
            err = "" if est is None or lev == 0 else abs(est - lev) / lev
            rows_mix.append((t, s, rep, lev, sp or "-", "fail" if det is None else ",".join(sorted(det)) or "-",
                             "fail" if ok is None else int(ok), "fail" if spok is None else int(spok),
                             "" if est is None else est, err))
            det_at[t][(int(rep), lev)] = ok
    tsv(f"{out}/mixes.tsv", ["tool_setting", "mix", "replicate", "level", "species", "detected", "any", "species_ok",
                             "own_estimate", "frac_err"], rows_mix)
    rows_lb = []
    for t, d in sorted(det_at.items()):
        best = "-"
        for lev in reversed(MIX_LEVELS[1:]):
            if all(d.get((r, lev)) for r in (1, 2, 3)):
                best = lev
            else:
                break
        rows_lb.append((t, best if best == "-" else f"{best:g}", sum(1 for r in (1, 2, 3) if d.get((r, 0.0))),
                        sum(1 for v in d.values() if v is None)))
    tsv(f"{out}/lod_b.tsv", ["tool_setting", "lod", "level0_detections_of_3", "failed_runs"], rows_lb)
    # 5. ladder
    rows_lad = []
    for t in settings(cdir, "contam_s2"):
        for o, (n, b, h, own_sp, ft) in sorted(calls_of(read_table(contam[t]), bac).items()):
            rung = o.split("__")[1]
            rows_lad.append((t, o, rung, n, b / n, own_sp / n if rung in ("strain", "real") else "", h / n,
                             (n - b - h - ft) / n))
    tsv(f"{out}/ladder.tsv", ["tool_setting", "pool", "rung", "pairs", "bacterial", "own_species", "host", "other"], rows_lad)
    # secondary: macro F1 at 1e-2 (expected counts; strain pools of in-panel species)
    rows_f1, k = [], round(1e-2 * N)
    for t in settings(cdir, "contam_s2"):
        if t.startswith("deacon"):
            continue  # names no organism: binary scores only (fp_blank, ladder)
        bt = read_table(blank[t])[f"{host}__blank"]; nb = sum(bt.values())
        f1s = []
        for o, cc in read_table(contam[t]).items():
            if not o.endswith("__strain"):
                continue
            sp = o.split("__")[0]; n = sum(cc.values())
            tp = k * cc.get(sp, 0) / n; fp = (N - k) * bt.get(sp, 0) / nb
            f1s.append(2 * tp / (2 * tp + fp + (k - tp)))
        rows_f1.append((t, len(f1s), float(np.mean(f1s))))
    tsv(f"{out}/f1_1e-2.tsv", ["tool_setting", "pools", "macro_f1"], rows_f1)
    # consistency check
    rows_c = []
    b1 = f"{host}__blank_{blanks_real[0]}"
    rb = tables(cdir, b1)
    for t, d in sorted(det_at.items()):
        if t.split("_")[0] not in PERREAD or t not in rb or t not in contam:
            continue
        bt = read_table(rb[t])[b1]; nb = sum(bt.values()); pb = sum(v for kk, v in bt.items() if is_bac(kk, bac)) / nb
        ct = read_table(contam[t])
        for m in sorted(glob.glob(f"{cdir}/mix_{host}_r*/{t}.tsv")):
            s = os.path.basename(os.path.dirname(m))
            lev = float(s.rsplit("_", 1)[1]); kk = round(lev * N)
            mt = read_table(m)
            obs = sum(v for cc in mt.values() for c, v in cc.items() if is_bac(c, bac))
            iso = next((o for o in mt if o.endswith("__real")), None)
            pi = 0.0
            if iso:
                ic = ct[iso]; pi = sum(v for c, v in ic.items() if is_bac(c, bac)) / sum(ic.values())
            lo, hi = binom_interval(N - kk, pb, kk, pi)
            rows_c.append((t, s, obs, (N - kk) * pb + kk * pi, lo, hi, int(lo <= obs <= hi)))
    tsv(f"{out}/consistency.tsv", ["tool_setting", "mix", "observed", "expected", "q0.005", "q0.995", "within"], rows_c)


def selftest():
    import tempfile
    assert wilson(0, 100)[0] == 0 and abs(wilson(50, 100)[1] - 0.5967) < 1e-3
    d = tempfile.mkdtemp()
    open(f"{d}/report.tsv", "w").write("category\treads\tpercent\tdiversity\tnote\tem_percent\n"
                                       "human\t990\t99\t0.8\thost\t99\nec\t5\t0.5\t0.9\t\t0.5\n"
                                       "sa\t3\t0.3\t0.1\tlow_diversity\t0.3\nBacteria\t2\t0.2\t0.9\tgroup\t0.2\n# x\t1\n")
    det, est = own_bycatch(d, {"ec", "sa"})
    assert det == {"ec", "Bacteria"} and abs(est - 0.01) < 1e-12, (det, est)
    os.makedirs(f"{d}/1/a")
    open(f"{d}/1/a/c_R1_screen.txt", "w").write("#v\nGenome\t#R\t#U\t%U\t#1\t%1\t#M\t%M\n"
                                                 "human\t1\t0\t0\t1\t50.00\t0\t0.00\nec\t1\t0\t0\t0\t0.00\t1\t0.01\n"
                                                 "sa\t1\t0\t0\t1\t0.00\t0\t0.00\n")
    assert own_fqscreen(d, {"ec", "sa"})[0] == {"ec"}
    open(f"{d}/1/refstats.txt", "w").write("#name\t%u\tuMB\t%a\taMB\tu\ta\tassignedReads\tb\n"
                                           "human\t0\t0\t0\t0\t0\t0\t1000\t0\nec\t0\t0\t0\t0\t0\t0\t20\t0\nsa\t0\t0\t0\t0\t0\t0\t19\t0\n")
    assert own_bbsplit(d, {"ec", "sa"})[0] == {"ec"}
    open(f"{d}/o.kreport2", "w").write(" 1.0\t12\t12\tS\t562\t  E. coli\n 1.0\t9\t9\tS\t1280\t  S. aureus\n")
    assert own_kunpeng(d, {"562": "ec", "1280": "sa"})[0] == {"ec"}
    open(f"{d}/br.tsv", "w").write("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\t"
                                   "fraction_total_reads\nE\t562\tS\t10\t0\t10\t0.001\nH\t9606\tS\t9\t0\t9\t0.999\n")
    det, est = own_bracken(f"{d}/br.tsv", {"562": "ec"})
    assert det == {"ec"} and abs(est - 0.001) < 1e-12
    lo, hi = binom_interval(999_000, 0, 1000, 1.0)
    assert lo == hi == 1000
    print("selftest ok")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "--selftest":
        selftest(); sys.exit()
    host, L, out = a
    n = "4" if host == "human" else "5"
    assert os.path.exists(f"{WORK}/stages/{n}f2_{host}.done"), f"blinding: {host} scoring runs not finished"
    score(host, L, out, n)
