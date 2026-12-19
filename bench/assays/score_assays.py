#!/usr/bin/env python3
"""Stage 4: scores (PROTOCOL.md "Metrics"). Reuses bench/mammal's metric code unchanged.

Usage: score_assays.py OUTDIR [BLANK]   (WORK, DATA from the environment)
       BLANK (post hoc, README): take arm (a)'s host pool and T from this RNA-seq blank run, not blank 1
       score_assays.py --selftest
Blinding: refuses to write unless $WORK/stages/runs.done exists (every tool on every set).
Count tables: $WORK/counts/L150/human/<set>/<tool>_<setting>.tsv ($WORK/w16/... for mock_* sets).
Writes into OUTDIR:
  rna_blanks.tsv, rna_hotspots.tsv   1   bacterial calls per million on each RNA-seq blank
  lod_a.tsv, lod_a_summary.tsv       2   arm (a) per pool and median, RNA and WGS pools apart
  mixes.tsv, lod_b.tsv               3   arm (b) on the real mixes, own rules, fraction error
  myco.tsv, myco_summary.tsv         4   Mycoplasma runs: uniform and own rule, per run and per tool
  read_type.tsv                      5   share called bacterial / own species per pool: rRNA, other RNA, WGS
  s16_spikes.tsv, s16_spike_lod.tsv  6   human and phiX in 16S libraries
  s16_blanks.tsv                     7   host and bacterial calls per million on the 16S blanks
  mock.tsv, mock_summary.tsv         8   genus recall, precision, L1 to Zymo's 16S composition, unassigned
  consistency.tsv                    secondary: arm (a) against the real mixes (99 % binomial interval)
"""
import collections, csv, glob, math, os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "mammal"))
import score_mammal as sm  # noqa: E402
from insilico_mix import LEVELS, N, SEED, Pool, lod, read_table, p99  # noqa: E402
from score_mammal import PERREAD, FOOT, wilson, is_bac, tsv, own_sample, binom_interval, lod_value  # noqa: E402

WORK = os.environ.get("WORK", "/var/tmp/bench_assays")
MIX_LEVELS = (0.0, 1e-5, 1e-4, 1e-3)
S16_LEVELS = (1e-4, 1e-3, 1e-2, 1e-1)
N16 = 300_000
GENUS_MIN = 1e-3  # a genus is called at >= 0.1 % of the run's genus-resolved bacterial calls
HOSTCALL = lambda k: k in ("host", "both", "human")


def work(set_):
    return f"{WORK}/w16" if set_.startswith("mock_") else WORK


def cdir(set_):
    return f"{work(set_)}/counts/L150/human/{set_}"


def tables(set_):
    return {os.path.basename(p)[:-4]: p for p in sorted(glob.glob(f"{cdir(set_)}/*.tsv"))}


def sets(prefix):
    return sorted(os.path.basename(p) for p in glob.glob(f"{WORK}/counts/L150/human/{prefix}*")
                  + glob.glob(f"{WORK}/w16/counts/L150/human/{prefix}*"))


def tool(t):
    return t.split("_")[0]


def merged(tab):
    """All organisms of a count table summed into one Counter."""
    c = collections.Counter()
    for cc in tab.values():
        c.update(cc)
    return c


def own(t, set_, names, taxa, T):
    """bench/mammal's own rule for any set (score_mammal.own reads WORK from its module)."""
    sm.WORK = work(set_)
    return sm.own(t, "human", 150, set_, names, taxa, T)


def species_taxa(nodes, taxid):
    """taxid and its ancestors up to and including its species (Bracken reports at species rank)."""
    up, rank = {}, {}
    for line in open(nodes):
        f = line.split("\t|\t")
        up[f[0].strip()], rank[f[0].strip()] = f[1].strip(), f[2].strip()
    out, t = [taxid], taxid
    while rank.get(t) not in ("species", None) and up.get(t, t) != t:
        t = up[t]; out.append(t)
    return out


def own_spike(t, set_, spike, taxids, T):
    """Own rule (PROTOCOL.md "Metrics" 6) with the spike in place of the panel bacteria. bycatch: its row only
    (score_mammal.own_bycatch would add the Bacteria group); deacon: no own rule ("-")."""
    if tool(t) == "deacon":
        return "-", None
    if tool(t) == "bycatch":
        d = f"{work(set_)}/out/L150/human/{set_}/{t}/report.tsv"
        det, est = set(), 0.0
        for r in csv.DictReader((l for l in open(d) if not l.startswith("#")), delimiter="\t"):
            if r["category"] == spike:
                if int(r["reads"]) > 0 and "low_diversity" not in r["note"]:
                    det.add(spike)
                est += float(r["em_percent"] or 0) / 100
        return det, est
    return own(t, set_, {spike}, {k: spike for k in taxids}, T)


def index_info(w):
    X = f"{w}/idx/human"
    bac = {l.strip() for l in open(f"{X}/bacteria.txt") if l.strip()}
    taxa_all = {r.split("\t")[1].strip(): r.split("\t")[0] for r in open(f"{X}/panel_taxids.tsv")}
    return bac, taxa_all


def genus_of(genomes):
    rows = csv.DictReader((l for l in open(genomes) if not l.startswith("#")), delimiter="\t")
    return {r["name"]: r["species"].split()[0] for r in rows if r["role"] == "in_panel"}


def host_draw_T(pools, n, draws=100, seed=SEED, pred=HOSTCALL):
    """T = max(3, p99 of calls matching pred in `draws` draws of n pairs from the merged pools."""
    c = collections.Counter()
    for p in pools:
        c.update(p)
    calls = sorted(c); cnt = np.array([c[k] for k in calls], dtype=np.int64)
    m = np.array([pred(k) for k in calls])
    d = np.random.default_rng(seed).multivariate_hypergeometric(cnt, min(n, int(cnt.sum())), size=draws)
    return max(3.0, p99(d[:, m].sum(axis=1)))


def first_level(det, levels):
    """Lowest level from which every higher level is detected in all replicates; '-' if none."""
    best = "-"
    for lev in reversed(levels):
        if det.get(lev):
            best = lev
        else:
            break
    return best if best == "-" else f"{best:g}"


def mock_scores(est, truth):
    """est: genus -> amount (any unit); truth: genus -> fraction. -> (recall, precision, L1, called genera)."""
    tot = sum(est.values())
    frac = {g: v / tot for g, v in est.items()} if tot else {}
    called = {g for g, f in frac.items() if f >= GENUS_MIN}
    rec = len(called & set(truth)) / len(truth)
    prec = len(called & set(truth)) / len(called) if called else float("nan")
    l1 = sum(abs(frac.get(g, 0) - truth.get(g, 0)) for g in set(frac) | set(truth)) if tot else float("nan")
    return rec, prec, l1, called


def score(out, tblank=None):
    if not os.path.exists(f"{WORK}/stages/runs.done"):
        sys.exit("blinding: runs.done missing, nothing written")
    os.makedirs(out, exist_ok=True)
    bac, taxa_all = index_info(WORK)
    taxa = {k: v for k, v in taxa_all.items() if v in bac}
    src = list(csv.DictReader((l for l in open(f"{HERE}/sources.tsv") if not l.startswith("#")), delimiter="\t"))
    blanks = [r["run"] for r in src if r["role"] == "rna_blank"]
    # 1. RNA-seq blanks
    rows, hot = [], []
    for b in blanks:
        s = f"human__blank_{b}"
        for t, p in tables(s).items():
            if tool(t) in PERREAD:
                cc = merged(read_table(p)); n = sum(cc.values())
                k = sum(v for c, v in cc.items() if is_bac(c, bac)); lo, hi = wilson(k, n)
                rows.append((t, b, n, k, k / n * 1e6, lo * 1e6, hi * 1e6, "", ""))
                hot += [(t, b, c, v, v / n * 1e6) for c, v in sorted(cc.items(), key=lambda x: -x[1]) if is_bac(c, bac)]
            else:
                det, est = own_sample(p, bac)
                rows.append((t, b, "", "", "", "", "", "fail" if det is None else ",".join(sorted(det)) or "-",
                             "fail" if est is None else est))
    tsv(f"{out}/rna_blanks.tsv", ["tool_setting", "blank", "pairs", "bacterial_calls", "per_million", "ci95_low",
                                  "ci95_high", "sample_tool_detected", "sample_tool_fraction"], rows)
    tsv(f"{out}/rna_hotspots.tsv", ["tool_setting", "blank", "call", "pairs", "per_million"], hot)
    # 2. arm (a): blank 1 + RNA pools (both halves merged) or WGS pools
    b1 = f"human__blank_{tblank or blanks[0]}"; bt = tables(b1)
    ctr = {"rna": tables("contam_rna"), "wgs": tables("contam_wgs")}
    rows, by, T = [], collections.defaultdict(list), {}
    for t in sorted(bt):
        if tool(t) not in PERREAD:
            continue
        bp = Pool(merged(read_table(bt[t])), bac)
        for kind, ct in ctr.items():
            if t not in ct:
                continue
            per = collections.defaultdict(collections.Counter)
            for o, cc in read_table(ct[t]).items():
                per[o.split("__")[0]].update(cc)
            for sp, cc in sorted(per.items()):
                r = lod(bp, Pool(cc, bac), None if tool(t) == "deacon" else sp)
                T[t] = r["T"]
                rows.append((t, kind, sp, r["T"], r["lod_any"], r["lod_species"],
                             *["" if r["err"][f] is None else r["err"][f] for f in LEVELS]))
                by[(t, kind)].append((lod_value(r["lod_any"]), lod_value(r["lod_species"]) if tool(t) != "deacon" else None))
    tsv(f"{out}/lod_a.tsv", ["tool_setting", "pool", "species", "T", "lod_any", "lod_species"]
        + [f"frac_err_{f:g}" for f in LEVELS], rows)
    med = lambda xs: (lambda m: "-" if math.isinf(m) else f"{m:g}")(float(np.median(xs))) if xs else ""
    tsv(f"{out}/lod_a_summary.tsv", ["tool_setting", "pool", "species", "median_lod_any", "median_lod_species"],
        [(t, k, len(v), med([a for a, _ in v]), med([s for _, s in v if s is not None])) for (t, k), v in sorted(by.items())])
    # 3. arm (b): real mixes; level 0 is shared by both kinds
    rows, det_at = [], collections.defaultdict(dict)
    for s in sets("rnamix_"):
        m = re.match(r"rnamix_(?:(rna|wgs)_)?r(\d)_(.+)$", s); kind, rep, lev = m.group(1), int(m.group(2)), float(m.group(3))
        truth = [l.rstrip("\n").split("\t") for l in open(f"{WORK}/sets/L150/{s}.truth")]
        sp = next((o.split("__")[0] for o, _, c in truth if c != "host"), "")
        for t in tables(s):
            det, est = own(t, s, bac, taxa, T)
            ok = None if det is None else bool(det)
            spok = None if det is None else (sp in det if sp else False)
            err = "" if est is None or lev == 0 else abs(est - lev) / lev
            rows.append((t, s, kind or "-", rep, lev, sp or "-", "fail" if det is None else ",".join(sorted(det)) or "-",
                         "fail" if ok is None else int(ok), "fail" if spok is None else int(spok),
                         "" if est is None else est, err))
            for k in ((kind,) if kind else ("rna", "wgs")):
                det_at[(t, k)][(rep, lev)] = ok
    tsv(f"{out}/mixes.tsv", ["tool_setting", "mix", "pool", "replicate", "level", "species", "detected", "any",
                             "species_ok", "own_estimate", "frac_err"], rows)
    tsv(f"{out}/lod_b.tsv", ["tool_setting", "pool", "lod", "level0_detections_of_3", "failed_runs"],
        [(t, k, first_level({lev: all(d.get((r, lev)) for r in (1, 2, 3)) for lev in MIX_LEVELS[1:]}, MIX_LEVELS[1:]),
          sum(1 for r in (1, 2, 3) if d.get((r, 0.0))), sum(1 for v in d.values() if v is None))
         for (t, k), d in sorted(det_at.items())])
    # 4. Mycoplasma runs
    rows, summ = [], collections.defaultdict(lambda: collections.Counter())
    for r in src:
        if not r["role"].startswith("myco_"):
            continue
        s, lab = f"myco_{r['run']}", r["role"].split("_")[1]
        species = r["name"]
        for t, p in tables(s).items():
            det, est = own(t, s, bac, taxa, T)
            ownpos = None if det is None else bool(det)
            if tool(t) in PERREAD:
                cc = merged(read_table(p)); n = sum(cc.values())
                k = sum(v for c, v in cc.items() if is_bac(c, bac)); pm = k / n * 1e6
                uni = int(pm >= T.get(t, math.inf)); mh = cc.get("mhominis", 0) / n * 1e6
                top = ",".join(c for c, _ in sorted(((c, v) for c, v in cc.items() if is_bac(c, bac)), key=lambda x: -x[1])[:3])
            else:
                pm, uni, mh, top = "", "", "", ""
            named = "" if det is None else int("mhominis" in det)
            rows.append((t, s, r["study"], lab, species, pm, uni, "fail" if ownpos is None else int(ownpos), mh, named, top))
            for rule, v in (("uniform", uni), ("own", ownpos)):
                if v == "" or v is None:
                    continue
                summ[(t, rule)][f"{lab}_n"] += 1; summ[(t, rule)][f"{lab}_pos"] += int(v)
    tsv(f"{out}/myco.tsv", ["tool_setting", "run", "study", "label", "species", "bacterial_per_million", "uniform_positive",
                            "own_positive", "mhominis_per_million", "own_names_mhominis", "top_bacterial_calls"], rows)
    tsv(f"{out}/myco_summary.tsv", ["tool_setting", "rule", "infected_positive", "infected_runs", "control_positive",
                                    "control_runs"],
        [(t, rule, c["infected_pos"], c["infected_n"], c["control_pos"], c["control_n"]) for (t, rule), c in sorted(summ.items())])
    # 5. read type
    rows = []
    for kind, ct in ctr.items():
        for t, p in ct.items():
            if tool(t) not in PERREAD:   # sylph/sourmash tables are sample profiles, not per-read counts
                continue
            for o, cc in sorted(read_table(p).items()):
                sp, typ = o.split("__")[0], {"rna": "rna_other", "rrna": "rna_rrna", "real": "wgs"}[o.split("__")[1]]
                n = sum(cc.values())
                rows.append((t, sp, typ, n, sum(v for c, v in cc.items() if is_bac(c, bac)) / n, cc.get(sp, 0) / n,
                             cc.get("unassigned", 0) / n))
    tsv(f"{out}/read_type.tsv", ["tool_setting", "species", "reads", "pairs", "bacterial", "own_species", "unassigned"], rows)
    # 6-7. 16S libraries
    b16 = [f"s16_{r['run']}" for r in src if r["role"] == "16s_blank"]
    rows, Tsp = [], {}
    for s in b16:
        for t, p in tables(s).items():
            if tool(t) in PERREAD:
                cc = merged(read_table(p)); n = sum(cc.values())
                h = sum(v for c, v in cc.items() if HOSTCALL(c)); k = sum(v for c, v in cc.items() if is_bac(c, bac))
                lo, hi = wilson(h, n)
                rows.append((t, s, n, h / n * 1e6, lo * 1e6, hi * 1e6, k / n, cc.get("phix", 0) / n * 1e6, cc.get("unassigned", 0) / n))
    tsv(f"{out}/s16_blanks.tsv", ["tool_setting", "blank", "pairs", "host_per_million", "ci95_low", "ci95_high",
                                  "bacterial_share", "phix_per_million", "unassigned_share"], rows)
    for t in {t for s in b16 for t in tables(s) if tool(t) in PERREAD}:
        pools = [merged(read_table(tables(s)[t])) for s in b16 if t in tables(s)]
        Tsp[(t, "human")] = host_draw_T(pools, N16)
        Tsp[(t, "phix")] = host_draw_T(pools, N16, pred=lambda k: k == "phix")
    rows, det16 = [], collections.defaultdict(dict)
    name_tax = {o: species_taxa(f"{WORK}/refs/taxdump/nodes.dmp", next(k for k, v in taxa_all.items() if v == o))
                for o in ("human", "phix")}
    for s in sets("s16mix_"):
        spike, rep, lev = re.match(r"s16mix_(human|phix)_r(\d)_(.+)$", s).groups(); rep, lev = int(rep), float(lev)
        for t, p in tables(s).items():
            det, est = own_spike(t, s, spike, name_tax[spike], {t: Tsp.get((t, spike), 3)})
            ownd = det if det in ("-", None) else int(spike in det)
            if tool(t) in PERREAD:
                cc = merged(read_table(p)); n = sum(cc.values())
                c = sum(v for k, v in cc.items() if (HOSTCALL(k) if spike == "human" else k == "phix"))
                uni = int(c >= Tsp[(t, spike)]); perr = abs(c / n - lev) / lev
            else:
                uni, perr = "", ""
            oerr = "" if est is None else abs(est - lev) / lev
            rows.append((t, s, spike, rep, lev, uni, "fail" if ownd is None else ownd, perr, "" if est is None else est, oerr))
            if uni != "":
                det16[(t, spike, "uniform")][(rep, lev)] = uni
            if ownd != "-":
                det16[(t, spike, "own")][(rep, lev)] = ownd
    tsv(f"{out}/s16_spikes.tsv", ["tool_setting", "mix", "spike", "replicate", "level", "uniform_detected", "own_detected",
                                  "perread_frac_err", "own_estimate", "own_frac_err"], rows)
    tsv(f"{out}/s16_spike_lod.tsv", ["tool_setting", "spike", "rule", "lod", "failed_runs"],
        [(t, sp, rule, first_level({lev: all(d.get((r, lev)) for r in (1, 2, 3)) for lev in S16_LEVELS}, S16_LEVELS),
          sum(1 for v in d.values() if v is None)) for (t, sp, rule), d in sorted(det16.items())])
    # 8. mock community (human16s index)
    bac16, taxa16 = index_info(f"{WORK}/w16")
    gen = genus_of(f"{HERE}/genomes_human16s.tsv")
    zymo = {r["genus"]: float(r["pct_16s"]) for r in csv.DictReader((l for l in open(f"{HERE}/zymo.tsv") if not l.startswith("#")), delimiter="\t")}
    zt = sum(zymo.values()); zymo = {g: v / zt for g, v in zymo.items()}
    rows, summ = [], collections.defaultdict(list)
    for s in sets("mock_"):
        for t, p in tables(s).items():
            if tool(t) in PERREAD and tool(t) != "deacon":
                cc = merged(read_table(p)); n = sum(cc.values())
                est = collections.Counter()
                for c, v in cc.items():
                    if c in gen:
                        est[gen[c]] += v
                un = cc.get("unassigned", 0) / n
                bshare = sum(v for c, v in cc.items() if is_bac(c, bac16)) / n
            elif tool(t) in ("sylph", "sourmash"):
                det, _ = own_sample(p, bac16)
                if det is None:
                    rows.append((t, s, "fail", "", "", "", "", "", "")); continue
                est = collections.Counter(); un = bshare = ""
                lines = [l for l in open(p) if not l.startswith("#")]
                if lines:
                    sy = "\t" in lines[0]
                    for r in csv.DictReader(lines, delimiter="\t" if sy else ","):
                        o = os.path.basename(r["Genome_file"]).rsplit(".", 1)[0] if sy else r["name"].split()[0]
                        if o in gen:
                            est[gen[o]] += float(r["Sequence_abundance"]) if sy else float(r["f_unique_weighted"])
            else:
                continue  # deacon names no organism
            rec, prec, l1, called = mock_scores(est, zymo)
            rows.append((t, s, rec, prec, l1, len(called), ",".join(sorted(called)) or "-", bshare, un))
            summ[t].append((rec, prec, l1))
    tsv(f"{out}/mock.tsv", ["tool_setting", "run", "genus_recall", "genus_precision", "l1_to_zymo", "genera_called",
                            "called", "bacterial_share", "unassigned_share"], rows)
    nm = lambda xs: float(np.nanmedian(xs)) if len(xs) else float("nan")
    tsv(f"{out}/mock_summary.tsv", ["tool_setting", "runs", "median_recall", "median_precision", "median_l1"],
        [(t, len(v), nm([a for a, _, _ in v]), nm([b for _, b, _ in v]), nm([c for _, _, c in v])) for t, v in sorted(summ.items())])
    # secondary: consistency of arm (a) with the real mixes
    rows = []
    for s in sets("rnamix_"):
        m = re.match(r"rnamix_(?:(rna|wgs)_)?r(\d)_(.+)$", s); kind, lev = m.group(1), float(m.group(3)); kk = round(lev * N)
        for t, p in tables(s).items():
            if tool(t) not in PERREAD or t not in bt:
                continue
            b = merged(read_table(bt[t])); pb = sum(v for c, v in b.items() if is_bac(c, bac)) / sum(b.values())
            mt = read_table(p)
            obs = sum(v for cc in mt.values() for c, v in cc.items() if is_bac(c, bac))
            pi = 0.0
            iso = next((o for o in mt if o.endswith(("__rna", "__real"))), None)
            if iso and kind and t in ctr[kind]:
                sp = iso.split("__")[0]
                ic = collections.Counter()
                for o, cc in read_table(ctr[kind][t]).items():
                    if o.split("__")[0] == sp:
                        ic.update(cc)
                pi = sum(v for c, v in ic.items() if is_bac(c, bac)) / sum(ic.values())
            lo, hi = binom_interval(N - kk, pb, kk, pi)
            rows.append((t, s, obs, (N - kk) * pb + kk * pi, lo, hi, int(lo <= obs <= hi)))
    tsv(f"{out}/consistency.tsv", ["tool_setting", "mix", "observed", "expected", "q0.005", "q0.995", "within"], rows)


def selftest():
    z = {"A": 0.5, "B": 0.5}
    rec, prec, l1, called = mock_scores({"A": 60, "B": 39.95, "C": 0.05}, z)
    assert rec == 1 and prec == 1 and called == {"A", "B"} and abs(l1 - (0.1 + 0.1005 + 0.0005)) < 1e-9, (rec, prec, l1)
    rec, prec, l1, called = mock_scores({"A": 50, "C": 50}, z)
    assert rec == 0.5 and prec == 0.5 and abs(l1 - 1.0) < 1e-9
    assert first_level({1e-4: True, 1e-3: True, 1e-2: True, 1e-1: True}, S16_LEVELS) == "0.0001"
    assert first_level({1e-4: True, 1e-3: False, 1e-2: True, 1e-1: True}, S16_LEVELS) == "0.01"
    assert first_level({1e-1: False}, S16_LEVELS) == "-"
    t = host_draw_T([collections.Counter({"human": 1000, "unassigned": 999000})], 300_000)
    assert 300 < t < 400, t  # ~300 expected, p99 a little above
    assert host_draw_T([collections.Counter({"unassigned": 10})], 5) == 3.0
    m = re.match(r"rnamix_(?:(rna|wgs)_)?r(\d)_(.+)$", "rnamix_r2_0")
    assert m.group(1) is None and m.group(2) == "2" and float(m.group(3)) == 0
    import tempfile
    d = tempfile.mkdtemp()
    with open(f"{d}/nodes.dmp", "w") as f:  # 10847 (no rank) under species 2886930 under genus 1
        for a, b, r in (("1", "1", "no rank"), ("2886930", "1", "species"), ("10847", "2886930", "no rank"), ("9606", "1", "species")):
            f.write(f"{a}\t|\t{b}\t|\t{r}\t|\tXX\t|\n")  # real rows have more columns
    assert species_taxa(f"{d}/nodes.dmp", "10847") == ["10847", "2886930"]
    assert species_taxa(f"{d}/nodes.dmp", "9606") == ["9606"]
    print("selftest ok")


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else score(*sys.argv[1:3])
