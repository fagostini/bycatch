#!/usr/bin/env python3
"""Arm (a): in-silico samples drawn from count tables (PROTOCOL.md "Metrics" 2 and 4, "Tuning").

Usage:
  insilico_mix.py tune COUNTS_DIR BACTERIA          # COUNTS_DIR = $WORK/counts/L<len>/<host>; seed-1 sets
  insilico_mix.py lod  COUNTS_DIR BACTERIA SEED     # SEED 1 or 2: blank <host>__blank_s<SEED>, contam_s<SEED>
  insilico_mix.py tune_sample COUNTS_DIR BACTERIA HOST  # sylph, sourmash on sets tune_<HOST>_r*_0.001
  insilico_mix.py --selftest
BACTERIA: panel bacteria, one per line ($WORK/idx/<host>/bacteria.txt).
Count tables: <set>/<tool>_<setting>.tsv with organism, call, pairs (bench/fair/calls*.py).

A sample is N = 1,000,000 pairs: k = round(f * N) pairs drawn without replacement from one contaminant
pool's calls and N - k from the simulated host blank's calls (multivariate hypergeometric), seed 7.
A bacterial call is a panel bacterium, "bacterial" (any tool) or "contaminant" (deacon); footnotes
(phiX, EBV), the host, "both" and every unassigned kind are not.

tune: per tool setting, the blank rate (bacterial calls per million pairs of the whole seed-1 blank) and
the contamination F1 at f = 1e-3 with all strain pools pooled, averaged over 100 draws. Per pair: TP =
contaminant pair with a bacterial call, FP = host pair with a bacterial call, FN = contaminant pair
without one. Pick per tool: highest F1 (rounded to 3 decimals) among settings with blank rate <= 2 per
million; ties and "none eligible" go to the default (the first setting in run_tools.sh order).

tune_sample (sylph, sourmash; PROTOCOL.md "Tuning"): on the seed-1 real-format mixes (tune_mixes.sh, f =
1e-3), the estimated bacterial fraction is the sum over panel bacteria of sylph Sequence_abundance / 100
or sourmash f_unique_weighted (0 when nothing is reported; a failed run scores as not run). Fraction
error = |estimate - f| / f, median over the replicates. Pick: lowest error rounded to 3 decimals; ties go to
the default. No blank cap: these tools give no per-pair calls.

lod: per tool setting and contaminant pool, 100 draws per level. Detected: bacterial calls >= T =
max(3, 99th percentile of bacterial calls over 100 blank-only draws). Species-correct: also calls of the
pool's own species >= max(3, 99th percentile of that species' calls on the blank draws); scored for
the strain rung and real isolates only. LoD: the lowest level from which every higher level is detected
in >= 95 % of draws ("-" if none). Fraction error per level: median over draws of
|bacterial calls / N - f| / f.
"""
import collections, glob, os, sys
import numpy as np

N = 1_000_000
LEVELS = (1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 1e-2)
DRAWS = 100
SEED = 7
ORDER = {  # default first, as in run_tools.sh
    "bycatch": ["default", "rescue", "mf0", "mf0.3", "w11"], "kraken2": ["c0", "c0.05", "c0.1", "c0.2", "c0.5"],
    "kunpeng": ["c0", "c0.05", "c0.1", "c0.2", "c0.5"], "deacon": ["a2", "a1", "a3"],
    "bbsplit": ["m0.76", "m0.90", "m0.97"], "fqscreen": ["default", "sens", "vsens"]}


def read_table(path):
    t = collections.defaultdict(collections.Counter)
    for line in open(path):
        o, c, n = line.rstrip("\n").split("\t")
        t[o][c] += int(n)
    return t


# Bacterial calls that name no panel organism. "Bacteria" is bycatch's group call (PROTOCOL.md "Calls":
# a read whose call is the Bacteria group is bacterial); missing before 2026-12-08, see README "Deviations".
BACTERIAL = ("bacterial", "contaminant", "Bacteria")


class Pool:
    """One organism's calls as arrays: per call, its count, and whether it is bacterial."""

    def __init__(self, counter, bacteria):
        self.calls = sorted(counter)
        self.n = np.array([counter[c] for c in self.calls], dtype=np.int64)
        self.bac = np.array([c in bacteria or c in BACTERIAL for c in self.calls])
        self.total = int(self.n.sum())

    def merged(pools):
        c = collections.Counter()
        for p in pools:
            c.update(dict(zip(p.calls, p.n.tolist())))
        out = Pool.__new__(Pool)
        out.calls = sorted(c); out.n = np.array([c[x] for x in out.calls], dtype=np.int64)
        idx = {x: b for p in pools for x, b in zip(p.calls, p.bac)}
        out.bac = np.array([idx[x] for x in out.calls]); out.total = int(out.n.sum())
        return out

    def draw(self, k, rng, size):
        """size draws of k pairs without replacement -> (size, n_calls) counts."""
        assert k <= self.total, f"draw of {k} from a pool of {self.total}"
        if k == 0:
            return np.zeros((size, len(self.calls)), dtype=np.int64)
        return rng.multivariate_hypergeometric(self.n, k, size=size)

    def col(self, call):
        return self.calls.index(call) if call in self.calls else None


def bac_calls(pool, d):
    return d[:, pool.bac].sum(axis=1)


def p99(x):
    return float(np.percentile(x, 99))


def tune(blank, strains, f=1e-3, n=N, draws=DRAWS, seed=SEED):
    """(blank rate per million, mean F1) for one setting."""
    rate = blank.n[blank.bac].sum() / blank.total * 1e6
    rng = np.random.default_rng(seed)
    k = round(f * n)
    tp = bac_calls(strains, strains.draw(k, rng, draws))
    fp = bac_calls(blank, blank.draw(n - k, rng, draws))
    f1 = 2 * tp / (2 * tp + fp + (k - tp))
    return rate, float(f1.mean())


def pick(rows):
    """rows: [(setting, rate, f1)] in default-first order -> chosen setting."""
    ok = [(round(f1, 3), -i, s) for i, (s, rate, f1) in enumerate(rows) if rate <= 2]
    return max(ok)[2] if ok else rows[0][0]


def lod(blank, pool, species=None, n=N, draws=DRAWS, seed=SEED):
    """dict: lod_any, lod_species, frac_err per level."""
    rng = np.random.default_rng(seed)
    bd = blank.draw(n, rng, draws)
    T = max(3, p99(bac_calls(blank, bd)))
    sb, sp = blank.col(species) if species else None, pool.col(species) if species else None
    Ts = max(3, p99(bd[:, sb])) if sb is not None else 3
    det, dets, err = {}, {}, {}
    for f in LEVELS:
        k = round(f * n)
        if k > pool.total:
            det[f] = dets[f] = None; err[f] = None; continue
        h, c = blank.draw(n - k, rng, draws), pool.draw(k, rng, draws)
        b = bac_calls(blank, h) + bac_calls(pool, c)
        det[f] = (b >= T).mean()
        if species:
            s = (h[:, sb] if sb is not None else 0) + (c[:, sp] if sp is not None else 0)
            dets[f] = ((b >= T) & (s >= Ts)).mean()
        err[f] = float(np.median(np.abs(b / n - f) / f))

    def first(d):
        best = "-"
        for f in reversed(LEVELS):
            if d.get(f) is None or d[f] < 0.95:
                break
            best = f
        return best
    return {"T": T, "lod_any": first(det), "lod_species": first(dets) if species else "", "err": err}


def sample_estimate(path, bacteria):
    """Bacterial fraction from a sylph profile or sourmash gather table; None if the run failed."""
    import csv
    rows = [l for l in open(path) if not l.startswith("#")]
    if any(l.startswith("# failed") for l in open(path)):
        return None
    if not rows:
        return 0.0
    sylph = "\t" in rows[0]
    r = csv.DictReader(rows, delimiter="\t" if sylph else ",")
    if sylph:
        return sum(float(x["Sequence_abundance"]) / 100 for x in r
                   if os.path.basename(x["Genome_file"]).rsplit(".", 1)[0] in bacteria)
    return sum(float(x["f_unique_weighted"]) for x in r if x["name"].split()[0] in bacteria)


def pick_low(rows):
    """rows: [(setting, err)] default first -> lowest error at 3 decimals; ties to the earlier (default)."""
    ok = [(round(e, 3), i, s) for i, (s, e) in enumerate(rows) if e is not None]
    return min(ok)[2] if ok else rows[0][0]


def main_tune_sample(cdir, bacteria, host, f=1e-3):
    print("tool\tsetting\testimates\tmedian_frac_err\tpick")
    for tool, order in (("sylph", ["m95", "m90"]), ("sourmash", ["th50000", "th2000"])):
        rows, est = [], {}
        for s in order:
            ps = sorted(glob.glob(f"{cdir}/tune_{host}_r*_0.001/{tool}_{s}.tsv"))
            if not ps:
                continue
            e = [sample_estimate(x, bacteria) for x in ps]
            est[s] = e
            rows.append((s, None if None in e else float(np.median([abs(x - f) / f for x in e]))))
        if not rows:
            continue
        p = pick_low(rows)
        for s, err in rows:
            print(f"{tool}\t{s}\t{','.join('fail' if x is None else f'{x:.2e}' for x in est[s])}\t"
                  f"{'fail' if err is None else f'{err:.4f}'}\t{'*' if s == p else ''}")


def tables(cdir, set_):
    return {os.path.basename(p)[:-4]: p for p in glob.glob(f"{cdir}/{set_}/*.tsv")}


def main_tune(cdir, bacteria):
    host = os.path.basename(cdir.rstrip("/"))
    bt, ct = tables(cdir, f"{host}__blank_s1"), tables(cdir, "contam_s1")
    print("tool\tsetting\tblank_per_million\tf1_1e-3\tpick")
    for tool, order in ORDER.items():
        rows = []
        for s in order:
            t = f"{tool}_{s}"
            if t not in bt or t not in ct:
                continue
            b = read_table(bt[t]); c = read_table(ct[t])
            blank = Pool(b[f"{host}__blank"], bacteria)
            strains = Pool.merged([Pool(v, bacteria) for o, v in c.items() if o.endswith("__strain")])
            rows.append((s, *tune(blank, strains)))
        if not rows:
            continue
        p = pick(rows)
        for s, rate, f1 in rows:
            print(f"{tool}\t{s}\t{rate:.2f}\t{f1:.4f}\t{'*' if s == p else ''}")


def main_lod(cdir, bacteria, seed):
    host = os.path.basename(cdir.rstrip("/"))
    bt, ct = tables(cdir, f"{host}__blank_s{seed}"), tables(cdir, f"contam_s{seed}")
    print("tool_setting\tpool\tT\tlod_any\tlod_species\t" + "\t".join(f"frac_err_{f:g}" for f in LEVELS))
    for t in sorted(set(bt) & set(ct)):
        b = read_table(bt[t]); c = read_table(ct[t])
        blank = Pool(b[f"{host}__blank"], bacteria)
        for o in sorted(c):
            sp = o.split("__")[0] if o.endswith(("__strain", "__real")) else None
            r = lod(blank, Pool(c[o], bacteria), sp)
            e = "\t".join("" if r["err"][f] is None else f"{r['err'][f]:.4f}" for f in LEVELS)
            print(f"{t}\t{o}\t{r['T']:g}\t{r['lod_any']}\t{r['lod_species']}\t{e}")


def selftest():
    assert Pool(collections.Counter({"Bacteria": 3, "human": 1}), set()).bac.tolist() == [True, False]
    bac = {"ec"}
    blank = Pool(collections.Counter({"human": 2_500_000}), bac)
    half = Pool(collections.Counter({"ec": 10_000, "unassigned": 10_000}), bac)
    full = Pool(collections.Counter({"ec": 20_000}), bac)
    # no false calls: T = 3; all-bacterial pool detected at 1e-5 (k = 10)
    r = lod(blank, full, "ec")
    assert r["T"] == 3 and r["lod_any"] == 1e-5 and r["lod_species"] == 1e-5, r
    # half the pool called: at k = 10, P(>= 3) is about 0.945 < 0.95, so 3e-5
    assert lod(blank, half, "ec")["lod_any"] == 3e-5
    # fraction error: half called -> |0.5 f - f| / f = 0.5 at every level
    assert abs(lod(blank, half)["err"][1e-3] - 0.5) < 0.02
    # 1e-2 needs 10,000 pairs: a 5,000-pair pool has no 1e-2 level and so no LoD
    assert lod(blank, Pool(collections.Counter({"ec": 5_000}), bac))["lod_any"] == "-"
    # F1: no FP, every contaminant pair called -> 1; a noisy blank (400 / M) is not eligible
    assert tune(blank, full) == (0.0, 1.0)
    noisy = Pool(collections.Counter({"human": 2_499_000, "ec": 1_000}), bac)
    rate, f1 = tune(noisy, full)
    assert rate == 400 and 0.83 < f1 < 0.84, (rate, f1)  # TP 1000, E[FP] 399.6: 2000 / 2399.6 = 0.834
    assert pick([("default", 0, 0.9001), ("x", 0, 0.9004)]) == "default"   # tie at 3 decimals
    assert pick([("default", 0, 0.90), ("x", 1, 0.95), ("y", 3, 0.99)]) == "x"
    assert pick([("default", 5, 0.90), ("x", 3, 0.95)]) == "default"       # none eligible
    import tempfile
    d = tempfile.mkdtemp()
    open(f"{d}/s.tsv", "w").write("Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\n"
                                  "x\t/g/human.fa\t1\t99.85\nx\t/g/ec.fa\t1\t0.15\n")
    open(f"{d}/m.csv", "w").write("intersect_bp,f_unique_weighted,name\n1,0.9,human\n1,0.002,ec\n# gather done\n")
    open(f"{d}/e.csv", "w").write("# gather done\n")
    open(f"{d}/x.tsv", "w").write("# failed or timeout\n")
    assert abs(sample_estimate(f"{d}/s.tsv", bac) - 0.0015) < 1e-12
    assert abs(sample_estimate(f"{d}/m.csv", bac) - 0.002) < 1e-12
    assert sample_estimate(f"{d}/e.csv", bac) == 0.0 and sample_estimate(f"{d}/x.tsv", bac) is None
    assert pick_low([("m95", 0.2004), ("m90", 0.2001)]) == "m95"
    assert pick_low([("m95", None), ("m90", 0.5)]) == "m90" and pick_low([("m95", 0.5), ("m90", 0.1)]) == "m90"
    print("selftest ok")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "--selftest":
        selftest()
    else:
        bac = {l.strip() for l in open(a[2]) if l.strip()}
        {"tune": lambda: main_tune(a[1], bac), "lod": lambda: main_lod(a[1], bac, a[3]),
         "tune_sample": lambda: main_tune_sample(a[1], bac, a[3])}[a[0]]()
