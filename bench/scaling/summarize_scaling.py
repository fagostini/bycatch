#!/usr/bin/env python3
"""Stage 5: summarise $WORK/times into results/ (PROTOCOL.md "Outputs").
Usage: summarize_scaling.py TIMES_DIR GENOMES_TSV GENOME_SIZES_TSV READS_TSV OUT_DIR
       summarize_scaling.py --selftest

Reads build_<tool>_<step>_r<rep>.{time,size,peakdisk,failed} and .skipped, scanidx_<tool>_<step>_r<rep>.time,
scan_<tool>_<set>_<N>_<src>_t<threads>_r<rep>.{time,failed,skipped,frags}. Medians over repeats.
Writes build_scaling.tsv, scan_vs_index.tsv, scan_scaling.tsv, fits.tsv and scaling.svg.
"""
import glob, math, os, re, statistics, sys

TOOLS = ["bycatch", "deacon", "kunpeng"]
SCAN_TOOLS = ["bycatch", "bycatch50", "deacon", "kunpeng"]
LABEL = {"bycatch": "bycatch", "bycatch50": "bycatch --every 50", "deacon": "deacon", "kunpeng": "Kun-peng"}
# categorical slots 1-3 of the validated default palette (light surface), in fixed order
COLOR = {"bycatch": "#257de0", "bycatch50": "#257de0", "deacon": "#f47230", "kunpeng": "#00b894"}
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"


def secs(t):
    s = 0.0
    for p in t.split(":"):
        s = s * 60 + float(p)
    return s


def parse(f):
    txt = open(f).read()
    get = lambda k: re.search(rf"{k}: (.+)", txt).group(1).strip()
    m = re.search(r"Exit status: (\d+)", txt)
    return {"wall": secs(get(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\)")),
            "cpu": float(get(r"User time \(seconds\)")) + float(get(r"System time \(seconds\)")),
            "rss_gb": int(get(r"Maximum resident set size \(kbytes\)")) / 1024 ** 2,
            "exit": int(m.group(1)) if m else 0}


def num(path):
    return float(open(path).read().split()[0]) if os.path.exists(path) else None


def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def why(times, stem):
    """Reason a run has no result: its .skipped text or the failing exit status."""
    for p in [os.path.join(times, f"{stem}.skipped")] + sorted(glob.glob(os.path.join(times, f"{stem}_r*.skipped"))):
        if os.path.exists(p):
            return open(p).read().strip()
    for p in sorted(glob.glob(os.path.join(times, f"{stem}_r*.failed"))):
        e = open(p).read().strip()
        # the OOM killer sends SIGKILL (137); systemd then stops the rest of the scope with SIGTERM (143)
        return f"out of memory (56 GB cap, {e})" if e in ("exit 137", "exit 143") else f"failed ({e})"
    return ""


def runs(times, stem):
    out = []
    for f in sorted(glob.glob(os.path.join(times, f"{stem}_r*.time"))):
        if os.path.exists(f[:-5] + ".failed"):
            continue
        d = parse(f)
        d.update(size=num(f[:-5] + ".size"), peakdisk=num(f[:-5] + ".peakdisk"), frags=num_frags(f[:-5] + ".frags"))
        out.append(d)
    return out


def num_frags(p):
    return int(open(p).read().split()[-1]) if os.path.exists(p) else None


def step_bp(genomes, sizes):
    bp = {}
    for l in open(sizes).read().splitlines()[1:]:
        n, _, b = l.split("\t")
        bp[n] = int(b)
    tot, out = 0, {}
    for l in open(genomes).read().splitlines()[1:]:
        f = l.split("\t")
        tot += bp[f[0]]
        out[f[1]] = tot
    return dict(sorted(out.items()))


def linfit(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    a = my - b * mx
    ss = sum((y - my) ** 2 for y in ys)
    r2 = 1 - sum((y - a - b * x) ** 2 for x, y in zip(xs, ys)) / ss if ss else 1.0
    return a, b, r2


def fmt(x, d=2):
    return "" if x is None else f"{x:.{d}f}"


def build_table(times, bp):
    rows = []
    for t in TOOLS:
        for s, b in bp.items():
            r = runs(times, f"build_{t}_{s}")
            gb = lambda k: med([x[k] for x in r])
            rows.append({"tool": t, "step": s, "genome_gb": b / 1e9, "repeats": len(r), "wall_s": gb("wall"),
                         "cpu_s": gb("cpu"), "peak_rss_gb": gb("rss_gb"),
                         "index_gb": med([x["size"] / 1e9 if x["size"] else None for x in r]),
                         "peak_disk_gb": med([x["peakdisk"] / 1e9 if x["peakdisk"] else None for x in r]),
                         "note": "" if r else why(times, f"build_{t}_{s}")})
    return rows


def scanidx_table(times, bp):
    rows = []
    for t in TOOLS:
        for s, b in bp.items():
            r = runs(times, f"scanidx_{t}_{s}")
            w = med([x["wall"] for x in r])
            rows.append({"tool": t, "step": s, "genome_gb": b / 1e9, "repeats": len(r), "wall_s": w,
                         "peak_rss_gb": med([x["rss_gb"] for x in r]), "pairs_per_s": 1e7 / w if w else None,
                         "note": "" if r else why(times, f"scanidx_{t}_{s}") or why(times, f"build_{t}_{s}")})
    return rows


def scan_table(times, sets):
    rows = []
    for st in sets:
        for t in SCAN_TOOLS:
            start = med([x["wall"] for x in runs(times, f"scan_{t}_{st}_1000_file_t16")])
            for n in [10**7, 3 * 10**7, 10**8, 3 * 10**8, 10**9]:
                for src in ["file", "fifo", "pairs"]:
                    r = runs(times, f"scan_{t}_{st}_{n}_{src}_t16")
                    stem = f"scan_{t}_{st}_{n}_{src}_t16"
                    if not r and not glob.glob(os.path.join(times, stem + "_r*")):
                        continue
                    w = med([x["wall"] for x in r])
                    fr = {x["frags"] for x in r if x["frags"] is not None}
                    note = "" if r else why(times, stem)
                    if fr and fr != {n}:
                        note = f"read {sorted(fr)} pairs, expected {n}"
                    rows.append({"set": st, "tool": t, "pairs": n, "input": src, "threads": 16, "repeats": len(r),
                                 "wall_s": w, "cpu_s": med([x["cpu"] for x in r]),
                                 "peak_rss_gb": med([x["rss_gb"] for x in r]),
                                 "peak_disk_gb": med([x["peakdisk"] / 1e9 if x["peakdisk"] else None for x in r]),
                                 "startup_s": start,
                                 "pairs_per_s": n / (w - (start or 0)) if w else None, "note": note})
            for th in [1, 4, 8]:
                r = runs(times, f"scan_{t}_{st}_10000000_file_t{th}")
                if r:
                    w = med([x["wall"] for x in r])
                    rows.append({"set": st, "tool": t, "pairs": 10**7, "input": "file", "threads": th, "repeats": len(r),
                                 "wall_s": w, "cpu_s": med([x["cpu"] for x in r]), "peak_rss_gb": med([x["rss_gb"] for x in r]),
                                 "peak_disk_gb": None, "startup_s": start, "pairs_per_s": 1e7 / (w - (start or 0)), "note": ""})
    return rows


def main_series(scan, st, t):
    """N -> wall at 16 threads: the file run where there is one (N <= B, or Kun-peng's file pairs),
    else the pipe run (bycatch and deacon above B); the pipe controls at N <= B are left out."""
    pts = {}
    for r in sorted(scan, key=lambda r: r["input"] == "fifo"):
        if r["set"] == st and r["tool"] == t and r["threads"] == 16 and r["wall_s"]:
            pts.setdefault(r["pairs"], r["wall_s"])
    return pts


def fits(build, scan):
    out = []
    for t in TOOLS:
        pts = [r for r in build if r["tool"] == t and r["wall_s"]]
        for k in ["wall_s", "cpu_s", "peak_rss_gb", "index_gb", "peak_disk_gb"]:
            p = [(math.log(r["genome_gb"]), math.log(r[k])) for r in pts if r[k]]
            if len(p) >= 3:
                a, b, r2 = linfit(*zip(*p))
                out.append({"fit": "build_loglog", "tool": t, "set": "", "measure": k, "points": len(p),
                            "slope_or_pairs_per_s": b, "intercept_s": "", "r2": r2})
    for st in sorted({r["set"] for r in scan}):
        for t in SCAN_TOOLS:
            pts = main_series(scan, st, t)
            if len(pts) >= 3:
                a, b, r2 = linfit(list(pts), list(pts.values()))
                out.append({"fit": "scan_linear", "tool": t, "set": st, "measure": "wall_s", "points": len(pts),
                            "slope_or_pairs_per_s": 1 / b, "intercept_s": a, "r2": r2})
    return out


def write(path, rows, cols):
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(fmt(r[c], 4 if c in ("r2", "slope_or_pairs_per_s") else 2) if isinstance(r[c], float)
                              else str(r[c]) for c in cols) + "\n")


def svg(build, scan, path):
    import matplotlib
    matplotlib.use("svg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2,
                         "ytick.color": INK2, "axes.edgecolor": AXIS, "svg.fonttype": "none"})
    sets = sorted({r["set"] for r in scan})
    fig, axes = plt.subplots(1, 1 + len(sets), figsize=(4.2 * (1 + len(sets)), 3.4))
    axes = list(axes) if hasattr(axes, "__len__") else [axes]

    def style(ax, xl, yl, title):
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.grid(True, which="major", color=GRID, linewidth=0.6); ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_xlabel(xl); ax.set_ylabel(yl); ax.set_title(title, loc="left", color=INK, fontsize=10)

    def series(ax, pts, t, dashed=False, label=None):
        if not pts:
            return
        xs, ys = zip(*sorted(pts))
        ax.plot(xs, ys, color=COLOR[t], linewidth=2, linestyle="--" if dashed else "-", marker="o", markersize=4,
                markeredgecolor="white", markeredgewidth=1)
        ax.annotate(label or LABEL[t], (xs[-1], ys[-1]), xytext=(4, 0), textcoords="offset points", va="center",
                    color=INK2, fontsize=8)

    ax = axes[0]
    for t in TOOLS:
        series(ax, [(r["genome_gb"], r["wall_s"]) for r in build if r["tool"] == t and r["wall_s"]], t)
    style(ax, "genome size (Gb)", "build wall time (s)", "Index build")
    for ax, st in zip(axes[1:], sets):
        for t in SCAN_TOOLS:
            series(ax, list(main_series(scan, st, t).items()), t, dashed=t == "bycatch50",
                   label="bycatch --every 1" if t == "bycatch" else None)
        style(ax, "read pairs", "scan wall time (s)", f"Scan, {'16S amplicon' if st == '16s' else 'human RNA-seq'}")
    fig.tight_layout()
    fig.savefig(path)


def main(times, genomes, sizes, reads, out):
    bp = step_bp(genomes, sizes)
    sets = [l.split("\t")[0] for l in open(reads) if l.strip() and not l.startswith("#")]
    b, si, sc = build_table(times, bp), scanidx_table(times, bp), scan_table(times, sets)
    write(f"{out}/build_scaling.tsv", b, ["tool", "step", "genome_gb", "repeats", "wall_s", "cpu_s", "peak_rss_gb",
                                         "index_gb", "peak_disk_gb", "note"])
    write(f"{out}/scan_vs_index.tsv", si, ["tool", "step", "genome_gb", "repeats", "wall_s", "peak_rss_gb",
                                          "pairs_per_s", "note"])
    write(f"{out}/scan_scaling.tsv", sc, ["set", "tool", "pairs", "input", "threads", "repeats", "wall_s", "cpu_s",
                                         "peak_rss_gb", "peak_disk_gb", "startup_s", "pairs_per_s", "note"])
    write(f"{out}/fits.tsv", fits(b, sc), ["fit", "tool", "set", "measure", "points", "slope_or_pairs_per_s",
                                           "intercept_s", "r2"])
    svg(b, sc, f"{out}/scaling.svg")


TIME = """\tUser time (seconds): {u}\n\tSystem time (seconds): 1.0\n\tMaximum resident set size (kbytes): {k}
\tElapsed (wall clock) time (h:mm:ss or m:ss): {w}\n\tExit status: {e}\n"""


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    w = lambda n, s: open(os.path.join(d, n), "w").write(s)
    open(os.path.join(d, "g.tsv"), "w").write("name\tstep\n" + "".join(f"g{i}\tS{i}\n" for i in range(4)))
    open(os.path.join(d, "s.tsv"), "w").write("name\tseqs\tbp\n" + "".join(f"g{i}\t1\t{10**(9+i)}\n" for i in range(4)))
    open(os.path.join(d, "r.tsv"), "w").write("# c\nrnaseq\tX\t100000000\tw\n")
    for i, s in enumerate(["S0", "S1", "S2"]):  # build time 10 x cumulative Gb: log-log slope ~1
        for r in (1, 2, 3):
            gb = sum(10 ** j for j in range(i + 1))
            w(f"build_bycatch_{s}_r{r}.time", TIME.format(u=5, k=1048576, w=f"{10 * gb + r - 2}", e=0))
            w(f"build_bycatch_{s}_r{r}.size", str(int(0.35e9 * gb)))
    w("build_bycatch_S3.skipped", "projected disk 900 GB, free 200 GB")
    w("build_deacon_S0_r1.time", TIME.format(u=5, k=1048576, w="1:00", e=137))
    w("build_deacon_S0_r1.failed", "exit 137")
    for n in [10**7, 3 * 10**7, 10**8]:  # 1 s startup + 1e6 pairs/s
        src = "file"
        for r in (1, 2, 3):
            w(f"scan_bycatch_rnaseq_{n}_{src}_t16_r{r}.time", TIME.format(u=1, k=2 ** 21, w=f"{1 + n / 1e6}", e=0))
            w(f"scan_bycatch_rnaseq_{n}_{src}_t16_r{r}.frags", f"# total_fragments\t{n}")
    w("scan_bycatch_rnaseq_1000_file_t16_r1.time", TIME.format(u=1, k=1, w="1", e=0))
    w("scan_bycatch_rnaseq_1000000000_fifo_t16_r1.time", TIME.format(u=1, k=2 ** 21, w="16:41", e=0))
    w("scan_bycatch_rnaseq_1000000000_fifo_t16_r1.frags", "# total_fragments\t999")
    w("scan_kunpeng_rnaseq_1000000000_pairs_t16_r1.skipped", "projected disk 500 GB, free 100 GB")
    out = os.path.join(d, "out"); os.mkdir(out)
    main(d, os.path.join(d, "g.tsv"), os.path.join(d, "s.tsv"), os.path.join(d, "r.tsv"), out)
    rows = lambda f: [l.split("\t") for l in open(os.path.join(out, f)).read().splitlines()]
    b = rows("build_scaling.tsv")
    assert b[1][:5] == ["bycatch", "S0", "1.00", "3", "10.00"], b[1]
    assert b[4][-1] == "projected disk 900 GB, free 200 GB", b[4]
    assert b[5][-1] == "out of memory (56 GB cap, exit 137)", b[5]
    sc = {(r[1], r[2], r[3]): r for r in rows("scan_scaling.tsv")[1:]}
    assert sc[("bycatch", "10000000", "file")][11] == "1000000.00", sc[("bycatch", "10000000", "file")]
    assert sc[("bycatch", "1000000000", "fifo")][-1] == "read [999] pairs, expected 1000000000"
    assert sc[("kunpeng", "1000000000", "pairs")][-1].startswith("projected disk 500")
    f = {(r[1], r[2], r[3]): r for r in rows("fits.tsv")[1:]}
    assert abs(float(f[("bycatch", "", "wall_s")][5]) - 1) < 0.05, f[("bycatch", "", "wall_s")]
    lin = f[("bycatch", "rnaseq", "wall_s")]   # 4 points: 10M, 30M, 100M on the line, 1B at 1001 s
    assert abs(float(lin[5]) - 1e6) / 1e6 < 0.01 and abs(float(lin[6]) - 1) < 0.5, lin
    assert os.path.getsize(os.path.join(out, "scaling.svg")) > 1000
    print("selftest ok")


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main(*sys.argv[1:])
