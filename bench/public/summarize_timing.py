#!/usr/bin/env python3
"""Summarise run_timing.sh outputs. Usage: summarize_timing.py TIMES_DIR > timing.tsv

Per tool x set x threads: median wall, CPU (user+sys) and peak RSS over the repeats. Startup is the
median wall on timing_small (1,000 pairs) at 16 threads; throughput = pairs / (wall - startup).
A run with a .failed marker is reported as failed, with the last line of its exit status.
"""
import glob, os, re, statistics, sys

PAIRS = {"timing_small": 1_000, "timing_L150": 10_000_000, "timing_L50": 10_000_000,
         "timing_real": 33_902_812}


def secs(t):
    s = 0.0
    for p in t.split(":"):
        s = s * 60 + float(p)
    return s


def parse(f):
    txt = open(f).read()
    get = lambda k: re.search(rf"{k}: (.+)", txt).group(1).strip()
    return {"wall": secs(get(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\)")),
            "cpu": float(get("User time \\(seconds\\)")) + float(get("System time \\(seconds\\)")),
            "rss_gb": int(get("Maximum resident set size \\(kbytes\\)")) / 1024 ** 2}


D = sys.argv[1]
runs = {}
for f in sorted(glob.glob(f"{D}/run_*.time")):
    m = re.match(r"run_(\w+?)_(timing_\w+)_t(\d+)_r(\d+)\.time$", os.path.basename(f))
    tool, s, t, _ = m.groups()
    key = (tool, s, int(t))
    if os.path.exists(f[:-5] + ".failed"):
        runs.setdefault(key, []).append(None)
    else:
        runs.setdefault(key, []).append(parse(f))

startup = {tool: statistics.median(r["wall"] for r in v if r) for (tool, s, t), v in runs.items()
           if s == "timing_small" and t == 16 and any(v)}
print("tool\tset\tthreads\tpairs\trepeats\twall_s\twall_min_s\twall_max_s\tcpu_s\tpeak_rss_gb\tstartup_s\tpairs_per_s")
for (tool, s, t), v in sorted(runs.items(), key=lambda x: (x[0][1], x[0][0], -x[0][2])):
    ok = [r for r in v if r]
    if not ok:
        print(f"{tool}\t{s}\t{t}\t{PAIRS[s]}\t0\tfailed\t\t\t\t\t\t")
        continue
    w = [r["wall"] for r in ok]
    med = statistics.median(w)
    st = startup.get(tool, 0.0)
    tput = PAIRS[s] / (med - st) if s != "timing_small" and med > st else float("nan")
    print(f"{tool}\t{s}\t{t}\t{PAIRS[s]}\t{len(ok)}\t{med:.2f}\t{min(w):.2f}\t{max(w):.2f}\t"
          f"{statistics.median(r['cpu'] for r in ok):.1f}\t{max(r['rss_gb'] for r in ok):.2f}\t{st:.2f}\t{tput:.0f}")
