#!/usr/bin/env python3
"""Summarise run_timing.sh outputs (stage 6). Usage: summarize_timing.py TIMES_DIR > timing.tsv

Per host x tool x input x threads: median wall, CPU (user+sys) and peak RSS over the repeats. Startup is the
median wall on t1k (1,000 pairs) at 16 threads; throughput = pairs / (wall - startup).
A failed run (.failed marker) is reported with its exit status: 124 = the 3600 s timeout (sylph), others as is.
"""
import glob, os, re, statistics, sys

PAIRS = {"t1k": 1_000, "full": 20_000_000, "t2m": 2_000_000}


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
            "rss_gb": int(get("Maximum resident set size \\(kbytes\\)")) / 1024 ** 2,
            "exit": int(re.search(r"Exit status: (\d+)", txt).group(1))}


def summarise(d):
    runs = {}
    for f in sorted(glob.glob(f"{d}/run_*.time")):
        host, tool, s, t, _ = re.match(r"run_(human|mouse)_(\w+?)_(t1k|full|t2m)_t(\d+)_r(\d+)\.time$",
                                       os.path.basename(f)).groups()
        r = parse(f)
        r["ok"] = not os.path.exists(f[:-5] + ".failed")
        runs.setdefault((host, tool, s, int(t)), []).append(r)
    startup = {(h, tool): statistics.median(r["wall"] for r in v if r["ok"])
               for (h, tool, s, t), v in runs.items() if s == "t1k" and t == 16 and any(r["ok"] for r in v)}
    out = ["host\ttool\tinput\tthreads\tpairs\trepeats\tfailed\twall_s\twall_min_s\twall_max_s\tcpu_s\t"
           "peak_rss_gb\tstartup_s\tpairs_per_s\tnote"]
    order = {"t1k": 0, "full": 1, "t2m": 2}
    for (h, tool, s, t), v in sorted(runs.items(), key=lambda x: (x[0][0], x[0][1], order[x[0][2]], -x[0][3])):
        ok, bad = [r for r in v if r["ok"]], [r for r in v if not r["ok"]]
        note = ";".join(sorted({"timeout 3600 s" if r["exit"] == 124 else f"exit {r['exit']}" for r in bad}))
        if not ok:
            out.append(f"{h}\t{tool}\t{s}\t{t}\t{PAIRS[s]}\t{len(v)}\t{len(bad)}\t\t\t\t\t\t\t\t{note}")
            continue
        w = [r["wall"] for r in ok]
        med, st = statistics.median(w), startup.get((h, tool), 0.0)
        tput = f"{PAIRS[s] / (med - st):.0f}" if s != "t1k" and med > st else ""
        out.append(f"{h}\t{tool}\t{s}\t{t}\t{PAIRS[s]}\t{len(v)}\t{len(bad)}\t{med:.2f}\t{min(w):.2f}\t{max(w):.2f}\t"
                   f"{statistics.median(r['cpu'] for r in ok):.1f}\t{max(r['rss_gb'] for r in ok):.2f}\t{st:.2f}\t{tput}\t{note}")
    return out


if __name__ == "__main__":
    print("\n".join(summarise(sys.argv[1])))
