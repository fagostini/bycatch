#!/usr/bin/env python3
"""Stage 3: one row per index build from $WORK/times (PROTOCOL.md "Resources") -> build_resources.tsv.

Usage: build_summary.py TIMES_DIR > build_resources.tsv
Columns: host, build, wall_s, cpu_s, max_rss_gb, index_gb, peak_disk_gb.
The FastQ Screen panel is the sum of its 46 per-genome bowtie2 builds (wall and CPU summed, RSS max).
index_gb: final index files; peak_disk_gb: largest size of the build's own files while building, polled every
10 s. Left blank for Bracken (shares the Kraken2 folder) and bowtie2 (host and panel share one folder).
bt2host index_gb is the whole FastQ Screen index: host and panel bowtie2 files together.
"""
import glob, os, re, sys


SHARED = {"bracken150", "bracken50", "bt2host", "bt2panel"}  # polled folder holds other indexes too


def secs(t):
    s = 0.0
    for p in t.split(":"):
        s = s * 60 + float(p)
    return s


def read(path):
    f = open(path).read()
    g = lambda k: re.search(re.escape(k) + r": (.*)", f).group(1)
    base = path[:-5]
    num = lambda ext: int(open(base + ext).read()) if os.path.exists(base + ext) else None
    return dict(wall=secs(g("Elapsed (wall clock) time (h:mm:ss or m:ss)")),
                cpu=float(g("User time (seconds)")) + float(g("System time (seconds)")),
                rss=int(g("Maximum resident set size (kbytes)")), size=num(".size"), peak=num(".peakdisk"))


def rows(d):
    out = {}
    for p in sorted(glob.glob(f"{d}/build_*.time")):
        name = os.path.basename(p)[6:-5]
        tool, host = name.rsplit("_", 1)
        if tool.startswith("bt2_"):
            tool = "bt2panel"
        r = read(p)
        if tool in out.get(host, {}):  # sum the per-genome bowtie2 builds
            a = out[host][tool]
            a.update(wall=a["wall"] + r["wall"], cpu=a["cpu"] + r["cpu"], rss=max(a["rss"], r["rss"]),
                     peak=max(a["peak"] or 0, r["peak"] or 0))
        else:
            out.setdefault(host, {})[tool] = r
    for host in sorted(out):
        fqs = f"{d}/build_fastqscreen_{host}.size"
        if os.path.exists(fqs) and "bt2host" in out[host]:
            out[host]["bt2host"]["size"] = int(open(fqs).read())  # host + panel bowtie2 files together
        for tool, r in sorted(out[host].items()):
            gb = lambda b: "" if b is None else f"{b / 1e9:.2f}"
            if tool in SHARED:
                r["peak"] = None
            yield [host, tool, f"{r['wall']:.0f}", f"{r['cpu']:.0f}", f"{r['rss'] / 1048576:.1f}", gb(r["size"]), gb(r["peak"])]


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    t = "\tUser time (seconds): {u}\n\tSystem time (seconds): 1.0\n\tMaximum resident set size (kbytes): {r}\n" \
        "\tElapsed (wall clock) time (h:mm:ss or m:ss): {e}\n"
    for n, u, r, e in (("build_x_human", 9, 1048576, "1:02:03"), ("build_bt2_a_human", 1, 10, "0:10"),
                       ("build_bt2_b_human", 2, 20, "0:20")):
        open(f"{d}/{n}.time", "w").write(t.format(u=u, r=r, e=e))
        open(f"{d}/{n}.peakdisk", "w").write("2000000000")
    open(f"{d}/build_x_human.size", "w").write("1500000000")
    got = list(rows(d))
    assert got == [["human", "bt2panel", "30", "5", "0.0", "", ""],
                   ["human", "x", "3723", "10", "1.0", "1.50", "2.00"]], got
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    else:
        print("host\tbuild\twall_s\tcpu_s\tmax_rss_gb\tindex_gb\tpeak_disk_gb")
        for r in rows(sys.argv[1]):
            print("\t".join(r))
