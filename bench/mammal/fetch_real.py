#!/usr/bin/env python3
"""Stage 2d: stream real runs from ENA into pools (PROTOCOL.md "Pools", real reads).

Usage: fetch_real.py RUN NAME OUTDIR SLICES
       fetch_real.py --selftest
SLICES: comma-separated label:first:last (1-based pair numbers, inclusive), e.g.
  blank:1:2000000,mixhost:2000001:5000000,timing:5000001:25000000
The needed head of each mate file is first downloaded by HTTP ranges (resumed after drops), then
pairs are read in file order. Every read is cut to its first 150 cycles (shorter reads are kept as
they are). Read names become <NAME>_<n> (n counts from 0 within each slice); <slice>.provenance.gz maps
them to the ENA spot names. No read is filtered: the truth is provenance only. Writes
OUTDIR/<NAME>__<label>_R{1,2}.fq.gz; a slice is replaced only once it is complete.
"""
import gzip, os, subprocess, sys, time, urllib.request, zlib

L = 150
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields=fastq_ftp"


def urls(run):
    with urllib.request.urlopen(ENA.format(run), timeout=120) as r:
        f = r.read().decode().splitlines()[1].split("\t")[-1].split(";")
    u1 = [x for x in f if x.endswith("_1.fastq.gz")][0]
    u2 = [x for x in f if x.endswith("_2.fastq.gz")][0]
    return "https://" + u1, "https://" + u2


def download(url, path, nbytes, tries=20):
    """First nbytes of url into path, by HTTP ranges; resumes after drops (ENA cuts long streams)."""
    for t in range(tries):
        have = os.path.getsize(path) if os.path.exists(path) else 0
        if have >= nbytes:
            return
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-{nbytes - 1}"})
        try:
            with urllib.request.urlopen(req, timeout=120) as r, open(path, "ab") as f:
                if have and r.status != 206:
                    raise OSError(f"no range support: HTTP {r.status}")
                while chunk := r.read(1 << 20):
                    f.write(chunk)
        except (OSError, urllib.error.URLError) as e:
            if getattr(e, "code", None) == 403 and t >= 2:
                raise
            time.sleep(min(60, 5 * (t + 1)))
    if os.path.getsize(path) < nbytes:
        raise SystemExit(f"{url}: only {os.path.getsize(path)} of {nbytes} bytes after {tries} tries")


def reads(src):
    """(name, seq, qual) per read; a truncated gzip (a downloaded head) ends at its last whole read."""
    f = gzip.open(src, "rt") if src.endswith(".gz") else open(src)
    while True:
        try:
            h = f.readline()
            if not h:
                return
            s, _, q = f.readline().rstrip("\n"), f.readline(), f.readline().rstrip("\n")
        except (EOFError, zlib.error):
            return
        if not q or len(q) != len(s):
            return  # cut inside the last record
        yield h[1:].split()[0], s[:L], q[:L]


def heads(u1, u2, tmp, pairs):
    """Local heads of both mate files holding at least `pairs` pairs; returns their paths."""
    out = []
    for m, u in ((1, u1), (2, u2)):
        path = f"{tmp}_{m}.fastq.gz"
        probe = 4 << 20
        download(u, path, probe)
        n = sum(1 for _ in reads(path))
        need = int(probe / max(n, 1) * pairs * 1.15) + probe
        while True:
            download(u, path, need)
            got = sum(1 for _ in reads(path))
            if got >= pairs or os.path.getsize(path) < need:  # enough, or the whole file is smaller
                break
            need = int(need * 1.3)
        out.append(path)
    return out


def spot(name):  # SRR123.45/1 -> SRR123.45
    return name.removesuffix("/1").removesuffix("/2")


def fetch(src1, src2, name, outdir, slices):
    last = max(b for _, _, b in slices)
    open_, got = {}, {l: 0 for l, _, _ in slices}
    it = zip(reads(src1), reads(src2))
    for i, ((h1, s1, q1), (h2, s2, q2)) in enumerate(it, start=1):
        if i > last:
            break
        assert spot(h1) == spot(h2), f"mates out of order at pair {i}: {h1} {h2}"
        for label, a, b in slices:
            if a <= i <= b:
                if label not in open_:
                    pre = os.path.join(outdir, f"{name}__{label}")
                    g = [subprocess.Popen(["gzip", "-1"], stdin=subprocess.PIPE,
                                          stdout=open(f"{pre}_R{m}.fq.gz.part", "wb"), text=True) for m in (1, 2)]
                    pv = gzip.open(f"{pre}.provenance.gz.part", "wt")
                    open_[label] = (pre, g, pv)
                pre, g, pv = open_[label]
                n = i - a
                g[0].stdin.write(f"@{name}_{n}\n{s1}\n+\n{q1}\n")
                g[1].stdin.write(f"@{name}_{n}\n{s2}\n+\n{q2}\n")
                pv.write(f"{name}_{n}\t{spot(h1)}\n")
                got[label] += 1
    for pre, g, pv in open_.values():
        for x in g:
            x.stdin.close()
            assert x.wait() == 0
        pv.close()
    short = {l: got[l] for l, a, b in slices if got[l] < b - a + 1}
    if short:
        raise SystemExit(f"{name}: run ended early, slices short: {short}")
    for label, *_ in slices:
        pre = open_[label][0]
        for ext in ("_R1.fq.gz", "_R2.fq.gz", ".provenance.gz"):
            os.replace(pre + ext + ".part", pre + ext)
    return got


def parse(s):
    return [(l, int(a), int(b)) for l, a, b in (x.split(":") for x in s.split(","))]


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    for m in (1, 2):
        with gzip.open(f"{d}/in_{m}.fastq.gz", "wt") as f:
            for i in range(1, 31):
                f.write(f"@SRR1.{i}/{m} x\n{'A' * 250}\n+\n{'I' * 250}\n")
    fetch(f"{d}/in_1.fastq.gz", f"{d}/in_2.fastq.gz", "human__blank_X", d, parse("blank:1:10,mixhost:11:25"))
    r = gzip.open(f"{d}/human__blank_X__mixhost_R2.fq.gz", "rt").read().split("\n")
    assert r[0] == "@human__blank_X_0" and len(r[1]) == L and len(r) == 15 * 4 + 1, (r[0], len(r))
    p = gzip.open(f"{d}/human__blank_X__mixhost.provenance.gz", "rt").read().split("\n")
    assert p[0] == "human__blank_X_0\tSRR1.11", p[0]
    try:
        fetch(f"{d}/in_1.fastq.gz", f"{d}/in_2.fastq.gz", "y", d, parse("blank:1:40"))
        raise AssertionError("short run not caught")
    except SystemExit:
        assert not os.path.exists(f"{d}/y__blank_R1.fq.gz")
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    else:
        run, name, outdir, slices = sys.argv[1:5]
        sl = parse(slices)
        tmp = os.path.join(outdir, f".{name}.head")
        h1, h2 = heads(*urls(run), tmp, max(b for _, _, b in sl))
        print(fetch(h1, h2, name, outdir, sl))
        os.remove(h1); os.remove(h2)
