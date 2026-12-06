#!/usr/bin/env python3
"""Stage 7a: BLAST check of real pools (PROTOCOL.md "BLAST check").

Usage: blast_check.py pick  HOST DIR     candidates -> DIR/candidates.tsv, DIR/query.fa (R1, 2x150 sets)
       blast_check.py score HOST DIR     DIR/blast.tsv -> DIR/blast_summary.tsv, DIR/blast_adjusted.tsv
       blast_check.py --selftest
Per-read calls: $WORK/out/L150/<host>/<set>/<tool>_<default>/reads.tsv.gz (read_id, call), each tool at
its default. Categories (pre-registered unless marked):
  disputed_isolate  real isolate pairs (contam_s2) that every tool naming an organism names as one organism
                    other than the label; generic calls (unassigned, bacterial, contaminant, both) name none
  disputed_blank    the same for real-blank pairs (label: the host)
  blank_calls       per tool, pairs it calls bacterial on the real blanks (3 blanks pooled), up to 50
  posthoc_unassigned  post hoc (added 2026-12-05, after the human scores were seen): 10 pairs per real
                    isolate pool in which most pairs are unassigned by every tool, picked from those pairs
At most 50 pairs per category (per tool for blank_calls) and host, picked at random with seed 7; 600 in all
over both hosts, so 300 per host (the posthoc category is trimmed first, then the largest).
Score: the top BLAST hit (first line of -outfmt 6) gives the kingdom from its taxid lineage in the local NCBI
taxdump (remote BLAST returns no sskingdoms without taxdb): host (the host's taxid in the lineage), bacterium
(taxid 2 in the lineage), other, or no_hit (no hit, or a taxid missing from the dump).
Post hoc (2026-12-06): core_nt holds no human or mouse reference genome, so host reads often get no hit. No-hit
reads are aligned to the host's bowtie2 index (blast_check.sh, end-to-end defaults); those that align count as
no_hit_host (listed in DIR/nohit_host.txt), reported in their own column. BLAST-adjusted real-blank rate = raw rate x (share of that tool's
checked calls whose top hit is a bacterium).
"""
import collections, glob, gzip, os, random, subprocess, sys

WORK = os.environ.get("WORK", "/var/tmp/bench_mammal")
P = os.path.dirname(os.path.abspath(__file__))
DEFAULTS = ["bycatch_default", "kraken2_c0", "kunpeng_c0", "deacon_a2", "bbsplit_m0.76", "fqscreen_default"]
GENERIC = {"unassigned", "bacterial", "contaminant", "both", "discordant"}
TAXID = {"human": "9606", "mouse": "10090"}
CAP, HOST_CAP, SEED = 50, 300, 7


def calls(path):
    with gzip.open(path, "rt") as f:
        for l in f:
            r, c = l.rstrip("\n").split("\t")
            yield r, c


def label(read, host):
    o = read.rsplit("_", 1)[0]
    return host if "__blank" in o else o.split("__")[0]


def disputed(per_tool, host):
    """per_tool: {tool: {read: call}} -> {read: organism} for reads every naming tool names as one non-label organism."""
    named = collections.defaultdict(set)
    for d in per_tool.values():
        for r, c in d.items():
            if c not in GENERIC:
                named[r].add(c)
    return {r: next(iter(s)) for r, s in named.items() if len(s) == 1 and next(iter(s)) != label(r, host)}


def pick(host, out):
    bac = {l.strip() for l in open(f"{WORK}/idx/{host}/bacteria.txt") if l.strip()}
    blanks = [l.split("\t")[1] for l in open(f"{P}/blanks.tsv") if l.startswith(host + "\t")]
    rng = random.Random(SEED)
    sets = {"contam_s2": "disputed_isolate", **{f"{host}__blank_{b}": "disputed_blank" for b in blanks}}
    cand = []  # (category, tool, set, read, label, called)
    for s, cat in sets.items():
        per_tool = {t: dict(calls(f"{WORK}/out/L150/{host}/{s}/{t}/reads.tsv.gz")) for t in DEFAULTS}
        d = disputed(per_tool, host)
        for r in sorted(d):
            cand.append((cat, "all", s, r, label(r, host), d[r]))
        if cat == "disputed_blank":
            for t, dd in per_tool.items():
                for r, c in sorted(dd.items()):
                    if c in bac or c in ("bacterial", "contaminant"):
                        cand.append(("blank_calls", t, s, r, host, c))
        else:  # post hoc: pools mostly unassigned by every tool
            pools = collections.defaultdict(list)
            for r in per_tool[DEFAULTS[0]]:
                if all(dd.get(r, "unassigned") in GENERIC for dd in per_tool.values()):
                    pools[r.rsplit("_", 1)[0]].append(r)
            for o, rs in sorted(pools.items()):
                if len(rs) > 10_000:  # more than half of a 20,000-pair pool
                    for r in rng.sample(sorted(rs), 10):
                        cand.append(("posthoc_unassigned", "all", s, r, label(r, host), "unassigned"))
    groups = collections.defaultdict(list)
    for c in cand:
        groups[(c[0], c[1])].append(c)
    keep = {k: (rng.sample(v, CAP) if len(v) > CAP and k[0] != "posthoc_unassigned" else v) for k, v in sorted(groups.items())}
    while sum(len(v) for v in keep.values()) > HOST_CAP:
        k = max(keep, key=lambda k: (k[0] == "posthoc_unassigned", len(keep[k])))
        keep[k] = keep[k][:-1]
    os.makedirs(out, exist_ok=True)
    rows = sorted(c for v in keep.values() for c in v)
    with open(f"{out}/candidates.tsv", "w") as f:
        f.write("category\ttool\tset\tread\tlabel\tcalled\n")
        f.writelines("\t".join(c) + "\n" for c in rows)
    want = collections.defaultdict(set)
    for c in rows:
        want[c[2]].add(c[3])
    with open(f"{out}/query.fa", "w") as fa:
        for s, ids in sorted(want.items()):
            seqs = subprocess.run(["seqkit", "grep", "-f", "/dev/stdin", f"{WORK}/sets/L150/{s}_R1.fq.gz"],
                                  input="\n".join(sorted(ids)), capture_output=True, text=True, check=True).stdout.split("\n")
            n = 0
            for i in range(0, len(seqs) - 3, 4):
                fa.write(f">{seqs[i][1:].split()[0]}\n{seqs[i + 1]}\n"); n += 1
            assert n == len(ids), f"{s}: {n} of {len(ids)} reads found"
    print(f"{host}: {len(rows)} candidate rows, {sum(len(v) for v in want.values())} reads")


def parents(path=f"{WORK}/refs/taxdump/nodes.dmp"):
    with open(path) as f:
        return dict(l.split("\t|\t", 2)[:2] for l in f)


def kingdom(line, host, par):
    t = line.rstrip("\n").split("\t")[6].split(";")[0]
    if t not in par:
        return "no_hit"
    lin = {t}
    while par[t] != t:
        t = par[t]; lin.add(t)
    return "host" if TAXID[host] in lin else "bacterium" if "2" in lin else "other"


def score(host, out):
    top, par = {}, parents()
    for l in open(f"{out}/blast.tsv"):
        q = l.split("\t", 1)[0]
        if q not in top:
            top[q] = kingdom(l, host, par)
    nh = set(open(f"{out}/nohit_host.txt").read().split()) if os.path.exists(f"{out}/nohit_host.txt") else set()
    for r in nh - set(top):
        top[r] = "no_hit_host"
    rows = [l.rstrip("\n").split("\t") for l in open(f"{out}/candidates.tsv")][1:]
    summ = collections.defaultdict(collections.Counter)
    for cat, tool, s, r, lab, called in rows:
        summ[(cat, tool)][top.get(r, "no_hit")] += 1
    with open(f"{out}/blast_summary.tsv", "w") as f:
        f.write("category\ttool\tchecked\thost\tbacterium\tother\tno_hit_host\tno_hit\n")
        for (cat, tool), c in sorted(summ.items()):
            f.write(f"{cat}\t{tool}\t{sum(c.values())}\t{c['host']}\t{c['bacterium']}\t{c['other']}\t{c['no_hit_host']}\t{c['no_hit']}\n")
    bac = {l.strip() for l in open(f"{WORK}/idx/{host}/bacteria.txt") if l.strip()}
    blanks = [l.split("\t")[1] for l in open(f"{P}/blanks.tsv") if l.startswith(host + "\t")]
    with open(f"{out}/blast_adjusted.tsv", "w") as f:
        f.write("tool\tpairs\tbacterial_calls\tper_million\tchecked\tblast_bacterium\tadjusted_per_million\n")
        for t in DEFAULTS:
            n = k = 0
            for b in blanks:
                for r, c in calls(f"{WORK}/out/L150/{host}/{host}__blank_{b}/{t}/reads.tsv.gz"):
                    n += 1; k += c in bac or c in ("bacterial", "contaminant")
            c = summ.get(("blank_calls", t), collections.Counter())
            ch = sum(c.values())
            adj = "" if ch == 0 else f"{k / n * 1e6 * c['bacterium'] / ch:.4g}"
            f.write(f"{t}\t{n}\t{k}\t{k / n * 1e6:.4g}\t{ch}\t{c['bacterium']}\t{adj if k else 0}\n")


def selftest():
    pt = {"a": {"x__real_1": "y", "x__real_2": "x", "x__real_3": "unassigned", "h__blank_B_1": "ebv"},
          "b": {"x__real_1": "y", "x__real_2": "y", "x__real_3": "z", "h__blank_B_1": "unassigned"}}
    assert disputed(pt, "human") == {"x__real_1": "y", "x__real_3": "z", "h__blank_B_1": "ebv"}
    assert label("human__blank_HG002_5", "human") == "human" and label("cacnes__real_9", "human") == "cacnes"
    par = {"1": "1", "2": "1", "562": "2", "2759": "1", "9606": "2759", "741158": "9606", "9598": "2759"}
    k = lambda t: kingdom(f"q\ts\t99\t150\t0\t270\t{t}\tN/A\tN/A\n", "human", par)
    assert k("9606") == k("741158") == "host" and k("562;1") == "bacterium" and k("9598") == "other" and k("99") == "no_hit"
    print("selftest ok")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "--selftest":
        selftest()
    else:
        {"pick": pick, "score": score}[a[0]](a[1], a[2])
