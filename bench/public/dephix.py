#!/usr/bin/env python3
"""Drop phiX spike-in contigs from a truth assembly (PROTOCOL.md Addendum B, deviation found after the
first run): a contig goes when more than half of its 31-mers (either strand) are phiX 31-mers.
Usage: dephix.py assembly.fa phix.fa [--dry-run]   -> rewrites assembly.fa; prints dropped contigs.
Exit status 0; prints "dropped N" last."""
import sys

K = 31
COMP = str.maketrans("ACGTN", "TGCAN")


def fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].strip(), []
        else:
            seq.append(line.strip().upper())
    if name:
        yield name, "".join(seq)


def kmers(s):
    return {s[i:i + K] for i in range(len(s) - K + 1)}


phix = set()
for _, s in fasta(sys.argv[2]):
    phix |= kmers(s) | kmers(s.translate(COMP)[::-1])
keep, dropped = [], []
for name, s in fasta(sys.argv[1]):
    km = kmers(s)
    frac = len(km & phix) / len(km) if km else 0.0
    (dropped if frac > 0.5 else keep).append((name, s, frac))
for name, s, frac in dropped:
    print(f"phiX contig: {name} {len(s)} bp, {frac:.2f} of 31-mers phiX")
if dropped and "--dry-run" not in sys.argv:
    with open(sys.argv[1], "w") as f:
        f.writelines(f">{n}\n{s}\n" for n, s, _ in keep)
print(f"dropped {len(dropped)}")
