#!/bin/bash
# Stage 1: fill the strain rung (PROTOCOL.md "Strain rule"). Needs skani and datasets on PATH.
# For each in-panel species: skani ANI of every strain_candidates.tsv row to the index; keep
# 95 <= ANI < 99.9; pick the median (even count: lower middle; ANI ties: lower accession).
# Writes strains.tsv (name, accession, ani) and strains_ani.tsv (every candidate). Reruns from scratch (about 30 min).
set -euo pipefail
cd "$(dirname "$0")"
WORK=${WORK:-/var/tmp/bench_mammal}
G=$WORK/genomes/strain_pick; mkdir -p "$G"
fetch() {  # accession -> $G/<acc>.fna
  [ -s "$G/$1.fna" ] && return
  datasets download genome accession "$1" --include genome --filename "$G/$1.zip" >/dev/null
  unzip -p "$G/$1.zip" '*/*.fna' > "$G/$1.fna.tmp" && mv "$G/$1.fna.tmp" "$G/$1.fna"; rm -f "$G/$1.zip"
}
: > strains_ani.tsv.tmp
awk -F'\t' '!/^#/ && $3=="in_panel"{print $1"\t"$7}' genomes.tsv | while IFS=$'\t' read -r name idx; do
  fetch "$idx"
  for acc in $(awk -F'\t' -v n="$name" '$1==n{print $2}' strain_candidates.tsv); do
    fetch "$acc"
    ani=$(skani dist -q "$G/$acc.fna" -r "$G/$idx.fna" 2>/dev/null | awk -F'\t' 'NR==2{print $3}')
    echo -e "$name\t$acc\t${ani:-NA}" >> strains_ani.tsv.tmp
    rm -f "$G/$acc.fna"   # candidates are not needed after their ANI (the pick is re-downloaded in stage 2)
  done
  rm -f "$G/$idx.fna"
done
mv strains_ani.tsv.tmp strains_ani.tsv
python3 - <<'EOF'
import collections
c = collections.defaultdict(list)
for l in open("strains_ani.tsv"):
    n, a, ani = l.rstrip("\n").split("\t")
    if ani != "NA" and 95 <= float(ani) < 99.9:
        c[n].append((float(ani), a))
with open("strains.tsv", "w") as f:
    f.write("name\taccession\tani\n")
    for n, v in c.items():
        v.sort()                       # ANI ascending, accession breaks ties
        ani, acc = v[(len(v) - 1) // 2]  # median; even count -> lower middle
        f.write(f"{n}\t{acc}\t{ani}\n")
EOF
echo "strain rung: $(($(wc -l < strains.tsv) - 1)) species"
