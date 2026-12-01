#!/bin/bash
# Stage 1: fill the strain rung (PROTOCOL.md "Strain rule"). Needs skani and datasets on PATH.
# For each in-panel species: skani ANI of every strain_candidates.tsv row to the index; keep
# 95 <= ANI < 99.9; pick the median (even count: lower middle; ANI ties: lower accession).
# Writes strains.tsv (name, accession, ani) and strains_ani.tsv (every candidate). Resumable: candidates
# already in strains_ani.tsv.tmp are skipped. A download that fails or hangs (5 min) gives ANI NA,
# which the rule excludes (e.g. assemblies NCBI no longer serves).
set -euo pipefail
cd "$(dirname "$0")"
WORK=${WORK:-/var/tmp/bench_mammal}
G=$WORK/genomes/strain_pick; mkdir -p "$G"
fetch() {  # accession -> $G/<acc>.fna; returns non-zero on failure
  [ -s "$G/$1.fna" ] && return 0
  timeout 300 datasets download genome accession "$1" --include genome --filename "$G/$1.zip" >/dev/null 2>&1 &&
    unzip -p "$G/$1.zip" '*/*.fna' > "$G/$1.fna.tmp" && [ -s "$G/$1.fna.tmp" ] && mv "$G/$1.fna.tmp" "$G/$1.fna"
  local rc=$?; rm -f "$G/$1.zip" "$G/$1.fna.tmp"; return $rc
}
touch strains_ani.tsv.tmp
awk -F'\t' '!/^#/ && $3=="in_panel"{print $1"\t"$7}' genomes.tsv | while IFS=$'\t' read -r name idx; do
  todo=$(awk -F'\t' -v n="$name" 'NR==FNR{if($1==n) d[$2]; next} $1==n && !($2 in d){print $2}' \
    strains_ani.tsv.tmp strain_candidates.tsv)
  [ -z "$todo" ] && continue
  fetch "$idx"
  for acc in $todo; do
    ani=NA
    fetch "$acc" && ani=$(skani dist -q "$G/$acc.fna" -r "$G/$idx.fna" 2>/dev/null | awk -F'\t' 'NR==2{print $3}')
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
