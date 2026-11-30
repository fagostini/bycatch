#!/bin/bash
# Stage 2: Tier 1. ART pools from the tier1 assemblies (never the indexed ones, phiX excepted), then
# mix.py -> tier1/data/public_R{1,2}.fastq.gz + truth.tsv.
# Usage: simulate_tier1.sh [L] [seed] [pairs] [out_dir] [in_frac,off_frac]
# Defaults build the committed set: 150 2 20000 $P/tier1/data 0.07,0.03.
# Low-level set: 150 2 200000 <dir> 0.0007,0.0003. Timing sets use other arguments.
source "$(dirname "$0")/common.sh"
L=${1:-150}; SEED=${2:-2}; N=${3:-20000}; OUT=${4:-$P/tier1/data}; FR=${5:-0.07,0.03}
POOLS=$WORK/pools/tier1_n$N; mkdir -p "$POOLS" "$OUT"
A=$WORK/genomes/tier1

job() {  # org need: ART pool of >= need pairs (x1.2 host, x3 others: small contigs round to 0 reads)
  local org=$1 need=$2 out=$POOLS/${1}_L${L}_s${SEED}
  [ -s "$out.done" ] && return 0
  local G over=3; G=$(grep -v '>' "$A/$org.fa" | tr -d '\n' | wc -c)
  [ "$org" = yeast ] && over=1.2
  local f; f=$(python3 -c "print(f'{max($need*$over*2*$L/$G, 1e-6):.8f}')")
  art_illumina -ss HS25 -i "$A/$org.fa" -p -l "$L" -f "$f" -m 250 -s 80 -rs $((SEED*100000 + L*100 + ${#org})) \
    -na -q -o "${out}_" > "$out.log" 2>&1
  local got=$(( $(wc -l < "${out}_1.fq") / 4 ))
  [ "$got" -ge "$need" ] || { log "$org: $got pairs < $need"; exit 1; }
  echo "$org L$L s$SEED pairs=$got need=$need" > "$out.done"
}

# pairs needed per organism = what mix.py draws (90 % host, 7 % in panel, 3 % off panel, split evenly)
python3 - "$G" "$N" "$FR" <<'E' > "$POOLS/need_L${L}_s${SEED}_n$N.tsv"
import csv, sys
rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["tier1"] != "-"]
n = int(sys.argv[2])
fin, foff = map(float, sys.argv[3].split(","))
inp = [r["name"] for r in rows if r["role"] in ("in_panel", "footnote")]
off = [r["name"] for r in rows if r["role"] == "off_panel"]
for r in rows:
    k = {"host": n, "off_panel": -(-round(n * foff) // len(off))}.get(r["role"], -(-round(n * fin) // len(inp)))
    print(f"{r['name']}\t{k}")
E
while IFS=$'\t' read -r org need; do job "$org" "$need"; done < "$POOLS/need_L${L}_s${SEED}_n$N.tsv"

python3 "$F/mix.py" "$L" "$SEED" public "$OUT/public" --pools "$POOLS" --panel "$G" --tier 1 --mix "$N,$FR"
mv "$OUT/public_R1.fq.gz" "$OUT/public_R1.fastq.gz"; mv "$OUT/public_R2.fq.gz" "$OUT/public_R2.fastq.gz"
mv "$OUT/public.truth" "$OUT/truth.tsv"
( cd "$OUT" && sha256sum public_R1.fastq.gz public_R2.fastq.gz truth.tsv > SHA256SUMS )
log "tier1 L$L s$SEED: $(cat "$OUT/SHA256SUMS" | wc -l) files in $OUT"
