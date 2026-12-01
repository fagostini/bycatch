#!/bin/bash
# Stage 2a/2b/2c: simulated pools (PROTOCOL.md "Pools"). Usage: simulate.sh human | mouse | bacteria
#   human, mouse: host blank, 5,000,000 pairs (seed 2) and 2,500,000 (seed 1), from genomes/sim/<host>.fa
#   bacteria:     every rung source (strain, congener, genus), 20,000 pairs (seed 2) and 10,000 (seed 1)
# InSilicoSeq --model novaseq; reads per FASTA record proportional to its length (--readcount_file),
# then sim_post.py (cut to 150, fair damage, names <source>_<n>). Output: $WORK/pools/<pool>_s<seed>_R{1,2}.fq.gz
# Resumable: one marker per pool and seed. Raw InSilicoSeq output is deleted once post-processed.
source "$(dirname "$0")/common.sh"
ISS=$WORK/env_sim/bin/iss
O=$WORK/pools; T=$WORK/tmp/sim; mkdir -p "$O" "$T"

sim() {  # pool fasta pairs seed
  local pool=$1 fa=$2 pairs=$3 seed=$4 out=$O/$1_s$4
  stage "sim_${pool}_s$seed" && return 0
  log "simulate $pool seed $seed: $pairs pairs from ${fa#$WORK/}"
  # reads per record: proportional to length, as pairs x 2 (InSilicoSeq counts reads), largest remainder
  seqkit fx2tab -n -i -l "$fa" | python3 -c '
import sys
pairs = int(sys.argv[1]); rec = [l.split("\t") for l in sys.stdin.read().splitlines()]
rec = [(r[0], int(r[-1])) for r in rec]; tot = sum(l for _, l in rec)
raw = [(n, pairs * l / tot) for n, l in rec]; k = {n: int(x) for n, x in raw}
for n, _ in sorted(raw, key=lambda r: r[1] - int(r[1]), reverse=True)[: pairs - sum(k.values())]: k[n] += 1
for n, v in k.items():
    if v: print(f"{n}\t{2 * v}")' "$pairs" > "$T/$pool.rc"
  "$ISS" generate --genomes "$fa" --readcount_file "$T/$pool.rc" --model novaseq --cpus 16 --seed "$seed" \
    --output "$T/${pool}_s$seed" > "$WORK/logs/iss_${pool}_s$seed.log" 2>&1
  n=$(python3 "$P/sim_post.py" "$T/${pool}_s${seed}_R1.fastq" "$T/${pool}_s${seed}_R2.fastq" "$pool" "$seed" "$out")
  rm -f "$T/${pool}_s$seed"_* "$T/$pool.rc"
  log "$pool seed $seed: $n pairs"
  # InSilicoSeq skips records shorter than a fragment, so a pool may fall a little short; >= 99 % required
  [ "$n" -ge $((pairs * 99 / 100)) ] || { log "ERROR: $pool seed $seed has $n of $pairs pairs"; exit 1; }
  done_stage "sim_${pool}_s$seed"
}

case ${1:?usage: simulate.sh human|mouse|bacteria} in
  human|mouse)
    sim "${1}__blank" "$WORK/genomes/sim/$1.fa" 5000000 2
    sim "${1}__blank" "$WORK/genomes/sim/$1.fa" 2500000 1
    stage "2${1:0:1}" || { [ "$1" = human ] && done_stage 2a || done_stage 2b; } ;;
  bacteria)
    for seed in 2 1; do
      pairs=$([ $seed = 2 ] && echo 20000 || echo 10000)
      while IFS=$'\t' read -r name; do sim "${name}__strain" "$WORK/genomes/strain/$name.fa" $pairs $seed; done \
        < <(tail -n +2 "$P/strains.tsv" | cut -f1)
      while IFS=$'\t' read -r name role cat; do sim "${name}__$cat" "$WORK/genomes/sim/$name.fa" $pairs $seed; done \
        < <(awk -F'\t' '!/^#/ && $3=="off_panel"{print $1"\t"$3"\t"$4}' "$G")
    done
    done_stage 2c ;;
esac
