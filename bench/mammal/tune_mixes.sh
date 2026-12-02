#!/bin/bash
# Stage 4c: seed-1 real-format mixes for the sample-level tools' tuning (PROTOCOL.md "Tuning").
# Built like the real mixes (mix_real.py): 1,000,000 pairs, f = 1e-3, 3 replicates, contaminant = the
# 3 real-mix species of the host, but from seed-1 pools: host = <host>__blank_s1 (2.5 M pairs; replicate
# start pairs 0, 1 M, 1.5 M, so replicate 3 shares 0.5 M host pairs with replicate 2), contaminant = the
# species' seed-1 strain pool (10,000 pairs, cut from contam_s1). Sets tune_<host>_r<r>_0.001, both lengths.
# Usage: tune_mixes.sh HOST
source "$(dirname "$0")/common.sh"
H=${1:?usage: tune_mixes.sh human|mouse}; S=$WORK/sets; T=$WORK/tmp_tune_$H; mkdir -p "$T"
sp=($(grep "$H mix species:" "$WORK"/logs/*.log | head -1 | sed 's/.*mix species: //'))
[ ${#sp[@]} -eq 3 ] || { log "ERROR: no mix species for $H"; exit 1; }
starts=(0 1000000 1500000)
for r in 1 2 3; do
  set=tune_${H}_r${r}_0.001; stage "set_$set" && continue
  p=$T/${sp[$((r-1))]}__strain
  for m in 1 2; do seqkit grep -r -n -p "^${sp[$((r-1))]}__strain_" "$S/L150/contam_s1_R$m.fq.gz" -o "${p}_R$m.fq.gz"; done
  [ "$(seqkit stats -T "${p}_R1.fq.gz" | awk 'NR==2{print $4}')" -eq 10000 ] || { log "ERROR: $p not 10,000 pairs"; exit 1; }
  python3 "$P/mix_real.py" "$S/L150/${H}__blank_s1" $r "$p" 0.001 "$S/L150/$set" ${starts[$((r-1))]}
  for m in 1 2; do seqkit subseq -r 1:50 "$S/L150/${set}_R$m.fq.gz" -o "$S/L50/${set}_R$m.fq.gz"; done
  cp "$S/L150/$set.truth" "$S/L50/$set.truth"
  rm -f "${p}"_R?.fq.gz; done_stage "set_$set"
done
rmdir "$T"
