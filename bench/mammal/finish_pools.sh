#!/bin/bash
# Stage 2e (PROTOCOL.md "Pools", "LoD, arm (b)"): benchmark input sets, both lengths, truth tables, SHA256.
#   $WORK/sets/L{150,50}/
#     <host>__blank_s{1,2}         simulated host blank
#     <host>__blank_<id>           real host blanks (pairs 1-2 M)
#     contam_s2, contam_s1         all rung pools of that seed (+ real isolate pools in s2), concatenated
#     mix_<host>_r{1,2,3}_<level>  real mixes, 1 M pairs (levels 0, 1e-05, 0.0001, 0.001)
#   each as _R1.fq.gz, _R2.fq.gz, .truth (organism, pairs, class)
# 2x50 = the first 50 cycles of every read. Timing slices stay in pools/real (stage 6).
# The single-source pools are deleted once concatenated. Resumable per set.
source "$(dirname "$0")/common.sh"
S=$WORK/sets; mkdir -p "$S"/L150 "$S"/L50
R=$WORK/pools/real

truth() {  # R1.fq.gz -> truth on stdout (class from the name: host / in_panel / off_panel)
  zcat "$1" | awk 'NR%4==1{sub(/^@/,""); sub(/_[0-9]+$/,""); n[$0]++} END{for(k in n) print k"\t"n[k]}' | sort |
  awk -F'\t' -v OFS='\t' '{c = ($1 ~ /__blank/) ? "host" : (($1 ~ /__(congener|genus)$/) ? "off_panel" : "in_panel"); print $1, $2, c}'
}
finish() {  # set name; L150 files already at $S/L150/<set>_R{1,2}.fq.gz
  local set=$1
  stage "set_$set" && return 0
  for m in 1 2; do seqkit subseq -r 1:50 "$S/L150/${set}_R$m.fq.gz" -o "$S/L50/${set}_R$m.fq.gz"; done
  truth "$S/L150/${set}_R1.fq.gz" > "$S/L150/$set.truth"; cp "$S/L150/$set.truth" "$S/L50/$set.truth"
  done_stage "set_$set"
}

# host blanks
for h in human mouse; do
  for s in 2 1; do
    stage "set_${h}__blank_s$s" || { for m in 1 2; do mv "$WORK/pools/${h}__blank_s${s}_R$m.fq.gz" "$S/L150/${h}__blank_s${s}_R$m.fq.gz" 2>/dev/null || true; done; }
    finish "${h}__blank_s$s"
  done
done
for f in "$R"/*__blank_*__blank_R1.fq.gz; do
  b=$(basename "$f" _R1.fq.gz); set=${b%__blank}
  stage "set_$set" || { for m in 1 2; do mv "$R/${b}_R$m.fq.gz" "$S/L150/${set}_R$m.fq.gz"; done; }
  finish "$set"
done

# contaminants
for s in 2 1; do
  set=contam_s$s
  if ! stage "set_$set"; then
    for m in 1 2; do
      { cat "$WORK"/pools/*__{strain,congener,genus}_s${s}_R$m.fq.gz; [ $s = 2 ] && cat "$R"/*__real__pool_R$m.fq.gz; } \
        > "$S/L150/${set}_R$m.fq.gz.part"
      mv "$S/L150/${set}_R$m.fq.gz.part" "$S/L150/${set}_R$m.fq.gz"
    done
  fi
  finish "$set"
done

# real mixes: replicate r = blank-1 host pairs ((r-1) M .. r M), contaminant = species r of the rule
species() {  # host -> 3 species, first in genomes.tsv order with a real run in each category
  local cats="reagent skin culture"; [ "$1" = mouse ] && cats="reagent skin mouse"
  local all="reagent skin culture mouse gut pathogen" got=""
  for c in $cats $all; do
    [ $(echo "$got" | wc -w) -ge 3 ] && break
    sp=$(awk -F'\t' -v c="$c" -v g="$got" '!/^#/ && $3=="in_panel" && $4==c && $11!="-" && index(" "g" ", " "$1" ")==0{print $1; exit}' "$G")
    [ -n "$sp" ] && got="$got $sp"
  done
  echo $got
}
for h in human mouse; do
  mh=$(ls "$R"/${h}__blank_*__mixhost_R1.fq.gz | head -1); mh=${mh%_R1.fq.gz}
  sp=($(species "$h")); log "$h mix species: ${sp[*]}"
  for r in 1 2 3; do
    for lv in 0 1e-05 0.0001 0.001; do
      set=mix_${h}_r${r}_$lv
      stage "set_$set" || python3 "$P/mix_real.py" "$mh" $r "$R/${sp[$((r-1))]}__real__pool" $lv "$S/L150/$set"
      finish "$set"
    done
  done
done

# single-source pools are in contam_*; mix-host slices are in the mixes
stage set_contam_s1 && stage set_contam_s2 && rm -f "$WORK"/pools/*__{strain,congener,genus}_s?_R?.fq.gz
( cd "$S" && sha256sum L150/*.fq.gz L50/*.fq.gz ) > "$P/SHA256SUMS.sets"
( cd "$S" && for f in L150/*.truth; do printf '%s\t' "$(basename "$f" .truth)"; awk '{s+=$2}END{print s}' "$f"; done ) > "$P/sets.tsv"
done_stage 2e
