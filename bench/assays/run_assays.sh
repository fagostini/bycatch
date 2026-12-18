#!/bin/bash
# Stage 3: every tool at its default and its bench/mammal human 2x150 pick (../mammal/tuning/picks.tsv) on every
# set, through ../mammal/run_tools.sh (PROTOCOL.md "Runs"). Mock sets use the human16s index, which lives in
# its own work folder $WORK/w16 (same layout, so run_tools.sh runs unchanged with host "human").
# Usage: run_assays.sh [SET_GLOB]      default: every set. Resumable: run_tools.sh skips finished tables.
source "$(dirname "$0")/common.sh"
TOOLS="bycatch deacon kraken2 kunpeng sylph sourmash bbsplit fqscreen"
settings() {  # tool -> "default,pick" in run_tools.sh's spelling (picks.tsv prefixes c, a, m, th stripped)
  awk -F'\t' -v t="$1" '$1=="human" && $2==150 && $3==t {print $4; print $5}' "$M/tuning/picks.tsv" |
    sed -E 's/^(c|a|m|th)([0-9.]+)$/\2/' | awk '!s[$0]++' | paste -sd,
}
stage build && stage sets || { log "ERROR: build.sh and sets.sh must be done"; exit 1; }
for w in "$WORK" "$WORK/w16"; do ln -sfn "$DATA/sets" "$w/sets"; done   # run_tools.sh reads $WORK/sets
for set in $(ls "$DATA"/sets/L150/${1:-*}.truth | xargs -n1 basename | sed 's/\.truth$//'); do
  W=$WORK; [[ $set == mock_* ]] && W=$WORK/w16
  for tool in $TOOLS; do
    WORK=$W bash "$M/run_tools.sh" human 150 "$set" "$tool:$(settings $tool)" >> "$WORK/logs/run_$set.log" 2>&1 \
      || log "WARNING: $tool on $set failed, see logs/run_$set.log"
  done
  log "set $set done"
done
n=$(ls "$DATA"/sets/L150/*.truth | wc -l)
d=$(for s in "$DATA"/sets/L150/*.truth; do b=$(basename "$s" .truth); W=$WORK; [[ $b == mock_* ]] && W=$WORK/w16
      ls "$W"/counts/L150/human/$b/*.tsv 2>/dev/null | wc -l; done | awk '{s+=$1} END{print s}')
k=$(for tool in $TOOLS; do settings $tool | tr , '\n'; done | wc -l)   # tables per set: one per tool setting
log "count tables: $d ($k per set expected, $n sets)"
[ "$d" -eq $((k * n)) ] && done_stage runs
