#!/bin/bash
# Bracken on Kun-peng's real-mix reports (PROTOCOL.md "Metrics" 4, arm b: "Kraken2 and Kun-peng through
# Bracken"). Kun-peng's index is the Kraken2 DB (hashshard), so the Kraken2 DB's Bracken files apply.
# run_tools.sh runs Bracken for Kraken2 only; this adds out/L<len>/<host>/mix_*/kunpeng_*/bracken.tsv.
# Usage: bracken_kunpeng.sh HOST      (needs idx/<host>/k2; run before the indexes are deleted)
source "$(dirname "$0")/common.sh"
H=${1:?usage: bracken_kunpeng.sh HOST}
for L in 150 50; do
  for d in "$WORK"/out/L$L/$H/mix_${H}_*/kunpeng_*; do
    [ -s "$d/bracken.tsv" ] && continue
    bracken -d "$WORK/idx/$H/k2" -i "$d"/output_1.kreport2 -o "$d/bracken.tsv.part" -w "$d/bracken.kreport" -r $L -l S -t 10 \
      > "$d/bracken.log" 2>&1 && mv "$d/bracken.tsv.part" "$d/bracken.tsv" || log "WARNING: bracken failed in $d"
  done
done
log "bracken_kunpeng $H done"
