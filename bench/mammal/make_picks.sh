#!/bin/bash
# Tuning picks for one host (PROTOCOL.md "Tuning"): per-read tools from insilico_mix.py tune, sylph and
# sourmash from tune_sample. Writes tuning/<host>_L<len>_{perread,sample}.tsv and the host's rows of
# tuning/picks.tsv (default = first setting of each tool, pick = the row marked *). Replaces earlier rows of the host.
# Usage: make_picks.sh HOST
source "$(dirname "$0")/common.sh"
H=${1:?usage: make_picks.sh HOST}; B=$WORK/idx/$H/bacteria.txt; T=$P/tuning; mkdir -p "$T"
[ -s "$T/picks.tsv" ] || printf 'host\tlength\ttool\tdefault\tpick\n' > "$T/picks.tsv"
new=$(mktemp)
for L in 150 50; do
  C=$WORK/counts/L$L/$H
  python3 "$P/insilico_mix.py" tune "$C" "$B" > "$T/${H}_L${L}_perread.tsv"
  python3 "$P/insilico_mix.py" tune_sample "$C" "$B" "$H" > "$T/${H}_L${L}_sample.tsv"
  cat "$T/${H}_L${L}_perread.tsv" "$T/${H}_L${L}_sample.tsv" | awk -F'\t' -v OFS='\t' -v h="$H" -v l="$L" '
    $1=="tool"{next} !($1 in d){d[$1]=$2; o[++n]=$1} $5=="*"{p[$1]=$2}
    END{for(i=1;i<=n;i++){t=o[i]; if(!(t in p)){print "ERROR: no pick for " t > "/dev/stderr"; exit 1}; print h, l, t, d[t], p[t]}}' >> "$new"
done
[ "$(wc -l < "$new")" -eq 16 ] || { log "ERROR: $H picks: $(wc -l < "$new") rows, expected 16"; rm "$new"; exit 1; }
{ awk -F'\t' -v h="$H" '$1!=h' "$T/picks.tsv"; cat "$new"; } > "$T/picks.tsv.part"; mv "$T/picks.tsv.part" "$T/picks.tsv"; rm "$new"
log "$H picks:"; awk -F'\t' -v h="$H" '$1==h' "$T/picks.tsv"
