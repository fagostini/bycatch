#!/bin/bash
# Stages 4d-4f, 5d-5f: scored runs, each tool at its default and its pick (tuning/picks.tsv).
# Usage: run_stage.sh MARKER HOST "TOOLS" SET...   e.g. run_stage.sh 4d_human human "bycatch kraken2" human__blank_s2
# Runs both lengths; sets in the given order. Resumable: run_tools.sh skips finished tables.
source "$(dirname "$0")/common.sh"
M=${1:?usage}; H=${2:?usage}; TOOLS=${3:?usage}; shift 3
stage "$M" && { log "$M already done"; exit 0; }
for L in 150 50; do
  args=()
  for t in $TOOLS; do
    # picks.tsv names settings as the count tables do (c0.05, a2, m0.76, th2000); run_tools.sh takes the bare value
    s=$(awk -F'\t' -v h="$H" -v l="$L" -v t="$t" '$1==h && $2==l && $3==t{print $4 ($5!=$4 ? "," $5 : "")}' "$P/tuning/picks.tsv")
    [ -n "$s" ] || { log "ERROR: no pick for $H L$L $t"; exit 1; }
    case $t in kraken2|kunpeng) s=${s//c/} ;; deacon) s=${s//a/} ;; bbsplit|sylph) s=${s//m/} ;; sourmash) s=${s//th/} ;; esac
    args+=("$t:$s")
  done
  log "$M L$L: ${args[*]}"
  for set in "$@"; do bash "$P/run_tools.sh" "$H" "$L" "$set" "${args[@]}" || exit 1; done
done
done_stage "$M"
