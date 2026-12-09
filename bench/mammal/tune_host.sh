#!/bin/bash
# Stages 4a-4c / 5a-5c in one run: seed-1 tuning for one host (PROTOCOL.md "Tuning").
# Usage: tune_host.sh HOST N     e.g. tune_host.sh mouse 5  -> markers 5a_mouse, 5b1-5b3_mouse, 5c_mouse
#   Na: per-read fast tools on <host>__blank_s1 and contam_s1, every setting, both lengths
#   Nb1-3: FastQ Screen default, sens, vsens (one sub-stage each)
#   Nc: tuning mixes (tune_mixes.sh), sylph and sourmash on them, then make_picks.sh
# Resumable: finished markers, tables and chunks are skipped. (Human ran the same steps by hand.)
source "$(dirname "$0")/common.sh"
H=${1:?usage: tune_host.sh HOST N}; N=${2:?usage: tune_host.sh HOST N}
sets="${H}__blank_s1 contam_s1"
run() { for L in 150 50; do for s in $sets; do bash "$P/run_tools.sh" "$H" "$L" "$s" "$@" || exit 1; done; done; }
stage "${N}a_$H" || { run bycatch kraken2 kunpeng deacon bbsplit; done_stage "${N}a_$H"; }
i=1; for s in default sens vsens; do
  stage "${N}b${i}_$H" || { run "fqscreen:$s"; done_stage "${N}b${i}_$H"; }; i=$((i + 1))
done
stage "${N}c_$H" || {
  bash "$P/tune_mixes.sh" "$H"
  sets="tune_${H}_r1_0.001 tune_${H}_r2_0.001 tune_${H}_r3_0.001"; run sylph sourmash
  bash "$P/make_picks.sh" "$H"
  done_stage "${N}c_$H"; }
