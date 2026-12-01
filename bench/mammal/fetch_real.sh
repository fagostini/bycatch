#!/bin/bash
# Stage 2d: real pools from ENA (PROTOCOL.md "Pools"). Resumable: one marker per run.
#   blanks:   pairs 1-2,000,000 -> <host>__blank_<sample>__blank
#             blank 1 of each host also: pairs 2,000,001-5,000,000 (mix host) and 5,000,001-25,000,000 (timing)
#   isolates: pairs 1-20,000 -> <species>__real__pool
# Output: $WORK/pools/real/<name>__<slice>_R{1,2}.fq.gz and .provenance.gz. Six runs at a time.
source "$(dirname "$0")/common.sh"
O=$WORK/pools/real; mkdir -p "$O"
jobs=$WORK/tmp/fetch_real.jobs; mkdir -p "$(dirname "$jobs")"; : > "$jobs"
awk -F'\t' '!/^#/ && NR>2' "$P/blanks.tsv" | while IFS=$'\t' read -r host sample run rest; do
  s=blank:1:2000000
  grep -q "^$host	" "$jobs" 2>/dev/null || s=$s,mixhost:2000001:5000000,timing:5000001:25000000
  echo -e "$host\t$run\t${host}__blank_$sample\t$s" >> "$jobs"
done
awk -F'\t' '!/^#/ && $3=="in_panel" && $11!="-" && $1!="name"{print "isolate\t"$11"\t"$1"__real\tpool:1:20000"}' "$G" >> "$jobs"
one() {  # kind run name slices
  stage "real_$3" && return 0
  for try in 1 2 3; do  # ENA drops long streams and sometimes answers 403 under load
    python3 "$P/fetch_real.py" "$2" "$3" "$O" "$4" > "$WORK/logs/real_$3.log" 2>&1 && { done_stage "real_$3"; return 0; }
    sleep $((60 * try))
  done
  log "FAILED $3 ($2) after 3 tries, see logs/real_$3.log"
}
export -f one stage done_stage log; export P O WORK
tr '\t' '\n' < "$jobs" | xargs -d '\n' -n 4 -P 6 bash -c 'one "$@"' _
n=$(wc -l < "$jobs"); d=$(ls "$WORK"/stages/real_*.done 2>/dev/null | wc -l)
log "real runs done: $d of $n"
[ "$d" -eq "$n" ] && done_stage 2d
