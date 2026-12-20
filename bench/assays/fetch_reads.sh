#!/bin/bash
# Stage 1b: the heads of every run in sources.tsv (and the bench/mammal WGS isolate runs), cut to 150 cycles,
# by ../mammal/fetch_real.py into $DATA/pools (PROTOCOL.md "Sets"). Resumable: one marker per run.
#   rna_blank   human__blank_<run>: blank 1..2 M (the first blank also mixhost 2,000,001..5 M)
#   rna_pool    <species>__rna: pool 1..20,000            wgs_pool <species>__real: pool 1..20,000
#   myco_*      myco_<run>: blank 1..2 M                    16s_blank s16_<run>: blank 1..300,000
#   mock        mock_<run>: blank 1..min(300,000, pairs)    spike_*  <human|phix>__spike: pool 1..100,000
source "$(dirname "$0")/common.sh"
O=$DATA/pools; mkdir -p "$O" "$WORK/tmp"
jobs=$WORK/tmp/fetch.jobs; : > "$jobs"
first=1
awk -F'\t' '!/^#/ && $1!="role"' "$P/sources.tsv" | while IFS=$'\t' read -r role name run study instr pairs rest; do
  case $role in
    rna_blank) s=blank:1:2000000; [ $first = 1 ] && s=$s,mixhost:2000001:5000000; first=0
               echo -e "$run\thuman__blank_$run\t$s" ;;
    rna_pool)  echo -e "$run\t${name}__rna\tpool:1:20000" ;;
    myco_*)    echo -e "$run\tmyco_$run\tblank:1:2000000" ;;
    16s_blank) echo -e "$run\ts16_$run\tblank:1:300000" ;;
    mock)      echo -e "$run\tmock_$run\tblank:1:$(( pairs < 300000 ? pairs : 300000 ))" ;;
    spike_*)   echo -e "$run\t${name}__spike\tpool:1:100000" ;;
  esac
done >> "$jobs"
awk -F'\t' '!/^#/ && $3=="in_panel" && $11!="-" && $1!="name"{print $11 "\t" $1 "__real\tpool:1:20000"}' "$M/genomes.tsv" >> "$jobs"
need_gb "$DATA" 40
one() {  # run name slices
  stage "fetch_$2" && return 0
  for try in 1 2 3; do  # ENA drops long streams and sometimes answers 403 under load
    python3 "$M/fetch_real.py" "$1" "$2" "$O" "$3" > "$WORK/logs/fetch_$2.log" 2>&1 && { done_stage "fetch_$2"; return 0; }
    sleep $((60 * try))
  done
  log "FAILED $2 ($1) after 3 tries, see logs/fetch_$2.log"
}
export -f one stage done_stage log; export M O WORK
tr '\t' '\n' < "$jobs" | xargs -d '\n' -n 3 -P 6 bash -c 'one "$@"' _
n=$(wc -l < "$jobs"); d=$(cut -f2 "$jobs" | while read -r x; do stage "fetch_$x" && echo; done | wc -l)
log "runs fetched: $d of $n"
[ "$d" -eq "$n" ] && done_stage fetch
