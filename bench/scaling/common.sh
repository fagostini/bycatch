# sourced by every bench/scaling script; WORK holds all large files (default /var/tmp/bench_scaling)
set -euo pipefail
export LC_ALL=C   # decimal points in printf/awk/sort, whatever the user's locale
P=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)        # bench/scaling
export WORK=${WORK:-/var/tmp/bench_scaling}   # exported: guard() runs bash -c functions that use it
mkdir -p "$WORK"/{stages,logs}
export PATH="$WORK/bin:$WORK/env/bin:$PATH"
G=$P/genomes.tsv
STEPS="S0 S1 S2 S3 S4 S5 S6 S7"
# TOOLS: the tools to run (default all); a rerun of one tool keeps the others' times
TOOLS=${TOOLS:-bycatch deacon kunpeng}
want() { [[ " $TOOLS " == *" ${1%50} "* ]]; }   # bycatch50 is bycatch
log() { echo "$(date +%T) $*"; }
# A step is done only when its marker exists; the marker is written last
stage() { [ -e "$WORK/stages/$1.done" ]; }
done_stage() { date +%FT%T > "$WORK/stages/$1.done"; log "stage $1 done"; }
# genomes of steps up to and including $1: name <TAB> fasta.gz
upto() { awk -F'\t' -v s="$1" -v w="$WORK" 'NR>1 && $2<=s {print $1 "\t" w "/genomes/" $1 ".fa.gz"}' "$G"; }
free_gb() { df -B1G --output=avail "$WORK" | tail -1 | tr -d ' '; }
TM=$WORK/times; mkdir -p "$TM"
# guard NAME TOOL DIRGLOB CMD...: one run of CMD under /usr/bin/time -v, capped at 56 GB RAM and no swap,
# its peak disk (DIRGLOB, re-expanded at each poll) polled every 5 s. Writes $TM/NAME.time and .peakdisk;
# on failure (137 = out of memory) NAME.failed and stop_TOOL, which stops TOOL for larger inputs.
CAP=(systemd-run --user --scope -q -p MemoryMax=56G -p MemorySwapMax=0 --)

guard() {  # name tool dirglob cmd...: one timed run, its peak disk polled every 5 s
  local name=$1 tool=$2 dir=$3; shift 3
  local peak=0 b
  /usr/bin/time -v -o "$TM/$name.part" "${CAP[@]}" "$@" & local pid=$!
  while kill -0 $pid 2>/dev/null; do
    b=$(du -csb $dir 2>/dev/null | tail -1 | cut -f1 || true); [ "${b:-0}" -gt "$peak" ] && peak=$b; sleep 5
  done
  if wait $pid; then
    mv "$TM/$name.part" "$TM/$name.time"; echo "$peak" > "$TM/$name.peakdisk"
  else
    local e=$?; echo "exit $e" >> "$TM/$name.part"; mv "$TM/$name.part" "$TM/$name.time"
    echo "exit $e" > "$TM/$name.failed"; touch "$TM/stop_$tool"
  fi
  log "$name $(grep -E 'Elapsed|Maximum resident' "$TM/$name.time" | awk -F': ' '{printf "%s ", $2}')$([ -e "$TM/$name.failed" ] && echo FAILED)"
}

