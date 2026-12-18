#!/bin/bash
# Stage 4: scan time against read count (PROTOCOL.md "Scan scaling"), on the S3 indexes in $WORK/idx.
# Usage: scan_series.sh SET    (rnaseq | 16s; run after build_step.sh S3, before S4)
# N = 10 M, 30 M, 100 M, 300 M, 1 B pairs. N < B reads cut<N>, N = B reads base, N > B reads two named
# pipes fed by `cat` of floor(N/B) copies of base and the cut of N mod B (concatenated gzip members are
# one valid gzip stream). Control (rnaseq): N = 10 M and 100 M are also read through the pipes.
# bycatch --every 1 and --every 50, deacon, Kun-peng; 16 threads; 3 repeats for N <= 100 M, else 1.
# Kun-peng cannot read pipes: for N > B it gets floor(N/B) base pairs + the cut as file pairs in one call.
# Plus bycatch -t 1, 4, 8 at N = 10 M and t1k (1,000 pairs) for each tool's startup cost.
# Outputs: $WORK/times/scan_<tool>_<SET>_<N>_<file|fifo>_t<threads>_r<rep>.time. Resumable per run.
source "$(dirname "$0")/common.sh"
SET=${1:?usage: scan_series.sh rnaseq|16s}
X=$WORK/idx; SC=$WORK/scratch; D=$WORK/reads/$SET
[ "$(cat "$X/step" 2>/dev/null)" = S3 ] || { log "ERROR: $X must hold the S3 indexes"; exit 1; }
B=$(awk -F'\t' -v s="$SET" '$1==s{print $3}' "$P/reads.tsv")
[ -s "$TM/hwinfo_scan.tsv" ] || bash "$P/../hwinfo.sh" > "$TM/hwinfo_scan.tsv"
host=hsapiens

idx_files() { case $1 in bycatch*) echo "$X"/bc.* ;; deacon) echo "$X/dc.idx" ;; kunpeng) find "$X/kp" -type f ;; esac; }

feed() {  # n: start the producers of $SC/fifo/R{1,2}.fastq.gz for n pairs
  rm -rf "$SC/fifo"; mkdir -p "$SC/fifo"
  local m k=$(( $1 / B )) r=$(( $1 % B ))
  FEED=()
  for m in 1 2; do
    mkfifo "$SC/fifo/R$m.fastq.gz"
    ( for i in $(seq $k); do cat "$D/base_R$m.fastq.gz"; done
      [ $r = 0 ] || cat "$D/cut${r}_R$m.fastq.gz" ) > "$SC/fifo/R$m.fastq.gz" &
    FEED+=($!)
  done
}

run() {  # tool n src threads rep
  local tool=$1 n=$2 src=$3 t=$4 rep=$5
  # Kun-peng seeks in its input, so it cannot read a pipe ("Illegal seek"); for N > B it gets the base
  # pair floor(N/B) times plus the cut, as file pairs in one call (each pair is one sample to it)
  [ "$tool" = kunpeng ] && [ "$src" = fifo ] && src=pairs
  local name=scan_${tool}_${SET}_${n}_${src}_t${t}_r$rep R1 R2
  [ -s "$TM/$name.time" ] && return 0
  [ -e "$TM/stop_scan_${tool}_$SET" ] && { echo "stopped at a smaller N" > "$TM/$name.skipped"; return 0; }
  rm -rf "$SC"; mkdir -p "$SC/chunks"
  if [ "$src" = fifo ]; then R1=$SC/fifo/R1.fastq.gz
  elif [ "$n" = 1000 ]; then R1=$D/t1k_R1.fastq.gz
  elif [ "$n" = "$B" ]; then R1=$D/base_R1.fastq.gz
  else R1=$D/cut${n}_R1.fastq.gz; fi
  R2=${R1/R1.fastq/R2.fastq}
  local IN="$R1 $R2"
  if [ "$src" = pairs ]; then
    IN=$(for i in $(seq $(( n / B ))); do echo "$D/base_R1.fastq.gz $D/base_R2.fastq.gz"; done)
    [ $(( n % B )) = 0 ] || IN="$IN $D/cut$(( n % B ))_R1.fastq.gz $D/cut$(( n % B ))_R2.fastq.gz"
  fi
  if [ "$tool" = kunpeng ] && [ "$n" -gt 10000000 ]; then  # its chunk files grow with N: project from the largest N run so far
    local f m=0 pk=0 k
    for f in "$TM"/scan_kunpeng_${SET}_*_t16_r1.peakdisk; do
      [ -e "$f" ] || continue; k=${f#*_kunpeng_${SET}_}; k=${k%%_*}
      [ "$k" -lt "$n" ] && [ "$k" -gt "$m" ] && { m=$k; pk=$(cat "$f"); }
    done
    local need=$(( m > 0 ? pk / 1073741824 * n / m + 1 : 0 ))
    if [ $(( $(free_gb) - need )) -lt 20 ]; then
      echo "projected disk $need GB, free $(free_gb) GB" > "$TM/$name.skipped"; touch "$TM/stop_scan_kunpeng_$SET"; return 0
    fi
  fi
  cat $(idx_files "$tool") > /dev/null
  if [ "$src" = file ]; then cat $IN > /dev/null; else cat "$D"/base_R?.fastq.gz > /dev/null; fi
  [ "$src" = fifo ] && feed "$n"
  local cmd
  case $tool in
    bycatch)   cmd="bycatch scan -i $X/bc --host $host --every 1 -t $t $R1 $R2 > $SC/report.tsv" ;;
    bycatch50) cmd="bycatch scan -i $X/bc --host $host -t $t $R1 $R2 > $SC/report.tsv" ;;
    deacon)    cmd="deacon filter -q -t $t -a 2 -r 0.01 --discard-quality -o /dev/null $X/dc.idx $R1 $R2" ;;
    kunpeng)   cmd="kun_peng classify -p $t -P --db $X/kp --chunk-dir $SC/chunks --output-dir $SC/out $(echo $IN) > /dev/null 2>&1" ;;
  esac
  guard "$name" "scan_${tool}_$SET" "$SC" bash -c "$cmd"
  if [ "$src" = fifo ]; then  # a failed run leaves its producers blocked on the pipe
    for p in "${FEED[@]}"; do pkill -P "$p" 2>/dev/null || true; kill "$p" 2>/dev/null || true; done; wait "${FEED[@]}" 2>/dev/null || true
  fi
  # the report's fragment count proves the whole input was read (bycatch only: the others print none)
  [ -s "$SC/report.tsv" ] && grep -m1 "^# total_fragments" "$SC/report.tsv" > "$TM/$name.frags" || true
}

for n in 1000 10000000 30000000 100000000 300000000 1000000000; do
  [ $n -le 100000000 ] && reps="1 2 3" || reps=1
  [ $n -le "$B" ] && src=file || src=fifo
  for tool in bycatch bycatch50 deacon kunpeng; do
    want $tool || continue
    for r in $reps; do [ $n = 1000 ] && [ $r != 1 ] && continue; run $tool $n $src 16 $r; done
  done
  if [ "$SET" = rnaseq ] && { [ $n = 10000000 ] || [ $n = 100000000 ]; }; then
    for tool in bycatch bycatch50 deacon; do want $tool && run $tool $n fifo 16 1; done   # pipe vs file control
  fi
done
want bycatch && for t in 1 4 8; do run bycatch 10000000 file $t 1; done
rm -rf "$SC"
done_stage "scan_$SET"
