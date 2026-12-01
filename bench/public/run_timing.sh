#!/bin/bash
# Stage 8: runtime of every tool on panel A (PROTOCOL.md "Runtime"). Usage: run_timing.sh ROUND
#   round 1  every tool on timing_small, timing_L150, timing_L50, timing_real at 16 threads, once
#   round 2  the same again (repeat 2), round 3 (repeat 3): medians are reported
#   round 4  thread scaling on timing_L150 at 1 and 4 threads
# Each run: /usr/bin/time -v into $WORK/times/run_<tool>_<set>_t<threads>_r<rep>.time, skipped when it
# exists (resumable per run). Index and input are read into page cache before each run (warm cache).
# Outputs go to /dev/null or a scratch dir that is deleted; tools run at their defaults.
source "$(dirname "$0")/common.sh"
export PATH="$WORK/bin:$PATH"
FQS=$WORK/env_fqs/bin; BBS=$WORK/env_bbs/bin
X=$WORK/idx/A; TM=$WORK/times; SC=$WORK/scratch; mkdir -p "$TM" "$SC"
host=$(awk -F'\t' 'NR>1 && $2=="host"{print $1}' "$G")
[ -s "$TM/hwinfo_timing.tsv" ] || bash "$P/../hwinfo.sh" > "$TM/hwinfo_timing.tsv"

warm() { cat "$@" > /dev/null; }
idx_files() {  # tool -> its index files
  case $1 in
    bycatch) echo "$X"/bc_w15.* ;; kraken2) echo "$X"/k2/*.k2d ;; kunpeng) find "$X/kp" -type f ;;
    deacon) echo "$X"/dc/*.idx ;; sylph) echo "$X"/sylph.syldb ;; sourmash) echo "$X"/sm/*.sig.zip ;;
    fastqscreen) echo "$X"/fqs/*.bt2 ;; bbsplit) find "$X/bbs" -type f ;;
  esac
}

run() {  # tool set threads rep
  local tool=$1 s=$2 t=$3 r=$4 name="run_$1_$2_t$3_r$4"
  [ -s "$TM/$name.time" ] && return 0
  local R1=$WORK/sets/$s/public_R1.fastq.gz R2=$WORK/sets/$s/public_R2.fastq.gz
  rm -rf "$SC"/*; warm $(idx_files "$tool") "$R1" "$R2"
  local cmd
  case $tool in
    bycatch) cmd="bycatch scan -i $X/bc_w15 --host $host --every 1 -t $t --reads /dev/null $R1 $R2 > /dev/null" ;;
    kraken2) cmd="kraken2 --db $X/k2 --paired --threads $t --output /dev/null $R1 $R2 2> /dev/null" ;;
    kunpeng) cmd="kun_peng classify -p $t -P --db $X/kp --chunk-dir $SC/chunks --output-dir $SC/out $R1 $R2 > /dev/null 2>&1" ;;
    deacon) cmd="for i in host contam; do deacon filter -q -t $t -a 2 -r 0.01 --discard-quality -o /dev/null $X/dc/\$i.idx $R1 $R2 2> /dev/null; done" ;;
    sylph) cmd="sylph sketch -t $t -1 $R1 -2 $R2 -d $SC/rd 2> /dev/null && timeout 1800 sylph profile -t $t $X/sylph.syldb $SC/rd/*.sylsp > /dev/null 2>&1" ;;
    sourmash) cmd="sourmash sketch dna -p k=31,scaled=1000,abund --merge s -o $SC/r.sig.zip $R1 $R2 2> /dev/null && sourmash gather --threshold-bp 50000 $SC/r.sig.zip $X/sm/*.sig.zip > /dev/null 2>&1" ;;
    fastqscreen) cmd="$FQS/fastq_screen --aligner bowtie2 --threads $t --subset 0 --force --conf $X/fqs/fastq_screen.conf --outdir $SC $R1 $R2 > /dev/null 2>&1" ;;
    bbsplit) cmd="$BBS/bbsplit.sh -Xmx16g build=1 path=$X/bbs in1=$R1 in2=$R2 ambiguous2=split threads=$t > /dev/null 2>&1" ;;
  esac
  mkdir -p "$SC/chunks"
  if /usr/bin/time -v -o "$TM/$name.part" bash -c "$cmd"; then
    mv "$TM/$name.part" "$TM/$name.time"
  else
    echo "exit $?" >> "$TM/$name.part"; mv "$TM/$name.part" "$TM/$name.time"; echo failed > "$TM/$name.failed"
  fi
  log "$name $(grep -E 'Elapsed|Maximum resident' "$TM/$name.time" | awk -F': ' '{printf "%s ", $2}')$([ -e "$TM/$name.failed" ] && echo FAILED)"
}

TOOLS="bycatch kraken2 kunpeng deacon sylph sourmash fastqscreen bbsplit"
case ${1:?usage: run_timing.sh 1|2|3|4} in
  1|2|3) for s in timing_small timing_L150 timing_L50 timing_real; do
           for tool in $TOOLS; do [ $s = timing_small ] && [ "$1" != 1 ] && continue; run $tool $s 16 "$1"; done
         done ;;
  4) for t in 1 4; do for tool in $TOOLS; do run $tool timing_L150 $t 1; done; done ;;
esac
rm -rf "$SC"
log "timing round $1 done"
