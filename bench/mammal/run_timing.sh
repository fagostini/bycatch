#!/bin/bash
# Stage 6: classify resources per tool and host (PROTOCOL.md "Resources"). Not chunked: whole-file speed.
# Usage: run_timing.sh HOST N      e.g. run_timing.sh human 6 -> markers 6a_human (fast tools), 6b_human (BBSplit),
#        6c_human (FastQ Screen); each = 1,000-pair startup run, 3 repeats on the 20 M-pair input at 16 threads,
#        then 1 and 4 threads on its first 2 M pairs.
# Input: the timing slice of real blank 1 (20 M pairs) with a 1e-3 spike of the replicate-1 real isolate pool
# (20,000 pairs, mix_real.py rules), 2x150. Every tool at its default setting; outputs go to /dev/null or a
# scratch dir. Index and input are read into page cache before each run (warm cache).
# Each run: /usr/bin/time -v -> $WORK/times/run_<host>_<tool>_<input>_t<threads>_r<rep>.time; skipped when it
# exists (resumable per run). Foreign CPU load (>100 %) is sampled every 60 s into times/contention_<host>.log.
source "$(dirname "$0")/common.sh"
FQS=$WORK/env_fqs/bin; BBS=$WORK/env_bbs/bin
H=${1:?usage: run_timing.sh HOST N}; N=${2:?usage: run_timing.sh HOST N}
X=$WORK/idx/$H; TM=$WORK/times; SC=$WORK/scratch_$H; I=$WORK/timing_in/$H; mkdir -p "$TM" "$I"
[ -s "$TM/hwinfo_timing.tsv" ] || bash "$P/../hwinfo.sh" > "$TM/hwinfo_timing.tsv"

# inputs: full (20 M), t2m (first 2 M), t1k (first 1,000)
if [ ! -s "$I/t1k_R2.fq.gz" ]; then
  slice=$(ls "$WORK"/pools/real/${H}__blank_*__timing_R1.fq.gz); slice=${slice%_R1.fq.gz}
  sp=$(grep -h "$H mix species:" "$WORK"/logs/*.log | head -1 | sed 's/.*mix species: //' | cut -d' ' -f1)
  python3 -c "import sys; sys.path.insert(0, '$P'); from mix_real import mix; mix('$slice', 1, '$WORK/pools/real/${sp}__real__pool', 1e-3, '$I/full', n=20_000_000, lo=0)"
  for m in 1 2; do
    seqkit head -n 2000000 "$I/full_R$m.fq.gz" -o "$I/t2m_R$m.fq.gz"; seqkit head -n 1000 "$I/full_R$m.fq.gz" -o "$I/t1k_R$m.fq.gz"
  done
fi
[ "$(cat "$I/full.truth" | awk '{s+=$2} END{print s}')" = 20000000 ] || { log "ERROR: timing input not 20 M pairs"; exit 1; }

warm() { cat "$@" > /dev/null; }
idx_files() {
  case $1 in
    bycatch) echo "$X"/bc_w15.* ;; kraken2) echo "$X"/k2/*.k2d ;; kunpeng) find "$X/kp" -type f ;;
    deacon) echo "$X"/dc/*.idx ;; sylph) echo "$X"/sylph.syldb ;; sourmash) echo "$X"/sm/*.sig.zip ;;
    fqscreen) echo "$X"/fqs/*.bt2 ;; bbsplit) find "$X/bbs" -type f ;;
  esac
}
fqs_confs() {  # as run_tools.sh: at most 32 genomes per conf
  local f=$X/fqs/fastq_screen.conf
  [ -s "$X/fqs/fastq_screen_b.conf" ] && return 0
  { grep -v '^DATABASE' "$f"; grep '^DATABASE' "$f" | head -32; } > "$X/fqs/fastq_screen_a.conf"
  { grep -v '^DATABASE' "$f"; grep '^DATABASE' "$f" | tail -n +33; } > "$X/fqs/fastq_screen_b.conf"
}

run() {  # tool input threads rep
  local tool=$1 s=$2 t=$3 r=$4 name="run_${H}_$1_$2_t$3_r$4"
  [ -s "$TM/$name.time" ] && return 0
  local R1=$I/${s}_R1.fq.gz R2=$I/${s}_R2.fq.gz cmd
  rm -rf "$SC"; mkdir -p "$SC/chunks"; warm $(idx_files "$tool") "$R1" "$R2"
  case $tool in
    bycatch) cmd="bycatch scan -i $X/bc_w15 --host $H --every 1 -t $t --reads /dev/null $R1 $R2 > /dev/null 2>&1" ;;
    kraken2) cmd="kraken2 --db $X/k2 --paired --threads $t --output /dev/null --report $SC/kreport $R1 $R2 2> /dev/null" ;;
    kunpeng) cmd="kun_peng classify -p $t -P --db $X/kp --chunk-dir $SC/chunks --output-dir $SC/out $R1 $R2 > /dev/null 2>&1" ;;
    deacon) cmd="for i in host contam; do deacon filter -q -t $t -a 2 -r 0.01 --discard-quality -o /dev/null $X/dc/\$i.idx $R1 $R2 2> /dev/null; done" ;;
    sylph) cmd="sylph sketch -t $t -1 $R1 -2 $R2 -d $SC/rd 2> /dev/null && timeout 3600 sylph profile -t $t $X/sylph.syldb $SC/rd/*.sylsp > /dev/null 2>&1" ;;
    sourmash) cmd="sourmash sketch dna -p k=31,scaled=1000,abund --merge s -o $SC/r.sig.zip $R1 $R2 2> /dev/null && sourmash gather --threshold-bp 50000 $SC/r.sig.zip $X/sm/*.sig.zip > /dev/null 2>&1" ;;
    fqscreen) fqs_confs; cmd="for p in a b; do $FQS/fastq_screen --aligner bowtie2 --threads $t --subset 0 --force --conf $X/fqs/fastq_screen_\$p.conf --outdir $SC/\$p $R1 $R2 > /dev/null 2>&1 || exit 1; done" ;;
    bbsplit) cmd="$BBS/bbsplit.sh -Xmx50g build=1 path=$X/bbs in1=$R1 in2=$R2 ambiguous2=all threads=$t > /dev/null 2>&1" ;;
  esac
  if /usr/bin/time -v -o "$TM/$name.part" bash -c "$cmd"; then mv "$TM/$name.part" "$TM/$name.time"
  else echo "exit $?" >> "$TM/$name.part"; mv "$TM/$name.part" "$TM/$name.time"; echo failed > "$TM/$name.failed"; fi
  rm -rf "$SC"
  log "$name $(grep -E 'Elapsed|Maximum resident' "$TM/$name.time" | awk -F': ' '{printf "%s ", $2}')$([ -e "$TM/$name.failed" ] && echo FAILED)"
}
part() {  # marker tools...
  local m=$1 tool r t; shift
  stage "$m" && return 0
  for tool in "$@"; do run "$tool" t1k 16 1; done
  for r in 1 2 3; do for tool in "$@"; do run "$tool" full 16 $r; done; done
  for t in 1 4; do for tool in "$@"; do run "$tool" t2m $t 1; done; done
  done_stage "$m"
}

( me=$$; while kill -0 $me 2>/dev/null; do
    ps -eo pid,pcpu,etime,comm --sort=-pcpu --no-headers | head -20 | awk -v t="$(date '+%F %T')" '($2+0)>100 &&
      $4 !~ /^(kraken2|classify|kun_peng|java|bowtie2-align-s|perl|bycatch|deacon|sylph|sourmash|python3|time|gzip|pigz|cat)$/ {print t, $0}' \
      >> "$TM/contention_$H.log"
    sleep 60; done ) &
part "${N}a_$H" bycatch kraken2 kunpeng deacon sylph sourmash
part "${N}b_$H" bbsplit
part "${N}c_$H" fqscreen
kill %1 2>/dev/null || true
