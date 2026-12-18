#!/bin/bash
# Stage 3: one step of the genome series (PROTOCOL.md "Build scaling"). Usage: build_step.sh STEP   (S0..S7)
#  1. deletes the previous step's indexes
#  2. builds each tool's index of all genomes up to STEP: 3 repeats for S0-S3, 1 for S4-S7
#  3. times a scan of the 10 M-pair RNA-seq cut against each index, 3 repeats ("scan vs index size")
# Every build and scan runs under guard(): memory cap 56 GB, no swap; a build is skipped when the
# disk it is projected to need (its peak disk per genome base at the last step) would leave < 20 GB.
# A skip, OOM or failure stops that tool for the larger steps: stop_<tool> in $WORK/times.
# Resumable per step only: a rerun clears the step's times and starts it again (stop_* markers stay).
# Outputs: $WORK/times/build_<tool>_<step>_r<rep>.{time,size,peakdisk} and scanidx_<tool>_<step>_r<rep>.time
source "$(dirname "$0")/common.sh"
S=${1:?usage: build_step.sh S0..S7}
X=$WORK/idx; SC=$WORK/scratch
[ -s "$TM/hwinfo_build.tsv" ] || bash "$P/../hwinfo.sh" > "$TM/hwinfo_build.tsv"
R1=$WORK/reads/rnaseq/cut10000000_R1.fastq.gz; R2=${R1/_R1/_R2}
[ -s "$R2" ] || { log "ERROR: $R2 missing: run fetch_reads.sh first"; exit 1; }
rm -rf "$X" "$SC"; mkdir -p "$X" "$SC"
for t in $TOOLS; do rm -f "$TM"/*_${t}_${S}_r* "$TM"/*_${t}_${S}.skipped "$TM"/info_${t}_$S.txt; done
upto "$S" > "$X/genomes.list"
echo "$S" > "$X/step"   # scan_series.sh checks that $X holds S3
BP=$(awk -F'\t' 'NR==FNR{b[$1]=$3; next} {s+=b[$1]} END{printf "%.0f", s}' "$P/genome_sizes.tsv" "$X/genomes.list")
log "$S: $(wc -l < "$X/genomes.list") genomes, $BP bp"
case $S in S0|S1|S2|S3) REPS=3 ;; *) REPS=1 ;; esac

fits() {  # tool: false (and the tool stopped) when it stopped earlier or the projected disk does not fit
  local t=$1 r
  [ -e "$TM/stop_$t" ] && { echo "stopped at an earlier step" > "$TM/build_${t}_$S.skipped"; return 1; }
  r=$(ls "$TM"/build_${t}_S?_r1.peakdisk 2>/dev/null | tail -1) || true
  [ -n "$r" ] || return 0
  local prev=${r#*build_${t}_}; prev=${prev%%_r1*}
  local pbp; pbp=$(awk -F'\t' -v s="$prev" 'NR==FNR{b[$1]=$3; next} $2<=s && FNR>1{t+=b[$1]} END{printf "%.0f", t}' "$P/genome_sizes.tsv" "$G")
  local need=$(( $(cat "$r") / 1073741824 * BP / pbp + 1 ))
  if [ $(( $(free_gb) - need )) -lt 20 ]; then
    echo "projected disk ${need} GB, free $(free_gb) GB" > "$TM/build_${t}_$S.skipped"; touch "$TM/stop_$t"
    log "$t $S skipped: needs ~${need} GB"; return 1
  fi
}

# --- bycatch -----------------------------------------------------------------------------------------
if want bycatch && fits bycatch; then
  for r in $(seq $REPS); do
    rm -f "$X"/bc.*
    guard "build_bycatch_${S}_r$r" bycatch "$X/bc.*" bycatch build "$X/genomes.list" --out "$X/bc" --jobs 4
    [ -e "$TM/stop_bycatch" ] && break
    du -cb "$X"/bc.* | tail -1 | cut -f1 > "$TM/build_bycatch_${S}_r$r.size"
  done
  bycatch info -i "$X/bc" > "$TM/info_bycatch_$S.txt" 2>&1 || true
fi

# --- deacon: one index, the union of every genome's index --------------------------------------------
build_dc() {
  set -e   # a failed step must fail the run, not hide behind the final rm
  local d=$X/dc name fa
  rm -rf "$d"; mkdir -p "$d"
  while IFS=$'\t' read -r name fa; do deacon index build -q -t 16 -o "$d/$name.idx" "$fa"; done < "$X/genomes.list"
  deacon index union -q -o "$X/dc.idx" "$d"/*.idx
  rm -rf "$d"
}
export -f build_dc; export X
if want deacon && fits deacon; then
  for r in $(seq $REPS); do
    guard "build_deacon_${S}_r$r" deacon "$X/dc $X/dc.idx" bash -c build_dc
    [ -e "$TM/stop_deacon" ] && break
    du -cb "$X/dc.idx" | tail -1 | cut -f1 > "$TM/build_deacon_${S}_r$r.size"
  done
fi

# --- Kun-peng: native build (add-library + build-db) ---------------------------------------------------
# Untimed preparation: Kraken-style headers (>name_k|kraken:taxid|T) in a gz copy of each genome.
build_kp() {
  set -e   # a failed step must fail the run, not hide behind the final rm
  rm -rf "$X/kp"; mkdir -p "$X/kp/library" "$X/kp/taxonomy"
  cp -l "$WORK"/taxdump/{nodes,names}.dmp "$X/kp/taxonomy/"
  kun_peng add-library --db "$X/kp" -i "$X/kp_in" > "$X/kp_build.log" 2>&1
  kun_peng build-db --db "$X/kp" -p 16 >> "$X/kp_build.log" 2>&1
  rm -rf "$X/kp/library"
}
export -f build_kp
if want kunpeng && fits kunpeng; then
  mkdir -p "$X/kp_in"
  while IFS=$'\t' read -r name fa; do
    t=$(awk -F'\t' -v n="$name" '$1==n{print $4}' "$G")
    zcat "$fa" | awk -v n="$name" -v t="$t" '/^>/{k++; print ">" n "_" k "|kraken:taxid|" t; next} {print}' | pigz -p 8 > "$X/kp_in/$name.fa.gz"
  done < "$X/genomes.list"
  for r in $(seq $REPS); do
    guard "build_kunpeng_${S}_r$r" kunpeng "$X/kp $X/kp_in" bash -c build_kp
    [ -e "$TM/stop_kunpeng" ] && break
    du -cb --exclude=taxonomy "$X/kp" | tail -1 | cut -f1 > "$TM/build_kunpeng_${S}_r$r.size"   # taxonomy/: hard links to the NCBI dump, not index
  done
  rm -rf "$X/kp_in"
fi

# --- scan vs index size: the 10 M-pair RNA-seq cut, 16 threads, warm cache ------------------------------
for tool in $TOOLS; do
  [ -e "$TM/build_${tool}_${S}_r1.failed" ] || [ -e "$TM/build_${tool}_${S}.skipped" ] || [ ! -e "$TM/build_${tool}_${S}_r1.time" ] && continue
  for r in 1 2 3; do
    rm -rf "$SC"; mkdir -p "$SC"
    case $tool in
      bycatch) cat "$X"/bc.* "$R1" "$R2" > /dev/null
               guard "scanidx_bycatch_${S}_r$r" scan_bycatch "$SC" bash -c "bycatch scan -i $X/bc --every 1 -t 16 $R1 $R2 > /dev/null" ;;
      deacon)  cat "$X/dc.idx" "$R1" "$R2" > /dev/null
               guard "scanidx_deacon_${S}_r$r" scan_deacon "$SC" bash -c "deacon filter -q -t 16 -a 2 -r 0.01 --discard-quality -o /dev/null $X/dc.idx $R1 $R2" ;;
      kunpeng) find "$X/kp" -type f -exec cat {} + > /dev/null; cat "$R1" "$R2" > /dev/null
               guard "scanidx_kunpeng_${S}_r$r" scan_kunpeng "$SC" bash -c "mkdir -p $SC/chunks && kun_peng classify -p 16 -P --db $X/kp --chunk-dir $SC/chunks --output-dir $SC/out $R1 $R2 > /dev/null 2>&1" ;;
    esac
  done
done
rm -rf "$SC"
done_stage "build_$S"
