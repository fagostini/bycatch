#!/bin/bash
# Stage 3: one index per tool and host (PROTOCOL.md "Tools and commands"). Host + 44 bacteria + phiX + EBV.
# Usage: build_indexes.sh HOST STEP [STEP ...]     HOST: human | mouse
# Steps (sub-stages; human 3a1..3d2, mouse 3e1..3h2):
#   bycatch (a1) deacon (a2) sketches (a3) kraken2 (b1) bracken150 (b2) bracken50 (b3)
#   kunpeng (c1) bbsplit (c2) bt2panel (d1) bt2host (d2)
# Each build: /usr/bin/time -v -> $WORK/times/build_<step>_<host>.time, size -> .size, peak disk of
# its output directory (polled every 10 s) -> .peakdisk. Builds run one at a time. Resumable per step.
source "$(dirname "$0")/common.sh"
FQS=$WORK/env_fqs/bin; BBS=$WORK/env_bbs/bin
H=${1:?usage: build_indexes.sh human|mouse STEP...}; shift
X=$WORK/idx/$H; TM=$WORK/times; mkdir -p "$X" "$TM"
[ -s "$TM/hwinfo_build.tsv" ] || bash "$P/../hwinfo.sh" > "$TM/hwinfo_build.tsv"

# indexed genomes in genomes.tsv order: this host, then in-panel bacteria, then footnotes
awk -F'\t' -v h="$H" -v w="$WORK" '/^#/ || $1=="name"{next} ($3=="host" && $1==h) || $3=="in_panel" || $3=="footnote" {
  print $1 "\t" $6 "\t" w "/genomes/index/" $1 ".fa\t" $3}' "$G" > "$X/panel.tsv"
awk -F'\t' '{print $1 "\t" $3 ($4=="in_panel" ? "\tBacteria" : "")}' "$X/panel.tsv" > "$X/genomes.list"  # bycatch
cut -f1,2 "$X/panel.tsv" > "$X/panel_taxids.tsv"
awk -F'\t' '$4=="in_panel"{print $1}' "$X/panel.tsv" > "$X/bacteria.txt"   # converters' --bacteria
[ "$(wc -l < "$X/panel.tsv")" -eq 47 ] || { log "ERROR: panel has $(wc -l < "$X/panel.tsv") rows, expected 47"; exit 1; }

T() {  # name paths cmd...: time one build, poll the peak total size of paths (a space-separated glob list)
  local name=$1 dir=$2; shift 2
  local peak=0 b
  /usr/bin/time -v -o "$TM/$name.time" "$@" & local pid=$!
  while kill -0 $pid 2>/dev/null; do
    # $dir unquoted: its globs re-expand at each poll
    b=$(du -csb $dir 2>/dev/null | tail -1 | cut -f1 || true); [ "${b:-0}" -gt "$peak" ] && peak=$b; sleep 10
  done
  wait $pid
  echo "$peak" > "$TM/$name.peakdisk"
  log "$name $(grep -E 'Elapsed|Maximum resident' "$TM/$name.time" | awk -F': ' '{printf "%s ", $2}')"
}
size() { du -cb "${@:2}" | tail -1 | cut -f1 > "$TM/$1.size"; }
step() { stage "build_${1}_$H"; }
fin() { done_stage "build_${1}_$H"; }

for S in "$@"; do
  step "$S" && { log "$S $H already built"; continue; }
  log "build $S $H"
  case $S in
  bycatch)
    for w in 15 11; do
      T "build_bycatch_w${w}_$H" "$X/bc_w$w.*" bycatch build "$X/genomes.list" --out "$X/bc_w$w" --jobs 4 --window $w > "$X/bc_w$w.log" 2>&1
      size "build_bycatch_w${w}_$H" "$X"/bc_w$w.*
    done ;;
  deacon)
    d=$X/dc; rm -rf "$d"; mkdir -p "$d"
    build_dc() {
      while IFS=$'\t' read -r name taxid fa role; do deacon index build -t 16 -o "$d/$name.idx" "$fa" 2> /dev/null; done < "$X/panel.tsv"
      deacon index union -o "$d/u.idx" $(awk -F'\t' '$4!="host"{print $1}' "$X/panel.tsv" | sed "s|.*|$d/&.idx|") 2> /dev/null
      deacon index diff -t 16 -o "$d/contam.idx" "$d/u.idx" "$d/$H.idx" 2> /dev/null
      mv "$d/$H.idx" "$d/host.idx"; find "$d" -name '*.idx' ! -name host.idx ! -name contam.idx -delete
    }
    export -f build_dc; export d X H
    T "build_deacon_$H" "$d" bash -c build_dc
    size "build_deacon_$H" "$d"/*.idx ;;
  sketches)
    T "build_sylph_$H" "$X/sylph*" sylph sketch -t 16 -o "$X/sylph" $(cut -f3 "$X/panel.tsv")
    size "build_sylph_$H" "$X"/sylph*.syldb
    mkdir -p "$X/sm"
    build_sm() { while IFS=$'\t' read -r name taxid fa role; do
      sourmash sketch dna -p k=31,scaled=1000,abund --name "$name" -o "$X/sm/$name.sig.zip" "$fa" 2> /dev/null; done < "$X/panel.tsv"; }
    export -f build_sm; export X
    T "build_sourmash_$H" "$X/sm" bash -c build_sm
    size "build_sourmash_$H" "$X"/sm/*.sig.zip ;;
  kraken2)
    python3 "$F/taxmap.py" "$WORK/refs/taxdump/nodes.dmp" "$X/panel_taxids.tsv" --bacteria-root 2 > "$X/taxmap.tsv"
    db=$X/k2; rm -rf "$db"; mkdir -p "$db/taxonomy"; cp "$WORK/refs/taxdump/"{nodes,names}.dmp "$db/taxonomy/"
    build_k2() {
      while IFS=$'\t' read -r name taxid fa role; do
        awk -v t="$taxid" -v n="$name" '/^>/{k++; print ">" n "_" k "|kraken:taxid|" t; next} {print}' "$fa" > "$X/k2tmp.fa"
        kraken2-build --add-to-library "$X/k2tmp.fa" --db "$db" > /dev/null 2>&1; rm "$X/k2tmp.fa"
      done < "$X/panel.tsv"
      kraken2-build --build --db "$db" --threads 16
    }
    export -f build_k2; export X db
    T "build_kraken2_$H" "$db" bash -c build_k2 > "$X/k2_build.log" 2>&1
    size "build_kraken2_$H" "$db"/*.k2d ;;   # library kept for Bracken; deleted after bracken50
  bracken150|bracken50)
    l=${S#bracken}; db=$X/k2
    step kraken2 || { log "ERROR: kraken2 $H not built"; exit 1; }
    T "build_${S}_$H" "$db" bracken-build -d "$db" -t 16 -k 35 -l "$l" > "$X/${S}_build.log" 2>&1
    size "build_${S}_$H" "$db"/database${l}mers.kmer_distrib
    if [ "$S" = bracken50 ] && step bracken150 || { [ "$S" = bracken150 ] && step bracken50; }; then
      rm -rf "$db/library" "$db"/database.kraken   # both Bracken files built: the library is no longer needed
    fi ;;
  kunpeng)
    db=$X/kp; dl=$X/kp_dl; rm -rf "$db" "$dl"; mkdir -p "$dl/taxonomy" "$dl/library/custom/custom"
    cp "$WORK/refs/taxdump/"{nodes,names}.dmp "$dl/taxonomy/"; : > "$dl/library/custom/assembly_summary_custom.txt"; i=0
    while IFS=$'\t' read -r name taxid fa role; do
      i=$((i+1)); gzip -1 -c "$fa" > "$dl/library/custom/custom/${name}_genomic.fna.gz"
      printf 'GCF_%s\tx\tx\tx\tx\t%s\t%s\t%s\tx\tx\tx\tx\tx\tx\tx\tx\tx\tx\tx\tftp/%s\tx\n' $i "$taxid" "$taxid" "$name" "$name" \
        >> "$dl/library/custom/assembly_summary_custom.txt"
    done < "$X/panel.tsv"
    T "build_kunpeng_$H" "$db $dl" kun_peng build -p 16 --download-dir "$dl" --db "$db" > "$X/kp_build.log" 2>&1
    rm -rf "$dl" "$db/library"; size "build_kunpeng_$H" "$db" ;;
  bbsplit)
    T "build_bbsplit_$H" "$X/bbs" "$BBS/bbsplit.sh" -Xmx50g build=1 ref="$(cut -f3 "$X/panel.tsv" | paste -sd,)" path="$X/bbs" \
      > "$X/bbs_build.log" 2>&1
    size "build_bbsplit_$H" "$X/bbs" ;;
  bt2panel)
    mkdir -p "$X/fqs"
    while IFS=$'\t' read -r name taxid fa role; do
      [ "$role" = host ] && continue
      [ -e "$X/fqs/$name.done" ] && continue
      T "build_bt2_${name}_$H" "$X/fqs" "$FQS/bowtie2-build" --threads 16 -q "$fa" "$X/fqs/$name" && touch "$X/fqs/$name.done"
    done < "$X/panel.tsv" ;;
  bt2host)
    mkdir -p "$X/fqs"
    T "build_bt2host_$H" "$X/fqs" "$FQS/bowtie2-build" --threads 16 -q "$WORK/genomes/index/$H.fa" "$X/fqs/$H" ;;
  *) log "unknown step $S"; exit 1 ;;
  esac
  fin "$S"
done

# FastQ Screen conf, once both bowtie2 steps are done: one DATABASE per genome, panel order
if step bt2panel && step bt2host && [ ! -s "$X/fqs/fastq_screen.conf" ]; then
  { printf 'BOWTIE2\t%s\nTHREADS\t16\n' "$FQS/bowtie2"; cut -f1 "$X/panel.tsv" | while read -r n; do printf 'DATABASE\t%s\t%s\n' "$n" "$X/fqs/$n"; done; } \
    > "$X/fqs/fastq_screen.conf"
  du -cb "$X"/fqs/*.bt2* | tail -1 | cut -f1 > "$TM/build_fastqscreen_$H.size"
fi
