#!/bin/bash
# Stage 5: every tool's index on panel A (genomes.tsv index column) and panel B (+ the relatives,
# index_b column). Commands as in bench/fair/PROTOCOL.md "Commands" and Addendum A. Each build is
# timed with /usr/bin/time -v into $WORK/times/build_<tool>_<panel>.time; sizes into .size.
# Resumable: a finished (tool, panel) is skipped. Usage: build_indexes.sh [A|B ...]
source "$(dirname "$0")/common.sh"
export PATH="$WORK/bin:$PATH"
FQS=$WORK/env_fqs/bin; BBS=$WORK/env_bbs/bin
TM=$WORK/times; mkdir -p "$TM"
[ -s "$TM/hwinfo_build.tsv" ] || bash "$P/../hwinfo.sh" > "$TM/hwinfo_build.tsv"

T() {  # name cmd...: time one build step
  local name=$1; shift
  /usr/bin/time -v -o "$TM/$name.time" "$@"
  log "$name $(grep -E 'Elapsed|Maximum resident' "$TM/$name.time" | awk -F': ' '{printf "%s ", $2}')"
}
size() { du -cb "${@:2}" | tail -1 | cut -f1 > "$TM/$1.size"; }

panel_rows() {  # panel -> name, taxid, fasta of the indexed genomes (role host/in_panel/footnote)
  local g=$G; [ "$1" = B ] && { g=$WORK/genomes_B.tsv; panel_b > "$g"; }
  awk -F'\t' -v w="$WORK" -v p="$1" 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}
    $c["role"]!="off_panel" {d = (p=="B" && $c["relative_of"]!="-") ? "index_b" : "index"
      print $c["name"] "\t" $c["taxid"] "\t" w "/genomes/" d "/" $c["name"] ".fa"}' "$g"
}

for PN in ${@:-A B}; do
  X=$WORK/idx/$PN; mkdir -p "$X"
  panel_rows "$PN" > "$X/panel.tsv"
  cut -f1,3 "$X/panel.tsv" > "$X/genomes.list"           # bycatch genome list: name, fasta
  cut -f1,2 "$X/panel.tsv" > "$X/panel_taxids.tsv"       # taxmap.py input: organism, taxid
  host=$(awk -F'\t' 'NR>1 && $2=="host"{print $1}' "$G")
  log "panel $PN: $(wc -l < "$X/panel.tsv") genomes, host $host"

  # bycatch: window 15 (default) and window 11 (2x50 tiers)
  for w in 15 11; do
    stage "build_bycatch_w${w}_$PN" && continue
    T "build_bycatch_w${w}_$PN" bycatch build "$X/genomes.list" --out "$X/bc_w$w" --jobs 4 --window $w > "$X/bc_w$w.log" 2>&1
    size "build_bycatch_w${w}_$PN" "$X"/bc_w$w.*; done_stage "build_bycatch_w${w}_$PN"
  done

  # Kraken2 and Kun-peng: NCBI taxonomy; headers kraken:taxid|<species taxid>
  python3 "$F/taxmap.py" "$WORK/refs/taxdump/nodes.dmp" "$X/panel_taxids.tsv" > "$X/taxmap.tsv"
  if ! stage "build_kraken2_$PN"; then
    db=$X/k2; rm -rf "$db"; mkdir -p "$db/taxonomy"
    cp "$WORK/refs/taxdump/"{nodes,names}.dmp "$db/taxonomy/"
    while IFS=$'\t' read -r name taxid fa; do
      awk -v t="$taxid" -v n="$name" '/^>/{k++; print ">" n "_" k "|kraken:taxid|" t; next} {print}' "$fa" > "$X/k2tmp.fa"
      kraken2-build --add-to-library "$X/k2tmp.fa" --db "$db" > /dev/null 2>&1; rm "$X/k2tmp.fa"
    done < "$X/panel.tsv"
    T "build_kraken2_$PN" kraken2-build --build --db "$db" --threads 16 > "$X/k2_build.log" 2>&1
    rm -rf "$db/library"; size "build_kraken2_$PN" "$db"/*.k2d; done_stage "build_kraken2_$PN"
  fi
  if ! stage "build_kunpeng_$PN"; then
    db=$X/kp; dl=$X/kp_dl; rm -rf "$db" "$dl"; mkdir -p "$dl/taxonomy" "$dl/library/custom/custom"
    cp "$WORK/refs/taxdump/"{nodes,names}.dmp "$dl/taxonomy/"
    : > "$dl/library/custom/assembly_summary_custom.txt"; i=0
    while IFS=$'\t' read -r name taxid fa; do
      i=$((i+1)); gzip -c "$fa" > "$dl/library/custom/custom/${name}_genomic.fna.gz"
      printf 'GCF_%s\tx\tx\tx\tx\t%s\t%s\t%s\tx\tx\tx\tx\tx\tx\tx\tx\tx\tx\tx\tftp/%s\tx\n' $i "$taxid" "$taxid" "$name" "$name" \
        >> "$dl/library/custom/assembly_summary_custom.txt"
    done < "$X/panel.tsv"
    T "build_kunpeng_$PN" kun_peng build -p 16 --download-dir "$dl" --db "$db" > "$X/kp_build.log" 2>&1
    rm -rf "$dl" "$db/library"; size "build_kunpeng_$PN" "$db"; done_stage "build_kunpeng_$PN"
  fi

  # deacon: host index = host genome; contaminant index = union of the others minus the host
  if ! stage "build_deacon_$PN"; then
    d=$X/dc; mkdir -p "$d"; t0=$SECONDS
    while IFS=$'\t' read -r name taxid fa; do
      deacon index build -t 16 -o "$d/$name.idx" "$fa" 2> /dev/null
    done < "$X/panel.tsv"
    deacon index union -o "$d/u.idx" $(cut -f1 "$X/panel.tsv" | grep -vx "$host" | sed "s|.*|$d/&.idx|") 2> /dev/null
    deacon index diff -t 16 -o "$d/contam.idx" "$d/u.idx" "$d/$host.idx" 2> /dev/null
    mv "$d/$host.idx" "$d/host.idx"; find "$d" -name '*.idx' ! -name host.idx ! -name contam.idx -delete
    echo $((SECONDS - t0)) > "$TM/build_deacon_$PN.secs"; size "build_deacon_$PN" "$d"/*.idx; done_stage "build_deacon_$PN"
  fi

  # sylph and sourmash: genome sketches
  if ! stage "build_sylph_$PN"; then
    T "build_sylph_$PN" sylph sketch -t 16 -o "$X/sylph" $(cut -f3 "$X/panel.tsv") 2> /dev/null
    size "build_sylph_$PN" "$X"/sylph*.syldb; done_stage "build_sylph_$PN"
  fi
  if ! stage "build_sourmash_$PN"; then
    mkdir -p "$X/sm"; t0=$SECONDS
    while IFS=$'\t' read -r name taxid fa; do
      sourmash sketch dna -p k=31,scaled=1000,abund --name "$name" -o "$X/sm/$name.sig.zip" "$fa" 2> /dev/null
    done < "$X/panel.tsv"
    echo $((SECONDS - t0)) > "$TM/build_sourmash_$PN.secs"; size "build_sourmash_$PN" "$X"/sm/*.sig.zip; done_stage "build_sourmash_$PN"
  fi

  # FastQ Screen: one bowtie2 index per genome, conf in panel order
  if ! stage "build_fastqscreen_$PN"; then
    mkdir -p "$X/fqs"; t0=$SECONDS; : > "$X/fqs/fastq_screen.conf"
    printf 'BOWTIE2\t%s\nTHREADS\t16\n' "$FQS/bowtie2" >> "$X/fqs/fastq_screen.conf"
    while IFS=$'\t' read -r name taxid fa; do
      "$FQS/bowtie2-build" --threads 16 -q "$fa" "$X/fqs/$name"
      printf 'DATABASE\t%s\t%s\n' "$name" "$X/fqs/$name" >> "$X/fqs/fastq_screen.conf"
    done < "$X/panel.tsv"
    echo $((SECONDS - t0)) > "$TM/build_fastqscreen_$PN.secs"; size "build_fastqscreen_$PN" "$X"/fqs/*.bt2; done_stage "build_fastqscreen_$PN"
  fi

  # BBSplit: reference names = FASTA basenames = organism names
  if ! stage "build_bbsplit_$PN"; then
    T "build_bbsplit_$PN" "$BBS/bbsplit.sh" -Xmx16g build=1 ref="$(cut -f3 "$X/panel.tsv" | paste -sd,)" path="$X/bbs" \
      > "$X/bbs_build.log" 2>&1
    size "build_bbsplit_$PN" "$X/bbs"; done_stage "build_bbsplit_$PN"
  fi
done
log "indexes done: $(du -sh "$WORK/idx" | cut -f1)"
