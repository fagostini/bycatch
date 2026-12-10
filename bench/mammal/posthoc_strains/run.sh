#!/bin/bash
# Post-hoc tests (README.md): human and mouse hosts, 2x150 and 2x50, seed-2 sets, ten bycatch arms.
# The *grp arms need a build with --group-fallback at $GF: main from edfe166 on (same scan code as
# b911fbb on 294d444). Default: this checkout's target/release/bycatch (cargo build --release).
# Own work dir (WORK=/var/tmp/bench_mammal_ph) so the benchmark's stage markers stay untouched; the tool
# environments and the frozen bycatch binary are symlinked from /var/tmp/bench_mammal.
# Resumable: every step has a marker in $WORK/stages; a count table is skipped if it exists. Usage: run.sh
export WORK=/var/tmp/bench_mammal_ph
B=/var/tmp/bench_mammal
mkdir -p "$WORK"/{stages,logs,refs}
for d in env env_sim bin; do [ -e "$WORK/$d" ] || ln -s "$B/$d" "$WORK/$d"; done
source "$(dirname "$0")/../common.sh"
Q=$P/posthoc_strains
R=$WORK/pools/real
HOSTS="human mouse"
GF=${GF:-$P/../../target/release/bycatch}
mkdir -p "$R" "$WORK/sets/L150" "$WORK/sets/L50" "$WORK/genomes/extra" "$WORK/genomes/pan" "$WORK/genomes/panc" "$WORK/tmp"

# 1. genomes: the benchmark's (download.sh) and the extra strains (extra_strains.tsv, use = 1)
stage download || bash "$P/download.sh"
API=https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession
if ! stage extra_genomes; then
  awk -F'\t' 'NR>1 && $5=="1"{print $2}' "$Q/extra_strains.tsv" | while read -r a; do
    o=$WORK/genomes/extra/$a.fa; [ -s "$o" ] && continue
    curl -sS -f --retry 5 -m 1200 -o "$o.zip" "$API/$a/download?include_annotation_type=GENOME_FASTA"
    unzip -p "$o.zip" 'ncbi_dataset/data/*/*.fna' > "$o.part"; rm "$o.zip"
    grep -q '^>' "$o.part" && mv "$o.part" "$o"
  done
  n=$(ls "$WORK"/genomes/extra/*.fa | wc -l); want=$(awk -F'\t' 'NR>1 && $5=="1"' "$Q/extra_strains.tsv" | wc -l)
  [ "$n" -eq "$want" ] || { log "ERROR: $n of $want extra genomes"; exit 1; }
  ( cd "$WORK" && sha256sum genomes/extra/*.fa ) > "$WORK/SHA256SUMS.extra"
  diff "$WORK/SHA256SUMS.extra" "$Q/SHA256SUMS.extra" || { log "ERROR: extra genomes differ from SHA256SUMS.extra"; exit 1; }
  done_stage extra_genomes
fi

# 2. pools: seed 2 only (seed-1 markers pre-set so simulate.sh skips them), real isolates and host blanks
for f in human__blank mouse__blank $(tail -n +2 "$P/strains.tsv" | cut -f1 | sed 's/$/__strain/') \
         $(awk -F'\t' '!/^#/ && $3=="off_panel"{print $1"__"$4}' "$G"); do
  [ -e "$WORK/stages/sim_${f}_s1.done" ] || echo skipped > "$WORK/stages/sim_${f}_s1.done"
done
stage 2a || bash "$P/simulate.sh" human
stage 2b || bash "$P/simulate.sh" mouse
stage 2c || bash "$P/simulate.sh" bacteria
real() {  # run name slice
  stage "real_$2" && return 0
  for try in 1 2 3; do
    python3 "$P/fetch_real.py" "$1" "$2" "$R" "$3" > "$WORK/logs/real_$2.log" 2>&1 && { done_stage "real_$2"; return 0; }
    sleep $((60 * try))
  done
  log "FAILED $2"; return 1
}
awk -F'\t' '!/^#/ && $3=="in_panel" && $11!="-" && $1!="name"{print $11"\t"$1"__real"}' "$G" |
  while IFS=$'\t' read -r run name; do real "$run" "$name" pool:1:20000; done
awk -F'\t' '!/^#/ && $1!="host"{print $3"\t"$1"__blank_"$2}' "$P/blanks.tsv" |
  while IFS=$'\t' read -r run name; do real "$run" "$name" blank:1:2000000; done

# 3. sets, built as finish_pools.sh builds them (L150, then the first 50 cycles), checked against SHA256SUMS.sets
S=$WORK/sets
if ! stage sets_all; then
  for m in 1 2; do
    for h in $HOSTS; do
      mv "$WORK/pools/${h}__blank_s2_R$m.fq.gz" "$S/L150/${h}__blank_s2_R$m.fq.gz" 2>/dev/null || true
      for f in "$R/${h}__blank_"*"__blank_R$m.fq.gz"; do
        [ -e "$f" ] || continue; b=$(basename "$f" "__blank_R$m.fq.gz"); mv "$f" "$S/L150/${b}_R$m.fq.gz"
      done
    done
    { cat "$WORK"/pools/*__{strain,congener,genus}_s2_R$m.fq.gz; cat "$R"/*__real__pool_R$m.fq.gz; } > "$S/L150/contam_s2_R$m.fq.gz"
  done
  for f in "$S"/L150/*.fq.gz; do seqkit subseq -r 1:50 "$f" -o "$S/L50/$(basename "$f")"; done
  ( cd "$S" && sha256sum L150/*.fq.gz L50/*.fq.gz ) > "$WORK/sets.sha256"
  join -j 2 <(sort -k2 "$WORK/sets.sha256") <(grep -v '/mix_' "$P/SHA256SUMS.sets" | grep -v '_s1_' | sort -k2) |
    awk '{print $1, ($2==$3 ? "same" : "DIFFERENT")}' | tee "$Q/sets_vs_benchmark.txt"
  [ "$(wc -l < "$Q/sets_vs_benchmark.txt")" -eq "$(ls "$S"/L*/*.fq.gz | wc -l)" ] || { log "ERROR: a set has no benchmark checksum"; exit 1; }
  rm -f "$WORK"/pools/*_s2_R?.fq.gz "$R"/*__real__pool_R?.fq.gz
  done_stage sets_all
fi

# 4. pangenomes (host-independent): each in-panel species' index genome plus its extra strains
if ! stage pan_genomes; then
  awk -F'\t' '$4=="in_panel"{print $1}' "$B/idx/human/panel.tsv" | while read -r n; do
    { cat "$WORK/genomes/index/$n.fa"
      awk -F'\t' -v n="$n" '$1==n && $5=="1"{print $2}' "$Q/extra_strains.tsv" | while read -r a; do
        sed "s/^>/>${a}_/" "$WORK/genomes/extra/$a.fa"; done; } > "$WORK/genomes/pan/$n.fa"
  done
  done_stage pan_genomes
fi
# panc: as pan, with Complete Genome and Chromosome extras only (README "Second extension")
if ! stage panc_genomes; then
  awk -F'\t' 'NR==FNR{if(FNR>1)lv[$2]=$3; next} FNR>1 && $5=="1" && (lv[$2]=="Complete Genome" || lv[$2]=="Chromosome"){print $1"\t"$2}' \
    "$P/strain_candidates.tsv" "$Q/extra_strains.tsv" > "$WORK/tmp/panc_extras.tsv"
  awk -F'\t' '$4=="in_panel"{print $1}' "$B/idx/human/panel.tsv" | while read -r n; do
    { cat "$WORK/genomes/index/$n.fa"
      awk -F'\t' -v n="$n" '$1==n{print $2}' "$WORK/tmp/panc_extras.tsv" | while read -r a; do
        sed "s/^>/>${a}_/" "$WORK/genomes/extra/$a.fa"; done; } > "$WORK/genomes/panc/$n.fa"
  done
  [ "$(wc -l < "$WORK/tmp/panc_extras.tsv")" -eq 466 ] || { log "ERROR: panc extras not 466"; exit 1; }
  done_stage panc_genomes
fi

# 5. per host: indexes (the benchmark's genome list, and one with each in-panel species as its pangenome), scans
for h in $HOSTS; do
  X=$WORK/idx/$h; mkdir -p "$X"
  awk -F'\t' -v w="$WORK" '{print $1 "\t" w "/genomes/index/" $1 ".fa" ($4=="in_panel" ? "\tBacteria" : "")}' \
    "$B/idx/$h/panel.tsv" > "$X/base.list"
  diff <(sed "s|$B/|$WORK/|" "$B/idx/$h/genomes.list") "$X/base.list" || { log "ERROR: $h base.list differs from the benchmark list"; exit 1; }
  awk -F'\t' -v w="$WORK" '{d = ($4=="in_panel") ? "pan" : "index"; print $1 "\t" w "/genomes/" d "/" $1 ".fa" ($4=="in_panel" ? "\tBacteria" : "")}' \
    "$B/idx/$h/panel.tsv" > "$X/pan.list"
  sed "s|/genomes/pan/|/genomes/panc/|" "$X/pan.list" > "$X/panc.list"
  cp "$B/idx/$h/bacteria.txt" "$B/idx/$h/panel_taxids.tsv" "$X/"
  for ix in base pan panc; do
    stage "build_${h}_$ix" && continue
    /usr/bin/time -v bycatch build "$X/$ix.list" --out "$X/$ix" --jobs 4 > "$X/$ix.log" 2> "$WORK/logs/build_${h}_$ix.time"
    du -cb "$X/$ix".{kmers,table,meta} | tail -1 | cut -f1 > "$X/$ix.bytes"
    done_stage "build_${h}_$ix"
  done
  sets="${h}__blank_s2 $(awk -F'\t' -v h="$h" '$1==h{printf "%s__blank_%s ", h, $2}' "$P/blanks.tsv") contam_s2"
  for L in 150 50; do
    for set in $sets; do
      C=$WORK/counts/L$L/$h/$set; mkdir -p "$C"
      for arm in default rescue mf0 pan panrescue panmf0 panc pancrescue grp pancgrp; do
        t=bycatch_$arm; [ -s "$C/$t.tsv" ] && continue
        ix=$X/base; [[ $arm == pan* ]] && ix=$X/pan; [[ $arm == panc* ]] && ix=$X/panc
        opt=(); [[ $arm == *rescue ]] && opt=(--rescue); [[ $arm == *mf0 ]] && opt=(--min-frac 0)
        bc=bycatch; [[ $arm == *grp ]] && { bc=$GF; opt=(--group-fallback); }
        /usr/bin/time -v "$bc" scan -i "$ix" --host "$h" --every 1 -t 16 "${opt[@]}" --reads "$WORK/tmp/$t.reads.tsv" \
          "$S/L$L/${set}_R1.fq.gz" "$S/L$L/${set}_R2.fq.gz" > "$WORK/logs/scan_L${L}_${h}_${set}_$t.report" \
          2> "$WORK/logs/scan_L${L}_${h}_${set}_$t.time"
        python3 "$F/calls.py" bycatch "$WORK/tmp/$t.reads.tsv" > "$C/$t.tsv.part"; rm "$WORK/tmp/$t.reads.tsv"
        mv "$C/$t.tsv.part" "$C/$t.tsv"
        log "L$L $h $set $t done"
      done
    done
  done
done

# 6. scores
python3 "$Q/score.py" "$Q/results"
python3 "$Q/score.py" --groups "$Q/results_groups"
done_stage posthoc_strains_ext3
