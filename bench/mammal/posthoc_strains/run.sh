#!/bin/bash
# Post-hoc strain test (README.md): human host, 2x150, seed-2 sets, four bycatch arms.
# Own work dir (WORK=/var/tmp/bench_mammal_ph) so the benchmark's stage markers stay untouched; the tool
# environments and the frozen bycatch binary are symlinked from /var/tmp/bench_mammal.
# Resumable: every step has a marker in $WORK/stages. Usage: run.sh
export WORK=/var/tmp/bench_mammal_ph
B=/var/tmp/bench_mammal
mkdir -p "$WORK"/{stages,logs,refs}
for d in env env_sim bin; do [ -e "$WORK/$d" ] || ln -s "$B/$d" "$WORK/$d"; done
source "$(dirname "$0")/../common.sh"
Q=$P/posthoc_strains
X=$WORK/idx/human; C=$WORK/counts/L150/human; S=$WORK/sets/L150; R=$WORK/pools/real
mkdir -p "$X" "$C" "$S" "$R" "$WORK/genomes/extra" "$WORK/genomes/pan" "$WORK/tmp"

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
  ( cd "$WORK" && sha256sum genomes/extra/*.fa ) > "$Q/SHA256SUMS.extra"
  done_stage extra_genomes
fi

# 2. pools: seed 2 only (seed-1 markers pre-set so simulate.sh skips them), real isolates and human blanks
for f in human__blank $(tail -n +2 "$P/strains.tsv" | cut -f1 | sed 's/$/__strain/') \
         $(awk -F'\t' '!/^#/ && $3=="off_panel"{print $1"__"$4}' "$G"); do
  [ -e "$WORK/stages/sim_${f}_s1.done" ] || echo skipped > "$WORK/stages/sim_${f}_s1.done"
done
stage 2a || bash "$P/simulate.sh" human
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
awk -F'\t' '$1=="human"{print $3"\t"$2}' "$P/blanks.tsv" |
  while IFS=$'\t' read -r run s; do real "$run" "human__blank_$s" blank:1:2000000; done

# 3. sets, built as finish_pools.sh builds them (same order), checked against SHA256SUMS.sets
if ! stage sets; then
  for m in 1 2; do
    mv "$WORK/pools/human__blank_s2_R$m.fq.gz" "$S/human__blank_s2_R$m.fq.gz" 2>/dev/null || true
    for s in HG001 HG002 HG005; do mv "$R/human__blank_${s}__blank_R$m.fq.gz" "$S/human__blank_${s}_R$m.fq.gz" 2>/dev/null || true; done
    { cat "$WORK"/pools/*__{strain,congener,genus}_s2_R$m.fq.gz; cat "$R"/*__real__pool_R$m.fq.gz; } > "$S/contam_s2_R$m.fq.gz"
  done
  ( cd "$WORK/sets" && sha256sum L150/*.fq.gz ) > "$WORK/sets.sha256"
  join -j 2 <(sort -k2 "$WORK/sets.sha256") <(grep ' L150/' "$P/SHA256SUMS.sets" | sort -k2) |
    awk '{print $1, ($2==$3 ? "same" : "DIFFERENT")}' | tee "$Q/sets_vs_benchmark.txt"
  rm -f "$WORK"/pools/*_s2_R?.fq.gz "$R"/*__real__pool_R?.fq.gz
  done_stage sets
fi

# 4. indexes: the benchmark's genome list, and one with each in-panel species as its pangenome
awk -F'\t' -v w="$WORK" '{print $1 "\t" w "/genomes/index/" $1 ".fa" ($4=="in_panel" ? "\tBacteria" : "")}' \
  "$B/idx/human/panel.tsv" > "$X/base.list"
diff <(sed "s|$B/|$WORK/|" "$B/idx/human/genomes.list") "$X/base.list" || { log "ERROR: base.list differs from the benchmark list"; exit 1; }
cp "$B/idx/human/bacteria.txt" "$B/idx/human/panel_taxids.tsv" "$X/"
if ! stage pan_genomes; then
  awk -F'\t' '$4=="in_panel"{print $1}' "$B/idx/human/panel.tsv" | while read -r n; do
    { cat "$WORK/genomes/index/$n.fa"
      awk -F'\t' -v n="$n" '$1==n && $5=="1"{print $2}' "$Q/extra_strains.tsv" | while read -r a; do
        sed "s/^>/>${a}_/" "$WORK/genomes/extra/$a.fa"; done; } > "$WORK/genomes/pan/$n.fa"
  done
  done_stage pan_genomes
fi
awk -F'\t' -v w="$WORK" '{d = ($4=="in_panel") ? "pan" : "index"; print $1 "\t" w "/genomes/" d "/" $1 ".fa" ($4=="in_panel" ? "\tBacteria" : "")}' \
  "$B/idx/human/panel.tsv" > "$X/pan.list"
for ix in base pan; do
  stage "build_$ix" && continue
  /usr/bin/time -v bycatch build "$X/$ix.list" --out "$X/$ix" --jobs 4 > "$X/$ix.log" 2> "$WORK/logs/build_$ix.time"
  du -cb "$X/$ix".{kmers,table,meta} | tail -1 | cut -f1 > "$X/$ix.bytes"
  done_stage "build_$ix"
done

# 5. scans: 4 arms x 5 sets; count tables as run_tools.sh writes them
for set in human__blank_s2 human__blank_HG001 human__blank_HG002 human__blank_HG005 contam_s2; do
  mkdir -p "$C/$set"
  for arm in default rescue pan panrescue; do
    t=bycatch_$arm; [ -s "$C/$set/$t.tsv" ] && continue
    ix=$X/base; [[ $arm == pan* ]] && ix=$X/pan
    opt=(); [[ $arm == *rescue ]] && opt=(--rescue)
    /usr/bin/time -v bycatch scan -i "$ix" --host human --every 1 -t 16 "${opt[@]}" --reads "$WORK/tmp/$t.reads.tsv" \
      "$S/${set}_R1.fq.gz" "$S/${set}_R2.fq.gz" > "$WORK/logs/scan_${set}_$t.report" 2> "$WORK/logs/scan_${set}_$t.time"
    python3 "$F/calls.py" bycatch "$WORK/tmp/$t.reads.tsv" > "$C/$set/$t.tsv.part"; rm "$WORK/tmp/$t.reads.tsv"
    mv "$C/$set/$t.tsv.part" "$C/$set/$t.tsv"
    log "$set $t done"
  done
done

# 6. scores
python3 "$Q/score.py" "$Q/results"
done_stage posthoc_strains
