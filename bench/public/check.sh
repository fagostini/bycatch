#!/bin/bash
# Quick regression check: rebuild bycatch and its panel A/B indexes from the public genomes, scan the
# committed sets, and compare with <tier>/expected/<panel>/. Needs cargo, python3, curl; MultiQC is used
# when it is on PATH (env.yml). The other tools are checked by run_tools.sh + collect_expected.sh.
# Usage: check.sh [tier1 tier2a tier2b tier2c]     (default: all four)    Exit 0 = every file matches.
# shortcut: FastQ Screen and the other tools are not rerun here (bowtie2 indexes take ~10 min); their
# committed outputs only feed MultiQC. Run run_tools.sh for a full rerun.
source "$(dirname "$0")/common.sh"
C=$WORK/check; rm -rf "$C"; mkdir -p "$C"
host=$(awk -F'\t' 'NR>1 && $2=="host"{print $1}' "$G")
fail=0
bad() { log "MISMATCH $*"; fail=1; }

# 1. inputs: committed sets and the genomes they are scored against
for t in ${@:-tier1 tier2a tier2b tier2c}; do
  ( cd "$P/$t/data" && sha256sum -c --quiet SHA256SUMS ) || bad "$t/data SHA256SUMS"
done
ls "$WORK"/genomes/index/*.fa > /dev/null 2>&1 && ls "$WORK"/genomes/index_b/*.fa > /dev/null 2>&1 \
  || bash "$P/download.sh"
( cd "$WORK" && grep -E ' genomes/index(_b)?/' "$P/SHA256SUMS.refs" | sha256sum -c --quiet ) || bad "panel genomes SHA256SUMS.refs"

# 2. bycatch at this commit
CARGO_TARGET_DIR=$WORK/target cargo build --release --quiet --manifest-path "$P/../../Cargo.toml"
BC=$WORK/target/release/bycatch

# 3. indexes (window 15 and 11) for panel A and panel B, as build_indexes.sh
for PN in A B; do
  g=$G; [ $PN = B ] && { g=$C/genomes_B.tsv; panel_b > "$g"; }
  awk -F'\t' -v w="$WORK" -v p=$PN 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}
    $c["role"]!="off_panel" {d = (p=="B" && $c["relative_of"]!="-") ? "index_b" : "index"
      print $c["name"] "\t" w "/genomes/" d "/" $c["name"] ".fa"}' "$g" > "$C/genomes_$PN.list"
  for w in 15 11; do
    "$BC" build "$C/genomes_$PN.list" --out "$C/${PN}_w$w" --jobs 4 --window $w > "$C/build_${PN}_w$w.log" 2>&1
  done
done

# 4. scan and compare (paths stripped as in collect_expected.sh)
strip() { sed -e "s#$WORK/##g" -e "s#$P/##g" -e "s#$HOME#~#g" "$@"; }
same() { cmp -s <(strip "$1") "$2" || { bad "$2"; diff <(strip "$1") "$2" | head -5 || true; }; }
for t in ${@:-tier1 tier2a tier2b tier2c}; do
  D=$P/$t/data
  for PN in A B; do
    E=$P/$t/expected/$PN; O=$C/out/$t/$PN; mkdir -p "$O"
    for r in "$E"/bycatch_w*.report.tsv; do
      w=$(basename "$r" .report.tsv); w=${w#bycatch_w}
      "$BC" scan -i "$C/${PN}_w$w" --host "$host" --every 1 -t 16 --reads "$O/reads_w$w.tsv" \
        --mqc "$O/$t" --name "${t}_${PN}_w$w" "$D/public_R1.fastq.gz" "$D/public_R2.fastq.gz" \
        > "$O/report_w$w.tsv" 2> "$O/log_w$w"
      same "$O/report_w$w.tsv" "$r"
      python3 "$F/calls.py" bycatch "$O/reads_w$w.tsv" > "$O/counts_w$w.tsv"
      same "$O/counts_w$w.tsv" "$E/counts/bycatch_w$w.tsv"
      for m in "$O/${t}"_*mqc.tsv; do
        same "$m" "$E/$(basename "$m" | sed "s/^$t/${t}_${PN}_w$w/")"
      done
      rm "$O/reads_w$w.tsv" "$O/${t}"_*mqc.tsv
    done
    # MultiQC: the committed bycatch custom content and FastQ Screen summaries in one report
    if command -v multiqc > /dev/null; then
      M=$O/mqc; mkdir -p "$M/in"; cp "$E"/*_mqc.tsv "$E"/fastqscreen/*_screen.txt "$M/in/"
      multiqc -q -f -o "$M/out" "$M/in" > "$M/log" 2>&1
      for f in "$E"/multiqc/*.txt; do same "$M/out/multiqc_data/$(basename "$f")" "$f"; done
    fi
  done
  log "$t checked"
done

[ $fail = 0 ] && { log "check passed: every file matches"; rm -rf "$C"; } || { log "check FAILED (work files kept in $C)"; exit 1; }
