#!/bin/bash
# After run_tools.sh: score everything and copy what a rerun must reproduce into the repo.
#   bench/public/results/          scores.tsv, relatives.tsv, minimizers.tsv, minimizer_auc.tsv, versions.tsv
#   bench/public/<tier>/expected/<panel>/
#     counts/<tool>_<setting>.tsv  count tables (sylph/sourmash: their own output, paths removed)
#     bycatch_w*.report.tsv        bycatch scan reports
#     *_bycatch*_mqc.tsv           bycatch MultiQC custom content
#     fastqscreen/*_screen.txt     FastQ Screen summaries
#     multiqc/multiqc_general_stats.txt, multiqc_fastq_screen.txt, multiqc_bycatch*.txt  (MultiQC 1.35 data)
# Paths are removed from every copied file, so nothing local ends up in the repo.
source "$(dirname "$0")/common.sh"
R=$P/results; mkdir -p "$R"
python3 "$P/score_public.py" "$WORK" "$R"
strip() { sed -e "s#$WORK/##g" -e "s#$P/##g" -e "s#$HOME#~#g" "$@"; }

for t in tier1 tier2a tier2b tier2c; do
  for PN in A B; do
    O=$WORK/out/$t/$PN; C=$WORK/counts/$t/$PN; E=$P/$t/expected/$PN
    rm -rf "$E"; mkdir -p "$E/counts" "$E/fastqscreen"
    for f in "$C"/*.tsv; do strip "$f" > "$E/counts/$(basename "$f")"; done
    for d in "$O"/bycatch_w*; do
      w=$(basename "$d"); strip "$d/report.tsv" > "$E/$w.report.tsv"
      for m in "$d"/*_mqc.tsv; do strip "$m" > "$E/$(basename "$m" | sed "s/^$t/${t}_${PN}_${w#bycatch_}/")"; done
    done
    for s in "$O"/fastqscreen/*_screen.txt; do strip "$s" > "$E/fastqscreen/$(basename "$s")"; done
    # MultiQC on the bycatch custom content and FastQ Screen together
    M=$WORK/mqc/$t/$PN; rm -rf "$M"; mkdir -p "$M/in"
    cp "$E"/*_mqc.tsv "$M/in/"; cp "$E"/fastqscreen/*_screen.txt "$M/in/"
    multiqc -q -f -o "$M/out" "$M/in" > "$M/log" 2>&1
    mkdir -p "$E/multiqc"
    for f in "$M"/out/multiqc_data/multiqc_general_stats.txt "$M"/out/multiqc_data/multiqc_fastq_screen.txt \
             "$M"/out/multiqc_data/multiqc_*bycatch*.txt; do
      [ -s "$f" ] && strip "$f" > "$E/multiqc/$(basename "$f")"
    done
  done
done

{ printf 'tool\tversion\n'
  printf 'bycatch\t%s\n' "$(git -C "$P" log -1 --format=%h -- ../../src ../../Cargo.toml)"
  printf 'kraken2\t%s\n' "$(kraken2 --version | head -1 | awk '{print $NF}')"
  printf 'kun_peng\t%s\n' "$("$WORK/bin/kun_peng" --version | awk '{print $NF}')"
  printf 'deacon\t%s\n' "$("$WORK/bin/deacon" --version | awk '{print $NF}')"
  printf 'sylph\t%s\n' "$(sylph --version | awk '{print $NF}')"
  printf 'sourmash\t%s\n' "$(sourmash --version | awk '{print $NF}')"
  printf 'fastq_screen\t%s\n' "$("$WORK/env_fqs/bin/fastq_screen" --version | awk '{print $NF}')"
  printf 'bowtie2\t%s\n' "$("$WORK/env_fqs/bin/bowtie2" --version | head -1 | awk '{print $NF}')"
  printf 'bbmap\t%s\n' "$("$WORK/env_bbs/bin/bbversion.sh" 2>/dev/null || echo 40.06)"
  printf 'multiqc\t%s\n' "$(multiqc --version | awk '{print $NF}')"
} > "$R/versions.tsv"
log "expected outputs collected"
