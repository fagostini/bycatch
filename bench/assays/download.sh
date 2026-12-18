#!/bin/bash
# Stage 1a: the index genomes of genomes_human16s.tsv (bench/mammal's genomes.tsv + 3 mock species) into
# $WORK/genomes/index, and checks them against bench/mammal's SHA256SUMS.genomes. fetch() is copied from
# ../mammal/download.sh (that script also fetches simulation and strain genomes, not needed here).
source "$(dirname "$0")/common.sh"
mkdir -p "$WORK/genomes/index"
API=https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession
fetch() {  # accession out.fa [primary]  (primary: chromosomes, unlocalized, unplaced; no alt loci or patches)
  local acc=$1 out=$2 tmp=$2.part
  if [[ $acc == GC[AF]_* ]]; then
    curl -sS -f --retry 5 -m 7200 -o "$tmp.zip" "$API/$acc/download?include_annotation_type=GENOME_FASTA,SEQUENCE_REPORT"
    if [ "${3:-}" = primary ]; then
      unzip -p "$tmp.zip" 'ncbi_dataset/data/*/sequence_report.jsonl' | python3 -c '
import json, sys
for l in sys.stdin:
    d = json.loads(l)
    # by role: the primary unit is "Primary Assembly" in GRCh38 but "C57BL/6J" in GRCm39
    if d.get("role") in ("assembled-molecule", "unlocalized-scaffold", "unplaced-scaffold"):
        print(d["refseqAccession"] if d.get("refseqAccession") else d["genbankAccession"])' > "$tmp.ids"
      unzip -p "$tmp.zip" 'ncbi_dataset/data/*/*.fna' | seqkit grep -f "$tmp.ids" > "$tmp"; rm "$tmp.ids"
    else
      unzip -p "$tmp.zip" 'ncbi_dataset/data/*/*.fna' > "$tmp"
    fi
    rm "$tmp.zip"
  else  # a single nucleotide record
    curl -sS -f --retry 5 -o "$tmp" \
      "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$acc&rettype=fasta&retmode=text"
  fi
  grep -q '^>' "$tmp" && mv "$tmp" "$out"
  log "$acc -> ${out#$WORK/} $(grep -c '>' "$out") seqs $(seqkit stats -T "$out" | awk 'NR==2{print $5}') bp"
}
awk -F'\t' '/^#/ || $1=="name"{next} ($3=="host" && $1=="human") || $3=="in_panel" || $3=="footnote" {print $1 "\t" $3 "\t" $7}' \
  "$P/genomes_human16s.tsv" | while IFS=$'\t' read -r name role acc; do
  [ -s "$WORK/genomes/index/$name.fa" ] || fetch "$acc" "$WORK/genomes/index/$name.fa" $([ "$role" = host ] && echo primary)
done
( cd "$WORK" && sha256sum genomes/index/*.fa ) > "$P/SHA256SUMS.genomes"
# same files as bench/mammal wherever both have them
join <(awk '{print $2 "\t" $1}' "$M/SHA256SUMS.genomes" | sort) <(awk '{print $2 "\t" $1}' "$P/SHA256SUMS.genomes" | sort) \
  | awk '$2 != $3 {print "differs from bench/mammal: " $1; bad=1} END{exit bad}'
done_stage download
