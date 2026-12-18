#!/bin/bash
# Stage 1: every assembly in genomes.tsv, gzipped, to $WORK/genomes/<name>.fa.gz. Eukaryotes keep
# chromosomes, unlocalized and unplaced scaffolds (no alt loci or patches), as in bench/mammal.
# Resumable: finished files are skipped. Writes genome_sizes.tsv and SHA256SUMS.genomes (of the gz files).
source "$(dirname "$0")/common.sh"
mkdir -p "$WORK/genomes"
API=https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession
fetch() {  # accession out.fa.gz primary(0|1)
  local acc=$1 out=$2 tmp=$2.part
  if [[ $acc == GC[AF]_* ]]; then
    curl -sS -f --retry 5 -m 7200 -o "$tmp.zip" "$API/$acc/download?include_annotation_type=GENOME_FASTA,SEQUENCE_REPORT"
    if [ "$3" = 1 ]; then
      unzip -p "$tmp.zip" 'ncbi_dataset/data/*/sequence_report.jsonl' | python3 -I -c '
import json, sys
for l in sys.stdin:
    d = json.loads(l)
    if d.get("role") in ("assembled-molecule", "unlocalized-scaffold", "unplaced-scaffold"):
        print(d["refseqAccession"] if d.get("refseqAccession") else d["genbankAccession"])' > "$tmp.ids"
      unzip -p "$tmp.zip" 'ncbi_dataset/data/*/*.fna' | seqkit grep -f "$tmp.ids" | pigz -p 8 > "$tmp"; rm "$tmp.ids"
    else
      unzip -p "$tmp.zip" 'ncbi_dataset/data/*/*.fna' | pigz -p 8 > "$tmp"
    fi
    rm "$tmp.zip"
  else  # a single nucleotide record
    curl -sS -f --retry 5 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$acc&rettype=fasta&retmode=text" | pigz > "$tmp"
  fi
  [ "$(zcat "$tmp" | head -c1)" = ">" ] && mv "$tmp" "$out"
  log "$acc -> $(basename "$out") $(du -h "$out" | cut -f1)"
}
while IFS=$'\t' read -r name step acc; do
  out=$WORK/genomes/$name.fa.gz
  [ -s "$out" ] && continue
  [ "$(free_gb)" -gt 60 ] || { log "ERROR: under 60 GB free, stopping"; exit 1; }
  fetch "$acc" "$out" "$([ "$step" = S0 ] && echo 0 || echo 1)"
done < <(awk -F'\t' 'NR>1{print $1 "\t" $2 "\t" $3}' "$G")
cd "$WORK/genomes"
seqkit stats -T -j 8 $(awk -F'\t' 'NR>1{print $1 ".fa.gz"}' "$G") | awk -F'\t' 'NR==1{print "name\tseqs\tbp"; next} {sub(/\.fa\.gz$/,"",$1); print $1 "\t" $4 "\t" $5}' > "$P/genome_sizes.tsv"
sha256sum $(awk -F'\t' 'NR>1{print $1 ".fa.gz"}' "$G") > "$P/SHA256SUMS.genomes"
done_stage download
