#!/bin/bash
# Stage 1: every assembly in genomes.tsv (index, sim) and strains.tsv (strain rung), plus the NCBI
# taxdump. Hosts keep chromosomes (mitochondrion included), unlocalized and unplaced scaffolds (PROTOCOL.md "Hosts").
# Resumable: finished files are skipped. Writes SHA256SUMS.genomes.
source "$(dirname "$0")/common.sh"
mkdir -p "$WORK"/genomes/{index,sim,strain} "$WORK"/refs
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
while IFS=$'\t' read -r name role acc; do
  [ "$acc" = - ] && continue
  [ -s "$WORK/genomes/index/$name.fa" ] || fetch "$acc" "$WORK/genomes/index/$name.fa" $([ "$role" = host ] && echo primary)
done < <(col index)
while IFS=$'\t' read -r name role accs; do  # hosts may list two haplotypes: concatenated, record names prefixed
  [ "$accs" = - ] && continue
  out=$WORK/genomes/sim/$name.fa; [ -s "$out" ] && continue
  : > "$out.cat"
  for a in ${accs//,/ }; do fetch "$a" "$WORK/genomes/sim/$a.tmp.fa"; sed "s/^>/>${a}_/" "$WORK/genomes/sim/$a.tmp.fa" >> "$out.cat"; rm "$WORK/genomes/sim/$a.tmp.fa"; done
  mv "$out.cat" "$out"
done < <(col sim)
if [ -s "$P/strains.tsv" ]; then
  tail -n +2 "$P/strains.tsv" | while IFS=$'\t' read -r name acc ani; do
    [ -s "$WORK/genomes/strain/$name.fa" ] || fetch "$acc" "$WORK/genomes/strain/$name.fa"
  done
fi
if [ ! -s "$WORK/refs/taxdump/nodes.dmp" ]; then
  mkdir -p "$WORK/refs/taxdump"
  curl -sS -f --retry 5 -o "$WORK/refs/taxdump.tar.gz" https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
  tar -xzf "$WORK/refs/taxdump.tar.gz" -C "$WORK/refs/taxdump" nodes.dmp names.dmp; rm "$WORK/refs/taxdump.tar.gz"
fi
( cd "$WORK" && sha256sum genomes/index/*.fa genomes/sim/*.fa $(ls genomes/strain/*.fa 2>/dev/null) ) > "$P/SHA256SUMS.genomes"
if [ -s "$P/strains.tsv" ]; then done_stage download; fi
