#!/bin/bash
# Stage 1b: indexed panel + Tier 1 assemblies (NCBI), ZymoBIOMICS references (Tier 2a filter), NCBI taxdump.
# Resumable: finished files are skipped, so rerunning only fetches what is missing.
source "$(dirname "$0")/common.sh"
mkdir -p "$WORK"/genomes/{index,index_b,tier1} "$WORK"/refs
fetch() {  # accession out.fa
  [ -s "$2" ] && return 0
  local tmp=$2.part
  if [[ $1 == GC[AF]_* ]]; then
    curl -sS -f --retry 5 -m 3600 -o "$tmp.zip" \
      "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$1/download?include_annotation_type=GENOME_FASTA"
    unzip -p "$tmp.zip" 'ncbi_dataset/data/*/*.fna' > "$tmp"; rm "$tmp.zip"
  else  # a single nucleotide record
    curl -sS -f --retry 5 -o "$tmp" \
      "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$1&rettype=fasta&retmode=text"
  fi
  grep -q '^>' "$tmp" && mv "$tmp" "$2"
  log "$1 -> $(basename "$2") $(grep -c '>' "$2") seqs $(grep -v '>' "$2" | tr -d '\n' | wc -c) bp"
}
while IFS=$'\t' read -r name role acc; do [ "$acc" = - ] || fetch "$acc" "$WORK/genomes/index/$name.fa"; done < <(col index)
while IFS=$'\t' read -r name role acc; do [ "$acc" = - ] || fetch "$acc" "$WORK/genomes/tier1/$name.fa"; done < <(col tier1)
# panel B: the relatives, indexed from other strains than the reads (Addendum A)
while IFS=$'\t' read -r name role acc; do
  [ "$acc" = - ] || [ "$role" != off_panel ] || fetch "$acc" "$WORK/genomes/index_b/$name.fa"
done < <(col index_b)
Z=$WORK/refs/ZymoBIOMICS.STD.refseq.v2.zip
[ -s "$Z" ] || curl -sS -f --retry 5 -o "$Z" https://s3.amazonaws.com/zymo-files/BioPool/ZymoBIOMICS.STD.refseq.v2.zip
if [ ! -s "$WORK/refs/taxdump/nodes.dmp" ]; then
  mkdir -p "$WORK/refs/taxdump"
  curl -sS -f --retry 5 -o "$WORK/refs/taxdump.tar.gz" https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
  tar -xzf "$WORK/refs/taxdump.tar.gz" -C "$WORK/refs/taxdump" nodes.dmp names.dmp; rm "$WORK/refs/taxdump.tar.gz"
fi
( cd "$WORK" && sha256sum genomes/index/*.fa genomes/index_b/*.fa genomes/tier1/*.fa refs/ZymoBIOMICS.STD.refseq.v2.zip ) > "$P/SHA256SUMS.refs"
done_stage download
