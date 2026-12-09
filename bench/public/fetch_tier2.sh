#!/bin/bash
# Stage 3: Tier 2a. Real HiSeq 1500 2x101 reads of the ZymoBIOMICS isolates (ENA PRJEB29504).
# 1. stream the first HEAD pairs of each run (host 300,000, others 200,000; whole runs are 1-3 GB)
# 2. keep pairs mapping concordantly, MAPQ >= 10 on both mates, to the isolate's own Zymo reference
#    (removes the run's own contamination and index-hopped reads, so the source label is the truth)
# 3. mix.py --no-damage --provenance -> tier2a/data (20,000 pairs, committed) and the low-level set
# Resumable: each organism's pool is skipped once its .done file exists.
source "$(dirname "$0")/common.sh"
POOLS=$WORK/pools/tier2a; RAW=$WORK/raw/tier2a; Z=$WORK/refs/zymo
mkdir -p "$POOLS" "$RAW" "$Z"
L=101; SEED=2

# genomes.tsv name -> file in ZymoBIOMICS.STD.refseq.v2.zip
declare -A ZYMO=([yeast]=Saccharomyces_cerevisiae_draft_genome [ecoli]=Escherichia_coli_complete_genome
  [bsubtilis]=Bacillus_subtilis_complete_genome [saureus]=Staphylococcus_aureus_complete_genome
  [efaecalis]=Enterococcus_faecalis_complete_genome [lmono]=Listeria_monocytogenes_complete_genome
  [senterica]=Salmonella_enterica_complete_genome [paeruginosa]=Pseudomonas_aeruginosa_complete_genome)

pool() {  # org run
  local org=$1 run=$2 out=$POOLS/${1}_L${L}_s${SEED}
  [ -s "$out.done" ] && return 0
  local head=200000; [ "$org" = yeast ] && head=300000
  local d=$RAW/$org; mkdir -p "$d"
  # ENA file URLs for this run (fastq_ftp: R1;R2)
  local urls; urls=$(curl -sS -f --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp" | tail -1 | cut -f2)
  local u1=${urls%%;*} u2=${urls##*;}
  for m in 1 2; do
    local u; [ $m = 1 ] && u=$u1 || u=$u2
    if [ "$(wc -l < "$d/${m}.fq" 2>/dev/null || echo 0)" -ne $((head * 4)) ]; then
      # head closes the pipe early, so curl/gzip exit non-zero: check the line count instead
      { curl -sS --retry 5 "https://$u" | gzip -dc | head -n $((head * 4)) > "$d/${m}.fq"; } 2>/dev/null || true
      [ "$(wc -l < "$d/${m}.fq")" -eq $((head * 4)) ] || { log "$org $run mate $m: short download"; exit 1; }
    fi
  done
  [ -s "$Z/$org.fa" ] || unzip -p "$WORK/refs/ZymoBIOMICS.STD.refseq.v2.zip" \
      "ZymoBIOMICS.STD.refseq.v2/Genomes/${ZYMO[$org]}.fasta" > "$Z/$org.fa"
  [ -s "$Z/$org.1.bt2" ] || bowtie2-build -q --threads 16 "$Z/$org.fa" "$Z/$org"
  # concordant (-f 2), primary, MAPQ >= 10, both mates present -> names to keep
  bowtie2 --end-to-end -p 16 --no-unal -x "$Z/$org" -1 "$d/1.fq" -2 "$d/2.fq" 2> "$d/bowtie2.log" \
    | samtools view -f 2 -F 0x900 -q 10 - | cut -f1 | sort | uniq -c | awk '$1==2{print $2}' > "$d/keep.txt"
  # keep input order: filter the FASTQ by name
  for m in 1 2; do
    awk 'NR==FNR{k[$1]; next} FNR%4==1{split(substr($1,2),a,"/"); p=(a[1] in k)} p' "$d/keep.txt" "$d/${m}.fq" > "${out}_${m}.fq"
  done
  local kept=$(( $(wc -l < "${out}_1.fq") / 4 ))
  echo "$org $run head=$head kept=$kept ($(awk -v k=$kept -v h=$head 'BEGIN{printf "%.1f", 100*k/h}') %)" > "$out.done"
  log "$(cat "$out.done")"
}

while IFS=$'\t' read -r org role run; do [ "$run" = - ] || pool "$org" "$run"; done < <(col tier2a)

mixset() {  # out_dir pairs fractions
  mkdir -p "$1"
  python3 "$F/mix.py" $L $SEED public "$1/public" --pools "$POOLS" --panel "$G" --tier 2a --mix "$2,$3" \
    --no-damage --provenance
  mv "$1/public_R1.fq.gz" "$1/public_R1.fastq.gz"; mv "$1/public_R2.fq.gz" "$1/public_R2.fastq.gz"
  mv "$1/public.truth" "$1/truth.tsv"; gzip -nf "$1/public.provenance"; mv "$1/public.provenance.gz" "$1/provenance.tsv.gz"
  ( cd "$1" && sha256sum public_R1.fastq.gz public_R2.fastq.gz truth.tsv provenance.tsv.gz > SHA256SUMS )
}
mixset "${OUT:-$P/tier2a/data}" 20000 0.07,0.03
mixset "${OUT_LOW:-$WORK/sets/tier2a_low}" 200000 0.0007,0.0003
mkdir -p "$P/tier2a/low"; cp "${OUT_LOW:-$WORK/sets/tier2a_low}/SHA256SUMS" "$P/tier2a/low/SHA256SUMS"
log "tier2a done"
