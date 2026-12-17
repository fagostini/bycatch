#!/bin/bash
# Stage 2: the base read files of each set, from NCBI SRA (prefetch + fasterq-dump; ENA served under
# 1 MB/s with dropped connections on 2026-12-17), recompressed with pigz -6 so every input has the same
# gzip settings. The run list comes from the ENA portal, sorted by accession.
#   $WORK/reads/<set>/base_R{1,2}.fastq.gz   B pairs (reads.tsv)
#   $WORK/reads/<set>/cut<N>_R{1,2}.fastq.gz the first N pairs, for every N < B in the series and
#                                            every remainder N mod B (see stream.sh)
#   $WORK/reads/<set>/t1k_R{1,2}.fastq.gz    the first 1,000 pairs (startup cost)
# Raw downloads are deleted at the end; SHA256SUMS.reads covers the files above. Resumable per run.
source "$(dirname "$0")/common.sh"
SERIES="10000000 30000000 100000000 300000000 1000000000"
get() {  # run dir: dir/run_1.fastq, dir/run_2.fastq
  [ -s "$2/$1.ok" ] && return 0
  prefetch -q --max-size u -O "$2/sra" "$1" > /dev/null
  fasterq-dump -q --split-files -e 8 -t "$2/tmp" -O "$2" "$2/sra/$1"
  rm -rf "$2/sra/$1" "$2/tmp"; echo ok > "$2/$1.ok"
}
cut_pairs() {  # in_prefix out_prefix n: the first n pairs of in_R{1,2}, recompressed
  for m in 1 2; do zcat $1_R$m.fastq.gz 2>/dev/null | head -n $(($3 * 4)) | pigz -6 -p 8 > "$2_R$m.part" & done; wait
  for m in 1 2; do mv "$2_R$m.part" "$2_R$m.fastq.gz"; done
}
while IFS=$'\t' read -r set acc B what; do
  D=$WORK/reads/$set; mkdir -p "$D/raw"
  if [ ! -s "$D/base_R2.fastq.gz" ]; then
    curl -sS -f --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$acc&result=read_run&fields=run_accession&limit=0" \
      | awk -F'\t' 'NR>1{print $1}' | sort > "$D/runs.tsv"
    while read -r run; do get "$run" "$D/raw" < /dev/null; done < "$D/runs.tsv"
    # raw/ files in accession order; a run's R1 and R2 are read in step
    R=$(cut -f1 "$D/runs.tsv" | tr '\n' ' ')
    for m in 1 2; do
      (for r in $R; do cat "$D/raw/${r}_$m.fastq"; done | head -n $((B * 4)) | pigz -6 -p 8 > "$D/base_R$m.part") &
    done; wait
    n1=$(( $(zcat "$D/base_R1.part" | wc -l) / 4 )); n2=$(( $(zcat "$D/base_R2.part" | wc -l) / 4 ))
    [ "$n1" = "$B" ] && [ "$n2" = "$B" ] || { log "ERROR $set: base has $n1 / $n2 pairs, expected $B"; exit 1; }
    for m in 1 2; do mv "$D/base_R$m.part" "$D/base_R$m.fastq.gz"; done
    rm -rf "$D/raw"
  fi
  for N in $SERIES 1000; do
    r=$(( N % B )); [ "$N" = 1000 ] && name=t1k || name=cut$r
    [ "$r" = 0 ] || [ -s "$D/${name}_R2.fastq.gz" ] || cut_pairs "$D/base" "$D/$name" "$r"
  done
  log "$set ready: $(ls "$D" | tr '\n' ' ')"
done < <(grep -v '^#' "$P/reads.tsv")
( cd "$WORK/reads" && sha256sum */*.fastq.gz ) > "$P/SHA256SUMS.reads"
done_stage reads
