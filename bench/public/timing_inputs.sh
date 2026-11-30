#!/bin/bash
# Stage 7: inputs for the runtime benchmark (PROTOCOL.md "Runtime"). Never committed; delete after stage 8.
#   $WORK/sets/timing_L150, timing_L50: Tier 1 design, 10 M pairs, seed 9, 90 % host / 7 % / 3 %
#   $WORK/sets/timing_real: the whole Tier 2b host run SRR5584874 (HiSeq 4000, 2x50, 33.6 M pairs) with
#     the Tier 2b contaminant pools appended (1 % of the host pairs, split evenly over the five)
#   $WORK/sets/timing_small: the first 1,000 pairs of timing_L150 (startup and load cost)
# Each set gets public_R1.fastq.gz / public_R2.fastq.gz. Resumable per set.
source "$(dirname "$0")/common.sh"
N=10000000

for L in 150 50; do
  o=$WORK/sets/timing_L$L
  [ -s "$o/SHA256SUMS" ] || bash "$P/simulate_tier1.sh" $L 9 $N "$o" 0.07,0.03
  rm -rf "$WORK/pools/tier1_n$N"   # ART pools of this size are large and not needed again
done

o=$WORK/sets/timing_small; mkdir -p "$o"
for m in 1 2; do
  [ -s "$o/public_R$m.fastq.gz" ] || { zcat "$WORK/sets/timing_L150/public_R$m.fastq.gz" | head -n 4000 | gzip -1 > "$o/public_R$m.fastq.gz" || true; }
done

o=$WORK/sets/timing_real; mkdir -p "$o"
if [ ! -s "$o/public_R2.fastq.gz" ]; then
  run=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} $c["role"]=="host"{print $c["tier2b"]}' "$G")
  urls=$(curl -sS -f --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp" | tail -1 | cut -f2)
  for m in 1 2; do
    [ $m = 1 ] && u=${urls%%;*} || u=${urls##*;}
    for try in 1 2 3; do
      curl -sS -f --retry 5 -C - -o "$o/host_$m.fastq.gz" "https://$u" && gzip -t "$o/host_$m.fastq.gz" && break
      sleep 10
    done
  done
  # fallback: ENA refuses some files (HTTP 403); the same run comes from NCBI SRA with fasterq-dump
  if ! gzip -t "$o/host_1.fastq.gz" 2>/dev/null || ! gzip -t "$o/host_2.fastq.gz" 2>/dev/null; then
    log "ENA download failed; fetching $run from NCBI SRA"
    rm -f "$o"/host_?.fastq.gz; S=$WORK/env_sra/bin
    "$S/prefetch" --max-size u -O "$o/sra" "$run" > "$o/sra.log" 2>&1
    "$S/fasterq-dump" --split-files -e 16 -t "$o/tmp" -O "$o" "$o/sra/$run" >> "$o/sra.log" 2>&1
    for m in 1 2; do "$S/pigz" -1 -p 16 -c "$o/${run}_$m.fastq" > "$o/host_$m.fastq.gz"; rm "$o/${run}_$m.fastq"; done
    rm -rf "$o/sra" "$o/tmp"
    echo -e "source\tNCBI SRA (fasterq-dump)" > "$o/source.tsv"
  fi
  for m in 1 2; do gzip -t "$o/host_$m.fastq.gz" || { log "host mate $m: download failed"; exit 1; }; done
  pairs=$(( $(zcat "$o/host_1.fastq.gz" | wc -l) / 4 ))
  k=$(( pairs / 100 / 5 ))
  for m in 1 2; do  # gzip members concatenate into one valid gzip file
    cp "$o/host_$m.fastq.gz" "$o/public_R$m.part"
    for org in $(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} $c["tier2b"]!="-" && $c["role"]!="host"{print $1}' "$G"); do
      head -n $((k * 4)) "$WORK/pools/tier2b/${org}_L50_s2_$m.fq" | gzip -1
    done >> "$o/public_R$m.part"
    mv "$o/public_R$m.part" "$o/public_R$m.fastq.gz"
  done
  rm "$o/host_1.fastq.gz" "$o/host_2.fastq.gz"
  echo -e "host_pairs\t$pairs\ncontaminant_pairs_each\t$k" >> "$o/composition.tsv"
fi
for s in timing_L150 timing_L50 timing_small timing_real; do
  printf '%s\t%s pairs\t%s\n' "$s" "$(( $(zcat "$WORK/sets/$s/public_R1.fastq.gz" | wc -l) / 4 ))" "$(du -ch "$WORK/sets/$s"/public_R*.fastq.gz | tail -1 | cut -f1)"
done | tee "$WORK/sets/timing_summary.tsv"
log "timing inputs done"
