#!/bin/bash
# Stage 7a: BLAST check (PROTOCOL.md "BLAST check"; candidates and scoring in blast_check.py).
# Usage: blast_check.sh HOST      -> $WORK/blast/<host>/{candidates.tsv,query.fa,blast.tsv,blast_summary.tsv,blast_adjusted.tsv}
# R1 of each candidate pair goes to NCBI (blastn -remote, megablast, core_nt) in batches of 100 reads; each
# batch is resumable (b<i>.tsv kept once done). Only public reads are sent.
source "$(dirname "$0")/common.sh"
H=${1:?usage: blast_check.sh HOST}; D=$WORK/blast/$H; mkdir -p "$D/b"
[ -s "$D/query.fa" ] || python3 "$P/blast_check.py" pick "$H" "$D"
[ -e "$D/b/split.done" ] || { seqkit split2 -s 100 -O "$D/b" "$D/query.fa" 2> /dev/null; touch "$D/b/split.done"; }
for q in "$D"/b/query.part_*.fa; do
  o=${q%.fa}.tsv; [ -e "$o" ] && continue
  for try in 1 2 3; do
    if blastn -remote -task megablast -db core_nt -max_target_seqs 5 -query "$q" \
         -outfmt "6 qseqid sseqid pident length evalue bitscore staxids sskingdoms sscinames" > "$o.part" 2> "$o.log"; then
      mv "$o.part" "$o"; break; fi
    log "blast $(basename "$q") try $try failed: $(tail -1 "$o.log")"; sleep 300
  done
  [ -e "$o" ] || { log "ERROR: blast $(basename "$q") failed 3 times"; exit 1; }
  log "blast $H $(basename "$q") done"
done
cat "$D"/b/query.part_*.tsv > "$D/blast.tsv"
# post hoc: core_nt has no human/mouse reference genome; align no-hit reads to the host (bowtie2 index of FastQ Screen)
cut -f1 "$D/blast.tsv" | sort -u > "$D/hit.txt"
seqkit grep -v -f "$D/hit.txt" "$D/query.fa" > "$D/nohit.fa"
"$WORK/env_fqs/bin/bowtie2" -p 16 -f --no-unal --no-hd -x "$WORK/idx/$H/fqs/$H" -U "$D/nohit.fa" 2> "$D/nohit_bt2.log" | cut -f1 | sort -u > "$D/nohit_host.txt"
python3 "$P/blast_check.py" score "$H" "$D"
done_stage "7a_$H"
