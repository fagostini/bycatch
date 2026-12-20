#!/bin/bash
# Stage 2: the human index (../mammal/genomes.tsv) in $WORK and the human16s index (genomes_human16s.tsv) in
# $WORK/w16, both by ../mammal/build_indexes.sh unchanged (PROTOCOL.md "What is reused", "Second index").
# w16 shares the environments, genomes, taxdump and sets through links, and the human bowtie2 index.
source "$(dirname "$0")/common.sh"
stage download || { log "ERROR: download.sh not done"; exit 1; }
STEPS="bycatch deacon sketches kraken2 bracken150 kunpeng bbsplit bt2panel bt2host"
need_gb /var/tmp 120
bash "$M/build_indexes.sh" human $STEPS
mkdir -p "$WORK/w16/idx/human/fqs" "$WORK/w16/stages"
for d in env env_fqs env_bbs bin genomes refs; do ln -sfn "$WORK/$d" "$WORK/w16/$d"; done
for f in "$WORK"/idx/human/fqs/human.*.bt2; do ln -sf "$f" "$WORK/w16/idx/human/fqs/"; done
cp "$WORK/stages/build_bt2host_human.done" "$WORK/w16/stages/"
WORK=$WORK/w16 G=$P/genomes_human16s.tsv bash "$M/build_indexes.sh" human $STEPS
done_stage build
