#!/bin/bash
# Stage 1c: SortMeRNA 4.3.4's default rRNA database (for the rRNA split, PROTOCOL.md "Metrics" 5), then
# make_sets.py; writes SHA256SUMS.sets. Needs fetch_reads.sh done.
source "$(dirname "$0")/common.sh"
stage fetch || { log "ERROR: fetch_reads.sh not done"; exit 1; }
R=$WORK/refs/sortmerna; mkdir -p "$R"
if [ ! -s "$R/smr_v4.3_default_db.fasta" ]; then
  curl -sS -f -L --retry 5 https://github.com/sortmerna/sortmerna/releases/download/v4.3.4/database.tar.gz | tar -xz -C "$R"
  find "$R" -name smr_v4.3_default_db.fasta -exec mv {} "$R/" \;
fi
need_gb "$DATA" 20
RRNA_REF=$R/smr_v4.3_default_db.fasta python3 "$P/make_sets.py"
( cd "$DATA/sets/L150" && sha256sum ./*.fq.gz ) | sed 's| \./| |' > "$P/SHA256SUMS.sets"
rm -rf "$DATA/pools"   # every set is built; the pools are no longer needed
done_stage sets
