#!/bin/bash
# Fallback for a run ENA would not serve after fetch_reads.sh's retries: the same run from NCBI SRA
# (prefetch + fasterq-dump, sra-tools in its own env), then ../mammal/fetch_real.py's fetch() on the local
# files with the same name and slices. Same reads, other mirror. Usage: sra_fallback.sh RUN NAME SLICES
source "$(dirname "$0")/common.sh"
RUN=$1 NAME=$2 SLICES=$3
stage "fetch_$NAME" && { log "$NAME already fetched"; exit 0; }
[ -x "$WORK/env_sra/bin/fasterq-dump" ] || conda create -q -y -p "$WORK/env_sra" -c conda-forge -c bioconda sra-tools > /dev/null
T=$WORK/tmp/sra_$RUN; rm -rf "$T"; mkdir -p "$T"
"$WORK/env_sra/bin/prefetch" -q -O "$T" "$RUN"
"$WORK/env_sra/bin/fasterq-dump" -q --split-files -e 8 -t "$T/tmp" -O "$T" "$T/$RUN"
python3 -c 'import sys; sys.path.insert(0, sys.argv[1]); import fetch_real as f
print(f.fetch(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], f.parse(sys.argv[6])))' \
  "$M" "$T/${RUN}_1.fastq" "$T/${RUN}_2.fastq" "$NAME" "$DATA/pools" "$SLICES" > "$WORK/logs/fetch_$NAME.log" 2>&1
printf '%s\t%s\tNCBI SRA (%s)\n' "$NAME" "$RUN" "$("$WORK/env_sra/bin/fasterq-dump" --version | awk 'NF{print $NF; exit}')" >> "$P/fetch_sources.tsv"
rm -rf "$T"
done_stage "fetch_$NAME"
