#!/bin/bash
# Stages 3-5 unattended, in protocol order; each finished stage is skipped on a rerun.
# Needs stages 0-2 (setup.sh, download.sh, fetch_reads.sh). Log: $WORK/logs/run_all.log
source "$(dirname "$0")/common.sh"
for s in download reads setup; do stage $s || { log "ERROR: stage $s not done"; exit 1; }; done
for S in S0 S1 S2 S3; do stage build_$S || bash "$P/build_step.sh" $S; done
for set in rnaseq 16s; do stage scan_$set || bash "$P/scan_series.sh" $set; done
for S in S4 S5 S6 S7; do stage build_$S || bash "$P/build_step.sh" $S; done
cp "$TM"/hwinfo_*.tsv "$P/results/"
python3 -I "$P/summarize_scaling.py" "$TM" "$G" "$P/genome_sizes.tsv" "$P/reads.tsv" "$P/results"
done_stage summary
