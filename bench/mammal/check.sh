#!/bin/bash
# Quick regression check: rebuild bycatch and its window-15 index for each host from the public genomes, scan
# the committed check sets at the default setting, and compare with check/expected/. Needs cargo, python3,
# seqkit and curl (env.yml). The other tools are not rerun here (their indexes take hours); run_tools.sh reruns them.
# Usage: check.sh          compare; exit 0 = every file matches
#        check.sh make     (maintainers) rebuild check/<host>_R{1,2}.fq.gz from $WORK sets and pools, and
#                          rewrite check/expected/ and check/SHA256SUMS
# Check sets, per host, 2x150: the first 19,000 pairs of mix_<host>_r1_0 (real blank 1, no spike) and the first
# 1,000 pairs of the R. pickettii real isolate pool (rpickettii__real__pool). All public, open-access reads.
source "$(dirname "$0")/common.sh"
MODE=${1:-check}; D=$P/check; C=$WORK/check; rm -rf "$C"; mkdir -p "$C" "$D/expected"
fail=0
bad() { log "MISMATCH $*"; fail=1; }

# 1. inputs
if [ "$MODE" = make ]; then
  for h in human mouse; do for m in 1 2; do
    { seqkit head -n 19000 "$WORK/sets/L150/mix_${h}_r1_0_R$m.fq.gz"
      seqkit head -n 1000 "$WORK/pools/real/rpickettii__real__pool_R$m.fq.gz"; } 2> /dev/null | gzip -n > "$D/${h}_R$m.fq.gz"
  done; done
  ( cd "$D" && sha256sum human_R?.fq.gz mouse_R?.fq.gz > SHA256SUMS )
else
  ( cd "$D" && sha256sum -c --quiet SHA256SUMS ) || bad "check/SHA256SUMS"
fi
ls "$WORK"/genomes/index/*.fa > /dev/null 2>&1 || bash "$P/download.sh"
( cd "$WORK" && grep ' genomes/index/' "$P/SHA256SUMS.genomes" | sha256sum -c --quiet ) || bad "genomes SHA256SUMS.genomes"

# 2. bycatch at this commit
CARGO_TARGET_DIR=$WORK/target cargo build --release --quiet --manifest-path "$P/../../Cargo.toml"
BC=$WORK/target/release/bycatch

# 3. index (as build_indexes.sh), scan (as run_tools.sh, default setting), compare
for h in human mouse; do
  awk -F'\t' -v h="$h" -v w="$WORK" '/^#/ || $1=="name"{next} ($3=="host" && $1==h) || $3=="in_panel" || $3=="footnote" {
    print $1 "\t" w "/genomes/index/" $1 ".fa" ($3=="in_panel" ? "\tBacteria" : "")}' "$G" > "$C/$h.list"
  "$BC" build "$C/$h.list" --out "$C/${h}_w15" --jobs 4 --window 15 > "$C/build_$h.log" 2>&1
  "$BC" scan -i "$C/${h}_w15" --host "$h" --every 1 -t 16 --reads "$C/$h.reads.tsv" \
    "$D/${h}_R1.fq.gz" "$D/${h}_R2.fq.gz" > "$C/${h}_report.tsv" 2> "$C/scan_$h.log"
  python3 "$F/calls.py" bycatch "$C/$h.reads.tsv" > "$C/${h}_counts.tsv"
  for f in report counts; do
    if [ "$MODE" = make ]; then cp "$C/${h}_$f.tsv" "$D/expected/"
    else cmp -s "$C/${h}_$f.tsv" "$D/expected/${h}_$f.tsv" || { bad "$h $f"; diff "$C/${h}_$f.tsv" "$D/expected/${h}_$f.tsv" | head -5 || true; }; fi
  done
  log "$h checked"
done

[ $fail = 0 ] && { log "check passed ($MODE)"; rm -rf "$C"; } || { log "check FAILED (work files kept in $C)"; exit 1; }
