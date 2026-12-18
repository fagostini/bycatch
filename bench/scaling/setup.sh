#!/bin/bash
# Stage 0: bycatch at this commit and the Kun-peng release binary into $WORK/bin, the NCBI taxdump; versions.tsv.
# The conda env ($WORK/env) is created first: conda env create -p $WORK/env -f env.yml (lock: env.lock.yml)
source "$(dirname "$0")/common.sh"
KP=v0.8.5
mkdir -p "$WORK/bin"
( cd "$P/../.." && cargo build --release -q ) && cp "$P/../../target/release/bycatch" "$WORK/bin/"
if [ ! -x "$WORK/bin/kun_peng" ]; then
  curl -sS -f -L -o "$WORK/bin/kun_peng" "https://github.com/eric9n/Kun-peng/releases/download/$KP/kun_peng-$KP-x86_64-unknown-linux-gnu"
  chmod +x "$WORK/bin/kun_peng"
fi
if [ ! -s "$WORK/taxdump/nodes.dmp" ]; then  # Kun-peng's taxonomy/ (nodes.dmp, names.dmp)
  mkdir -p "$WORK/taxdump"
  curl -sS -f --retry 5 https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz | tar -xz -C "$WORK/taxdump" nodes.dmp names.dmp
fi
{ printf 'tool\tversion\n'
  printf 'bycatch\t%s\n' "$(git -C "$P" rev-parse --short HEAD)"
  printf 'deacon\t%s\n' "$(deacon --version | awk '{print $2}')"
  printf 'kun_peng\t%s\n' "$(kun_peng --version | awk '{print $NF}')"
} > "$P/results/versions.tsv"
done_stage setup
