#!/bin/bash
# Stage 0: the bench/mammal environments and tool versions (PROTOCOL.md "What is reused"), bycatch at this
# commit, Kun-peng 0.7.5, deacon 0.20.0 and the NCBI taxdump into $WORK. Writes results/versions.tsv.
source "$(dirname "$0")/common.sh"
KP=v0.7.5
[ -x "$WORK/env/bin/kraken2" ] || conda env create -q -p "$WORK/env" -f "$M/env.lock.yml"
[ -x "$WORK/env/bin/deacon" ] || conda install -q -y -p "$WORK/env" -c conda-forge -c bioconda deacon=0.20.0
[ -x "$WORK/env_fqs/bin/fastq_screen" ] || conda env create -q -p "$WORK/env_fqs" -f "$M/env_fqscreen.lock.yml"
[ -x "$WORK/env_bbs/bin/bbsplit.sh" ] || conda env create -q -p "$WORK/env_bbs" -f "$M/env_bbsplit.lock.yml"
( cd "$P/../.." && RUSTFLAGS="-C target-cpu=native" cargo build --release -q ) && cp "$P/../../target/release/bycatch" "$WORK/bin/"
if [ ! -x "$WORK/bin/kun_peng" ]; then
  curl -sS -f -L -o "$WORK/bin/kun_peng" "https://github.com/eric9n/Kun-peng/releases/download/$KP/kun_peng-$KP-x86_64-unknown-linux-gnu"
  chmod +x "$WORK/bin/kun_peng"
fi
if [ ! -s "$WORK/refs/taxdump/nodes.dmp" ]; then
  mkdir -p "$WORK/refs/taxdump"
  curl -sS -f --retry 5 https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz | tar -xz -C "$WORK/refs/taxdump"
fi
{ printf 'tool\tversion\n'
  printf 'bycatch\t%s\n' "$(git -C "$P" rev-parse --short HEAD)"
  printf 'kraken2\t%s\n' "$(kraken2 --version | awk 'NR==1{print $3}')"
  printf 'kun_peng\t%s\n' "$(kun_peng --version | awk '{print $NF}')"
  printf 'deacon\t%s\n' "$(deacon --version | awk '{print $2}')"
  printf 'sylph\t%s\n' "$(sylph --version | awk '{print $2}')"
  printf 'sourmash\t%s\n' "$(sourmash --version | awk '{print $2}')"
  printf 'fastq_screen\t%s\n' "$("$WORK/env_fqs/bin/fastq_screen" --version | awk '{print $NF}')"
  printf 'bbmap\t%s\n' "$("$WORK/env_bbs/bin/bbversion.sh" 2>/dev/null | tail -1)"
} > "$P/results/versions.tsv"
done_stage setup
