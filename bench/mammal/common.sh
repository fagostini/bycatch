# sourced by every bench/mammal script; WORK holds all large files (default /var/tmp/bench_mammal)
set -euo pipefail
export LC_ALL=C   # decimal points in printf/bc/sort, whatever the user's locale
P=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)        # bench/mammal
F=$(cd "$P/../fair" && pwd)                               # shared converters, mix.py
WORK=${WORK:-/var/tmp/bench_mammal}
mkdir -p "$WORK"/{stages,logs}
export PATH="$WORK/bin:$WORK/env/bin:$PATH"
G=${G:-$P/genomes.tsv}   # bench/assays passes its own list for the human16s index
log() { echo "$(date +%T) $*"; }
# A step is done only when its marker exists; the marker is written last (PROTOCOL.md "Stages")
stage() { [ -e "$WORK/stages/$1.done" ]; }
done_stage() { date +%FT%T > "$WORK/stages/$1.done"; log "stage $1 done"; }
col() { awk -F'\t' -v c="$1" '/^#/{next} !h{for(i=1;i<=NF;i++) if($i==c) k=i; h=1; next} {print $1 "\t" $3 "\t" $k}' "$G"; }  # name role <col>
