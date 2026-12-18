# sourced by every bench/assays script. WORK: indexes, scratch, counts (internal disk, default
# /var/tmp/bench_assays). DATA: downloads, pools and sets (an external drive); set it at run time.
set -euo pipefail
export LC_ALL=C
P=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)        # bench/assays
M=$(cd "$P/../mammal" && pwd)                            # reused scripts
export WORK=${WORK:-/var/tmp/bench_assays}
export DATA=${DATA:?set DATA to the folder for downloads and sets (PROTOCOL.md "Storage")}
mkdir -p "$WORK"/{stages,logs,bin} "$DATA"
export PATH="$WORK/bin:$WORK/env/bin:$PATH"
log() { echo "$(date +%T) $*"; }
stage() { [ -e "$WORK/stages/$1.done" ]; }
done_stage() { date +%FT%T > "$WORK/stages/$1.done"; log "stage $1 done"; }
free_gb() { df -B1G --output=avail "$1" | tail -1 | tr -d ' '; }
need_gb() { [ "$(free_gb "$1")" -ge "$2" ] || { log "ERROR: $1 has $(free_gb "$1") GB free, need $2"; exit 1; }; }
