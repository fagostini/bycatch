# sourced by every bench/public script; WORK holds all large files (default /var/tmp/bench_public)
set -euo pipefail
P=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)        # bench/public
F=$(cd "$P/../fair" && pwd)                               # shared scorer, converters, mix.py
WORK=${WORK:-/var/tmp/bench_public}
mkdir -p "$WORK"/{stages,logs}
export PATH="$WORK/env/bin:$PATH"
G=$P/genomes.tsv
log() { echo "$(date +%T) $*"; }
# stage NAME: true when NAME is already done; done_stage NAME: mark it done
stage() { [ -e "$WORK/stages/$1.done" ]; }
done_stage() { date +%FT%T > "$WORK/stages/$1.done"; log "stage $1 done"; }
col() { awk -F'\t' -v c="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next} {print $1 "\t" $2 "\t" $k}' "$G"; }  # name role <col>
# panel B (relatives indexed): rows with an index_b become in_panel and use it as index
panel_b() { awk -F'\t' -v OFS='\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; print; next}
  $c["index_b"]!="-" {if ($c["role"]=="off_panel") $c["role"]="in_panel"; $c["index"]=$c["index_b"]} {print}' "$G"; }
