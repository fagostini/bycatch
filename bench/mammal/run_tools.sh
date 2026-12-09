#!/bin/bash
# Stages 4-5: accuracy runs (PROTOCOL.md "Tools and commands", "Calls", "Tuning"). Not timed.
# Usage: run_tools.sh HOST LEN SET TOOL[:SETTING,...] ...
#   HOST human|mouse, LEN 150|50, SET a set under $WORK/sets/L<LEN>/ (e.g. human__blank_s1, contam_s1).
#   TOOL bycatch kraken2 kunpeng deacon bbsplit fqscreen sylph sourmash. Without :SETTINGS every
#   setting of the PROTOCOL.md tuning table runs (default first); e.g. kraken2:0,0.2 runs two.
# Per run: $WORK/out/L<LEN>/<HOST>/<SET>/<tool>_<setting>/  tool's sample-level output (reports)
#          $WORK/counts/L<LEN>/<HOST>/<SET>/<tool>_<setting>.tsv  count table (organism, call, pairs);
#          sylph and sourmash keep their profile/gather output there instead.
# A count table is written to .part and renamed last, so its presence marks the run done; reruns skip it.
# FastQ Screen (two confs, see fqs_confs) and BBSplit run on 1 M-pair chunks cut on the fly (per-chunk tables are summed; each
# chunk is resumable). Per-read outputs are deleted once the table is written.
source "$(dirname "$0")/common.sh"
FQS=$WORK/env_fqs/bin; BBS=$WORK/env_bbs/bin; CH=${CH:-1000000}
H=${1:?usage}; L=${2:?usage}; S=${3:?usage}; shift 3
X=$WORK/idx/$H; D=$WORK/sets/L$L
R1=$D/${S}_R1.fq.gz; R2=$D/${S}_R2.fq.gz; TR=$D/$S.truth
[ -s "$R1" ] && [ -s "$TR" ] || { log "ERROR: no set $S at L$L"; exit 1; }
O=$WORK/out/L$L/$H/$S; C=$WORK/counts/L$L/$H/$S; TMP=$WORK/tmp/L$L.$H.$S; mkdir -p "$O" "$C" "$TMP"
NP=$(awk '{s+=$2} END{print s}' "$TR")

defaults() { case $1 in
  bycatch) echo "default rescue mf0 mf0.3$([ "$L" = 50 ] && echo ' w11')" ;;
  kraken2|kunpeng) echo "0 0.05 0.1 0.2 0.5" ;;
  deacon) echo "2 1 3" ;;
  bbsplit) echo "0.76 0.90 0.97" ;;
  fqscreen) echo "default sens vsens" ;;
  sylph) echo "95 90" ;;
  sourmash) echo "50000 2000" ;;
  *) log "ERROR: unknown tool $1"; exit 1 ;; esac; }
# BLAST check (PROTOCOL.md): per-read calls of the real pools are kept (calls.py PER_READ): the real isolate
# pairs of contam_s2 and every pair of a real blank -> $O/<t>/reads.tsv.gz (read_id, call)
case $S in contam_s2) export PER_READ_MATCH=__real_ ;; *__blank_s[12]) unset PER_READ_MATCH ;; *__blank_*) export PER_READ_MATCH=. ;;
  *) unset PER_READ_MATCH ;; esac
pr() { [ -z "${PER_READ_MATCH:-}" ] && return 0; mkdir -p "$1"; rm -f "$1/reads.tsv"; export PER_READ=$1/reads.tsv; }
fin() {
  local f; f=$(find "$O/$1" -name reads.tsv 2>/dev/null | sort || true)  # sylph/sourmash: no $O/$1
  [ -n "$f" ] && { cat $f | gzip -1 > "$O/$1/reads.tsv.gz"; rm $f; }
  unset PER_READ; mv "$C/$1.tsv.part" "$C/$1.tsv"; log "$S L$L $H $1 done"; }
truth_of() {  # R1 file -> truth table of its pairs (all pairs of one organism share a class in $TR)
  zcat "$1" | awk 'NR%4==1{sub(/^@/,""); sub(/[ \t].*/,""); sub(/_[0-9]+$/,""); n[$0]++} END{for(k in n) print k"\t"n[k]}' |
    sort | awk -F'\t' -v OFS='\t' 'NR==FNR{c[$1]=$3; next} {print $1, $2, c[$1]}' "$TR" -
}
chunked() {  # tool setting runner: runs "runner DIR R1 R2 TRUTH" per 1 M-pair chunk into $C/<t>.chunks/
  local t=$1 run=$2 n i a b cd
  n=$(( (NP + CH - 1) / CH )); cd=$C/$t.chunks; mkdir -p "$cd"
  for ((i = 1; i <= n; i++)); do
    [ -s "$cd/$i.tsv" ] && continue
    a=$(( (i - 1) * CH + 1 )); b=$(( i * CH < NP ? i * CH : NP ))
    rm -rf "$TMP/$t"; mkdir -p "$TMP/$t"
    if [ "$n" = 1 ]; then ln -s "$R1" "$TMP/$t/c_R1.fq.gz"; ln -s "$R2" "$TMP/$t/c_R2.fq.gz"; else
      seqkit range -r $a:$b "$R1" -o "$TMP/$t/c_R1.fq.gz"; seqkit range -r $a:$b "$R2" -o "$TMP/$t/c_R2.fq.gz"; fi
    truth_of "$TMP/$t/c_R1.fq.gz" > "$TMP/$t/c.truth"
    mkdir -p "$O/$t/$i"; pr "$O/$t/$i"
    $run "$O/$t/$i" "$TMP/$t/c_R1.fq.gz" "$TMP/$t/c_R2.fq.gz" "$TMP/$t/c.truth" > "$cd/$i.tsv.part"
    mv "$cd/$i.tsv.part" "$cd/$i.tsv"; rm -rf "$TMP/$t"
  done
  cat "$cd"/*.tsv | awk -F'\t' -v OFS='\t' '{c[$1 "\t" $2] += $3} END{for (k in c) print k, c[k]}' | sort > "$C/$t.tsv.part"
  [ "$(awk '{s+=$3} END{print s}' "$C/$t.tsv.part")" = "$NP" ] || { log "ERROR: $t chunks do not sum to $NP pairs"; exit 1; }
  rm -rf "$cd"
}

# FastQ Screen takes at most 32 genomes (2 bits each in one 64-bit integer): the 47 run as conf a
# (host + the next 31, panel order) and conf b (the other 15); calls_fqscreen.py concatenates the codes.
fqs_confs() {
  local f=$X/fqs/fastq_screen.conf
  [ -s "$X/fqs/fastq_screen_b.conf" ] && return 0
  { grep -v '^DATABASE' "$f"; grep '^DATABASE' "$f" | head -32; } > "$X/fqs/fastq_screen_a.conf"
  { grep -v '^DATABASE' "$f"; grep '^DATABASE' "$f" | tail -n +33; } > "$X/fqs/fastq_screen_b.conf"
}
run_fqs() {  # dir R1 R2 truth; $FQ_OPTS from the setting
  local d=$1 p
  fqs_confs
  for p in a b; do
    mkdir -p "$d/$p"
    "$FQS/fastq_screen" --aligner bowtie2 --threads 16 --tag --force --conf "$X/fqs/fastq_screen_$p.conf" \
      ${FQ_OPTS:+--bowtie2 "$FQ_OPTS"} --outdir "$d/$p" "$2" "$3" > "$d/$p/log" 2>&1
  done
  python3 "$F/calls_fqscreen.py" "$(echo "$d"/a/c_R1*.tagged.fastq.gz),$(echo "$d"/b/c_R1*.tagged.fastq.gz)" \
    "$(echo "$d"/a/c_R2*.tagged.fastq.gz),$(echo "$d"/b/c_R2*.tagged.fastq.gz)" "$4" --bacteria "$X/bacteria.txt"
  rm -f "$d"/?/*.tagged.fastq.gz "$d"/?/*.html
}
run_bbs() {  # dir R1 R2 truth; $MINID from the setting
  local d=$1
  "$BBS/bbsplit.sh" -Xmx50g build=1 path="$X/bbs" in1="$2" in2="$3" basename="$d/bbs_%_#.fq" \
    outu1="$d/u_1.fq" outu2="$d/u_2.fq" ambiguous2=all minid=$MINID threads=16 refstats="$d/refstats.txt" > "$d/log" 2>&1
  python3 "$F/calls_bbsplit.py" "$d" "$4" --bacteria "$X/bacteria.txt"
  rm -f "$d"/bbs_*.fq "$d"/u_?.fq
}
names() { { grep '^>' "$1" || true; } | cut -c2- | cut -d' ' -f1 | sed 's|/[12]$||' | sort -u; }  # no reads kept: empty list

for arg in "$@"; do
  tool=${arg%%:*}; sets=$(defaults "$tool"); [[ $arg == *:* ]] && sets=${arg#*:} && sets=${sets//,/ }
  for s in $sets; do
    case $tool in
    bycatch)
      t=bycatch_$s; [ -s "$C/$t.tsv" ] && continue; mkdir -p "$O/$t"
      idx=$X/bc_w15; opt=()
      case $s in default) ;; rescue) opt=(--rescue) ;; mf*) opt=(--min-frac "${s#mf}") ;; w11) idx=$X/bc_w11 ;;
        *) log "ERROR: bycatch setting $s"; exit 1 ;; esac
      bycatch scan -i "$idx" --host "$H" --every 1 -t 16 "${opt[@]}" --reads "$TMP/$t.reads.tsv" \
        --mqc "$O/$t/$S" --name "$S" "$R1" "$R2" > "$O/$t/report.tsv" 2> "$O/$t/log"
      pr "$O/$t"
      python3 "$F/calls.py" bycatch "$TMP/$t.reads.tsv" > "$C/$t.tsv.part"; rm "$TMP/$t.reads.tsv"
      fin $t ;;
    kraken2)
      t=kraken2_c$s; [ -s "$C/$t.tsv" ] && continue; mkdir -p "$O/$t"
      kraken2 --db "$X/k2" --paired --threads 16 --confidence $s --report "$O/$t/kreport" --report-minimizer-data \
        --output "$TMP/$t.out" "$R1" "$R2" 2> "$O/$t/log"
      bracken -d "$X/k2" -i "$O/$t/kreport" -o "$O/$t/bracken.tsv" -w "$O/$t/bracken.kreport" -r $L -l S -t 10 \
        >> "$O/$t/log" 2>&1 || echo "bracken failed" >> "$O/$t/log"
      pr "$O/$t"
      python3 "$F/calls.py" kraken "$TMP/$t.out" "$X/taxmap.tsv" "$TR" > "$C/$t.tsv.part"; rm "$TMP/$t.out"
      fin $t ;;
    kunpeng)
      t=kunpeng_c$s; [ -s "$C/$t.tsv" ] && continue; mkdir -p "$O/$t"; rm -rf "$TMP/kp" "$TMP/kpc"; mkdir -p "$TMP/kpc"
      kun_peng classify -p 16 -T $s -P --db "$X/kp" --chunk-dir "$TMP/kpc" --output-dir "$TMP/kp" "$R1" "$R2" > "$O/$t/log" 2>&1
      cat "$TMP"/kp/output_*.txt > "$TMP/$t.out"; cp "$TMP"/kp/*.kreport2 "$O/$t/" 2>/dev/null || true
      pr "$O/$t"
      python3 "$F/calls.py" kraken "$TMP/$t.out" "$X/taxmap.tsv" "$TR" > "$C/$t.tsv.part"; rm -rf "$TMP/$t.out" "$TMP/kp" "$TMP/kpc"
      fin $t ;;
    deacon)
      t=deacon_a$s; [ -s "$C/$t.tsv" ] && continue; mkdir -p "$O/$t"; : > "$O/$t/log"
      for i in host contam; do
        deacon filter -q -t 16 -a $s -r 0.01 --discard-quality -o "$TMP/$i.fa" -O /dev/null "$X/dc/$i.idx" "$R1" "$R2" 2>> "$O/$t/log"
        names "$TMP/$i.fa" > "$TMP/$i.names"; rm "$TMP/$i.fa"
      done
      pr "$O/$t"
      python3 "$F/calls.py" deacon "$TMP/host.names" "$TMP/contam.names" "$TR" "$H" > "$C/$t.tsv.part"; rm "$TMP"/*.names
      fin $t ;;
    bbsplit)
      t=bbsplit_m$s; [ -s "$C/$t.tsv" ] && continue
      MINID=$s chunked $t run_bbs; fin $t ;;
    fqscreen)
      t=fqscreen_$s; [ -s "$C/$t.tsv" ] && continue
      case $s in default) o="" ;; sens) o="-D 15 -R 2 -N 0 -L 20 -i S,1,0.75" ;; vsens) o="-D 20 -R 3 -N 0 -L 20 -i S,1,0.50" ;;
        *) log "ERROR: fqscreen setting $s"; exit 1 ;; esac
      FQ_OPTS=$o chunked $t run_fqs; fin $t ;;
    sylph)
      t=sylph_m$s; [ -s "$C/$t.tsv" ] && continue; mkdir -p "$O/sylph"
      [ -n "$(ls "$O"/sylph/rd/*.sylsp 2>/dev/null)" ] || sylph sketch -t 16 -1 "$R1" -2 "$R2" -d "$O/sylph/rd" 2> "$O/sylph/sketch.log"
      timeout 3600 sylph profile -t 16 -m $s "$X/sylph.syldb" "$O"/sylph/rd/*.sylsp > "$C/$t.tsv.part" 2> "$O/sylph/m$s.log" \
        || { log "WARNING: sylph -m $s failed or hit 60 min"; echo "# failed or timeout" >> "$C/$t.tsv.part"; }
      fin $t ;;
    sourmash)
      t=sourmash_th$s; [ -s "$C/$t.tsv" ] && continue; mkdir -p "$O/sourmash"
      [ -s "$O/sourmash/reads.sig.zip" ] || sourmash sketch dna -p k=31,scaled=1000,abund --merge "$S" \
        -o "$O/sourmash/reads.sig.zip" "$R1" "$R2" 2> /dev/null
      sourmash gather --threshold-bp $s -o "$C/$t.tsv.part" "$O/sourmash/reads.sig.zip" "$X"/sm/*.sig.zip \
        > "$O/sourmash/th$s.log" 2>&1 || : > "$C/$t.tsv.part"   # no match above threshold: empty result
      [ -e "$C/$t.tsv.part" ] || : > "$C/$t.tsv.part"
      echo "# gather done" >> "$C/$t.tsv.part"; fin $t ;;
    *) log "ERROR: unknown tool $tool"; exit 1 ;;
    esac
  done
done
rmdir "$TMP" 2>/dev/null || true
