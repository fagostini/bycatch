#!/bin/bash
# Stage 6: accuracy runs (PROTOCOL.md, Addenda A and B). Usage: run_tools.sh [set ...]
# Sets: tier1 tier2a tier2b tier2c (committed, 20,000 pairs) and <tier>_low (200,000 pairs,
# Kraken2 and bycatch only). Every set runs against panel A and panel B.
# Per run: $WORK/out/<set>/<panel>/<tool>_<setting>/ (tool output) and
#          $WORK/counts/<set>/<panel>/<tool>_<setting>.tsv (count table, bench/fair/calls*.py).
# Resumable: a finished count table is skipped. Accuracy only: these runs are not timed.
source "$(dirname "$0")/common.sh"
export PATH="$WORK/bin:$PATH"
FQS=$WORK/env_fqs/bin; BBS=$WORK/env_bbs/bin
host=$(awk -F'\t' 'NR>1 && $2=="host"{print $1}' "$G")

set_dir() { case $1 in *_low) echo "$WORK/sets/$1" ;; *) echo "$P/${1}/data" ;; esac; }

for S in ${@:-tier1 tier2a tier2b tier2c tier1_low tier2a_low tier2b_low tier2c_low}; do
  D=$(set_dir "$S"); R1=$D/public_R1.fastq.gz; R2=$D/public_R2.fastq.gz
  [ -s "$R1" ] || { log "missing set $S"; exit 1; }
  low=0; [[ $S == *_low ]] && low=1
  short=0; [[ $S == tier2b* || $S == tier2c* ]] && short=1   # 2x50 tiers also get bycatch --window 11
  for PN in A B; do
    X=$WORK/idx/$PN; O=$WORK/out/$S/$PN; C=$WORK/counts/$S/$PN; mkdir -p "$O" "$C"
    # truth for this panel: in panel B the relatives are indexed, so their class becomes in_panel
    if [ $PN = B ]; then
      awk -F'\t' -v OFS='\t' 'NR==FNR{if (FNR>1 && $NF!="-") r[$1]; next} ($1 in r){$3="in_panel"} {print}' \
        "$G" "$D/truth.tsv" > "$C/truth.tsv"
    else cp "$D/truth.tsv" "$C/truth.tsv"; fi
    TR=$C/truth.tsv
    done_() { [ -s "$C/$1.tsv" ]; }

    # bycatch
    for w in 15 11; do
      [ $w = 11 ] && [ $short = 0 ] && continue
      t=bycatch_w$w; done_ $t && continue; mkdir -p "$O/$t"
      bycatch scan -i "$X/bc_w$w" --host "$host" --every 1 -t 16 --reads "$O/$t/reads.tsv" \
        --mqc "$O/$t/$S" --name "${S}_${PN}_w$w" "$R1" "$R2" > "$O/$t/report.tsv" 2> "$O/$t/log"
      python3 "$F/calls.py" bycatch "$O/$t/reads.tsv" > "$C/$t.tsv"; gzip -f "$O/$t/reads.tsv"
    done

    # Kraken2: NCBI taxonomy, confidence 0 (default) and 0.2 (fair pick); minimizer report (Addendum A)
    for c in 0 0.2; do
      t=kraken2_c$c; done_ $t && continue; mkdir -p "$O/$t"
      kraken2 --db "$X/k2" --paired --threads 16 --confidence $c --report "$O/$t/kreport" --report-minimizer-data \
        --output "$O/$t/k.out" "$R1" "$R2" 2> "$O/$t/log"
      python3 "$F/calls.py" kraken "$O/$t/k.out" "$X/taxmap.tsv" "$TR" > "$C/$t.tsv"; rm "$O/$t/k.out"
    done
    [ $low = 1 ] && continue   # low-level sets: Kraken2 and bycatch only

    # Kun-peng
    for c in 0 0.2; do
      t=kunpeng_c$c; done_ $t && continue; mkdir -p "$O/$t"
      rm -rf "$WORK/kp_chunks" "$O/$t/kp"; mkdir -p "$WORK/kp_chunks"
      kun_peng classify -p 16 -T $c -P --db "$X/kp" --chunk-dir "$WORK/kp_chunks" --output-dir "$O/$t/kp" "$R1" "$R2" > "$O/$t/log" 2>&1
      cat "$O/$t"/kp/output_*.txt > "$O/$t/k.out"
      python3 "$F/calls.py" kraken "$O/$t/k.out" "$X/taxmap.tsv" "$TR" > "$C/$t.tsv"; rm -rf "$O/$t/k.out" "$O/$t/kp" "$WORK/kp_chunks"
    done

    # deacon: keep mode against the host and the contaminant index
    names() { grep '^>' "$1" | cut -c2- | cut -d' ' -f1 | sed 's|/[12]$||' | sort -u; }
    for a in 2 3; do
      t=deacon_a$a; done_ $t && continue; mkdir -p "$O/$t"
      for i in host contam; do
        deacon filter -q -t 16 -a $a -r 0.01 --discard-quality -o "$O/$t/$i.fa" -O /dev/null "$X/dc/$i.idx" "$R1" "$R2" 2>> "$O/$t/log"
        names "$O/$t/$i.fa" > "$O/$t/$i.names"; rm "$O/$t/$i.fa"
      done
      python3 "$F/calls.py" deacon "$O/$t/host.names" "$O/$t/contam.names" "$TR" "$host" > "$C/$t.tsv"
    done

    # sylph (profile, 30 min limit; query too) and sourmash (sample level)
    if ! done_ sylph_profile; then
      t=sylph; mkdir -p "$O/$t"; rm -rf "$O/$t/rd"
      sylph sketch -t 16 -1 "$R1" -2 "$R2" -d "$O/$t/rd" 2> "$O/$t/log"
      sylph query -t 16 "$X/sylph.syldb" "$O/$t"/rd/*.sylsp > "$O/$t/query.tsv" 2>> "$O/$t/log"
      timeout 1800 sylph profile -t 16 "$X/sylph.syldb" "$O/$t"/rd/*.sylsp > "$O/$t/profile.tsv" 2>> "$O/$t/log" \
        || echo "timeout or error" > "$O/$t/profile.failed"
      rm -rf "$O/$t/rd"; cp "$O/$t/profile.tsv" "$C/sylph_profile.tsv"
    fi
    for th in 50000 2000; do
      t=sourmash_th$th; done_ $t && continue; mkdir -p "$O/sourmash"
      [ -s "$O/sourmash/reads.sig.zip" ] || sourmash sketch dna -p k=31,scaled=1000,abund --merge "$S" \
        -o "$O/sourmash/reads.sig.zip" "$R1" "$R2" 2> /dev/null
      sourmash gather --threshold-bp $th -o "$O/sourmash/th$th.csv" "$O/sourmash/reads.sig.zip" "$X"/sm/*.sig.zip \
        > /dev/null 2>&1 || : > "$O/sourmash/th$th.csv"   # no match above threshold -> empty result
      cp "$O/sourmash/th$th.csv" "$C/$t.tsv"
    done

    # FastQ Screen (Addendum of the fair protocol): R1 and R2 screened apart, merged per pair
    t=fastqscreen; if ! done_ $t; then
      mkdir -p "$O/$t"
      "$FQS/fastq_screen" --aligner bowtie2 --threads 16 --tag --force --conf "$X/fqs/fastq_screen.conf" \
        --outdir "$O/$t" "$R1" "$R2" > "$O/$t/log" 2>&1
      python3 "$F/calls_fqscreen.py" "$O/$t/public_R1.tagged.fastq.gz" "$O/$t/public_R2.tagged.fastq.gz" "$TR" > "$C/$t.tsv"
      rm -f "$O/$t"/*.tagged.fastq.gz
    fi

    # BBSplit (Addendum A): ambiguous2=split (primary) and best (default)
    for amb in split best; do
      t=bbsplit_$amb; done_ $t && continue; mkdir -p "$O/$t"; rm -f "$O/$t"/bbs_*.fq
      "$BBS/bbsplit.sh" -Xmx16g build=1 path="$X/bbs" in1="$R1" in2="$R2" basename="$O/$t/bbs_%_#.fq" \
        outu1="$O/$t/u_1.fq" outu2="$O/$t/u_2.fq" ambiguous2=$amb threads=16 refstats="$O/$t/refstats.txt" \
        > "$O/$t/log" 2>&1
      python3 "$F/calls_bbsplit.py" "$O/$t" "$TR" > "$C/$t.tsv"
      ls "$O/$t"/bbs_*.fq | sed 's|.*/||' > "$O/$t/files.txt"; rm -f "$O/$t"/bbs_*.fq "$O/$t"/u_?.fq
    done
    log "$S panel $PN done"
  done
done
log "runs done"
