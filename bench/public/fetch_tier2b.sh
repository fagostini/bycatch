#!/bin/bash
# Stage 4: Tier 2b and 2c (PROTOCOL.md Addendum B). Usage: fetch_tier2b.sh 2b|2c
#   2b: native 2x50 runs (mostly HiSeq), genomes.tsv column tier2b
#   2c: NovaSeq runs, every read cut to its first 50 cycles, column tier2c
# 1. stream the first min(4 M, all) pairs of each run; check the read length in the file itself
#    (2b: modal length 50; 2c: >= 50), since ENA's base_count is wrong for some studies
# 2. SKESA assembly; keep contigs >= 1 kb with coverage >= 0.25 x their median (drops the isolate's own
#    low-level contamination); SHA256 of each kept assembly goes to tier2b/ASSEMBLIES.sha256
# 2b. drop phiX spike-in contigs (dephix.py; deviation found after the first run, see Addendum B)
# 3. cut to 50 (2c), then keep the first HEAD pairs (host 300,000, others 200,000) mapping concordantly, MAPQ >= 10 on both
#    mates, to that assembly. Deviation from PROTOCOL.md (recorded in README): bowtie2 --local, not
#    --end-to-end, so reads with poly-G or adapter tails stay in when their genomic part maps.
# 4. mix.py --no-damage --provenance -> tier2b/data (20,000 pairs, committed) and the low-level set
# Resumable: each organism's pool is skipped once its .done file exists.
source "$(dirname "$0")/common.sh"
TIER=${1:?usage: fetch_tier2b.sh 2b|2c}
POOLS=$WORK/pools/tier$TIER; RAW=$WORK/raw/tier$TIER; ASM=$WORK/asm/tier$TIER
mkdir -p "$POOLS" "$RAW" "$ASM"
L=50; SEED=2; ASM_PAIRS=4000000

pool() {  # org run
  local org=$1 run=$2 out=$POOLS/${1}_L${L}_s${SEED}
  [ -s "$out.done" ] && return 0
  local head=200000; [ "$org" = yeast ] && head=300000
  [ "$org" = yeast ] && [ "$TIER" = 2c ] && head=400000  # cut host reads pass the filter at ~60 % (Addendum B)
  local d=$RAW/$org; mkdir -p "$d"
  # ENA's read_count is pairs for some studies and reads for others, so the pair count comes from the
  # files: files under 1.5 GB are downloaded whole and checked with gzip -t; larger ones are streamed
  # (their head is cut at ASM_PAIRS, and such runs are far above it)
  local meta; meta=$(curl -sS -f --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp,fastq_bytes" | tail -1)
  local urls bytes; urls=$(cut -f2 <<< "$meta"); bytes=$(cut -f3 <<< "$meta")
  local m u b try
  for m in 1 2; do
    [ $m = 1 ] && { u=${urls%%;*}; b=${bytes%%;*}; } || { u=${urls##*;}; b=${bytes##*;}; }
    [ -s "$d/$m.ok" ] && continue
    for try in 1 2 3; do  # ENA sometimes returns an empty or broken stream: retry
      if [ "$b" -lt 1500000000 ]; then
        curl -sS -f --retry 5 -o "$d/$m.fq.gz" "https://$u" && gzip -t "$d/$m.fq.gz" 2>/dev/null \
          && { gzip -dc "$d/$m.fq.gz" | head -n $((ASM_PAIRS * 4)) > "$d/$m.fq" || true; rm "$d/$m.fq.gz"; echo whole > "$d/$m.ok"; break; }
      else
        { curl -sS --retry 5 "https://$u" | gzip -dc | head -n $((ASM_PAIRS * 4)) > "$d/$m.fq"; } 2>/dev/null || true
        [ "$(wc -l < "$d/$m.fq")" -eq $((ASM_PAIRS * 4)) ] && { echo head > "$d/$m.ok"; break; }
      fi
      sleep 30
    done
    [ -s "$d/$m.ok" ] || { log "$org $run mate $m: download failed"; exit 1; }
  done
  local n=$(( $(wc -l < "$d/1.fq") / 4 ))
  [ "$n" -eq $(( $(wc -l < "$d/2.fq") / 4 )) ] && [ "$n" -ge "$head" ] \
    || { log "$org $run: mates differ or fewer than $head pairs ($n)"; exit 1; }
  local len; len=$(head -n 400 "$d/1.fq" | awk 'NR%4==2{print length($0)}' | sort -n | uniq -c | sort -k1nr | head -1 | awk '{print $2}')
  if { [ "$TIER" = 2b ] && [ "$len" -ne 50 ]; } || { [ "$TIER" = 2c ] && [ "$len" -lt 50 ]; }; then
    log "$org $run: modal read length $len, not usable for tier $TIER"; exit 1
  fi
  if [ ! -s "$ASM/$org.fa" ]; then
    # SKESA writes its contigs only at the end, so a non-empty skesa.fa is a finished assembly
    [ -s "$d/skesa.fa" ] || skesa --reads "$d/1.fq","$d/2.fq" --use_paired_ends --cores 16 --memory 32 \
      --contigs_out "$d/skesa.fa" > "$d/skesa.log" 2>&1
    # SKESA headers are >Contig_<n>_<coverage>, with _Circ [topology=circular] for circular contigs
    python3 - "$d/skesa.fa" "$ASM/$org.fa" <<'E'
import statistics, sys
recs, name, seq = [], None, []
for line in list(open(sys.argv[1])) + [">"]:
    if line.startswith(">"):
        if name:
            recs.append((name, "".join(seq)))
        name, seq = line[1:].split()[0] if line[1:].strip() else None, []
    else:
        seq.append(line.strip())
long = [(n, s, float(n.removesuffix("_Circ").rsplit("_", 1)[1])) for n, s in recs if len(s) >= 1000]
med = statistics.median(c for _, _, c in long)
keep = [(n, s) for n, s, c in long if c >= 0.25 * med]
with open(sys.argv[2], "w") as f:
    f.writelines(f">{n}\n{s}\n" for n, s in keep)
print(f"contigs {len(recs)}, >=1kb {len(long)}, kept {len(keep)}, {sum(len(s) for _, s in keep)} bp, median cov {med:.1f}")
E
  fi
  # drop phiX spike-in contigs (Addendum B deviation, found after the first run); reindex when any went
  if python3 "$P/dephix.py" "$ASM/$org.fa" "$WORK/genomes/index/phix.fa" | tee "$d/dephix.log" | grep -qv '^dropped 0$'; then
    rm -f "$ASM/$org".*.bt2
  fi
  [ -s "$ASM/$org.1.bt2" ] || bowtie2-build -q --threads 16 "$ASM/$org.fa" "$ASM/$org"
  local cut=0; [ "$TIER" = 2c ] && cut=50
  for m in 1 2; do  # even lines are sequence and quality
    head -n $((head * 4)) "$d/$m.fq" | awk -v c=$cut 'c && NR%2==0{$0=substr($0,1,c)} 1' > "$d/h$m.fq"
  done
  bowtie2 --local -p 16 --no-unal -x "$ASM/$org" -1 "$d/h1.fq" -2 "$d/h2.fq" 2> "$d/bowtie2.log" \
    | samtools view -f 2 -F 0x900 -q 10 - | cut -f1 | sort | uniq -c | awk '$1==2{print $2}' > "$d/keep.txt"
  for m in 1 2; do
    awk 'NR==FNR{k[$1]; next} FNR%4==1{split(substr($1,2),a,"/"); p=(a[1] in k)} p' "$d/keep.txt" "$d/h$m.fq" > "${out}_${m}.fq"
  done
  local kept=$(( $(wc -l < "${out}_1.fq") / 4 ))
  echo "$org $run len=$len asm_pairs=$n head=$head kept=$kept ($(awk -v k=$kept -v h=$head 'BEGIN{printf "%.1f", 100*k/h}') %)" > "$out.done"
  log "$(cat "$out.done")"
}

while IFS=$'\t' read -r org role run; do [ "$run" = - ] || pool "$org" "$run"; done < <(col tier$TIER)
mkdir -p "$P/tier$TIER"
( cd "$ASM" && sha256sum *.fa ) > "$P/tier$TIER/ASSEMBLIES.sha256"

mixset() {  # out_dir pairs fractions
  mkdir -p "$1"
  python3 "$F/mix.py" $L $SEED public "$1/public" --pools "$POOLS" --panel "$G" --tier $TIER --mix "$2,$3" \
    --no-damage --provenance
  mv "$1/public_R1.fq.gz" "$1/public_R1.fastq.gz"; mv "$1/public_R2.fq.gz" "$1/public_R2.fastq.gz"
  mv "$1/public.truth" "$1/truth.tsv"; gzip -nf "$1/public.provenance"; mv "$1/public.provenance.gz" "$1/provenance.tsv.gz"
  ( cd "$1" && sha256sum public_R1.fastq.gz public_R2.fastq.gz truth.tsv provenance.tsv.gz > SHA256SUMS )
}
mixset "${OUT:-$P/tier$TIER/data}" 20000 0.07,0.03
mixset "${OUT_LOW:-$WORK/sets/tier${TIER}_low}" 200000 0.0007,0.0003
mkdir -p "$P/tier$TIER/low"; cp "${OUT_LOW:-$WORK/sets/tier${TIER}_low}/SHA256SUMS" "$P/tier$TIER/low/SHA256SUMS"
log "tier$TIER done"
