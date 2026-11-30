#!/bin/bash
# Stage 4: Tier 2b and 2c (PROTOCOL.md Addendum B). Usage: fetch_tier2b.sh 2b|2c
#   2b: native 2x50 runs (mostly HiSeq), genomes.tsv column tier2b
#   2c: NovaSeq runs, every read cut to its first 50 cycles, column tier2c
# 1. stream the first min(4 M, all) pairs of each run; check the read length in the file itself
#    (2b: modal length 50; 2c: >= 50), since ENA's base_count is wrong for some studies
# 2. SKESA assembly; keep contigs >= 1 kb with coverage >= 0.25 x their median (drops the isolate's own
#    low-level contamination); SHA256 of each kept assembly goes to tier2b/ASSEMBLIES.sha256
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
  local d=$RAW/$org; mkdir -p "$d"
  local meta; meta=$(curl -sS -f --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp,read_count" | tail -1)
  local urls rc; urls=$(cut -f2 <<< "$meta"); rc=$(cut -f3 <<< "$meta")
  local n=$(( rc < ASM_PAIRS ? rc : ASM_PAIRS ))
  local m u
  for m in 1 2; do
    [ $m = 1 ] && u=${urls%%;*} || u=${urls##*;}
    if [ "$(wc -l < "$d/$m.fq" 2>/dev/null || echo 0)" -ne $((n * 4)) ]; then
      for try in 1 2 3; do  # ENA sometimes returns an empty stream: retry
        { curl -sS --retry 5 "https://$u" | gzip -dc | head -n $((n * 4)) > "$d/$m.fq"; } 2>/dev/null || true
        [ "$(wc -l < "$d/$m.fq")" -eq $((n * 4)) ] && break
        sleep 30
      done
      [ "$(wc -l < "$d/$m.fq")" -eq $((n * 4)) ] || { log "$org $run mate $m: short download"; exit 1; }
    fi
  done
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
