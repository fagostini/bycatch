#!/bin/bash
# Stage 1 checks before any benchmark run (PROTOCOL.md "Tuning", "Resources"):
#  1. FastQ Screen: each --bowtie2 setting runs and passes its options to bowtie2
#  2. BBSplit ambiguous2=all: output layout, and peak RAM per indexed base (projected to each host)
#  3. Kun-peng: peak temporary disk on panel + chr1, projected to each host
# Small indexes: human chr21 (1, 2) or chr1 (3) plus 3 panel bacteria (1, 2) or the whole panel (3).
# Reads: the first 20,000 pairs of human blank 1. Writes $WORK/feasibility/summary.tsv. Not timed.
source "$(dirname "$0")/common.sh"
FQS=$WORK/env_fqs/bin; BBS=$WORK/env_bbs/bin
D=$WORK/feasibility; mkdir -p "$D"; S=$D/summary.tsv; : > "$S"
I=$WORK/genomes/index
seqkit grep -r -p '^NC_000021' "$I/human.fa" > "$D/chr21.fa"
seqkit grep -r -p '^NC_000001' "$I/human.fa" > "$D/chr1.fa"
run1=$(awk -F'\t' '$1=="human"{print $3; exit}' "$P/blanks.tsv")
u=$(curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run1&result=read_run&fields=fastq_ftp" | tail -1 | cut -f2)
for m in 1 2; do
  [ -s "$D/r$m.fq" ] || { curl -s "https://$(echo "$u" | tr ';' '\n' | grep "_$m.fastq.gz")" | gzip -dc 2>/dev/null | head -80000 > "$D/r$m.fq" || true; }
done
small=(chr21 ecoli saureus cacnes)
fa() { [ "$1" = chr21 ] && echo "$D/chr21.fa" || echo "$I/$1.fa"; }

# 1. FastQ Screen
mkdir -p "$D/fqs"; conf=$D/fqs/fastq_screen.conf
printf 'BOWTIE2\t%s\nTHREADS\t16\n' "$FQS/bowtie2" > "$conf"
for n in "${small[@]}"; do
  [ -s "$D/fqs/$n.1.bt2" ] || "$FQS/bowtie2-build" --threads 16 -q "$(fa "$n")" "$D/fqs/$n"
  printf 'DATABASE\t%s\t%s\n' "$n" "$D/fqs/$n" >> "$conf"
done
# FastQ Screen appends "-k 2 --very-fast-local" after --bowtie2, so presets cannot change it;
# explicit values (the preset expansions from the Bowtie2 manual) do override it.
for s in default sl vsl; do
  case $s in default) opt=() ;; sl) opt=(--bowtie2 "-D 15 -R 2 -N 0 -L 20 -i S,1,0.75") ;;
    vsl) opt=(--bowtie2 "-D 20 -R 3 -N 0 -L 20 -i S,1,0.50") ;; esac
  o=$D/fqs/out_$s; mkdir -p "$o"
  if "$FQS/fastq_screen" --aligner bowtie2 --threads 16 --tag --force --conf "$conf" --outdir "$o" "${opt[@]}" "$D/r1.fq" > "$o/log" 2>&1; then
    # options reached bowtie2 if the settings' hit rates differ; error lines would show in the log
    hits=$(awk -F'\t' 'NR>2 && NF>4{printf "%s unmapped %s%%; ", $1, $4}' "$o"/*_screen.txt)
    printf 'fqs_%s\tok\t%s errors: %s\n' "$s" "$hits" "$(grep -ci error "$o/log" || true)" >> "$S"
  else
    printf 'fqs_%s\tFAILED\t%s\n' "$s" "$(tail -2 "$o/log" | tr '\n' ' ')" >> "$S"
  fi
done

# 2. BBSplit, ambiguous2=all: output layout on the small index; peak RSS on two index sizes
#    (chr21 + 3 bacteria, chr1 + whole panel), extrapolated linearly to each host + panel
panel_fa=$(awk -F'\t' -v I="$I" '!/^#/ && ($3=="in_panel"||$3=="footnote"){print I"/"$1".fa"}' "$G")
bb() {  # out_dir refs(comma) -> peak RSS kB
  mkdir -p "$1"
  ( cd "$1" && /usr/bin/time -v "$BBS/bbsplit.sh" -Xmx50g build=1 ref="$2" path=idx in1="$D/r1.fq" in2="$D/r2.fq" \
      basename=bbs_%_#.fq outu1=u_1.fq outu2=u_2.fq ambiguous2=all minid=0.76 threads=16 > log 2> time.txt )
  awk -F': ' '/Maximum resident/{print $2}' "$1/time.txt"
}
bpof() { seqkit stats -T $(echo "$1" | tr , ' ') | awk 'NR>1{s+=$5}END{print s}'; }
r_small=$(for n in "${small[@]}"; do fa "$n"; done | paste -sd,)
r_large=$(echo "$D/chr1.fa $panel_fa" | tr ' \n' ',,' | sed 's/,*$//')
k1=$(bb "$D/bbs" "$r_small"); b1=$(bpof "$r_small")
k2=$(bb "$D/bbs_large" "$r_large"); b2=$(bpof "$r_large")
printf 'bbsplit_files\t%s\n' "$(ls "$D/bbs" | grep -c '^bbs_') files, AMBIGUOUS: $(ls "$D/bbs" | grep -c AMBIGUOUS)" >> "$S"
pb=$(bpof "$(echo $panel_fa | tr ' ' ,)")
for h in human mouse; do
  hb=$(seqkit stats -T "$I/$h.fa" | awk 'NR==2{print $5}')
  printf 'bbsplit_peak_rss_projected_%s_gb\t%.1f\t(measured %.1f GB on %.0f Mb, %.1f GB on %.0f Mb)\n' "$h" \
    "$(echo "($k1 + ($k2 - $k1) / ($b2 - $b1) * ($hb + $pb - $b1)) / 1048576" | bc -l)" \
    "$(echo "$k1/1048576" | bc -l)" "$(echo "$b1/1000000" | bc -l)" "$(echo "$k2/1048576" | bc -l)" "$(echo "$b2/1000000" | bc -l)" >> "$S"
done

# 3. Kun-peng temporary disk on panel + chr1
k=$D/kp; rm -rf "$k"; mkdir -p "$k/dl/taxonomy" "$k/dl/library/custom/custom"
cp "$WORK/refs/taxdump/"{nodes,names}.dmp "$k/dl/taxonomy/"; : > "$k/dl/library/custom/assembly_summary_custom.txt"; i=0
{ echo -e "chr1\t9606\t$D/chr1.fa"; awk -F'\t' -v I="$I" '!/^#/ && ($3=="in_panel"||$3=="footnote"){print $1"\t"$6"\t"I"/"$1".fa"}' "$G"; } |
while IFS=$'\t' read -r name taxid f; do
  i=$((i+1)); gzip -c "$f" > "$k/dl/library/custom/custom/${name}_genomic.fna.gz"
  printf 'GCF_%s\tx\tx\tx\tx\t%s\t%s\t%s\tx\tx\tx\tx\tx\tx\tx\tx\tx\tx\tx\tftp/%s\tx\n' $i "$taxid" "$taxid" "$name" "$name" \
    >> "$k/dl/library/custom/assembly_summary_custom.txt"
done
base=$(du -sb "$k" | cut -f1); peak=0
kun_peng build -p 16 --download-dir "$k/dl" --db "$k/db" > "$k/log" 2>&1 & pid=$!
while kill -0 $pid 2>/dev/null; do b=$(du -sb "$k" 2>/dev/null | cut -f1); [ "$b" -gt "$peak" ] && peak=$b; sleep 10; done
wait $pid && st=ok || st=FAILED
inb=$(seqkit stats -T "$D/chr1.fa" $(awk -F'\t' -v I="$I" '!/^#/ && ($3=="in_panel"||$3=="footnote"){print I"/"$1".fa"}' "$G") | awk 'NR>1{s+=$5}END{print s}')
for h in human mouse; do
  hb=$(seqkit stats -T "$I/$h.fa" | awk 'NR==2{print $5}')
  printf 'kunpeng_tmp_projected_%s_gb\t%.0f\t(%s; peak %.1f GB on %.0f Mb)\n' "$h" \
    "$(echo "($peak - $base) / $inb * ($hb + $inb - 248956422) / 1000000000" | bc -l)" "$st" "$(echo "($peak-$base)/1000000000" | bc -l)" "$(echo "$inb/1000000" | bc -l)" >> "$S"
done
rm -rf "$k" "$D/bbs/idx" "$D/bbs_large" "$D/fqs/out_"* "$D/chr1.fa"   # keep logs and summary only
cat "$S"
done_stage feasibility
