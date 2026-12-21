#!/usr/bin/env bash
# usage: worker.sh ANIMAL BAM DEPTH OUT PENV REF TEMPLATE HERE
set -uo pipefail
A=$1; BAM=$2; D=$3; OUT=$4; PENV=$5; REF=$6; TPL=$7; HERE=$8
[[ "$A" =~ ^[A-Za-z0-9_]+$ ]] || { echo "bad animal"; exit 9; }
[ -f "$OUT/runs/$A/.done" ] && { echo "skip $A (done)"; exit 0; }
M=$(python3 -I "$HERE/bbg_gate2_prep.py" m "$D") || { echo "M failed $A"; exit 5; }
ODIR=$OUT/runs/$A; GT=$OUT/gt/$A.gt.tsv; rm -rf "$ODIR"; rm -f "$GT"
awk -v a="$A" -v b="$BAM" -v d="$D" 'BEGIN{FS=OFS="\t"} NR==1{print} NR==2{$1=a; $2=b; $3=d; print}' "$TPL" > "$OUT/logs/$A.manifest.tsv"
t0=$(date +%s)
timeout --signal=TERM --kill-after=15s 4h nice -n 15 ionice -c3 "$PENV/bin/python" "$PENV/bin/multigrmpy.py" \
  -i "$OUT/pilot_input.vcf" -m "$OUT/logs/$A.manifest.tsv" -r "$REF" -o "$ODIR" --threads 1 -M "$M" > "$OUT/logs/$A.paragraph.log" 2>&1
rc=$?; t1=$(date +%s); n=NA
if [ $rc = 0 ] && [ -s "$ODIR/genotypes.vcf.gz" ]; then
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%FT]\n' "$ODIR/genotypes.vcf.gz" > "$GT" && n=$(wc -l < "$GT") && touch "$ODIR/.done"
fi
flock "$OUT/timing.lock" printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$A" "$D" "$M" "$((t1-t0))" "$rc" "$n" >> "$OUT/timing.tsv"
echo "$A rc=$rc loci=$n paragraph_secs=$((t1-t0)) depth=$D M=$M"
