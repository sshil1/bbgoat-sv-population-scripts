#!/usr/bin/env bash
# usage: worker.sh ANIMAL SHARD OUT BAM DEPTH M PENV REF TPL
set -uo pipefail
A=$1; S=$2; OUT=$3; BAM=$4; D=$5; M=$6; PENV=$7; REF=$8; TPL=$9
U=$OUT/units/$A; mkdir -p "$U"; V=$OUT/shards/$S.vcf; ODIR=$OUT/runs/$A.$S; GT=$U/$S.gt.tsv
[ -f "$U/$S.done" ] && exit 0
rm -rf "$ODIR"; rm -f "$GT"
awk -v a="$A" -v b="$BAM" -v d="$D" 'BEGIN{FS=OFS="\t"} NR==1{print} NR==2{$1=a; $2=b; $3=d; print}' "$TPL" > "$OUT/logs/$A.$S.manifest.tsv"
n_in=$(grep -vc '^#' "$V"); t0=$(date +%s)
timeout --signal=TERM --kill-after=15s 4h nice -n 15 ionice -c3 "$PENV/bin/python" "$PENV/bin/multigrmpy.py" \
  -i "$V" -m "$OUT/logs/$A.$S.manifest.tsv" -r "$REF" -o "$ODIR" --threads 1 -M "$M" > "$OUT/logs/$A.$S.paragraph.log" 2>&1
rc=$?; t1=$(date +%s)
if [ $rc = 0 ] && [ -s "$ODIR/genotypes.vcf.gz" ]; then
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%FT]\n' "$ODIR/genotypes.vcf.gz" > "$GT" && [ "$(wc -l < "$GT")" = "$n_in" ] && touch "$U/$S.done" && rm -rf "$ODIR" || rc=88
fi
flock "$OUT/timing.lock" printf "%s\t%s\t%s\t%s\t%s\n" "$A" "$S" "$n_in" "$((t1-t0))" "$rc" >> "$OUT/timing.tsv"
exit 0
