#!/usr/bin/env bash
# usage: worker.sh MODE(bench|control) ANIMAL OUT OLD PENV REF SAM TARGET SEED HERE SAMTHREADS
set -uo pipefail
MODE=$1; A=$2; OUT=$3; OLD=$4; PENV=$5; REF=$6; SAM=$7; TARGET=$8; SEED=$9; HERE=${10}; ST=${11}
[[ "$A" =~ ^[A-Za-z0-9_]+$ ]] || { echo "bad animal"; exit 9; }
[ "$MODE" = bench ] && [ -f "$OUT/runs/$A/.done" ] && { echo "skip $A (done)"; exit 0; }
if [ "$A" = 803m ]; then SRC=$OLD/pilot_96_20261117/803m.paragraph_manifest.tsv; else SRC=$OLD/cohort96_20261118/manifests/$A.tsv; fi
[ -f "$SRC" ] || { echo "no manifest for $A"; exit 2; }
D=$(awk 'NR==2{print $3}' "$SRC"); BAM=$(awk 'NR==2{print $2}' "$SRC"); [ -f "$BAM" ] || BAM=/data/bam/dedup/$A.dedup.bam
[ -f "$BAM" ] || { echo "no BAM for $A"; exit 3; }
[ -f "$BAM.bai" ] || [ -f "${BAM%.bam}.bai" ] || { echo "no BAM index for $A"; exit 3; }
if [ "$MODE" = control ]; then
  BAMIN=$BAM; DEPTH=$D; SITES=$OUT/ctrl/trial_input.vcf; ODIR=$OUT/ctrl/run; GT=$OUT/ctrl/$A.control.gt.tsv
  RC=$OLD/cohort96_20261118/manifests/$A.run_command.json   # control must use the SAME -M as Step 6
  if [ -f "$RC" ]; then M=$(python3 -I -c "import json,sys;c=json.load(open(sys.argv[1]))['command'];print(c[c.index('-M')+1])" "$RC"); else M=$(python3 -I "$HERE/bbg_gate2_prep.py" m "$D"); fi
else
  SARG=$(python3 -I "$HERE/bbg_gate2_prep.py" sarg "$D" "$TARGET" "$SEED") || { echo "sarg failed $A"; exit 5; }
  BAMIN=$OUT/bam/$A.${TARGET}x.bam
  t0=$(date +%s)
  avail=$(df --output=avail -BG "$OUT" | tail -1 | tr -dc 0-9); [ "${avail:-0}" -ge 200 ] || { echo "low disk (<200 GB) before $A"; exit 7; }
  if [ ! -f "$BAMIN.ok" ]; then
    rm -f "$BAMIN" "$BAMIN.tmp" "$BAMIN.bai"
    nice -n 15 ionice -c3 "$SAM" view -@ "$ST" -b -h -s "$SARG" -o "$BAMIN.tmp" "$BAM" && mv "$BAMIN.tmp" "$BAMIN" && "$SAM" index -@ "$ST" "$BAMIN" && touch "$BAMIN.ok" || { echo "downsample failed $A"; rm -f "$BAMIN.tmp"; exit 6; }
  fi
  echo "downsampled $A in $(( $(date +%s)-t0 )) s"
  # realised fraction from the indexes (no extra pass): total records in the downsampled BAM / in the source BAM vs target/depth
  NFULL=$("$SAM" idxstats "$BAM" | awk '{s+=$3+$4} END{print s}'); NDOWN=$("$SAM" idxstats "$BAMIN" | awk '{s+=$3+$4} END{print s}')
  python3 -I -c "import sys;a,n,d,t,D=sys.argv[1:];n=int(n);d=int(d);D=float(D);print('%s\t%.2f\t%d\t%d\t%.4f\t%.4f\t%s'%(a,D,n,d,d/n,float(t)/D,'OK' if abs(d/n/(float(t)/D)-1)<0.05 else 'FLAG'))" "$A" "$NFULL" "$NDOWN" "$TARGET" "$D" | { flock "$OUT/frac.lock" tee -a "$OUT/fractions.tsv" >/dev/null; }
  DEPTH=$TARGET; SITES=$OUT/pilot_input.vcf; ODIR=$OUT/runs/$A; GT=$OUT/gt/$A.gt.tsv
  M=$(python3 -I "$HERE/bbg_gate2_prep.py" m "$TARGET")
  rm -f "$GT"
fi
rm -rf "$ODIR"
awk -v b="$BAMIN" -v d="$DEPTH" 'BEGIN{FS=OFS="\t"} NR==1{print} NR==2{$2=b; $3=d; print}' "$SRC" > "$OUT/logs/$A.$MODE.manifest.tsv"
t0=$(date +%s)
timeout --signal=TERM --kill-after=15s 4h nice -n 15 ionice -c3 "$PENV/bin/python" "$PENV/bin/multigrmpy.py" \
  -i "$SITES" -m "$OUT/logs/$A.$MODE.manifest.tsv" -r "$REF" -o "$ODIR" --threads 1 -M "$M" > "$OUT/logs/$A.$MODE.paragraph.log" 2>&1
rc=$?; t1=$(date +%s); n=NA
if [ $rc = 0 ] && [ -s "$ODIR/genotypes.vcf.gz" ]; then
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%FT]\n' "$ODIR/genotypes.vcf.gz" > "$GT" && n=$(wc -l < "$GT") && [ "$MODE" = bench ] && touch "$ODIR/.done"
fi
[ "$MODE" = bench ] && flock "$OUT/timing.lock" printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$A" "$D" "$M" "$((t1-t0))" "$rc" "$n" >> "$OUT/timing.tsv"
echo "$MODE $A rc=$rc loci=$n paragraph_secs=$((t1-t0)) depth_in=$D M=$M"
