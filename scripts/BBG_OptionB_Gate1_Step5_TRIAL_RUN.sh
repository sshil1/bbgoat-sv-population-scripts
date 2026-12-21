#!/usr/bin/env bash
# Gate 1 Step 5: 100-locus Paragraph TIMING TRIAL on 2 animals (246f 24x = shallowest, 189f 40x = deepest of the 21 with records).
# Same recipe as the Nov-2026 96-SV run (conda env bbg_paragraph, --threads 1, 45 min limit, -M copied from each animal's own run_command.json).
# WRITES ONLY to a new folder in $HOME. Needs the 4 helper/test files beside this script. Run inside tmux, conda base active.
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
OLD=$HOME/BBG_SV_extension_20261117/cohort96_20261118
TRIAL=$HOME/BBG_OptionB_Gate1_Step4_20261203_113832/trial
PENV=$HOME/conda_envs/bbg_paragraph
REF=/data/db/reference/goat_ARS1.fna
OUT=$HOME/BBG_OptionB_Gate1_Step5_$(date +%Y%m%d_%H%M%S); mkdir "$OUT" || exit 1
exec > >(tee "$OUT/step5.log") 2>&1
echo "== 0. tests"; (cd "$HERE" && python3 -m unittest test_bbg_gate1_trial_summarize test_bbg_gate1_trial 2>&1 | tail -4) || exit 1
for f in "$TRIAL/trial_sites.vcf" "$PENV/bin/multigrmpy.py" "$REF"; do [ -r "$f" ] || { echo "missing $f"; exit 1; }; done
echo "== 1. sites-only trial input"
bcftools view -G "$TRIAL/trial_sites.vcf" -Ov -o "$OUT/trial_input.vcf" && echo "records: $(grep -vc '^#' "$OUT/trial_input.vcf")"
echo "-- original run input for comparison (first 3 non-meta lines):"
grep -v '^##' "$OLD/inputs/116f.96SV.vcf" | head -3 | cut -c1-220
echo "-- trial input:"; grep -v '^##' "$OUT/trial_input.vcf" | head -3 | cut -c1-220
echo "== 2. runs"
printf "animal\tdepth\tM\tseconds\texit\tloci_returned\n" > "$OUT/timing.tsv"
for A in 246f 189f; do
  M=$(python3 -c "import json;c=json.load(open('$OLD/manifests/$A.run_command.json'))['command'];print(c[c.index('-M')+1])")
  D=$(python3 -c "import json;print(json.load(open('$OLD/manifests/$A.calibration.json'))['depth'])")
  BAM=$(awk 'NR==2{print $2}' "$OLD/manifests/$A.tsv"); [ -f "$BAM" ] || BAM=/data/bam/dedup/$A.dedup.bam
  printf "id\tpath\tdepth\tread length\n" > "$OUT/$A.tsv"
  awk -v b="$BAM" 'BEGIN{FS=OFS="\t"} NR==2{$2=b; print}' "$OLD/manifests/$A.tsv" >> "$OUT/$A.tsv"
  echo "-- $A depth=$D M=$M bam=$BAM"
  t0=$(date +%s)
  timeout --signal=TERM --kill-after=15s 45m nice -n 15 ionice -c3 "$PENV/bin/python" "$PENV/bin/multigrmpy.py" \
     -i "$OUT/trial_input.vcf" -m "$OUT/$A.tsv" -r "$REF" -o "$OUT/runs/$A" --threads 1 -M "$M" > "$OUT/$A.paragraph.log" 2>&1
  rc=$?; t1=$(date +%s)
  n=NA
  if [ -s "$OUT/runs/$A/genotypes.vcf.gz" ]; then
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%FT]\n' "$OUT/runs/$A/genotypes.vcf.gz" > "$OUT/$A.gt.tsv" 2>/dev/null \
      || bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "$OUT/runs/$A/genotypes.vcf.gz" > "$OUT/$A.gt.tsv"
    n=$(wc -l < "$OUT/$A.gt.tsv")
    python3 -I "$HERE/bbg_gate1_trial_summarize.py" "$TRIAL/trial_loci.tsv" "$OUT/$A.gt.tsv" "$A" > "$OUT/$A.strata.tsv"
    tail -1 "$OUT/$A.strata.tsv"
  else
    echo "no genotypes.vcf.gz for $A (see $A.paragraph.log)"; tail -5 "$OUT/$A.paragraph.log" | cut -c1-250
  fi
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$A" "$D" "$M" "$((t1-t0))" "$rc" "$n" >> "$OUT/timing.tsv"
done
echo "== 3. timing and extrapolation"; cat "$OUT/timing.tsv"
awk -F'\t' 'NR>1 && $4>0{s=$4/100; printf "%s: %.1f s/locus -> 2021 loci x 22 animals = %.0f core-hours (1 thread each)\n",$1,s,s*2021*22/3600}' "$OUT/timing.tsv"
echo "note: SET-II alignment jobs share this server; timings are upper-bound-ish."
echo "Done"; tar -czf "$OUT.tar.gz" -C "$HOME" "$(basename "$OUT")" && echo "tarball: $OUT.tar.gz"
