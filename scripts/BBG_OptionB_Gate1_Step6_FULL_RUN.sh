#!/usr/bin/env bash
# Gate 1 Step 6: genotype the 2,021 frozen pilot loci in the 22 deep animals with Paragraph (same recipe as the Nov-2026 run
# and the Step 5 trial), then apply the PRE-SET go rule. Writes ONLY to a new folder in $HOME (or the folder you pass to resume).
# Needs beside this script: bbg_gate1_extract_sites.py bbg_gate1_aggregate.py test_bbg_gate1_full.py heldout_animals_20261203.txt
# Run inside tmux, conda base active.   Resume after an interruption:  bash this.sh /home/gmbluser/BBG_OptionB_Gate1_Step6_<stamp>
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
OLD=$HOME/BBG_SV_extension_20261117
PILOT=$HOME/BBG_OptionB_Gate1_Step2_20261202_185520/pilot_loci.tsv
VCF=/data/bbg_pangenome/03_sv/concordance/BBG_autosomal_SVs.vcf.gz
PENV=$HOME/conda_envs/bbg_paragraph
REF=/data/db/reference/goat_ARS1.fna
JOBS=8
ANIMALS="116f 189f 1buck_m_ 2183f 246f 2869f 3237m 369m 4_Female 4lb__f_ 584f 7ps__f_ 803m 814m 836m 849m 855m 9ks__f_ Bk_6__m_ Hir_13_m_ Hir_5f Kh_5__m_"
if [ $# -ge 1 ]; then OUT=$1; [ -d "$OUT" ] || { echo "resume dir missing"; exit 1; }; else OUT=$HOME/BBG_OptionB_Gate1_Step6_$(date +%Y%m%d_%H%M%S); mkdir "$OUT" || exit 1; fi
mkdir -p "$OUT/gt" "$OUT/runs" "$OUT/logs"
exec > >(tee -a "$OUT/step6.log") 2>&1
echo "== $(date) | out=$OUT"
echo "== 0. tests"; (cd "$HERE" && python3 -m unittest test_bbg_gate1_full 2>&1 | tail -3) || exit 1
[ "$(echo $ANIMALS | wc -w)" = 22 ] || { echo "animal list != 22"; exit 1; }
echo "== 1. sites-only input (2,021 frozen loci)"
if [ ! -s "$OUT/pilot_input.vcf" ]; then
  python3 -I "$HERE/bbg_gate1_extract_sites.py" "$PILOT" "$VCF" "$OUT/pilot_sites_with_samples.vcf" || exit 1
  bcftools view -G "$OUT/pilot_sites_with_samples.vcf" -Ov -o "$OUT/pilot_input.vcf" && rm "$OUT/pilot_sites_with_samples.vcf"
fi
sha256sum "$OUT/pilot_input.vcf"
cat > "$OUT/worker.sh" <<'WEOF'
#!/usr/bin/env bash
set -uo pipefail
A=$1; OUT=$2; OLD=$3; PENV=$4; REF=$5
[ -f "$OUT/runs/$A/.done" ] && { echo "skip $A (done)"; exit 0; }
rm -rf "$OUT/runs/$A"
if [ "$A" = 803m ]; then SRC=$OLD/pilot_96_20261117/803m.paragraph_manifest.tsv; else SRC=$OLD/cohort96_20261118/manifests/$A.tsv; fi
[ -f "$SRC" ] || { echo "no manifest for $A"; exit 2; }
D=$(awk 'NR==2{print $3}' "$SRC"); BAM=$(awk 'NR==2{print $2}' "$SRC"); [ -f "$BAM" ] || BAM=/data/bam/dedup/$A.dedup.bam
[ -f "$BAM" ] || { echo "no BAM for $A"; exit 3; }
RC=$OLD/cohort96_20261118/manifests/$A.run_command.json
if [ -f "$RC" ]; then M=$(python3 -c "import json;c=json.load(open('$RC'))['command'];print(c[c.index('-M')+1])"); else M=$(python3 -c "import math;print(math.ceil(20*$D))"); fi
awk -v b="$BAM" 'BEGIN{FS=OFS="\t"} NR==1{print} NR==2{$2=b; print}' "$SRC" > "$OUT/logs/$A.manifest.tsv"
t0=$(date +%s)
timeout --signal=TERM --kill-after=15s 4h nice -n 15 ionice -c3 "$PENV/bin/python" "$PENV/bin/multigrmpy.py" \
  -i "$OUT/pilot_input.vcf" -m "$OUT/logs/$A.manifest.tsv" -r "$REF" -o "$OUT/runs/$A" --threads 1 -M "$M" > "$OUT/logs/$A.paragraph.log" 2>&1
rc=$?; t1=$(date +%s); n=NA
if [ $rc = 0 ] && [ -s "$OUT/runs/$A/genotypes.vcf.gz" ]; then
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%FT]\n' "$OUT/runs/$A/genotypes.vcf.gz" > "$OUT/gt/$A.gt.tsv" && n=$(wc -l < "$OUT/gt/$A.gt.tsv") && touch "$OUT/runs/$A/.done"
fi
flock "$OUT/timing.lock" printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$A" "$D" "$M" "$((t1-t0))" "$rc" "$n" >> "$OUT/timing.tsv"
echo "$A rc=$rc loci=$n secs=$((t1-t0))"
WEOF
chmod +x "$OUT/worker.sh"
[ -f "$OUT/timing.tsv" ] || printf "animal\tdepth\tM\tseconds\texit\tloci_returned\n" > "$OUT/timing.tsv"
echo "== 2. genotyping ($JOBS parallel, 1 thread each) $(date)"
printf "%s\n" $ANIMALS | xargs -P $JOBS -I{} "$OUT/worker.sh" {} "$OUT" "$OLD" "$PENV" "$REF"
echo "== 3. timing"; column -t "$OUT/timing.tsv" 2>/dev/null || cat "$OUT/timing.tsv"
ndone=$(ls "$OUT"/runs/*/.done 2>/dev/null | wc -l); echo "animals complete: $ndone / 22"
echo "== 4. aggregate + pre-set go rule"
python3 -I "$HERE/bbg_gate1_aggregate.py" "$PILOT" "$HERE/heldout_animals_20261203.txt" "$OUT/gt" "$OUT/summary" | tee "$OUT/summary_stdout.txt"
[ "$ndone" = 22 ] || echo "INCOMPLETE: re-run with this folder as argument to resume the missing animals."
tar --exclude='runs/*/*.json.gz' -czf "$OUT.tar.gz" -C "$HOME" "$(basename "$OUT")" && echo "tarball: $OUT.tar.gz"
