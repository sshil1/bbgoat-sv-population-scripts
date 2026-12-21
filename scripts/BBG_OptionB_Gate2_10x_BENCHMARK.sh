#!/usr/bin/env bash
# Gate 2b: empirical 10x benchmark (same design, same frozen rules as the 5x run; nothing re-tuned). For each of the 22 deep animals: downsample the WHOLE deduplicated BAM to 10x with
# `samtools view -s` (read pairs kept together, same seed for every animal), run Paragraph 2.3 with the Step 6 recipe on the 2,021
# frozen pilot loci, then compare with the Step 6 full-depth genotypes under RULES FIXED IN ADVANCE (bbg_gate2_compare.py header).
# Same seed as the 5x run (20261203): the 10x read set is expected to contain the 5x read set. Source BAMs are only READ.
# Writes ONLY to a new folder under /data/bbg_optionb_gate2/. No network.
# CONTROL first (189f, 100 trial loci, original full-depth BAM, no downsampling): must reproduce the earlier Step 5/6 calls (>=99%,
# genotype + filter SET compared) - this checks that the run itself is reproducible before any downsampled result is produced.
# Needs beside this script: bbg_gate2_prep.py bbg_gate2_compare.py bbg_gate2_depthcmp.py test_bbg_gate2.py heldout_animals_20261203.txt
# Launch (tmux from the first command; window stays open at the end):
#   tmux new -s bbg_gate2_10x "bash ~/BBG_OptionB_Gate2_10x_BENCHMARK.sh; echo FINISHED; exec bash"
# Resume after an interruption:  bash this.sh /data/bbg_optionb_gate2/BBG_OptionB_Gate2x10_<stamp>
set -uo pipefail
umask 077
HERE=$(cd "$(dirname "$0")" && pwd)
OLD=$HOME/BBG_SV_extension_20261117
STEP2=$HOME/BBG_OptionB_Gate1_Step2_20261202_185520
STEP6=$HOME/BBG_OptionB_Gate1_Step6_20261203_115739
TRIAL_VCF=$HOME/BBG_OptionB_Gate1_Step4_20261203_113832/trial/trial_sites.vcf
PILOT=$STEP2/pilot_loci.tsv
PILOT_SHA=b7fdf9173d461937082b33dc5232c018cbd98d344da18070ecff7b5604a6bf03
VCF=/data/bbg_pangenome/03_sv/concordance/BBG_autosomal_SVs.vcf.gz
PENV=$HOME/conda_envs/bbg_paragraph
REF=/data/db/reference/goat_ARS1.fna
OUTROOT=/data/bbg_optionb_gate2
FIVEX=$OUTROOT/BBG_OptionB_Gate2_20261203_180050/summary/gate2_strata.tsv
FIVEX_SHA=ed15550d0a7dfd03188c09bd7d2c8b1fdbdfc04f437c52699b87c0a1b99cd232
TARGET=10; SEED=20261203; JOBS=4; SAMTHREADS=4; CONTROL_ANIMAL=189f
ANIMALS="116f 189f 1buck_m_ 2183f 246f 2869f 3237m 369m 4_Female 4lb__f_ 584f 7ps__f_ 803m 814m 836m 849m 855m 9ks__f_ Bk_6__m_ Hir_13_m_ Hir_5f Kh_5__m_"
HELDOUT_EXPECT="2183f 246f 369m 4_Female 4lb__f_ 584f 849m Hir_13_m_"
die() { echo "ABORT: $*"; exit 1; }
if [ $# -ge 1 ]; then OUT=$(readlink -f "$1"); case "$OUT" in "$OUTROOT"/BBG_OptionB_Gate2x10_*) ;; *) die "resume dir must be under $OUTROOT and named BBG_OptionB_Gate2x10_*";; esac; [ -d "$OUT" ] || die "resume dir missing"
else mkdir -p "$OUTROOT" || die "cannot create $OUTROOT (permission?)"; OUT=$OUTROOT/BBG_OptionB_Gate2x10_$(date +%Y%m%d_%H%M%S); mkdir "$OUT" || die "cannot create $OUT"; fi
mkdir -p "$OUT/bam" "$OUT/gt" "$OUT/runs" "$OUT/logs" "$OUT/ctrl"
exec > >(tee -a "$OUT/gate2.log") 2>&1
echo "== $(date) | 10x run | out=$OUT | target=${TARGET}x seed=$SEED jobs=$JOBS samtools_threads=$SAMTHREADS"
for a in $ANIMALS; do [[ "$a" =~ ^[A-Za-z0-9_]+$ ]] || die "bad animal name $a"; done
[ "$(echo $ANIMALS | wc -w)" = 22 ] || die "animal list != 22"
[ "$(sort "$HERE/heldout_animals_20261203.txt" | tr '\n' ' ')" = "$(echo $HELDOUT_EXPECT | tr ' ' '\n' | sort | tr '\n' ' ')" ] || die "held-out list differs from the frozen 8"
SAM=$(command -v samtools || true); [ -z "$SAM" ] && [ -x "$PENV/bin/samtools" ] && SAM=$PENV/bin/samtools; [ -n "$SAM" ] || die "samtools not found"
command -v bcftools >/dev/null || die "bcftools not found"
$SAM --version | head -1
avail=$(df --output=avail -BG "$OUTROOT" | tail -1 | tr -dc 0-9); [ "${avail:-0}" -ge 1000 ] || die "less than 1000 GB free under $OUTROOT (22 x ~30 GB of 10x BAMs)"
[ "$(sha256sum "$PILOT" | cut -d' ' -f1)" = "$PILOT_SHA" ] || die "pilot_loci.tsv hash differs from the frozen draw"
[ "$(ls "$STEP6"/gt/*.gt.tsv 2>/dev/null | wc -l)" = 22 ] || die "Step 6 genotype files != 22"
[ -s "$FIVEX" ] || die "5x strata table missing: $FIVEX"
[ "$(sha256sum "$FIVEX" | cut -d' ' -f1)" = "$FIVEX_SHA" ] || die "5x strata table differs from the one I reviewed"
echo "== 0. tests"; (cd "$HERE" && python3 -m unittest test_bbg_gate2 2>&1 | tail -3) || die "tests failed"
echo "== 1. inputs"
cp "$STEP6/pilot_input.vcf" "$OUT/pilot_input.vcf"; [ "$(bcftools view -H "$OUT/pilot_input.vcf" | wc -l)" = 2021 ] || die "pilot_input.vcf is not 2,021 records"
bcftools view -G "$TRIAL_VCF" -Ov -o "$OUT/ctrl/trial_input.vcf" || die "trial vcf"; echo "control loci: $(bcftools view -H "$OUT/ctrl/trial_input.vcf" | wc -l)"
bcftools query -s D01 -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n' "$VCF" > "$OUT/truth_D01_HiFi.tsv" || die "truth extract"
sha256sum "$OUT/pilot_input.vcf"
cat > "$OUT/worker.sh" <<'WEOF'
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
WEOF
chmod 700 "$OUT/worker.sh"
echo "== 2. CONTROL: $CONTROL_ANIMAL, 100 trial loci, original BAM, NO downsampling (reproducibility)"
if [ ! -s "$OUT/ctrl/control_result.txt" ]; then
  "$OUT/worker.sh" control "$CONTROL_ANIMAL" "$OUT" "$OLD" "$PENV" "$REF" "$SAM" "$TARGET" "$SEED" "$HERE" "$SAMTHREADS" || die "control run failed"
  python3 -I "$HERE/bbg_gate2_compare.py" control "$STEP6/gt/$CONTROL_ANIMAL.gt.tsv" "$OUT/ctrl/$CONTROL_ANIMAL.control.gt.tsv" | tee "$OUT/ctrl/control_result.txt"
fi
cat "$OUT/ctrl/control_result.txt"
frac=$(sed -n 's/.*fraction=\([0-9.]*\).*/\1/p' "$OUT/ctrl/control_result.txt")
awk -v f="${frac:-0}" 'BEGIN{exit !(f>=0.99)}' || die "control identity ${frac:-NA} < 0.99: the genotyping run is not reproducible. Do not interpret; send me ctrl/ and logs/."
[ -f "$OUT/timing.tsv" ] || printf "animal\tdepth_in\tM\tseconds\texit\tloci_returned\n" > "$OUT/timing.tsv"
[ -f "$OUT/fractions.tsv" ] || printf "animal\tdepth_in\trecords_full\trecords_down\trealised_fraction\texpected_fraction\tcheck\n" > "$OUT/fractions.tsv"
echo "== 3. downsample whole BAM + genotype ($JOBS animals at once) $(date)"
printf "%s\n" $ANIMALS | xargs -P $JOBS -I{} "$OUT/worker.sh" bench {} "$OUT" "$OLD" "$PENV" "$REF" "$SAM" "$TARGET" "$SEED" "$HERE" "$SAMTHREADS"
echo "== 4. timing and realised fractions"; column -t "$OUT/timing.tsv"; column -t "$OUT/fractions.tsv"
ndone=$(ls "$OUT"/runs/*/.done 2>/dev/null | wc -l); echo "animals complete: $ndone / 22; fraction FLAGs: $(grep -c FLAG "$OUT/fractions.tsv")"
echo "== 5. compare with Step 6 full-depth genotypes (rules fixed in advance)"
python3 -I "$HERE/bbg_gate2_compare.py" bench "$PILOT" "$HERE/heldout_animals_20261203.txt" "$STEP6/gt" "$OUT/gt" "$STEP6/summary/stratum_verdicts.tsv" "$OUT/summary" "$OUT/truth_D01_HiFi.tsv" 803m --label ${TARGET}x | tee "$OUT/summary_stdout.txt"
echo "== 6. descriptive 5x vs ${TARGET}x (no verdicts added or changed)"
python3 -I "$HERE/bbg_gate2_depthcmp.py" "$FIVEX" "$OUT/summary/gate2_strata.tsv" 5x ${TARGET}x "$OUT/summary/gate2_5x_vs_${TARGET}x.tsv" | tee "$OUT/summary_5x_vs_${TARGET}x.txt"
[ "$ndone" = 22 ] || echo "INCOMPLETE: re-run with this folder as argument to resume the missing animals."
tar --exclude='bam' --exclude='runs/*/*.json.gz' -czf "$OUT.tar.gz" -C "$OUTROOT" "$(basename "$OUT")" && echo "tarball: $OUT.tar.gz"
