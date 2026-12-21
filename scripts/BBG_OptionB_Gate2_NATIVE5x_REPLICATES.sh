#!/usr/bin/env bash
# Gate 2c: native-5x replicate validation (DESCRIPTIVE; n=2 animals + 1 repeatability pair).
# Genotype the 2,021 frozen pilot loci on the NATIVE SET-II BAMs (no downsampling) of 836, 814, D863, D858 with the SAME Paragraph 2.3
# recipe as Gate 2 (--threads 1, -M = ceil(20 x realised depth)), then compare with:
#   836 vs 836m and 814 vs 814m  : native 5x vs the deep animal's Step 6 full-depth genotype (reference, NOT truth), and against the
#                                  Gate 2 down-sampled-5x result of the same deep animal (proxy check: native within 2.0 pp of down-sampled).
#   D863 vs D858                 : native repeatability (same animal, two IDs).
# Source BAMs are only READ. Writes ONLY to a new folder under /data/bbg_optionb_gate2/. No network. Rules frozen: see bbg_native5x_compare.py header.
# Needs beside this script: bbg_gate2_prep.py bbg_native5x_compare.py test_bbg_native5x.py
# Launch (tmux from the first command; window stays open):
#   tmux new -s bbg_native5x "bash ~/BBG_OptionB_Gate2_NATIVE5x_REPLICATES.sh; echo FINISHED; exec bash"
# Pre-flight only:   CHECK_ONLY=1 bash ~/BBG_OptionB_Gate2_NATIVE5x_REPLICATES.sh
# Resume:            bash this.sh /data/bbg_optionb_gate2/BBG_OptionB_Gate2NATIVE5x_<stamp>
set -uo pipefail
umask 077
HERE=$(cd "$(dirname "$0")" && pwd)
HOME_=${HOME_OVERRIDE:-$HOME}
OLD=${OLD:-$HOME_/BBG_SV_extension_20261117}
STEP2=${STEP2:-$HOME_/BBG_OptionB_Gate1_Step2_20261202_185520}
STEP6=${STEP6:-$HOME_/BBG_OptionB_Gate1_Step6_20261203_115739}
PILOT=${PILOT:-$STEP2/pilot_loci.tsv}
PILOT_SHA=${PILOT_SHA_TEST_OVERRIDE:-b7fdf9173d461937082b33dc5232c018cbd98d344da18070ecff7b5604a6bf03}
PENV=${PENV:-$HOME_/conda_envs/bbg_paragraph}
REF=${REF:-/data/db/reference/goat_ARS1.fna}
OUTROOT=${OUTROOT:-/data/bbg_optionb_gate2}
PRODROOT=${PRODROOT:-/data/BBGOATCHIP_V2/04_alignment/production}
DOWN5_GT=${DOWN5_GT:-$OUTROOT/BBG_OptionB_Gate2_20261203_180050/gt}   # Gate 2 down-sampled-5x genotypes of the deep animals
TEMPLATE_ANIMAL=836m                                                  # manifest layout is copied from this animal's Gate 2 manifest
JOBS=${JOBS:-2}
# animal:realised depth (from the SET-II depth table, 6 Dec). Paragraph -M = ceil(20 x depth).
NATIVE="836:5.869 814:5.402 D863:5.094 D858:5.214"
die() { echo "ABORT: $*"; exit 1; }
if [ $# -ge 1 ]; then OUT=$(readlink -f "$1"); case "$OUT" in "$OUTROOT"/BBG_OptionB_Gate2NATIVE5x_*) ;; *) die "resume dir must be under $OUTROOT and named BBG_OptionB_Gate2NATIVE5x_*";; esac; [ -d "$OUT" ] || die "resume dir missing"
elif [ "${CHECK_ONLY:-0}" = 1 ]; then OUT=$(mktemp -d); trap 'rm -rf "$OUT"' EXIT
else mkdir -p "$OUTROOT" || die "cannot create $OUTROOT"; OUT=$OUTROOT/BBG_OptionB_Gate2NATIVE5x_$(date +%Y%m%d_%H%M%S); mkdir "$OUT" || die "cannot create $OUT"; fi
mkdir -p "$OUT/gt" "$OUT/runs" "$OUT/logs"
exec > >(tee -a "$OUT/native5x.log") 2>&1
[ -n "${PILOT_SHA_TEST_OVERRIDE:-}${HOME_OVERRIDE:-}${MIN_FREE_GB:-}" ] && echo "WARNING: test overrides active (PILOT_SHA_TEST_OVERRIDE/HOME_OVERRIDE/MIN_FREE_GB)"
echo "== $(date) | native-5x replicates | out=$OUT | jobs=$JOBS"
MAN_TPL=$OLD/cohort96_20261118/manifests/$TEMPLATE_ANIMAL.tsv
for p in $NATIVE; do a=${p%%:*}; d=${p##*:}; [[ "$a" =~ ^[A-Za-z0-9_]+$ ]] || die "bad animal name $a"; [[ "$d" =~ ^[0-9]+\.[0-9]+$ ]] || die "bad depth $d"; done
command -v bcftools >/dev/null || die "bcftools not found"
[ "$(sha256sum "$PILOT" | cut -d' ' -f1)" = "$PILOT_SHA" ] || die "pilot_loci.tsv hash differs from the frozen draw"
[ -f "$STEP6/pilot_input.vcf" ] || die "missing $STEP6/pilot_input.vcf"
[ "$(bcftools view -H "$STEP6/pilot_input.vcf" | wc -l)" = 2021 ] || die "pilot_input.vcf is not 2,021 records"
for d in 836m 814m; do [ -s "$STEP6/gt/$d.gt.tsv" ] || die "missing full-depth genotypes $STEP6/gt/$d.gt.tsv"; [ -s "$DOWN5_GT/$d.gt.tsv" ] || die "missing Gate 2 down-sampled-5x genotypes $DOWN5_GT/$d.gt.tsv (set DOWN5_GT=...)"; done
[ -f "$MAN_TPL" ] || die "missing template manifest $MAN_TPL"
[ "$(awk 'NR==2{print NF}' "$MAN_TPL")" -ge 3 ] || die "template manifest has <3 columns"
[ -x "$PENV/bin/multigrmpy.py" ] || [ -f "$PENV/bin/multigrmpy.py" ] || die "multigrmpy.py not found in $PENV/bin"
[ -f "$REF" ] || die "reference missing: $REF"
echo "== 0. tests"; (cd "$HERE" && python3 -m unittest test_bbg_native5x 2>&1 | tail -3) || die "tests failed"
echo "== 1. native BAMs"
: > "$OUT/native_bams.tsv"
for p in $NATIVE; do a=${p%%:*}; d=${p##*:}
  cand=$(ls -d "$PRODROOT/$a"/attempt_* 2>/dev/null | sort | tail -1)
  [ -n "$cand" ] || die "no attempt_* folder for $a under $PRODROOT"
  bam=$cand/$a.markdup.bam
  [ -s "$bam" ] || die "BAM missing/empty: $bam"
  [ -f "$bam.bai" ] || [ -f "${bam%.bam}.bai" ] || [ -f "$bam.csi" ] || die "no BAM index for $a"
  printf "%s\t%s\t%s\n" "$a" "$bam" "$d" >> "$OUT/native_bams.tsv"
done
cat "$OUT/native_bams.tsv"
if [ "${CHECK_ONLY:-0}" = 1 ]; then echo CHECK_OK; exit 0; fi
avail=$(df --output=avail -BG "$OUTROOT" | tail -1 | tr -dc 0-9); [ "${avail:-0}" -ge "${MIN_FREE_GB:-50}" ] || die "less than ${MIN_FREE_GB:-50} GB free under $OUTROOT"
cp "$STEP6/pilot_input.vcf" "$OUT/pilot_input.vcf"
cat > "$OUT/worker.sh" <<'WEOF'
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
WEOF
chmod 700 "$OUT/worker.sh"
[ -f "$OUT/timing.tsv" ] || printf "animal\tdepth\tM\tseconds\texit\tloci_returned\n" > "$OUT/timing.tsv"
echo "== 2. genotype ($JOBS at once) $(date)"
while IFS=$'\t' read -r a bam d; do printf '%s\t%s\t%s\n' "$a" "$bam" "$d"; done < "$OUT/native_bams.tsv" |
  xargs -P "$JOBS" -L1 bash -c '"$0/worker.sh" "$1" "$2" "$3" "$0" "'"$PENV"'" "'"$REF"'" "'"$MAN_TPL"'" "'"$HERE"'"' "$OUT" 2>&1 || true
column -t "$OUT/timing.tsv"
ndone=$(ls "$OUT"/runs/*/.done 2>/dev/null | wc -l); echo "animals complete: $ndone / 4"
[ "$ndone" = 4 ] || { echo "INCOMPLETE: re-run with this folder as argument to resume."; exit 2; }
for a in 836 814 D863 D858; do [ "$(wc -l < "$OUT/gt/$a.gt.tsv")" = 2021 ] || die "$a returned $(wc -l < "$OUT/gt/$a.gt.tsv") loci, expected 2021"; done
echo "== 3. compare (descriptive)"
python3 -I "$HERE/bbg_native5x_compare.py" run --pilot "$PILOT" --full-dir "$STEP6/gt" --down5-dir "$DOWN5_GT" --native-dir "$OUT/gt" --out "$OUT/summary" | tee "$OUT/summary_stdout.txt"
tar --exclude='runs/*/*.json.gz' -czf "$OUT.tar.gz" -C "$OUTROOT" "$(basename "$OUT")" && echo "tarball: $OUT.tar.gz"
