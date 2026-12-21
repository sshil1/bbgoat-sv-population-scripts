#!/usr/bin/env bash
# Gate 3 timing trial (NO accuracy claim). Animal 836, native SET-II BAM (5.869x, Paragraph -M 118, same recipe as Gate 2).
# 2,000 random autosomal DEL/INS catalogue loci that are NOT in the 2,021 pilot set (seed 20261206), genotyped as 4, 2, then 1 concurrent shards
# (--threads 1 each, nice 15, hard cap 4 jobs). Measures wall time, speed-up from sharding on this loaded server, and projected days for the whole
# catalogue x 115 animals. Checks that shard levels give identical genotypes (sharding integrity). Source BAM/catalogue only READ.
# Writes ONLY to a new folder under /data/bbg_optionb_gate3/. No network.
# Needs beside this script: bbg_gate3_trial.py test_gate3_trial.py bbg_gate2_prep.py
# Pre-flight only:  CHECK_ONLY=1 bash ~/BBG_OptionB_Gate3_TIMING_TRIAL.sh
# Launch (tmux from the first command):
#   tmux new -s bbg_g3trial "bash ~/BBG_OptionB_Gate3_TIMING_TRIAL.sh; echo FINISHED; exec bash"
# Resume: bash this.sh /data/bbg_optionb_gate3/BBG_OptionB_Gate3Trial_<stamp>   (finished shards are skipped)
set -uo pipefail
umask 077
HERE=$(cd "$(dirname "$0")" && pwd)
HOME_=${HOME_OVERRIDE:-$HOME}
OLD=${OLD:-$HOME_/BBG_SV_extension_20261117}
STEP6=${STEP6:-$HOME_/BBG_OptionB_Gate1_Step6_20261203_115739}
CAT=${CAT:-/data/bbg_pangenome/03_sv/concordance/BBG_autosomal_SVs.vcf.gz}
PENV=${PENV:-$HOME_/conda_envs/bbg_paragraph}
REF=${REF:-/data/db/reference/goat_ARS1.fna}
PRODROOT=${PRODROOT:-/data/BBGOATCHIP_V2/04_alignment/production}
OUTROOT=${OUTROOT:-/data/bbg_optionb_gate3}
ANIMAL=836; DEPTH=5.869; NLOCI=${NLOCI:-2000}; SEED=20261206; LEVELS="4 2 1"; CAP=4; NANIMALS=115
TPL=$OLD/cohort96_20261118/manifests/836m.tsv
die() { echo "ABORT: $*"; exit 1; }
[ -n "${HOME_OVERRIDE:-}${MIN_FREE_GB:-}${NLOCI_TEST:-}" ] && echo "WARNING: test overrides active"
if [ $# -ge 1 ]; then OUT=$(readlink -f "$1"); case "$OUT" in "$OUTROOT"/BBG_OptionB_Gate3Trial_*) ;; *) die "resume dir must be under $OUTROOT and named BBG_OptionB_Gate3Trial_*";; esac; [ -d "$OUT" ] || die "resume dir missing"
elif [ "${CHECK_ONLY:-0}" = 1 ]; then OUT=$(mktemp -d); trap 'rm -rf "$OUT"' EXIT
else mkdir -p "$OUTROOT" || die "cannot create $OUTROOT"; OUT=$OUTROOT/BBG_OptionB_Gate3Trial_$(date +%Y%m%d_%H%M%S); mkdir "$OUT" || die "cannot create $OUT"; fi
mkdir -p "$OUT/gt" "$OUT/runs" "$OUT/logs" "$OUT/shards"
exec > >(tee -a "$OUT/trial.log") 2>&1
echo "== $(date) | Gate 3 timing trial | out=$OUT | animal=$ANIMAL loci=$NLOCI levels='$LEVELS' cap=$CAP"
for l in $LEVELS; do [ "$l" -le "$CAP" ] || die "level $l exceeds job cap $CAP"; done
command -v bcftools >/dev/null || die "bcftools not found"
[ -f "$CAT" ] || die "catalogue missing: $CAT"; [ -f "$STEP6/pilot_input.vcf" ] || die "missing pilot_input.vcf"
[ -f "$TPL" ] || die "missing template manifest $TPL"; [ -f "$REF" ] || die "reference missing"; [ -f "$PENV/bin/multigrmpy.py" ] || die "multigrmpy.py not found"
cand=$(ls -d "$PRODROOT/$ANIMAL"/attempt_* 2>/dev/null | sort | tail -1); [ -n "$cand" ] || die "no attempt_* folder for $ANIMAL"
BAM=$cand/$ANIMAL.markdup.bam; [ -s "$BAM" ] || die "BAM missing: $BAM"; [ -f "$BAM.bai" ] || [ -f "${BAM%.bam}.bai" ] || [ -f "$BAM.csi" ] || die "no BAM index"
echo "BAM: $BAM"
echo "== 0. tests"; (cd "$HERE" && python3 -m unittest test_gate3_trial 2>&1 | tail -3) || die "tests failed"
echo "== 1. select loci and build shards"
bcftools view -G -Ov "$CAT" > "$OUT/catalogue_sites.vcf" || die "catalogue sites extract"
python3 -I "$HERE/bbg_gate3_trial.py" prep --catalogue "$OUT/catalogue_sites.vcf" --pilot "$STEP6/pilot_input.vcf" --n "$NLOCI" --seed "$SEED" --levels "$(echo $LEVELS | tr ' ' ',')" --out "$OUT/shards" | tee "$OUT/prep.txt" || die "prep failed (see message above)"
NCAT=$(sed -n 's/^n_delins_catalogue //p' "$OUT/prep.txt"); [ -n "$NCAT" ] || die "could not read catalogue DEL/INS count"
if [ "${CHECK_ONLY:-0}" = 1 ]; then echo CHECK_OK; exit 0; fi
avail=$(df --output=avail -BG "$OUTROOT" | tail -1 | tr -dc 0-9); [ "${avail:-0}" -ge "${MIN_FREE_GB:-20}" ] || die "low disk under $OUTROOT"
M=$(python3 -I "$HERE/bbg_gate2_prep.py" m "$DEPTH") || die "M calc"; echo "M=$M"
cat > "$OUT/worker.sh" <<'WEOF'
#!/usr/bin/env bash
# usage: worker.sh LEVEL SHARD OUT BAM DEPTH M PENV REF TPL ANIMAL
set -uo pipefail
L=$1; S=$2; OUT=$3; BAM=$4; D=$5; M=$6; PENV=$7; REF=$8; TPL=$9; A=${10}
ID=k${L}_s${S}; V=$OUT/shards/$ID.vcf; ODIR=$OUT/runs/$ID; GT=$OUT/gt/$ID.gt.tsv
[ -f "$ODIR/.done" ] && { echo "skip $ID"; exit 0; }
rm -rf "$ODIR"; rm -f "$GT"
awk -v a="$A" -v b="$BAM" -v d="$D" 'BEGIN{FS=OFS="\t"} NR==1{print} NR==2{$1=a; $2=b; $3=d; print}' "$TPL" > "$OUT/logs/$ID.manifest.tsv"
n_in=$(grep -vc '^#' "$V"); t0=$(date +%s)
timeout --signal=TERM --kill-after=15s 4h nice -n 15 ionice -c3 "$PENV/bin/python" "$PENV/bin/multigrmpy.py" \
  -i "$V" -m "$OUT/logs/$ID.manifest.tsv" -r "$REF" -o "$ODIR" --threads 1 -M "$M" > "$OUT/logs/$ID.paragraph.log" 2>&1
rc=$?; t1=$(date +%s)
if [ $rc = 0 ] && [ -s "$ODIR/genotypes.vcf.gz" ]; then
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%FT]\n' "$ODIR/genotypes.vcf.gz" > "$GT" && [ "$(wc -l < "$GT")" = "$n_in" ] && touch "$ODIR/.done" || rc=88
fi
flock "$OUT/timing.lock" printf "k%s\t%s\t%s\t%s\t%s\n" "$L" "$S" "$n_in" "$((t1-t0))" "$rc" >> "$OUT/timing.tsv"
echo "$ID rc=$rc loci=$n_in secs=$((t1-t0))"
WEOF
chmod 700 "$OUT/worker.sh"
[ -f "$OUT/timing.tsv" ] || printf "level\tshard\tloci\tseconds\texit\n" > "$OUT/timing.tsv"
for L in $LEVELS; do
  echo "== level k$L ($L concurrent) $(date) | load: $(cut -d' ' -f1-3 /proc/loadavg)" | tee -a "$OUT/load.log"
  seq 1 "$L" | xargs -P "$L" -I{} "$OUT/worker.sh" "$L" {} "$OUT" "$BAM" "$DEPTH" "$M" "$PENV" "$REF" "$TPL" "$ANIMAL" || true
  echo "   done k$L $(date) | load: $(cut -d' ' -f1-3 /proc/loadavg)" | tee -a "$OUT/load.log"
done
column -t "$OUT/timing.tsv"
echo "== summary"; python3 -I "$HERE/bbg_gate3_trial.py" summary --timing "$OUT/timing.tsv" --run "$OUT" --n-catalogue "$NCAT" --animals "$NANIMALS" | tee "$OUT/summary.txt"
tar --exclude='runs/*/*.json.gz' --exclude='catalogue_sites.vcf' -czf "$OUT.tar.gz" -C "$OUTROOT" "$(basename "$OUT")" && echo "tarball: $OUT.tar.gz"
