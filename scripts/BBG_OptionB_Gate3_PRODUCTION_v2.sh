#!/usr/bin/env bash
# Gate 3 production: genotype the WHOLE catalogue (autosomal DEL/INS) with Paragraph 2.3 per animal. Same recipe as Gate 2 (--threads 1, -M = ceil(20 x depth)).
# SET-II animals: native BAM at their realised depth. Deep animals: the whole dedup BAM down-sampled to 10x with `samtools view -s` (same seed 20261203 as Gate 2),
# the temporary BAM is deleted after the animal. One animal at a time; the catalogue is cut into fixed contiguous shards of SHARD_SIZE loci and shards run
# as concurrent --threads 1 jobs (hard cap 4, nice 15). Source BAMs/catalogue only READ. Writes ONLY to a new folder under /data/bbg_optionb_gate3/. No network.
# MODE=pilot (default): 3 SET-II animals (lowest / median / highest depth) -> tests rate, depth dependence, call rate. MODE=full: all animals in the table.
# Needs beside this script: bbg_gate3_tools.py test_gate3_tools.py bbg_gate2_prep.py ; and the animal table (built by bbg_gate3_tools.py table).
# Pre-flight:  CHECK_ONLY=1 bash this.sh ANIMAL_TABLE.tsv
# Launch:      tmux new -s bbg_g3 "MODE=pilot bash ~/BBG_OptionB_Gate3_PRODUCTION.sh ~/gate3_animals.tsv; echo FINISHED; exec bash"
# v2 adds TARGET=<x> (deep down-sampling target, default 10) and TAG=<label> (run-folder label, e.g. H5 for a depth-harmonised sensitivity run). Defaults reproduce v1 exactly.
# Resume:      RESUME=/data/bbg_optionb_gate3/BBG_OptionB_Gate3Prod_<stamp> MODE=... bash this.sh TABLE   (done animals/shards are skipped)
set -uo pipefail
umask 077
HERE=$(cd "$(dirname "$0")" && pwd)
HOME_=${HOME_OVERRIDE:-$HOME}
STEP6=${STEP6:-$HOME_/BBG_OptionB_Gate1_Step6_20261203_115739}
CAT=${CAT:-/data/bbg_pangenome/03_sv/concordance/BBG_autosomal_SVs.vcf.gz}
PENV=${PENV:-$HOME_/conda_envs/bbg_paragraph}
REF=${REF:-/data/db/reference/goat_ARS1.fna}
OUTROOT=${OUTROOT:-/data/bbg_optionb_gate3}
MODE=${MODE:-pilot}; JOBS=${JOBS:-4}; CAP=4; SHARD_SIZE=${SHARD_SIZE:-500}; TARGET=${TARGET:-10}; TAG=${TAG:-}; SEED=20261203; MIN_FREE_GB=${MIN_FREE_GB:-150}
die() { echo "ABORT: $*"; exit 1; }
[ $# -ge 1 ] || die "usage: [MODE=pilot|full] bash $0 ANIMAL_TABLE.tsv"; TABLE=$(readlink -f "$1"); [ -f "$TABLE" ] || die "animal table missing"
case "$MODE" in pilot|full) ;; *) die "MODE must be pilot or full";; esac
[[ "$TARGET" =~ ^[0-9]+(\.[0-9]+)?$ ]] && awk -v t="$TARGET" 'BEGIN{exit !(t>=1 && t<=40)}' || die "TARGET must be a number between 1 and 40 (deep animals are down-sampled to it)"
[[ "$TAG" =~ ^[A-Za-z0-9]{0,12}$ ]] || die "TAG must be 0-12 letters/digits"
[ "$JOBS" -ge 1 ] && [ "$JOBS" -le "$CAP" ] || die "JOBS must be 1..$CAP"
[ -n "${HOME_OVERRIDE:-}${SHARD_TEST:-}" ] && echo "WARNING: test overrides active"
if [ -n "${RESUME:-}" ]; then OUT=$(readlink -f "$RESUME"); case "$OUT" in "$OUTROOT"/BBG_OptionB_Gate3Prod_*) ;; *) die "RESUME must be under $OUTROOT and named BBG_OptionB_Gate3Prod_*";; esac; [ -d "$OUT" ] || die "resume dir missing"
elif [ "${CHECK_ONLY:-0}" = 1 ]; then OUT=$(mktemp -d); trap 'rm -rf "$OUT"' EXIT
else mkdir -p "$OUTROOT" || die "cannot create $OUTROOT"; OUT=$OUTROOT/BBG_OptionB_Gate3Prod_${TAG:+${TAG}_}$(date +%Y%m%d_%H%M%S); mkdir "$OUT" || die "cannot create $OUT"; fi
mkdir -p "$OUT/gt" "$OUT/units" "$OUT/logs" "$OUT/shards" "$OUT/animals" "$OUT/runs" "$OUT/tmpbam"
exec > >(tee -a "$OUT/gate3.log") 2>&1
echo "== $(date) | Gate 3 production | MODE=$MODE target=${TARGET}x tag=${TAG:-none} jobs=$JOBS shard=$SHARD_SIZE | out=$OUT"
command -v bcftools >/dev/null || die "bcftools not found"
[ -f "$CAT" ] || die "catalogue missing"; [ -f "$REF" ] || die "reference missing"; [ -f "$PENV/bin/multigrmpy.py" ] || die "multigrmpy.py not found"
SAM=$(command -v samtools || true); [ -z "$SAM" ] && [ -x "$PENV/bin/samtools" ] && SAM=$PENV/bin/samtools
head -1 "$TABLE" | grep -q '^animal	cohort	bam	depth	template$' || die "animal table header unexpected"
echo "== 0. tests"; (cd "$HERE" && python3 -m unittest test_gate3_tools 2>&1 | tail -3) || die "tests failed"
echo "== 1. catalogue shards"
if [ ! -s "$OUT/catalogue_sites.vcf" ]; then bcftools view -G -Ov "$CAT" > "$OUT/catalogue_sites.vcf" || die "catalogue sites extract"; fi
python3 -I "$HERE/bbg_gate3_tools.py" shardall --catalogue "$OUT/catalogue_sites.vcf" --size "$SHARD_SIZE" --out "$OUT/shards" | tee "$OUT/shards.txt" || die "shardall"
NLOCI=$(sed -n 's/^loci \([0-9]*\) shards.*/\1/p' "$OUT/shards.txt"); NSH=$(ls "$OUT"/shards/s*.vcf | wc -l); [ -n "$NLOCI" ] && [ "$NSH" -ge 1 ] || die "no shards"
if [ "$MODE" = pilot ]; then ANIMALS=$(python3 -I "$HERE/bbg_gate3_tools.py" pilot --table "$TABLE") || die "pilot selection"; else ANIMALS=$(awk 'NR>1{print $1}' "$TABLE"); fi
for a in $ANIMALS; do [[ "$a" =~ ^[A-Za-z0-9_]+$ ]] || die "bad animal name $a"; grep -q "^$a	" "$TABLE" || die "$a not in table"; done
echo "animals ($MODE): $(echo $ANIMALS | wc -w) | loci $NLOCI | shards $NSH"; echo "$ANIMALS" | tr ' ' '\n' | head -5 | tr '\n' ' '; echo
if awk 'NR>1 && $2=="deep"' "$TABLE" | grep -q . && [ "$MODE" = full ]; then [ -n "$SAM" ] || die "samtools not found (needed for deep animals)"; fi
if [ "${CHECK_ONLY:-0}" = 1 ]; then echo CHECK_OK; exit 0; fi
cat > "$OUT/worker.sh" <<'WEOF'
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
WEOF
chmod 700 "$OUT/worker.sh"
[ -f "$OUT/timing.tsv" ] || printf "animal\tshard\tloci\tseconds\texit\n" > "$OUT/timing.tsv"
[ -f "$OUT/animals.tsv" ] || printf "animal\tcohort\tdepth_used\tM\tstatus\tseconds\tload_at_end\n" > "$OUT/animals.tsv"
FAILED=0
for A in $ANIMALS; do
  [ -f "$OUT/animals/$A.done" ] && { echo "skip $A (done)"; continue; }
  IFS=$'\t' read -r _ COH BAM DEP TPL < <(awk -F'\t' -v a="$A" '$1==a{print}' "$TABLE")
  avail=$(df --output=avail -BG "$OUTROOT" 2>/dev/null | tail -1 | tr -dc 0-9); [ "${avail:-0}" -ge "$MIN_FREE_GB" ] || die "free space ${avail:-?} GB < $MIN_FREE_GB GB before $A"
  t0=$(date +%s); BAMIN=$BAM; DUSE=$DEP; TMPB=""
  if [ "$COH" = deep ] && awk -v d="$DEP" -v t="$TARGET" 'BEGIN{exit !(d>t)}'; then
    SARG=$(python3 -I "$HERE/bbg_gate2_prep.py" sarg "$DEP" "$TARGET" "$SEED") || { echo "sarg failed $A"; FAILED=$((FAILED+1)); continue; }
    TMPB=$OUT/tmpbam/$A.${TARGET}x.bam; rm -f "$TMPB" "$TMPB.bai"
    echo "[$A] down-sampling $DEP x -> ${TARGET}x ($(date +%T))"
    nice -n 15 ionice -c3 "$SAM" view -@ 4 -b -h -s "$SARG" -o "$TMPB.tmp" "$BAM" && mv "$TMPB.tmp" "$TMPB" && "$SAM" index -@ 4 "$TMPB" || { echo "down-sampling failed $A"; rm -f "$TMPB" "$TMPB.tmp"; FAILED=$((FAILED+1)); continue; }
    BAMIN=$TMPB; DUSE=$TARGET
  fi
  M=$(python3 -I "$HERE/bbg_gate2_prep.py" m "$DUSE") || { echo "M failed $A"; FAILED=$((FAILED+1)); continue; }
  echo "[$A] $COH depth_used=$DUSE M=$M | $(date +%T) | load $(cut -d' ' -f1-3 /proc/loadavg)"
  (cd "$OUT/shards" && ls s*.vcf | sed 's/\.vcf$//') | xargs -P "$JOBS" -I{} "$OUT/worker.sh" "$A" {} "$OUT" "$BAMIN" "$DUSE" "$M" "$PENV" "$REF" "$TPL"
  [ -n "$TMPB" ] && rm -f "$TMPB" "$TMPB.bai"
  ND=$(ls "$OUT/units/$A"/*.done 2>/dev/null | wc -l); st=FAILED
  if [ "$ND" = "$NSH" ]; then
    (cd "$OUT/shards" && ls s*.vcf | sed 's/\.vcf$//') | while read -r s; do cat "$OUT/units/$A/$s.gt.tsv"; done > "$OUT/gt/$A.gt.tsv.tmp"
    if [ "$(wc -l < "$OUT/gt/$A.gt.tsv.tmp")" = "$NLOCI" ]; then mv "$OUT/gt/$A.gt.tsv.tmp" "$OUT/gt/$A.gt.tsv"; touch "$OUT/animals/$A.done"; rm -rf "$OUT/units/$A"; st=DONE; else rm -f "$OUT/gt/$A.gt.tsv.tmp"; fi
  fi
  [ "$st" = DONE ] || FAILED=$((FAILED+1))
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$A" "$COH" "$DUSE" "$M" "$st" "$(( $(date +%s)-t0 ))" "$(cut -d' ' -f1 /proc/loadavg)" >> "$OUT/animals.tsv"
  echo "[$A] $st in $(( $(date +%s)-t0 )) s (shards done $ND/$NSH)"
  [ "$FAILED" -lt 3 ] || die "3 animals failed; stopping (resume later with RESUME=$OUT)"
done
echo "== summary"; column -t "$OUT/animals.tsv" 2>/dev/null || cat "$OUT/animals.tsv"
python3 -I "$HERE/bbg_gate3_tools.py" callstats --gt-dir "$OUT/gt" --table "$TABLE" --out "$OUT/animal_calls.tsv" && { column -t "$OUT/animal_calls.tsv" 2>/dev/null || cat "$OUT/animal_calls.tsv"; }
python3 -I - "$OUT/timing.tsv" <<'PY'
import csv, sys
r = [x for x in csv.DictReader(open(sys.argv[1]), delimiter="\t") if x["exit"] == "0"]
if r:
    s = sum(float(x["seconds"]) for x in r); n = sum(int(x["loci"]) for x in r)
    print("unit-time: %d shards, %d loci, %.2f s per locus per job (job-seconds)" % (len(r), n, s / n))
PY
echo "failed animals: $FAILED"
tar -czf "$OUT.tar.gz" -C "$OUTROOT" "$(basename "$OUT")/gt" "$(basename "$OUT")/animals.tsv" "$(basename "$OUT")/animal_calls.tsv" "$(basename "$OUT")/timing.tsv" "$(basename "$OUT")/gate3.log" 2>/dev/null && echo "tarball: $OUT.tar.gz"
