#!/usr/bin/env bash
# bbg_kinship_rerun_all96.sh
# Re-run the identity / kinship screen on ALL 96 SET-II animals + the 22 deep animals.
#
# Why all 96 and not just the 15 missing ones: `bcftools call -mv` is a joint
# multi-sample call, so genotypes depend on which animals are in the call. The
# 15 late animals must be called together with the other 81 to stay comparable.
#
# Recipe is copied from the original run (shell history, 4-5 Dec 2026):
#   bcftools mpileup -f REF -T sites.tsv -b bams.txt -q 20 -Q 20 -a AD,DP
#     | bcftools call -mv | bcftools view -m2 -M2 -v snps
#   bcftools merge -m none new96.vcf.gz deep22.vcf.gz
#   plink2 --geno 0.2 --maf 0.05 --make-king-table --king-table-filter 0.0442
#
# Safety: writes ONLY into a new, time-stamped output folder and to a new report
# file. It never overwrites or deletes anything (no rm, no mv, no -f overwrite).
# CHECK_ONLY=1 runs the pre-flight checks and stops.
set -euo pipefail
umask 027

BASE="${BASE:-/data/BBGOATCHIP_V2}"
OLD="$BASE/06_variant_calling/kinship"
STAMP="$(date +%Y%m%d_%H%M%S)"
OUT="${OUT:-$BASE/06_variant_calling/kinship_v2_$STAMP}"
REF="${REF:-/data/db/reference/goat_ARS1.fna}"
STATUS="${STATUS:-$BASE/logs/SETII_production/production_status.tsv}"
SCRIPTS="${SCRIPTS:-$BASE/scripts}"
REPORT="${REPORT:-$BASE/16_reports/kinship_gate_report_v2.tsv}"

EXPECT_NEW=96
EXPECT_DEEP=22
EXPECT_SITES=38637
MIN_FREE_GB=20
THREADS_MPILEUP=4
THREADS_PLINK=8

# The 15 SET-II animals that were missing from the first screen (reporting only).
NEW15="S_10 S11 S12 S_13 S14 S_15 S_16 S_17 S19 S_2 S3 S4 S6 S_8 S_9"

log() { printf '%s  %s\n' "$(date +%FT%T)" "$*"; }
die() { printf 'ABORT: %s\n' "$*" >&2; exit 1; }

# ---------------------------------------------------------------- 0. pre-flight
for t in bcftools plink2 python3 awk sort comm sha256sum df; do
  command -v "$t" >/dev/null 2>&1 || die "tool not found on PATH: $t"
done

for f in "$REF" "$REF.fai" "$STATUS" "$OLD/sites.tsv" "$OLD/deep22.vcf.gz" \
         "$OLD/deep22.vcf.gz.csi" "$OLD/deep22.txt" "$OLD/new96.txt" \
         "$OLD/kin.kin0" "$SCRIPTS/kinship_gate.py" "$SCRIPTS/test_kinship_gate.py"; do
  [ -s "$f" ] || die "missing or empty input: $f"
done

[ ! -e "$OUT" ]    || die "output folder already exists (will not overwrite): $OUT"
[ ! -e "$REPORT" ] || die "report already exists (will not overwrite): $REPORT"

FREE_GB="$(df -P -BG "$BASE" | awk 'NR==2 {gsub("G","",$4); print $4}')"
[ "${FREE_GB:-0}" -ge "$MIN_FREE_GB" ] || die "only ${FREE_GB}G free under $BASE (need >= ${MIN_FREE_GB}G)"

mkdir "$OUT"
cd "$OUT"
log "output folder: $OUT"

# ------------------------------------------------------------- 1. inputs check
cp "$OLD/sites.tsv"          sites.tsv
cp "$OLD/deep22.vcf.gz"      deep22.vcf.gz
cp "$OLD/deep22.vcf.gz.csi"  deep22.vcf.gz.csi
cp "$OLD/deep22.txt"         deep22.txt
cp "$OLD/new96.txt"          new96.txt

n_sites="$(wc -l < sites.tsv)"
[ "$n_sites" -eq "$EXPECT_SITES" ] || die "sites.tsv has $n_sites rows, expected $EXPECT_SITES"
[ "$(wc -l < new96.txt)"  -eq "$EXPECT_NEW" ]  || die "new96.txt does not list $EXPECT_NEW animals"
[ "$(wc -l < deep22.txt)" -eq "$EXPECT_DEEP" ] || die "deep22.txt does not list $EXPECT_DEEP animals"

# Same extraction as the original run: PASS rows, column 3 = BAM path.
awk -F'\t' 'NR>1 && $2 ~ /PASS/ {print $3}' "$STATUS" > bams.txt
n_bams="$(wc -l < bams.txt)"
[ "$n_bams" -eq "$EXPECT_NEW" ] || die "bams.txt has $n_bams PASS BAMs, expected $EXPECT_NEW (production not complete?)"
[ -z "$(sort bams.txt | uniq -d)" ] || die "duplicate BAM paths in bams.txt"
while IFS= read -r b; do
  [ -s "$b" ] || die "BAM missing or empty: $b"
  [ -e "$b.bai" ] || [ -e "${b%.bam}.bai" ] || die "BAM index missing: $b"
done < bams.txt
log "pre-flight OK: $n_sites sites, $n_bams BAMs, free ${FREE_GB}G"

if [ "${CHECK_ONLY:-0}" = "1" ]; then
  echo "CHECK_OK"
  exit 0
fi

# ------------------------------------------------------ 2. unit tests of the gate
log "running kinship_gate unit tests"
( cd "$SCRIPTS" && python3 -m pytest -q test_kinship_gate.py )

# --------------------------------------------- 3. joint call of all 96 SET-II BAMs
log "mpileup + call (joint, all $n_bams BAMs)"
nice bcftools mpileup -f "$REF" -T sites.tsv -b bams.txt -q 20 -Q 20 -a AD,DP \
     --threads "$THREADS_MPILEUP" -Ou \
  | bcftools call -mv -Ou \
  | bcftools view -m2 -M2 -v snps -Oz -o new96.vcf.gz
bcftools index new96.vcf.gz

bcftools query -l new96.vcf.gz | sort > samples_new96.txt
sort new96.txt > ids_new96_sorted.txt
if ! diff -q samples_new96.txt ids_new96_sorted.txt >/dev/null; then
  echo "--- sample names differ from new96.txt (< VCF | > list) ---" >&2
  diff samples_new96.txt ids_new96_sorted.txt >&2 || true
  die "VCF samples do not match new96.txt"
fi
log "new96.vcf.gz: $(wc -l < samples_new96.txt) samples, names match new96.txt"

# --------------------------------------------------------------- 4. merge with deep
bcftools merge -m none -Oz -o merged.vcf.gz new96.vcf.gz deep22.vcf.gz
bcftools index merged.vcf.gz
n_merged="$(bcftools query -l merged.vcf.gz | wc -l)"
[ "$n_merged" -eq $((EXPECT_NEW + EXPECT_DEEP)) ] || die "merged.vcf.gz has $n_merged samples, expected $((EXPECT_NEW + EXPECT_DEEP))"
log "merged.vcf.gz: $n_merged samples"

# ------------------------------------------------------------------- 5. KING table
plink2 --vcf merged.vcf.gz --allow-extra-chr --double-id --set-all-var-ids @:# \
       --geno 0.2 --maf 0.05 --make-king-table --king-table-filter 0.0442 \
       --threads "$THREADS_PLINK" --out kin > /dev/null
grep -Eq "^$n_merged samples" kin.log || die "plink2 did not load $n_merged samples (see kin.log)"
[ -s kin.kin0 ] || die "kin.kin0 not written"
log "kin.kin0: $(( $(wc -l < kin.kin0) - 1 )) relationships reported"

# --------------------------------------------------------------------- 6. the gate
# Replicates that are intentional (deep animal re-sequenced in SET-II) and the
# duplicate ID pair to exclude. Same handling as the existing 5 Dec report.
printf '836m\t836\n814m\t814\n' > expected_pairs.tsv
printf 'D858\tduplicate of D863 (KING 0.437); D863 kept, HiFi-validated\n' > exclude.tsv

set +e
python3 "$SCRIPTS/kinship_gate.py" --kin kin.kin0 --new new96.txt --deep deep22.txt \
        --exclude exclude.tsv --expected-pairs expected_pairs.tsv --out "$REPORT"
GATE_RC=$?
set -e
echo "$GATE_RC" > gate_exit_code.txt
log "kinship_gate exit code: $GATE_RC (report: $REPORT)"
[ -s "$REPORT" ] || die "gate wrote no report"

# ------------------------------------------------------------------- 7. summary
echo
echo "================ SUMMARY ================"
echo "--- flags in report (count, flag) ---"
awk -F'\t' 'NR>1 {c[$7]++} END {for (k in c) print c[k], k}' "$REPORT" | sort -rn
echo "--- non-INFO, non-EXPECTED, non-EXCLUDED rows (anything needing a decision) ---"
awk -F'\t' 'NR>1 && $8!="INFO" && $8!="EXPECTED" && $8!="EXCLUDED"' "$REPORT" | cut -c1-200
echo "--- pairs with kinship >= 0.0884 involving the 15 late animals ---"
awk -F'\t' -v ids="$NEW15" 'BEGIN{n=split(ids,a," "); for(i=1;i<=n;i++) s[a[i]]=1}
     NR>1 && $4>=0.0884 && (($1 in s)||($2 in s))' "$REPORT" | cut -c1-200
echo "--- consistency with the 5 Dec screen (pairs present in both) ---"
python3 -I - "$OLD/kin.kin0" kin.kin0 <<'PY'
import sys, csv
def load(p):
    d = {}
    with open(p) as f:
        r = csv.reader(f, delimiter="\t")
        h = next(r)
        i1, i2, ik = h.index("IID1"), h.index("IID2"), h.index("KINSHIP")
        for row in r:
            d[tuple(sorted((row[i1], row[i2])))] = float(row[ik])
    return d
old, new = load(sys.argv[1]), load(sys.argv[2])
common = sorted(set(old) & set(new))
diffs = [abs(old[k] - new[k]) for k in common]
print("pairs old=%d new=%d common=%d" % (len(old), len(new), len(common)))
if diffs:
    print("max |diff|=%.4f  mean |diff|=%.5f  pairs with |diff|>0.02: %d"
          % (max(diffs), sum(diffs) / len(diffs), sum(d > 0.02 for d in diffs)))
PY

# --------------------------------------------------------------------- 8. checksums
sha256sum bams.txt sites.tsv new96.vcf.gz merged.vcf.gz kin.kin0 kin.log \
          expected_pairs.tsv exclude.tsv "$REPORT" > SHA256SUMS
chmod a-w new96.vcf.gz merged.vcf.gz kin.kin0 kin.log SHA256SUMS
log "DONE. Output folder: $OUT   Report: $REPORT"
