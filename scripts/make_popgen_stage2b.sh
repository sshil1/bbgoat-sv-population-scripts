#!/usr/bin/env bash
set -euo pipefail
cd /data/WGS_MedGenome_2026/SetII/joint
command -v plink2 >/dev/null || { echo "ERROR: plink2 not on PATH"; exit 1; }
for f in pop/cohort.pgen pop/cohort.psam pop/cohort.pvar; do [ -s "$f" ] || { echo "ERROR: $f missing - rerun stage 1"; exit 1; }; done
[ ! -e pop/thin.snplist ] || { echo "ERROR: pop/thin.snplist exists, not overwriting"; exit 1; }
P="--threads 8 --memory 24000 --allow-extra-chr --chr-set 29"

# 2. Thin by distance (>= 20 kb apart); true SNPs only; allele count >= 2.
#    (LD pruning is refused by PLINK2 with only 11 samples)
plink2 --pfile pop/cohort $P --snps-only just-acgt --mac 2 --bp-space 20000 --write-snplist --out pop/thin
n=$(wc -l < pop/thin.snplist)
echo "CHECK thinned variants: $n"
[ "$n" -ge 20000 ] && [ "$n" -le 400000 ] || { echo "ERROR: thinned count $n outside expected 20k-400k"; exit 1; }

# 3. PCA, relatedness, heterozygosity, missingness on the thinned set
plink2 --pfile pop/cohort $P --extract pop/thin.snplist --pca 10 --out pop/pca
plink2 --pfile pop/cohort $P --extract pop/thin.snplist --make-king-table --out pop/king
plink2 --pfile pop/cohort $P --extract pop/thin.snplist --het --missing --out pop/qc
echo "DONE $(date)"
