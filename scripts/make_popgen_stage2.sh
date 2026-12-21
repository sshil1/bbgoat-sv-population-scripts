#!/usr/bin/env bash
set -euo pipefail
cd /data/WGS_MedGenome_2026/SetII/joint
command -v plink2 >/dev/null || { echo "ERROR: plink2 not on PATH"; exit 1; }
for f in pop/cohort.pgen pop/cohort.psam; do [ -s "$f" ] || { echo "ERROR: $f missing - rerun stage 1"; exit 1; }; done
compgen -G "pop/cohort.pvar*" >/dev/null || { echo "ERROR: no pop/cohort.pvar* - rerun stage 1"; exit 1; }
[ ! -e pop/ld.prune.in ] || { echo "ERROR: pop/ld.prune.in exists, not overwriting"; exit 1; }
P="--threads 8 --memory 24000 --allow-extra-chr --chr-set 29"

# 2. LD prune (50 kb window, r2 0.2), true SNPs only, allele count >= 2
plink2 --pfile pop/cohort $P --snps-only just-acgt --mac 2 --indep-pairwise 50kb 0.2 --out pop/ld
echo "CHECK pruned-in variants: $(wc -l < pop/ld.prune.in)"

# 3. PCA, relatedness, heterozygosity, missingness on the pruned set
plink2 --pfile pop/cohort $P --extract pop/ld.prune.in --pca 10 --out pop/pca
plink2 --pfile pop/cohort $P --extract pop/ld.prune.in --make-king-table --out pop/king
plink2 --pfile pop/cohort $P --extract pop/ld.prune.in --het --missing --out pop/qc
echo "DONE $(date)"
