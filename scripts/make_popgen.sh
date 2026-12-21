#!/usr/bin/env bash
set -euo pipefail
cd /data/WGS_MedGenome_2026/SetII/joint
command -v plink2 >/dev/null || { echo "ERROR: plink2 not on PATH"; exit 1; }
VCF=filt/cohort.auto.snps.dp6gq20.miss20.vcf.gz
[ -s "$VCF" ] || { echo "ERROR: $VCF missing"; exit 1; }
[ ! -e pop/cohort.pgen ] || { echo "ERROR: pop/cohort.pgen exists, not overwriting"; exit 1; }
P="--threads 8 --memory 24000 --allow-extra-chr --chr-set 29"

# 1. VCF -> PLINK2 binary, IDs = chrom:pos:ref:alt, sample ID doubled (FID=IID)
plink2 --vcf "$VCF" --double-id --vcf-half-call missing $P --new-id-max-allele-len 54 --set-all-var-ids '@:#:$r:$a' --make-pgen --out pop/cohort

# 2. LD prune (50 kb window, step 10 variants, r2 0.2) on variants with allele count >= 2
plink2 --pfile pop/cohort $P --snps-only just-acgt --mac 2 --indep-pairwise 50kb 0.2 --out pop/ld
echo "CHECK pruned-in variants: $(wc -l < pop/ld.prune.in)"

# 3. PCA, relatedness, heterozygosity, missingness on the pruned set
plink2 --pfile pop/cohort $P --extract pop/ld.prune.in --pca 10 --out pop/pca
plink2 --pfile pop/cohort $P --extract pop/ld.prune.in --make-king-table --out pop/king
plink2 --pfile pop/cohort $P --extract pop/ld.prune.in --het --missing --out pop/qc
echo "DONE $(date)"
