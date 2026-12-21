#!/usr/bin/env bash
set -euo pipefail
cd /data/WGS_MedGenome_2026/SetII/joint
[ ! -e pop/thin_geno.raw ] || { echo "ERROR: pop/thin_geno.raw exists, not overwriting"; exit 1; }
plink2 --pfile pop/cohort --threads 8 --memory 24000 --allow-extra-chr --chr-set 29 --extract pop/thin.snplist --export A --out pop/thin_geno
python3 pop/pop_stats.py --raw pop/thin_geno.raw --out pop/stats
echo "DONE $(date)"
