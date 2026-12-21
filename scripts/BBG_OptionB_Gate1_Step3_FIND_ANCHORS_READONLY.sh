#!/usr/bin/env bash
# READ-ONLY. Finds files that look like the original 96-locus panel and maps them onto the frozen catalogue.
# Run inside tmux. Optional $1..: extra directories to search (e.g. a cloned bbgoat-sv-scripts).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
VCF=/data/bbg_pangenome/03_sv/concordance/BBG_autosomal_SVs.vcf.gz
OUT=$HOME/BBG_OptionB_Gate1_Step3_$(date +%Y%m%d_%H%M%S)
command -v bcftools >/dev/null || { echo "bcftools not on PATH (use conda base)"; exit 1; }
mkdir -p "$OUT.tmp"
echo "== searching (name hints; text-like files < 50 MB; excludes alignments)"
find /data /home "$@" -xdev -type f -size -50M \
  \( -iname '*96*' -o -iname '*paragraph*' -o -iname '*panel*' -o -iname '*manifest*' -o -iname '*genotype_matrix*' -o -iname '*targets*' -o -iname '*select*' \) \
  \( -iname '*.vcf' -o -iname '*.vcf.gz' -o -iname '*.tsv' -o -iname '*.csv' -o -iname '*.txt' -o -iname '*.tsv.gz' \) \
  -not -path '*/04_alignment/*' -not -path '*/star_alignments/*' 2>/dev/null > "$OUT.tmp/paths.txt" || true
echo "files to test: $(wc -l < "$OUT.tmp/paths.txt")"
python3 -I "$HERE/bbg_gate1_find_anchors.py" "$VCF" "$OUT" "$OUT.tmp/paths.txt"
mv "$OUT.tmp/paths.txt" "$OUT/searched_paths.txt"; rmdir "$OUT.tmp"
tar -czf "$OUT.tar.gz" -C "$HOME" "$(basename "$OUT")" && echo "Done: $OUT.tar.gz"
