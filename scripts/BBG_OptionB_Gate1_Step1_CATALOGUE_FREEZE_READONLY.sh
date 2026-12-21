#!/usr/bin/env bash
# BBG Option B - Gate 1 Step 1: locate, hash and sanity-check the 37,113-SV catalogue VCF.
# READ-ONLY: writes only into a new output folder under $HOME. Changes nothing else.
# Run inside tmux:  tmux new -s bbg_gate1_step1 'bash BBG_OptionB_Gate1_Step1_CATALOGUE_FREEZE_READONLY.sh'
# Optional: pass the VCF path as $1 to skip the search.
set -uo pipefail

REF=/data/db/reference/goat_ARS1.fna
REF_MD5=b31b864107b3f4b9bc1cb952b9c7ddca
EXPECT_N=37113
TS=$(date +%Y%m%d_%H%M%S)
OUT=$HOME/BBG_OptionB_Gate1_Step1_$TS
mkdir -p "$OUT"
LOG=$OUT/step1.log
exec > >(tee -a "$LOG") 2>&1

echo "== Gate 1 Step 1 | $TS | host $(hostname) | user $(whoami)"
command -v bcftools >/dev/null || { echo "ERROR: bcftools not on PATH"; exit 1; }
command -v samtools >/dev/null || echo "WARN: samtools not on PATH (fai will be read if present)"

echo "-- 1. Reference identity"
if [ -r "$REF" ]; then
  echo "reference present: $REF"
  [ -r "$REF.fai" ] && echo "fai present" || echo "WARN: no .fai next to reference"
  echo "MD5 (expected $REF_MD5):"; md5sum "$REF" | tee "$OUT/ref_md5.txt"
else
  echo "ERROR: reference not readable"; exit 1
fi

echo "-- 2. Candidate VCFs (name hints, then record count)"
CAND=$OUT/candidates.tsv
: > "$CAND"
if [ $# -ge 1 ]; then
  echo "$1" > "$OUT/paths.txt"
else
  find /data /home -xdev \( -iname '*.vcf' -o -iname '*.vcf.gz' -o -iname '*.bcf' \) \
       \( -iname '*sv*' -o -iname '*struct*' -o -iname '*37113*' -o -iname '*catalog*' -o -iname '*merged*' -o -iname '*truvari*' -o -iname '*jasmine*' \) \
       -size +100k -not -path '*/04_alignment/*' 2>/dev/null > "$OUT/paths.txt"
fi
echo "paths to test: $(wc -l < "$OUT/paths.txt")"
printf "path\trecords\tsize_bytes\tmtime\n" > "$CAND"
while read -r f; do
  [ -r "$f" ] || continue
  n=$(bcftools view -H "$f" 2>/dev/null | wc -l)
  printf "%s\t%s\t%s\t%s\n" "$f" "$n" "$(stat -c %s "$f")" "$(stat -c %y "$f" | cut -d. -f1)" >> "$CAND"
done < "$OUT/paths.txt"
echo "exact matches to $EXPECT_N records:"
awk -F'\t' -v n=$EXPECT_N 'NR>1 && $2==n' "$CAND" | tee "$OUT/exact_matches.tsv"
echo "near matches (36,000-38,500 records):"
awk -F'\t' 'NR>1 && $2>=36000 && $2<=38500 && $2!=37113' "$CAND" | head -20

# choose first exact match, or $1
VCF=$(awk -F'\t' 'NR>1 && $2=='"$EXPECT_N"' {print $1; exit}' "$CAND")
[ -z "${VCF:-}" ] && [ $# -ge 1 ] && VCF=$1
if [ -z "${VCF:-}" ]; then
  echo "NO exact 37,113-record VCF found. Send candidates.tsv back; do not guess."
  echo "Done: $OUT"; tar -czf "$OUT.tar.gz" -C "$HOME" "$(basename "$OUT")"; echo "tarball: $OUT.tar.gz"; exit 0
fi
echo "-- 3. Selected VCF: $VCF"
sha256sum "$VCF" | tee "$OUT/vcf_sha256.txt"
md5sum "$VCF" | tee -a "$OUT/vcf_sha256.txt"
ls -l "$VCF"

echo "-- 4. Header and samples"
bcftools view -h "$VCF" | grep -E '^##(fileformat|reference|source|contig=<ID=NC_030808)' | head -10
echo "samples: $(bcftools query -l "$VCF" | wc -l)"; bcftools query -l "$VCF" | head -5

echo "-- 5. Content summary (types, lengths, FILTER)"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%ID\t%FILTER\t%INFO/SVTYPE\t%INFO/SVLEN\n' "$VCF" 2>/dev/null > "$OUT/records.tsv" \
  || bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%ID\t%FILTER\n' "$VCF" > "$OUT/records.tsv"
echo "records: $(wc -l < "$OUT/records.tsv")"
echo "FILTER counts:"; cut -f6 "$OUT/records.tsv" | sort | uniq -c
echo "SVTYPE counts (col 7 if present):"; awk -F'\t' 'NF>=7{print $7}' "$OUT/records.tsv" | sort | uniq -c
echo "ALT classes: symbolic vs sequence-resolved:"
awk -F'\t' '{ if ($4 ~ /^</) s++; else q++ } END{print "symbolic",s+0,"sequence",q+0}' "$OUT/records.tsv"
echo "duplicate IDs: $(cut -f5 "$OUT/records.tsv" | sort | uniq -d | wc -l)"
echo "duplicate CHROM:POS:REF:ALT keys: $(awk -F'\t' '{print $1":"$2":"$3":"$4}' "$OUT/records.tsv" | sort | uniq -d | wc -l)"

echo "-- 6. Contigs vs reference .fai"
cut -f1 "$OUT/records.tsv" | sort -u > "$OUT/vcf_contigs.txt"
if [ -r "$REF.fai" ]; then
  cut -f1 "$REF.fai" | sort -u > "$OUT/ref_contigs.txt"
  echo "VCF contigs: $(wc -l < "$OUT/vcf_contigs.txt"); not in reference: $(comm -23 "$OUT/vcf_contigs.txt" "$OUT/ref_contigs.txt" | wc -l)"
  comm -23 "$OUT/vcf_contigs.txt" "$OUT/ref_contigs.txt" | head
fi

echo "-- 7. REF allele check against ARS1.2 (warn-only; no output VCF kept)"
bcftools norm -c w -f "$REF" "$VCF" -Ou 2> "$OUT/norm_refcheck.stderr" > /dev/null
echo "REF mismatch warnings: $(grep -ci 'REF_MISMATCH' "$OUT/norm_refcheck.stderr")"
echo "other warnings: $(grep -vci 'REF_MISMATCH' "$OUT/norm_refcheck.stderr")"
head -5 "$OUT/norm_refcheck.stderr"

echo "-- 8. Length distribution (|REF|-|ALT| for sequence-resolved)"
awk -F'\t' '$4 !~ /^</ {d=length($4)-length($3); a=(d<0?-d:d);
  b=(a<50?"<50":a<100?"50-99":a<500?"100-499":a<1000?"500-999":a<5000?"1000-4999":">=5000"); c[b]++}
  END{for(k in c) print k, c[k]}' "$OUT/records.tsv" | sort

echo "Done: $OUT"
tar -czf "$OUT.tar.gz" -C "$HOME" "$(basename "$OUT")" && echo "tarball: $OUT.tar.gz"
