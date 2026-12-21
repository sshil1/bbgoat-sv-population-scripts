#!/usr/bin/env bash
# READ-ONLY preflight for the 100-locus Paragraph timing trial. Writes only to a new folder in $HOME.
# Needs bbg_gate1_trial_select.py + test_bbg_gate1_trial.py beside this script. Run inside tmux, conda base active.
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
PILOT=$HOME/BBG_OptionB_Gate1_Step2_20261202_185520/pilot_loci.tsv
VCF=/data/bbg_pangenome/03_sv/concordance/BBG_autosomal_SVs.vcf.gz
REF=/data/db/reference/goat_ARS1.fna
OLD=$HOME/BBG_SV_extension_20261117
OUT=$HOME/BBG_OptionB_Gate1_Step4_$(date +%Y%m%d_%H%M%S); mkdir "$OUT"; exec > >(tee "$OUT/step4.log") 2>&1
echo "== 0. tests"; (cd "$HERE" && python3 -m unittest test_bbg_gate1_trial 2>&1 | tail -4)
echo "== 1. trial loci (5 per stratum, non-anchor, seeded)"
python3 -I "$HERE/bbg_gate1_trial_select.py" "$PILOT" "$VCF" "$OUT/trial" || echo "TRIAL SELECTION FAILED"
echo "== 2. Paragraph installation(s)"
for c in multigrmpy.py multigrmpy paragraph grmpy; do command -v $c; done
conda env list 2>/dev/null | grep -i -E 'paragraph|grmpy' || echo "(no paragraph conda env name)"
find "$HOME" /data /opt -maxdepth 4 \( -iname 'paragraph*' -o -iname 'multigrmpy*' \) -not -path '*/proc/*' 2>/dev/null | head -20
for d in $(find "$HOME" /data -maxdepth 3 -type d -iname '*paragraph*' 2>/dev/null | head -5); do [ -d "$d/.git" ] && { echo "git: $d"; git -C "$d" describe --tags --always 2>/dev/null; git -C "$d" remote -v 2>/dev/null | head -1; }; done
echo "== 3. exact command used in the original 96-SV run"
grep -rIl 'multigrmpy' "$OLD" "$HOME/BBG_Claude_Server_Evidence_20261120_115120" --include='*.sh' --include='*.log' --include='*.md' --include='*.txt' --include='*.py' 2>/dev/null | head -8 | tee "$OUT/recipe_files.txt"
for f in $(head -3 "$OUT/recipe_files.txt"); do echo "-- $f"; grep -n -m6 'multigrmpy' "$f" | cut -c1-400; done
echo "== 4. manifests / BAM lists"
find "$OLD" -maxdepth 3 \( -iname '*manifest*' -o -iname '*bam*list*' -o -iname '*samples*' \) -type f 2>/dev/null | head -10 | tee "$OUT/manifest_files.txt"
for f in $(head -3 "$OUT/manifest_files.txt"); do echo "-- $f ($(wc -l < "$f") lines)"; head -3 "$f" | cut -c1-300; done
echo "== 5. BAM checks (existence, index, header, read length, rough depth)"
cat $(cat "$OUT/manifest_files.txt") 2>/dev/null | grep -oE '[^[:space:],;"]+\.(bam|cram)' | sort -u > "$OUT/bam_paths.txt"
echo "unique BAM/CRAM paths found in manifests: $(wc -l < "$OUT/bam_paths.txt")"
printf "bam\texists\tindex\tquickcheck\tn_SQ\tmean_readlen\tmapped_reads\test_depth_x\n" > "$OUT/bam_checks.tsv"
while read -r b; do
  e=0; ix=0; qc=NA; nsq=NA; rl=NA; mr=NA; dp=NA
  [ -f "$b" ] && e=1
  if [ $e = 1 ]; then
    { [ -f "$b.bai" ] || [ -f "${b%.bam}.bai" ] || [ -f "$b.crai" ] || [ -f "$b.csi" ]; } && ix=1
    samtools quickcheck "$b" 2>/dev/null && qc=ok || qc=FAIL
    nsq=$(samtools view -H "$b" 2>/dev/null | grep -c '^@SQ')
    rl=$(samtools view "$b" 2>/dev/null | head -2000 | awk '{s+=length($10);n++} END{if(n)printf "%.0f",s/n}')
    [ $ix = 1 ] && mr=$(samtools idxstats "$b" 2>/dev/null | awk '{s+=$3} END{print s}')
    [ "$mr" != NA ] && [ -n "$rl" ] && [ "$rl" != NA ] && dp=$(awk -v m="$mr" -v r="$rl" 'BEGIN{printf "%.1f", m*r/2.82e9}')
  fi
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$b" $e $ix $qc $nsq "$rl" $mr $dp >> "$OUT/bam_checks.tsv"
done < "$OUT/bam_paths.txt"
column -t "$OUT/bam_checks.tsv" 2>/dev/null | cut -c1-210 | head -40 || cat "$OUT/bam_checks.tsv"
echo "== 6. reference + disk"
md5sum "$REF"; df -h /data | tail -1; nproc; free -g | sed -n 2p
echo "Done"; tar -czf "$OUT.tar.gz" -C "$HOME" "$(basename "$OUT")" && echo "tarball: $OUT.tar.gz"
