#!/usr/bin/env bash
set -euo pipefail

[[ $# == 5 ]] || { echo "Usage: $0 species panel_prefix reference.fna source.vcf.gz new_directory" >&2; exit 2; }

species=$1
name=$2
reference=$3
source_vcf=$4
out=$5
case "$species" in
  sheep) autosomes=26; total=28 ;;
  goat) autosomes=29; total=31 ;;
  *) exit 2 ;;
esac
work=$(cd "$(dirname "$0")" && pwd)
plink=plink
bcftools=bcftools
python=python3
mkdir "$out"
"$bcftools" view -h "$source_vcf" > "$out/source_header.vcf"
"$plink" --bfile "$name" --chr-set "$total" --chr "1-$autosomes" \
  --snps-only just-acgt --maf 0.01 --geno 0.05 --bp-space 1000 --keep-allele-order \
  --threads 4 --memory 12000 --make-bed --out "$out/panel"
cmp "$out/panel.fam" "$name.fam" || \
  "$python" -c 'import sys; assert [s.split() for s in open(sys.argv[1])] == [s.split() for s in open(sys.argv[2])]' "$out/panel.fam" "$name.fam"
for minimum in 500 1000 2000; do
  "$plink" --bfile "$out/panel" --chr-set "$autosomes" --homozyg \
    --homozyg-snp 100 --homozyg-kb "$minimum" --homozyg-density 20 --homozyg-gap 100 \
    --homozyg-window-snp 50 --homozyg-window-het 1 --homozyg-window-missing 2 \
    --homozyg-window-threshold 0.05 --threads 4 --memory 12000 --out "$out/roh_$minimum"
done
"$python" "$work/roh_summary.py" "$species" "$out" "$reference" "$autosomes"
