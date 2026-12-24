#!/usr/bin/env bash
set -euo pipefail

[[ $# == 4 ]] || { echo "Usage: $0 variants.vcf.gz population_a.txt population_b.txt new_directory" >&2; exit 2; }

mkdir "$4"
for group in a b; do
  ids=$2
  if [[ $group == b ]]; then ids=$3; fi
  vcftools --gzvcf "$1" --keep "$ids" --window-pi 50000 --window-pi-step 25000 --out "$4/$group"
  vcftools --gzvcf "$1" --keep "$ids" --site-pi --out "$4/$group"
done
vcftools --gzvcf "$1" --weir-fst-pop "$2" --weir-fst-pop "$3" \
  --fst-window-size 50000 --fst-window-step 25000 --out "$4/contrast"
