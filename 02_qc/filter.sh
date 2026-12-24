#!/usr/bin/env bash
set -euo pipefail

[[ $# == 3 ]] || { echo "Usage: $0 input.vcf.gz chromosome_count prefix" >&2; exit 2; }

vcftools --gzvcf "$1" --min-alleles 2 --max-alleles 2 --remove-indels \
  --max-missing 0.9 --maf 0.05 --recode --recode-INFO-all --out "$3"
plink --vcf "$3.recode.vcf" --chr-set "$2" --double-id --keep-allele-order \
  --make-bed --out "$3"
