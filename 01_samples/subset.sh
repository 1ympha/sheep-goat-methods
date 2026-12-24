#!/usr/bin/env bash
set -euo pipefail

[[ $# == 3 ]] || { echo "Usage: $0 input.vcf.gz samples.txt prefix" >&2; exit 2; }
vcftools --gzvcf "$1" --keep "$2" --recode --recode-INFO-all --out "$3"
