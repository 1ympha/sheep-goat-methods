#!/usr/bin/env bash
set -euo pipefail
: "${SHEEP_GOAT_PROJECT:?Set an external analysis directory}"

base="$(cd -- "${SHEEP_GOAT_PROJECT:-$(dirname -- "${BASH_SOURCE[0]}")/..}" && pwd)"
root="$base/ld_decay/breed_level_unpruned"
plink="${PLINK2:-plink2}"
mkdir -p "$root/whole_pgen" "$root/logs"

species=${1:?usage: prepare_whole_breed_ld_pgen.sh goat|sheep}
if [[ "$species" == goat ]]; then
  vcf="$base/goat.panel.vcf.gz"
else
  vcf="$base/sheep.panel.vcf.gz"
fi
out="$root/whole_pgen/$species.all_biallelic_snps"

# Structural variant filtering only; allele-frequency and missingness QC is done within breed.
"$plink" --vcf "$vcf" --allow-extra-chr --chr-set 31 no-xy \
  --max-alleles 2 --snps-only just-acgt --make-pgen vzs --threads 16 \
  --out "$out" >"$root/logs/$species.whole_pgen.log" 2>&1
