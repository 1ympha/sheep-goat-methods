#!/usr/bin/env bash
set -euo pipefail
: "${SHEEP_GOAT_PROJECT:?Set an external analysis directory}"

species=$1
gene=$2
chromosome=$3
start=$4
end=$5
base="$(cd -- "${SHEEP_GOAT_PROJECT:-$(dirname -- "${BASH_SOURCE[0]}")/..}" && pwd)"
output="$base/population/local_pca"
temporary="$output/tmp"
mkdir -p "$temporary" "$output/results" "$output/logs"

if [[ "$species" == sheep ]]; then
    vcf="$base/sheep.panel.vcf.gz"
else
    vcf="$base/goat.panel.vcf.gz"
fi

region_start=$((start > 50000 ? start - 50000 : 1))
region_end=$((end + 50000))
prefix="$species.$gene"
region_vcf="$temporary/$prefix.vcf.gz"

"${BCFTOOLS:-bcftools}" view -S "$output/${species}.keep" -r "$chromosome:$region_start-$region_end" \
    -m2 -M2 -v snps -Oz -o "$region_vcf" "$vcf"

"${PLINK2:-plink2}" \
    --vcf "$region_vcf" \
    --double-id \
    --allow-extra-chr \
    --chr-set 31 no-xy \
    --maf 0.05 \
    --geno 0.10 \
    --pca 10 \
    --threads 16 \
    --out "$output/results/$prefix" > "$output/logs/$prefix.log" 2>&1

rm -f "$region_vcf" "$region_vcf.tbi" "$region_vcf.csi"
echo "$prefix complete"
