#!/usr/bin/env bash
set -euo pipefail
: "${SHEEP_GOAT_PROJECT:?Set an external analysis directory}"

base="$(cd -- "${SHEEP_GOAT_PROJECT:-$(dirname -- "${BASH_SOURCE[0]}")/..}" && pwd)"
root="$base/ld_decay/breed_level_unpruned"
plink="${PLINK2:-plink2}"
threads=${THREADS:-4}
seeds=(20260825 20260826 20260827)

species=${1:?usage: run_breed_ld_unpruned.sh SPECIES BREED}
breed=${2:?usage: run_breed_ld_unpruned.sh SPECIES BREED}
prefix="$root/work/$species/$breed"
mkdir -p "$prefix" "$root/logs/$species"

case "$species" in
  goat) whole="$root/whole_pgen/goat.all_biallelic_snps" ;;
  sheep) whole="$root/whole_pgen/sheep.all_biallelic_snps" ;;
  *) echo "unknown species: $species" >&2; exit 2 ;;
esac

keep="$root/samples/$species.$breed.keep"
eligible="$prefix/$species.$breed.qc_pass.snplist"
qc_log="$root/logs/$species/$breed.qc.log"

# Breed-specific standard QC only.  This writes IDs; it does not thin variants.
"$plink" --pfile "$whole" vzs --keep "$keep" --maf 0.05 --geno 0.10 \
  --write-snplist --threads "$threads" --memory 4000 --out "$prefix/$species.$breed.qc" \
  >"$qc_log" 2>&1
mv "$prefix/$species.$breed.qc.snplist" "$eligible"
qc_n=$(wc -l < "$eligible")
if (( qc_n == 0 )); then
  echo "No QC-passed variants" >&2
  exit 3
fi

for idx in 0 1 2; do
  rep=$((idx + 1))
  seed=${seeds[$idx]}
  out="$prefix/$species.$breed.rep$rep"
  args=(--pfile "$whole" vzs --keep "$keep" --extract "$eligible")
  if (( qc_n > 500000 )); then
    args+=(--thin-count 500000 --seed "$seed")
  fi
  "$plink" "${args[@]}" --export vcf bgz --threads "$threads" --memory 4000 --out "$out" \
    >"$root/logs/$species/$breed.rep$rep.export.log" 2>&1
  "${POPLDDECAY:-PopLDdecay}" -InVCF "$out.vcf.gz" -OutStat "$out.stat.gz" \
    -MaxDist 300 -MAF 0.05 -Miss 0.10 -OutType 1 \
    >"$root/logs/$species/$breed.rep$rep.poplddecay.log" 2>&1
  rm -f "$out.vcf.gz" "$out.vcf.gz.tbi" "$out.vcf.gz.csi"
done

printf '%s\t%s\t%s\t%s\n' "$species" "$breed" "$qc_n" "$(date --iso-8601=seconds)" > "$prefix/COMPLETE"
