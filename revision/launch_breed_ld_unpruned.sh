#!/usr/bin/env bash
set -euo pipefail
: "${SHEEP_GOAT_PROJECT:?Set an external analysis directory}"

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
base="$(cd -- "${SHEEP_GOAT_PROJECT:-$script_dir/..}" && pwd)"
export SHEEP_GOAT_PROJECT="$base"
root="$base/ld_decay/breed_level_unpruned"
jobs=${JOBS:-12}

awk -F '\t' 'NR>1 && $6=="True" {print $1 "\t" $2}' "$root/breed_manifest.tsv" \
  | while IFS=$'\t' read -r species breed; do
      complete="$root/work/$species/$breed/COMPLETE"
      [[ -s "$complete" ]] || printf '%s\t%s\n' "$species" "$breed"
    done \
  | xargs -r -P "$jobs" -n 2 "$script_dir/run_breed_ld_unpruned.sh"
