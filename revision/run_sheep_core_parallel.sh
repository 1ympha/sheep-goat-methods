#!/usr/bin/env bash
set -euo pipefail
: "${SHEEP_GOAT_PROJECT:?Set an external analysis directory}"
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
base="$(cd -- "${SHEEP_GOAT_PROJECT:-$script_dir/..}" && pwd)"
export SHEEP_GOAT_PROJECT="$base"
python="${PYTHON:-python}"
script="$script_dir/sheep_polarized_d_fd_dxy_fst_per_chrom.py"
"$python" -u "$script" --split-ancestral
seq 1 26 | xargs -P 4 -I CHR "$python" -u "$script" --chrom CHR
"$python" -u "$script" --merge
