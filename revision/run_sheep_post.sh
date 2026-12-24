#!/usr/bin/env bash
set -euo pipefail
: "${SHEEP_GOAT_PROJECT:?Set an external analysis directory}"
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
base="$(cd -- "${SHEEP_GOAT_PROJECT:-$script_dir/..}" && pwd)"
export SHEEP_GOAT_PROJECT="$base"
root="$base/population/sheep_introgression"
python="${PYTHON:-python}"
while [[ ! -f "$root/COMPLETE" ]]; do
    sleep 30
done
export PYTHONHASHSEED=0
export MPLCONFIGDIR="${MPLCONFIGDIR:-$base/.matplotlib}"
"$python" -u "$script_dir/sheep_fd_robustness_continuity.py"
"$python" -u "$script_dir/sheep_candidate_snp_allele_audit.py" &
snp_pid=$!
"$python" -u "$script_dir/sheep_integrate_fd_dxy_fst.py" &
integrate_pid=$!
wait "$snp_pid"
wait "$integrate_pid"
touch "$root/POST_COMPLETE"
