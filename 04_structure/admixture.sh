#!/usr/bin/env bash
set -euo pipefail

[[ $# == 2 ]] || { echo "Usage: $0 panel.bed new_directory" >&2; exit 2; }

panel=$(realpath "$1")
mkdir "$2"
cd "$2"
for k in {2..9}; do
  admixture --cv "$panel" "$k" -j4 | tee "cv_$k.log"
done
