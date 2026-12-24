#!/usr/bin/env bash
set -euo pipefail

[[ $# == 1 ]] || { echo "Usage: $0 pair.fa" >&2; exit 2; }
mafft --thread 4 --reorder --adjustdirection --maxiterate 1000 "$1"
