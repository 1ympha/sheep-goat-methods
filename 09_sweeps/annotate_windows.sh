#!/usr/bin/env bash
set -euo pipefail

[[ $# == 2 ]] || { echo "Usage: $0 selected.bed genes.bed" >&2; exit 2; }

# Supply already selected zero-based half-open intervals.
bedtools sort -i "$1" | bedtools merge -i - | bedtools intersect -a - -b "$2" -wa -wb
