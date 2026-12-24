#!/usr/bin/env bash
set -euo pipefail

[[ $# == 1 ]] || { echo "Usage: $0 protein_fasta_directory" >&2; exit 2; }
orthofinder -f "$1" -S blast
