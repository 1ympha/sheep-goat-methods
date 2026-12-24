#!/usr/bin/env bash
set -euo pipefail

[[ $# == 3 ]] || { echo "Usage: $0 panel.vcf.gz sample_ids.txt prefix" >&2; exit 2; }

# Historical subpopulation analysis. No replicate SNP sampling in this version.
PopLDdecay -InVCF "$1" -SubPop "$2" -MaxDist 300 -OutStat "$3"
