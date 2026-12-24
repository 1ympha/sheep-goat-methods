#!/usr/bin/env bash
set -euo pipefail

[[ $# == 3 ]] || { echo "Usage: $0 snpEff.jar database input.vcf" >&2; exit 2; }
java -Xmx4g -jar "$1" "$2" "$3"
