#!/usr/bin/env bash
set -euo pipefail

[[ $# == 4 ]] || { echo "Usage: $0 chain input.bedGraph mapped.bedGraph unmapped.bedGraph" >&2; exit 2; }
swiftover -t bed -c "$1" -i "$2" -o "$3" -u "$4"
