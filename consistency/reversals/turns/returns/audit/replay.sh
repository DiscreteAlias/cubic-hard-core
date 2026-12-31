#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "Usage: bash $0 walk.txt [new-mask.bin]" >&2
    exit 2
fi
src=$(cd -- "$(dirname -- "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
export OMP_NUM_THREADS=2 OMP_THREAD_LIMIT=2
walk_sum=61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6
mask_sum=5b5e7c89dc7a0624a205c81d38ea2100ae7cf9072d0a2655ea231463c89e148c
[[ $(sha256sum < "$1") == "$walk_sum  -" ]] || { echo "Wrong walk digest" >&2; exit 1; }
python3 -IB "$src/scalar.py"
g++ -O3 -std=c++17 -fopenmp -Wall -Wextra "$src/certify.cpp" -o "$work/certify"
"$work/certify" "$1" "$work/mask.bin"
[[ $(sha256sum < "$work/mask.bin") == "$mask_sum  -" ]] || { echo "Wrong mask digest" >&2; exit 1; }
echo "mask SHA-256 $mask_sum"
if [[ $# -eq 2 ]]; then
    ( set -C; cat "$work/mask.bin" > "$2" )
fi
