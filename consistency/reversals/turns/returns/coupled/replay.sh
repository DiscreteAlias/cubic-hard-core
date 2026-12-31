#!/usr/bin/env bash
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/work.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
test $# = 1
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $1" | sha256sum --quiet -c -
build=(g++ -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra)
if [[ $(uname -m) = x86_64 ]]; then build+=(-mprefer-vector-width=512); fi
for size in 16 32; do
    if [[ ${MESH:-all} != all && ${MESH:-all} != "$size" ]]; then continue; fi
    opts=()
    if [[ $size = 32 ]]; then opts+=(-DFINE); fi
    python3 -IB "$base/grid.py" "$size" > "$work/grid"
    "${build[@]}" "${opts[@]}" "$base/certify.cpp" -o "$work/check"
    "$work/check" "$1" "$work/grid"
done
case "${MESH:-all}" in 16|32|all) ;; *) exit 2 ;; esac
