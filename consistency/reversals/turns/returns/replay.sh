#!/usr/bin/env bash
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/work.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
build=(g++ -std=c++17 -O3 -march=native -Wall -Wextra)
case $# in
    0)
        sed '/^int main(/,$d' "$base/../../../../mixing/walks.cpp" > "$work/walks.hpp"
        "${build[@]}" -iquote "$work" "$base/../compile.cpp" -o "$work/compile"
        walk=$work/walk.txt
        "$work/compile" > "$walk"
        ;;
    1) walk=$1 ;;
    *) echo "Usage: bash replay.sh [walk.txt]" >&2; exit 2 ;;
esac
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $walk" | sha256sum --quiet -c -
python3 -IB "$base/scalar.py"
"${build[@]}" "$base/../paths/review/forward.cpp" -o "$work/forward"
"$work/forward" "$walk"
"${build[@]}" -fopenmp "$base/verify.cpp" -o "$work/verify"
"$work/verify" "$walk"
