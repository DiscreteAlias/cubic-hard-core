#!/usr/bin/env bash
set -euo pipefail
test "$#" = 1
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $1" | sha256sum --quiet -c -
python3 -IB "$base/../coupled/grid.py" 16 > "$work/grid"
echo "fae51ca1ce7a04bc2e15ceab9d69cdb9c9be3e9cdc4b3432b872300826586d39  $work/grid" | sha256sum --quiet -c -
g++ -O3 -std=c++17 -march=native -fopenmp -Wall -Wextra -iquote "$base/../../audit" "$base/isolated.cpp" -o "$work/check"
"$work/check" "$1" "$work/grid" | tee "$work/log"
diff -u "$base/isolated.log" "$work/log"
python3 -IB -c 'assert 100*9996**2229 < 41*10000**2229'
