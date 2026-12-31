#!/usr/bin/env bash
set -euo pipefail
test "$#" = 2
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work" OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $1" | sha256sum --quiet -c -
echo "c8202ee9cc53ee50e8899ac8ffc05b1c17e0fb9f84608f7bc54efdf50baf290a  $2" | sha256sum --quiet -c -
python3 -IB "$base/../coupled/grid.py" 16 > "$work/grid"
echo "fae51ca1ce7a04bc2e15ceab9d69cdb9c9be3e9cdc4b3432b872300826586d39  $work/grid" | sha256sum --quiet -c -
python3 -IB "$base/audit/chords.py" > "$work/chords"
echo "97d5a2671dfe1eb6f9bee5faca485749a00923b34159e25f38fcd93aad7c0d8c  $work/chords" | sha256sum --quiet -c -
g++ -O3 -std=c++17 -march=native -Wall -Wextra -fopenmp -iquote "$base/../../audit" "$base/pressure.cpp" -o "$work/check"
g++ -O3 -std=c++17 -march=native -Wall -Wextra "$base/compare.cpp" -o "$work/compare"
g++ -O3 -std=c++17 -march=native -Wall -Wextra "$base/audit/verify.cpp" -o "$work/audit"
{
    EXPORT_PRICE="$work/price" "$work/check" "$1" "$work/grid" 10000 9600 1100 0 0
    "$work/compare" "$2" "$work/price"
    "$work/audit" "$1" "$work/chords" "$work/price"
} | tee "$work/log"
diff -u "$base/budget.log" "$work/log"
