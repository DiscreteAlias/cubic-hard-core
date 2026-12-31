#!/usr/bin/env bash
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/work.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
test $# = 1
python3 -IB "$base/constants.py"
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $1" | sha256sum --quiet -c -
build=(g++ -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra)
sed '/^int main(/,$d' "$base/../../../../../mixing/walks.cpp" > "$work/walks.hpp"
for mode in walk physical; do
    "${build[@]}" -iquote "$work" "$base/$mode.cpp" -o "$work/$mode"
    "$work/$mode" "$1" | tee "$work/$mode.log"
done
python3 -IB "$base/shifts.py" "$work/physical.log"
