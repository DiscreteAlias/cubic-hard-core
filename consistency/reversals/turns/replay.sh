#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
src=$base/../../../mixing/walks.cpp
cd "$work"
echo "f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  $src" | sha256sum --quiet -c -
sed '/^int main(/,$d' "$src" >walks.hpp
python3 -IB "$base/../gates/grid.py" >grid.txt
echo "6649f423b845941326c64ddb7583a245ebbb445b2d648cbb2b5aeb7019591518  grid.txt" | sha256sum --quiet -c -
build=(g++ -O3 -Wall -Wextra -std=c++17 -march=native)
"${build[@]}" -iquote . "$base/compile.cpp" -o compile
"${build[@]}" -fopenmp "$base/propose.cpp" -o propose
"${build[@]}" -fopenmp "$base/check.cpp" -o check
./compile >walk.txt
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  walk.txt" | sha256sum --quiet -c -
./propose <walk.txt
./check <walk.txt
python3 -IB "$base/arithmetic.py"
