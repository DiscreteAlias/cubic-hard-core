#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
out=$(mktemp -d "$PWD/run.XXXXXXXX")
trap 'rm -rf -- "$out"' EXIT
export TMPDIR=$out
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
unset PYTHONOPTIMIZE
src=$base/../../../mixing/walks.cpp
echo "f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  $src" | sha256sum --quiet -c -
echo "5d2786ffa3537794a7d750d8714932907a5b6fbdc245b7d8270aa8904051baa0  ../../feasibility/drift.txt" | sha256sum --quiet -c -
cd "$out"
python3 -B "$base/grid.py" >grid.txt
g++ -Wall -O3 -std=c++17 "$src" -o walks
g++ -Wall -O3 -std=c++17 -march=native -fopenmp "$base/propose.cpp" -o propose
g++ -Wall -O3 -std=c++17 "$base/check.cpp" -o check
./walks 10 1 >walk.txt
echo "0d2c36bcedccc85f719393471c61a435e457160d79e6e5c13f5e144dd685ddab  walk.txt" | sha256sum --quiet -c -
./propose <walk.txt
./check <walk.txt
python3 -B "$base/gates.py"
