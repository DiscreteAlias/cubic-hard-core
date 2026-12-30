#!/usr/bin/env bash
set -euo pipefail
base=$(cd -- "$(dirname -- "$0")" && pwd -P)
repo=$(cd -- "${1:-$base/../../../..}" && pwd -P)
jump="$repo/consistency/reversals/jumps"
coeff="$repo/consistency/feasibility/drift.txt"
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work" OMP_NUM_THREADS=2 OMP_THREAD_LIMIT=2
cd "$work"
echo "5d2786ffa3537794a7d750d8714932907a5b6fbdc245b7d8270aa8904051baa0  $coeff" | sha256sum --quiet -c -
# Existing sources supply candidate tables. Their own checks are redundant here.
sed '/^int main(/,$d' "$repo/mixing/walks.cpp" >walks.hpp
build=(g++ -std=c++17 -O3 -Wall -Wextra -march=native -I.)
"${build[@]}" "$base/raw.cpp" -o raw
"${build[@]}" "$jump/compile.cpp" -o compile
./raw >raw.txt 2>raw.log
./compile >walk.txt 2>compile.log
python3 -IBu "$base/audit.py" "$coeff"
python3 -IB "$jump/../gates/grid.py" >grid.txt
"${build[@]}" -fopenmp "$jump/propose.cpp" -o propose
"${build[@]}" "$jump/check.cpp" -o repair
for test in '' --drop --turns; do
    args=()
    if [[ -n "$test" ]]; then args+=("$test"); fi
    ./propose "${args[@]}" <walk.txt >proposal.txt
    ./repair "${args[@]}" <walk.txt >"height$test.txt" 2>"repair$test.log"
done
sha256sum walk.txt height.txt height--drop.txt height--turns.txt
"${build[@]}" "$base/verify.cpp" -o verify
./verify
echo 'All three jump inequalities passed.'
