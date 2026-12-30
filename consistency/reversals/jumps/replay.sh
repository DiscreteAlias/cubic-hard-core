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
python3 -I -B ../audit/balls/local.py ../../feasibility/drift.txt
cd "$out"
sed '/^int main(/,$d' "$src" >walks.hpp
python3 -I -B "$base/../gates/grid.py" >grid.txt
echo "6649f423b845941326c64ddb7583a245ebbb445b2d648cbb2b5aeb7019591518  grid.txt" | sha256sum --quiet -c -
g++ -Wall -Wextra -O3 -std=c++17 -I. "$base/compile.cpp" -o compile
g++ -Wall -Wextra -O3 -std=c++17 -march=native -fopenmp "$base/propose.cpp" -o propose
g++ -Wall -Wextra -O3 -std=c++17 -march=native "$base/check.cpp" -o check
./compile >walk.txt
echo "d25aa1462dcac0f9f4283e2fcf2a583da931ee3030811498a45d195ca441de4b  walk.txt" | sha256sum --quiet -c -
./propose <walk.txt >proposal.txt
./check <walk.txt >heights.txt
python3 -I -B -c 'assert 10*997**767 < 1000**767 and 145613 > 189*767'
echo 'Frequency above 1/767 and positive variation above 189 verified'
g++ -Wall -Wextra -O3 -std=c++17 -march=native "$base/direct.cpp" -o direct
./direct walk.txt heights.txt
./direct walk.txt heights.txt --tight
python3 -I -B -c 'assert 10*996994**765 < 1000000**765 and 145613 > 190*765'
echo 'Frequency above 1/765 and positive variation above 190 verified'

for test in --drop --turns; do
    echo "Degree restriction $test"
    ./propose "$test" <walk.txt >proposal.txt
    ./check "$test" <walk.txt >heights.txt
    ./direct walk.txt heights.txt "$test"
done
python3 -I -B -c 'assert 100*9984**2876 < 10000**2876 and 100*9994**7673 < 10000**7673'
echo 'Frequency above 1/2876 for the degree drop and above 1/7673 for consecutive turns verified'
