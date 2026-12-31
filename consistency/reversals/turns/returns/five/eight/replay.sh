#!/usr/bin/env bash
set -euo pipefail
test "$#" -ge 2 && test "$#" -le 3
base=$(cd "$(dirname "$0")" && pwd)
walk=$1
old=$2
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work" OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $walk" | sha256sum --quiet -c -
echo "c8202ee9cc53ee50e8899ac8ffc05b1c17e0fb9f84608f7bc54efdf50baf290a  $old" | sha256sum --quiet -c -
if [[ $# = 2 ]]; then
    price="$work/w7.bin"
    python3 -IB "$base/../adjusted/inputs.py" "$walk" "$old"
    python3 -IB "$base/../../coupled/grid.py" 16 > "$work/grid"
    echo "fae51ca1ce7a04bc2e15ceab9d69cdb9c9be3e9cdc4b3432b872300826586d39  $work/grid" | sha256sum --quiet -c -
    g++ -O3 -std=c++17 -march=native -fopenmp -Wall -Wextra -iquote "$base/../../../audit" "$base/../adjusted/returns.cpp" -o "$work/fit"
    EXPORT_ADJUSTED="$price" "$work/fit" "$walk" "$work/grid" "$old" 9738 7 | tee "$work/h7.log"
    diff -u "$base/../adjusted/h7.log" "$work/h7.log"
else
    price=$3
fi
echo "711c437182dca6eb04d60c408f77bb012728500da4ec0a81b7d6d8fa2947e244  $price" | sha256sum --quiet -c -
python3 -IB "$base/compact.py" "$walk" "$price" | tee "$work/compact"
diff -u "$base/compact.log" "$work/compact"
g++ -std=c++17 -O3 -fPIC -shared -Wall -Wextra -Werror "$base/counts.cpp" -o "$work/counts.so"
python3 -IB "$base/corner.py" "$walk" "$old" "$work/counts.so" "$price" --through10 | tee "$work/corner"
diff -u "$base/corner.log" "$work/corner"
g++ -std=c++17 -O3 -fPIC -shared -Wall -Wextra -Werror "$base/slab.cpp" -o "$work/count.so"
python3 -IB "$base/box.py" "$work/count.so" "$walk" "$price" "$old" | tee "$work/box"
diff -u "$base/box.log" "$work/box"
python3 -IB "$base/box.py" "$work/count.so" "$walk" "$price" "$old" --partial13 | tee "$work/later"
diff -u "$base/later.log" "$work/later"
