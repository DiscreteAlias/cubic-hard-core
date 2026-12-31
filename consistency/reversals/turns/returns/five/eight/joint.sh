#!/usr/bin/env bash
set -euo pipefail
test "$#" -ge 3
base=$(cd "$(dirname "$0")" && pwd)
walk=$1
old=$2
price=$3
shift 3
if [[ $# = 0 ]]; then set -- third half eight full; fi
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $walk" | sha256sum --quiet -c -
echo "c8202ee9cc53ee50e8899ac8ffc05b1c17e0fb9f84608f7bc54efdf50baf290a  $old" | sha256sum --quiet -c -
echo "711c437182dca6eb04d60c408f77bb012728500da4ec0a81b7d6d8fa2947e244  $price" | sha256sum --quiet -c -
python3 -IB "$base/../adjusted/audit/chord.py" 9738 > "$work/grid"
flags=(-std=c++17 -O3 -march=native -fopenmp -Wall -Wextra -Werror)
g++ "${flags[@]}" -DTHIRD "$base/joint.cpp" -o "$work/short"
g++ "${flags[@]}" "$base/joint.cpp" -o "$work/check"
for test in "$@"; do
    program=$work/check
    case "$test" in
        third) program=$work/short; early=10000; late=3334;;
        half) early=10000; late=5000;;
        eight) early=0; late=10000;;
        full) early=10000; late=10000;;
        *) exit 2;;
    esac
    "$program" "$walk" "$work/grid" "$old" "$price" "$early" "$late" | tee "$work/$test"
    diff -u "$base/$test.log" "$work/$test"
done
python3 -IB "$base/joint.py"
