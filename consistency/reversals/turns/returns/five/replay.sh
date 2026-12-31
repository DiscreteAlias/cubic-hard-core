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
g++ -O3 -std=c++17 -march=native -Wall -Wextra -fopenmp -iquote "$base/../../audit" "$base/pressure.cpp" -o "$work/check"
unset EXPORT_PRICE
if [[ -n ${EXPORT_PRICES:-} ]]; then mkdir -- "$EXPORT_PRICES"; fi
testcase(){
    if [[ -n ${EXPORT_PRICES:-} ]]; then
        export EXPORT_PRICE="$EXPORT_PRICES/p$1.bin"
    fi
    shift
    "$work/check" "$1" "$work/grid" "${@:2}"
}
{
    testcase 1 "$1" 9925 8900 1100 0 0 "$work/caps"
    python3 -IB "$base/caps.py" "$1" "$work/caps"
    testcase 2 "$1" 9975 8500 1300 1 0
    testcase 3 "$1" 9925 7700 1300 0 10000
    testcase 4 "$1" 11268 12700 10000 0 0
    testcase 5 "$1" 9999 7090 1930 0 10900
    python3 -IB "$base/rates.py"
} | tee "$work/log"
diff -u "$base/verified.log" "$work/log"
if [[ -n ${EXPORT_PRICES:-} ]]; then
    (cd "$EXPORT_PRICES"; sha256sum --quiet -c "$base/prices.sha256")
fi
