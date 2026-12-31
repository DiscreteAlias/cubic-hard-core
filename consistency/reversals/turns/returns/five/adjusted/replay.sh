#!/usr/bin/env bash
set -euo pipefail
test "$#" -ge 2
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work" OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
walk=$1
prices=$2
shift 2
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $walk" | sha256sum --quiet -c -
(cd "$prices"; sed -n '1p;3p;5p' "$base/../prices.sha256" | sha256sum --quiet -c -)
python3 -IB "$base/inputs.py" "$walk" "$prices/p1.bin"
python3 -IB "$base/../../coupled/grid.py" 16 > "$work/grid"
echo "fae51ca1ce7a04bc2e15ceab9d69cdb9c9be3e9cdc4b3432b872300826586d39  $work/grid" | sha256sum --quiet -c -
g++ -O3 -std=c++17 -march=native -fopenmp -Wall -Wextra -iquote "$base/../../../audit" "$base/returns.cpp" -o "$work/returns"
if test "$#" = 0; then set -- 1 6 7 8 9; fi
unset EXPORT_ADJUSTED
if [[ -n ${EXPORT_HEIGHTS:-} ]]; then mkdir -- "$EXPORT_HEIGHTS"; fi
for n in "$@"; do
    case $n in
        1) q=9400;;
        6|7) q=9738;;
        8) q=9875;;
        9) q=9970;;
        *) exit 2;;
    esac
    if [[ -n ${EXPORT_HEIGHTS:-} ]]; then export EXPORT_ADJUSTED="$EXPORT_HEIGHTS/w$n.bin"; fi
    "$work/returns" "$walk" "$work/grid" "$prices/p1.bin" "$q" "$n" | tee "$work/h$n.log"
    diff -u "$base/h$n.log" "$work/h$n.log"
done
python3 -IB "$base/rates.py" | tee "$work/rates"
diff -u "$base/rates.log" "$work/rates"
EXPORT_ISOLATED="$work/isolated" bash "$base/../isolated.sh" "$walk"
echo "afc8b5a05e8e305f7047125b3da97c001623d3a20685217cf84f6901fb90a7ed  $work/isolated" | sha256sum --quiet -c -
g++ -O3 -std=c++17 -march=native -Wall -Wextra "$base/joins.cpp" -o "$work/joins"
{
    "$work/joins" "$work/isolated" "$prices"/p{1,3,5}.bin
    python3 -IB "$base/patterns.py"
} | tee "$work/patterns"
diff -u "$base/patterns.log" "$work/patterns"
g++ -std=c++17 -O3 -Wall -Wextra -Werror "$base/check_joins.cpp" -o "$work/check_joins"
"$work/check_joins" "$prices"/p{1,3,5}.bin "$work/isolated" | tee "$work/joins"
diff -u "$base/joins.log" "$work/joins"
python3 -IB "$base/check.py" | tee "$work/audit"
diff -u "$base/audit.log" "$work/audit"
python3 -IB "$base/reset.py" | tee "$work/reset"
diff -u "$base/reset.log" "$work/reset"
