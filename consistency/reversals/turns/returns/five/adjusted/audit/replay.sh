#!/usr/bin/env bash
set -euo pipefail
test "$#" -ge 3
walk=$1
p1=$2
if test -d "$p1"; then p1="$p1/p1.bin"; fi
tables=$3
shift 3
if test "$#" -eq 0; then set -- 1 6 7 8 9; fi
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$here/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $walk" | sha256sum --quiet -c -
echo "c8202ee9cc53ee50e8899ac8ffc05b1c17e0fb9f84608f7bc54efdf50baf290a  $p1" | sha256sum --quiet -c -
g++ -std=c++17 -O3 -fopenmp -Wall -Wextra "$here/direct.cpp" -o "$work/check"
for k in "$@"; do
    case "$k" in
        1) q=9400;;
        6|7) q=9738;;
        8) q=9875;;
        9) q=9970;;
        *) exit 2;;
    esac
    if ! test -e "$work/grid$q"; then
        python3 -IB "$here/chord.py" "$q" > "$work/grid$q"
    fi
    (cd "$tables"; grep "  w$k.bin$" "$here/proposals.sha256" | sha256sum --quiet -c -)
    "$work/check" "$walk" "$work/grid$q" "$p1" "$tables/w$k.bin" "$k" | tee "$work/result$k.log"
    diff -u "$here/result$k.log" "$work/result$k.log"
done
python3 -IB "$here/cuts.py" | tee "$work/cuts.log"
diff -u "$here/cuts.log" "$work/cuts.log"
python3 -IB "$here/combined.py" | tee "$work/combined.log"
diff -u "$here/combined.log" "$work/combined.log"
