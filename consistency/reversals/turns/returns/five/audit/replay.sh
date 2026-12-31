#!/usr/bin/env bash
set -euo pipefail
test "$#" = 6
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
walk=$1
shift
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $walk" | sha256sum --quiet -c -
python3 -IB "$base/chords.py" > "$work/grid"
echo "97d5a2671dfe1eb6f9bee5faca485749a00923b34159e25f38fcd93aad7c0d8c  $work/grid" | sha256sum --quiet -c -
g++ -std=c++17 -O3 -march=native -Wall -Wextra "$base/verify.cpp" -o "$work/verify"
"$work/verify" "$walk" "$work/grid" "$@" | tee "$work/log"
diff -u "$base/verified.log" "$work/log"
