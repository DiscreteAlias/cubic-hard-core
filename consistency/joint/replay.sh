#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d "$PWD/run.XXXXXXXX")
trap 'rm -rf -- "$out"' EXIT
export TMPDIR=$out OMP_NUM_THREADS=${OMP_NUM_THREADS:-3}
unset PYTHONOPTIMIZE
python3 -B check.py
python3 -B projection.py > "$out/projection.log"
cmp projection.log "$out/projection.log"
cat "$out/projection.log" >&2
src=../../mixing/walks.cpp
echo "f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  $src" | sha256sum --quiet -c -
flags=(-std=c++17 -O3 -Wall -fopenmp)
g++ "${flags[@]}" "$src" -o "$out/walks"
"$out/walks" 8 1 > "$out/E2.txt"
echo "bdd91f52a83b98dcdfb481743f5f230e07767fccc25df4ad11b83f9b6204af09  $out/E2.txt" | sha256sum --quiet -c -
sed '/^int main(/,$d' "$src" > "$out/walks.hpp"
g++ "${flags[@]}" squares.cpp -o "$out/squares"
g++ "${flags[@]}" -I"$out" routes.cpp -o "$out/routes"
"$out/squares" < "$out/E2.txt"
"$out/routes"
