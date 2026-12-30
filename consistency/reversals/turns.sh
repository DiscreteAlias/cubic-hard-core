#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d "$PWD/run.XXXXXXXX")
trap 'rm -rf -- "$out"' EXIT
export TMPDIR=$out
src=../../mixing/walks.cpp
echo "f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  $src" | sha256sum --quiet -c -
sed '/^int main(/,$d' "$src" > "$out/walks.hpp"
g++ -O3 -std=c++17 -Wall -I"$out" turns.cpp -o "$out/turns"
"$out/turns"
unset PYTHONOPTIMIZE
python3 -B - <<'PY'
from fractions import Fraction as F
assert F('.79686')**5000 < F('.3')**943
assert F('.89627')**10000 < F('.3')**909
print('Frequency cutoffs PASS')
PY
python3 -B match.py
