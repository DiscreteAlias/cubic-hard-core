#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d "$PWD/run.XXXXXXXX")
trap 'rm -rf -- "$out"' EXIT
export TMPDIR=$out
src=../../mixing/walks.cpp
echo "f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  $src" | sha256sum --quiet -c -
sed '/^int main(/,$d' "$src" > "$out/walks.hpp"
g++ -O3 -std=c++17 -Wall -I"$out" square_cut.cpp -o "$out/check"
"$out/check" | tee "$out/walk.log"
cmp walk.log "$out/walk.log"
unset PYTHONOPTIMIZE
python3 -B - <<'PY'
from fractions import Fraction as F
assert F('.98820')**5000 < F('.13')**29
assert F('.99812')**2500 < F('.01')
assert F('3.70215')**50 < F('1.2')**359
assert F('4.35198')*F('.22978') < 1
print("Scalar implications PASS")
PY
