#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d "$PWD/run.XXXXXXXX")
trap 'rm -rf -- "$out"' EXIT
export TMPDIR=$out
src=../../mixing/walks.cpp
echo "5d2786ffa3537794a7d750d8714932907a5b6fbdc245b7d8270aa8904051baa0  ../feasibility/drift.txt" | sha256sum --quiet -c -
echo "f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  $src" | sha256sum --quiet -c -
sed '/^int main(/,$d' "$src" > "$out/walks.hpp"
g++ -O3 -std=c++17 -Wall -I"$out" check.cpp -o "$out/check"
"$out/check" | tee "$out/verified.log"
cmp verified.log "$out/verified.log"
unset PYTHONOPTIMIZE
python3 -B - <<'PY'
for q, n, k in [(999340,14000,10000),(995440,860,50),(999916,100000,4000)]:
    assert q**n*k < 1000000**n
assert 168*860 < 145000
print("Passage and variation bounds PASS")
PY
python3 -B gates/cross.py
