#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d "$PWD/run.XXXXXXXX")
trap 'rm -rf -- "$out"' EXIT
export TMPDIR=$out
echo "5d2786ffa3537794a7d750d8714932907a5b6fbdc245b7d8270aa8904051baa0  ../../feasibility/drift.txt" | sha256sum --quiet -c -
g++ -std=c++17 -O3 -march=native -Wall -Wextra peak.cpp -o "$out/peak"
"$out/peak" >"$out/peaks.log"
cmp peaks.log "$out/peaks.log"
python3 -I -B attain.py "$out/peaks.log"
