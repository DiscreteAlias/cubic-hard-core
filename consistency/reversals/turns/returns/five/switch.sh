#!/usr/bin/env bash
set -euo pipefail
test "$#" = 2
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work
(cd "$2"; sed -n '3p;5p' "$base/prices.sha256" | sha256sum --quiet -c -)
EXPORT_ISOLATED="$work/iso" bash "$base/isolated.sh" "$1"
echo "afc8b5a05e8e305f7047125b3da97c001623d3a20685217cf84f6901fb90a7ed  $work/iso" | sha256sum --quiet -c -
g++ -O3 -std=c++17 -march=native -Wall -Wextra "$base/switch.cpp" -o "$work/switch"
{
    "$work/switch" "$work/iso" "$2/p3.bin" "$2/p5.bin"
    python3 -IB "$base/switch.py"
} | tee "$work/log"
diff -u "$base/switch.log" "$work/log"
