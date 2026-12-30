#!/usr/bin/env bash
set -euo pipefail
base=$(cd -- "$(dirname -- "$0")" && pwd -P)
audit="$base/../jumps/audit"
work=$(mktemp -d "$base/walk.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work
cd "$work"
sed '/^int main(/,$d' "$base/../../../mixing/walks.cpp" >walks.hpp
build=(g++ -std=c++17 -O3 -Wall -Wextra -iquote .)
"${build[@]}" "$audit/raw.cpp" -o raw
"${build[@]}" "$base/compile.cpp" -o compile
./raw --turns >raw.txt 2>raw.log
./compile >walk.txt 2>compile.log
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  walk.txt" | sha256sum --quiet -c -
python3 -IB "$audit/audit.py" --turns
