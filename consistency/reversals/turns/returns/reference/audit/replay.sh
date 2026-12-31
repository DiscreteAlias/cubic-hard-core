#!/usr/bin/env bash
set -euo pipefail
test "$#" = 2
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
printf '%s  %s\n' 61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6 "$1" | sha256sum -c - --quiet
python3 -IB "$base/scalars.py"
sed '/^int main(/,$d' "$2" > "$work/raw.hpp"
for program in blocks joint; do
    g++ -std=c++17 -O3 -Wall -Wextra -iquote "$work" "$base/$program.cpp" -o "$work/$program"
    "$work/$program" "$1"
done
python3 -IB "$base/corner.py" "$1"
