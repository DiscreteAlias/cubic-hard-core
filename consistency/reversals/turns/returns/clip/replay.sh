#!/usr/bin/env bash
set -euo pipefail
test $# = 3
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/work.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $1" | sha256sum --quiet -c -
echo "acbca93f75a9c515791508f67ad6404425672b86b21362f632e630b8d6c331d8  $2" | sha256sum --quiet -c -
echo "e1f6c184eedce967ca635bb4d4fef44c72b4b2af9b2e3c165a27f4153039547b  $3" | sha256sum --quiet -c -
python3 -IB "$base/scalars.py"
g++ -O3 -std=c++17 -Wall -Wextra -iquote "$base/../../audit" "$base/compare.cpp" -o "$work/compare"
"$work/compare" "$1" "$2" "$3"
