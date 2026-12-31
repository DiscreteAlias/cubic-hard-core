#!/usr/bin/env bash
set -euo pipefail
test $# = 1
base=$(cd "$(dirname "$0")" && pwd)
ref="$base/../reference"
work=$(mktemp -d "$base/work.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work" OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $1" | sha256sum --quiet -c -
python3 -IB "$ref/constants.py"
sed '/^int main(/,$d' "$ref/../../../../../mixing/walks.cpp" > "$work/walks.hpp"
# Keep the full construction through the rounded squared coefficients.
sed -e "/^using namespace paths;/r $base/tangent.inc" \
    -e '/            for(int v:queue)/,$d' \
    -e 's/,maxi\[6\]{},where\[6\]{}//' "$ref/physical.cpp" > "$work/test.cpp"
cat "$base/census.inc" >> "$work/test.cpp"
g++ -O3 -std=c++17 -march=native -Wall -Wextra -fopenmp -iquote "$ref" "$work/test.cpp" -o "$work/test"
"$work/test" "$1"
