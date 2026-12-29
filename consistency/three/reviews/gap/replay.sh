#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "${1:?Pass the directory containing mixing/walks.cpp}" && pwd)
tmp=$(mktemp -d "$here/build.XXXXXXXX")
export TMPDIR="$tmp"
trap 'rm -rf -- "$tmp"' EXIT
src="$repo/mixing/walks.cpp"
printf '%s  %s\n' f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc "$src" | sha256sum --check --status
sed '/^Row key(/,$d' "$src" >"$tmp/walk_prefix.hpp"
g++ -O3 -std=c++17 -fopenmp -ffp-contract=off -I"$tmp" "$here/check.cpp" -lgmp -o "$tmp/check"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-5}
"$tmp/check" | tee "$tmp/result.log"
python3 -B "$here/bounds.py" "$tmp/result.log"
