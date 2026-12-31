#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 2 && $# != 4 ]]; then
    echo "Run bash replay.sh walk.txt ten.bin [grid nine.txt]" >&2
    exit 2
fi
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/run.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} TMPDIR=$work
digest() {
    printf '%s  %s\n' "$1" "$2" | sha256sum --quiet -c -
}

digest 61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6 "$1"
digest 56888f53b741bf842900f4dd48c159456f2667a6c6a5da5622c3299e1fcd7b0b "$2"
python3 -IB "$base/mesh.py" > "$work/grid"
if [[ $# == 4 ]]; then
    cmp "$work/grid" "$3"
    grid=$3
    catalog=$4
else
    grid=$work/grid
    catalog=$work/nine
    python3 -IB "$base/../catalog.py" > "$catalog"
fi
digest 221fec68842447db34b1d191d3163409725744c1857de8b7c0c2f939451c468a "$grid"
digest b3ec545fdf03ed5d97e111efb403fd4e4e6a586d0dc30931fc5ce0bf85d3a200 "$catalog"
g++ -std=c++17 -O3 -march=native -Wall -Wextra -fopenmp "$base/endpoints.cpp" -o "$work/endpoints"
"$work/endpoints" "$1" "$grid" "$catalog" "$2" | tee "$work/out"
python3 -IB "$base/cell.py" "$1" "$grid" "$catalog" "$2" "$work/out" | tee "$work/cell"
cat "$work/out" "$work/cell" | diff -u "$base/verified.log" -
