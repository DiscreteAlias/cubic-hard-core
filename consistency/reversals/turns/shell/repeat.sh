#!/usr/bin/env bash
# Additional read-only check of the shell inequalities on the full refit.
set -euo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage: bash repeat.sh walk.txt five.bin" >&2
    exit 2
fi
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$base/repeat.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $1" | sha256sum --quiet -c -
python3 -IB "$base/../audit/grid.py" > "$work/grid.txt"
echo "221fec68842447db34b1d191d3163409725744c1857de8b7c0c2f939451c468a  $work/grid.txt" | sha256sum --quiet -c -
python3 -IB "$base/contacts.py" > "$work/catalog.txt"
python3 -IB "$base/forward.py" "$work/catalog.txt"
sed '/^int main(/,$d' "$base/../paths/review/sweep.cpp" > "$work/envelope.hpp"
g++ -std=c++17 -O3 -march=native -Wall -Wextra -fopenmp -iquote "$work" "$base/repeat.cpp" -o "$work/repeat"
"$work/repeat" "$1" "$work/grid.txt" "$2" "$work/catalog.txt"
