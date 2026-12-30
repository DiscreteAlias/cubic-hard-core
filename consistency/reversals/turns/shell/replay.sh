#!/usr/bin/env bash
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
turns=$base/..
proof=$turns/paths/review
build=(g++ -std=c++17 -O3 -Wall -Wextra -march=native)
work=$(mktemp -d "$base/replay.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
mode=${MODE:-signed}
case "$mode" in
    signed|exceptions|all) ;;
    *) echo "Unknown MODE" >&2; exit 2 ;;
esac
case $# in
    0)
        walk=$work/walk.txt
        seed=$work/eight.bin
        sed '/^int main(/,$d' "$turns/../../../mixing/walks.cpp" > "$work/walks.hpp"
        "${build[@]}" -iquote "$work" "$turns/compile.cpp" -o "$work/compile"
        "${build[@]}" -fopenmp "$turns/propose.cpp" -o "$work/propose"
        "$work/compile" > "$walk"
        (cd "$work" && ./propose < "$walk")
        EXPORT_HEIGHTS=$seed bash "$turns/paths/replay.sh" "$walk" "$work/proposal.bin"
        ;;
    2) walk=$1; seed=$2 ;;
    *) echo "Usage: bash replay.sh [walk.txt eight.bin]" >&2; exit 2 ;;
esac
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $walk" | sha256sum --quiet -c -
python3 -IB "$turns/audit/grid.py" > "$work/grid.txt"
echo "221fec68842447db34b1d191d3163409725744c1857de8b7c0c2f939451c468a  $work/grid.txt" | sha256sum --quiet -c -
python3 -IB "$proof/scalar.py" "$work/grid.txt"
python3 -IB "$base/contacts.py" > "$work/catalog.txt"
if [[ $mode == all ]]; then
    python3 -IB "$base/forward.py" "$work/catalog.txt"
fi
python3 -IB "$base/entropy.py"
python3 -IB "$base/scalar.py"
"${build[@]}" "$proof/forward.cpp" -o "$work/forward"
"${build[@]}" -fopenmp "$proof/sweep.cpp" -o "$work/sweep"
"${build[@]}" -fopenmp "$base/check.cpp" -o "$work/check"
"$work/forward" "$walk"
table=$seed
if [[ $mode != signed && ${PREPARED:-0} != 1 ]]; then
    table=${EXPORT_REFIT:-$work/repaired.bin}
    if [[ -e $table || -L $table ]]; then
        echo "Choose a new path for EXPORT_REFIT" >&2; exit 2
    fi
    "${build[@]}" -fopenmp "$base/refit.cpp" -o "$work/refit"
    "$work/refit" "$walk" "$work/grid.txt" "$seed" "$work/catalog.txt" "$mode" "$table"
fi
"$work/sweep" "$walk" "$work/grid.txt" "$table"
"$work/check" "$walk" "$work/grid.txt" "$table" "$work/catalog.txt" "$mode"
