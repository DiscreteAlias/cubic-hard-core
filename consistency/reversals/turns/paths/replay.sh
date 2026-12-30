#!/usr/bin/env bash
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
turns=$base/..
audit=$turns/audit
build=(g++ -std=c++17 -O3 -Wall -Wextra -march=native)
work=$(mktemp -d "$base/replay.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
case $# in
    0)
        # The published compiler and floating search supply inputs only.
        walk=$work/walk.txt
        initial=$work/proposal.bin
        sed '/^int main(/,$d' "$turns/../../../mixing/walks.cpp" > "$work/walks.hpp"
        "${build[@]}" -iquote "$work" "$turns/compile.cpp" -o "$work/compile"
        "${build[@]}" -fopenmp "$turns/propose.cpp" -o "$work/propose"
        "$work/compile" > "$walk"
        (cd "$work" && ./propose < "$walk")
        ;;
    2) walk=$1; initial=$2 ;;
    *) echo "Usage: bash replay.sh [walk.txt proposal.bin]" >&2; exit 2 ;;
esac
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $walk" | sha256sum --quiet -c -
python3 -IB "$audit/grid.py" > "$work/grid.txt"
echo "221fec68842447db34b1d191d3163409725744c1857de8b7c0c2f939451c468a  $work/grid.txt" | sha256sum --quiet -c -
"${build[@]}" "$audit/absent.cpp" -o "$work/absent"
"${build[@]}" -fopenmp "$base/blocks.cpp" -o "$work/blocks"
"$work/absent" "$walk"
save=()
if [[ -n ${EXPORT_HEIGHTS:-} ]]; then
    if [[ -e $EXPORT_HEIGHTS || -L $EXPORT_HEIGHTS ]]; then
        echo "Choose a new path for EXPORT_HEIGHTS" >&2; exit 2
    fi
    save=("$EXPORT_HEIGHTS")
fi
"$work/blocks" "$walk" "$work/grid.txt" "$initial" "${save[@]}"
python3 -IB "$base/scalar.py"
python3 -IB "$base/charge.py"
