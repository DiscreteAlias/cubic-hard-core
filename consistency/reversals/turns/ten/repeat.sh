#!/usr/bin/env bash
set -euo pipefail
test $# = 3
base=$(cd "$(dirname "$0")" && pwd)
turns=$base/..
work=$(mktemp -d "$base/verify.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
check_digest(){
    echo "$1  $2" | sha256sum --quiet -c -
}
check_digest 61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6 "$1"
check_digest 56888f53b741bf842900f4dd48c159456f2667a6c6a5da5622c3299e1fcd7b0b "$2"
check_digest e1f6c184eedce967ca635bb4d4fef44c72b4b2af9b2e3c165a27f4153039547b "$3"
python3 -IB "$turns/audit/grid.py" > "$work/grid"
check_digest 221fec68842447db34b1d191d3163409725744c1857de8b7c0c2f939451c468a "$work/grid"

# The independent endpoint verifier uses rates in ten-thousandths.
# Rescale to millionths, including the factor multiplying the RHS.
sed -e 's/160000\*target/16000000*target/' -e 's/9993,307/999940,307/' \
    -e 's/9970,400/999850,400/' -e 's/160000\*10/16000000*10/' \
    "$turns/paths/review/sweep.cpp" > "$work/second.cpp"
check_digest 137a4f927228d20be13810ce978423368b35d2574f66946e1773b98180e48298 "$work/second.cpp"
g++ -O3 -std=c++17 -march=native -fopenmp "$work/second.cpp" -o "$work/second"
g++ -O3 -std=c++17 -march=native -iquote "$turns/audit" "$turns/returns/clip/compare.cpp" -o "$work/compare"
{
    "$work/second" "$1" "$work/grid" "$2"
    "$work/compare" "$1" "$2" "$3"
} 2>&1 | tee "$work/observed"
diff -u "$base/repeat.log" "$work/observed"
python3 -IB "$base/rates.py"
