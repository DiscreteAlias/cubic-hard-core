#!/usr/bin/env bash
# Run from anywhere. Provide the walk filename and, optionally, the coupled directory.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
walk=$(realpath "$1")
base=$(realpath "${2:-$here/..}")
work=$(mktemp -d "$here/check.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
if [[ -n ${EXPORT_PROPOSAL:-} ]]; then
    target=$(realpath -m "$EXPORT_PROPOSAL")
fi
cd "$work"
export TMPDIR=$work OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
echo "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6  $walk" | sha256sum --quiet -c -
build=(g++ -std=c++17 -O3 -fopenmp -march=native -Wall -Wextra)
if [[ $(uname -m) == x86_64 ]]; then build+=(-mprefer-vector-width=512); fi

# Extract a terminal proposal. No inequality from this step is trusted.
python3 -IB "$base/grid.py" 32 > grid
sed -e '/bool verify=h==4;/a\        if(verify){ for(const auto\& row:w)cout.write(reinterpret_cast<const char*>(row.data()),sizeof row); return !cout.good(); }' \
    -e 's/cout<<"proposal "/cerr<<"proposal "/' "$base/certify.cpp" > fitter.cpp
"${build[@]}" -I"$base" -DFINE fitter.cpp -o fitter
./fitter "$walk" grid > proposal.bin
sha256sum proposal.bin
if [[ -n ${EXPORT_PROPOSAL:-} ]]; then
    ( set -o noclobber; cat proposal.bin > "$target" )
fi

# Independent integer bounds and recurrence.
python3 -IB "$here/bounds.py" 32 > bounds
cmp bounds grid
"${build[@]}" -I"$base/../audit" "$here/verify.cpp" -o verify
./verify "$walk" bounds proposal.bin
python3 -IB "$here/bounds.py" 64 > bounds64
"${build[@]}" -I"$base/../audit" -DREFINED "$here/verify.cpp" -o refined
./refined "$walk" bounds64 proposal.bin
