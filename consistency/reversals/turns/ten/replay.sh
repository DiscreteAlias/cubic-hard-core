#!/usr/bin/env bash
set -euo pipefail
test $# = 2
base=$(cd "$(dirname "$0")" && pwd)
turns=$base/..
work=$(mktemp -d "$base/replay.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
check_digest(){
    echo "$1  $2" | sha256sum --quiet -c -
}
check_digest 61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6 "$1"
check_digest acbca93f75a9c515791508f67ad6404425672b86b21362f632e630b8d6c331d8 "$2"
python3 -IB "$turns/audit/grid.py" > "$work/grid"
python3 -IB "$turns/shell/contacts.py" > "$work/five"
python3 -IB "$base/catalog.py" > "$work/nine"
check_digest 221fec68842447db34b1d191d3163409725744c1857de8b7c0c2f939451c468a "$work/grid"
check_digest 4c19549975cf3544db30aed4416293aa8034873a302f0c7183f9fad48d944903 "$work/five"
check_digest b3ec545fdf03ed5d97e111efb403fd4e4e6a586d0dc30931fc5ce0bf85d3a200 "$work/nine"

# Reuse the checked inequalities with the new rates. A five-exit arm
# in the nine-path test may now need the full interval through node 694.
sed 's/constexpr int q=999300;/constexpr int q=999940;/' "$turns/audit/certify.cpp" > "$work/certify.cpp"
sed -e 's|../audit/certify.cpp|certify.cpp|' -e 's/limit=997000/limit=999850/' \
    -e 's/left<high && high<=555/left<high \&\& high<=694/' "$turns/shell/check.cpp" > "$work/check.cpp"
sed 's/rate=997000/rate=999850/' "$turns/paths/blocks.cpp" > "$work/blocks.cpp"
check_digest c0e29babf3ecba8713917351967fe685013abc909820ea8d3c22728811968a47 "$work/check.cpp"
check_digest 55cba567ab9d9a1d5081e194205a4c320aa91f942dbc8e88d156412fa1b40e23 "$work/certify.cpp"
check_digest 329c63a82e6d3b27d6c1857b04475f7bb0cd79b6fbf5ef12f887b241a0ba552a "$work/blocks.cpp"
g++ -O3 -std=c++17 -Wall -Wextra -march=native -fopenmp -iquote "$work" -iquote "$turns/audit" \
    "$base/refit.cpp" -o "$work/refit"
output=()
if [[ -n ${EXPORT_TEN:-} ]]; then
    if [[ -L $EXPORT_TEN || ( -e $EXPORT_TEN && ! -p $EXPORT_TEN ) ]]; then
        echo "Choose a new output path" >&2
        exit 2
    fi
    output=("$EXPORT_TEN")
fi
"$work/refit" "$1" "$work/grid" "$2" "$work/nine" "$work/five" "${output[@]}" 2>&1 \
    | sed -u -E 's/ time [^ ]+$//' | tee "$work/result"
diff -u "$base/verified.log" "$work/result"
