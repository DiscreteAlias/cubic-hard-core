#!/usr/bin/env bash
# Default full run. Supply absolute GRAPH or CERT paths for previously generated data.
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
m=$(cd .. && pwd)
tmp=$(mktemp -d "$here/run.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR=$tmp OMP_NUM_THREADS=${OMP_NUM_THREADS:-5}
unset PYTHONOPTIMIZE
mode=${1:-full}
(cd "$m"; sha256sum --quiet -c "$here/source.sha256")
python3 -B scalar.py | tee "$tmp/scalar.log"
cmp "$tmp/scalar.log" scalar.log
case "$mode" in
    quick) exit 0 ;;
    full|compile) ;;
    *) exit 2 ;;
esac
cd "$tmp"
flags=(-std=c++17 -O3 -fopenmp)
sed 's/constexpr int L=160;/constexpr int L=256;/' "$m/band.hpp" >band.hpp
cp "$m/search.cpp" .
# Use only the positive-activity branch.
sed -e 's/J=1000/J=2000/g;s/high<=97770048/high<=97855000/;s/endpoint<=683/endpoint<=1366/;s/startpoint\[d\]>=30/startpoint[d]>=60/' "$m/verify.cpp" >verify.cpp
g++ "${flags[@]}" -march=native -ffast-math search.cpp -o search
g++ "${flags[@]}" verify.cpp -lgmpxx -lgmp -o verify
g++ "${flags[@]}" "$m/walks.cpp" -o walks
# Bind the generated header to this band as well as to its mesh.
sed -e 's/97770048, 97840000/97840000, 97855000/;s/J = 1000$/J = 2000/;s/30 <= min(first)/60 <= min(first)/;s/last <= 683/last <= 1366/' \
    -e '/def main():/a\    print(f"constexpr int Low = {L}, High = {U};")' "$m/audit/direct/grid.py" >grid.py
sed -e 's/97840000/97855000/g;s/97770048/97840000/g;s/J == 1000/J == 2000/;s/2370\*/680*/;s/0.00002370/0.00000680/' \
    -e '/#include <grid.hpp>/a static_assert(Low == 97840000 \&\& High == 97855000);' "$m/audit/direct/rows.cpp" >rows.cpp
python3 -B grid.py >grid.hpp 2>grid.log
cmp "$here/grid.log" grid.log
g++ "${flags[@]}" -march=native -I. rows.cpp -o rows
if [[ "$mode" == compile ]]; then exit 0; fi
if [[ -z "${GRAPH:-}" ]]; then
    GRAPH="$tmp/candidate.txt"
    ./walks 12 1 > "$GRAPH"
fi
[[ "$(sha256sum < "$GRAPH" | cut -d' ' -f1)" == 164e0ee541570362348a4d0f55589dc98280e180b2cc1ceaacca8639c9f32246 ]]
if [[ -z "${CERT:-}" ]]; then
    CERT="$tmp/table"
    ./search "$GRAPH" 97840000 97855000 30 - |
        ./verify "$GRAPH" 97840000 97855000 - "$CERT" | tee result
    cmp "$here/result.log" result
    if [[ -n "${SAVE:-}" ]]; then
        [[ "$SAVE" == /* && ! -e "$SAVE" ]]
        cp -- "$CERT" "$SAVE"
    fi
fi
sha256sum < "$CERT"
./verify "$GRAPH" 97840000 97855000 "$CERT" --strict | tee strict
cmp "$here/result.log" strict
./rows "$GRAPH" "$CERT"
