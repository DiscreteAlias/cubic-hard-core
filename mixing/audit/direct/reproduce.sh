#!/usr/bin/env bash
# Usage: bash reproduce.sh full|check|controls path/to/repository path/to/output
set -euo pipefail
[[ $# == 3 ]] || { echo "Expected mode, repository and output directory" >&2; exit 2; }
mode=$1
case "$mode" in full|check|controls) ;; *) exit 2 ;; esac
src=$(cd "$(dirname "$0")" && pwd)
m=$(cd "$2/mixing" && pwd)
if [[ $mode == full ]]; then
    mkdir -- "$3"
elif [[ $mode == controls ]]; then
    mkdir -p -- "$3"
fi
cd "$3"
tmp=$(mktemp -d "$PWD/direct-check.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR="$tmp" OMP_NUM_THREADS="${OMP_NUM_THREADS:-5}"
unset PYTHONOPTIMIZE
(
    cd "$m"
    sha256sum --quiet -c <<'HASHES'
f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  walks.cpp
d5fbe8dddd83244899cac2f46a4f67aa1357ea3193dd487bf1e7517cf17140f4  verify.cpp
b7b037fb119935c307b4c47526312ddc67ac2483f9f3fa19614090760e8488d6  band.hpp
f4e8dc5b0967e82ffacb50e3cb21eb9028e0656447669d2cff6fe8a9574c4bfb  search.cpp
e998d7b8088df227a9d5b9a72a55ce7d79fb6e5bcd51ec8ee2b594921f64507e  extension/replay.sh
c7cf6204d549cb28e2c3e9b516758f626266c3679e2eccb21c95921586b72eba  extension/SHA256SUMS
HASHES
    cd extension
    sha256sum --quiet -c SHA256SUMS
)
flags=(-std=c++17 -O3 -fopenmp)
sed 's/high<=97770048/high<=97840000/' "$m/verify.cpp" >"$tmp/verify.cpp"
g++ "${flags[@]}" "$tmp/verify.cpp" -lgmpxx -lgmp -o "$tmp/verify"
python3 -B "$src/controls.py" "$tmp/verify" | tee controls.log
if [[ $mode == controls ]]; then exit 0; fi
export GRAPH="$PWD/candidate.txt" CERT_DIR="$PWD/tables"
if [[ $mode == full ]]; then
    g++ "${flags[@]}" "$m/walks.cpp" -o "$tmp/walks"
    "$tmp/walks" 12 1 >candidate.txt 2>walks.log
fi
sha256sum -c <<'HASHES'
164e0ee541570362348a4d0f55589dc98280e180b2cc1ceaacca8639c9f32246  candidate.txt
HASHES
if [[ $mode == full ]]; then
    bash "$m/extension/replay.sh" 84 2>replay.log | tee direct.log
else
    "$tmp/verify" candidate.txt 97770048 97840000 tables/97840000.cert --strict
fi
sha256sum candidate.txt tables/97840000.cert | tee output.sha256
python3 -B "$src/grid.py" >"$tmp/grid.hpp"
g++ "${flags[@]}" -march=native -I"$tmp" "$src/rows.cpp" -o "$tmp/rows"
"$tmp/rows" candidate.txt tables/97840000.cert | tee rows.log
