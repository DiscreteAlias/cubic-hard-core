#!/usr/bin/env bash
# Usage: bash geometry.sh path/to/repository
set -euo pipefail
[[ $# == 1 ]] || { echo "Expected a repository directory" >&2; exit 2; }
src=$(cd "$(dirname "$0")" && pwd)
m=$(cd "$1/mixing" && pwd)
tmp=$(mktemp -d "$PWD/geometry.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR="$tmp"
(cd "$m" && sha256sum --quiet -c <<'HASHES'
f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  walks.cpp
HASHES
)
cd "$tmp"
python3 -B "$src/extract.py" "$m/walks.cpp" >extract.cpp
g++ -std=c++17 -O3 extract.cpp -o extract
./extract 12 1 >candidate.txt 2>extract.log
sha256sum --quiet -c <<'HASHES'
164e0ee541570362348a4d0f55589dc98280e180b2cc1ceaacca8639c9f32246  candidate.txt
HASHES
g++ -std=c++17 -O3 "$src/geometry.cpp" -o geometry
./geometry trie.bin class.bin candidate.txt
python3 -B "$src/geometry_controls.py" ./geometry trie.bin class.bin candidate.txt
