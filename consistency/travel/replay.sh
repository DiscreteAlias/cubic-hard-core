#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
m=$(cd ../../mixing && pwd)
tmp=$(mktemp -d "$here/build.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} TMPDIR="$tmp"
unset PYTHONOPTIMIZE
sha256sum --quiet -c SHA256SUMS
(cd "$m" && sha256sum --quiet -c <<'HASHES'
b7b037fb119935c307b4c47526312ddc67ac2483f9f3fa19614090760e8488d6  band.hpp
f4e8dc5b0967e82ffacb50e3cb21eb9028e0656447669d2cff6fe8a9574c4bfb  search.cpp
d5fbe8dddd83244899cac2f46a4f67aa1357ea3193dd487bf1e7517cf17140f4  verify.cpp
f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  walks.cpp
HASHES
)
cd "$tmp"
neg=800
rate=924
[[ "$rate" == 924 && "$neg" == 800 ]]
python3 -c 'import sys
from fractions import Fraction as F
z,q=map(lambda t:F(int(t),1000),sys.argv[1:])
assert q**20 < z**7 * F(9991,10000)**20
print("PASS rate at displacement 3n/10")' "$neg" "$rate"
sed '/^int main(/,$d' "$m/walks.cpp" >graph.cpp
cat "$here/travel.inc" >>graph.cpp
g++ -O3 -std=c++17 graph.cpp -o graph
digest=955b041bce57c2bb3b263a0a2e8c45efb28fb45009e9005b166b5f99ae661181
case "${1:-all}" in
  graph) [[ "$(./graph | sha256sum | cut -d' ' -f1)" == "$digest" ]]; echo "PASS graph"; exit 0 ;;
  all) ;;
  *) exit 2 ;;
esac
./graph | gzip -1 >signed.txt.gz
[[ "$(gzip -dc signed.txt.gz | sha256sum | cut -d' ' -f1)" == "$digest" ]]
python3 -B "$here/build.py" "$m"
flags=(-std=c++17 -O3 -fopenmp -DNEG="$neg" -DRATE="$rate")
g++ "${flags[@]}" -march=native -ffast-math search.cpp -o search
g++ "${flags[@]}" verify.cpp -lgmpxx -lgmp -o verify
./search <(gzip -dc signed.txt.gz) 100000000 100000000 30 - |
    ./verify <(gzip -dc signed.txt.gz) 100000000 100000000 - | tee result
grep -Fxq "VERIFIED 952984 rows on [100000000,100000000] / 100000000" result
