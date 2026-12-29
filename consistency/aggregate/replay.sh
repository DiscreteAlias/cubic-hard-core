#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
m=$(cd ../../mixing && pwd)
tmp=$(mktemp -d "$here/build.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} TMPDIR="$tmp"
mode=${1:-quick}
unset PYTHONOPTIMIZE
sha256sum --quiet -c SHA256SUMS
(cd "$m" && sha256sum --quiet -c <<'HASHES'
b7b037fb119935c307b4c47526312ddc67ac2483f9f3fa19614090760e8488d6  band.hpp
f4e8dc5b0967e82ffacb50e3cb21eb9028e0656447669d2cff6fe8a9574c4bfb  search.cpp
d5fbe8dddd83244899cac2f46a4f67aa1357ea3193dd487bf1e7517cf17140f4  verify.cpp
f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  walks.cpp
HASHES
)
python3 -B tube.py | tee "$tmp/tube.log"
cmp tube.log "$tmp/tube.log"
python3 -B verify_prefix.py prefix.log
case "$mode" in
  quick) exit 0 ;;
  compile|prefix|13|14|all|graphs) ;;
  *) exit 2 ;;
esac
cd "$tmp"
flags=(-std=c++17 -O3 -fopenmp -ffp-contract=off)
if [[ "$mode" == all || "$mode" == compile || "$mode" == prefix ]]; then
  sed '/^\/\/ The trie/,$d' "$m/walks.cpp" >prefix.cpp
  cat "$here/prefix.inc" >>prefix.cpp
  g++ "${flags[@]}" prefix.cpp -o prefix
  if [[ "$mode" != compile ]]; then
    ./prefix 1 14 14 >prefix.log
    python3 -B "$here/verify_prefix.py" prefix.log
    cmp <(cut -d' ' -f1-5 prefix.log) <(cut -d' ' -f1-5 "$here/prefix.log")
  fi
fi
if [[ "$mode" == prefix ]]; then exit 0; fi
sed -e 's/high<=97770048/high<=100000000/' -e 's/endpoint<=683/endpoint<=694/' \
    -e 's/pr<rat(1,2)/pr<rat(501,1000)/' "$m/verify.cpp" >verify.cpp
g++ "${flags[@]}" verify.cpp -lgmpxx -lgmp -o verify
for width in 13 14; do
  if [[ "$mode" == 13 || "$mode" == 14 ]]; then [[ "$mode" == "$width" ]] || continue; fi
  sed '/^int main(/,$d' "$m/walks.cpp" >slab.cpp
  native=()
  if [[ "$width" == 14 ]]; then
    sed -i 's/extend(previous,memory,1,/extend(previous,memory+2*(previous==0\&\&a>=2),1,/' slab.cpp
    digest=7caafe328a00e8704d10246e725e092b76d9356eae4ad5c61d4f191224cb6037
    n=1841739
    it=40
    native=(-march=native)
  else
    digest=aae766be2c975eebf8c2e8e059435053b21f2ecf55478e15b89afca19a7105a1
    n=816191
    it=42
  fi
  cat "$here/slab.inc" >>slab.cpp
  g++ "${flags[@]}" slab.cpp -o slab
  g++ "${flags[@]}" "${native[@]}" "$m/search.cpp" -o search
  if [[ "$mode" == compile ]]; then continue; fi
  ./slab 8 1 "$width" >graph
  echo "$digest  graph" | sha256sum -c
  [[ "$(head -1 graph)" == "$n" ]]
  if [[ "$mode" == graphs ]]; then continue; fi
  ./search graph 97770048 100000000 "$it" - | ./verify graph 97770048 100000000 - | tee result
  grep -Fxq "VERIFIED $n rows on [97770048,100000000] / 100000000" result
done
