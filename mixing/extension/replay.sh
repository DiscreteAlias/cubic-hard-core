#!/usr/bin/env bash
# From any directory. Use absolute paths for GRAPH and CERT_DIR.
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
m=$(cd .. && pwd)
tmp=$(mktemp -d "$here/build.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR="$tmp"
unset PYTHONOPTIMIZE
sha256sum --quiet -c SHA256SUMS
(cd "$m" && sha256sum --quiet -c <<'HASHES'
b7b037fb119935c307b4c47526312ddc67ac2483f9f3fa19614090760e8488d6  band.hpp
f4e8dc5b0967e82ffacb50e3cb21eb9028e0656447669d2cff6fe8a9574c4bfb  search.cpp
d5fbe8dddd83244899cac2f46a4f67aa1357ea3193dd487bf1e7517cf17140f4  verify.cpp
f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  walks.cpp
HASHES
)
for file in extension_check affine; do
  python3 -B "$file.py" | tee "$tmp/$file.log"
  cmp "$file.log" "$tmp/$file.log"
done
mode=${1:-84}
case "$mode" in
  quick) exit 0 ;;
  82|84|all|compile) ;;
  *) exit 2 ;;
esac
cd "$tmp"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-6}
flags=(-std=c++17 -O3 -fopenmp)
sed 's/high<=97770048/high<=97840000/' "$m/verify.cpp" >verify.cpp
g++ "${flags[@]}" verify.cpp -lgmpxx -lgmp -o verify
g++ "${flags[@]}" -march=native -ffast-math "$m/search.cpp" -o search
g++ "${flags[@]}" "$m/walks.cpp" -o walks
if [[ "$mode" == compile ]]; then exit 0; fi
if [[ -z "${GRAPH:-}" ]]; then
    GRAPH="$tmp/candidate.txt"
    ./walks 12 1 > "$GRAPH"
fi
[[ "$(head -n1 "$GRAPH")" == 4749044 ]]
[[ "$(sha256sum < "$GRAPH" | cut -d' ' -f1)" == 164e0ee541570362348a4d0f55589dc98280e180b2cc1ceaacca8639c9f32246 ]]
for tag in 82 84; do
  if [[ "$mode" != all && "$mode" != "$tag" ]]; then continue; fi
  stop="97${tag}0000"
  save=()
  if [[ -n "${CERT_DIR:-}" ]]; then
    mkdir -p "$CERT_DIR"
    save=("$CERT_DIR/$stop.cert")
  fi
  ./search "$GRAPH" 97770048 "$stop" 28 - |
      ./verify "$GRAPH" 97770048 "$stop" - "${save[@]}" | tee result
  cmp result "$here/r$tag.log"
  if [[ -n "${CERT_DIR:-}" ]]; then
    ./verify "$GRAPH" 97770048 "$stop" "$CERT_DIR/$stop.cert" --strict
  fi
done
