#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
repo=$(cd ../.. && pwd)
tmp=$(mktemp -d "$here/build.XXXXXXXX")
export TMPDIR="$tmp"
trap 'rm -rf -- "$tmp"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-5}
unset PYTHONOPTIMIZE
sha256sum -c --quiet SHA256SUMS
(cd ../three && sha256sum -c --quiet SHA256SUMS)
echo "f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc  $repo/mixing/walks.cpp" | sha256sum -c
python3 -B check.py
mode=${1:-quick}
case "$mode" in
  quick) exit 0 ;;
  compile|full|project) ;;
  *) exit 2 ;;
esac
cd "$tmp"
flags=(-std=c++17 -O3 -ffp-contract=off -fopenmp -I"$here" -I"$here/../three")
{
  sed '/^Row key(/,$d' "$repo/mixing/walks.cpp"
  echo '#include <fstream>'
  echo '#include "fast.inc"'
  sed '/^#include "frame.hpp"/d' "$here/../three/coord.inc"
} >setup.hpp
for part in policy project; do
  if [[ "$mode" == compile || "$mode" == full && "$part" == policy || "$mode" == project && "$part" == project ]]; then
    printf '#include "setup.hpp"\n#include "%s.inc"\n#include "driver.inc"\n' "$part" >"$part.cpp"
    g++ "${flags[@]}" "$part.cpp" -o "$part"
  fi
done
if [[ "$mode" == compile ]]; then exit 0; fi
if [[ -z "${GRAPH:-}" ]]; then
    g++ "${flags[@]}" "$repo/mixing/walks.cpp" -o walks
    ./walks 12 1 >candidate.txt
    GRAPH="$tmp/candidate.txt"
fi
echo "164e0ee541570362348a4d0f55589dc98280e180b2cc1ceaacca8639c9f32246  $GRAPH" | sha256sum -c
if [[ "$mode" == project ]]; then
  ./project "$GRAPH" '1540 0 0 0 1 7' | tee project.log
  cmp <(tail -n +2 project.log) <(tail -n +2 "$here/project.log")
else
  ./policy "$GRAPH" '1540 0 0 0 13 1550 600 500 300 13' | tee result.log
  python3 -B "$here/check.py" result.log result.log
  cp "$here/depth.log" depth.log
  for field in result depth; do
    awk '/^depth /{print $2,$4,$6,$8,$9}' "$field.log" >"$field.dat"
  done
  cmp result.dat depth.dat
fi
