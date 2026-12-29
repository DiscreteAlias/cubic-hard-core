#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
if [[ -f SHA256SUMS ]]; then sha256sum -c --quiet SHA256SUMS; fi
python3 -B branches.py check
python3 -B leaf.py | diff - leaf.log
python3 -B fixed.py | diff - fixed.log
python3 -B verify.py | diff - verify.log
echo "PASS all saved count and certificate checks"
if [[ "${1:-}" == recount ]]; then
  t=$(mktemp -d ./fresh-XXXXXX)
  trap 'rm -r -- "$t"' EXIT
  g++ -O3 -std=c++17 count4.cpp -lgmpxx -lgmp -o "$t"/count
  g++ -O3 -std=c++17 second.cpp -lgmpxx -lgmp -o "$t"/second
  python3 -B branches.py ask | "$t"/count > "$t"/bulk
  diff <(sort "$t"/bulk) <(sort bulk.txt)
  python3 -B branches.py ask2 | "$t"/second | cmp - diagonal.txt
  python3 -B leaf.py gate | "$t"/count | cmp - leaf_gate.txt
  python3 -B leaf.py tip | "$t"/second | cmp - leaf_tip.txt
  python3 -B leaf.py blockers | "$t"/count | cmp - blockers.txt
  echo "PASS fresh lattice counts"
fi
