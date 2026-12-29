#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
if [[ -f SHA256SUMS ]];then sha256sum -c --quiet SHA256SUMS;fi
cmp fields.txt ../separation/fields.txt
python3 -B verify.py | diff - verify.log
if [[ "${1:-}" == recount ]];then
  t=$(mktemp -d ./rerun-XXXXXXXX)
  trap 'rm -r -- "$t"' EXIT
  g++ -O3 -std=c++17 ../separation/count4.cpp -lgmpxx -lgmp -o "$t/count"
  g++ -O3 -std=c++17 diagonal.cpp -lgmpxx -lgmp -o "$t/other"
  python3 -B jobs.py full | "$t/count" | cmp - counts.txt
  python3 -B jobs.py independent | "$t/other" | cmp - diag.txt
  echo 'PASS both freshly regenerated 51-field transfers'
fi
echo 'PASS all 51-field identities and bounds'
