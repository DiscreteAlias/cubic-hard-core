#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
if [[ -f SHA256SUMS ]];then sha256sum -c --quiet SHA256SUMS;fi
cd fork
python3 -B src/identity.py geom | cmp - proof/ident-geometry.log
python3 -B src/lowpins.py | cmp - proof/lowpins.log
python3 -B src/identity.py verify | cmp - proof/ident.log
echo "PASS identification, pin census and both count records"
if [[ "${1:-}" == recount ]];then
    t=$(mktemp -d ./gate-XXXXXXXX)
    trap 'rm -rf -- "$t"' EXIT
    g++ -std=c++17 -O3 src/count4.cpp -lgmpxx -lgmp -o "$t/direct"
    g++ -std=c++17 -O3 src/second.cpp -lgmpxx -lgmp -o "$t/other"
    python3 -B src/identity.py ask | "$t/direct" | cmp - proof/ident-direct.txt
    python3 -B src/identity.py other | "$t/other" | cmp - proof/ident-observed.txt
    echo "PASS direct gate counts and reconstruction solely from observed branch masses"
fi
