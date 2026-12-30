#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d "$PWD/run.XXXXXXXX")
trap 'rm -rf -- "$out"' EXIT
unset PYTHONOPTIMIZE
python3 -B ordinary.py | tee "$out/ordinary.log"
cmp ordinary.log "$out/ordinary.log"
python3 -B -u verify.py | tee "$out/verified.log"
cmp verified.log "$out/verified.log"
bash walk_check.sh
