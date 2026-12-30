#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=${1:-.}
python3 -I -B "$here/local.py" "$root/consistency/feasibility/drift.txt"
build=$(mktemp -d "$here/.build.XXXXXXXX")
trap 'rm -rf -- "$build"' EXIT
export TMPDIR=$build
g++ -std=c++17 -O3 -Wall -Wextra "$here/walk.cpp" -o "$build/walk"
"$build/walk"
