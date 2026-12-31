#!/usr/bin/env bash
set -euo pipefail
test "$#" = 3
here=$(cd "$(dirname "$0")" && pwd)
turns=$here/..
work=$(mktemp -d "$here/run.XXXXXXXX")
export TMPDIR=$work
trap 'rm -rf -- "$work"' EXIT
check(){
    echo "$1  $2" | sha256sum --quiet -c -
}
check 61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6 "$1"
check acbca93f75a9c515791508f67ad6404425672b86b21362f632e630b8d6c331d8 "$2"
check e1f6c184eedce967ca635bb4d4fef44c72b4b2af9b2e3c165a27f4153039547b "$3"
python3 -IB "$turns/audit/grid.py" > "$work/grid"
check 221fec68842447db34b1d191d3163409725744c1857de8b7c0c2f939451c468a "$work/grid"
g++ -std=c++17 -O2 -Wall -Wextra -iquote "$turns/audit" "$here/transfer.cpp" -o "$work/transfer"
{
    "$work/transfer" "$1" "$2" "$3" "$work/grid"
    python3 -IB "$here/rates.py"
} | tee "$work/log"
diff -u "$here/verified.log" "$work/log"
