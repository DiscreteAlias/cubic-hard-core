#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$1" && pwd)
tmp=$(mktemp -d "$here/build.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
mode=${MODE:-all}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-5} TMPDIR="$tmp"
unset PYTHONOPTIMIZE
case "$mode" in quick|all|trees|regions|strong|adaptive|finite|control|compile) ;; *) exit 2;; esac
cd "$here"
sha256sum --check --quiet SHA256SUMS
input(){
    echo "$2  $1" | sha256sum -c
}
input "$repo/mixing/walks.cpp" f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc
input "$repo/radii/six/transfer.hpp" 429af7cdbf0ef9a2611431a62a109dad033d3cdfbd21d8e8a63e7ed771b6d191
if [[ $mode == quick || $mode == all ]]; then
    python3 -B routes.py strong.log adaptive.log
    python3 -B totals.py strong.log adaptive.log finite.log
    python3 -B test_cases.py
fi
cd "$tmp"
flags=(-O3 -std=c++17 -ffp-contract=off -fopenmp -I"$here" -I"$repo/radii/six")
if [[ $mode == regions || $mode == all || $mode == compile ]]; then
    for f in emit3 counts5 partial holes fit free robust outer; do
        g++ "${flags[@]}" "$here/$f.cpp" -lgmpxx -lgmp -o "$f"
    done
    if [[ $mode != compile ]]; then
        ./emit3
        cut -d' ' -f1-3 local3.tsv >current
        cut -d' ' -f1-3 "$here/local3.tsv" >expected
        cmp current expected
        ./counts5 local3.tsv 5 | sort -n >counts5.tsv
        sort -n "$here/counts5.tsv" >expected
        cmp counts5.tsv expected
        ./partial 20 | sort -k2,2n >partial20.tsv
        ./holes 8 1074272193 | sort -k2,2n >holes8.tsv
        cmp partial20.tsv "$here/partial20.tsv"
        cmp holes8.tsv "$here/holes8.tsv"
        ./fit local3.tsv counts5.tsv 0 150
        ./free local3.tsv -2000000 2150000
        ./robust local3.tsv -4 7
        ./outer local3.tsv -1 2
        for table in weights0 weights150 free-2000000 free2150000 robust-4 robust7 outer-1 outer2; do
            cmp "$table.tsv" "$here/$table.tsv"
        done
        python3 -B "$here/test_cases.py"
    fi
fi
if [[ $mode == regions || $mode == quick ]]; then exit 0;fi
if [[ $mode != compile ]]; then
    if [[ -z "${GRAPH:-}" ]]; then
        g++ "${flags[@]}" "$repo/mixing/walks.cpp" -o walks
        ./walks 12 1 >candidate.txt
        GRAPH="$tmp/candidate.txt"
    fi
    input "$GRAPH" 164e0ee541570362348a4d0f55589dc98280e180b2cc1ceaacca8639c9f32246
fi
for kind in strong adaptive finite; do
    if [[ $mode == "$kind" || $mode == trees || $mode == all || $mode == compile || ( $mode == control && $kind == adaptive ) ]]; then
        python3 -B "$here/compile.py" "$repo/mixing/walks.cpp" "$kind"
        g++ "${flags[@]}" "$kind.cpp" -o "$kind"
    fi
done
if [[ $mode == compile ]]; then exit 0; fi
if [[ $mode == control || $mode == all || $mode == trees ]]; then
    ./adaptive "$GRAPH" '1275 0 0 0 0' | tee control.log
    grep -q 'LOCAL CONTRACTION VERIFIED mode 1275' control.log
fi
if [[ $mode == strong || $mode == all || $mode == trees ]]; then
    ./strong "$GRAPH" '1540 0 0 0 0' | tee strong.log
    python3 -B "$here/totals.py" strong.log "$here/adaptive.log" "$here/finite.log"
fi
if [[ $mode == adaptive || $mode == all || $mode == trees ]]; then
    ./adaptive "$GRAPH" '1550 600 500 300 0' | tee adaptive.log
    python3 -B "$here/totals.py" "$here/strong.log" adaptive.log "$here/finite.log"
fi
if [[ $mode == finite || $mode == all || $mode == trees ]]; then
    ./finite "$GRAPH" '1540 0 0 0 0' | tee finite.log
    python3 -B "$here/totals.py" "$here/strong.log" "$here/adaptive.log" finite.log
fi
if [[ $mode == all || $mode == trees ]]; then
    python3 -B "$here/routes.py" strong.log adaptive.log
    python3 -B "$here/totals.py" strong.log adaptive.log finite.log
fi
