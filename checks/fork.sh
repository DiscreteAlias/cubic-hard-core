#!/usr/bin/env bash
# Start in the extracted directory. Use a fresh work tree for every replay.
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
unset PYTHONOPTIMIZE CHECK4 SAVE_BLOCK MIXED_RAM
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_ALL=C
if [[ -f SHA256SUMS ]];then sha256sum --quiet -c SHA256SUMS;fi
mode=${1:-short}
last=${2:-51}
case "$mode" in short|build|slice|paths|routes|recount|full) ;; *) exit 2;;esac
case "$last" in 22|35|51) ;; *) exit 2;;esac
cmp fork/candidate/weights.txt pkg10/ten/candidate/weights.txt
if [[ "$mode" == paths || "$mode" == routes ]];then last=51;fi
if [[ "$mode" == short ]];then
    cd fork
    python3 -Bu src/review.py "$last"
    exit 0
fi
if [[ -n ${WORK:-} ]];then
    mkdir "$WORK"
    w=$(cd "$WORK";pwd -P)
else
    w=$(mktemp -d "$base/rerun.XXXXXXXX")
    trap 'rm -rf -- "$w"' EXIT
fi
ref=$base/fork/proof
cd "$w"
for dir in pkg10 trident pair second a11refit a11hull a11geo;do ln -s "$base/$dir" "$dir";done
mkdir -p fork/{work,proof} seven eight nine
cp -r "$base/fork/src" fork/
cp -r pkg10/ten/src fork/prior
cp -r pkg10/ten/candidate fork/
cp -r pkg10/pkg9/nine/src nine/
cp -r pkg10/pkg9/pkg8/eight/src eight/
cp -r pkg10/pkg9/pkg8/pkg7/pkg6/six/verify seven/
cd fork
ln -s candidate stage
source src/env.sh
if [[ "$mode" != build ]];then
    for unit in ../a11refit/count src/second src/cap; do
        g++ -O3 -std=c++17 "$unit.cpp" -lgmpxx -lgmp -o "work/$(basename "$unit")"
    done
    if [[ "$last" == 51 && "$mode" != slice ]];then
        cp "$ref"/{pair,second}[0-9].txt "$ref"/second1[012].txt "$ref/prune.log" proof/
        if [[ "$mode" == routes ]];then
            cp "$ref/direct.par" work/
            cp "$ref"/{sweep*.log,cut*.txt,near*.txt,boundcounts*.txt,boundsecond*.txt} proof/
            bash src/passages.sh "$ref"
            exit 0
        fi
        if [[ "$mode" != full ]];then
            cp "$ref/near31.txt" "$ref/sweep31.log" "$ref/cut31.txt" proof/
        fi
        for t in escape chains finish;do
            python3 -B "src/$t.py" request | work/count >"proof/$t.txt"
            cmp "proof/$t.txt" "$ref/$t.txt"
            if [[ "$mode" != full ]];then python3 -B "src/$t.py" verify | cmp - "$ref/$t.log";fi
        done
        cp "$ref/direct.par" work/direct.par
        g++ "${flags[@]}" src/outer3.cpp -o work/outer3
        python3 -B src/outer3.py grid | work/outer3
        cmp work/outer3.txt "$ref/outer3.txt"
        cp work/outer3.txt proof/
        python3 -B src/outer3.py ask1 | work/count >proof/outer3-count.txt
        python3 -B src/outer3.py other | work/second >proof/outer3-other.txt
        python3 -B src/outer3.py verify | cmp - "$ref/outer3.log"
        if [[ "$mode" == paths ]];then echo 'PASS paths';exit 0;fi
    fi
    bash src/next.sh {0..6}
    cmp proof/next7.log "$ref/next7.log"
    python3 -B src/cap.py request | work/cap >proof/cap.txt
    cmp proof/cap.txt "$ref/cap.txt"
    python3 -B src/cap.py verify | cmp - "$ref/cap.log"
    python3 -B src/breaks.py request | work/second >proof/breaks.txt
    cmp proof/breaks.txt "$ref/breaks.txt"
    python3 -B src/breaks.py verify | cmp - "$ref/breaks.log"
    echo "PASS higher-layer slice"
    if [[ "$mode" == slice ]];then exit 0;fi
    for k in 0 1;do
        python3 -B src/controls.py request "$k" | work/second >"proof/control$k.txt"
        cmp "proof/control$k.txt" "$ref/control$k.txt"
    done
    python3 -B src/controls.py verify | cmp - "$ref/controls.log"
fi
python3 -B src/genheader.py
for unit in detach prior isolated;do
    g++ "${flags[@]}" -I../a11geo "src/$unit.cpp" -o "work/$unit"
    "work/$unit" >"proof/$unit.log"
    cmp "proof/$unit.log" "$ref/$unit.log"
done
for unit in geometry domains census prune;do
    python3 -B "src/$unit.py" >"proof/$unit.log"
    cmp "proof/$unit.log" "$ref/$unit.log"
done
echo 'PASS geometry, old coverage and destination data'
python3 -B src/coefficients.py
cmp work/direct.par "$ref/direct.par"
cp work/direct.par proof/direct.par
python3 -B src/budget.py | cmp - "$ref/budget.log"
python3 -B src/global_bound.py | cmp - "$ref/global.log"
if [[ "$mode" != recount ]];then
    for unit in masks stream;do
        g++ "${flags[@]}" "src/$unit.cpp" -o "work/$unit"
    done
    g++ "${flags[@]}" -DSCREEN=.952 src/paired.cpp -o work/paired
    for k in 0 1 {4..18} {20..51};do
        work/masks "$k" >"proof/masks$k.log"
        cmp "proof/masks$k.log" "$ref/masks$k.log"
    done
    if [[ "$mode" == build ]];then echo 'PASS build';exit 0;fi
fi
mapfile -t ids < <(seq 20 "$last")
if [[ "$mode" == full ]];then
    tables=$(PYTHONPATH=src python3 -B -c 'from domains import need;import sys;print(*sorted(set().union(*(need(int(k)) for k in sys.argv[1:]))))' "${ids[@]}")
    python3 -Bu src/runtables.py $tables
    for k in $tables;do cmp "proof/grid$k.log" "$ref/grid$k.log";done
    python3 -Bu src/drive.py 22 20 21 "${ids[@]:3}"
    for k in "${ids[@]}";do
        cmp <(grep -v '^retain ' "proof/sweep$k.log") <(grep -v '^retain ' "$ref/sweep$k.log")
        cmp <(sort "proof/near$k.txt") <(sort "$ref/near$k.txt")
    done
else
    for k in "${ids[@]}";do
        cp "$ref/near$k.txt" "$ref/sweep$k.log" "$ref/cut$k.txt" proof/
    done
fi
for k in "${ids[@]}";do
    bash src/recount.sh "$k"
    bash src/threshold.sh "$k"
    for t in peaks threshold;do cmp "proof/$t$k.log" "$ref/$t$k.log";done
    if [[ "$mode" == full ]];then
        python3 -B src/spot.py "$k" >"proof/spot$k.log"
        cmp "proof/spot$k.log" "$ref/spot$k.log"
    fi
done
if [[ "$last" == 51 ]];then bash src/passages.sh "$ref";fi
if [[ "$mode" == full ]];then
    if [[ "$last" == 51 ]];then
        python3 -B src/escape.py verify | cmp - "$ref/escape.log"
        python3 -B src/chains.py verify | cmp - "$ref/chains.log"
        python3 -B src/finish.py verify | cmp - "$ref/finish.log"
        python3 -B src/pullback.py 51 | cmp - "$ref/pullback.log"
        python3 -B src/bridge.py 51 | cmp - "$ref/bridge.log"
    fi
    bash src/aggregate.sh "$last"
    for t in reconcile levels joint overall rule;do cmp "proof/$t$last.log" "$ref/$t$last.log";done
fi
echo "PASS $mode through $last"

