#!/usr/bin/env bash
# Start in the extracted package.
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
unset PYTHONOPTIMIZE CHECK4 SAVE_BLOCK MIXED_RAM
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ -f SHA256SUMS ]];then sha256sum --quiet -c SHA256SUMS;fi
cmp trident/candidate/weights.txt pkg10/ten/candidate/weights.txt
mode=${1:-short}
case "$mode" in
  short|checks|build|recount|full) ;;
  *) echo 'Choose short, checks, build, recount or full' >&2;exit 2 ;;
esac
if [[ $mode == short || $mode == checks ]];then
    python3 -B Lunars-Cubic-Mixed-Triples-Arithmetic.py
    (
      cd trident
      python3 -B src/review.py
    )
    if [[ $mode == short ]];then echo 'PASS short';exit 0;fi
fi
if [[ -n ${WORK:-} ]];then
    mkdir "$WORK"
    w=$(cd "$WORK";pwd -P)
else
    w=$(mktemp -d "$base/trident.XXXXXXXX")
    trap 'rm -rf -- "$w"' EXIT
fi
cd "$w"
ln -s "$base/pkg10" pkg10
for x in two pair one second three a11refit a11geo a11hull;do ln -s "$base/$x" "$x";done

mkdir -p trident/{work,proof} seven eight nine
cp -r "$base/trident/src" trident/
cp -r pkg10/ten/src trident/prior
cp -r pkg10/ten/candidate trident/
cp -r pkg10/pkg9/nine/src nine/
cp -r pkg10/pkg9/pkg8/eight/src eight/
cp -r pkg10/pkg9/pkg8/pkg7/pkg6/six/verify seven/
cd trident
ln -s candidate stage
source src/env.sh
ref="$base/trident/proof"
python3 -B src/geometry.py
for unit in detach prior;do
    g++ "${flags[@]}" -I../a11geo "src/$unit.cpp" -o "work/$unit"
    "work/$unit" >"proof/$unit.log"
    cmp "proof/$unit.log" "$ref/$unit.log"
done
echo 'PASS prior overlap and separation'
if [[ $mode == checks ]];then echo 'PASS checks';exit 0;fi
g++ -O3 -std=c++17 ../a11refit/count.cpp -lgmpxx -lgmp -o work/count
g++ -O3 -std=c++17 src/second.cpp -lgmpxx -lgmp -o work/second
python3 -B src/coefficients.py
cmp work/direct.par "$ref/direct.par"
cp work/direct.par proof/direct.par
python3 -B src/budget.py | cmp - "$ref/budget.log"
if [[ $mode == build || $mode == full ]];then
    for unit in masks stream paired;do
        g++ "${flags[@]}" "src/$unit.cpp" -o "work/$unit"
    done
    g++ "${flags[@]}" -DSCREEN=.93 src/paired.cpp -o work/low
    g++ "${flags[@]}" -DSCREEN=.94 src/paired.cpp -o work/last
    for k in {0..21};do
        work/masks "$k" >"proof/masks$k.log"
        cmp "proof/masks$k.log" "$ref/masks$k.log"
    done
    python3 -B src/census.py >proof/census.log
    cmp proof/census.log "$ref/census.log"
    if [[ $mode == build ]];then echo 'PASS build';exit 0;fi
fi
for k in 0 1;do
    python3 -B src/controls.py request "$k" >"work/control$k.in"
    work/second <"work/control$k.in" >"proof/control$k.txt"
    cmp "proof/control$k.txt" "$ref/control$k.txt"
    python3 -B src/sample.py "$k" >work/check.in
    work/count <work/check.in >"proof/check$k.txt"
    cmp "proof/check$k.txt" "$ref/check$k.txt"
done
if [[ $mode == full ]];then
    cp "$ref"/prefix{0,5}.log proof/
    python3 -Bu src/run.py both {10..21}
    cmp proof/original20.log "$ref/original20.log"
    for k in {0..9} {16..21};do cmp "proof/grid$k.log" "$ref/grid$k.log";done
    for k in {10..21};do
        cmp "proof/spot$k.log" "$ref/spot$k.log"
        cmp <(LC_ALL=C sort "proof/near$k.txt") <(LC_ALL=C sort "$ref/near$k.txt")
        cmp <(grep -v '^retain ' "proof/sweep$k.log") <(grep -v '^retain ' "$ref/sweep$k.log")
    done
    python3 -B src/reconcile.py >proof/reconcile21.log
    cmp proof/reconcile21.log "$ref/reconcile21.log"
else
    for k in {10..21};do cp "$ref/sweep$k.log" "$ref/near$k.txt" proof/;done
fi
bash src/recount.sh {10..21}
bash src/threshold.sh {10..21}
for k in {10..21};do
    for name in counts$k.txt second$k.txt peaks$k.log threshold$k.log boundcounts$k.txt boundsecond$k.txt;do
        if [[ -e "$ref/$name" ]];then cmp "proof/$name" "$ref/$name";else test ! -e "proof/$name";fi
    done
done
python3 -B src/joint.py 21 | cmp - "$ref/joint.log"
python3 -B src/threshold.py collect 21 | cmp - "$ref/aggregate.log"
bash src/elite.sh
bash src/necessity.sh
for name in necessary.txt necessarysecond.txt necessity.log;do cmp "proof/$name" "$ref/$name";done
for name in elite.txt elitevectors.txt elitesecond.txt elite.log;do cmp "proof/$name" "$ref/$name";done
python3 -B src/sharp.py request >work/pre22.in
python3 -B src/sharp.py other >work/alt22.in
work/count <work/pre22.in >proof/sharpcounts22.txt
work/second <work/alt22.in >proof/sharpsecond22.txt
for name in sharpcounts22.txt sharpsecond22.txt;do cmp "proof/$name" "$ref/$name";done
python3 -B src/sharp.py verify 21 | cmp - "$ref/sharp.log"
python3 -B src/rule.py 21 | cmp - "$ref/rule.log"
echo "PASS $mode"
