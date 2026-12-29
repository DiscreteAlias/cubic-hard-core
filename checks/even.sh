#!/usr/bin/env bash
# Start in the extracted package.
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
unset PYTHONOPTIMIZE CHECK4 SAVE_BLOCK MIXED_RAM
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ -f SHA256SUMS ]];then sha256sum --quiet -c SHA256SUMS;fi
cmp second/candidate/weights.txt pkg10/ten/candidate/weights.txt
mode=${1:-short}
case "$mode" in
  short|checks|build|recount|full) ;;
  *) echo 'Choose short, checks, build, recount or full' >&2;exit 2 ;;
esac
if [[ $mode == short || $mode == checks ]];then
    python3 -B Lunars-Cubic-Second-Shell-Pairs-Arithmetic.py
    (
      cd second
      python3 -B src/census.py | cmp - proof/census.log
      python3 -B src/reconcile.py 12 | tee >(cat >&2) | cmp - proof/reconcile.log
      python3 -B src/review.py
    )
    if [[ $mode == short ]];then echo 'PASS short';exit 0;fi
fi
if [[ -n ${WORK:-} ]];then
    mkdir "$WORK"
    w=$(cd "$WORK";pwd -P)
else
    w=$(mktemp -d "$base/second.XXXXXXXX")
    trap 'rm -rf -- "$w"' EXIT
fi
cd "$w"
ln -s "$base/pkg10" pkg10
for x in two pair one a11refit a11geo a11hull;do ln -s "$base/$x" "$x";done

mkdir -p second/{work,proof} seven eight nine
cp -r "$base/second/src" second/
cp -r pkg10/ten/src second/prior
cp -r pkg10/ten/candidate second/
cp -r pkg10/pkg9/nine/src nine/
cp -r pkg10/pkg9/pkg8/eight/src eight/
cp -r pkg10/pkg9/pkg8/pkg7/pkg6/six/verify seven/
cd second
ln -s candidate stage
source src/env.sh
ref="$base/second/proof"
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
g++ "${flags[@]}" src/sparse.cpp -o work/sparse
python3 -B src/coefficients.py
cmp work/direct.par "$ref/direct.par"
if [[ $mode == build || $mode == full ]];then

    python3 -B src/lowmem.py
    for unit in masks stream sweep fast;do
        g++ "${flags[@]}" "src/$unit.cpp" -o "work/$unit"
    done
    g++ "${flags[@]}" -DSCREEN=.93 src/fast.cpp -o work/diag
    g++ "${flags[@]}" -DSCREEN=.94 src/fast.cpp -o work/negative
    python3 -B src/coefficients.py
    cmp work/direct.par "$ref/direct.par"
    cp work/direct.par proof/direct.par
    python3 -B src/budget.py | cmp - "$ref/budget.log"
    for k in 0 2 3 4 5 6 7 8 9 10 11 12;do
        work/masks "$k" >"proof/masks$k.log"
        cmp "proof/masks$k.log" "$ref/masks$k.log"
        if [[ $mode == build && -z ${WORK:-} ]];then rm "work/domain$k.masks";fi
    done
    python3 -B src/census.py >proof/census.log
    cmp proof/census.log "$ref/census.log"
    if [[ $mode == build ]];then echo 'PASS build';exit 0;fi
fi
for k in 0 1;do
    python3 -B src/controls.py request "$k" >"work/control$k.in"
    work/second <"work/control$k.in" >"proof/control$k.txt"
    cmp "proof/control$k.txt" "$ref/control$k.txt"
done
python3 -B src/controls.py verify | cmp - "$ref/controls.log"
for k in 0 1;do
    python3 -B src/sample.py "$k" >work/check.in
    work/count <work/check.in >"proof/check$k.txt"
    cmp "proof/check$k.txt" "$ref/check$k.txt"
done
compare_set() {
    LC_ALL=C sort "$1" >work/current
    LC_ALL=C sort "$2" >work/previous
    cmp work/current work/previous
}
if [[ $mode == full ]];then
    for k in 0 2;do
        time work/stream "$k" >"proof/stream$k.log"
        tail -2 "proof/stream$k.log"
    done
    bash src/segments.sh 3 3500000 7700000 11600000 15400000 19445226
    python3 -B src/grids.py 0 2 3 >proof/shared.log
    cmp proof/shared.log "$ref/shared.log"
    for k in 4 5 6 7 8 9 10 11 12;do
        mapfile -t stops < <(awk '/^ready /{print $4}' "$ref"/part"$k"-*.log | sort -n)
        bash src/segments.sh "$k" "${stops[@]}"
        cmp "proof/grid$k.log" "$ref/grid$k.log"
        python3 -B src/spot.py "$k" >"proof/spot$k.log"
        cmp "proof/spot$k.log" "$ref/spot$k.log"
        if [[ $k -eq 4 ]];then
            mkdir -p work/cross/proof
            ln -s .. work/cross/work
            (cd work/cross; SAVE_BLOCK=1 work/fast 4 0 262144 >proof/sweep4.log)
            cp work/cross/proof/sweep4.log proof/cross4.log
            cp work/cross/proof/near4.txt proof/cross4.txt
            compare_set proof/cross4.txt "$ref/cross4.txt"
        fi
        exe=work/sweep
        if [[ $k -ge 6 ]];then exe=work/fast;fi
        if [[ $k == 9 || $k == 10 ]];then exe=work/diag;fi
        if [[ $k == 11 ]];then exe=work/negative;fi
        time "$exe" "$k" >"proof/sweep$k.log"
        compare_set "proof/near$k.txt" "$ref/near$k.txt"
        cmp <(grep -v '^retain ' "proof/sweep$k.log") <(grep -v '^retain ' "$ref/sweep$k.log")
        if [[ -z ${WORK:-} ]];then rm "work/domain$k.masks" "work/domain$k.vals";fi
    done
    python3 -B src/reconcile.py 5 | cmp - "$ref/axial.log"
    python3 -B src/reconcile.py 8 | cmp - "$ref/axial-diagonal.log"
    python3 -B src/reconcile.py 12 | tee proof/reconcile.log
    cmp proof/reconcile.log "$ref/reconcile.log"
else
    cp "$ref/census.log" proof/
    for k in 4 5 6 7 8 9 10 11 12;do
        cp "$ref/sweep$k.log" "$ref/near$k.txt" proof/
    done
fi
for k in 4 5 6 7 8 9 10 11 12;do
    bash src/recount.sh "$k"
    for name in "peaks$k.log" "counts$k.txt" "second$k.txt";do
        if [[ -e "$ref/$name" ]];then cmp "proof/$name" "$ref/$name";else test ! -e "proof/$name";fi
    done
done
python3 -B src/joint.py 12 | cmp - "$ref/joint.log"
bash src/rays.sh 12
for name in rays.log raycounts13.txt raysecond13.txt;do cmp "proof/$name" "$ref/$name";done
bash src/jump.sh 12
for name in jump.log jumpcounts14.txt jumpsecond14.txt;do cmp "proof/$name" "$ref/$name";done
bash src/exchange.sh
for name in exchange.log exchange.txt exchangesecond.txt;do cmp "proof/$name" "$ref/$name";done
bash src/stuck.sh
bash src/both.sh
for name in stuck.log stuck.txt stucksecond.txt both.txt bothcounts.txt bothsecond.txt simultaneous.log;do cmp "proof/$name" "$ref/$name";done
for k in 7 8 9 10 11 12;do
    bash src/marginal.sh "$k"
    if [[ -e "$ref/extra$k.txt" ]];then cmp "proof/extra$k.txt" "$ref/extra$k.txt";fi
    name="marg$k.txt"
    if [[ -e "$ref/$name" ]];then cmp "proof/$name" "$ref/$name";else test ! -e "proof/$name";fi
done
bash src/floor.sh 12
for name in floor.log floorsecond.txt;do cmp "proof/$name" "$ref/$name";done
python3 -B src/pairs.py sources >proof/failures.txt
cmp proof/failures.txt "$ref/failures.txt"
python3 -B src/pairs.py emit >work/options
work/sparse proof/options.txt <work/options >proof/options.log
cmp proof/options.txt "$ref/options.txt"
python3 -B src/pairs.py check | cmp - "$ref/vacancies.log"
python3 -B src/corner.py emit >work/corner.in
work/sparse proof/corner.txt <work/corner.in >proof/cornergrid.log
cmp proof/corner.txt "$ref/corner.txt"
python3 -B src/corner.py prepare
work/count <work/cornerprimary.in >proof/cornercounts19.txt
work/second <work/cornerother.in >proof/cornersecond19.txt
python3 -B src/corner.py verify | tee proof/corner.log
for name in cornercounts19.txt cornersecond19.txt corner.log;do cmp "proof/$name" "$ref/$name";done
echo "PASS $mode"
