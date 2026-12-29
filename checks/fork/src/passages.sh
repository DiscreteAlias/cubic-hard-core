# Called from fork.sh within the scratch fork directory after a proof directory has been created.
# First argument names the original archive's proof directory.
set -euo pipefail
source src/env.sh
ref=$1
cp "$ref"/stations*.txt proof/
for f in proof/stations*.txt;do
    tag=${f%.txt}
    k=${tag#proof/stations}
    python3 -B src/passage.py request "$k" | work/count >"proof/pathcounts$k.txt"
    cmp "proof/pathcounts$k.txt" "$ref/pathcounts$k.txt"
    python3 -B src/passage.py other "$k" | work/second >"proof/pathsecond$k.txt"
    cmp "proof/pathsecond$k.txt" "$ref/pathsecond$k.txt"
done
python3 -B src/passage.py verify 51 | cmp - "$ref/passage.log"
g++ "${flags[@]}" src/routes.cpp -o work/routes
python3 -B src/vacancy.py grid | work/routes proof/vacgrid.txt
cmp proof/vacgrid.txt "$ref/vacgrid.txt"
python3 -B src/vacancy.py request | work/count >proof/plaincounts92.txt
python3 -B src/vacancy.py other | work/second >proof/plainsecond92.txt
cmp proof/plaincounts92.txt "$ref/plaincounts92.txt"
cmp proof/plainsecond92.txt "$ref/plainsecond92.txt"
python3 -B src/vacancy.py verify | cmp - "$ref/vacancy.log"
python3 -B src/direction.py request | work/count >proof/firstcounts93.txt
python3 -B src/direction.py other | work/second >proof/firstsecond93.txt
cmp proof/firstcounts93.txt "$ref/firstcounts93.txt"
cmp proof/firstsecond93.txt "$ref/firstsecond93.txt"
python3 -B src/direction.py verify | cmp - "$ref/direction.log"
echo 'PASS routes, vacancy example and first-shell restriction' 
