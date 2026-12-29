#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
k=$1
shift
lo=0
for hi in "$@";do
   test "$lo" -lt "$hi"
   dst="proof/part$k-$lo-$hi.log"
   if [[ -f "$dst" ]] && grep -q "^ready $k $lo $hi " "$dst" && [[ -f work/domain$k.vals ]];then
       echo "already evaluated $k $lo $hi"
   else
       date -u
       time work/stream "$k" "$lo" "$hi" > "$dst" 2>"work/part$k-$lo-$hi.err"
       tail -2 "$dst"
   fi
   lo=$hi
done
test "$lo" -eq "$(head -1 proof/masks$k.log | awk '{print $NF}')"
python3 -B src/grids.py "$k" >"proof/grid$k.log"
date -u
