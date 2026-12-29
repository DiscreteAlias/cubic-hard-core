#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
for k in "$@";do
  date -u
  python3 -B src/peaks.py request "$k" > "work/ask$k.in"
  python3 -B src/peaks.py other "$k" > "work/other$k.in"
  wc -l "work/ask$k.in" "work/other$k.in"
  if [[ -s work/ask$k.in ]];then
    time work/count < "work/ask$k.in" > "proof/counts$k.txt" 2> "work/count$k.err"
    time work/second < "work/other$k.in" > "proof/second$k.txt" 2> "work/second$k.err"
  fi
  python3 -B src/peaks.py verify "$k" | tee "proof/peaks$k.log"
  date -u
done
