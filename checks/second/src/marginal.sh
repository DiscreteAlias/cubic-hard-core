#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
for k in "$@";do
    if [[ $k == 10 || ( $k == 12 && $(PYTHONPATH=src python3 -B -c 'import floor;print(int(floor.reduced(12)))') == 1 ) ]];then
        if [[ ! -s proof/extra$k.txt ]];then
            python3 -B src/sparse.py emit "$k" >"work/list$k"
            work/sparse "proof/extra$k.txt" <"work/list$k" >"proof/submit$k.log"
        fi
        python3 -B src/sparse.py review "$k"
    fi
    python3 -B src/floor.py request "$k" >"work/marg$k.in"
    if [[ -s work/marg$k.in ]];then
        work/count <"work/marg$k.in" >"proof/marg$k.txt" 2>"work/marg$k.err"
    fi
    python3 -B src/floor.py domain "$k"
done
