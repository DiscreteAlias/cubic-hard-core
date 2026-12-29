#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
for j in "$@";do
    for c in first other;do
        if [[ "$c" == first ]];then
            prog=count; res=next
        else
            prog=second; res=nother
        fi
        python3 -B src/next.py "$c" "$j" >"work/n-$c$j.in"
        for t in {1..5};do
            PYTHONPATH=src python3 -B -c 'from runtables import wait;wait(2750)'
            if "work/$prog" <"work/n-$c$j.in" >"proof/$res$j.txt" 2>"work/n$c$j.err";then break;fi
            sleep 15
        done
    done
    python3 -B src/next.py verify "$((j+1))" >"proof/next$((j+1)).log"
    tail -1 "proof/next$((j+1)).log"
done
