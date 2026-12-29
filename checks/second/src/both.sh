#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
if [[ ! -s proof/both.txt ]];then
    python3 -B src/both.py moments >work/both.in
    work/sparse proof/both.txt <work/both.in >proof/both.log
fi
python3 -B src/both.py request >work/addtwo.in
python3 -B src/both.py other >work/twoother.in
work/count <work/addtwo.in >proof/bothcounts.txt 2>work/addtwo.err
work/second <work/twoother.in >proof/bothsecond.txt 2>work/twoother.err
python3 -B src/both.py verify |tee proof/simultaneous.log
