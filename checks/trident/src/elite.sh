#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
python3 -B src/elite.py request >work/elreq.in
python3 -B src/elite.py other >work/elother.in
time work/count <work/elreq.in >proof/elite.txt 2>work/elcount.err
python3 -B src/elite.py calculate >proof/elitevectors.txt
time work/second <work/elother.in >proof/elitesecond.txt 2>work/elsecond.err
python3 -B src/elite.py verify |tee proof/elite.log
