#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
python3 -B src/stuck.py request >work/stuck.in
work/count <work/stuck.in >proof/stuck.txt 2>work/stuck.err
python3 -B src/stuck.py other >work/sother.in
work/second <work/sother.in >proof/stucksecond.txt 2>work/sother.err
python3 -B src/stuck.py verify | tee proof/stuck.log
