#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
python3 -B src/exchange.py request >work/exchange.in
work/count <work/exchange.in >proof/exchange.txt 2>work/exchange.err
python3 -B src/exchange.py other >work/xother.in
work/second <work/xother.in >proof/exchangesecond.txt 2>work/xother.err
python3 -B src/exchange.py verify | tee proof/exchange.log
