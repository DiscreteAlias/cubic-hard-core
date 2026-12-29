#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
python3 -B src/necessity.py request >work/necin
python3 -B src/necessity.py other >work/necother
work/count <work/necin >proof/necessary.txt 2>work/nec.err
work/second <work/necother >proof/necessarysecond.txt 2>work/necother.err
python3 -B src/necessity.py verify | tee proof/necessity.log
