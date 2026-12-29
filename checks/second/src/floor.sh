#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
end=${1:-12}
python3 -B src/floor.py other "$end" >work/floor.in
work/second <work/floor.in >proof/floorsecond.txt 2>work/floor.err
python3 -B src/floor.py verify "$end" | tee proof/floor.log
