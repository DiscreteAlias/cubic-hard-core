#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
end=${1:-12}
python3 -B src/jump.py request "$end" >work/jump.in
python3 -B src/jump.py other "$end" >work/jumpother.in
work/count <work/jump.in >proof/jumpcounts14.txt 2>work/jump.err
work/second <work/jumpother.in >proof/jumpsecond14.txt 2>work/jumpother.err
python3 -B src/jump.py verify "$end" | tee proof/jump.log
