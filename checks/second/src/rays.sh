#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
end=${1:-12}
python3 -B src/rays.py request "$end" >work/ray.in
python3 -B src/rays.py other "$end" >work/rayother.in
work/count <work/ray.in >proof/raycounts13.txt 2>work/ray.err
work/second <work/rayother.in >proof/raysecond13.txt 2>work/rayother.err
python3 -B src/rays.py verify "$end" | tee proof/rays.log
