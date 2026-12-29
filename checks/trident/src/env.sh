export PYTHONDONTWRITEBYTECODE=1 OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-6}
unset PYTHONOPTIMIZE
flags=(-std=c++20 -O3 -march=native -fno-fast-math -ffp-contract=off -fopenmp)
