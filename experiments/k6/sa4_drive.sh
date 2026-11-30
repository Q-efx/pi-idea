#!/usr/bin/env bash
# K6.sa4 driver: run each named campaign to completion in chunks of <= 240 s per Python process
# (each process stays < 5 min wall; state is checkpointed in experiments/k6/sa4_ckpt/).
# Usage (from anywhere): experiments/k6/sa4_drive.sh <name> [<name> ...]
# Names: .venv/bin/python experiments/k6/sa4_runs.py list
cd "$(dirname "$0")/../.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
for n in "$@"; do
  while true; do
    .venv/bin/python experiments/k6/sa4_runs.py run "$n" 240
    rc=$?
    [ $rc -eq 0 ] && break
    if [ $rc -ne 3 ]; then echo "[$n] error rc=$rc"; break; fi
  done
done
