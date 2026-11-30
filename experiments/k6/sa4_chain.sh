#!/usr/bin/env bash
# K6.sa4 driver (chain): run each named campaign to completion in chunks of <= 240 s per Python process
# (each process stays < 5 min wall; state is checkpointed in experiments/k6/sa4_ckpt/).
# Usage (from anywhere): experiments/k6/sa4_chain.sh <name> [<name> ...]
# Optional: SA4_GATE=2.5 -> before each campaign wait until the 1-min load average is below 2.5
#           (used for a second concurrent chain, per the CPU-sharing rule).
# Names: .venv/bin/python experiments/k6/sa4_runs.py list
cd "$(dirname "$0")/../.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
gate() {
  [ -z "$SA4_GATE" ] && return
  while awk -v g="$SA4_GATE" '{exit !($1 >= g)}' /proc/loadavg; do sleep 30; done
}
for n in "$@"; do
  gate
  while true; do
    .venv/bin/python experiments/k6/sa4_runs.py run "$n" 240
    rc=$?
    [ $rc -eq 0 ] && break
    if [ $rc -ne 3 ]; then echo "[$n] error rc=$rc"; break; fi
  done
done
