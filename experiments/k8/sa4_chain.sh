#!/usr/bin/env bash
# K8.sa4 driver: run each named campaign (experiments/k8/sa4_runs.py list) to completion in chunks of
# <= 240 s per Python process (each process < 5 min wall, < 0.2 GB; state checkpointed in
# experiments/k8/sa4_ckpt/).
# Usage (from anywhere): experiments/k8/sa4_chain.sh <name> [<name> ...]
# CPU gate (K8 brief, sa4 section "CPU budget"): set SA4_SECOND=1 for a second concurrent chain. Before
# every chunk it then waits until (a) the scratchpad shows no active K7 (no "### [K7]" entries, or a K7
# FINISH entry) and (b) the 1-min load minus the number of K8.sa4 heavy processes already running is
# below 1.5 (i.e. the rest of the machine uses < 1.5 cores), and at most one K8.sa4 heavy process is
# already running (never more than 2 at a time).
cd "$(dirname "$0")/../.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
SP=research/SCRATCHPAD.md
gate() {
  [ -z "$SA4_SECOND" ] && return
  while true; do
    k7=$(grep -c '^### \[K7\]' "$SP")
    k7f=$(grep -c '^### \[K7\].*FINISH' "$SP")
    mine=$(pgrep -fc 'experiments/k8/sa4_(runs|krylov|qb)' || true)
    if [ "$k7" -eq 0 ] || [ "$k7f" -gt 0 ]; then
      if [ "$mine" -lt 2 ] && awk -v m="$mine" '{exit !($1 - m < 1.5)}' /proc/loadavg; then return; fi
    fi
    sleep 30
  done
}
for n in "$@"; do
  while true; do
    gate
    .venv/bin/python experiments/k8/sa4_runs.py run "$n" 240
    rc=$?
    [ $rc -eq 0 ] && break
    if [ $rc -ne 3 ]; then echo "[$n] error rc=$rc"; break; fi
  done
done
