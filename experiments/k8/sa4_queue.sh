#!/usr/bin/env bash
# K8.sa4 work queue (two copies share one item file; items can be appended while they run).
# Usage: experiments/k8/sa4_queue.sh <items-file>     (SA4_PRIMARY=1 for the guaranteed slot)
# Item lines, taken in file order, each claimed once (mkdir lock in experiments/k8/sa4_ckpt/locks/):
#   <campaign>      a campaign of experiments/k8/sa4_runs.py, run to completion in <= 240 s chunks
#   qb:<N>          q-breather Floquet scan for one N   (experiments/k8/sa4_qb.py scan <N>, < 5 min)
#   krylov:<args>   quantum-chain run                   (experiments/k8/sa4_krylov.py <args>, < 5 min)
#   d4:<case>       D4 entry-split scan                 (experiments/k8/sa4_d4_return.py split <case>, < 5 min)
# CPU gate (K8 brief, sa4 "CPU budget"), checked under a file lock before every process: at most 2 K8.sa4
# heavy processes (counted by marker files in sa4_ckpt/running/, so two queues cannot race). The second slot
# (no SA4_PRIMARY) additionally waits until no K7 is active in the scratchpad (no "### [K7]" entries, or a K7
# FINISH entry) and the 1-min load minus the number of running K8.sa4 processes is below 1.5.
cd "$(dirname "$0")/../.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
ITEMS=${1:?items file}
SP=research/SCRATCHPAD.md
PY=.venv/bin/python
D=experiments/k8/sa4_ckpt
mkdir -p "$D/locks" "$D/running"
ME="q$$"
ok_to_start() {
  local n
  n=$(ls "$D/running" | wc -l)
  [ "$n" -ge 2 ] && return 1
  [ -n "$SA4_PRIMARY" ] && return 0
  local k7 k7f
  k7=$(grep -c '^### \[K7\]' "$SP")
  k7f=$(grep -c '^### \[K7\].*FINISH' "$SP")
  if [ "$k7" -gt 0 ] && [ "$k7f" -eq 0 ]; then return 1; fi
  awk -v m="$n" '{exit !($1 - m < 1.5)}' /proc/loadavg
}
acquire() {   # wait for a slot; mark it as ours (under the lock)
  while true; do
    if ( flock -x 9; ok_to_start && touch "$D/running/$ME" ) 9>"$D/gate.lock"; then return; fi
    sleep 15
  done
}
release() { rm -f "$D/running/$ME"; }
trap release EXIT
next_item() {
  local line key
  while IFS= read -r line; do
    [ -z "$line" ] && continue
    key=$(echo "$line" | tr ' :/' '___')
    if mkdir "$D/locks/$key" 2>/dev/null; then echo "$line"; return 0; fi
  done < "$ITEMS"
  return 1
}
while true; do
  acquire
  item=$( ( flock -x 8; next_item ) 8>"$D/claim.lock" ) || { release; break; }
  echo "[$(date +%H:%M:%S)] start $item ($([ -n "$SA4_PRIMARY" ] && echo primary || echo second))"
  case "$item" in
    qb:*)     $PY experiments/k8/sa4_qb.py scan "${item#qb:}" ;;
    krylov:*) $PY experiments/k8/sa4_krylov.py ${item#krylov:} ;;
    d4:*)     $PY experiments/k8/sa4_d4_return.py split "${item#d4:}" ;;
    *)
      while true; do
        $PY experiments/k8/sa4_runs.py run "$item" 240
        rc=$?
        [ $rc -eq 0 ] && break
        if [ $rc -ne 3 ]; then echo "[$item] error rc=$rc"; break; fi
        release; acquire
      done ;;
  esac
  release
done
echo "[$(date +%H:%M:%S)] queue empty"
