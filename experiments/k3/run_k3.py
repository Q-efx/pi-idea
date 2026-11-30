"""Run every K3 script from the project root (single-threaded), ~1.5 min in total.

    .venv/bin/python experiments/k3/run_k3.py

Each script writes its own <name>_out.txt next to it and its figures to figures/k3/.
"""
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = [
    "experiments/k3/sa1/ebk_spectra.py", "experiments/k3/sa1/steep_walls.py", "experiments/k3/sa1/casimir_phase.py",
    "experiments/k3/sa2/spin_interferometer.py", "experiments/k3/sa2/berry_phase.py",
    "experiments/k3/sa2/aharonov_bohm.py", "experiments/k3/sa2/conical_intersection.py",
    "experiments/k3/sa3/gouy.py", "experiments/k3/sa3/ho_period.py", "experiments/k3/sa3/ring_jt.py",
    "experiments/k3/h4_dissociation.py", "experiments/k3/verify_k3.py",
]
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="1")
bad = 0
for s in SCRIPTS:
    t0 = time.time()
    r = subprocess.run([sys.executable, s], cwd=ROOT, env=env, capture_output=True, text=True)
    bad += r.returncode != 0
    print(f"{'ok ' if r.returncode == 0 else 'ERR'}  {time.time()-t0:5.1f}s  {s}")
    if r.returncode:
        print(r.stderr[-2000:])
print("all K3 scripts ran cleanly" if not bad else f"{bad} script(s) failed")
sys.exit(1 if bad else 0)
