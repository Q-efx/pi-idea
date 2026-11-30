"""K1 lead: dt-halving check of sa3's slowest claim (alpha-FPUT, N=32, eps=1e-3, t to 1e8).

sa3_long.py used dt=0.2 (Yoshida-4, rel. energy error 5.6e-4). At such weak nonlinearity the
integrator's modified Hamiltonian could in principle change slow equalisation, so the run is repeated
at dt=0.1 and dt=0.2 here with the same initial condition and the cumulative xi is compared.

Run from the project root (dt=0.2: 45 s, dt=0.1: 90 s, dt=0.05: ~3 min, single-threaded):
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k1/k1_check_long.py            # dt = 0.2 and 0.1
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k1/k1_check_long.py 0.05       # any list of dt
"""
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fput as F  # noqa: E402


def main():
    N, eps, tmax = 32, 1e-3, 1e8
    dts = [float(x) for x in sys.argv[1:]] or [0.2, 0.1]
    for dt in dts:
        t0 = time.time()
        t, Ek, w, err, info = F.run_fput_log(N, 1.0, 0.0, energy=eps * N, t_max=tmax, dt=dt, n_per_chunk=400)
        xi_c = F.xi(F.shares(F.weighted_running_mean(Ek, w)))
        row = []
        for T in (1e6, 1e7, 3e7, 5e7, 1e8):
            row.append(f"{T:.0e}:{xi_c[np.searchsorted(t, T * 0.9999)]:.3f}")
        print(f"alpha-FPUT N={N} eps={eps:g} dt={dt}: rel_err={err:.1e} escaped={info['escaped']} "
              f"cum xi at t = {'  '.join(row)}   ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
