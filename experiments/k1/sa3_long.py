"""K1.sa3: "never" or "not yet"? Extend the low-energy runs of the scan 10x (N=32).
Usage: .venv/bin/python experiments/k1/sa3_long.py alpha   (alpha=1, eps=1e-3, t_max=1e8, dt=0.2)
       .venv/bin/python experiments/k1/sa3_long.py beta    (beta=1, eps=1e-2, t_max=5e7, dt=0.1)
Prints the cumulative xi and the xi of decade-window averages at t = 1e5 ... t_max.
"""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fput as F  # noqa: E402

CASES = {"alpha": (1.0, 0.0, 1e-3, 0.0, 1e8, 0.2), "beta": (0.0, 1.0, 1e-2, 1e-8, 5e7, 0.1)}


def main(model):
    a, b, eps, noise, tmax, dt = CASES[model]
    N = 32
    t0 = time.time()
    t, Ek, w, err, info = F.run_fput_log(N, a, b, energy=eps * N, t_max=tmax, dt=dt, n_per_chunk=400,
                                         noise=noise)
    xi_c = F.xi(F.shares(F.weighted_running_mean(Ek, w)))
    xi_i = F.xi(F.shares(Ek))
    print(f"{model}-FPUT N={N} eps={eps:g} t_max={tmax:.0e} dt={dt}: rel_err={err:.1e} "
          f"min_r={info['min_r']:.3f} escaped={info['escaped']} wall={time.time()-t0:.0f}s")
    for T in (1e5, 1e6, 1e7, 3e7, 5e7, 1e8):
        if T > t[-1] * 1.0001:
            break
        i = np.searchsorted(t, T * 0.9999)
        win = (t > T / 10) & (t <= T * 1.0001)
        Ew = (Ek[win] * w[win, None]).sum(0) / w[win].sum()
        top = np.sort(F.shares(Ew)[0])[::-1][:3]
        print(f"   t={T:.0e}: cum xi={xi_c[i]:.3f}; xi of avg over [T/10,T]={F.xi(F.shares(Ew))[0]:.3f}; "
              f"mean inst xi there={xi_i[win].mean():.3f}; top-3 avg shares {np.round(top, 3)}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "alpha")
