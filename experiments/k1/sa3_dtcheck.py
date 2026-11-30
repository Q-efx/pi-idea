"""K1.sa3: dt-halving check of the equalisation scan (N=32). Prints xi_late, instantaneous xi, t_eq,
energy error for dt and dt/2. Chaotic runs decorrelate, so t_eq may differ by an O(1) factor;
the check is that the conclusions (equalised or not, xi levels) do not change.
Usage: .venv/bin/python experiments/k1/sa3_dtcheck.py
"""
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fput as F  # noqa: E402
from sa3_equip_scan import analyse  # noqa: E402

CASES = [  # (label, alpha, beta, eps, noise, t_max, dt)
    ("alpha", 1.0, 0.0, 1e-3, 0.0, 1e7, 0.2),
    ("alpha", 1.0, 0.0, 5e-3, 0.0, 1e7, 0.1),
    ("beta", 0.0, 1.0, 3e-2, 1e-8, 1e7, 0.1),
    ("beta", 0.0, 1.0, 1.0, 1e-8, 1e6, 0.05),
]


def main():
    N = 32
    print(" model  eps      dt     rel_err   xi_late  xi_inst_late   t_eq       t_eq_ins   wall")
    for lab, a, b, eps, noise, tmax, dt in CASES:
        for d in (dt, dt / 2):
            t0 = time.time()
            t, Ek, w, err, info = F.run_fput_log(N, a, b, energy=eps * N, t_max=tmax, dt=d,
                                                 n_per_chunk=400, noise=noise)
            r = analyse(t, Ek, w, N)
            print(f" {lab:5s} {eps:7.1e} {d:6.3f}  {err:9.1e}   {r['xi_late']:.3f}     {r['xi_i_late']:.3f}"
                  f"      {r['t_eq']:9.3g}  {r['t_eq_ins']:9.3g}  {time.time()-t0:5.1f}s", flush=True)


if __name__ == "__main__":
    main()
