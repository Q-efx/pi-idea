"""K6.sa4: cross-check of the tangent-map Lyapunov exponent with Benettin's two-trajectory method.

Same IC (mode 1 + 1e-8 noise, seed 0) for alpha eps=1e-3 and beta eps=0.01, y6a dt=0.2, t = 1e7.
Two-trajectory method: a companion trajectory at distance d0 = 1e-8 (phase-space Euclidean norm) is
rescaled back to d0 every tau = 10 time units; lambda = sum log(d/d0) / t.
Tangent map: sa4_core.advance_blocks_tan (renormalised every time unit).

    OMP_NUM_THREADS=1 .venv/bin/python experiments/k6/sa4_lyap_check.py     # ~2 min
"""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sa4_core as C  # noqa: E402

N, T, DT, TAU, D0 = 32, 1e7, 0.2, 10.0, 1e-8


def check(alpha, beta, eps):
    q0, p0 = C.initial_state(N, alpha, beta, eps * N, "m1noise", 0, 1e-8)
    Cc, Dd = C.drift_kick("y6a")
    S, w = C.mode_matrix(N), C.omegas(N)
    # tangent map
    q, p = q0[None, :].copy(), p0[None, :].copy()
    rng = np.random.default_rng(7)
    dq, dp = rng.standard_normal((1, N)), rng.standard_normal((1, N))
    nn = np.sqrt((dq ** 2).sum() + (dp ** 2).sum())
    dq, dp = dq / nn, dp / nn
    Es, Ec, rm, ls = np.zeros((1, N)), np.zeros((1, N)), np.full(1, np.inf), np.zeros(1)
    nsub = int(round(1.0 / DT))
    C.advance_blocks_tan(q, p, dq, dp, alpha, beta, DT, Cc, Dd, nsub, int(T), S, w, Es, Ec, rm, ls)
    lam_tan = ls[0] / T
    # two trajectories
    v = rng.standard_normal(2 * N)
    v *= D0 / np.linalg.norm(v)
    q = np.vstack([q0, q0 + v[:N]])
    p = np.vstack([p0, p0 + v[N:]])
    Es, Ec, rm = np.zeros((2, N)), np.zeros((2, N)), np.full(2, np.inf)
    nsub = int(round(TAU / DT))
    acc = 0.0
    for _ in range(int(T / TAU)):
        C.advance_blocks(q, p, alpha, beta, DT, Cc, Dd, nsub, 1, S, w, Es, Ec, rm)
        d = np.sqrt(((q[1] - q[0]) ** 2).sum() + ((p[1] - p[0]) ** 2).sum())
        acc += np.log(d / D0)
        q[1] = q[0] + (q[1] - q[0]) * (D0 / d)
        p[1] = p[0] + (p[1] - p[0]) * (D0 / d)
    lam_two = acc / T
    return lam_tan, lam_two


def main():
    for lab, a, b, eps in (("alpha eps=1e-3", 1.0, 0.0, 1e-3), ("beta eps=0.01", 0.0, 1.0, 1e-2)):
        t0 = time.time()
        lt, l2 = check(a, b, eps)
        print(f"{lab}: lambda(t=1e7) tangent map {lt:.3e}, two-trajectory (d0=1e-8, tau=10) {l2:.3e}, "
              f"ratio {l2 / lt:.3f}  ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
