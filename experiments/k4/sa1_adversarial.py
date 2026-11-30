"""K4.sa1 / H1: adversarial search -- can any few-level pure state beat the bounds?

hbar = 1. Minimise  r_ML = tau(F*) * <E - E0> / alpha(F*)   and
                    r_MT = tau(F*) * dE / arccos(sqrt F*)
over weights and levels of d-level states (d = 3, 4, 6) with Nelder-Mead from
random starts. tau(F*) is the exact first time the fidelity reaches F*.
A value below 1 would be a counterexample. Expected: inf = 1, approached by
collapsing onto an (optimal) two-level state that contains the ground level.
Run: .venv/bin/python experiments/k4/sa1_adversarial.py
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sa1_qsl import alpha_ml, fidelity, first_time_to, moments  # noqa: E402

SEED = 11
DIMS = [3, 4, 6]
TARGETS = [0.5, 0.1, 0.01, 0.001]
NSTART = 25
MAXITER = 300
MAXPTS = 30000


def unpack(x, d):
    v = x[:d]
    u = np.clip(x[d:], -5, 5)
    w = np.exp(v - v.max())
    w /= w.sum()
    E = np.concatenate([[0.0], np.cumsum(np.exp(u))])
    return E, w


def ratio(x, d, Fs, kind):
    E, w = unpack(x, d)
    Em, dE = moments(E, w)
    scale = Em if kind == "ML" else dE
    if scale < 1e-9:
        return 50.0
    bound = (alpha_ml(Fs) if kind == "ML" else np.arccos(np.sqrt(Fs))) / scale
    W = E.max()
    dt = 2 * np.pi / (W * 48)
    T = min(40 * bound, MAXPTS * dt)
    t = np.arange(0.0, T + dt, dt)
    Fg = fidelity(t, E, w)
    if Fg.min() > Fs:
        return 40.0 + Fg.min()       # not reached: penalty that still guides
    tau = first_time_to(E, w, Fs, t, Fg)
    return tau / bound


def main():
    rng = np.random.default_rng(SEED)
    t0 = time.time()
    print("=== adversarial minimisation of tau/bound (hbar = 1) ===")
    print(f"{'kind':>4} {'d':>2} {'F*':>6} | {'best ratio':>11} | weights of best state (levels)")
    worst = {"ML": np.inf, "MT": np.inf}
    for kind in ["ML", "MT"]:
        for d in DIMS:
            for Fs in TARGETS:
                best = (np.inf, None)
                for _ in range(NSTART):
                    x0 = np.concatenate([rng.normal(size=d), rng.normal(size=d - 1)])
                    res = minimize(ratio, x0, args=(d, Fs, kind), method="Nelder-Mead",
                                   options={"maxiter": MAXITER, "xatol": 1e-6, "fatol": 1e-9})
                    if res.fun < best[0]:
                        best = (res.fun, res.x)
                E, w = unpack(best[1], d)
                Em, _ = moments(E, w)
                ws = " ".join(f"{v:.3f}" for v in w)
                Es = " ".join(f"{v / E.max():.2f}" for v in E)
                print(f"{kind:>4} {d:2d} {Fs:6g} | {best[0]:11.8f} | w=[{ws}]  E/Emax=[{Es}]", flush=True)
                worst[kind] = min(worst[kind], best[0])
    print(f"\nsmallest ratio found: ML 1{worst['ML'] - 1:+.2e}, MT 1{worst['MT'] - 1:+.2e}"
          f"  (counterexample would be < 1)   [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
