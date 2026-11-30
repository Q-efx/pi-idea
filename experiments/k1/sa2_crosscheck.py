"""K1.sa2 - cross-check of the exact eigen-solution against a symplectic integrator.

Velocity Verlet (leapfrog) for the N = 8 chain (omega0 = 1, kappa = 0.1), start at site 1,
t = 0..1000, dt = 0.02 and 0.01. Reports the state error vs the exact solution, the energy
error, the drift of normal-mode shares, and the dt^2 convergence ratio.
Run from the project root:  .venv/bin/python experiments/k1/sa2_crosscheck.py
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from sa2_linear import chain, initial_state, evolve, energy, mode_energies, site_energies  # noqa: E402

N, TEND = 8, 1000.0
ch = chain(N, 1.0, 0.1)
K = ch["K"]
x0, p0 = initial_state(ch, "site1")
H0 = energy(ch, x0, p0)
errs = {}
for dt in [0.02, 0.01]:
    nst = int(round(TEND / dt))
    x, p = x0.copy(), p0.copy()
    every = int(round(1.0 / dt))
    tt, xs, ps = [0.0], [x.copy()], [p.copy()]
    for n in range(1, nst + 1):
        p = p - 0.5 * dt * (K @ x)
        x = x + dt * p
        p = p - 0.5 * dt * (K @ x)
        if n % every == 0:
            tt.append(n * dt)
            xs.append(x.copy())
            ps.append(p.copy())
    tt, xs, ps = np.array(tt), np.array(xs), np.array(ps)
    xe, pe = evolve(ch, x0, p0, tt)
    zerr = np.sqrt(np.sum((xs - xe) ** 2 + (ps - pe) ** 2, axis=1)) / np.sqrt(np.sum(x0**2 + p0**2))
    Hn = 0.5 * np.sum(ps**2, 1) + 0.5 * np.einsum("ti,ij,tj->t", xs, K, xs)
    mn = mode_energies(ch, xs, ps) / H0
    sn = site_energies(ch, xs, ps) / H0
    se = site_energies(ch, xe, pe) / H0
    errs[dt] = zerr.max()
    print(f"dt={dt}: max relative state error over t<=1000 = {zerr.max():.2e} (at t=1000: {zerr[-1]:.2e}); "
          f"max|H/H0-1| = {np.max(np.abs(Hn / H0 - 1)):.2e}; max change of mode shares = "
          f"{np.max(np.abs(mn - mn[0])):.2e}; max site-share error = {np.max(np.abs(sn - se)):.2e}")
print(f"error ratio dt=0.02 / dt=0.01 = {errs[0.02] / errs[0.01]:.2f}  (second-order method: expect 4)")
