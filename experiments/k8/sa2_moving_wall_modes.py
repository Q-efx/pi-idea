"""K8.sa2 B2 cross-check: the moving-mirror cavity in the instantaneous-mode basis (a second,
independent formulation), compared with the exact Moore/characteristics solution.

Expand A(t,x) = sum_k q_k(t) phi_k(x; L(t)), phi_k = sqrt(2/L) sin(k pi x / L).  From the
Lagrangian (1/2) int (A_t^2 - A_x^2) dx one gets (derived here; the same structure as Law's
effective Hamiltonian, Phys. Rev. A 49, 433 (1994) -- to verify):
    H = (1/2) sum (p_k^2 + w_k^2 q_k^2) - lam sum_k p_k (G q)_k,   lam = Ldot / L,  w_k = k pi / L,
    G_kn = (-1)^(k+n) 2 k n / (k^2 - n^2)  (k != n),  G_kk = 0   (antisymmetric),
    qdot = p - lam G q,   pdot = -w^2 q + lam G^T p,   field energy E = (1/2) sum (p^2 + w^2 q^2).
Truncated at N modes and integrated with DOP853 (rtol 1e-12).
Note: for the truncated system dE_N/dt = -(1/2) v (sum_k (-1)^k k pi/L sqrt(2/L) q_k)^2, i.e. the
STATIC pressure formula; the (1 - v^2) factor of the exact force is recovered only through the slow
(conditionally convergent) high-mode tail, so the N-mode ledger closes only as N -> infinity.
Run: .venv/bin/python experiments/k8/sa2_moving_wall_modes.py   (~1 min)
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from sa2_moving_lib import Wall, Field  # noqa: E402

PI = np.pi
t0 = time.time()
w = Wall(step="C2", L1=0.5, vmax=0.05)
fld = Field(w, {1: 2 / PI})          # mode 1, energy 1
sing = w.singular_u(w.T + 12)
ts = np.linspace(0, w.T + 5, 61)
Ex = fld.energies(ts, sing)
Enx, Jx = fld.modes_many(ts, 3, sing)
print(f"exact (Moore): E(end) = {Ex[-1]:.10f}, J1(end)/J1(0) - 1 = {Jx[-1, 0] / Jx[0, 0] - 1:+.3e}")
for N in (8, 16, 32, 64, 128):
    k = np.arange(1, N + 1)
    K, Nn = np.meshgrid(k, k, indexing="ij")
    with np.errstate(divide="ignore", invalid="ignore"):
        G = np.where(K != Nn, (-1.0) ** (K + Nn) * 2 * K * Nn / (K ** 2 - Nn ** 2), 0.0)

    def rhs(t, y):
        q, p = y[:N], y[N:]
        L = float(w.L(t))
        lam = float(w.v(t)) / L
        wk = k * PI / L
        return np.concatenate([p - lam * (G @ q), -wk * wk * q + lam * (G.T @ p)])

    y0 = np.zeros(2 * N)
    y0[0] = (2 / PI) * np.sqrt(1 / 2)          # q_1 = int A phi_1 = a sqrt(L0/2)
    sol = solve_ivp(rhs, (0, ts[-1]), y0, t_eval=ts, method="DOP853", rtol=1e-12, atol=1e-14,
                    max_step=0.05)
    q, p = sol.y[:N], sol.y[N:]
    Ls = w.L(ts)
    wk = k[:, None] * PI / Ls[None, :]
    En = 0.5 * (p * p + wk * wk * q * q)
    E = En.sum(0)
    J1 = En[0] / wk[0]
    dJ = np.max(np.abs(J1 / J1[0] - Jx[:, 0] / Jx[0, 0]))
    print(f"N = {N:3d}: max |E_N - E_exact| = {np.max(np.abs(E - Ex)):.2e};  "
          f"max |J1_N - J1_exact| (relative) = {dJ:.2e};  "
          f"max |E1_N - E1_exact| = {np.max(np.abs(En[0] - Enx[:, 0])):.2e}")
print(f"run time {time.time() - t0:.1f} s")
