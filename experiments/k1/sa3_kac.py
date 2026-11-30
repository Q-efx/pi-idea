"""K1.sa3 (c) H6b: how long until a thermalised FPUT chain returns to "all energy in mode 1"?

Kac's lemma (ergodic, measure-preserving): mean return time to a set A = tau / mu(A).
For a flow: mean time between entries into A = (mean sojourn time in A) / mu(A), mu = time fraction.
If the mode shares are uniform on the simplex (Dirichlet(1)), mu(e_1 >= 1 - d) = d^(N-1) exactly.

1. Numerical check at small N (beta-FPUT, N=8, thermalised): time fraction in A vs d^(N-1),
   mean sojourn time and mean return time, counted on the fly (no stored trajectory).
2. Order-of-magnitude extrapolation for N=32 (shares only: d^(N-1); full state: ~d^(2N-1)),
   compared with the near-recurrence of (a) and with the age of the universe in units of T_1.
Prints all numbers. No figure needed; figure figures/k1/sa3_kac.png shows check 1.
"""
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import fput as F  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402


@njit(cache=False)
def count_visits(q, p, alpha, beta, dt, n_steps, check_every, S, w, deltas, C, D):
    N = q.size
    nd = deltas.size
    inA = np.zeros(nd, dtype=np.bool_)
    tin = np.zeros(nd)
    ent = np.zeros(nd, dtype=np.int64)
    f = np.empty(N)
    for step in range(n_steps):
        for i in range(N):
            q[i] += C[0] * dt * p[i]
        for stage in range(3):
            F._force(q, alpha, beta, f)
            for i in range(N):
                p[i] += D[stage] * dt * f[i]
            for i in range(N):
                q[i] += C[stage + 1] * dt * p[i]
        if step % check_every == 0:
            tot = 0.0
            e1 = 0.0
            for k in range(N):
                Qk = 0.0
                Pk = 0.0
                for j in range(N):
                    Qk += S[k, j] * q[j]
                    Pk += S[k, j] * p[j]
                Ek = 0.5 * (Pk * Pk + w[k] * w[k] * Qk * Qk)
                tot += Ek
                if k == 0:
                    e1 = Ek
            e1 /= tot
            for d in range(nd):
                now = e1 >= 1.0 - deltas[d]
                if now:
                    tin[d] += check_every * dt
                    if not inA[d]:
                        ent[d] += 1
                inA[d] = now
    return tin, ent


def check_small_N(N=8, eps=0.3, t_run=2e7, dt=0.1, check_every=5):
    deltas = np.array([0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.25])
    _, Ek, err0, info = F.run_fput(N, 0.0, 1.0, energy=eps * N, t_max=2e5, dt=dt, n_samples=201,
                                   noise=1e-8, full=True)
    q, p = info["q"].copy(), info["p"].copy()
    H0 = F._hamiltonian(q, p, 0.0, 1.0)
    t0 = time.time()
    tin, ent = count_visits(q, p, 0.0, 1.0, dt, int(t_run / dt), check_every, F.mode_matrix(N),
                            F.omegas(N), deltas, F._C, F._D)
    err = abs(F._hamiltonian(q, p, 0.0, 1.0) - H0) / H0
    print(f"check: beta-FPUT N={N} eps={eps} burn-in 2e5, run {t_run:.0e} (dt={dt}, check every "
          f"{check_every*dt:g}), rel_err end {err:.1e}, burn-in {err0:.1e}, wall {time.time()-t0:.0f}s")
    print("   delta  mu_meas    mu_Dir=d^(N-1)  ratio   entries  mean_sojourn  mean_return  "
          "Kac(sojourn/mu_Dir)")
    out = []
    for d, ti, n in zip(deltas, tin, ent):
        mu = ti / t_run
        md = d ** (N - 1)
        soj = ti / max(n, 1)
        ret = t_run / max(n, 1)
        out.append((d, mu, md, soj, ret, n))
        print(f"   {d:4.2f}  {mu:9.3e}  {md:9.3e}   {mu/md:6.2f}  {n:7d}   {soj:9.2f}   {ret:11.4g}"
              f"   {soj/md:11.4g}")
    return np.array(out), N


def extrapolate():
    T1 = F.T1(32)
    print(f"--- order-of-magnitude for N=32 (T_1 = {T1:.1f} time units sqrt(m/kappa)) ---")
    age = 13.8e9 * 365.25 * 86400  # s, age of the universe (Planck 2018: 13.8 Gyr)
    for d in (0.02, 0.05, 0.10):
        mu_s = d ** 31            # shares only, exact for Dirichlet(1)
        mu_f = d ** 63            # shares + phases, order of magnitude only
        print(f"   return to e_1 >= {1-d:.2f}: mu(shares) = {mu_s:.1e}; with tau ~ 10 time units:"
              f" T_ret ~ {10/mu_s/T1:.1e} T_1;  full phase-space box of relative size {d:g}:"
              f" mu ~ {mu_f:.0e}, T_ret ~ {10/mu_f/T1:.0e} T_1")
    for name, tau_unit in (("atomic chain, sqrt(m/kappa) ~ 3e-14 s", 3e-14),
                           ("macroscopic string, T_1 ~ 1e-2 s", 1e-2 / T1)):
        print(f"   age of universe ({age:.2e} s) in T_1 for {name}: {age/(T1*tau_unit):.1e} T_1")
    print(f"   compare (a): the integrable-like near-recurrence to 98.1% took 153 T_1 at eps=2.3e-3"
          f" (alpha=1/4), i.e. alpha=1-equivalent eps = {2.335e-3*0.0625:.1e}")


def main():
    style()
    out, N = check_small_N()
    extrapolate()
    fig, ax = plt.subplots(figsize=(6, 3.8))
    d, mu, md, soj, ret, n = out.T
    ax.plot(d, mu, "o", color=SERIES[0], label="measured time fraction with e$_1$ ≥ 1−δ")
    dd = np.linspace(0.2, 0.85, 100)
    ax.plot(dd, dd ** (N - 1), "-", color=SERIES[1], label=f"Dirichlet / Kac measure δ$^{{N−1}}$, N = {N}")
    ax.set_yscale("log")
    ax.set_xlabel("δ  (return means: mode-1 share ≥ 1 − δ)")
    ax.set_ylabel("fraction of time in the return set")
    ax.set_title(f"β-FPUT, N = {N}, thermalised: how rare is a return?")
    ax.legend(loc="lower right", fontsize=8)
    save(fig, "k1/sa3_kac.png")


if __name__ == "__main__":
    main()
