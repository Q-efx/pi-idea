"""K4.sa3 (H4) - which energy limits how fast a WARM body can change completely?

1) A thermal (Gibbs) state rho = exp(-beta H)/Z commutes with H, so it is stationary:
   rho(t) = rho for all t. Its rate of change is exactly 0.
2) Take instead a PURE state with the same energy statistics ("thermal-like"):
   N independent oscillators (frequencies w_i), each in sum_n sqrt(p_n) |n>, with
   canonical weights p_n = (1-q) q^n, q = exp(-hbar w / kT). Its survival amplitude is
       S(t) = prod_i (1 - q_i) / (1 - q_i exp(-i w_i t))      (phases of c_n do not matter)
   -> |S| >= prod (1-q_i)/(1+q_i) > 0: EXACT orthogonality is never reached.
   We measure t_eps = first time |S|^2 <= eps and compare with
       Margolus-Levitin (orthogonality):   t_ML = pi hbar / (2 <E-E0>)
       Mandelstam-Tamm (orthogonality):    t_MT = pi hbar / (2 dE)
       MT for target fidelity eps:         t >= hbar arccos(sqrt(eps)) / dE
   Since dE/<E-E0> ~ 1/sqrt(N), MT (the spread), not ML (the mean), is what binds.
3) Check of the Margolus-Levitin exact-cycle formula (their Eq. 13):
   N equally weighted ladder levels E_n = n*eps0 pass through N mutually orthogonal
   states with step time (N-1)/N * h/(2E).

Run from the project root: .venv/bin/python experiments/k4/sa3_thermal_pure_state.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.optimize import brentq

from common import INK2, SERIES, h, hbar, k_B, save, style
import matplotlib.pyplot as plt

rng = np.random.default_rng(42)
EPS = 0.01                     # "99% changed": fidelity |<psi0|psi_t>|^2 = 1%


def log_fidelity(t, w, q):
    """log |S(t)|^2 for the product of canonical-weight oscillators (units hbar = kT = 1)."""
    # |1 - q e^{-i w t}|^2 = 1 - 2 q cos(w t) + q^2
    return np.sum(2 * np.log1p(-q)[None, :]
                  - np.log1p(-2 * q[None, :] * np.cos(np.outer(t, w)) + q[None, :]**2), axis=1)


def first_crossing(w, q, t_scale, eps=EPS):
    """first t with |S|^2 <= eps, scanning in chunks then refining with brentq."""
    target = np.log(eps)
    t_grid = np.linspace(0, 8 * t_scale, 4001)
    chunk = max(1, int(2e7 // max(len(w), 1)))
    for s in range(0, len(t_grid), chunk):
        tt = t_grid[s:s + chunk]
        lf = log_fidelity(tt, w, q)
        idx = np.nonzero(lf <= target)[0]
        if idx.size:
            i = s + idx[0]
            a, b = t_grid[max(i - 1, 0)], t_grid[i]
            return brentq(lambda x: log_fidelity(np.array([x]), w, q)[0] - target, a, b)
    return np.nan


def thermal_like(N, kT=1.0):
    w = rng.uniform(0.2, 2.0, N)          # mode energies hbar*w in units of kT (quantum + classical modes)
    q = np.exp(-w / kT)
    nbar = q / (1 - q)
    E = np.sum(w * nbar)                  # <E - E0>  (zero-point energy is part of E0)
    dE = np.sqrt(np.sum(w**2 * nbar * (1 + nbar)))   # canonical spread, = sqrt(kT^2 C_V)
    F_floor = np.sum(2 * np.log((1 - q) / (1 + q)))   # log of the smallest possible fidelity
    return w, q, E, dE, F_floor


def main():
    print("=" * 84)
    print("1) A thermal state is stationary (qubit-free check with a random 6x6 Hamiltonian)")
    print("=" * 84)
    A = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    H = (A + A.conj().T) / 2
    ev, U = np.linalg.eigh(H)
    rho = U @ np.diag(np.exp(-ev) / np.exp(-ev).sum()) @ U.conj().T
    Ut = U @ np.diag(np.exp(-1j * ev * 3.7)) @ U.conj().T
    print(f"  ||rho(t) - rho|| at t = 3.7: {np.linalg.norm(Ut @ rho @ Ut.conj().T - rho):.2e}   "
          f"(yet its energy spread is {np.sqrt(np.trace(rho @ H @ H).real - np.trace(rho @ H).real**2):.3f})")

    print("\n" + "=" * 84)
    print(f"2) Thermal-like PURE states of N oscillators: time to reach fidelity {EPS:.0%}")
    print("   (units: hbar = k_B T = 1, so times are in units of the thermal time hbar/kT)")
    print("=" * 84)
    print(f"  {'N':>7s} {'<E-E0>':>10s} {'dE':>9s} {'t_ML':>10s} {'t_MT':>9s} {'MT(eps)':>9s}"
          f" {'t_1%':>9s} {'t/MT(eps)':>9s} {'t/t_ML':>9s} {"min F":>10s}")
    Ns = np.unique(np.round(np.logspace(0, 5, 16)).astype(int))
    res = []
    for N in Ns:
        w, q, E, dE, lfloor = thermal_like(N)
        t_ML = np.pi / (2 * E)
        t_MT = np.pi / (2 * dE)
        t_MTe = np.arccos(np.sqrt(EPS)) / dE
        if lfloor > np.log(EPS):          # this state can never get below eps
            t_e = np.nan
        else:
            t_e = first_crossing(w, q, t_MT)
        res.append((N, E, dE, t_ML, t_MT, t_MTe, t_e, lfloor))
        print(f"  {N:7d} {E:10.3e} {dE:9.3e} {t_ML:10.3e} {t_MT:9.3e} {t_MTe:9.3e} {t_e:9.3e}"
              f" {t_e/t_MTe:9.3f} {t_e/t_ML:9.2f} {"10^%+.1f" % (lfloor / np.log(10)):>10s}")
    res = np.array(res)
    ok = res[:, 6] >= res[:, 5] * (1 - 1e-9)
    print(f"  MT(eps) bound respected in all finite cases: {bool(np.all(ok[np.isfinite(res[:, 6])]))}")
    big = res[res[:, 0] >= 1000]
    slope = np.polyfit(np.log(big[:, 0]), np.log(big[:, 6] / big[:, 3]), 1)[0]
    print(f"  fit for N >= 1000: t_1% / t_ML ~ N^{slope:.3f}  (expected 1/2)")
    print(f"  Gaussian estimate t_1% ~ sqrt(ln 100) hbar/dE = {np.sqrt(np.log(100)):.3f} hbar/dE;"
          f" measured at N = 1e5: {res[-1, 6] * res[-1, 2]:.3f} hbar/dE")

    # extrapolate to the real cubes with numbers from sa3_cube_limits.py
    print("\n  extrapolation to the cubes (dE = sqrt(k T^2 C_V), <E-E0> from sa3_cube_limits.py):")
    for name, E_J, dE_J in [("air 1 m^3", 2.5246e5, 3.200e-8), ("water 1 m^3", 7.0375e8, 2.219e-6)]:
        tML = np.pi * hbar / (2 * E_J)
        t1 = np.sqrt(np.log(1 / EPS)) * hbar / dE_J
        print(f"    {name:12s}: ML time {tML:.2e} s, actual ~{t1:.2e} s to reach 1% overlap"
              f" (ratio {t1/tML:.1e}); i.e. ~{1/t1:.1e} complete changes per second")

    print("\n" + "=" * 84)
    print("3) Margolus-Levitin exact N-cycle (Eq. 13): step = (N-1)/N * h/(2E)")
    print("=" * 84)
    for Nc in [2, 3, 5, 10, 100, 1000]:
        eps0 = 1.0                              # level spacing (J), hbar from CODATA
        En = eps0 * np.arange(Nc)
        E = En.mean()                           # <E - E0>, ground level E0 = 0
        S = lambda t: np.abs(np.mean(np.exp(-1j * En * t / hbar)))
        t_guess = h / (Nc * eps0)
        # first zero of the overlap: scan finely below t_guess, it must not vanish earlier
        tt = np.linspace(1e-6, 1.0, 20001) * t_guess
        S_min_before = min(S(x) for x in tt[:-200])
        # the N states at t_m = m * t_guess must be mutually orthogonal
        ts = t_guess * np.arange(Nc)
        psi = np.exp(-1j * np.outer(ts, En) / hbar) / np.sqrt(Nc)        # rows: states at t_m
        gram = np.abs(psi.conj() @ psi.T)
        off = np.max(gram - np.eye(Nc))
        formula = (Nc - 1) / Nc * h / (2 * E)
        print(f"  N = {Nc:5d}: step h/(N eps) = {t_guess:.6e} s, formula (N-1)/N h/(2E) = {formula:.6e} s,"
              f" max off-diag |<m'|m>| = {off:.1e}, min |S| before 0.99 step = {S_min_before:.2e},"
              f" step*2E/h = {t_guess*2*E/h:.4f}")

    # ------------------------------------------------------------ figure
    style()
    fig, ax = plt.subplots(figsize=(8.4, 5.0))
    N = res[:, 0]
    fin = np.isfinite(res[:, 6])
    ax.loglog(N, res[:, 3], color=SERIES[1], lw=2, label="Margolus–Levitin  πħ / 2⟨E − E₀⟩  (mean energy)")
    ax.loglog(N, res[:, 4], color=SERIES[0], lw=2, label="Mandelstam–Tamm  πħ / 2ΔE  (energy spread)")
    ax.loglog(N, res[:, 5], color=SERIES[0], lw=1.4, ls="--",
              label="Mandelstam–Tamm for 1% overlap  ħ·arccos(0.1) / ΔE")
    ax.loglog(N[fin], res[fin, 6], "o", color=SERIES[2], ms=7, mec="white", mew=1.2,
              label="measured: first time the overlap drops to 1%")
    ax.set_xlabel("number of oscillators N in the warm body")
    ax.set_ylabel("time to (almost) completely change  [units of ħ / k_B T]")
    ax.set_title("A warm body's speed of change is set by its energy SPREAD, not its energy")
    ax.text(4e2, 0.4, "the gap between the orange and blue lines grows like √N;\nfor 1 m³ of air (N ≈ 10²⁵) it is ≈ 10¹³", fontsize=8, color=INK2)
    ax.legend(loc="lower left", fontsize=8)
    fig.tight_layout()
    save(fig, "k4/sa3_thermal_pure_state.png")


if __name__ == "__main__":
    main()
