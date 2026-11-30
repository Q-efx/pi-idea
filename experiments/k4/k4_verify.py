"""K4 - independent re-check of the key numbers the three subagents reported.

Written by the session lead WITHOUT importing or copying the subagents' code, so that the
numbers in research/results/K4_results.md rest on two independent computations.
Each line prints: quantity, value claimed by the subagent, value recomputed here, OK/FAIL.

Units: SI unless stated; in the quantum checks hbar = 1 (E*t is then a phase in radians).
"""
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq, linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import c, h, hbar, k_B  # noqa: E402
from scipy import constants as K  # noqa: E402

FAILS = []


def check(name, claimed, got, rtol=2e-3):
    ok = np.isclose(got, claimed, rtol=rtol, atol=0)
    if not ok:
        FAILS.append(name)
    print(f"  {name:58s} claimed {claimed:<12.6g} recomputed {got:<14.7g} {'OK' if ok else 'FAIL'}")


# ---------- ML-type bound for arbitrary fidelity: my own two-level minimisation ----------
def alpha_ML(F, n=200001):
    """min p*phi over two-level states (weights 1-p, p; levels 0, E1) reaching fidelity F at phase phi=E1 t."""
    if F >= 1:
        return 0.0
    phi = np.linspace(2 * np.arcsin(np.sqrt(1 - F)), np.pi, n)
    s = np.sin(phi / 2) ** 2
    p = 0.5 * (1 - np.sqrt(np.clip(1 - (1 - F) / s, 0, None)))      # smaller root of 4p(1-p)s = 1-F
    return np.min(p * phi)


def main():
    print("=" * 78)
    print("K4 verify: independent recomputation of subagent key numbers")
    print("=" * 78)

    # ---------------- H3 dictionary (sa2) ----------------
    print("\n[H3 dictionary: min <E-E0>*t/hbar and min dE*t/hbar for x% change]")
    for x, claimed_ML, claimed_MT in [(0.01, 0.0069, 0.100), (0.10, 0.071, 0.322), (0.25, 0.187, 0.524),
                                      (0.50, 0.416, 0.785), (0.75, 0.728, 1.047), (0.90, 1.020, 1.249),
                                      (0.99, 1.389, 1.471), (1.00, np.pi / 2, np.pi / 2)]:
        F = 1 - x
        check(f"x={x:4.0%}: ML-type alpha(F)", claimed_ML, alpha_ML(F), rtol=1e-2)
        check(f"x={x:4.0%}: MT arccos sqrt(F)", claimed_MT, np.arccos(np.sqrt(F)), rtol=2e-3)

    # ---------------- H1 random states, pointwise in time (sa1) ----------------
    print("\n[H1: random pure states, both generalised bounds checked at EVERY time step]")
    rng = np.random.default_rng(20261130)
    F_grid = np.linspace(0, 1, 2001)
    alpha_tab = np.array([alpha_ML(F, n=4001) for F in F_grid])   # monotone table; interpolate (conservative check below)
    worst_MT, worst_ML, n_states = np.inf, np.inf, 0
    for d in [2, 3, 4, 8, 16, 32]:
        for _ in range(150):
            X = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
            E, V = eigh((X + X.conj().T) / 2)
            psi = rng.normal(size=d) + 1j * rng.normal(size=d); psi /= np.linalg.norm(psi)
            p = np.abs(V.conj().T @ psi) ** 2; p /= p.sum()
            mean = p @ E; dE = np.sqrt(p @ E**2 - mean**2); Eabove = mean - E[0]
            t = np.linspace(1e-3, 40, 6000) / dE         # start where 1-F >> rounding (1e-16)
            F = np.abs(np.exp(-1j * np.outer(t, E)) @ p) ** 2
            L = np.arccos(np.sqrt(np.clip(F, 0, 1)))
            worst_MT = min(worst_MT, np.min(dE * t / L))
            # alpha decreases with F; using the table value at the next-higher grid F is conservative (smaller)
            a = alpha_tab[np.clip(np.searchsorted(F_grid, F), 0, len(F_grid) - 1)]
            ok = a > 0                                   # alpha = 0 only at F = 1 (no change yet)
            worst_ML = min(worst_ML, np.min(Eabove * t[ok] / a[ok]))
            n_states += 1
    print(f"  {n_states} GUE states, d=2..32, 6000 times each:  min dE*t/L = {worst_MT:.6f}   "
          f"min <E-E0>*t/alpha(F) = {worst_ML:.6f}   (both must be >= 1)")
    if worst_MT < 1 - 1e-9 or worst_ML < 1 - 1e-6:
        FAILS.append("random-state bound violation")

    # ---------------- uniform clock (sa1) ----------------
    print("\n[uniform N-level clock: tau_perp / MT and tau_perp / ML (analytic)]")
    for N, cl_MT, cl_ML in [(3, 1.0887, 1.333), (4, 1.1180, 1.5), (8, 1.1456, 1.75), (64, 1.1546, 1.969)]:
        tau = 2 * np.pi / N; dE = np.sqrt((N**2 - 1) / 12); Eab = (N - 1) / 2
        check(f"clock N={N}: tau/MT", cl_MT, tau / (np.pi / (2 * dE)), rtol=1e-4)
        check(f"clock N={N}: tau/ML", cl_ML, tau / (np.pi / (2 * Eab)), rtol=1e-3)
    check("clock N->inf: tau/MT = 2/sqrt3", 1.1547, 2 / np.sqrt(3), rtol=1e-4)

    # ---------------- real-signal constant (sa2) ----------------
    print("\n[classical real signals: min <omega>*tau s.t. Re C(tau) = 0  (LP on a grid)]")
    x = np.linspace(0, 12, 6001)
    res = linprog(c=x, A_eq=np.vstack([np.ones_like(x), np.cos(x)]), b_eq=[1, 0], bounds=(0, None), method="highs")
    xs = brentq(lambda z: np.tan(z / 2) - z, 2.0, 3.0)
    check("analytic c_R = 1/sin x*, tan(x*/2)=x*", 1.380050, 1 / np.sin(xs), rtol=1e-6)
    check("LP minimum (real part zero only)", 1.380050, res.fun, rtol=1e-4)
    supp = x[res.x > 1e-9]
    print(f"  LP support {np.round(supp, 3)} weights {np.round(res.x[res.x > 1e-9], 3)}")
    res2 = linprog(c=x, A_eq=np.vstack([np.ones_like(x), np.cos(x), np.sin(x)]), b_eq=[1, 0, 0],
                   bounds=(0, None), method="highs")
    check("LP minimum (complex C = 0) = pi/2", np.pi / 2, res2.fun, rtol=1e-4)

    # ---------------- LC circuit as coherent state (sa2) ----------------
    print("\n[E2 LC circuit as a quantum coherent state]")
    omega = 2 * np.pi * 50; Cap = 1 / omega**2; E = 0.5 * Cap * 325.0**2
    nbar = E / (hbar * omega)
    check("n_bar = E/(hbar omega)", 1.615e31, nbar)
    check("MT time pi/(2 omega sqrt(nbar)) [s]", 1.244e-18, np.pi / (2 * omega * np.sqrt(nbar)))
    # F = exp(-2 nbar (1 - cos wt)) = exp(-4 nbar sin^2(wt/2))  (sin form avoids 1 - 1e-31 rounding)
    t_F = lambda F: 2 * np.arcsin(np.sqrt(np.log(1 / F) / (4 * nbar))) / omega  # noqa: E731
    check("time to F=1e-2 [s]", 1.70e-18, t_F(1e-2), rtol=5e-3)
    check("time to F=1e-6 [s]", 2.94e-18, t_F(1e-6), rtol=5e-3)
    check("classical full transfer T/4 [s]", 5e-3, 0.25 / 50, rtol=1e-9)

    # ---------------- cube limits (sa3) ----------------
    print("\n[H4 cube limits]")
    rate = lambda Ej: 2 * Ej / (np.pi * hbar)  # noqa: E731   ML single step, 1/s
    check("Lloyd 1 kg: 2mc^2/(pi hbar) [1/s]", 5.43e50, rate(c**2))
    T = 293.15; P = 101325.0
    n_air = P / (k_B * T)                                   # molecules per m^3
    M_air = 0.0289647                                       # kg/mol, dry air (standard value)
    m_air = n_air / K.N_A * M_air
    check("air: rest-energy rate [1/s]", 6.5e50, rate(m_air * c**2), rtol=1e-2)
    E_th = (0.9907 * 2.5 + 0.0093 * 1.5) * P                # N2/O2 diatomic (5/2), Ar monatomic (3/2)
    check("air: thermal energy [J]", 252.5e3, E_th, rtol=3e-3)
    check("air: thermal ML rate [1/s]", 1.5e39, rate(E_th), rtol=2e-2)
    Cv = E_th / T                                           # J/K (constant cv)
    dE_th = np.sqrt(k_B * T**2 * Cv)
    check("air: thermal energy spread sqrt(kT^2 Cv) [J]", 3.2e-8, dE_th, rtol=1e-2)
    check("air: MT rate with spread [1/s]", 1.9e26, rate(dE_th), rtol=3e-2)
    R = np.sqrt(3) / 2
    bek = lambda m: 2 * np.pi * R * m * c**2 / (hbar * c * np.log(2))  # noqa: E731
    check("Bekenstein 1 kg [bits]", 2.23e43, bek(1.0))
    check("Bekenstein air [bits]", 2.69e43, bek(m_air), rtol=5e-3)
    check("Bekenstein water 998.2 kg [bits]", 2.23e46, bek(998.2), rtol=5e-3)
    lP2 = hbar * K.G / c**3
    check("holographic sphere R=sqrt3/2 [bits]", 1.30e70, 4 * np.pi * R**2 / (4 * lP2 * np.log(2)), rtol=5e-3)
    check("Bremermann mc^2/h per kg [1/s]", 1.36e50, c**2 / h, rtol=5e-3)
    check("ML single step / Bremermann", 4.0, rate(c**2) / (c**2 / h), rtol=1e-12)
    # actual entropy of the air: standard molar entropies (298.15 K, 1 bar) N2 191.61, O2 205.15, Ar 154.85 J/(mol K)
    # (NIST-JANAF / CODATA key values; corrected here to 293.15 K, 1 atm, plus ideal mixing entropy)
    x_mol = np.array([0.7808, 0.2095, 0.0093]); S0 = np.array([191.61, 205.15, 154.85]); Cp = np.array([29.12, 29.38, 20.79])
    S_m = S0 - Cp * np.log(298.15 / T) - K.R * np.log(P / 1e5)
    S_mix = -K.R * np.sum(x_mol / x_mol.sum() * np.log(x_mol / x_mol.sum()))
    mol = n_air / K.N_A
    S_air = mol * (x_mol / x_mol.sum() @ S_m + S_mix)
    check("air: thermodynamic entropy [bits]", 8.61e26, S_air / (k_B * np.log(2)), rtol=5e-3)

    # ---------------- open system (sa1): Deffner-Lutz on amplitude damping ----------------
    print("\n[H5: amplitude damping from |e>, Deffner-Lutz operator-norm bound]")
    g = 1.0
    for tau in [0.1, 1.0, 5.0]:
        tt = np.linspace(0, tau, 20001)
        pexc = np.exp(-g * tt)
        Lam = np.trapezoid(g * pexc, tt) / tau          # ||rho_dot||_op = g p(t)
        sin2L = 1 - np.exp(-g * tau)                     # 1 - F, F = <e|rho|e> = p
        print(f"  tau={tau:4.1f}:  tau / (sin^2 L / Lambda_op) = {tau / (sin2L / Lam):.8f}  (claimed: exactly 1)")

    print("\n" + ("ALL CHECKS OK" if not FAILS else f"FAILED: {FAILS}"))


if __name__ == "__main__":
    main()
