"""K2.sa2 (a): EM Casimir energy between two perfectly conducting parallel plates
from a cutoff-regularised zero-point mode sum, with three differently shaped cutoffs.

Units: hbar = c = 1, lengths in units of the plate separation d (set d = 1),
cutoff length lam = c/omega_c.  Energies per unit plate area A carry units
hbar*c/length^3, so E/A * d^3 / (hbar c) is dimensionless.

Mode structure between PEC plates z = 0, z = d (ESTABLISHED, e.g. Milonni,
"The Quantum Vacuum", ch. 3 -- to verify chapter):
  k_z = n pi / d,  n = 0, 1, 2, ...;  k_par in R^2 continuous;
  n >= 1: two polarisations (TE and TM);  n = 0: one (TM, E normal to plates).
  =>  E/A = (1/2) * sum_{n in Z} F(|n| pi/d),
  F(kappa) = int d^2k/(2pi)^2 omega f(lam omega)  with omega = sqrt(k^2 + kappa^2)
           = (1/2pi) int_kappa^inf w^2 f(lam w) dw.
The n-sum is done numerically (mpmath, 40 digits); the k_par integral is done
in closed form (and spot-checked by quadrature).  The free-space energy density
rho(lam) = int d^3k/(2pi)^3 omega f(lam omega) (two polarisations x 1/2) is
computed independently and its volume term rho*d is subtracted.

Sign convention: E/A < 0 means the energy decreases as plates approach;
pressure P = -d(E/A)/dd < 0 means attraction.
Run:  .venv/bin/python experiments/k2/sa2_casimir/casimir_plates.py
"""
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import style, save, SERIES, c, hbar  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

mp.mp.dps = 40
EXACT = -mp.pi**2 / 720


# ---- k_par-integrated mode function F(kappa) for each cutoff shape ------------
def F_exp(kap, lam):
    # (1/2pi) int_kap^inf w^2 e^{-lam w} dw
    return mp.e**(-lam * kap) * (kap**2 / lam + 2 * kap / lam**2 + 2 / lam**3) / (2 * mp.pi)


def F_gauss(kap, lam):
    # (1/2pi) int_kap^inf w^2 e^{-(lam w)^2} dw
    return (kap * mp.e**(-(lam * kap)**2) / (2 * lam**2)
            + mp.sqrt(mp.pi) * mp.erfc(lam * kap) / (4 * lam**3)) / (2 * mp.pi)


def F_quart(kap, lam):
    # (1/2pi) int_kap^inf w^2 e^{-(lam w)^4} dw = Gamma(3/4, (lam kap)^4)/(4 lam^3) / 2pi
    return mp.gammainc(mp.mpf(3) / 4, (lam * kap)**4) / (4 * lam**3) / (2 * mp.pi)


CUTOFFS = {
    "exponential  e^{-λω}": (F_exp, lambda lam: 3 / (mp.pi**2 * lam**4), 1, 110),
    "Gaussian  e^{-(λω)²}": (F_gauss, lambda lam: 1 / (4 * mp.pi**2 * lam**4), 2, 70),
    "quartic  e^{-(λω)⁴}": (F_quart, lambda lam: 1 / (8 * mp.pi**2 * lam**4), 4, 70),
}


def energy_per_area(Ffun, lam, d=1, p=1, xmax=100, n0_weight=1):
    """(1/2)[n0_weight*F(0) + 2 sum_{n>=1} F(n pi/d)], summed until the cutoff kills terms."""
    nmax = int(mp.ceil(mp.mpf(xmax) ** (mp.mpf(1) / p) * d / (mp.pi * lam))) + 5
    s = n0_weight * Ffun(mp.mpf(0), lam)
    s += 2 * mp.fsum(Ffun(n * mp.pi / d, lam) for n in range(1, nmax + 1))
    return s / 2


def spot_check_kpar_integral():
    """Check the closed-form F against direct 2D k_par quadrature for one case."""
    lam, kap = mp.mpf("0.3"), mp.mpf("2.1")
    for name, (Ff, _, p, _) in CUTOFFS.items():
        f = {1: lambda w: mp.e**(-lam * w), 2: lambda w: mp.e**(-(lam * w)**2),
             4: lambda w: mp.e**(-(lam * w)**4)}[p]
        quad = mp.quad(lambda k: k * mp.sqrt(k**2 + kap**2) * f(mp.sqrt(k**2 + kap**2)),
                       [0, 5, 20, mp.inf]) / (2 * mp.pi)
        print(f"  spot check {name:22s}: closed form {mp.nstr(Ff(kap, lam), 15)}  "
              f"quadrature {mp.nstr(quad, 15)}")


def spot_check_rho():
    lam = mp.mpf("0.37")
    for name, (_, rho, p, _) in CUTOFFS.items():
        f = {1: lambda w: mp.e**(-lam * w), 2: lambda w: mp.e**(-(lam * w)**2),
             4: lambda w: mp.e**(-(lam * w)**4)}[p]
        # 2 polarisations * (1/2) omega * d^3k/(2pi)^3 = k^3 f dk / (2 pi^2)
        q = mp.quad(lambda k: k**3 * f(k), [0, 10, mp.inf]) / (2 * mp.pi**2)
        print(f"  rho check   {name:22s}: formula {mp.nstr(rho(lam), 15)}  quadrature {mp.nstr(q, 15)}")


def sympy_exponential_series():
    """Exact closed form of the exponential-cutoff mode sum, expanded in lam (d = 1)."""
    lam, d = sp.symbols("lambda d", positive=True)
    q = sp.exp(-lam * sp.pi / d)
    # sum_{n>=1} q^n n^k for k = 0,1,2
    s0 = q / (1 - q)
    s1 = q / (1 - q)**2
    s2 = q * (1 + q) / (1 - q)**3
    kap = sp.pi / d
    # E/A = (1/2)[F(0) + 2 sum F(n kap)],  2pi F = e^{-lam K}(K^2/lam + 2K/lam^2 + 2/lam^3)
    EA = (sp.Rational(1, 2) / (2 * sp.pi)) * (2 / lam**3 + 2 * (kap**2 * s2 / lam + 2 * kap * s1 / lam**2
                                                                + 2 * s0 / lam**3))
    ser = sp.series(EA, lam, 0, 3).removeO()
    return sp.simplify(sp.expand(ser))


def main():
    style()
    print("=== (a) Parallel PEC plates: cutoff mode sum ===")
    spot_check_kpar_integral()
    spot_check_rho()

    print("\n-- exact asymptotic series of the exponential-cutoff sum (sympy, units hbar=c=1) --")
    ser = sympy_exponential_series()
    print("  E/A =", ser)
    print("  ESTABLISHED target: -pi^2/720 =", float(EXACT))

    # ---- divergent-term structure: fit E/A(d) at fixed lam for each cutoff -----
    print("\n-- structure at fixed cutoff lam = 0.05: fit E/A(d) = A1 d + A0 + A_3 / d^3 over d in [1, 3] --")
    lam0 = mp.mpf("0.05")
    ds = [mp.mpf(1) + mp.mpf(k) / 4 for k in range(9)]
    for name, (Ff, rho, p, xmax) in CUTOFFS.items():
        Es = [energy_per_area(Ff, lam0, d=dd, p=p, xmax=xmax) for dd in ds]
        A = mp.matrix([[dd, 1, dd**-3, lam0**2 * dd**-5] for dd in ds])
        coef = mp.lu_solve(A.T * A, A.T * mp.matrix(Es))
        print(f"  {name:22s}: A1 = {mp.nstr(coef[0], 12)} (rho = {mp.nstr(rho(lam0), 12)}), "
              f"A0 (surface) = {mp.nstr(coef[1], 6)}, A_3 = {mp.nstr(coef[2], 10)}")
    # n = 0 miscounting
    print("\n-- effect of the n = 0 mode weight (exp cutoff, lam = 0.05, d = 1) --")
    Ff = F_exp
    for w0 in (0, 1, 2):
        E1 = energy_per_area(Ff, lam0, d=1, n0_weight=w0)
        E2 = energy_per_area(Ff, lam0, d=2, n0_weight=w0)
        # remove volume term; what is left is surface + Casimir
        r1 = E1 - 3 / (mp.pi**2 * lam0**4) * 1
        r2 = E2 - 3 / (mp.pi**2 * lam0**4) * 2
        print(f"  n0 weight {w0}: E/A - rho d at d=1: {mp.nstr(r1, 10)}, at d=2: {mp.nstr(r2, 10)};"
              f"  (w0-1)F(0)/2 = {mp.nstr((w0 - 1) * Ff(0, lam0) / 2, 10)}")

    # ---- convergence of the finite part with lam -------------------------------
    print("\n-- finite remainder R(lam) = E/A - rho(lam) d  (d = 1) --")
    lams = [mp.mpf(10) ** (-mp.mpf(k) / 8) for k in range(2, 21)]  # 0.56 ... 0.0032
    res = {}
    for name, (Ff, rho, p, xmax) in CUTOFFS.items():
        R = []
        for lam in lams:
            E = energy_per_area(Ff, lam, d=1, p=p, xmax=xmax)
            R.append(E - rho(lam))
        res[name] = R
        print(f"  {name}")
        for lam, r in zip(lams, R):
            if lam < 0.4:
                print(f"    lam/d = {float(lam):8.5f}   R d^3 = {mp.nstr(r, 16):>22s}   "
                      f"R/(-pi^2/720) - 1 = {mp.nstr(r / EXACT - 1, 4)}")
    # power law of the approach
    for name, R in res.items():
        x = np.log([float(l) for l in lams[-6:]])
        y = np.log([abs(float(r - EXACT)) for r in R[-6:]])
        slope = np.polyfit(x, y, 1)[0]
        print(f"  {name:22s}: |R - exact| ~ lam^{slope:.2f} (last 6 points)")

    # ---- figure ---------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    lx = np.array([float(l) for l in lams])
    for i, (name, R) in enumerate(res.items()):
        axes[0].plot(lx, [float(r) * 720 / np.pi**2 for r in R], "o-", ms=3, color=SERIES[i], label=name)
        err = np.array([abs(float(r - EXACT)) / (np.pi**2 / 720) for r in R])
        m = err > 1e-30
        axes[1].loglog(lx[m], err[m], "o-", ms=3, color=SERIES[i], label=name)
    axes[0].axhline(-1, color="#666666", lw=0.8, ls="--", label="−π²/720 (exact)")
    axes[0].set_xscale("log")
    axes[0].set_xlabel("cutoff length λ/d  (λ = c/ω_c)")
    axes[0].set_ylabel("[E/A − ρ(λ)·d] · d³ / (ħc·π²/720)")
    axes[0].set_title("Finite part after removing the volume term")
    axes[0].set_ylim(-1.6, 0.2)
    axes[0].legend()
    lref = np.array([3e-3, 0.3])
    axes[1].loglog(lref, 0.5 * lref**2, color="#999999", lw=0.8, ls=":", label="∝ λ² (guide)")
    axes[1].set_xlabel("cutoff length λ/d")
    axes[1].set_ylabel("relative deviation from −π²ħc/(720 d³)")
    axes[1].set_title("Convergence: cutoff value and shape drop out")
    axes[1].legend()
    fig.tight_layout()
    save(fig, "k2/sa2_plates_convergence.png")

    # SI numbers for d = 1 m
    EA = float(EXACT) * hbar * c
    print(f"\n(d) SI, d = 1 m: E/A = {EA:.4e} J/m^2,  P = -d(E/A)/dd = {3 * EA:.4e} Pa"
          f"  (= -pi^2 hbar c/(240 d^4))")


if __name__ == "__main__":
    main()
