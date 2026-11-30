"""K2.sa2 (c): the electromagnetic Casimir piston.

Geometry: a PEC rectangular tube of cross-section a x b (a = b = 1, the unit of length),
closed at x = 0 and x = L_tot, divided by a movable PEC plate (piston) at x.
Chamber 1 = box a x b x x, chamber 2 = box a x b x (L_tot - x).
Force on the piston F(x) = -d/dx [E1(x) + E2(L_tot - x)],  F > 0 pushes the piston
towards +x (away from the end wall at x = 0), F < 0 pulls it towards x = 0.
For x < L_tot/2, F < 0 therefore means "attracted to the nearer end wall".

Three independent routes (hbar = c = 1):
 (1) transverse-mode / Bessel series.  Waveguide modes with transverse wavenumber M:
     TE_x: (l, m) >= 0 not both 0, longitudinal p >= 1;  TM_x: l, m >= 1, p >= 0.
     For each M the x-dependent part of (1/2) sum_p omega_p is the 1D massive Casimir term
     E_C(M, x) = -(M / 2 pi) sum_j K_1(2 j M x) / j       (verified below against cutoff sums)
     -> F(x) = sum_modes [ -E_C'(M, x) + E_C'(M, L_tot - x) ],
        -E_C'(M, x) = (M^2/pi) sum_j K_1'(2 j M x)  < 0  (each mode pulls the piston to its wall).
     Absolutely convergent: no regularisation of the transverse sum needed.
 (2) -d/dx of the zeta-regularised box energies (Lukosz-type formula, Ewald Epstein zeta,
     casimir_lib.E_em_box), F = F_lone(x) - F_lone(L_tot - x),  F_lone(x) = -dE_fin(a,b,x)/dx.
 (3) brute-force cutoff mode sums over both chambers with exp and Gaussian cutoffs
     (finite L_tot = 4), extrapolated lam -> 0.
Run:  .venv/bin/python experiments/k2/sa2_casimir/casimir_piston.py
"""
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import kvp, kv

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import style, save, SERIES, c, hbar  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import casimir_lib as cl  # noqa: E402

mp.mp.dps = 30
A = B = 1.0


# ------------------------------------------------------------------------------
# transverse modes of the a x b PEC waveguide (TE + TM), grouped by M
# ------------------------------------------------------------------------------
def transverse_modes(Mmax):
    lmax = int(Mmax * A / np.pi) + 1
    mmax = int(Mmax * B / np.pi) + 1
    l, m = np.meshgrid(np.arange(lmax + 1), np.arange(mmax + 1), indexing="ij")
    w = np.where((l > 0) & (m > 0), 2, np.where((l > 0) ^ (m > 0), 1, 0)).ravel()
    q = (l**2 + m**2).ravel()            # a = b = 1: M^2 = pi^2 q
    keep = (w > 0) & (np.pi * np.sqrt(q) <= Mmax)
    qu, inv = np.unique(q[keep], return_inverse=True)
    wq = np.bincount(inv, weights=w[keep])
    return np.pi * np.sqrt(qu.astype(float)), wq


# ------------------------------------------------------------------------------
# route (1): Bessel series
# ------------------------------------------------------------------------------
def minus_dEC(M, x, zmax=80.0):
    """-dE_C/dx summed over j for arrays M (one x)."""
    out = np.zeros_like(M)
    jmax = int(zmax / (2 * M.min() * x)) + 2
    for j in range(1, jmax + 1):
        z = 2 * j * M * x
        ok = z < zmax
        out[ok] += M[ok]**2 / np.pi * kvp(1, z[ok])
    return out


def F_bessel(x, Ltot=np.inf):
    Mmax = 80.0 / (2 * min(x, Ltot - x))
    M, w = transverse_modes(Mmax)
    F = np.sum(w * minus_dEC(M, x))
    if np.isfinite(Ltot):
        F -= np.sum(w * minus_dEC(M, Ltot - x))
    return F


def E_bessel_part(x):
    """sum_modes E_C(M, x) (the exponentially-decaying, x-dependent part of one chamber)."""
    M, w = transverse_modes(80.0 / (2 * x))
    tot = 0.0
    jmax = int(80 / (2 * M.min() * x)) + 2
    for j in range(1, jmax + 1):
        z = 2 * j * M * x
        ok = z < 80
        tot += np.sum(w[ok] * (-(M[ok] / (2 * np.pi)) * kv(1, z[ok]) / j))
    return tot


# ------------------------------------------------------------------------------
# route (2): zeta-regularised lone-box energies (Ewald)
# ------------------------------------------------------------------------------
def F_lone(x):
    return -mp.diff(lambda t: cl.E_em_box(A, B, t), mp.mpf(x))


S2 = cl.epstein_ewald([A, B], 4)          # sum' (a^2 m1^2 + b^2 m2^2)^-2
SIGMA = A * B * S2 / (16 * mp.pi**2)       # lim_{y->inf} dE_fin/dy = -SIGMA


def F_zeta(x, Ltot=np.inf):
    if np.isfinite(Ltot):
        return F_lone(x) - F_lone(Ltot - x)
    return F_lone(x) - SIGMA


# ------------------------------------------------------------------------------
# route (3): brute-force cutoff sums
# ------------------------------------------------------------------------------
def chamber_pressure(y, lam, shape):
    """P(y) = -dE_chamber/dy with E = (1/2) sum_modes omega f(lam omega), longitudinal p >= 1
    (p = 0 TM modes have omega independent of y and drop out)."""
    wmax = 50.0 / lam if shape == "exp" else np.sqrt(56.0) / lam
    M, w = transverse_modes(wmax)
    K2 = M**2
    pmax = int(wmax * y / np.pi) + 1
    tot = np.longdouble(0)
    chunk = max(1, 4_000_000 // len(M))
    for p0 in range(1, pmax + 1, chunk):
        p = np.arange(p0, min(p0 + chunk, pmax + 1))
        k2 = (p * np.pi / y)**2
        om = np.sqrt(K2[None, :] + k2[:, None])
        if shape == "exp":
            h = (1 - lam * om) * np.exp(-lam * om)
        else:
            h = (1 - 2 * (lam * om)**2) * np.exp(-(lam * om)**2)
        tot += np.longdouble(np.sum(w[None, :] * h * k2[:, None] / (y * om)) / 2)
    return tot


def check_1d_massive(M=1.3, x=0.7):
    """E_C(M,x) vs exp-cutoff sum (1/2) sum_{n>=1} omega_n e^{-lam omega_n} - x b(lam) + M/4."""
    mp.mp.dps = 30
    M, x = mp.mpf(M), mp.mpf(x)
    EC = -(M / (2 * mp.pi)) * mp.nsum(lambda j: mp.besselk(1, 2 * j * M * x) / j, [1, mp.inf])
    rows = []
    for lam in (mp.mpf("0.05"), mp.mpf("0.02"), mp.mpf("0.01"), mp.mpf("0.005")):
        nmax = int(80 / lam * x / mp.pi) + 10
        s = mp.fsum(mp.sqrt(M**2 + (n * mp.pi / x)**2) * mp.e**(-lam * mp.sqrt(M**2 + (n * mp.pi / x)**2))
                    for n in range(1, nmax)) / 2
        b = mp.quad(lambda k: mp.sqrt(M**2 + k**2) * mp.e**(-lam * mp.sqrt(M**2 + k**2)), [0, 1, 10, 100, 1000, mp.inf]) \
            / (2 * mp.pi)
        rows.append((lam, s - x * b + M * mp.e**(-lam * M) / 4))
    return EC, rows


def main():
    style()
    print("=== (c) EM Casimir piston, cross-section a x b = 1 x 1 (units hbar c = 1, length a) ===")
    EC, rows = check_1d_massive()
    print(f"  1D massive Casimir check (M=1.3, x=0.7): Bessel E_C = {mp.nstr(EC, 14)}")
    for lam, v in rows:
        print(f"     exp cutoff lam={float(lam):6.3f}: sum - x*bulk + M/4 = {mp.nstr(v, 14)}"
              f"   diff {mp.nstr(v - EC, 3)}")

    # identity check between the two analytic routes for the energy of one box
    print("\n  box-energy identity  E_fin(1,1,x) = -SIGMA x + (pi/48)(1/a+1/b) + sum_modes E_C(M,x):")
    for x in (0.3, 1.0, 2.0):
        lhs = cl.E_em_box(A, B, x)
        rhs = -SIGMA * x + mp.pi / 48 * 2 + E_bessel_part(x)
        print(f"     x={x}: Ewald {mp.nstr(lhs, 14)}   Bessel {mp.nstr(rhs, 14)}   diff {mp.nstr(lhs - rhs, 3)}")
    print(f"  SIGMA = ab S2/(16 pi^2) = {mp.nstr(SIGMA, 12)} hbar c / a^2   (S2 = {mp.nstr(S2, 12)} = 4 zeta(2) G)")

    # ---------------- L_tot -> infinity table ----------------
    print("\n  L_tot -> infinity:")
    print("   x/a    F_bessel          F_zeta            F_PFA=-pi^2/(240x^4)   F/F_PFA   "
          "-pi^2/(240x^4)+pi/(48x^2)-SIGMA   lone box -dE_fin/dx")
    xs_tab = [0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0]
    table = []
    for x in xs_tab:
        fb = F_bessel(x)
        fz = float(F_zeta(x))
        fp = -np.pi**2 / (240 * x**4)
        fsx = fp + np.pi / (48 * x**2) - float(SIGMA)   # small-x form of the PISTON force
        fl = float(F_lone(x))
        table.append((x, fb, fz, fp, fl))
        print(f"   {x:4.2f}  {fb:+.10e}  {fz:+.10e}  {fp:+.6e}          {fb / fp:7.5f}   {fsx:+.6e}       {fl:+.6e}")
    xf = np.linspace(0.08, 3.2, 120)
    Fb = np.array([F_bessel(x) for x in xf])
    # dense curve of the lone-box finite-part force via the identity F_lone = SIGMA + F_bessel
    # (checked against the Ewald derivative at every table point above; Ewald is ~3 s per point)
    Fl = float(SIGMA) + Fb
    print("  max |F_lone(Ewald) - (SIGMA + F_bessel)| over the table:",
          f"{max(abs(r[4] - (float(SIGMA) + r[1])) for r in table):.1e}")
    sign_ok = bool(np.all(Fb < 0))
    print(f"  F_bessel < 0 for all {len(xf)} grid points x/a in [0.08, 3.2]: {sign_ok}")
    i0 = np.where(np.diff(np.sign(Fl)))[0]
    if len(i0):
        from scipy.optimize import brentq
        x0 = brentq(lambda t: float(SIGMA) + F_bessel(t), xf[i0[0]], xf[i0[0] + 1], xtol=1e-12)
        print(f"  check at the root: F_lone(Ewald) = {mp.nstr(F_lone(x0), 3)}")
        print(f"  lone-box finite-part 'force' changes sign at x/a = {mp.nstr(x0, 6)};"
              f" -> +SIGMA = +{mp.nstr(SIGMA, 6)} as x -> inf")
    fit = np.polyfit(xf[xf > 1.5], np.log(-Fb[xf > 1.5]), 1)
    print(f"  large-x decay: F ~ exp({fit[0]:.4f} x/a)   (2 pi = {2 * np.pi:.4f}; lowest TE10 mode M = pi/a)")

    # ---------------- brute-force cutoff check at finite L_tot ----------------
    Ltot = 4.0
    print(f"\n  brute-force cutoff sums, L_tot = {Ltot}:")
    xs_bf = [0.3, 0.5, 0.75, 1.0, 1.5]
    lams = {"exp": [0.14, 0.1, 0.07, 0.05, 0.035], "gauss": [0.05, 0.035, 0.025, 0.0175, 0.0125]}
    vol = {"exp": 3 / np.pi**2, "gauss": 1 / (4 * np.pi**2)}
    edge = {"exp": 1 / (4 * np.pi), "gauss": 1 / (8 * np.pi)}
    bf = {}
    for x in xs_bf:
        fz = float(F_zeta(x, Ltot))
        fbs = F_bessel(x, Ltot)
        print(f"   x = {x}: analytic F = {fz:+.10e} (zeta), {fbs:+.10e} (Bessel)")
        for shape in ("exp", "gauss"):
            Fl_list, lone_list = [], []
            for lam in lams[shape]:
                P1 = chamber_pressure(x, lam, shape)
                P2 = chamber_pressure(Ltot - x, lam, shape)
                Fl_list.append(float(P1 - P2))
                # lone chamber: remove volume and edge terms by hand -> should approach F_lone(x)
                lone_list.append(float(P1 + np.longdouble(vol[shape] * A * B / lam**4)
                                       - np.longdouble(edge[shape] / lam**2)))
                if lam == lams[shape][-1]:
                    big = float(P1)
            lam_a = np.array(lams[shape])
            co = np.polyfit(lam_a**2, Fl_list, 2)
            co_l = np.polyfit(lam_a**2, lone_list, 2)
            bf[(x, shape)] = (lam_a, np.array(Fl_list), co[-1], fz)
            print(f"     {shape:5s}: F_lam = " + ", ".join(f"{v:+.5e}" for v in Fl_list)
                  + f"  (lam = {lams[shape]})")
            print(f"            extrapolated lam->0: {co[-1]:+.6e}  rel. diff to analytic {co[-1] / fz - 1:+.1e};"
                  f"  single chamber P1 at smallest lam = {big:+.4e}")
            print(f"            lone chamber P1 + vol - edge -> {co_l[-1]:+.6e}  vs F_lone(x) = {float(F_lone(x)):+.6e}")

    # ---------------- figures ----------------
    fig, ax = plt.subplots(figsize=(6.6, 4.1))
    fp = -np.pi**2 / (240 * xf**4)
    ax.plot(xf, Fb / fp, color=SERIES[0], label="piston: F / F_plates  (exact, L_tot → ∞)")
    ax.plot(xf, Fl / fp, color=SERIES[1], ls="--", label="lone box: (−dE_fin/dx) / F_plates")
    ax.plot(xf, (fp + np.pi / (48 * xf**2) - float(SIGMA)) / fp, color="#999999", ls=":", lw=1,
            label="1 − (5/π)(x/a)² + 0.928 (x/a)⁴  (small-x form)")
    for i, (shape, mk) in enumerate((("exp", "o"), ("gauss", "s"))):
        pts = [(x, bf[(x, shape)][2]) for x in xs_bf if x < Ltot / 2]
        # brute-force points are at L_tot = 4: correct to L_tot = inf with the exact far-chamber term
        xx = np.array([p[0] for p in pts])
        corr = np.array([F_bessel(x) - F_bessel(x, Ltot) for x in xx])
        ax.plot(xx, (np.array([p[1] for p in pts]) + corr) / (-np.pi**2 / (240 * xx**4)), mk,
                color=SERIES[2 + i], ms=5, label=f"brute-force {shape} cutoff, λ→0")
    ax.axhline(0, color="#c2c2c2", lw=0.8)
    ax.set_xlabel("piston distance from the nearer end wall  x/a")
    ax.set_ylabel("force / parallel-plate force  −π²ħc·ab/(240x⁴)")
    ax.set_title("Casimir piston (1 m × 1 m PEC tube): always attracted")
    ax.set_ylim(-1.6, 1.15)
    ax.legend(loc="lower left")
    fig.tight_layout()
    save(fig, "k2/sa2_piston_ratio.png")

    fig, ax = plt.subplots(figsize=(6.6, 4.1))
    ax.semilogy(xf, -Fb, color=SERIES[0], label="piston −F(x)  (attractive, exact)")
    ax.semilogy(xf, np.pi**2 / (240 * xf**4), color="#999999", ls=":", label="plates π²/(240x⁴)")
    ax.semilogy(xf, np.abs(Fl), color=SERIES[1], ls="--", label="|lone-box −dE_fin/dx|  (sign flips)")
    ax.set_xlabel("x/a")
    ax.set_ylabel("|force|   [ħc/a²]   (×3.16e-26 N for a = 1 m)")
    ax.set_title("Piston force magnitude")
    ax.legend()
    fig.tight_layout()
    save(fig, "k2/sa2_piston_force.png")

    print("\n=== (d) SI, a = b = 1 m, L_tot -> inf ===")
    hc = hbar * c
    for x, fb, fz, fp, fl in table:
        if x in (0.1, 0.5, 1.0, 2.0, 3.0):
            print(f"  x = {x:4.2f} m: F = {fb * hc:+.4e} N   (plates same area: {fp * hc:+.4e} N;"
                  f" lone-box finite part: {fl * hc:+.4e} N)")


if __name__ == "__main__":
    main()
