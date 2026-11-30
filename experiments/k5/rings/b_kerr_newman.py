"""K5.sa2 / B1 + B2 - Kerr-Newman (KN): units, electron numbers, and the flat-space source.

B1  Gaussian/geometrized (G = c = 1): a = J/M, mu = Q a.   SI: a = J/(M c), mu = Q a c.
    g = 2 M mu/(Q J) = 2 in both.  Electron: a = hbar/(2 m_e c) = R_pi, mu = mu_B exactly.
B2  G -> 0: the Appell / "magic" field  F = E + iB = Q (r - i a z^)/[(r - i a z^)^2]^{3/2}
    (Gaussian, c = 1).  With the principal square root (Re >= 0) the branch cut is the disk
    z = 0, rho < a.  Jumps across the disk give the equivalent source:
       sigma = -Q a / (2 pi (a^2 - rho^2)^{3/2})         (NEGATIVE for Q > 0)
       K     = -c Q rho / (2 pi (a^2 - rho^2)^{3/2}) phi^  =>  K/sigma = (c rho/a) phi^ (rigid, Omega = c/a)
    plus a singular rim ring with +infinite charge moving at c (disk charge inside rho_1:
    Q(1 - a/s_1), s_1 = sqrt(a^2 - rho_1^2); rim must hold Q a/s_1 -> +inf).
    Checked numerically: jumps, Gauss/Ampere loops around the rim, far-field dipole.

Run from project root:  .venv/bin/python experiments/k5/rings/b_kerr_newman.py
"""
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.physics import units as u

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import SERIES, c, e, eps0, hbar, m_e, mu_B, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

G_N = 6.67430e-11            # CODATA 2018 Newton constant, m^3 kg^-1 s^-2


def b1():
    print("=" * 78)
    print("B1  Kerr-Newman parameters: units and electron numbers")
    print("=" * 78)
    M, J, Q, cc = sp.symbols("M J Q c", positive=True)
    a_SI = J / (M * cc)
    mu_SI = Q * a_SI * cc
    g = sp.simplify(2 * M * mu_SI / (Q * J))
    print("  SI: a = J/(M c), mu = Q a c  =>  g = 2 M mu/(Q J) =", g)
    dim_a = u.convert_to(u.joule * u.second / (u.kilogram * u.meter / u.second), [u.meter])
    dim_mu = u.convert_to(u.coulomb * u.meter * u.meter / u.second, [u.ampere, u.meter])
    print(f"  dimensions: [a] = J s /(kg m/s) = {dim_a};  [Q a c] = C m m/s = {dim_mu} (A m^2, a magnetic moment)")
    # Gaussian check with cgs numbers: mu = Q a (statC * cm = erg/G); 1 erg/G = 1e-3 J/T
    e_esu = e * c * 10        # statC  (1 C = 2997924580 statC = c[m/s]*10)
    a_cm = hbar / (2 * m_e * c) * 100
    mu_gauss = e_esu * a_cm
    print(f"  Gaussian: mu = Q a = {e_esu:.5e} statC x {a_cm:.5e} cm = {mu_gauss:.5e} erg/G"
          f" = {mu_gauss*1e-3:.5e} J/T;  mu_B = {mu_B:.5e} J/T")
    a = hbar / (2 * m_e * c)
    print(f"  electron (J = hbar/2): a = hbar/(2 m_e c) = {a:.6e} m  (= R_pi exactly; ratio {a/(hbar/(2*m_e*c)):.1f})")
    print(f"  mu = e a c = {e*a*c:.6e} J/T = {e*a*c/mu_B:.6f} mu_B  -> g = 2 exactly (no 0.116% anomaly)")
    rg = G_N * m_e / c**2
    rQ = np.sqrt(G_N * e**2 / (4 * np.pi * eps0 * c**4))
    print(f"  G M/c^2 = {rg:.4e} m;  charge length sqrt(G Q^2/(4 pi eps0 c^4)) = {rQ:.4e} m")
    print(f"  horizon needs (GM/c^2)^2 >= a^2 + r_Q^2:  a/(GM/c^2) = {a/rg:.3e},  r_Q/(GM/c^2) = {rQ/rg:.3e}")
    print(f"  (a^2 + r_Q^2)/(GM/c^2)^2 = {(a**2+rQ**2)/rg**2:.3e}  -> naked ring singularity by ~88 orders")
    print("  Even a = 0 would be naked: r_Q > GM/c^2 by a factor %.2e (charge alone over-extremal)." % (rQ / rg))


def F_appell(rho, z, a=1.0, Q=1.0):
    """E + iB (Gaussian, c = 1) of the complex-shifted point charge, principal branch.
    Returns complex (F_rho, F_z)."""
    w = rho**2 + (z - 1j * a)**2
    Rt = np.sqrt(w + 0j)                 # principal branch, Re >= 0; cut where w < 0 (the disk)
    R3 = Rt**3
    return Q * rho / R3, Q * (z - 1j * a) / R3


def b2():
    print("\n" + "=" * 78)
    print("B2  flat-space KN (Appell) field and its equivalent source on the disk rho < a")
    print("=" * 78)
    a, Q = 1.0, 1.0
    # far field: monopole Q and magnetic dipole Q a along z
    zf = 1e3
    Fr, Fz = F_appell(np.array(0.0), np.array(zf))
    print(f"  far field on axis z={zf:g}a: E_z z^2 = {Fz.real*zf**2:.6f} (Q),"
          f" B_z z^3/2 = {Fz.imag*zf**3/2:.6f} (mu = Q a)")
    # jumps across the disk
    rho = np.linspace(0.02, 0.98, 25)
    eps = 1e-9
    Fr_p, Fz_p = F_appell(rho, +eps)
    Fr_m, Fz_m = F_appell(rho, -eps)
    sigma_num = (Fz_p.real - Fz_m.real) / (4 * np.pi)          # Gauss: 4 pi sigma = jump of E_z
    K_num = (Fr_p.imag - Fr_m.imag) / (4 * np.pi)               # 4 pi K = z^ x (B+ - B-), z^ x rho^ = phi^
    s = np.sqrt(a**2 - rho**2)
    sigma_th = -Q * a / (2 * np.pi * s**3)
    K_th = -Q * rho / (2 * np.pi * s**3)
    print(f"  max rel. error, sigma: {np.max(np.abs(sigma_num/sigma_th-1)):.1e};"
          f"  K_phi: {np.max(np.abs(K_num/K_th-1)):.1e}")
    v = K_num / sigma_num
    print(f"  local speed K/sigma vs rho/a: max |v - rho/a| = {np.max(np.abs(v - rho/a)):.1e}  (rigid, Omega = c/a)")
    print(f"  sign of sigma on the disk: all negative = {bool(np.all(sigma_num < 0))};"
          f" tangential E and normal B continuous: {np.max(np.abs(Fr_p.real-Fr_m.real)):.1e},"
          f" {np.max(np.abs(Fz_p.imag-Fz_m.imag)):.1e}")
    # rim: flux and circulation through a small torus of tube radius d around (a, 0)
    print("  rim (tube radius d around rho=a, z=0): Gauss charge and Ampere current enclosed")
    xg, wg = np.polynomial.legendre.leggauss(4000)
    psi = np.pi * xg                                  # (-pi, pi), cut at psi = +-pi (inner side)
    wpsi = np.pi * wg
    rows = []
    for d in (1e-1, 1e-2, 1e-3, 1e-4):
        rr = a + d * np.cos(psi)
        zz = d * np.sin(psi)
        Fr, Fz = F_appell(rr, zz)
        flux = np.sum((Fr.real * np.cos(psi) + Fz.real * np.sin(psi)) * 2 * np.pi * rr * d * wpsi)
        q_enc = flux / (4 * np.pi)
        circ = np.sum((-Fr.imag * np.sin(psi) + Fz.imag * np.cos(psi)) * d * wpsi)
        I_enc = -circ / (4 * np.pi)                   # loop normal (rho^ x z^) = -phi^; I along +phi^
        s1 = np.sqrt(a**2 - (a - d)**2)
        rows.append((d, q_enc, Q * a / s1, I_enc, 2 * np.pi * a * I_enc / q_enc))
        print(f"    d={d:7.0e}a: q_enc = {q_enc:12.5f} (pred Q a/s1 = {Q*a/s1:12.5f}),"
              f" I_enc = {I_enc:10.5f},  v_eff = 2 pi a I/q = {2*np.pi*a*I_enc/q_enc:.5f} c")
    # moment partition (closed form, checked with sympy)
    rr_, aa, QQ, r1 = sp.symbols("rho a Q rho_1", positive=True)
    s_ = sp.sqrt(aa**2 - rr_**2)
    mu_disk = sp.simplify(sp.integrate(rr_ * (-QQ * rr_ / (2 * sp.pi * s_**3)) * 2 * sp.pi * rr_, (rr_, 0, r1)) / 2)
    q_disk = sp.simplify(sp.integrate((-QQ * aa / (2 * sp.pi * s_**3)) * 2 * sp.pi * rr_, (rr_, 0, r1)))
    print("  disk charge inside rho_1:", sp.simplify(q_disk), ";  disk moment inside rho_1:", mu_disk)
    s1 = sp.sqrt(aa**2 - r1**2)
    q_rim = QQ - q_disk
    mu_rim = q_rim * aa / 2                                           # rim charge moving at c on radius a
    tot = sp.limit(sp.simplify(mu_disk + mu_rim).subs(r1, sp.sqrt(aa**2 - sp.Symbol('t', positive=True)**2)),
                   sp.Symbol('t', positive=True), 0)
    print("  rim charge Q - q_disk =", sp.simplify(q_rim), "(-> +inf);  total moment (rim at c) as rho_1 -> a:", tot)
    # field energy near the rim diverges like 1/d
    print("  EM energy outside a tube of radius d around the rim:")
    for d in (1e-1, 1e-2, 1e-3):
        t, wt = np.polynomial.legendre.leggauss(400)
        lo, hi = np.log(d), np.log(0.5)
        tt = 0.5 * (hi - lo) * t + 0.5 * (hi + lo)
        wtt = 0.5 * (hi - lo) * wt
        Eint = 0.0
        for tv, wv in zip(tt, wtt):
            r_ = np.exp(tv)
            rr = a + r_ * np.cos(psi)
            zz = r_ * np.sin(psi)
            Fr, Fz = F_appell(rr, zz)
            dens = (np.abs(Fr)**2 + np.abs(Fz)**2) / (8 * np.pi)
            Eint += np.sum(dens * 2 * np.pi * rr * r_ * wpsi) * r_ * wv
        print(f"    d={d:6.0e}a: energy in d<dist<a/2 = {Eint:10.4f} Q^2/a   (x d = {Eint*d:.4f})")
    return rho, sigma_num, sigma_th, v, np.array(rows)


def figure(rho, sigma_num, sigma_th, v):
    style()
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    rr = np.linspace(0, 0.995, 400)
    s = np.sqrt(1 - rr**2)
    ax = axs[0]
    ax.plot(rr, 1 / (2 * np.pi * s**3), color=SERIES[0], label="closed form  Qa / [2π (a²−ρ²)^1.5]  (+ singular positive rim ring)")
    ax.plot(rho, -sigma_num, "o", color=SERIES[1], ms=4, label="numerical jump of E_z across the disk")
    ax.set_yscale("log")
    ax.set_xlabel("ρ / a")
    ax.set_ylabel("−σ  in units of Q/a²   (σ < 0 everywhere)")
    ax.set_title("Disk charge is NEGATIVE and diverges at the rim")
    ax.legend(loc="upper left")
    ax = axs[1]
    ax.plot(rr, rr, color=SERIES[0], label="closed form  K/σ = cρ/a  (rigid, Ω = c/a)")
    ax.plot(rho, v, "o", color=SERIES[1], ms=4, label="numerical |K| / |σ|")
    ax.axhline(1, color="#666666", lw=0.8, ls=":")
    ax.set_xlabel("ρ / a")
    ax.set_ylabel("local charge speed  |K| / (c|σ|)")
    ax.set_title("Source speed reaches c only at the rim (not superluminal)")
    ax.set_ylim(0, 1.1)
    ax.legend(loc="upper left")
    fig.suptitle("Kerr–Newman with G → 0 (Appell 'magic' field): equivalent source on the disk ρ < a = ħ/(2m_e c)",
                 fontsize=10)
    fig.tight_layout()
    save(fig, "k5/rings_kn_disk_source.png")


if __name__ == "__main__":
    b1()
    rho, sn, st, v, rows = b2()
    figure(rho, sn, st, v)
