"""K5.sa2 / A3 - electromagnetic self-fields of a charged light-speed ring.

Ring: radius R = R_pi = hbar/(2 m_e c), charge e spread uniformly, circulating at speed c
=> current I = e c / (2 pi R). Thin wire of radius a_w (charge/current on the wire surface).

Closed forms (thin-wire limit a_w << R; textbook thin-loop results, e.g. Jackson / Landau-Lifshitz
"Electrodynamics of Continuous Media" for the inductance mu0 R [ln(8R/a) - 2] of surface current):
   U_E = q^2 ln(8R/a) / (8 pi^2 eps0 R)                 (charged thin torus, C = 4 pi^2 eps0 R/ln(8R/a))
   U_B = (1/2) L_ind I^2,  L_ind = mu0 R [ln(8R/a) - 2]
   L_f = eps0 int r x (E x B) d^3x = q Phi / (2 pi) = q L_ind I / (2 pi)    (Phi = self flux)
In units of m_e c^2 and hbar/2 at R = R_pi, v = c  (q^2/(4 pi eps0) = alpha hbar c):
   U_E/mc^2 = (alpha/pi) ln(8R/a),  U_B/mc^2 = (alpha/pi)(ln(8R/a) - 2),
   L_f/(hbar/2) = (2 alpha/pi)(ln(8R/a) - 2)  = 2 U_B/mc^2.
The script checks all three by direct quadrature of the line-source fields outside the tube
s > a_w (elliptic-integral fields, themselves checked against brute-force Biot-Savart/Coulomb).

Run from project root:  .venv/bin/python experiments/k5/rings/a3_self_fields.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.special import ellipe, ellipkm1

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import SERIES, alpha, c, e, eps0, hbar, m_e, mu0, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

R_PI = hbar / (2 * m_e * c)


def ring_fields(rho, z, R, q, I):
    """E (from uniform charge q) and B (from current I) of a thin ring of radius R; SI.
    Returns E_rho, E_z, B_rho, B_z."""
    P2 = (R + rho)**2 + z**2
    D2 = (R - rho)**2 + z**2
    m1 = D2 / P2                      # = 1 - m, with m = 4 R rho / P2 (avoids m > 1 by rounding)
    K, Ee = ellipkm1(m1), ellipe(1 - m1)
    P = np.sqrt(P2)
    kq = q / (4 * np.pi * eps0)
    Ez = kq * (2 / np.pi) * z * Ee / (D2 * P)
    Erho = kq / (np.pi * rho * P) * (K - (R**2 - rho**2 + z**2) / D2 * Ee)
    kb = mu0 * I / (2 * np.pi)
    Bz = kb / P * (K + (R**2 - rho**2 - z**2) / D2 * Ee)
    Brho = kb * z / (rho * P) * (-K + (R**2 + rho**2 + z**2) / D2 * Ee)
    return Erho, Ez, Brho, Bz


def brute_fields(rho, z, R, q, I, n=200000):
    ph = (np.arange(n) + 0.5) * 2 * np.pi / n
    src = np.stack([R * np.cos(ph), R * np.sin(ph), np.zeros(n)], 1)
    dl = np.stack([-np.sin(ph), np.cos(ph), np.zeros(n)], 1) * R * 2 * np.pi / n
    p = np.array([rho, 0.0, z])
    d = p - src
    r3 = np.linalg.norm(d, axis=1)**3
    E = (q / n) / (4 * np.pi * eps0) * np.sum(d / r3[:, None], 0)
    B = mu0 * I / (4 * np.pi) * np.sum(np.cross(dl, d) / r3[:, None], 0)
    return E[0], E[2], B[0], B[2]


def gl(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def self_quantities(R, aw, q, I, s_max_fac=1e4, nt=160, nth=256):
    """Quadrature outside the tube s > aw, s measured from the wire centre (R, 0)."""
    edges = [np.log(aw), np.log(0.5 * R), np.log(0.999 * R), np.log(1.001 * R), np.log(2 * R),
             np.log(20 * R), np.log(s_max_fac * R)]
    UE = UB = LF = 0.0
    for t0, t1 in zip(edges[:-1], edges[1:]):
        if t1 <= t0:
            continue
        ts, wt = gl(t0, t1, nt)
        for t, w_t in zip(ts, wt):
            s = np.exp(t)
            thb = np.pi if s <= R else np.arccos(-R / s)
            th, wth = gl(-thb, thb, nth)
            rho = R + s * np.cos(th)
            z = s * np.sin(th)
            Er, Ez, Br, Bz = ring_fields(rho, z, R, q, I)
            dV = 2 * np.pi * rho * s * (s * w_t) * wth      # ds = s dt
            UE += np.sum(0.5 * eps0 * (Er**2 + Ez**2) * dV)
            UB += np.sum((Br**2 + Bz**2) / (2 * mu0) * dV)
            LF += np.sum(eps0 * rho * (Ez * Br - Er * Bz) * dV)
    UE += q**2 / (8 * np.pi * eps0 * s_max_fac * R)        # Coulomb tail beyond s_max
    return UE, UB, LF


def closed_forms(R, aw, q, I):
    lg = np.log(8 * R / aw)
    Lind = mu0 * R * (lg - 2)
    return q**2 * lg / (8 * np.pi**2 * eps0 * R), 0.5 * Lind * I**2, q * Lind * I / (2 * np.pi)


def main():
    style()
    print("=" * 78)
    print("A3  EM self-fields of a charged ring, R = R_pi, charge e, speed c")
    print("=" * 78)
    R, q = R_PI, e
    I = q * c / (2 * np.pi * R)
    print(f"  R_pi = {R:.5e} m, I = e c/(2 pi R) = {I:.4f} A")
    # 1) field formulas vs brute force
    worst = 0
    for rho, z in [(0.3 * R, 0.2 * R), (1.4 * R, -0.5 * R), (0.97 * R, 0.05 * R), (3 * R, 2 * R)]:
        a = np.array(ring_fields(np.array(rho), np.array(z), R, q, I))
        b = np.array(brute_fields(rho, z, R, q, I))
        worst = max(worst, np.max(np.abs(a - b) / np.max(np.abs(b))))
    print(f"  elliptic-integral fields vs brute-force sum: max rel. diff = {worst:.1e}")
    # 2) quadrature vs closed forms
    mc2, hb2 = m_e * c**2, hbar / 2
    rows = []
    print(f"\n  {'a_w/R':>10s} {'ln(8R/a)':>9s} | {'U_E/mc2':>9s} {'(th)':>9s} | {'U_B/mc2':>9s}"
          f" {'(th)':>9s} | {'L_f/(hb/2)':>10s} {'(th)':>9s}")
    for aw_rel in (1e-2, 1e-3, 1e-5, 1e-8):
        aw = aw_rel * R
        UE, UB, LF = self_quantities(R, aw, q, I)
        tUE, tUB, tLF = closed_forms(R, aw, q, I)
        rows.append((np.log(8 * R / aw), UE / mc2, UB / mc2, LF / hb2))
        print(f"  {aw_rel:10.0e} {np.log(8/aw_rel):9.3f} | {UE/mc2:9.6f} {tUE/mc2:9.6f} | "
              f"{UB/mc2:9.6f} {tUB/mc2:9.6f} | {LF/hb2:10.6f} {tLF/hb2:9.6f}")
    print("  (th) = closed forms; residual differences are O(a_w/R) thin-wire corrections.")
    # 3) physically motivated wire radii (closed forms)
    r_e = alpha * hbar / (m_e * c)                 # classical electron radius
    l_P = 1.616255e-35
    print("\n  closed forms at R = R_pi for named wire radii:")
    for name, aw in [("a = R/10", R / 10), ("a = r_e (classical radius)", r_e),
                     ("a = 1e-3 fm", 1e-18), ("a = Planck length", l_P)]:
        tUE, tUB, tLF = closed_forms(R, aw, q, I)
        print(f"    {name:28s} ln(8R/a)={np.log(8*R/aw):6.2f}: U_E={tUE/mc2:.4f} mc2,"
              f" U_B={tUB/mc2:.4f} mc2, L_f={tLF/hb2:.4f} (hbar/2)")
    lg_needed = np.pi / (2 * alpha) + 2
    print(f"\n  L_f = hbar/2 (i.e. field doubles the spin) needs ln(8R/a) = pi/(2 alpha) + 2 = "
          f"{lg_needed:.1f}  ->  a = 8R e^-{lg_needed:.0f} = {8*R*np.exp(-lg_needed):.1e} m"
          f"  (Planck length {l_P:.1e} m)")
    print(f"  U_E - U_B = q^2/(4 pi^2 eps0 R) = (2 alpha/pi) mc^2 at R_pi, independent of a_w:"
          f" {2*alpha/np.pi:.6f} mc^2")
    print("  Accounting with fields but WITHOUT any binder: energy E = E_c + U_E + U_B, L = E_c R/c")
    print("  + L_f, mu = q c R/2  =>  g = E/(E - U_E + U_B) = 1/(1 - 2 alpha/pi) at fixed E = mc^2:")
    print(f"     g = {1/(1-2*alpha/np.pi):.6f}  (an O(alpha) shift, ~4x the Schwinger alpha/2pi ="
          f" {alpha/(2*np.pi):.6f}; different mechanism, not a match)")

    # figure: field quantities vs log(8R/a)
    lg = np.linspace(0, 60, 200)
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.plot(lg, alpha / np.pi * lg, color=SERIES[0], label="Coulomb energy U_E / m_e c²")
    ax.plot(lg, alpha / np.pi * (lg - 2), color=SERIES[1], label="magnetic energy U_B / m_e c²")
    ax.plot(lg, 2 * alpha / np.pi * (lg - 2), color=SERIES[2],
            label="field angular momentum L_f / (ħ/2)")
    rows = np.array(rows)
    ax.plot(rows[:, 0], rows[:, 1], "o", color=SERIES[0], ms=5)
    ax.plot(rows[:, 0], rows[:, 2], "s", color=SERIES[1], ms=5)
    ax.plot(rows[:, 0], rows[:, 3], "^", color=SERIES[2], ms=5, label="direct field quadrature")
    for name, aw in [("r_e", r_e), ("Planck length", l_P)]:
        x = np.log(8 * R / aw)
        ax.axvline(x, color="#999999", lw=0.8, ls=":")
        ax.annotate(f"wire radius = {name}", (x, 0.155), rotation=90, fontsize=7, color="#666666",
                    xytext=(3, 0), textcoords="offset points", va="bottom", ha="left")
    ax.set_xlabel("ln(8R / wire radius)    (R = ħ/(2m_e c), charge e moving at c)")
    ax.set_ylabel("fraction of m_e c²  or of ħ/2")
    ax.set_ylim(0, 0.3)
    ax.set_title("Self-fields of the π ring grow only logarithmically: O(α·ln), far from 100%")
    ax.legend(loc="upper left")
    fig.tight_layout()
    save(fig, "k5/rings_self_fields.png")


if __name__ == "__main__":
    main()
