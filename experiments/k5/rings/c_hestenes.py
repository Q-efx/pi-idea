"""K5.sa2 / C2 - reconstruct a Hestenes-type zitterbewegung (ZB) ring and compute L, mu, g.

Model (Hestenes, Found. Phys. 20, 1213 (1990), eqs. 1, 2, 66-70 as read): the charge moves on a
light-like helix; in the rest frame of the helix axis it circulates at speed c with angular
frequency omega_0 = 2 m c^2/hbar on radius r_0 = c/omega_0 = hbar/(2 m c); spin S = m omega_0 r_0^2.

Kinematic bookkeeping (point charge e on the circle, current I = e f, f = omega/(2 pi)):
    L  = p r  with circulating momentum p
    mu = I pi r^2 = e omega r^2 / 2 = e v r / 2
Run from project root:  .venv/bin/python experiments/k5/rings/c_hestenes.py
"""
import sys
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import c, e, hbar, m_e, mu_B  # noqa: E402


def main():
    print("=" * 78)
    print("C2  Hestenes-type ZB ring: what the kinematics gives")
    print("=" * 78)
    m, cc, hb, q = sp.symbols("m c hbar e", positive=True)
    muB = q * hb / (2 * m)
    cases = {
        "ZB: omega = 2mc^2/hbar, r = c/omega (= hbar/2mc), p = mc": (2 * m * cc**2 / hb, None, m * cc),
        "de Broglie omega = mc^2/hbar, light speed (r = hbar/mc), p = mc": (m * cc**2 / hb, None, m * cc),
        "de Broglie omega, SAME radius hbar/2mc (v = c/2), p = m v": (m * cc**2 / hb, hb / (2 * m * cc), None),
        "de Broglie omega, r = hbar/mc, half the energy circulating (p = mc/2)": (m * cc**2 / hb, None, m * cc / 2),
    }
    for name, (w, r, p) in cases.items():
        r = cc / w if r is None else r
        v = w * r
        p = m * v if p is None else p
        f = w / (2 * sp.pi)
        I = q * f
        mu = sp.simplify(I * sp.pi * r**2)
        L = sp.simplify(p * r)
        g = sp.simplify(2 * m * mu / (q * L))
        print(f"  {name}")
        print(f"      r = {sp.simplify(r)}, v = {sp.simplify(v)}, I = e f = {sp.simplify(I)}")
        print(f"      L = {L} = {sp.simplify(L/hb)} hbar;  mu = {sp.simplify(mu/muB)} mu_B;  g = {g}")
    print("\n  The two requirements on a light-speed circle (v = c, r = c/omega):")
    w = sp.symbols("omega", positive=True)
    w_L = sp.solve(sp.Eq(m * cc * cc / w, hb / 2), w)[0]          # L = m c r = hbar/2
    w_mu = sp.solve(sp.Eq(q * cc**2 / (2 * w), muB), w)[0]        # mu = e c r/2 = mu_B
    print(f"    L = m c r = hbar/2  needs omega = {w_L};   mu = e c r/2 = mu_B needs omega = {w_mu}")
    print(f"    ratio = {sp.simplify(w_L / w_mu)}: the ZB frequency is twice the de Broglie frequency, and")
    print("    that factor 2 is exactly the g-gap. I = e*omega/2pi always counts ONE charge passage per")
    print("    orbit, so the bare kinematics gives g = 1 at either frequency.")
    print("    g = 2 needs an extra assumption: e.g. define the moment as (e/m) S (Hestenes 2008, eq. 141),")
    print("    or let only half the energy circulate (binder, see a4) at r = hbar/mc.")
    r0 = hbar / (2 * m_e * c)
    w0 = 2 * m_e * c**2 / hbar
    print(f"\n  numbers: r0 = {r0:.5e} m, omega0 = {w0:.4e} s^-1 (Hestenes eq. 1 quotes 1.6e21 s^-1),"
          f" I = {e*w0/(2*3.141592653589793):.3f} A,")
    print(f"           mu = e omega0 r0^2/2 = {e*w0*r0**2/2/mu_B:.6f} mu_B,  L = m c r0 = {m_e*c*r0/hbar:.6f} hbar")


if __name__ == "__main__":
    main()
