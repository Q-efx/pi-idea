"""K8.sa1 / A3: semiclassical rotating Nambu-Goto strings - E, J, mu and g for different charge placements.

Classical, flat space, tension T (= energy per length at rest), c kept explicit. Cases:
 (1) open string rotating rigidly as a rod of half-length l: endpoints move at c (free ends of a
     Nambu-Goto string); E = pi T l, J = pi T l^2/(2c)  ->  J = E^2/(2 pi T c)   (leading Regge, alpha' E^2)
     (a) charge q split between the two endpoints (Chan-Paton-like)       -> g = 2
     (b) charge proportional to energy along the rod                       -> g = 1   (K5 claim 12)
 (2) closed folded string (two coincident rods): E = 2 pi T l, J = pi T l^2/c, J = E^2/(4 pi T c);
     charge proportional to energy (uniform per sigma in conformal gauge)  -> g = 1
 (3) circular closed loop: a Nambu-Goto circle cannot rotate about its own axis (tangential motion is
     not physical); with a null ("chiral") current u_n per length it is static if u_n = T
     (the chiral vorton; K5's string-binder toy): E = 4 pi R T, J = 2 pi R^2 T / c,
     charge on the null current                                            -> g = 2
Run from the project root:  .venv/bin/python experiments/k8/sa1_a3_strings.py
"""
from pathlib import Path

import sympy as sp

LOG = []


def out(s=""):
    print(s)
    LOG.append(s)


def main():
    T, l, c, q, R, m, hb = sp.symbols("T l c q R m hbar", positive=True)
    t = sp.symbols("t", real=True)
    # rod point at radius s = l sin t (|t| < pi/2): speed v = c sin t, gamma = 1/cos t, ds = l cos t dt
    s_, v, gam, ds = l * sp.sin(t), c * sp.sin(t), 1 / sp.cos(t), l * sp.cos(t)
    lim = (t, -sp.pi / 2, sp.pi / 2)
    out("=" * 80)
    out("A3 semiclassics: rotating Nambu-Goto strings")
    out("=" * 80)
    # (1) open rod
    E1 = sp.simplify(sp.integrate(sp.simplify(T * gam * ds), lim))
    J1 = sp.simplify(sp.integrate(sp.simplify(T * gam * v * s_ / c**2 * ds), lim))
    out(f"(1) open rotating rod: E = {E1},  J = {J1},  J = E^2/(2 pi T c): "
        f"{sp.simplify(J1 - E1**2 / (2 * sp.pi * T * c)) == 0}")
    mu_ends = q * c * l / 2                                        # both ends circulate at speed c, radius l
    g_ends = sp.simplify(2 * (E1 / c**2) * mu_ends / (q * J1))
    out(f"    (a) charge at the light-speed endpoints: mu = q c l/2,  g = {g_ends}")
    # charge proportional to energy: lambda_q ds = q T gam ds / E1 ; current = lambda_q v; mu = 1/2 int s dI
    mu_E = sp.simplify(sp.integrate(sp.simplify((q * T * gam / E1) * v * s_ / 2 * ds), lim))
    g_E = sp.simplify(2 * (E1 / c**2) * mu_E / (q * J1))
    out(f"    (b) charge proportional to energy:  mu = {mu_E},  g = {g_E}")
    # (2) closed folded string
    E2, J2 = 2 * E1, 2 * J1
    mu2 = 2 * sp.integrate(sp.simplify((q * T * gam / E2) * v * s_ / 2 * ds), lim)
    out(f"(2) closed folded string: E = {sp.simplify(E2)}, J = {sp.simplify(J2)}, J = E^2/(4 pi T c): "
        f"{sp.simplify(J2 - E2**2 / (4 * sp.pi * T * c)) == 0};  charge ~ energy: g = "
        f"{sp.simplify(2 * (E2 / c**2) * mu2 / (q * J2))}")
    # (3) chiral vorton circle
    un = T                                                         # static balance u_n = T
    E3 = 2 * sp.pi * R * (T + un)
    J3 = 2 * sp.pi * R * un * R / c
    mu3 = q * c * R / 2
    g3 = sp.simplify(2 * (E3 / c**2) * mu3 / (q * J3))
    out(f"(3) chiral vorton circle (string + null current u_n = T): E = {E3}, J = {J3}, J = E^2/(8 pi T c): "
        f"{sp.simplify(J3 - E3**2 / (8 * sp.pi * T * c)) == 0};  charge on the current: g = {g3}")
    # numbers: what each needs for J = hbar/2 at E = m c^2
    for name, Jexpr, Eexpr, var in (("open rod", J1, E1, l), ("chiral vorton", J3, E3, R)):
        sol = sp.solve([sp.Eq(Jexpr, hb / 2), sp.Eq(Eexpr, m * c**2)], [T, var], dict=True)[0]
        out(f"    {name}: J = hbar/2 and E = m c^2 need T = {sp.simplify(sol[T])}, size = "
            f"{sp.simplify(sol[var])}  (lambda_bar_C = hbar/(m c))")
    out("  Regge slopes in alpha' = 1/(2 pi T hbar c): open J = alpha' E^2, folded closed alpha' E^2/2,")
    out("  chiral vorton alpha' E^2/4 (classical; quantum intercepts not included).")
    out("  Lesson (as K5): g = 2 when the charge sits on the light-speed rim while (part of) the energy sits")
    out("  further in or in static tension; g = 1 whenever the charge rides with the energy (K5 claim 12).")
    out("  Classically J is continuous; quantum J = 1/2 needs worldsheet fermions (literature, see report).")
    Path(__file__).with_name("sa1_a3_strings_log.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
