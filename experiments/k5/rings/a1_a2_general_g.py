"""K5.sa2 / A1 + A2 - when is g = 1, and what breaks it.

Definitions (SI): g = 2 M mu / (q L), M = E/c^2 with E = total (lab) energy of the closed,
stationary system (= its invariant mass, total momentum zero).

A1  Theorem: if the charge current is everywhere proportional to the energy flux,
        j(x) = (q/E) S(x)      [S = c T^{0i}, energy flux; symmetric T => momentum density = S/c^2]
    then mu = 1/2 int r x j = (q/2E) int r x S = (q c^2 / 2E) L,   i.e. g = 1 exactly,
    for any shape, radius, speed (gamma factors included) - g measured against TOTAL energy.
    Checks: (1) sympy, integrand identity for arbitrary fields;  (2) relativistic packets;
            (3) counterexamples where q/E is not uniform (rigidly rotating disk of identical
                charged particles) or where j is not prop. to S (stressed string, see a4).
A2  Split charge / energy: closed form for g and which splits are physical.

Run from project root:  .venv/bin/python experiments/k5/rings/a1_a2_general_g.py
"""
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.physics import units as u

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import c, e, hbar, m_e, mu_B  # noqa: E402


def a1_symbolic():
    print("=" * 78)
    print("A1  j = (q/E) S  =>  mu = (q/2M) L  (g = 1)")
    print("=" * 78)
    x, y, z = sp.symbols("x y z", real=True)
    q, E, cc = sp.symbols("q E c", positive=True)
    Sx, Sy, Sz = [sp.Function(n)(x, y, z) for n in ("S_x", "S_y", "S_z")]
    r = sp.Matrix([x, y, z])
    S = sp.Matrix([Sx, Sy, Sz])
    j = (q / E) * S                       # hypothesis
    mu_dens = r.cross(j) / 2              # magnetic-moment density
    L_dens = r.cross(S / cc**2)           # angular-momentum density (momentum density = S/c^2)
    M = E / cc**2
    diff = sp.simplify(mu_dens - (q / (2 * M)) * L_dens)
    print("  integrand of  mu - (q/2M) L  =", list(diff), " (identically zero => g = 1 for ANY S)")
    # dimensions
    j_dim = (u.coulomb / u.joule) * (u.watt / u.meter**2)
    print("  dimension of (q/E)*S:", sp.simplify(u.convert_to(j_dim, [u.ampere, u.meter])),
          "(= A/m^2, a current density)")
    g_dim = u.convert_to((u.kilogram * u.ampere * u.meter**2) / (u.coulomb * u.joule * u.second),
                         [u.kilogram, u.meter, u.second, u.ampere])
    print("  dimension of 2 M mu /(q L):", sp.simplify(g_dim), "(dimensionless)")


def a1_numeric(rng):
    print("\n  numeric check 1: 2000 random relativistic 'packets' on circular orbits,")
    print("  energy E_i = gamma_i m_i c^2, charge q_i = q E_i / E  (j prop. to S):")
    n = 2000
    Rr = rng.uniform(0.1, 3.0, n)            # radii (arbitrary units)
    beta = rng.uniform(-0.999, 0.999, n)      # signed tangential speeds (both senses)
    m = rng.uniform(0.1, 5.0, n)
    gam = 1 / np.sqrt(1 - beta**2)
    Ei = gam * m                              # c = 1 units here
    q_tot = 1.0
    qi = q_tot * Ei / Ei.sum()
    mu = 0.5 * np.sum(qi * beta * Rr)
    L = np.sum(Ei * beta * Rr)                # momentum gamma m v = E v / c^2
    g = 2 * Ei.sum() * mu / (q_tot * L)
    print(f"    g (vs total energy) = {g:.15f}")
    # rest-mass reference
    g_rest = 2 * m.sum() * mu / (q_tot * L)
    print(f"    g (vs sum of rest masses) = {g_rest:.4f}  (not 1: g=1 holds against TOTAL energy only)")

    print("\n  numeric check 2 (counterexample to 'g=1 always'): rigidly rotating uniform disk of")
    print("  identical particles (same q/m), rim speed beta_R.  Charge per ENERGY is not uniform")
    print("  (gamma grows with r), so j is not prop. to S with one constant:")
    for bR in (0.1, 0.5, 0.9, 0.99):
        rr = np.linspace(0, 1, 200001)[1:]
        w = rr                                   # area weight 2 pi r dr (uniform density)
        gam = 1 / np.sqrt(1 - (bR * rr)**2)
        E = np.sum(w * gam)
        q = np.sum(w)
        mu = 0.5 * np.sum(w * bR * rr * rr)      # (1/2) sum q_i v_i r_i
        L = np.sum(w * gam * bR * rr * rr)
        gE = 2 * E * mu / (q * L)
        gm = 2 * np.sum(w) * mu / (q * L)
        print(f"    beta_rim={bR:5.2f}:  g vs total energy = {gE:.4f},  g vs rest mass = {gm:.4f}")
    print("    single ring (one radius): g vs total energy = 1 exactly, g vs rest mass = 1/gamma.")


def a2():
    print("\n" + "=" * 78)
    print("A2  charge and energy at different radii / speeds; fraction f circulating")
    print("=" * 78)
    E, f, q, vq, Rq, vE, RE, cc = sp.symbols("E f q v_q R_q v_E R_E c", positive=True)
    mu = q * vq * Rq / 2                       # charge q on a ring R_q at speed v_q
    L = f * E * vE * RE / cc**2                # circulating energy f*E (dust/null) on R_E at v_E
    g = sp.simplify(2 * (E / cc**2) * mu / (q * L))
    print("  g =", g, "    [= (v_q R_q)/(f v_E R_E)]")
    print("  charge co-moving with the circulating energy (v_q=v_E, R_q=R_E):  g =",
          sp.simplify(g.subs({vq: vE, Rq: RE})))
    # electron targets
    m, hb, ee = sp.symbols("m hbar e", positive=True)
    sol_vR = sp.solve(sp.Eq(ee * sp.Symbol("vR") / 2, ee * hb / (2 * m)), sp.Symbol("vR"))[0]
    print(f"  mu = mu_B  requires v_q R_q = {sol_vR}  =>  R_q >= hbar/(m c) = {hbar/(m_e*c):.4e} m"
          " (v_q <= c)")
    print("  With unstressed (dust/null) carriers, L = sum_i E_i v_i R_i / c^2 and mu = q v_q R_q/2:")
    print("    g = E v_q R_q / sum_i(E_i v_i R_i).  If every component co-rotates no faster/farther")
    print("    than the charge carrier, g <= E/E_q; g > 1 needs energy that circulates LESS than")
    print("    the charge (static or slower/inner parts, i.e. a binder) or counter-rotates.")
    print("    The charged carrier itself (energy E_q at v_q R_q = hbar/m) holds L_q = (E_q/E) hbar,")
    print("    so L = hbar/2 with mu = mu_B needs E_q <= E/2 when all co-rotate.")
    print("  Numbers for the electron (E = m_e c^2, L = hbar/2, mu = mu_B):")
    for fval in (1.0, 2 / 3, 0.5):
        R = hbar / (2 * fval * m_e * c)    # L = f E R / c = hbar/2 (null circulation)
        mu_val = e * c * R / 2
        print(f"    f={fval:.3f}: R = {R:.4e} m = {R/(hbar/(2*m_e*c)):.3f} R_pi,"
              f"  mu = {mu_val/mu_B:.4f} mu_B,  g = {1/fval:.4f}")


if __name__ == "__main__":
    rng = np.random.default_rng(5)
    a1_symbolic()
    a1_numeric(rng)
    a2()
