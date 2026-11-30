"""K5.sa2 / A4 - internal stresses: the thing that holds a ring on its circle.

(i)  Relativistically rotating ring of charged matter held ONLY by its own hoop tension.
     Rest-frame line densities: energy eps0, tension tau0 (T^00 = eps0, T^11 = -tau0, 1+1 tensor).
     Boost along the tangent with speed v:  T'^00 = g^2(eps0 - b^2 tau0),
     T'^01 = g^2 b (eps0 - tau0),  T'^11 = g^2 (b^2 eps0 - tau0).
     Steady radial balance of a circular line (div T = 0, radial part -T'^11/R) needs T'^11 = 0
     => tau0 = b^2 eps0. (Same from von Laue: int T^xx d^3x = pi R T'^11 = 0.)
     Then E, L, mu = q v R/2 and g = 2 (E/c^2) mu /(q L) follow.
(ii) Light-speed circulating energy E_n (null dust; line momentum flux = line energy density)
     held by a static binder. von Laue: int T^ij = 0  =>  binder supplies
     int (T^xx + T^yy)_binder = -E_n.  Dominant energy condition |p_k| <= eps bounds the binder
     energy: string-network binder (one principal stress) E_b >= E_n; membrane / bulk binder
     (two in-plane principal stresses) E_b >= E_n/2.  EM fields cannot help (their in-plane stress
     sum is >= 0, checked below).  With the charge riding on the null energy: g = E/E_n.
(iii) Impose L = hbar/2, E = m_e c^2: radius, mu, phase per trip.

Run from project root:  .venv/bin/python experiments/k5/rings/a4_stresses.py
"""
import sys
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import INK2, SERIES, c, e, g_e_measured, hbar, m_e, mu_B, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

R_PI = hbar / (2 * m_e * c)


def part_i_symbolic():
    print("=" * 78)
    print("A4(i)  self-bound relativistic string ring (sympy, c kept explicit)")
    print("=" * 78)
    b, eps0, tau0, R, q, cc = sp.symbols("beta epsilon_0 tau_0 R q c", positive=True)
    gam = 1 / sp.sqrt(1 - b**2)
    Lam = sp.Matrix([[gam, gam * b], [gam * b, gam]])
    T_rest = sp.diag(eps0, -tau0)                      # [energy/length] both entries
    T = sp.simplify(Lam * T_rest * Lam.T)
    print("  boosted T'^00 =", sp.factor(T[0, 0]), ";  T'^01 =", sp.factor(T[0, 1]),
          ";  T'^11 =", sp.factor(T[1, 1]))
    tau_sol = sp.solve(sp.Eq(T[1, 1], 0), tau0)[0]
    print("  radial balance T'^11 = 0  =>  tau0 =", tau_sol, " (Newtonian limit: tension = lambda v^2)")
    # von Laue check: rotate the line tensor around the ring and integrate
    ph = sp.symbols("phi", real=True)
    t_vec = sp.Matrix([-sp.sin(ph), sp.cos(ph)])
    Txx = sp.integrate((T[1, 1] * t_vec * t_vec.T)[0, 0] * R, (ph, 0, 2 * sp.pi))
    print("  von Laue: int T^xx d^3x =", sp.simplify(Txx), "-> zero iff the same condition")
    sub = {tau0: tau_sol}
    u = sp.simplify(T[0, 0].subs(sub))                       # lab energy per lab length
    p = sp.simplify(T[0, 1].subs(sub) / cc)                  # momentum per length (T^01 = c*p)
    E = 2 * sp.pi * R * u
    L = 2 * sp.pi * R * R * p
    v = b * cc
    mu = q * v * R / 2                                       # charge q co-moving at v
    g = sp.simplify(2 * (E / cc**2) * mu / (q * L))
    S_over_u = sp.simplify(cc * T[0, 1].subs(sub) / u)       # energy-transport speed
    print(f"  lab energy density u = {u};  momentum density p = {p}")
    print(f"  energy-transport speed S/u = {S_over_u}  (charge moves at v = beta c)")
    print("  E =", sp.simplify(E), ";  L =", sp.simplify(L), ";  g(vs E/c^2) =", g)
    E_const = 2 * sp.pi * R * gam * eps0                     # proper length x rest density
    g_const = sp.simplify(2 * (E_const / cc**2) * mu / (q * L))
    print("  g vs constituent rest energy (proper length x eps0) =", g_const)
    # (iii) L = hbar/2, E = m c^2
    hb, m = sp.symbols("hbar m", positive=True)
    Rsol = sp.solve(sp.Eq(L.subs(eps0, sp.solve(sp.Eq(E, m * cc**2), eps0)[0]), hb / 2), R)[0]
    print("  with E = m c^2 and L = hbar/2:  R =", sp.simplify(Rsol / (hb / (2 * m * cc))), "x R_pi")
    mu_val = sp.simplify((mu.subs(R, Rsol)) / (q * hb / (2 * m)))
    print("  mu =", mu_val, "x (q hbar / 2m)")
    Ttrip = 2 * sp.pi * Rsol / v
    print("  E_total*T/hbar =", sp.simplify(m * cc**2 * Ttrip / hb),
          ";  E_circ*T/hbar (E_circ = c^2 P_circ/v = E/g) =", sp.simplify(m * cc**2 / g * Ttrip / hb))
    return sp.lambdify(b, g, "numpy"), sp.lambdify(b, g_const, "numpy")


def part_i_numeric(betas):
    """Independent numeric route: 4x4 tensors of string elements around the ring,
    tau0 root-found from int T^xx = 0, then E, L, mu, g by quadrature (units eps0 = R = c = q = 1)."""
    from scipy.optimize import brentq
    n = 720
    ph = (np.arange(n) + 0.5) * 2 * np.pi / n
    dl = 2 * np.pi / n
    out = []
    for bt in betas:
        gm = 1 / np.sqrt(1 - bt**2)

        def lab_tensors(tau0):
            Ts = []
            for p_ in ph:
                tvec = np.array([-np.sin(p_), np.cos(p_), 0.0])
                uvec = gm * np.r_[1.0, bt * tvec]                 # 4-velocity
                nvec = gm * np.r_[bt, tvec]                       # unit tangent, u.n = 0
                Ts.append(1.0 * np.outer(uvec, uvec) - tau0 * np.outer(nvec, nvec))
            return np.array(Ts)

        tau0 = brentq(lambda t: np.sum(lab_tensors(t)[:, 1, 1]) * dl, 0.0, 1.0)
        Ts = lab_tensors(tau0)
        x, y = np.cos(ph), np.sin(ph)
        E = np.sum(Ts[:, 0, 0]) * dl
        L = np.sum(x * Ts[:, 0, 2] - y * Ts[:, 0, 1]) * dl      # r x p, p = T^0i / c
        q_lab = 2 * np.pi * gm * 1.0                              # rest charge density 1 x proper length
        mu = 0.5 * np.sum(x * (q_lab / (2 * np.pi)) * bt * np.cos(ph)
                          - y * (q_lab / (2 * np.pi)) * bt * (-np.sin(ph))) * dl
        g = 2 * E * mu / (q_lab * L)
        out.append((bt, tau0, E, L, g))
    return np.array(out)


def part_ii():
    print("\n" + "=" * 78)
    print("A4(ii)  null dust E_n on a ring + static binder: von Laue + dominant energy condition")
    print("=" * 78)
    En, R, eps_b = sp.symbols("E_n R epsilon_b", positive=True)
    ph = sp.symbols("phi", real=True)
    un = En / (2 * sp.pi * R)                                  # line energy density = momentum flux
    t_vec = sp.Matrix([-sp.sin(ph), sp.cos(ph)])
    I_null = sp.simplify(sp.integrate(un * t_vec * t_vec.T * R, (ph, 0, 2 * sp.pi)))
    print("  null ring: int T^ij (in-plane) =", I_null.tolist(), " (each E_n/2; T^zz = 0)")
    # string binder at the same radius: tension tau_b, energy density eps_b >= tau_b
    tau_b = sp.symbols("tau_b", positive=True)
    I_str = sp.simplify(sp.integrate(-tau_b * t_vec * t_vec.T * R, (ph, 0, 2 * sp.pi)))
    tb = sp.solve(sp.Eq(I_null[0, 0] + I_str[0, 0], 0), tau_b)[0]
    print("  string binder: tension needed tau_b =", tb, "= line energy density of the null dust")
    print("  DEC eps_b >= tau_b  =>  E_b = 2 pi R eps_b >=", sp.simplify(2 * sp.pi * R * tb),
          " => f = E_n/E <= 1/2, g = 1/f >= 2")
    # membrane disk of radius R with isotropic tension sigma: d(r s_rr)/dr = s_pp is satisfied
    sig, r = sp.symbols("sigma r", positive=True)
    # rim balance: sigma (force/length) = inward force per length needed = u_n / R
    sig_sol = un / R
    I_mem = -sig_sol * sp.pi * R**2                            # int T^xx over the disk
    print("  membrane binder (isotropic tension sigma = u_n/R):  int T^xx =", sp.simplify(I_mem),
          " -> cancels the ring's E_n/2  [check:", sp.simplify(I_mem + I_null[0, 0]), "]")
    print("  DEC: surface energy >= sigma  =>  E_b >= sigma pi R^2 =",
          sp.simplify(sig_sol * sp.pi * R**2), " => f <= 2/3, g >= 3/2")
    print("  general bound: any binder has (T^xx + T^yy) >= -2 eps pointwise (two in-plane")
    print("  principal stresses, each >= -eps) => E_b >= E_n/2 for every binder; >= E_n if the")
    print("  binder is 1-dimensional (strings: only one principal stress).")


def em_in_plane_check(rng, n=200000):
    """EM stress T^ij = -sigma_ij: sum of any two diagonal entries >= 0 (eigenvalues u, w, -w)."""
    E = rng.normal(size=(n, 3))
    B = rng.normal(size=(n, 3))
    u = 0.5 * (np.sum(E**2, 1) + np.sum(B**2, 1))              # Gaussian-like units, c = 1
    T = -(E[:, :, None] * E[:, None, :] + B[:, :, None] * B[:, None, :]) + u[:, None, None] * np.eye(3)
    ev = np.linalg.eigvalsh(T)
    two_smallest = ev[:, 0] + ev[:, 1]
    print(f"\n  EM field stress, {n} random (E,B): min over samples of (sum of two smallest"
          f" principal stresses)/u = {np.min(two_smallest/u):.2e}  (>= 0: fields never supply"
          " in-plane tension; Coulomb repulsion adds to the binding needed)")


def part_iii_table():
    print("\n" + "=" * 78)
    print("A4(iii)  impose L = hbar/2 and E = m_e c^2")
    print("=" * 78)
    print("  light-speed ring, charge riding on the circulating energy E_n = f E, binder at rest:")
    print("    L = E_n R/c = hbar/2  =>  E_n * T_trip = 2 pi L = pi hbar   (T_trip = 2 pi R / c)")
    print("    => E_circ*T/hbar = pi exactly, for ANY f;   E_total*T/hbar = pi/f = pi*g")
    rows = [("string binder at DEC (tau = eps)", 0.5), ("membrane binder at DEC", 2 / 3),
            ("string binder, g = measured", 1 / g_e_measured), ("no binder (E5 pi ring)", 1.0)]
    for name, f in rows:
        R = hbar / (2 * f * m_e * c)
        T = 2 * np.pi * R / c
        print(f"    {name:34s} f={f:.5f}: R={R/R_PI:.4f} R_pi = {R:.4e} m, mu={e*c*R/2/mu_B:.5f} mu_B,"
              f" g={1/f:.5f}, E_circ T/hbar={f*m_e*c**2*T/hbar/np.pi:.4f} pi,"
              f" E_tot T/hbar={m_e*c**2*T/hbar/np.pi:.4f} pi")
    print("  self-bound string (case i) at speed v: R = R_pi (1+b^2)/b, mu = mu_B (1+b^2)/2,")
    for bt in (0.5, 0.9, 0.99, 1.0):
        print(f"    v = {bt:4.2f} c: R = {(1+bt**2)/bt:.4f} R_pi, mu = {(1+bt**2)/2:.4f} mu_B,"
              f" g = {1+bt**2:.4f}, E_tot T/hbar = {(1+bt**2)/bt**2:.4f} pi,"
              f" E_circ T/hbar = {1/bt**2:.4f} pi")


def figure(g_fun, gconst_fun, num):
    style()
    b = np.linspace(0, 0.999, 400)
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    ax.plot(b, g_fun(b), color=SERIES[0], label="self-bound string ring: g = 1 + v²/c²  (vs total energy E/c²)")
    gc = gconst_fun(b)
    ax.plot(b[gc < 3.2], gc[gc < 3.2], color=SERIES[1], ls="--",
            label="same ring, g vs constituent rest energy (= γ)")
    ax.plot(num[:, 0], num[:, 4], "o", color=SERIES[0], ms=5, mec="#ffffff",
            label="independent check: 4-tensor quadrature + root-found tension")
    ax.plot([1.0], [2.0], "D", color=SERIES[2], ms=7,
            label="light-speed ring + string binder at τ = ε  (bound g ≥ 2)")
    ax.plot([1.0], [1.5], "s", color=SERIES[3], ms=7,
            label="light-speed ring + membrane binder at σ = ε  (bound g ≥ 3/2)")
    ax.axhline(g_e_measured, color=INK2, lw=0.8, ls=":")
    ax.annotate(f"electron, measured g = {g_e_measured:.5f}", (0.02, g_e_measured), xytext=(0, 4),
                textcoords="offset points", fontsize=7, color=INK2)
    ax.axhline(1, color=INK2, lw=0.6)
    ax.set_xlim(0, 1.04)
    ax.set_ylim(0.9, 3.2)
    ax.set_xlabel("rotation speed v / c")
    ax.set_ylabel("g = 2Mμ / (qL)")
    ax.set_title("A ring that must hold itself together: stress pushes g from 1 toward 2")
    ax.legend(loc="upper left", fontsize=7)
    fig.tight_layout()
    save(fig, "k5/rings_g_vs_speed.png")


def main():
    g_fun, gconst_fun = part_i_symbolic()
    betas = np.array([0.1, 0.3, 0.5, 0.7, 0.9, 0.99])
    num = part_i_numeric(betas)
    print("\n  numeric 4-tensor check (eps0 = R = c = 1):")
    for bt, tau0, E, L, g in num:
        print(f"    beta={bt:4.2f}: tau0={tau0:.6f} (b^2={bt**2:.6f}), E={E:.6f} (2pi(1+b^2)="
              f"{2*np.pi*(1+bt**2):.6f}), L={L:.6f} (2pi b={2*np.pi*bt:.6f}), g={g:.6f}")
    part_ii()
    em_in_plane_check(np.random.default_rng(7))
    part_iii_table()
    figure(g_fun, gconst_fun, num)


if __name__ == "__main__":
    main()
