"""K8.sa1 / A1 checks: is the exact annulus solver right, and which identities hold?

(a) infinite-mass BC = limit M -> +inf of a finite mass step (exact Bessel I/K continuation)
(b) independent staggered finite-difference solver at finite M: E and mu (direct and mu = -dE/dB)
(c) Hellmann-Feynman: dE/d(alpha) = -<sigma_phi / r>  (persistent current)
(d) exact identity  E <r sigma_phi> = <L_kin + sigma_z>  =>  mu = (q / 2E) <L_kin + 2 S_z>,
    i.e. g_E = 1 + <sigma_z> / (2 J_kin), for every eigenstate (random sizes, flux, partial waves)
(e) thin-ring theory: straight-strip mode (tan k w = -k/m, kappa-independent), g_E = 1 + <sz>_strip/(2J)
(f) NR limit vs the Schroedinger/Pauli annulus (Dirichlet walls), mu = mu_B (L + 2S)
(g) pitfall: walls of the opposite mass sign (M -> -inf) produce in-gap edge states
(h) reference rings: intrinsic 1D Dirac ring and Klein-Gordon ring (g_E = 1)

Run from the project root:  .venv/bin/python experiments/k8/sa1_checks.py
"""
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sa1_ringcore import (Q, annulus_level, dirac_1d_ring, fd_hamiltonian, fd_levels,  # noqa: E402
                          fd_state, kg_annulus_k, lowest_k, lowest_k_step, state_from_k,
                          step_ratios, strip_mode)
from scipy.sparse.linalg import eigsh  # noqa: E402

m = 1.0
LOG = []


def out(s=""):
    print(s)
    LOG.append(s)


def check_a():
    out("=" * 88)
    out("(a) infinite-mass BC as the limit of a finite mass step M (same sign as m)")
    out("=" * 88)
    for (r1, r2, nu, alpha) in [(2.5, 3.5, 0.5, 0.0), (2.5, 3.5, -0.5, 0.0), (2.5, 3.5, 0.0, 0.5)]:
        kinf = lowest_k(m, r1, r2, nu)[0]
        Einf = np.hypot(kinf, m)
        out(f"  R=3, w=1, nu={nu:+.1f} (alpha={alpha}): infinite-mass E = {Einf:.10f}")
        prev = None
        for M in (10, 30, 100, 300, 1000, 3000, 10000):
            k = lowest_k_step(m, M, r1, r2, nu, kinf)
            E = np.hypot(k, m)
            rho1, rho2 = step_ratios(E, M, r1, r2, nu)
            line = (f"    M = {M:6d}: E = {E:.10f}, E - E_inf = {E-Einf:+.3e}, M*(E-E_inf) = "
                    f"{M*(E-Einf):+.4f};  wall ratios g/f: inner {rho1:+.5f}, outer {rho2:+.5f}")
            out(line)
            prev = E
    out("  -> E(M) - E_inf ~ 1/M and g/f -> -1 (inner), +1 (outer): the BC used in sa1_ringcore.")


def check_b():
    out("\n" + "=" * 88)
    out("(b) independent staggered finite-difference solver (finite M), E and mu")
    out("    FD error is first order in M*h (staggered wall offset); linear Richardson at M*h = 0.01, 0.005")
    out("=" * 88)
    r1, r2 = 2.5, 3.5
    for nu, alpha in [(0.5, 0.0), (0.0, 0.5), (1.0, 0.5)]:
        kinf = lowest_k(m, r1, r2, nu)[0]
        st = state_from_k(kinf, m, r1, r2, nu, alpha)
        out(f"  nu = {nu:+.1f} (alpha = {alpha}): exact infinite-mass E = {st['E']:.8f}, "
            f"mu/mu_B = {st['mu_over_muB']:.8f}")
        Ms, mufd, mudB = [], [], []
        for M in (25.0, 50.0, 100.0, 200.0):
            kst = lowest_k_step(m, M, r1, r2, nu, kinf)
            Eb = np.hypot(kst, m)
            Eh, muh, mubh = [], [], []
            for Mh in (0.01, 0.005):
                h = Mh / M
                E0, mu0, *_ = fd_state(m, M, r1, r2, nu, Eb, 0.0, h)
                dB = 2e-4
                Ep, *_ = fd_state(m, M, r1, r2, nu, Eb, +dB, h)
                Em, *_ = fd_state(m, M, r1, r2, nu, Eb, -dB, h)
                Eh.append(E0)
                muh.append(mu0)
                mubh.append(-(Ep - Em) / (2 * dB))
            Ex = 2 * Eh[1] - Eh[0]
            mux = 2 * muh[1] - muh[0]
            mubx = 2 * mubh[1] - mubh[0]
            Ms.append(M)
            mufd.append(mux)
            mudB.append(mubx)
            out(f"    M = {M:5.0f}: FD E = {Ex:.8f} | finite-step Bessel E = {Eb:.8f} | diff {Ex-Eb:+.1e};"
                f"  FD mu/mu_B: direct {2*mux:.7f}, -dE/dB {2*mubx:.7f}")
        Minv = 1 / np.array(Ms)
        for name, arr in [("direct", 2 * np.array(mufd)), ("-dE/dB", 2 * np.array(mudB))]:
            cfit = np.polyfit(Minv, arr, 2)
            out(f"    M -> inf (quadratic in 1/M) FD mu/mu_B ({name:6s}) = {cfit[-1]:.7f}  vs exact "
                f"{st['mu_over_muB']:.7f}  (diff {cfit[-1]-st['mu_over_muB']:+.1e})")


def check_c():
    out("\n" + "=" * 88)
    out("(c) Hellmann-Feynman: dE/d alpha = -<sigma_phi / r>  (alpha = flux in units of h/q)")
    out("=" * 88)
    r1, r2 = 1.5, 2.5
    for j in (0.5, -0.5, 1.5):
        for alpha in (0.0, 0.25, 0.5):
            nu = j - alpha
            st = state_from_k(lowest_k(m, r1, r2, nu)[0], m, r1, r2, nu, alpha)
            d = 1e-5
            Ep = np.hypot(lowest_k(m, r1, r2, j - alpha - d)[0], m)
            Em = np.hypot(lowest_k(m, r1, r2, j - alpha + d)[0], m)
            dE = (Ep - Em) / (2 * d)
            out(f"  j={j:+.1f} alpha={alpha:.2f}: dE/dalpha = {dE:+.9f}, -<sigma_phi/r> = "
                f"{-st['sigphi_over_r']:+.9f}, diff {dE + st['sigphi_over_r']:+.1e}")


def check_d(rng):
    out("\n" + "=" * 88)
    out("(d) exact identity E <r sigma_phi> = <L_kin + sigma_z>  <=>  2 E mu / q = J_kin + <sigma_z>/2")
    out("    (from {H, (r x sigma)_z} = 2 (L_kin + sigma_z); sigma_phi psi obeys the same wall BC)")
    out("=" * 88)
    worst = 0.0
    n = 0
    for _ in range(40):
        R = 10 ** rng.uniform(-1, 2)
        w = R * rng.uniform(0.02, 1.9)
        r1, r2 = R - w / 2, R + w / 2
        alpha = rng.choice([0.0, 0.5, rng.uniform(0, 1)])
        j = rng.choice(np.arange(-3.5, 4.0, 1.0))
        nu = j - alpha
        rad = int(rng.integers(0, 3))
        k = lowest_k(m, r1, r2, nu, nroots=rad + 1)[rad]
        st = state_from_k(k, m, r1, r2, nu, alpha, n=400)
        lhs = 2 * st["E"] * st["mu"] / Q
        rhs = st["J_kin"] + st["sz"] / 2
        err = abs(lhs - rhs) / max(1.0, abs(rhs))
        worst = max(worst, err)
        n += 1
        if n <= 6:
            out(f"  R={R:7.3f} w/R={w/R:5.3f} alpha={alpha:.3f} nu={nu:+.3f} radial n={rad}: "
                f"2E mu/q = {lhs:+.12f}, J + <sz>/2 = {rhs:+.12f}")
    out(f"  {n} random states: max relative deviation = {worst:.1e}")
    out("  => g_E = 2 E mu/(q J) = 1 + <sigma_z>/(2 J_kin) EXACTLY; for J = 1/2: g_E = 1 + <sigma_z> <= 2.")
    return worst


def check_e():
    out("\n" + "=" * 88)
    out("(e) thin-ring theory: strip mode tan(k w) = -k/m, E^2 = m^2 + k^2 + kappa^2 (kappa-independent k)")
    out("=" * 88)
    # kappa-independence: FD straight strip is the R -> inf limit; check via annulus at huge R
    for w in (0.05, 0.5, 2.0, 10.0):
        k, Mf, s = strip_mode(m, w)
        R = 200.0 * max(w, 1.0)
        for nu in (0.5, 30.5):
            st = annulus_level(m, R - w / 2, R + w / 2, nu)
            pred = np.sqrt(Mf**2 + (nu / R) ** 2)
            out(f"  w={w:5.2f}: strip E_perp={Mf:.8f}, s=<sz>/2={s:.6f}; annulus R={R:.0f}, nu={nu:5.1f}:"
                f" E={st['E']:.8f} vs sqrt(E_perp^2+(nu/R)^2)={pred:.8f}; g_E={st['g_E']:.6f}"
                f" vs 1+s/J={1+s/nu:.6f}")
    k, Mf, s = strip_mode(0.0, 1.0)
    out(f"  massless strip: k w = {k:.6f} (pi/2 = {np.pi/2:.6f}), s = {s:.8f} (1/pi = {1/np.pi:.8f})")
    k, Mf, s = strip_mode(m, 1e4)
    out(f"  NR strip (m w = 1e4): s = {s:.8f} (-> 1/2)")


def check_f():
    out("\n" + "=" * 88)
    out("(f) NR limit vs the Schroedinger/Pauli annulus (Dirichlet walls), mu_Pauli = mu_B (l_kin + 2 s_z)")
    out("=" * 88)
    rows = []
    for w in (2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0):
        R = 2.0 * w
        r1, r2 = R - w / 2, R + w / 2
        for nu, alpha in [(0.5, 0.0), (1.0, 0.5), (0.0, 0.5)]:
            st = annulus_level(m, r1, r2, nu, alpha)
            lk = nu - 0.5                     # orbital (kinetic) angular momentum of the large component
            kS = kg_annulus_k(m, r1, r2, lk)
            ENR = kS**2 / (2 * m)
            muP = lk + 1.0                    # in mu_B, spin up
            rows.append((w, nu, alpha, st["E"] - m, ENR, st["mu_over_muB"], muP))
            out(f"  w={w:6.1f} R={R:6.1f} nu={nu:+.1f} (a={alpha}): E-m = {st['E']-m:.6e}, Schr. = {ENR:.6e},"
                f" ratio-1 = {(st['E']-m)/ENR-1:+.4e} | mu/mu_B = {st['mu_over_muB']:.6f} vs Pauli {muP:.1f}"
                f" (diff {st['mu_over_muB']-muP:+.2e})")
    rows = np.array(rows)
    for nu, alpha in [(0.5, 0.0), (1.0, 0.5), (0.0, 0.5)]:
        sel = (rows[:, 1] == nu) & (rows[:, 2] == alpha)
        ww = rows[sel, 0]
        dE = np.abs(rows[sel, 3] / rows[sel, 4] - 1)
        dmu = np.abs(rows[sel, 5] - rows[sel, 6])
        pE = np.polyfit(np.log(ww[-4:]), np.log(dE[-4:]), 1)[0]
        pm = np.polyfit(np.log(ww[-4:]), np.log(dmu[-4:]), 1)[0]
        out(f"  nu={nu:+.1f}: |E-m|/E_Schr - 1 ~ w^{pE:.2f};  |mu - mu_Pauli| ~ w^{pm:.2f}")
    return rows


def check_g():
    out("\n" + "=" * 88)
    out("(g) pitfall: wall mass of the OPPOSITE sign (M -> -inf) - in-gap (edge) states appear")
    out("=" * 88)
    r1, r2 = 2.5, 3.5
    for M in (+30.0, -30.0):
        for nu in (0.5, -0.5):
            H, *_ = fd_hamiltonian(m, M, r1, r2, nu, 0.0, 0.005 / abs(M))
            vals = eigsh(H, k=6, sigma=0.0, which="LM", return_eigenvectors=False)
            vals = np.sort(vals)
            out(f"  M = {M:+.0f}, nu = {nu:+.1f}: the 6 eigenvalues closest to 0: "
                f"{np.array2string(vals, precision=4)}   (in-gap |E| < m: {int(np.sum(np.abs(vals) < m))})")
    out("  -> same-sign walls leave the gap (-m, m) empty; opposite-sign walls (mass changes sign at")
    out("     the wall) give in-gap edge-like states, so the sign convention matters (we use M -> +inf).")


def check_h():
    out("\n" + "=" * 88)
    out("(h) reference rings: intrinsic 1D Dirac ring and Klein-Gordon ring")
    out("=" * 88)
    for R in (0.5, 1.0, 10.0):
        for nu in (0.5, 1.0):
            E, mu = dirac_1d_ring(m, R, nu)
            out(f"  1D Dirac ring R={R:5.1f}, J_kin={nu:+.1f}: E = {E:.6f}, g_E = {2*E*mu/(Q*nu):.12f},"
                f" g_rest = {2*m*mu/(Q*nu):.6f} (= m/E = {m/E:.6f})")
    out("  1D Dirac ring with Phi0/2: J_kin = 0 ground state, <sigma_1> = 0, mu = 0 (g undefined).")
    # KG ring with Phi0/2: numerical radial solution, KG current
    from scipy.special import jv, yv
    for R, w in ((0.5, 0.1), (5.0, 1.0)):
        r1, r2 = R - w / 2, R + w / 2
        lk = 0.5
        k = kg_annulus_k(m, r1, r2, lk)
        E = np.hypot(k, m)
        r, wr = np.polynomial.legendre.leggauss(300)
        r = 0.5 * (r2 - r1) * r + 0.5 * (r2 + r1)
        wr = 0.5 * (r2 - r1) * wr
        A, B = yv(lk, k * r1), -jv(lk, k * r1)
        u = A * jv(lk, k * r) + B * yv(lk, k * r)
        norm = 2 * E * 2 * np.pi * np.sum(u * u * r * wr)        # KG charge normalisation
        u = u / np.sqrt(norm)
        jphi = Q * 2 * lk / r * u * u                             # KG current, azimuthal
        mu = 0.5 * 2 * np.pi * np.sum(r * jphi * r * wr)
        J = lk                                                    # kinetic, per particle
        out(f"  KG ring with Phi0/2, R={R}, w={w}: J_kin = +-1/2 doublet, E = {E:.6f}, "
            f"g_E = {2*E*mu/(Q*J):.12f}, g_rest = {2*m*mu/(Q*J):.6f}  (K5's pi ring: g = 1)")


def check_i():
    """Symbolic proofs: (1) {H, (r x sigma)_z} = 2 (L_kin + sigma_z) in 2D for arbitrary A(x,y), m(x,y);
    (2) the 3D analogue {H, (r x alpha)_z} = 2 (L_kin,z + Sigma_z) for H = alpha.Pi + beta m(x,y,z);
    (3) tangent frame: chi = exp(i sigma_z phi/2) psi turns sigma.p into
        sigma_x (-i d_r - i/(2r)) + sigma_y (-i d_phi)/r  and psi periodic <=> chi antiperiodic."""
    import sympy as sp
    out("\n" + "=" * 88)
    out("(i) symbolic identities (sympy)")
    out("=" * 88)
    x, y, z, q = sp.symbols("x y z q", real=True)
    I = sp.I
    # ---- 2D
    Ax, Ay, M = [sp.Function(n)(x, y) for n in ("A_x", "A_y", "m")]
    u, v = sp.Function("u")(x, y), sp.Function("v")(x, y)
    sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -I], [I, 0]]); sz = sp.Matrix([[1, 0], [0, -1]])

    def Pi(f, comp):
        return (-I * sp.diff(f, x) - q * Ax * f) if comp == 0 else (-I * sp.diff(f, y) - q * Ay * f)

    def H2(psi):
        return sp.Matrix([sum((sx if i == 0 else sy)[a, b] * Pi(psi[b], i) for i in (0, 1) for b in (0, 1))
                          + M * (sz * psi)[a] for a in (0, 1)])

    def X2(psi):                                                   # (r x sigma)_z = x sigma_y - y sigma_x
        return x * (sy * psi) - y * (sx * psi)

    def L2(psi):
        return sp.Matrix([x * Pi(psi[a], 1) - y * Pi(psi[a], 0) for a in (0, 1)])
    psi = sp.Matrix([u, v])
    res2 = sp.simplify(sp.expand(H2(X2(psi)) + X2(H2(psi)) - 2 * (L2(psi) + sz * psi)))
    out(f"  2D: {{H, (r x sigma)_z}} psi - 2 (L_kin + sigma_z) psi = {list(res2)}")
    # ---- 3D (Dirac representation)
    A3 = [sp.Function(n)(x, y, z) for n in ("A_x", "A_y", "A_z")]
    M3 = sp.Function("m")(x, y, z)
    comps = [sp.Function(f"psi{i}")(x, y, z) for i in range(4)]
    P3 = [sx, sy, sz]
    Z2 = sp.zeros(2)
    alpha = [sp.Matrix(sp.BlockMatrix([[Z2, s_], [s_, Z2]])) for s_ in P3]
    beta = sp.diag(1, 1, -1, -1)
    Sig = [sp.Matrix(sp.BlockMatrix([[s_, Z2], [Z2, s_]])) for s_ in P3]
    X = (x, y, z)

    def Pi3(f, i):
        return -I * sp.diff(f, X[i]) - q * A3[i] * f

    def H3(ps):
        outv = M3 * (beta * ps)
        for i in range(3):
            outv += alpha[i] * sp.Matrix([Pi3(c_, i) for c_ in ps])
        return outv

    def Xop(ps):                                                   # (r x alpha)_z = x alpha_y - y alpha_x
        return x * (alpha[1] * ps) - y * (alpha[0] * ps)

    def L3(ps):
        return sp.Matrix([x * Pi3(c_, 1) - y * Pi3(c_, 0) for c_ in ps])
    ps = sp.Matrix(comps)
    res3 = sp.simplify(sp.expand(H3(Xop(ps)) + Xop(H3(ps)) - 2 * (L3(ps) + Sig[2] * ps)))
    out(f"  3D: {{H, (r x alpha)_z}} psi - 2 (L_kin,z + Sigma_z) psi = {list(res3)}")
    out("  => for eigenstates (when (r x alpha)_z psi stays in the domain of H):")
    out("     mu_z = (q/2) <(r x alpha)_z> = (q / 2E) <L_kin,z + 2 S_z>,  S = Sigma/2  (2D: S_z = sigma_z/2)")
    # ---- tangent frame
    r, ph = sp.symbols("r phi", positive=True)
    c1, c2 = sp.Function("c1")(r, ph), sp.Function("c2")(r, ph)
    chi = sp.Matrix([c1, c2])
    Rm = sp.diag(sp.exp(-I * ph / 2), sp.exp(I * ph / 2))          # psi = R chi, R = exp(-i sigma_z phi/2)
    psi_p = Rm * chi
    srad = sp.Matrix([[0, sp.exp(-I * ph)], [sp.exp(I * ph), 0]])
    sphi = sp.Matrix([[0, -I * sp.exp(-I * ph)], [I * sp.exp(I * ph), 0]])
    sigp = -I * (srad * sp.diff(psi_p, r) + sphi * sp.diff(psi_p, ph) / r)   # sigma.p in polar coordinates
    lhs = sp.simplify(Rm.inv() * sigp)
    rhs = sx * (-I * sp.diff(chi, r) - I * chi / (2 * r)) + sy * (-I * sp.diff(chi, ph)) / r
    out(f"  tangent frame: R^-1 (sigma.p) R chi - [sigma_x(-i d_r - i/2r) + sigma_y(-i d_phi)/r] chi = "
        f"{list(sp.simplify(lhs - rhs))}")
    out(f"  R(phi = 2 pi) = {list(Rm.subs(ph, 2 * sp.pi))}: a single-valued psi has an ANTIPERIODIC tangent-frame chi;")
    out("  chi ~ exp(i nu phi) with nu = J_kin in Z + 1/2 (no flux). The spin-connection pi per turn IS the")
    out("  half-integer J. Making chi periodic instead = psi -> exp(i phi/2) psi = an AB flux Phi0/2 (one knob).")


def check_j():
    """3D check of the identity on a cavity eigenstate: massless Dirac particle in a sphere with the
    MIT-bag (infinite-mass) condition, ground state 1s1/2: f = j0(kr), g = j1(kr), j0(kR) = j1(kR)."""
    from scipy.optimize import brentq
    from scipy.special import spherical_jn
    out("\n" + "=" * 88)
    out("(j) 3D cavity (MIT-bag-type wall, massless, R = 1): identity mu = (q/2E)(J_z + <S_z>)")
    out("=" * 88)
    w0 = brentq(lambda w: spherical_jn(0, w) - spherical_jn(1, w), 1.5, 3.0)
    r, wr = np.polynomial.legendre.leggauss(400)
    r = 0.5 * (r + 1)
    wr = 0.5 * wr
    f, g = spherical_jn(0, w0 * r), spherical_jn(1, w0 * r)
    N = 4 * np.pi * np.sum((f * f + g * g) * r * r * wr)
    mu = Q * (8 * np.pi / 3) * np.sum(r**3 * f * g * wr) / N
    Sz = 4 * np.pi * np.sum((f * f - g * g / 3) * r * r * wr) / N
    E = w0
    out(f"  omega = E R = {w0:.6f};  2 E mu / q = {2*E*mu/Q:.10f};  J_z + <Sigma_z>/2 = {0.5+Sz/2:.10f}")
    out(f"  g_E = 2 E mu/(q J) = {2*E*mu/(Q*0.5):.6f} = 1 + <Sigma_z> = {1+Sz:.6f};  mu = {mu:.6f} q R"
        " (bag-model literature value of this moment: to verify)")


def main():
    t0 = time.time()
    rng = np.random.default_rng(20261130)
    check_a()
    check_b()
    check_c()
    worst = check_d(rng)
    check_e()
    check_f()
    check_g()
    check_h()
    check_i()
    check_j()
    out(f"\n  runtime {time.time()-t0:.1f} s; identity worst deviation {worst:.1e}")
    Path(__file__).with_name("sa1_checks_log.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
