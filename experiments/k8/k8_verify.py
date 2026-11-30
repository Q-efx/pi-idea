"""K8 lead: independent re-checks of the key numbers reported by the four subagents.

Own code only: nothing here imports a subagent module (experiments/k8/sa*.py). Each part prints its
numbers next to the subagent's reported value and a PASS/FAIL against a tolerance stated beforehand in
research/SCRATCHPAD.md ("[K8] ... PREDICTIONS for my independent checks").

    .venv/bin/python experiments/k8/k8_verify.py A      # rings: 2D Dirac annulus (Bessel), A2 self-fields
    .venv/bin/python experiments/k8/k8_verify.py B1     # cube: local vacuum energy by a MODE sum (no images)
    .venv/bin/python experiments/k8/k8_verify.py B2     # moving mirror: own characteristics solver
    .venv/bin/python experiments/k8/k8_verify.py C      # memory (discrete bath), tilted drive, spin j
    .venv/bin/python experiments/k8/k8_verify.py D1     # own numba FPUT: frozen vs broken at several N
    .venv/bin/python experiments/k8/k8_verify.py D3     # own XXZ exact diagonalisation: time-averaged meter
    .venv/bin/python experiments/k8/k8_verify.py E      # E1 proof check (K6 claims 13, 15), E3 Mp sign
Every part runs in < 5 min single-threaded. Units: hbar = c = m = 1 unless stated.
"""
import sys
import time
from math import comb

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import jv, yv, ellipk, ellipe

RESULTS = []


def check(name, value, ref, tol, rel=False):
    err = abs(value - ref) / (abs(ref) if rel else 1.0)
    ok = err <= tol
    RESULTS.append((name, ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.10g} vs {ref:.10g} "
          f"({'rel' if rel else 'abs'} err {err:.2e}, tol {tol:.0e})", flush=True)
    return ok


# ======================================================================= A: rings
def annulus_state(R, w, ell, kmin=None, kmax=None, nscan=6000, nquad=400):
    """Lowest positive-energy state of H = sigma.p + sigma_z (m = 1) on R-w/2 < r < R+w/2 with
    infinite-mass walls (M -> +inf outside), partial wave psi = (f e^{i m phi}, i g e^{i(m+1) phi}),
    ell = m - alpha (alpha = flux in units of Phi0). My radial equations:
        (E - 1) f = g' + (ell + 1) g / r,   (E + 1) g = -f' + ell f / r,
    so f = A J_ell(kr) + B Y_ell(kr), g = k/(E+1) [A J_{ell+1} + B Y_{ell+1}], k^2 = E^2 - 1.
    Walls (decay into a region of large positive mass): inner g = -f, outer g = +f.
    Returns E, J_kin = ell + 1/2, mu/mu_B, <sigma_z>, g_E, g_rest."""
    r1, r2 = R - w / 2, R + w / 2

    def rows(k):
        E = np.sqrt(1 + k * k)
        kap = k / (E + 1)
        a11 = jv(ell, k * r1) + kap * jv(ell + 1, k * r1)
        a12 = yv(ell, k * r1) + kap * yv(ell + 1, k * r1)
        a21 = kap * jv(ell + 1, k * r2) - jv(ell, k * r2)
        a22 = kap * yv(ell + 1, k * r2) - yv(ell, k * r2)
        return a11, a12, a21, a22

    def det(k):
        a11, a12, a21, a22 = rows(k)
        d = a11 * a22 - a12 * a21
        return d / (abs(a11 * a22) + abs(a12 * a21) + 1e-300)   # scale-free, same sign

    kmin = kmin or 0.2 / w
    kmax = kmax or 6.0 / w
    ks = np.linspace(kmin, kmax, nscan)
    ds = np.array([det(k) for k in ks])
    idx = np.nonzero(np.sign(ds[:-1]) * np.sign(ds[1:]) < 0)[0]
    for i in idx:   # first genuine root (skip sign flips through the scaling's poles: check |det| small)
        k0 = brentq(det, ks[i], ks[i + 1], xtol=1e-15, rtol=1e-15)
        a11, a12, a21, a22 = rows(k0)
        resid = abs(a11 * a22 - a12 * a21) / (abs(a11 * a22) + abs(a12 * a21))
        if resid < 1e-8:
            break
    else:
        raise RuntimeError("no root")
    E = np.sqrt(1 + k0 * k0)
    kap = k0 / (E + 1)
    A, B = a12, -a11
    x, wq = np.polynomial.legendre.leggauss(nquad)
    r = 0.5 * (r2 - r1) * x + 0.5 * (r2 + r1)
    wq = wq * 0.5 * (r2 - r1)
    f = A * jv(ell, k0 * r) + B * yv(ell, k0 * r)
    g = kap * (A * jv(ell + 1, k0 * r) + B * yv(ell + 1, k0 * r))
    N = 2 * np.pi * np.sum(wq * (f * f + g * g) * r)
    mu = 2 * np.pi * np.sum(wq * f * g * r * r) / N          # q = 1
    sz = 2 * np.pi * np.sum(wq * (f * f - g * g) * r) / N
    J = ell + 0.5
    muB = 0.5
    fw = A * jv(ell, k0 * np.array([r1, r2])) + B * yv(ell, k0 * np.array([r1, r2]))
    gw = kap * (A * jv(ell + 1, k0 * np.array([r1, r2])) + B * yv(ell + 1, k0 * np.array([r1, r2])))
    wall_in = gw[0] / fw[0], gw[1] / fw[1]
    gE = 2 * E * mu / J if J != 0 else np.nan
    grest = 2 * mu / J if J != 0 else np.nan
    return dict(E=E, J=J, mu=mu / muB, sz=sz, gE=gE, grest=grest, ident=(2 * E * mu - (J + sz / 2)),
                walls=wall_in)


def part_A():
    print("A1: 2D Dirac annulus, own Bessel solver (infinite-mass walls)")
    s = annulus_state(200.0, 80.0, 0.0)
    print(f"    R=200 w=80 ell=0: E={s['E']:.6f} J={s['J']} mu/muB={s['mu']:.6f} <sz>={s['sz']:.6f} "
          f"walls g/f at (r1, r2) = ({s['walls'][0]:.12f}, {s['walls'][1]:.12f}) [infinite-mass: (-1, +1)]")
    check("A1 g_E (R=200, w=80, J=1/2) vs sa1 1.99927", s["gE"], 1.99927, 1e-5)
    check("A1 g_rest (R=200, w=80) vs sa1 1.99777", s["grest"], 1.99777, 1e-5)
    check("A1 identity 2E mu - (J + <sz>/2) = 0", s["ident"], 0.0, 1e-8)
    s0 = annulus_state(200.0, 80.0, -0.5)
    print(f"    Phi0/2 ell=-1/2 (J_kin=0): E={s0['E']:.8f} mu/muB={s0['mu']:.6f} <sz>={s0['sz']:.6f}")
    check("A1 Phi0/2 ground J_kin=0: mu/muB vs sa1 0.49926", s0["mu"], 0.49926, 1e-5)
    check("A1 identity at J_kin=0: 2E mu = <sz>/2", s0["ident"], 0.0, 1e-8)
    s1 = annulus_state(200.0, 80.0, 0.5)
    print(f"    Phi0/2 ell=+1/2 (J_kin=1): E={s1['E']:.8f} (ground {s0['E']:.8f})")
    check("A1 Phi0/2 J_kin=1: g_E vs sa1 1.49963", s1["gE"], 1.49963, 1e-5)
    check("A1 ordering: J_kin=0 below J_kin=1 with Phi0/2", float(s0["E"] < s1["E"]), 1.0, 0)
    sm = annulus_state(200.0, 80.0, -1.0)    # J = -1/2 without flux must lie above J = +1/2
    check("A1 ordering: J=+1/2 below J=-1/2 (no flux)", float(s["E"] < sm["E"]), 1.0, 0)
    st = annulus_state(20.0, 0.003, 0.0, kmin=100.0, kmax=1200.0, nscan=4000)
    print(f"    thin R=20 w=0.003: E={st['E']:.3f} <sz>={st['sz']:.6f} (massless strip: 2/pi = {2/np.pi:.6f})")
    check("A1 thin ring g_E vs sa1 1.63700", st["gE"], 1.63700, 1e-4)
    check("A1 identity thin ring", st["ident"] / st["E"], 0.0, 1e-8)
    for R, w in [(1.0, 0.4), (0.501, 0.2004), (3.17, 1.268)]:
        sx = annulus_state(R, w, 0.0)
        print(f"    R={R} w={w}: E={sx['E']:.5f} g_E={sx['gE']:.5f} g_rest={sx['grest']:.5f} "
              f"identity resid {sx['ident']:.1e}")
    sx = annulus_state(0.501, 0.2004, 0.0)
    check("A1 R=0.501 w=0.2004 g_E vs sa1 1.65886", sx["gE"], 1.65886, 2e-4)

    print("A2: self-stressed ring. Filament: U_E - U_B = (1/8 pi eps0) lam^2 R^2 ∫∫ (1-cos D)/d  (null current)")
    # units: e^2/(4 pi eps0) = alpha hbar c -> work in alpha*hbar*c = 1, R = 1
    val, _ = quad(lambda D: (1 - np.cos(D)) / (2 * np.sin(D / 2)), 0, 2 * np.pi, epsabs=1e-14, epsrel=1e-14)
    lam2 = 1.0 / (2 * np.pi) ** 2           # (e / 2 pi R)^2 in units e = 1
    dU = 0.5 * lam2 * 2 * np.pi * val       # (1/2) ∫dphi ∫dphi' kernel, with 1/(4 pi eps0) -> 1 (e^2 -> alpha hbar c)
    check("A2 filament (U_E - U_B) R / (alpha hbar c) vs 1/pi", dU, 1 / np.pi, 1e-12)
    # thick torus with surface charge, uniform in the tube angle: ring-ring kernels (exact elliptic forms)
    for a in [0.1, 0.03, 0.01]:
        n = 400
        th = (np.arange(n) + 0.5) * 2 * np.pi / n
        rho, z = 1 + a * np.cos(th), a * np.sin(th)
        dq = np.ones(n) / n                 # charge per ring (total 1)
        R1, R2 = np.meshgrid(rho, rho, indexing="ij")
        Z = z[:, None] - z[None, :]
        s2 = (R1 + R2) ** 2 + Z ** 2
        k2 = np.clip(4 * R1 * R2 / s2, 0, 1 - 1e-16)
        K, Ee = ellipk(k2), ellipe(k2)
        kk = np.sqrt(k2)
        # units 1/(4 pi eps0) = 1, c = 1  =>  mu0 = 4 pi. Unit ring charge potential (2/pi) K(k)/sqrt(s2).
        phiE = (2 / np.pi) * K / np.sqrt(s2)
        # coaxial mutual inductance M = mu0 sqrt(r1 r2) [(2/k - k) K - (2/k) E]; currents of a charge dq moving
        # at c on a ring of radius rho: I = dq / (2 pi rho). Pair energies: dq dq' phiE and I I' M.
        M = 4 * np.pi * np.sqrt(R1 * R2) * ((2 / kk - kk) * K - (2 / kk) * Ee)
        diff = phiE - M / (4 * np.pi ** 2 * R1 * R2)
        np.fill_diagonal(diff, 2 / (np.pi * rho))     # coincidence limit: ln(8 rho/d)/(pi rho) - (ln(8 rho/d) - 2)/(pi rho)
        dUa = 0.5 * np.sum(dq[:, None] * dq[None, :] * diff)
        print(f"    surface torus a/R={a}: (U_E-U_B) R/(alpha hbar c) = {dUa:.6f}  (1/pi = {1/np.pi:.6f}; "
              f"rel dev {dUa*np.pi-1:+.2e}; n = {n} tube rings)")
        if a == 0.01:
            check("A2 thick torus a/R=0.01: (U_E-U_B) pi R/(alpha hbar c) -> 1 (log cancels)", dUa * np.pi, 1.0,
                  1e-3)
    print("    (the thin-wire algebra: E_n = E/2 - U_E - U_B, J = R(E_n + 2U_B)/c = R(E/2 - (U_E - U_B))/c = hbar/2")
    print("     => R = lambda_C (1 + 2 alpha/pi), g = 2 E R/(hbar c) = 2 + 4 alpha/pi)")
    alpha = 7.2973525643e-3
    check("A2 g = 2 + 4 alpha/pi vs sa1 2.0092913", 2 + 4 * alpha / np.pi, 2.0092913, 1e-7)


# ======================================================================= B1: cube, mode sum
def cube_mode_sum(x, lam, nmax=None, chunk=24):
    """u_E(x), u_B(x) of the PEC unit cube vacuum with cutoff e^{-lam omega} (hbar = c = L = 1), minus the
    free values 3/(2 pi^2 lam^4) each. Modes: (n1,n2,n3), k = pi n. All n_i >= 1: two polarisations,
    sum_pol |e|^2/||e||^2 = 8 sum_i (1 - khat_i^2) f_i(x)^2 with f_x = c1 s2 s3, ...; |b|^2/||b||^2 the same with
    g_x = s1 c2 c3, .... One n_i = 0: one polarisation (A along that axis). Each mode carries hbar omega/4 in
    E and hbar omega/4 in B."""
    if nmax is None:
        nmax = int(np.ceil(40.0 / (np.pi * lam)))
    n = np.arange(0, nmax + 1)
    k = np.pi * n
    s = [np.sin(k * xi) ** 2 for xi in x]
    c = [np.cos(k * xi) ** 2 for xi in x]
    uE = uB = 0.0
    # all three >= 1, chunk over n1
    n23 = np.arange(1, nmax + 1)
    K2, K3 = np.meshgrid(np.pi * n23, np.pi * n23, indexing="ij")
    s2, c2 = np.meshgrid(s[1][1:], s[2][1:], indexing="ij"), np.meshgrid(c[1][1:], c[2][1:], indexing="ij")
    S2, S3 = s2
    C2, C3 = c2
    for i1 in range(1, nmax + 1):
        k1 = np.pi * i1
        kk2 = k1 * k1 + K2 * K2 + K3 * K3
        om = np.sqrt(kk2)
        wt = om / 4 * np.exp(-lam * om) * 8
        S1, C1 = s[0][i1], c[0][i1]
        h1, h2, h3 = 1 - k1 * k1 / kk2, 1 - K2 * K2 / kk2, 1 - K3 * K3 / kk2
        fE = h1 * C1 * S2 * S3 + h2 * S1 * C2 * S3 + h3 * S1 * S2 * C3
        fB = h1 * S1 * C2 * C3 + h2 * C1 * S2 * C3 + h3 * C1 * C2 * S3
        uE += np.sum(wt * fE)
        uB += np.sum(wt * fB)
    # exactly one zero index: n_a = 0, the other two (b, c) >= 1; E along a: |e|^2/||e||^2 = 4 s_b s_c;
    # b = curl e: components along b and c: 4 (k_c^2 s_b c_c + k_b^2 c_b s_c)/(k_b^2 + k_c^2)
    for a in range(3):
        b, cc = [i for i in range(3) if i != a]
        Kb, Kc = np.meshgrid(np.pi * n23, np.pi * n23, indexing="ij")
        Sb, Sc = np.meshgrid(s[b][1:], s[cc][1:], indexing="ij")
        Cb, Cc = np.meshgrid(c[b][1:], c[cc][1:], indexing="ij")
        kk2 = Kb * Kb + Kc * Kc
        om = np.sqrt(kk2)
        wt = om / 4 * np.exp(-lam * om) * 4
        uE += np.sum(wt * Sb * Sc)
        uB += np.sum(wt * (Kc * Kc * Sb * Cc + Kb * Kb * Cb * Sc) / kk2)
    free = 3 / (2 * np.pi ** 2 * lam ** 4)
    return uE - free, uB - free


def richardson(lams, vals, order=3):
    """Fit vals = a0 + a1 lam^2 + a2 lam^4 + ... ; return a0."""
    A = np.vander(np.asarray(lams) ** 2, order, increasing=True)
    coef, *_ = np.linalg.lstsq(A, np.asarray(vals), rcond=None)
    return coef[0]


def part_B1():
    print("B1: PEC cube, own mode sum with e^{-lam omega} cutoff, Richardson in lam^2 (no image sums)")
    for x, refs in [((0.5, 0.5, 0.5), (0.724583824125, -0.994208417322, -0.269624593197)),
                    ((0.5, 0.5, 0.2511886), (2.7825291434, -3.1434064597, -0.36087731634))]:
        lams = [0.10, 0.09, 0.08, 0.07, 0.06]
        rows = []
        t0 = time.time()
        for lam in lams:
            uE, uB = cube_mode_sum(x, lam)
            rows.append((uE, uB))
            print(f"    x={x} lam={lam}: uE={uE:+.6f} uB={uB:+.6f} T00={uE+uB:+.6f}  [{time.time()-t0:.0f} s]",
                  flush=True)
        rows = np.array(rows)
        uE0 = richardson(lams, rows[:, 0], 4)
        uB0 = richardson(lams, rows[:, 1], 4)
        print(f"    (3-term fit instead: uE={richardson(lams, rows[:, 0], 3):+.6f}, "
              f"uB={richardson(lams, rows[:, 1], 3):+.6f})")
        # T00 = (eps0 E^2 + B^2/mu0)/2 ; my u_E, u_B are already the two halves' energies (hbar omega/4 each)
        T0 = uE0 + uB0
        print(f"    extrapolated: uE={uE0:+.6f} uB={uB0:+.6f} T00={T0:+.6f}")
        check(f"B1 u_E{x} vs sa2", uE0, refs[0], 5e-4)
        check(f"B1 u_B{x} vs sa2", uB0, refs[1], 5e-4)
        check(f"B1 T00{x} vs sa2", T0, refs[2], 2e-4 if x[2] == 0.5 else 5e-4)
    print("    uniform translation-image part (K2's -Z3(2)/16pi^2 term): -16.5323159597617/(16 pi^2) = "
          f"{-16.5323159597617/(16*np.pi**2):.6f} hbar c/L^4 (contained in the centre value)")


# ======================================================================= B2: moving mirror
class Mirror:
    """1D field A(t,x) on [0, L(t)], A = 0 at both walls, c = 1. A = f(t - x) - f(t + x); the moving mirror
    imposes f(t + L(t)) = f(t - L(t)). Initial state (t <= 0, L = 1): mode-1 standing wave, f(u) = -(a/2) sin(pi u).
    L, Ld must accept numpy arrays. `sources` are the times where L is not smooth (ramp ends)."""

    def __init__(self, L, Ld, sources, a=1.0):
        self.L, self.Ld, self.a = L, Ld, a
        self.sources = list(sources)
        self.kinks = np.array([])

    def tstar(self, u, minus=False):
        """solve t + L(t) = u (or t - L(t) = u if minus) by Newton, vectorised."""
        u = np.asarray(u, float)
        t = u - (-1 if minus else 1) * self.L(u)
        for _ in range(60):
            if minus:
                d = (t - self.L(t) - u) / (1 - self.Ld(t))
            else:
                d = (t + self.L(t) - u) / (1 + self.Ld(t))
            t = t - d
            if np.max(np.abs(d)) < 1e-15:
                break
        return t

    def back(self, u):
        u = np.array(u, float)
        fac = np.ones_like(u)
        m = u > 1.0
        while np.any(m):
            ts = self.tstar(u[m])
            v = self.Ld(ts)
            fac[m] *= (1 - v) / (1 + v)
            u[m] = ts - self.L(ts)
            m = u > 1.0
        return u, fac

    def fp(self, u):
        u0, fac = self.back(u)
        return fac * (-(self.a / 2) * np.pi * np.cos(np.pi * u0))

    def f(self, u):
        u0, _ = self.back(u)
        return -(self.a / 2) * np.sin(np.pi * u0)

    def make_kinks(self, umax):
        """positions u where f' (or its derivatives) is not smooth: images of the source times."""
        ks = [s + float(self.L(np.array([s]))[0]) for s in self.sources]
        out = []
        while ks:
            u = ks.pop()
            if u > umax:
                continue
            out.append(u)
            tn = float(self.tstar(np.array([u]), minus=True)[0])      # t - L(t) = u  -> new kink at t + L(t)
            ks.append(tn + float(self.L(np.array([tn]))[0]))
        self.kinks = np.array(sorted(out))
        return self.kinks

    def energy(self, t, npan=400, ng=12):
        L = float(self.L(np.array([t]))[0])
        lo, hi = t - L, t + L
        edges = np.union1d(np.linspace(lo, hi, npan + 1), self.kinks[(self.kinks > lo) & (self.kinks < hi)])
        x, w = np.polynomial.legendre.leggauss(ng)
        a, b = edges[:-1, None], edges[1:, None]
        uu = (0.5 * (b - a) * x + 0.5 * (b + a)).ravel()
        ww = (0.5 * (b - a) * w).ravel()
        return np.sum(ww * self.fp(uu) ** 2)

    def power_on_wall(self, t):
        """field -> wall power F v with F = (1/2)(1 - v^2) A_x^2 at the wall; A_x = -f'(t-L) - f'(t+L)."""
        L, v = self.L(t), self.Ld(t)
        Ax = -self.fp(t - L) - self.fp(t + L)
        return 0.5 * (1 - v * v) * Ax * Ax * v

    def work(self, tgrid, ng=12, sub=40):
        """W(t) = ∫_0^t F v dt' on tgrid (composite Gauss-Legendre; panel edges include the kink times)."""
        ktimes = self.tstar(self.kinks) if self.kinks.size else np.array([])
        ktimes2 = self.tstar(self.kinks, minus=True) if self.kinks.size else np.array([])
        x, w = np.polynomial.legendre.leggauss(ng)
        W = [0.0]
        for i in range(1, tgrid.size):
            t0, t1 = tgrid[i - 1], tgrid[i]
            extra = np.concatenate([ktimes, ktimes2, self.sources])
            edges = np.union1d(np.linspace(t0, t1, sub + 1), extra[(extra > t0) & (extra < t1)])
            a, b = edges[:-1, None], edges[1:, None]
            tt = (0.5 * (b - a) * x + 0.5 * (b + a)).ravel()
            ww = (0.5 * (b - a) * w).ravel()
            W.append(W[-1] + np.sum(ww * self.power_on_wall(tt)))
        return np.array(W)

    def mode1(self, t, n=800):
        L = float(self.L(np.array([t]))[0])
        x, w = np.polynomial.legendre.leggauss(n)
        xx = 0.5 * L * (x + 1)
        ww = 0.5 * L * w
        A = self.f(t - xx) - self.f(t + xx)
        At = self.fp(t - xx) - self.fp(t + xx)
        k = np.pi / L
        q = (2 / L) * np.sum(ww * A * np.sin(k * xx))
        p = (2 / L) * np.sum(ww * At * np.sin(k * xx))
        return (L / 4) * (p * p + k * k * q * q), k


def c2_ramp(T, L0=1.0, L1=0.5):
    """L(t) = L0 + (L1 - L0) s(t/T), s = 10 τ^3 - 15 τ^4 + 6 τ^5 (s', s'' vanish at both ends: C2)."""
    def L(t):
        tau = np.clip(np.asarray(t, float) / T, 0.0, 1.0)
        return L0 + (L1 - L0) * (10 * tau ** 3 - 15 * tau ** 4 + 6 * tau ** 5)

    def Ld(t):
        tau = np.asarray(t, float) / T
        inside = (tau > 0) & (tau < 1)
        return np.where(inside, (L1 - L0) * (30 * tau ** 2 - 60 * tau ** 3 + 30 * tau ** 4) / T, 0.0)
    vmax = abs(L1 - L0) * 30 / 16 / T
    return L, Ld, vmax


def part_B2():
    print("B2: own characteristics solver f(t + L) = f(t - L) (Moore-type), mode-1 start, c = 1")
    for vtarget in [0.05, 0.02]:
        T = 0.5 * 30 / 16 / vtarget
        L, Ld, vmax = c2_ramp(T)
        m = Mirror(L, Ld, sources=[0.0, T])
        tend = T + 4
        m.make_kinks(tend + 2)
        E0 = m.energy(0.0)
        tg = np.linspace(0, tend, 81)
        W = m.work(tg)
        Es = np.array([m.energy(t) for t in tg])
        led = np.max(np.abs(Es + W - E0)) / E0
        EL = Es[-1] * float(L(np.array([tend]))[0]) / E0 - 1
        E1, k1 = m.mode1(tend)
        J1, J10 = E1 / k1, m.mode1(0.0)[0] / np.pi
        print(f"    C2 ramp 1 -> 1/2, v_max = {vmax:.3f}, T = {T:.2f}: E_end/E0 = {Es[-1]/E0:.9f} (adiabatic: 2), "
              f"max |E + W - E0|/E0 = {led:.1e}; E L/(E0 L0) - 1 = {EL:+.2e}; E1/omega1 change {J1/J10-1:+.2e}; "
              f"mode-1 share {E1/Es[-1]:.10f}; kinks used {m.kinks.size}", flush=True)
        check(f"B2 ledger closure, C2 ramp (v={vtarget})", led, 0.0, 1e-10)
        check(f"B2 E*L conserved after a C2 ramp (v={vtarget})", abs(EL), 0.0, 1e-5)
    eps = 0.005
    L = lambda t: 1 + eps * np.sin(2 * np.pi * np.maximum(np.asarray(t, float), 0.0))
    Ld = lambda t: np.where(np.asarray(t, float) > 0, eps * 2 * np.pi * np.cos(2 * np.pi * np.asarray(t, float)), 0.0)
    m = Mirror(L, Ld, sources=[0.0])
    m.make_kinks(64.0)
    E0 = m.energy(0.0)
    m.make_kinks(204.0)
    tt = np.arange(30.0, 61.0, 2.0)
    Es = np.array([m.energy(t, npan=4000, ng=8) for t in tt])
    rate = np.polyfit(tt, np.log(Es), 1)[0]
    print(f"    shaking eps={eps} (L = 1 + eps sin 2 pi t, Omega = 2 omega1, outward first): E(30)/E0 = {Es[0]/E0:.3f}, "
          f"E(60)/E0 = {Es[-1]/E0:.3f}; growth rate on [30, 60] = {rate/(eps*np.pi):.4f} eps omega1; kinks {m.kinks.size}",
          flush=True)
    # my pre-registered check (rate on [30, 60] = 2 eps omega1 within 3 %) FAILED: the outward-first transient is
    # long. Kept as stated; the two comparisons below were added afterwards (post hoc), see the scratchpad.
    check("B2 parametric growth rate on [30,60] / (2 eps omega1) [pre-registered, FAILS]", rate / (2 * eps * np.pi),
          1.0, 0.03)
    check("B2 growth rate on [30,60] vs sa2 1.365 eps omega1 (same phase) [post hoc]", rate / (eps * np.pi), 1.365,
          0.01, rel=True)
    tt = np.arange(120.0, 201.0, 4.0)
    Es = np.array([m.energy(t, npan=12000, ng=8) for t in tt])
    rate = np.polyfit(tt, np.log(Es), 1)[0]
    print(f"    late window [120, 200]: E(200)/E0 = {Es[-1]/E0:.2f}; rate = {rate/(eps*np.pi):.5f} eps omega1 "
          f"(Doppler per round trip ln[(1+v)/(1-v)]/2 = {np.log((1+2*np.pi*eps)/(1-2*np.pi*eps))/2/(eps*np.pi):.5f})",
          flush=True)
    check("B2 late growth rate on [120,200] / (2 eps omega1) [post hoc]", rate / (2 * eps * np.pi), 1.0, 0.01)
    tg = np.linspace(0, 20, 41)
    W = m.work(tg, sub=60)
    Es = np.array([m.energy(t, npan=1000) for t in tg])
    led = np.max(np.abs(Es + W - E0)) / np.max(Es)
    print(f"    shaking ledger over t in [0, 20]: max |E + W - E0| / max E = {led:.1e} (E grew x{Es[-1]/E0:.2f})")
    check("B2 ledger closure, shaking", led, 0.0, 1e-9)


# ======================================================================= C: speed limits
def part_C():
    print("C1 memory: qubit + discrete Lorentzian bath, single-excitation sector (own construction)")
    g = 1.0
    for x, ref in [(0.1, 1.6794), (0.5, 2.4184), (0.9, 6.1727)]:
        lam = 2 * g * x                                  # half-width of the Lorentzian
        M = 4001
        Wd = 400 * lam if lam > 0 else 40
        om = np.linspace(-Wd, Wd, M)                     # bath frequencies relative to the qubit (resonant)
        dom = om[1] - om[0]
        Jw = (g * g * lam / np.pi) / (om ** 2 + lam ** 2)  # spectral density, ∫ J = g^2 (up to the tails)
        gk = np.sqrt(Jw * dom)
        H = np.zeros((M + 1, M + 1))
        H[0, 1:] = H[1:, 0] = gk
        H[np.arange(1, M + 1), np.arange(1, M + 1)] = om
        ev, V = np.linalg.eigh(H)
        c0 = V[0, :]
        ts = np.linspace(0.01, 1.5 * ref, 3000)
        amp = (np.exp(-1j * np.outer(ts, ev)) * (c0 * c0)[None, :]).sum(axis=1)
        Pe = np.abs(amp) ** 2
        # first zero of P_e: |amp| has a simple zero; Re(amp) changes sign there (amp is ~real at resonance)
        re = amp.real
        i = np.nonzero(np.sign(re[:-1]) * np.sign(re[1:]) < 0)[0][0]
        t1 = brentq(lambda t: np.real(np.sum(np.exp(-1j * t * ev) * c0 * c0)), ts[i], ts[i + 1])
        pmin = abs(np.sum(np.exp(-1j * t1 * ev) * c0 * c0)) ** 2
        sig = np.sqrt(np.sum(gk ** 2))                   # global sigma_E of |e, vac>
        print(f"    x={x}: discrete bath t1 g = {t1*g:.5f} (formula (pi/2+asin x)/sqrt(1-x^2) = "
              f"{(np.pi/2+np.arcsin(x))/np.sqrt(1-x*x):.5f}); P_e(t1) = {pmin:.1e}; global sigma_E = {sig:.5f} g; "
              f"t1 / (pi/(2 sigma_E)) = {t1/(np.pi/(2*sig)):.4f}")
        check(f"C1 first exact 100% time (x={x}) vs formula", t1 * g, (np.pi / 2 + np.arcsin(x)) / np.sqrt(1 - x * x),
              2e-3, rel=True)
        check(f"C1 never earlier than global MT (x={x})", float(t1 >= np.pi / (2 * sig) - 1e-9), 1.0, 0)

    print("C1 drive: tilted strong field (state near the instantaneous ground state, field tilted by th out of plane)")
    from scipy.integrate import solve_ivp
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.array([[1, 0], [0, -1]], complex)
    for th in [0.5, 0.1]:
        Om = 1.0
        speed = Om * np.sin(th)                          # Bloch-vector angular speed
        Ttot = np.pi / speed

        def H(t):
            phi = speed * t                              # target Bloch vector r = (sin phi, 0, cos phi)
            r = np.array([np.sin(phi), 0, np.cos(phi)])
            yv_ = np.array([0, 1.0, 0])
            n = -np.cos(th) * r + np.sin(th) * yv_       # anti-aligned (state ~ ground), tilted by th
            return 0.5 * Om * (n[0] * sx + n[1] * sy + n[2] * sz)

        def rhs(t, y):
            return -1j * (H(t) @ y)
        y0 = np.array([1, 0], complex)
        sol = solve_ivp(rhs, (0, Ttot), y0, rtol=1e-11, atol=1e-12, dense_output=True)
        tt = np.linspace(0, Ttot, 4001)
        ys = sol.sol(tt)
        F = np.abs(ys[0]) ** 2
        sigE, gap = [], []
        for j, t in enumerate(tt):
            Hm = H(t)
            psi = ys[:, j]
            e1 = np.real(np.conj(psi) @ Hm @ psi)
            e2 = np.real(np.conj(psi) @ Hm @ Hm @ psi)
            sigE.append(np.sqrt(max(e2 - e1 * e1, 0)))
            gap.append(e1 - (-0.5 * Om))
        intS = np.trapezoid(sigE, tt)
        intML = np.trapezoid(gap, tt)
        print(f"    th={th}: F(T) = {F[-1]:.2e} (orthogonal), ∫sigma_E dt/(pi/2) = {intS/(np.pi/2):.6f}, "
              f"∫<H-E0> dt/(pi/2) = {intML/(np.pi/2):.6f}, tan(th/2) = {np.tan(th/2):.6f}")
        check(f"C1 tilted drive: ML ratio = tan(th/2) (th={th})", intML / (np.pi / 2), np.tan(th / 2), 1e-5)
        check(f"C1 tilted drive: MT saturated (th={th})", intS / (np.pi / 2), 1.0, 1e-5)

    print("C3 spin j")
    for j in [1, 5, 10, 50]:
        print(f"    j={j}: cat orthogonal at pi/(2j) = {np.degrees(np.pi/(2*j)):.3f} deg; coherent 99% at "
              f"{np.degrees(2*np.arccos(0.01**(1/(4*j)))):.2f} deg")
    check("C3 coherent j=10 99% angle (deg) vs 54", np.degrees(2 * np.arccos(0.01 ** (1 / 40))), 54.0, 0.5)
    from scipy.special import eval_legendre
    j = 50
    xs = np.linspace(1e-4, 0.2, 20001)
    vals = eval_legendre(j, np.cos(xs))
    i = np.nonzero(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0][0]
    z = brentq(lambda a: eval_legendre(j, np.cos(a)), xs[i], xs[i + 1])
    print(f"    Dicke |j,0> about x, j=50: first orthogonality {np.degrees(z):.4f} deg vs 2.405/(j+1/2) = "
          f"{np.degrees(2.404825557695773/(j+0.5)):.4f} deg; sa3: 2.73 deg")
    check("C3 Dicke j=50 first zero (deg) vs sa3 2.73", np.degrees(z), 2.73, 0.01)


# ======================================================================= D1: FPUT
def part_D1():
    from numba import njit
    print("D1: own beta-FPUT code (fixed ends, beta = 1, E = 0.01 N, mode 1 + 1e-8 noise, Yoshida-4, dt = 0.1)")

    @njit(cache=False)
    def force(q, beta):
        N = q.size
        F = np.empty(N)
        for i in range(N):
            ql = q[i - 1] if i > 0 else 0.0
            qr = q[i + 1] if i < N - 1 else 0.0
            d1, d2 = q[i] - ql, qr - q[i]
            F[i] = (d2 + beta * d2 ** 3) - (d1 + beta * d1 ** 3)
        return F

    @njit(cache=False)
    def run(q, p, beta, dt, nsteps):
        w1 = 1.0 / (2.0 - 2.0 ** (1.0 / 3.0))
        w0 = -(2.0 ** (1.0 / 3.0)) * w1
        cs = (w1, w0, w1)
        for _ in range(nsteps):
            for c in cs:
                p += 0.5 * c * dt * force(q, beta)
                q += c * dt * p
                p += 0.5 * c * dt * force(q, beta)
        return q, p

    def energy(q, p, beta):
        d = np.diff(np.concatenate(([0.0], q, [0.0])))
        return 0.5 * np.sum(p * p) + np.sum(0.5 * d * d + 0.25 * beta * d ** 4)

    def modes(N):
        n = np.arange(1, N + 1)
        S = np.sqrt(2.0 / (N + 1)) * np.sin(np.outer(n, n) * np.pi / (N + 1))
        w = 2 * np.sin(n * np.pi / (2 * (N + 1)))
        return S, w

    beta, dt = 1.0, 0.1
    out = {}
    for N, expect in [(16, "frozen"), (24, "broken"), (31, "frozen"), (33, "broken"), (37, "frozen")]:
        S, w = modes(N)
        fr = []
        for seed in [11, 12]:
            rng = np.random.default_rng(1000 + 10 * N + seed)
            E = 0.01 * N
            Q = np.zeros(N)
            P = np.zeros(N)
            Q[0] = np.sqrt(2 * E * (1 - 1e-8)) / w[0]
            ph = rng.uniform(0, 2 * np.pi, N - 1)
            a = np.sqrt(2 * E * 1e-8 / (N - 1))
            Q[1:] = a * np.cos(ph) / w[1:]
            P[1:] = a * np.sin(ph)
            q, p = S @ Q, S @ P
            s = brentq(lambda s: energy(s * q, s * p, beta) - E, 0.5, 1.5)   # exact nonlinear energy E
            q, p = s * q, s * p
            E0 = energy(q, p, beta)
            evenmax = 0.0
            t = 0.0
            for chunk in range(100):              # 100 x 2000 time units = 2e5
                q, p = run(q, p, beta, dt, 20000)
                t += 2000.0
                Qm, Pm = S @ q, S @ p
                Ek = 0.5 * (Pm ** 2 + (w * Qm) ** 2)
                ev = Ek[1::2].sum() / Ek.sum()    # modes 2, 4, 6, ...
                evenmax = max(evenmax, ev)
            fr.append(evenmax)
            print(f"    N={N} seed {seed}: max even-mode share to t=2e5: {evenmax:.2e}; "
                  f"energy error {abs(energy(q, p, beta)-E0)/E0:.1e}", flush=True)
        got = "broken" if min(fr) > 1e-3 else ("frozen" if max(fr) < 1e-6 else "mixed")
        out[N] = got
        check(f"D1 own FPUT N={N}: {got} (sa4: {expect})", float(got == expect), 1.0, 0)


# ======================================================================= D3: XXZ ED
def part_D3():
    print("D3: own random-field XXZ ED (J = Delta = 1, h_i ~ U[-1, 1], open, Sz = 0), mid product starts, "
          "diagonal-ensemble meter e^S/D (own seeds)")
    from itertools import combinations

    def build(N, h):
        st = np.array(sorted(sum(1 << i for i in c) for c in combinations(range(N), N // 2)))
        idx = {s: i for i, s in enumerate(st)}
        D = st.size
        H = np.zeros((D, D))
        for a, s in enumerate(st):
            sp = [((s >> i) & 1) - 0.5 for i in range(N)]
            H[a, a] = sum(sp[i] * sp[i + 1] for i in range(N - 1)) + sum(h[i] * sp[i] for i in range(N))
            for i in range(N - 1):
                if ((s >> i) & 1) != ((s >> (i + 1)) & 1):
                    H[a, idx[s ^ ((1 << i) | (1 << (i + 1)))]] = 0.5
        return H, st

    for N, nreal, ref, tol in [(12, 40, 0.8892, 0.02), (14, 40, 0.9263, 0.015)]:   # N=14 first run: 12 real. -> 0.9168
        vals = []
        t0 = time.time()
        for r in range(nreal):
            rng = np.random.default_rng([777, N, r])
            h = rng.uniform(-1, 1, N)
            H, st = build(N, h)
            dg = np.diag(H)
            neel = sum(1 << i for i in range(0, N, 2))
            order = np.argsort(np.abs(dg - dg.mean()))
            cands = [s for s in order[:12] if st[s] != neel]
            starts = rng.choice(cands, size=3, replace=False)
            ev, V = np.linalg.eigh(H)
            V2 = V * V
            for s0 in starts:
                cn2 = V2[s0, :]                          # |<n|s0>|^2
                m = V2 @ cn2                             # diagonal ensemble over configurations
                q = m[m > 0]
                vals.append(np.exp(-np.sum(q * np.log(q))) / m.size)
        vals = np.array(vals).reshape(nreal, 3)
        per = vals.mean(axis=1)                                     # starts within a realisation are correlated
        mean, se = per.mean(), per.std(ddof=1) / np.sqrt(nreal)
        print(f"    N={N}: {nreal} realisations x 3 starts: meter {mean:.4f} ± {se:.4f} "
              f"(sa4: {ref}); {nreal} realisation means: s.e. {se:.4f}, min {per.min():.3f}, max {per.max():.3f} "
              f"[{time.time()-t0:.0f} s]", flush=True)
        check(f"D3 own ED time-averaged meter N={N}", mean, ref, tol)


# ======================================================================= E: small items
def part_E():
    print("E1: K6 claims 13 and 15 for exactly periodic states, energies E0 + hbar*omega*k_n, k_n integers")
    rng = np.random.default_rng(2026)
    worst15, worst13, n = 0.0, 0.0, 0
    tight2 = []
    phis = np.linspace(0, 2 * np.pi, 4001)
    for trial in range(10000):
        M = rng.integers(2, 6)
        ks = np.sort(rng.choice(np.arange(0, rng.integers(M, 12)), size=M, replace=False))
        ks = ks - ks[0]
        if np.gcd.reduce(ks[1:]) != 1:
            continue                                   # omega must be the fundamental (exact period 2 pi/omega)
        p = rng.dirichlet(np.ones(M) * rng.choice([0.2, 1, 5]))
        amp = (p[None, :] * np.exp(1j * np.outer(phis, ks))).sum(axis=1)
        # refine the minimum of |amp|^2 near the grid minimum
        i = np.argmin(np.abs(amp))
        from scipy.optimize import minimize_scalar
        res = minimize_scalar(lambda x: abs(np.sum(p * np.exp(1j * x * ks))) ** 2,
                              bounds=(phis[max(i - 1, 0)], phis[min(i + 1, phis.size - 1)]), method="bounded",
                              options={"xatol": 1e-12})
        Fmin = min(res.fun, np.abs(amp[i]) ** 2)
        var = np.sum(p * ks ** 2) - np.sum(p * ks) ** 2
        mean = np.sum(p * ks)
        # claim 15 <=> F_min >= 1 - 4 Var(k)  (ticks/s = omega/2pi <= 2 sigma_E / (h sqrt(1 - F_min)))
        worst15 = max(worst15, (1 - 4 * var) - Fmin)
        # claim 13 <=> sqrt(F_min) >= 1 - 2 <k>
        worst13 = max(worst13, (1 - 2 * mean) - np.sqrt(Fmin))
        n += 1
    for q in [0.1, 0.3, 0.5, 0.8]:
        ph = np.linspace(0, 2 * np.pi, 20001)
        Fmin2 = np.min(np.abs((1 - q) + q * np.exp(1j * ph)) ** 2)     # numerical minimum over a period
        tight2.append((1 - 4 * q * (1 - q)) - Fmin2)
    print(f"    {n} random periodic states (2-5 levels): max of (1 - 4Var) - F_min = {worst15:.2e} (<= 0 means "
          f"claim 15 holds); max of (1 - 2<k>) - sqrt(F_min) = {worst13:.2e} (claim 13)")
    print(f"    two-level states: (1 - 4Var) - F_min = {np.max(np.abs(tight2)):.1e} for q = 0.1 ... 0.8 (equality)")
    check("E1 claim 15: no violation", float(worst15 <= 1e-12), 1.0, 0)
    check("E1 claim 13: no violation", float(worst13 <= 1e-12), 1.0, 0)
    check("E1 claim 15 tight for every two-level state", float(np.max(np.abs(tight2)) < 1e-12), 1.0, 0)

    print("E3: metaplectic sign. N oscillators: exp(-i 2pi H), H = sum (n_i + 1/2) -> (-1)^N; spatial 2pi rotation "
          "exp(-i 2pi L_z) (N = 2, 3) -> +1 on every state")
    nmax = 6
    for N in [1, 2, 3]:
        print(f"    N={N}: exp(-i 2 pi H) on the ground state = {np.exp(-1j*2*np.pi*N/2).real:+.0f}")
        check(f"E3 (-1)^N, N={N}", np.exp(-1j * 2 * np.pi * N / 2).real, (-1) ** N, 1e-12)
    # L_z = i(a_x a_y^dag - a_x^dag a_y) on a truncated 2D Fock space: integer spectrum
    a = np.diag(np.sqrt(np.arange(1, nmax)), 1)
    I = np.eye(nmax)
    ax, ay = np.kron(a, I), np.kron(I, a)
    Lz = 1j * (ax @ ay.conj().T - ax.conj().T @ ay)
    ntot = np.kron(np.diag(np.arange(nmax)), I) + np.kron(I, np.diag(np.arange(nmax)))
    keep = np.diag(ntot) < nmax          # complete shells only (Lz conserves n_x + n_y)
    ev = np.linalg.eigvalsh(Lz[np.ix_(keep, keep)])
    print(f"    L_z eigenvalues on complete shells: {np.unique(np.round(ev, 10))}")
    check("E3 L_z spectrum is integer (2 pi rotation = +1)", np.max(np.abs(ev - np.round(ev))), 0.0, 1e-10)


if __name__ == "__main__":
    parts = sys.argv[1:] or ["A", "C", "E"]
    t0 = time.time()
    for p in parts:
        {"A": part_A, "B1": part_B1, "B2": part_B2, "C": part_C, "D1": part_D1, "D3": part_D3, "E": part_E}[p]()
    npass = sum(ok for _, ok in RESULTS)
    print(f"\n{npass}/{len(RESULTS)} PASS  ({time.time() - t0:.0f} s)")
    for name, ok in RESULTS:
        if not ok:
            print("  FAIL:", name)
