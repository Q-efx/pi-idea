"""K7 lead: independent re-checks of the subagents' key numbers (own code; no sa*_ imports).

Run from the project root:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
        .venv/bin/python experiments/k7/k7_verify.py            # ~2-3 min
Writes experiments/k7/k7_verify_log.txt and k7_verify_results.json.
Predictions for every check were posted in research/SCRATCHPAD.md ([K7] 2026-12-01 11:06) before this code ran.
"""
import json
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy import constants as K
from scipy import integrate, optimize, special

OUT = Path(__file__).resolve().parent
LOG = []
RES = {}
NPASS = [0, 0]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def check(name, value, target, tol, rel=True, note=""):
    err = abs(value - target) / (abs(target) if rel else 1.0)
    ok = err <= tol
    NPASS[0] += ok
    NPASS[1] += 1
    RES[name] = dict(value=float(value), target=float(target), err=float(err), tol=tol, ok=bool(ok))
    log(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.10g} vs {target:.10g} ({'rel' if rel else 'abs'} err {err:.2e}, tol {tol:g}) {note}")
    return ok


G, c, hbar, kB = K.G, K.c, K.hbar, K.k
mu0 = K.mu_0

# =====================================================================================================
# A1  suction / refill
# =====================================================================================================
def sec_A1():
    log("\n=== A1: gas into vacuum, refilling the cube, Torricelli ===")
    g, Rs, T0, p0 = 1.4, 287.05, 293.15, 101325.0
    rho0 = p0 / (Rs * T0)
    c0 = np.sqrt(g * p0 / rho0)
    check("A1 c0 [m/s]", c0, 343.23, 1e-4)
    check("A1 escape front 2c0/(g-1) [m/s]", 2 * c0 / (g - 1), 1716.16, 1e-5)

    def fan(x, t):
        u = 2 / (g + 1) * (c0 + x / t)
        cs = c0 - (g - 1) / 2 * u
        rho = rho0 * (cs / c0) ** (2 / (g - 1))
        p = p0 * (cs / c0) ** (2 * g / (g - 1))
        return u, cs, rho, p

    t = 1e-3
    xa, xb = -c0 * t, 2 * c0 * t / (g - 1)
    mom = integrate.quad(lambda x: fan(x, t)[2] * fan(x, t)[0], xa, xb, epsabs=0, epsrel=1e-13, limit=200)[0]
    check("A1 exact fan: int rho u dx / (p0 t)", mom / (p0 * t), 1.0, 1e-10)
    ke = integrate.quad(lambda x: 0.5 * fan(x, t)[2] * fan(x, t)[0] ** 2, xa, xb, epsabs=0, epsrel=1e-13, limit=200)[0]
    check("A1 exact fan: KE/(p0 c0 t) = 2/(3g-1) (sa1 closed form)", ke / (p0 * c0 * t), 2 / (3 * g - 1), 1e-9)
    # parcel acceleration by central differences of the exact field at random interior points
    rng = np.random.default_rng(7)
    worst = 0.0
    for _ in range(200):
        tt = rng.uniform(0.5e-3, 2e-3)
        x = rng.uniform(-0.95 * c0 * tt, 0.95 * 2 * c0 * tt / (g - 1))
        u, cs, rho, p = fan(x, tt)
        h, k = 1e-6 * c0 * tt, 1e-6 * tt
        dudt = (fan(x, tt + k)[0] - fan(x, tt - k)[0]) / (2 * k)
        dudx = (fan(x + h, tt)[0] - fan(x - h, tt)[0]) / (2 * h)
        dpdx = (fan(x + h, tt)[3] - fan(x - h, tt)[3]) / (2 * h)
        DuDt = dudt + u * dudx
        target = 2 * cs / ((g + 1) * tt)
        worst = max(worst, abs(DuDt - target) / (2 * c0 / ((g + 1) * tt)), abs(-dpdx / rho - target) / (2 * c0 / ((g + 1) * tt)))
    check("A1 Du/Dt = -(1/rho)dp/dx = 2c/((g+1)t) (max err / head value, 200 pts)", worst, 0.0, 1e-6, rel=False)
    log(f"    at the vacuum edge c = 0, so Du/Dt = 0; at the fan head Du/Dt = 2c0/((g+1)t)")

    # ---- quiet-reservoir orifice model (0D, isentropic nozzle) ---------------------------------
    cv, cp = Rs / (g - 1), g * Rs / (g - 1)
    V, A = 1.0, 1e-3
    pcrit = (2 / (g + 1)) ** (g / (g - 1))

    def mdot(p):
        r = max(min(p / p0, 1.0), 0.0)
        if r <= pcrit:
            f = np.sqrt(g) * (2 / (g + 1)) ** ((g + 1) / (2 * (g - 1)))
        else:
            f = np.sqrt(2 * g / (g - 1) * (r ** (2 / g) - r ** ((g + 1) / g)))
        return A * p0 / np.sqrt(Rs * T0) * f

    def rhs(t_, y):
        m, U = y
        p = (g - 1) * U / V
        md = mdot(p)
        return [md, md * cp * T0]

    ev = lambda t_, y: (g - 1) * y[1] / V - p0 * (1 - 1e-12)
    ev.terminal = True
    sol = integrate.solve_ivp(rhs, [0, 100], [1e-12, 1e-12 * cp * T0], rtol=1e-12, atol=1e-15, events=ev, method="DOP853")
    m, U = sol.y[:, -1]
    Tm = U / (m * cv)
    check("A1 quiet reservoir: T_mean / (g T0)", Tm / (g * T0), 1.0, 1e-9)
    check("A1 quiet reservoir: m / (rho0 V / g)", m / (rho0 * V / g), 1.0, 1e-9)
    check("A1 work p0V0 = p0V/g [kJ]", p0 * V / g / 1e3, 72.375, 1e-4)
    log(f"    fill time with A = 10 cm^2: {sol.t[-1]:.2f} s; T_mean = {Tm - 273.15:.2f} C")

    # ---- my own 1D Euler: uniform tube, long reservoir + closed 1 m 'cube' -----------------------
    t_start = time.time()
    Lr, Lc, dx = 30.0, 1.0, 0.01
    x = np.arange(-Lr + dx / 2, Lc, dx)
    N = x.size
    cube = x > 0
    floor = 1e-9
    rho = np.where(cube, rho0 * floor, rho0)
    pr = np.where(cube, p0 * floor, p0)
    U_ = np.stack([rho, np.zeros(N), pr / (g - 1)])

    def prim(U_):
        r = np.maximum(U_[0], 1e-14 * rho0)
        u = U_[1] / r
        p = np.maximum((g - 1) * (U_[2] - 0.5 * r * u * u), 1e-14 * p0)
        return r, u, p

    def flux_hll(rL, uL, pL, rR, uR, pR):
        cL, cR = np.sqrt(g * pL / rL), np.sqrt(g * pR / rR)
        SL = np.minimum(uL - cL, uR - cR)
        SR = np.maximum(uL + cL, uR + cR)
        EL, ER = pL / (g - 1) + 0.5 * rL * uL ** 2, pR / (g - 1) + 0.5 * rR * uR ** 2
        UL = np.stack([rL, rL * uL, EL]); UR = np.stack([rR, rR * uR, ER])
        FL = np.stack([rL * uL, rL * uL ** 2 + pL, (EL + pL) * uL]); FR = np.stack([rR * uR, rR * uR ** 2 + pR, (ER + pR) * uR])
        Fh = (SR * FL - SL * FR + SL * SR * (UR - UL)) / (SR - SL)
        return np.where(SL >= 0, FL, np.where(SR <= 0, FR, Fh)), np.max(np.maximum(abs(SL), abs(SR)))

    def minmod(a, b):
        return np.where(a * b > 0, np.sign(a) * np.minimum(abs(a), abs(b)), 0.0)

    def rhs_euler(U_):
        r, u, p = prim(U_)
        # ghost cells: left transmissive, right reflecting wall
        r = np.concatenate([[r[0], r[0]], r, [r[-1], r[-2]]])
        u = np.concatenate([[u[0], u[0]], u, [-u[-1], -u[-2]]])
        p = np.concatenate([[p[0], p[0]], p, [p[-1], p[-2]]])
        out = []
        for q in (r, u, p):
            s = minmod(q[1:-1] - q[:-2], q[2:] - q[1:-1])
            qL = q[1:-1] + 0.5 * s  # left state at interface i+1/2 from cell i
            qR = q[1:-1] - 0.5 * s
            out.append((qL[:-1], qR[1:]))
        F, smax = flux_hll(out[0][0], out[1][0], out[2][0], out[0][1], out[1][1], out[2][1])
        return -(F[:, 1:] - F[:, :-1]) / dx, smax

    t_, tend = 0.0, 0.12
    hist = []
    while t_ < tend:
        k1, smax = rhs_euler(U_)
        dt = min(0.4 * dx / smax, tend - t_)
        U1 = U_ + dt * k1
        k2, _ = rhs_euler(U1)
        U_ = 0.5 * (U_ + U1 + dt * k2)
        U_[0] = np.maximum(U_[0], 1e-14 * rho0)
        t_ += dt
        if len(hist) == 0 or t_ - hist[-1][0] > 2e-3:
            r, u, p = prim(U_)
            mc = U_[0, cube].sum() * dx
            Eint = (p[cube] / (g - 1)).sum() * dx
            hist.append((t_, mc, Eint / (mc * cv), p[cube].mean() / p0))
    r, u, p = prim(U_)
    mc = U_[0, cube].sum() * dx
    Tbar = (p[cube] / (g - 1)).sum() * dx / (mc * cv)
    log(f"    own 1D Euler (MUSCL-HLL, dx = 1 cm, {N} cells, t = {tend} s, {time.time() - t_start:.0f} s wall): "
        f"cube p/p0 = {p[cube].mean() / p0:.4f}, max|u| = {abs(u[cube]).max():.2f} m/s")
    for h in hist[::10]:
        log(f"      t = {h[0] * 1e3:6.1f} ms  m_cube = {h[1]:.4f} kg  T_mean = {h[2]:.1f} K  p/p0 = {h[3]:.4f}")
    check("A1 uniform tube: T_mean/(g T0) (sa1: 0.844)", Tbar / (g * T0), 0.844, 0.02 / 0.844)
    check("A1 uniform tube: m/(rho0 V/g) (sa1: 1.18)", mc / (rho0 / g), 1.18, 0.03 / 1.18)

    # ---- effusion rate equations (f = 5) ----------------------------------------------------------
    f = 5

    def eff(t_, z):
        X, Y = z  # X = N/N0, Y = N T/(N0 T0)
        tau = Y / X
        return [1 - X * np.sqrt(tau), (f + 1) / f * (1 - X * tau ** 1.5)]

    s = integrate.solve_ivp(eff, [1e-10, 30], [1e-10, 1e-10 * (f + 1) / f], rtol=1e-11, atol=1e-16, dense_output=True)
    tt = np.linspace(1e-6, 30, 300001)
    X, Y = s.sol(tt)
    tau = Y / X
    check("A1 effusion first-in T [C]", tau[0] * T0 - 273.15, 78.63, 1e-3)
    check("A1 effusion: T monotone decreasing (max increase)", max(np.diff(tau).max(), 0.0), 0.0, 1e-12, rel=False)
    check("A1 effusion end T [C]", tau[-1] * T0 - 273.15, 20.0, 1e-4)
    surplus = (X * (f / 2) * (tau - 1)).max()
    check("A1 effusion surplus peak / (N0 k T0) (sa1: 0.157)", surplus, 0.157, 0.01)

    # ---- Torricelli ---------------------------------------------------------------------------------
    gn, rw = 9.80665, 998.21
    check("A1 water column 20 C [m]", p0 / (rw * gn), 10.351, 1e-4)
    check("A1 water column 700 hPa [m]", 7e4 / (rw * gn), 7.151, 2e-4)
    check("A1 mercury column [mm]", 1e3 * p0 / (13595.1 * gn), 760.0, 1e-4)


# =====================================================================================================
# A2  Le Sage
# =====================================================================================================
def sec_A2():
    log("\n=== A2: Le Sage push gravity ===")
    # NR drag: < |w n - v|(w n - v)_z > over isotropic n, small v
    mu, wq = np.polynomial.legendre.leggauss(400)
    w, v = 1.0, 1e-5
    ux = np.sqrt(1 - mu ** 2) * w  # magnitude of transverse part (azimuth-independent for |u|)
    uz = w * mu - v
    mag = np.sqrt(ux ** 2 + uz ** 2)
    avg = 0.5 * np.sum(wq * mag * uz)
    check("A2 NR drag <|u|u_z> / (w v) = -4/3", avg / (w * v), -4 / 3, 1e-8)
    # massless: F'_z / (2 pi sigma I/c) = int mu' / (gamma (1 + beta mu'))^4 dmu' -> -8 beta/3
    beta = 1e-6
    gam = 1 / np.sqrt(1 - beta ** 2)
    val = np.sum(wq * mu / (gam * (1 + beta * mu)) ** 4)
    check("A2 massless drag integral / beta = -8/3 (=> 16 pi/3 coefficient)", val / beta, -8 / 3, 1e-8)
    # kappa*
    yr = 365.25 * 86400
    Tss = 4.57e9 * yr
    Pmax = 47e12 / 5.972e24
    kstar = np.sqrt(32 * np.pi ** 2 / 3 * G ** 2 * 2 * Tss / Pmax)
    check("A2 kappa* [m^2/kg] (heating + orbit decay window)", kstar, 1.31e5, 0.01)
    log(f"    massless flux at kappa = 1/Sigma_earth(uniform) = {1 / (2 * 5514 * 6.371e6):.2e}: "
        f"P/m = {4 * np.pi * G * c * 2 * 5514 * 6.371e6:.2e} W/kg, drag e-time = {3 / (2 * 5514 * 6.371e6) * c / (16 * np.pi * G) / yr:.3f} yr")

    # m_eff closed form vs quadrature (R = rho = 1)
    def meff_closed(kap, R=1.0, rho=1.0):
        a = 2 * kap * rho
        return (2 * np.pi / kap) * (R ** 2 / 2 - 1 / a ** 2 + np.exp(-a * R) * (R / a + 1 / a ** 2))

    def A_abs(b, kap, R=1.0, rho=1.0):
        return 1 - np.exp(-2 * kap * rho * np.sqrt(np.clip(R ** 2 - b ** 2, 0, None)))

    for kap in (0.1, 0.5, 2.0):
        q = integrate.quad(lambda b: A_abs(b, kap) * 2 * np.pi * b, 0, 1, epsabs=0, epsrel=1e-13)[0] / kap
        check(f"A2 m_eff closed form vs quadrature (kappa rho R = {kap})", meff_closed(kap), q, 1e-10)

    # direct line-pair quadrature of the shadow force between two identical absorbing spheres
    def shadow_force(kap, d, n=160):
        # F_z = J * int_{0}^{theta_max} 2 pi sin(th) cos(th) C(d sin th) d th,  C(D) = int d^2s A(|s|) A(|s-D|)
        R = 1.0
        xg, wg = np.polynomial.legendre.leggauss(n)
        # s = R sin(phi), phi in [0, pi/2] (smooths the sqrt edge of A)
        phi = 0.25 * np.pi * (xg + 1); wphi = 0.25 * np.pi * wg
        s = R * np.sin(phi); ws = wphi * R * np.cos(phi)
        As = A_abs(s, kap)

        def C(D):
            if D < 1e-14:
                return np.sum(ws * s * 2 * np.pi * As * As)
            cosmax = (s ** 2 + D ** 2 - R ** 2) / (2 * s * D)
            psimax = np.arccos(np.clip(cosmax, -1, 1))  # where |s - D| = R
            tot = 0.0
            # psi = psimax (1 - u^2), u in [0,1] (smooths the edge at psimax)
            u = 0.5 * (xg + 1); wu = 0.5 * wg
            for i in range(n):
                if psimax[i] <= 0:
                    continue
                psi = psimax[i] * (1 - u ** 2)
                jac = psimax[i] * 2 * u
                dist = np.sqrt(np.clip(s[i] ** 2 + D ** 2 - 2 * s[i] * D * np.cos(psi), 0, None))
                tot += ws[i] * s[i] * As[i] * 2 * np.sum(wu * jac * A_abs(dist, kap))
            return tot

        thmax = np.arcsin(min(2 * R / d, 1.0))
        # theta = thmax (1 - v^2)
        vv = 0.5 * (xg + 1); wv = 0.5 * wg
        th = thmax * (1 - vv ** 2); jth = thmax * 2 * vv
        F = sum(wv[j] * jth[j] * 2 * np.pi * np.sin(th[j]) * np.cos(th[j]) * C(d * np.sin(th[j])) for j in range(n))
        return F  # in units of J (J = 1)

    # NB (first run): the closed form cancels catastrophically for kappa rho R << 1 (1/alpha^2 ~ 1e9 terms), which
    # made the thin-body check FAIL at 2.7e-3; the reference m_eff is therefore taken from the radial quadrature.
    meff_q = lambda kap: integrate.quad(lambda b: A_abs(b, kap) * 2 * np.pi * b, 0, 1, epsabs=0, epsrel=1e-13)[0] / kap
    log(f"    closed form at kappa rho R = 1e-5: {meff_closed(1e-5):.6f} vs quadrature {meff_q(1e-5):.9f} vs 4pi/3 = {4 * np.pi / 3:.9f}")
    for kap, d in ((1e-5, 2.5), (0.5, 2.5), (0.5, 5.0), (2.0, 3.0)):
        F = shadow_force(kap, d)
        pred = kap ** 2 * meff_q(kap) ** 2 / d ** 2
        check(f"A2 two-sphere shadow force / (kappa^2 J m_eff^2/d^2), kappa rho R = {kap}, d/R = {d}", F / pred, 1.0, 1e-4)
    log(f"    (for comparison m_eff/m at kappa rho R = 0.5, 2.0: {meff_closed(0.5) / (4 * np.pi / 3):.4f}, {meff_closed(2.0) / (4 * np.pi / 3):.4f})")


# =====================================================================================================
# A3  voids and Lambda
# =====================================================================================================
def sec_A3():
    log("\n=== A3: voids (exact top-hat shell crossing) and Lambda ===")
    mp.mp.dps = 30
    eta = mp.findroot(lambda e: mp.sinh(e) * (mp.sinh(e) - e) / (mp.cosh(e) - 1) ** 2 - mp.mpf(8) / 9, 3.5)
    s, C = mp.sinh(eta), mp.cosh(eta)
    dlin = -mp.mpf(3) / 20 * (6 * (s - eta)) ** (mp.mpf(2) / 3)
    onepd = mp.mpf(9) / 2 * (s - eta) ** 2 / (C - 1) ** 3
    Hratio = mp.mpf(3) / 2 * s * (s - eta) / (C - 1) ** 2
    check("A3 eta at shell crossing", float(eta), 3.4875, 1e-4)
    check("A3 delta_lin at shell crossing", float(dlin), -2.7172, 1e-4)
    check("A3 1 + delta_NL at shell crossing", float(onepd), 0.2047, 1e-3)
    check("A3 comoving radius factor", float(onepd ** (-mp.mpf(1) / 3)), 1.6967, 1e-4)
    check("A3 H_in/H at shell crossing", float(Hratio), 4 / 3, 1e-12)
    # a value that gives -2.81 for comparison
    e281 = mp.findroot(lambda e: mp.mpf(3) / 20 * (6 * (mp.sinh(e) - e)) ** (mp.mpf(2) / 3) - mp.mpf("2.81"), 3.5)
    log(f"    (delta_lin = -2.81 would correspond to eta = {float(e281):.4f}; there s(s-eta)/(C-1)^2 = "
        f"{float(mp.sinh(e281) * (mp.sinh(e281) - e281) / (mp.cosh(e281) - 1) ** 2):.4f} != 8/9 = 0.8889)")

    # two-shell ODE: edge shell (Delta = d0) and an outer shell q = 1 + eps (Delta = d0/q^3), EdS, t in units t_i
    def crossing(eps, d0=-1e-3):
        # units: t_i = 1, a = t^(2/3), H = 2/(3t), GM(q) = (2/9) q^3 a_i^3 (1 + 0) -> use r_i = q (1 - Delta/3)
        def shell(q, Dl):
            GM = 2.0 / 9.0 * q ** 3
            r0 = q * (1 - Dl / 3)
            v0 = (2.0 / 3.0) * r0 * (1 - Dl / 3)
            return GM, r0, v0
        GM1, r1, v1 = shell(1.0, d0)
        GM2, r2, v2 = shell(1 + eps, d0 / (1 + eps) ** 3)

        def rhs(lt, y):  # log-time variable
            t = np.exp(lt)
            return [t * y[2], t * y[3], -t * GM1 / y[0] ** 2, -t * GM2 / y[1] ** 2]

        ev = lambda lt, y: y[1] - y[0]
        ev.terminal = True
        ev.direction = -1
        sol = integrate.solve_ivp(rhs, [0, np.log(1e8)], [r1, r2, v1, v2], rtol=1e-12, atol=1e-14, events=ev, method="DOP853")
        tc = np.exp(sol.t_events[0][0])
        a = tc ** (2 / 3)
        # growing mode only to first order: delta_lin(t) = d0 * a (a_i = 1); correct the decaying-mode admixture by
        # using the linear growing part of the edge shell's own contrast (exact EdS linear theory: delta = d0 * a)
        return d0 * a

    vals = {eps: crossing(eps) for eps in (1e-2, 3e-3, 1e-3)}
    for eps, v in vals.items():
        log(f"    two-shell ODE crossing, gap eps = {eps:g}: delta_lin = {v:.5f}")
    ext = vals[1e-3] + (vals[1e-3] - vals[3e-3]) * (1e-3) / (3e-3 - 1e-3)  # linear extrapolation in eps
    check("A3 two-shell ODE crossing (eps -> 0, d0 = -1e-3)", ext, -2.7172, 3e-3)

    H0 = 67.4e3 / 3.0856775814913673e22
    Lam = 3 * 0.685 * H0 ** 2 / c ** 2
    check("A3 Lambda [m^-2]", Lam, 1.091e-52, 2e-3)
    check("A3 Lambda c^2/3 * 1 m [m/s^2]", Lam * c ** 2 / 3, 3.27e-36, 2e-3)
    rsun = (1.32712440018e20 / (Lam * c ** 2 / 3)) ** (1 / 3) / 3.0856775814913673e16
    check("A3 Sun zero-gravity radius [pc]", rsun, 111.4, 2e-3)
    check("A3 Lambda push at 1 m / G*1kg/1m^2", Lam * c ** 2 / 3 / G, 4.9e-26, 0.01)


# =====================================================================================================
# A4  magnetism
# =====================================================================================================
def sec_A4():
    log("\n=== A4: wires (Maxwell stress), loops (energy ledger), magnetic pressure ===")
    I, d = 1.0, 1.0
    Bx = lambda y: -(mu0 * I / np.pi) * y / (d ** 2 / 4 + y ** 2)  # parallel currents: B normal to mid-plane
    Fpar = integrate.quad(lambda y: Bx(y) ** 2 / (2 * mu0), -np.inf, np.inf, epsabs=0, epsrel=1e-13)[0]
    check("A4 parallel: mid-plane tension integral / (mu0 I^2/(2 pi d))", Fpar / (mu0 * I ** 2 / (2 * np.pi * d)), 1.0, 1e-10)
    By = lambda y: (mu0 * I / (2 * np.pi)) * d / (d ** 2 / 4 + y ** 2)  # antiparallel: B in the mid-plane
    Fanti = integrate.quad(lambda y: By(y) ** 2 / (2 * mu0), -np.inf, np.inf, epsabs=0, epsrel=1e-13)[0]
    check("A4 antiparallel: mid-plane pressure integral / (mu0 I^2/(2 pi d))", Fanti / (mu0 * I ** 2 / (2 * np.pi * d)), 1.0, 1e-10)
    check("A4 F/l at 1 A, 1 m [N/m]", mu0 / (2 * np.pi), 2e-7, 1e-9)
    check("A4 B^2/2mu0 at 1 T [atm]", 1 / (2 * mu0) / 101325, 3.927, 1e-3)

    def M_ellip(a, b, z):
        k2 = 4 * a * b / ((a + b) ** 2 + z ** 2)
        k = np.sqrt(k2)
        return mu0 * np.sqrt(a * b) * ((2 / k - k) * special.ellipk(k2) - 2 / k * special.ellipe(k2))

    def M_neumann(a, b, z, n=4000):
        ph = 2 * np.pi * np.arange(n) / n
        return mu0 * a * b / 2 * np.mean(np.cos(ph) / np.sqrt(a ** 2 + b ** 2 - 2 * a * b * np.cos(ph) + z ** 2)) * 2 * np.pi

    worst = max(abs(M_ellip(0.1, 0.12, z) / M_neumann(0.1, 0.12, z) - 1) for z in (0.02, 0.05, 0.1, 0.3))
    check("A4 coaxial-loop M: elliptic vs own Neumann sum (max rel)", worst, 0.0, 1e-9, rel=False)
    # superconducting (constant flux) dynamics: loop 2 movable along z
    a, b, rw = 0.1, 0.12, 1e-3
    L1 = mu0 * a * (np.log(8 * a / rw) - 2)
    L2 = mu0 * b * (np.log(8 * b / rw) - 2)
    z0, I10, I20, mass = 0.05, 1000.0, 1000.0, 0.01
    M0 = M_ellip(a, b, z0)
    Phi1, Phi2 = L1 * I10 + M0 * I20, L2 * I20 + M0 * I10

    def currents(z):
        M = M_ellip(a, b, z)
        det = L1 * L2 - M * M
        return (L2 * Phi1 - M * Phi2) / det, (L1 * Phi2 - M * Phi1) / det, M

    def W(z):
        I1, I2, M = currents(z)
        return 0.5 * (L1 * I1 ** 2 + L2 * I2 ** 2) + M * I1 * I2

    def dMdz(z, h=1e-7):
        return (M_ellip(a, b, z + h) - M_ellip(a, b, z - h)) / (2 * h)

    def rhs(t, y):
        z, v = y
        I1, I2, M = currents(z)
        return [v, I1 * I2 * dMdz(z) / mass]

    sol = integrate.solve_ivp(rhs, [0, 0.05], [z0, 0.0], rtol=1e-12, atol=1e-15, method="DOP853", dense_output=True)
    ts = np.linspace(0, 0.05, 200)
    zz, vv = sol.sol(ts)
    E = 0.5 * mass * vv ** 2 + np.array([W(z) for z in zz])
    check("A4 constant flux: KE + W_field conserved (max rel drift)", np.max(abs(E - E[0])) / abs(W(z0) - W(zz[-1])), 0.0, 1e-6, rel=False,
          note=f"(z: {z0} -> {zz[-1]:.4f} m; Delta W = {W(zz[-1]) - W(z0):.4e} J)")
    # constant current: quasi-static path, source work = I1 dPhi1 + I2 dPhi2 = 2 I1 I2 dM; mech = I1 I2 dM; dW = I1 I2 dM
    dM = M_ellip(a, b, 0.03) - M_ellip(a, b, 0.08)
    log(f"    constant current (algebra): dW = I1 I2 dM = {I10 * I20 * dM:.4e} J, source = 2 I1 I2 dM, mechanical = I1 I2 dM")


# =====================================================================================================
# B2  Lifshitz (own code)
# =====================================================================================================
def sec_B2():
    log("\n=== B2: Lifshitz, Au, 293 K, Drude and plasma (own code) ===")
    eV = K.e
    wp, gam, T = 9.0 * eV / hbar, 0.035 * eV / hbar, 293.0

    def eps(xi, model):
        if model == "plasma":
            return 1 + wp ** 2 / xi ** 2
        return 1 + wp ** 2 / (xi * (xi + gam))

    xq, wq = np.polynomial.legendre.leggauss(300)

    def terms(xi, d, model, want="P"):
        # integrate over q from xi/c to inf: x = 2 q d in [2 xi d/c, inf); map x = x0 + y, y = 10 s/(1-s)
        x0 = 2 * xi * d / c
        s = 0.5 * (xq + 1)
        y = 10 * s / (1 - s)
        y = np.minimum(y, 400)
        jac = 10 / (1 - s) ** 2 * 0.5 * wq
        x = x0 + y
        q = x / (2 * d)
        k2 = q ** 2 - (xi / c) ** 2
        if model == "ideal":
            rtm2 = rte2 = np.ones_like(q)
        elif xi == 0:
            rtm2 = np.ones_like(q)
            if model == "plasma":
                sq = np.sqrt(q ** 2 + (wp / c) ** 2)
                rte2 = ((q - sq) / (q + sq)) ** 2
            else:
                rte2 = np.zeros_like(q)
        else:
            e = eps(xi, model)
            sq = np.sqrt(k2 + e * (xi / c) ** 2)
            rtm2 = ((e * q - sq) / (e * q + sq)) ** 2
            rte2 = ((q - sq) / (q + sq)) ** 2
        ex = np.exp(-x)
        if want == "P":  # integrand of int k dk q sum r^2 e^{-2qd}/(1 - r^2 e^{-2qd}), k dk = q dq
            f = q * q * (rtm2 * ex / (1 - rtm2 * ex) + rte2 * ex / (1 - rte2 * ex))
        else:  # free energy: int k dk sum ln(1 - r^2 e^{-2qd})
            f = q * (np.log1p(-rtm2 * ex) + np.log1p(-rte2 * ex))
        return np.sum(jac * f) / (2 * d)  # dq = dx/(2d)

    def lifshitz(d, model, want="P"):
        tot, n = 0.0, 0
        while True:
            xi = 2 * np.pi * n * kB * T / hbar
            tt = terms(xi, d, model, want)
            tot += (0.5 if n == 0 else 1.0) * tt
            if n > 0 and 2 * xi * d / c > 50:
                break
            n += 1
        return -(kB * T / np.pi) * tot if want == "P" else (kB * T / (2 * np.pi)) * tot

    Pid = lambda d: np.pi ** 2 * hbar * c / (240 * d ** 4)
    # ideal mirrors (r = 1) through the SAME Matsubara code, at 293 K and d = 0.1 um, vs the low-T closed form
    # P = -pi^2 hbar c/(240 d^4) - pi^2 (kT)^4/(45 (hbar c)^3)  (thermal part = minus the black-body pressure u/3)
    d = 0.1e-6
    Pi = lifshitz(d, "ideal")
    Plow = -Pid(d) - np.pi ** 2 * (kB * T) ** 4 / (45 * (hbar * c) ** 3)
    check("B2 own Matsubara code, ideal mirrors, 293 K, 0.1 um vs low-T closed form", Pi / Plow, 1.0, 1e-8)
    targets = {(0.1e-6, "plasma"): 0.4425, (0.1e-6, "drude"): 0.4333, (1e-6, "plasma"): 0.8956, (1e-6, "drude"): 0.7591,
               (10e-6, "plasma"): 2.957, (10e-6, "drude"): 1.488}
    for (d, mdl), tg in targets.items():
        r = -lifshitz(d, mdl) / Pid(d)
        check(f"B2 P/P_id {mdl} at d = {d * 1e6:g} um", r, tg, 2e-4)
    # sphere-sphere crossover, R = 1 cm, PFA with R_eff = R/2
    R, rhoAu = 0.01, 19300.0
    Msph = 4 / 3 * np.pi * R ** 3 * rhoAu
    for mdl, tg in (("drude", 0.2014e-6), ("plasma", 0.2056e-6)):
        f = lambda d: 2 * np.pi * (R / 2) * abs(lifshitz(d, mdl, "F")) - G * Msph ** 2 / (2 * R + d) ** 2
        dx = optimize.brentq(f, 0.1e-6, 0.5e-6, xtol=1e-12)
        check(f"B2 gravity beats Casimir beyond d (R = 1 cm, {mdl}) [um]", dx * 1e6, tg * 1e6, 0.01)


# =====================================================================================================
# B1  own 2D split-step Dirac in uniform B (symmetric gauge), electron q = -1
# =====================================================================================================
def sec_B1():
    log("\n=== B1: own 2D split-step Dirac (Dirac rep., q = -1, B = b z, symmetric gauge) ===")
    b, N, L = 0.1, 96, 48.0
    dx = L / N
    xs = (np.arange(N) - N // 2) * dx
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    kx = 2 * np.pi * np.fft.fftfreq(N, dx)
    KX, KY = np.meshgrid(kx, kx, indexing="ij")
    s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0])
    Z = np.zeros((2, 2))
    ax = np.block([[Z, sx], [sx, Z]]); ay = np.block([[Z, sy], [sy, Z]]); be = np.block([[s0, Z], [Z, -s0]])
    Sx = np.block([[sx, Z], [Z, sx]]); Sy = np.block([[sy, Z], [Z, sy]])
    E = np.sqrt(1 + KX ** 2 + KY ** 2)
    Hk = KX[..., None, None] * ax + KY[..., None, None] * ay + be  # (N,N,4,4)
    Ax, Ay = -b / 2 * Y, b / 2 * X  # A = (b/2)(-y, x)
    Am = np.sqrt(Ax ** 2 + Ay ** 2)
    with np.errstate(invalid="ignore", divide="ignore"):
        nx = np.where(Am > 0, Ax / Am, 0.0); ny = np.where(Am > 0, Ay / Am, 0.0)
    aA = nx[..., None, None] * ax + ny[..., None, None] * ay
    I4 = np.eye(4)

    def kin(dt):
        return np.cos(E * dt)[..., None, None] * I4 - 1j * (np.sin(E * dt) / E)[..., None, None] * Hk

    def pot(dt):  # H_pot = -q alpha.A = +alpha.A for q = -1:  exp(-i dt alpha.A)
        return np.cos(Am * dt)[..., None, None] * I4 - 1j * np.sin(Am * dt)[..., None, None] * aA

    def run(psi0, dt, T, stride=1.0):
        Kh, Kf, P = kin(dt / 2), kin(dt), pot(dt)
        nst = int(round(T / dt))
        every = max(1, int(round(stride / dt)))
        psi = psi0.copy()
        out = []

        def obs(ps):
            rho = np.sum(abs(ps) ** 2, axis=-1)
            nrm = rho.sum()
            sxv = np.einsum("xyi,ij,xyj->", ps.conj(), Sx, ps).real / nrm
            syv = np.einsum("xyi,ij,xyj->", ps.conj(), Sy, ps).real / nrm
            return (np.sum(rho * X) / nrm, np.sum(rho * Y) / nrm, sxv, syv)

        # Strang: K(dt/2) P K(dt) P ... P K(dt/2); record at full steps after closing the half step
        pk = np.fft.fft2(psi, axes=(0, 1))
        pk = np.einsum("xyij,xyj->xyi", Kh, pk)
        for n in range(1, nst + 1):
            ps = np.fft.ifft2(pk, axes=(0, 1))
            ps = np.einsum("xyij,xyj->xyi", P, ps)
            pk = np.fft.fft2(ps, axes=(0, 1))
            if n % every == 0 or n == nst:
                pr = np.fft.ifft2(np.einsum("xyij,xyj->xyi", Kh, pk), axes=(0, 1))
                out.append((n * dt,) + obs(pr))
            pk = np.einsum("xyij,xyj->xyi", Kf, pk)
        return np.array(out)

    lB = 1 / np.sqrt(b)
    G0 = np.exp(-(X ** 2 + Y ** 2) / (4 * lB ** 2))

    def freq(t, z):
        ph = np.unwrap(np.angle(z))
        A = np.vstack([t, np.ones_like(t)]).T
        return abs(np.linalg.lstsq(A, ph, rcond=None)[0][0])

    exact = np.sqrt(1 + 2 * b) - 1
    T = 200.0
    res = {}
    t0 = time.time()

    def orbit_state(sgn):
        # orbit: LLL (spin down = the E = 1 ladder for q = -1, B = +z) plus a little of (x + i sgn y) G
        orb = np.zeros((N, N, 4), complex); orb[..., 1] = G0 * (1 + 0.3 * (X + 1j * sgn * Y) / lB)
        return orb / np.sqrt(np.sum(abs(orb) ** 2))

    # which of (x +- i y) G is the cyclotron excitation (the other is a degenerate guiding-centre excitation)?
    amps = {sgn: np.std(run(orbit_state(sgn), 0.4, 70.0)[:, 1]) for sgn in (+1, -1)}
    sgn = max(amps, key=amps.get)
    log(f"    <x> oscillation amplitude for (x + i y)G: {amps[1]:.3e}, (x - i y)G: {amps[-1]:.3e} -> cyclotron sign {sgn:+d}")
    for dt in (0.02, 0.2, 0.3, 0.4):
        spin = np.zeros((N, N, 4), complex); spin[..., 0] = G0; spin[..., 1] = G0
        spin /= np.sqrt(np.sum(abs(spin) ** 2))
        o = run(spin, dt, T)
        ws = freq(o[:, 0], o[:, 3] + 1j * o[:, 4])
        oo = run(orbit_state(sgn), dt, T)
        wo = freq(oo[:, 0], oo[:, 1] + 1j * oo[:, 2])
        res[dt] = (ws, wo)
        log(f"    dt = {dt}: omega_s = {ws:.7f}, omega_orbit = {wo:.7f}, ratio = {ws / wo:.7f}   [{time.time() - t0:.0f} s]")
    check("B1 omega_s at rest (dt = 0.02) vs sqrt(1+2b) - 1", res[0.02][0], exact, 1e-4)
    check("B1 omega_orbit (dt = 0.02) vs sqrt(1+2b) - 1", res[0.02][1], exact, 1e-3)
    r0 = res[0.02][0] / res[0.02][1]
    log(f"    g = 2 omega_s/omega_orbit at dt = 0.02: {2 * r0:.6f}")
    for dt in (0.2, 0.3, 0.4):
        R = (res[dt][0] / res[dt][1]) / r0 - 1
        pred = (b / exact) * (dt ** 2 - 0.02 ** 2) / 12
        check(f"B1 split-step fake anomaly: ratio shift at dt = {dt} vs (b/omega)(dt^2/12)", R, pred, 0.15)
    check("B1 g_c = 2 omega_s/b at b = 0.05 (exact LL) ", 2 * (np.sqrt(1.1) - 1) / 0.05, 1.952354, 1e-6)


if __name__ == "__main__":
    t0 = time.time()
    which = sys.argv[1:] or ["A1", "A2", "A3", "A4", "B2", "B1"]
    for w in which:
        ts = time.time()
        {"A1": sec_A1, "A2": sec_A2, "A3": sec_A3, "A4": sec_A4, "B2": sec_B2, "B1": sec_B1}[w]()
        log(f"  ({w}: {time.time() - ts:.0f} s)")
    log(f"\nTOTAL: {NPASS[0]}/{NPASS[1]} PASS   ({time.time() - t0:.0f} s)")
    tag = "" if not sys.argv[1:] else "_" + "_".join(which)
    (OUT / f"k7_verify_log{tag}.txt").write_text("\n".join(LOG) + "\n")
    (OUT / f"k7_verify_results{tag}.json").write_text(json.dumps(RES, indent=1))
