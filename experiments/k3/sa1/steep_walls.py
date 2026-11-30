"""K3.sa1 / H1 part 2: steep walls |x|^k -- when is a turning point "smooth" (phase pi/2)
and when is it a "hard wall" (phase pi)?

Units: hbar = m = 1, H = -1/2 d^2/dx^2 + |x|^k  (k = 2 is the harmonic oscillator x^2, i.e. omega = sqrt 2;
k -> infinity is the box [-1, 1]).

  nu_eff(n) = J(E_n)/(2 pi) - n,   J = oint p dq  (quadrature)
  two smooth turning points -> nu_eff = 1/2,  two hard walls -> nu_eff = 1.

Single-wall model (exactly solvable): V = E0 exp(x/l). The exact reflection phase, measured relative to the
WKB phase integral, is  gamma(q) = pi + 4q ln(2q) - 4q - 2 arg Gamma(1 + 2iq),  q = p*l  (derived here,
checked below against a direct ODE integration).  gamma -> pi (hard) for q -> 0, -> pi/2 + 1/(12 q) for q -> inf.
Near its turning point x_t the |x|^k wall looks exponential with l = x_t/k, so the prediction is
  nu_eff(n) ~ gamma(q_n)/pi,  q_n = sqrt(2 E_n) * x_t(E_n) / k.

Run from project root:  .venv/bin/python experiments/k3/sa1/steep_walls.py
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy import integrate, linalg, optimize, special

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import INK2, SERIES, save, style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

OUT = []


def log(s=""):
    print(s)
    OUT.append(str(s))


def sinc_dvr(V, X, h, nev):
    """Colbert-Miller sinc-DVR on [-X, X] (whole-line formula)."""
    x = np.arange(-X, X + 0.5 * h, h)
    d = np.subtract.outer(np.arange(x.size), np.arange(x.size)).astype(float)
    sign = np.where(np.abs(d) % 2 == 0, 1.0, -1.0)
    T = np.where(d == 0, np.pi**2 / 3.0, 2.0 / np.where(d == 0, 1.0, d) ** 2)
    H = sign * T / (2.0 * h * h)
    H[np.diag_indices_from(H)] += V(x)
    return linalg.eigh(H, eigvals_only=True, subset_by_index=[0, nev - 1]), x.size


def I_k(k):
    """int_0^1 sqrt(1 - u^k) du (closed form, used only as a check and for grid estimates)."""
    return special.gamma(1 + 1 / k) * special.gamma(1.5) / special.gamma(1.5 + 1 / k)


def J_closed(k, E):
    return 4 * np.sqrt(2) * E ** (0.5 + 1 / k) * I_k(k)


def J_quad(k, E):
    """oint p dq = 2 int_{-xt}^{xt} sqrt(2(E - |x|^k)) dx = 4 int_0^{xt} ..., sqrt endpoint weight at xt."""
    xt = E ** (1.0 / k)

    def g(x):
        r = xt - x
        if r <= 0:
            return 0.0
        return np.sqrt(max(2.0 * (E - x**k), 0.0) / r)

    val, _ = integrate.quad(g, 0.0, xt, weight="alg", wvar=(0.0, 0.5), epsabs=0.0, epsrel=1e-13, limit=500)
    return 4.0 * val


def x_domain(k, E, S=40.0):
    """X such that the barrier action int_{xt}^X sqrt(2(x^k - E)) dx = S (wavefunction ~ e^-S there)."""
    xt = E ** (1.0 / k)
    f = lambda X: integrate.quad(lambda x: np.sqrt(2 * max(x**k - E, 0.0)), xt, X, limit=200)[0] - S  # noqa: E731
    return optimize.brentq(f, xt * (1 + 1e-9), max((E + 1e10) ** (1.0 / k), 1.01 * xt))


def gamma_wall(q):
    """Exact reflection phase off V = E0 e^{x/l} relative to the WKB integral, q = p l (in (pi/2, pi))."""
    q = mp.mpf(q)
    return float(mp.pi + 4 * q * mp.log(2 * q) - 4 * q - 2 * mp.im(mp.loggamma(1 + 2j * q)))


def gamma_wall_ode(q):
    """Same phase from a direct integration of psi'' = 2(e^x - E) psi, E = q^2/2 (l = 1)."""
    E = 0.5 * q * q
    x0 = np.log(E + 400.0)                      # deep inside the wall: kappa = sqrt(800) ~ 28
    kap = np.sqrt(2 * (np.exp(x0) - E))
    x1 = -36.0                                  # e^x1 ~ 2e-16: free region
    sol = integrate.solve_ivp(lambda x, y: [y[1], 2 * (np.exp(x) - E) * y[0]], (x0, x1), [1.0, -kap],
                              method="DOP853", rtol=1e-13, atol=1e-300)
    psi, dpsi = sol.y[0, -1], sol.y[1, -1]
    A = 0.5 * (psi + dpsi / (1j * q)) * np.exp(-1j * q * x1)    # psi = A e^{iqx} + B e^{-iqx}
    B = 0.5 * (psi - dpsi / (1j * q)) * np.exp(1j * q * x1)
    C = q * (np.log(2 * q * q) - 2.0)           # lim_{x->-inf} [int_x^{xt} p dx' + q x]
    g = 2 * C - np.angle(B / A)
    return g % (2 * np.pi)                       # lands in (pi/2, pi]


def c_pred(k):
    """2nd-order WKB prediction: nu_eff - 1/2 ~ c(k)/(n + 1/2)."""
    return (k - 1) / np.tan(np.pi / k) / (6 * np.pi * (k + 2))


log("K3.sa1 / H1 part 2: steep walls V = |x|^k.  Units hbar = m = 1, H = -1/2 d2/dx2 + |x|^k")
log("nu_eff(n) = J(E_n)/(2 pi) - n:  1/2 = two smooth turning points, 1 = two hard walls (box [-1,1])")
log()

# ----------------------------------------------------------------------------------------
# A. exact spectra
# ----------------------------------------------------------------------------------------
KS = [2, 4, 8, 16, 32, 64]
NMAX = {2: 40, 4: 80, 8: 100, 16: 140, 32: 200, 64: 280}
log("A. sinc-DVR spectra; grid h = 0.4 min(pi/p_max, l_Airy), domain = barrier action 40 at E_max (base);")
log("   refined: 0.7 h and barrier action 48 (a larger X would only add round-off: ||H|| ~ X^k)")
DATA = {}
for k in KS:
    nmax = NMAX[k]
    Eest = (2 * np.pi * (nmax + 1) / (4 * np.sqrt(2) * I_k(k))) ** (1 / (0.5 + 1 / k))  # nu = 1 estimate
    X = x_domain(k, Eest)
    xt = Eest ** (1 / k)
    lA = (1 / (2 * k * Eest / xt)) ** (1 / 3)
    h = 0.4 * min(np.pi / np.sqrt(2 * Eest), lA)
    V = lambda x, k=k: np.abs(x) ** k  # noqa: E731
    E1, N1 = sinc_dvr(V, X, h, nmax + 1)
    E2, N2 = sinc_dvr(V, x_domain(k, Eest, S=48.0), 0.7 * h, nmax + 1)
    conv = np.abs(E1 - E2) / E2
    spacing = np.diff(E2)
    dnu = np.max(np.abs(E1 - E2)[:-1] / spacing)
    nn = np.arange(nmax + 1)
    Jq = np.array([J_quad(k, E) for E in E2])
    qerr = np.max(np.abs(Jq / J_closed(k, E2) - 1))
    nu = Jq / (2 * np.pi) - nn
    xtn = E2 ** (1 / k)
    q = np.sqrt(2 * E2) * xtn / k
    DATA[k] = dict(n=nn, E=E2, nu=nu, q=q, conv=conv, dnu=dnu)
    log(f"   k={k:3d}: n=0..{nmax}, X={X:.4f}, h={h:.5f} (N={N1}) / {0.7 * h:.5f} (N={N2}); "
        f"max|dE/E| = {conv.max():.1e}, max|d nu| = {dnu:.1e}; quadrature J vs closed form: {qerr:.1e}")
log("   (k=2 check: E_n must be sqrt(2)(n+1/2):  max rel err = "
    f"{np.max(np.abs(DATA[2]['E'] / (np.sqrt(2) * (DATA[2]['n'] + 0.5)) - 1)):.1e})")
log()

# ----------------------------------------------------------------------------------------
# B. table of nu_eff
# ----------------------------------------------------------------------------------------
log("B. nu_eff(n) for |x|^k   (box limit k -> inf: 1 exactly; HO k=2: 1/2 exactly)")
show = [0, 1, 2, 3, 5, 10, 20, 50, 100, 200, 280]
log(f"{'n':>5s} " + " ".join(f"{'k=' + str(k):>10s}" for k in KS))
for n in show:
    row = f"{n:5d} "
    for k in KS:
        row += f" {DATA[k]['nu'][n]:10.6f}" if n <= NMAX[k] else f" {'-':>10s}"
    log(row)
log()

# ----------------------------------------------------------------------------------------
# C. crossover numbers
# ----------------------------------------------------------------------------------------
log("C. crossover: nu_eff(0), where nu_eff falls back to 0.6, and the 1/n tail")
log("   predictions (scratchpad 13:16, before running): nu_eff(0) = 0.57, 0.65, 0.74, 0.83, 0.89 for k = 4..64;"
    " n_0.6 ~ 0.5, 2, 5, 11 for k = 8..64;")
log("   tail nu - 1/2 = c(k)/(n+1/2) with c(k) = (k-1)cot(pi/k)/(6 pi (k+2))")
log(f"{'k':>4s} {'nu(0)':>9s} {'model':>7s} {'n_0.6':>7s} {'model':>7s} {'tail n':>9s} {'c_fit':>9s} {'c_pred':>9s}"
    f" {'ratio':>9s} {'free exp':>9s}")
CROSS = {}
for k in KS:
    Dk = DATA[k]
    nu, nn, q = Dk["nu"], Dk["n"], Dk["q"]
    model = np.array([gamma_wall(qq) / np.pi for qq in q])
    Dk["model"] = model

    def n_cross(y, level=0.6):
        if y[0] <= level:
            return np.nan
        i = np.argmax(y <= level)
        return nn[i - 1] + (y[i - 1] - level) / (y[i - 1] - y[i])

    n06 = n_cross(nu)
    n06m = n_cross(model)
    tail = nn >= max(20, int(0.5 * NMAX[k]))
    s = nn[tail] + 0.5
    y = nu[tail] - 0.5
    if k == 2:
        cfit, pexp = 0.0, np.nan
    else:
        A = np.vstack([1 / s, 1 / s**3]).T
        (cfit, _), *_ = np.linalg.lstsq(A, y, rcond=None)
        pexp = -np.polyfit(np.log(s), np.log(y), 1)[0]
    CROSS[k] = dict(nu0=nu[0], model0=model[0], n06=n06, n06m=n06m, cfit=cfit)
    cp = c_pred(k) if k > 2 else 0.0
    ratio = cfit / cp if k > 2 else np.nan
    log(f"{k:4d} {nu[0]:9.5f} {model[0]:7.3f} {n06:7.2f} {n06m:7.2f} {str(nn[tail][0]) + '-' + str(nn[-1]):>9s}"
        f" {cfit:9.6f} {cp:9.6f} {ratio:9.6f} {pexp:9.4f}")
log("   (n_0.6 = nan: nu_eff is already below 0.6 at n = 0)")
log()
log("   collapse onto the single-wall model: max |nu_eff(n) - gamma(q_n)/pi| over all n, and over n >= 5")
for k in KS:
    d = np.abs(DATA[k]["nu"] - DATA[k]["model"])
    log(f"     k={k:3d}: all n {d.max():.4f}   n>=5 {d[5:].max():.4f}   n>=20 {d[20:].max():.5f}")
log()

# ----------------------------------------------------------------------------------------
# D. ground state for very steep walls: shooting (independent of the DVR)
# ----------------------------------------------------------------------------------------
log("D. nu_eff(0) for very steep walls (even ground state by shooting, DOP853 rtol 1e-12; DVR check for k<=64)")


def shoot_E0(k):
    X = x_domain(k, 1.4, S=36.0)

    def psi_end(E):
        sol = integrate.solve_ivp(lambda x, y: [y[1], 2 * (x**k - E) * y[0]], (0.0, X), [1.0, 0.0],
                                  method="DOP853", rtol=1e-12, atol=1e-14)
        return sol.y[0, -1]

    lo, hi = 0.3, 1.3                       # E0 lies between the HO-like and box-like values
    return optimize.brentq(psi_end, lo, hi, xtol=1e-14, rtol=1e-14, maxiter=200)


KBIG = [8, 16, 32, 64, 128, 256, 512, 1024, 2048]
log(f"{'k':>6s} {'E0':>14s} {'nu_eff(0)':>11s} {'model g(q0)/pi':>15s} {'asympt 1-(2/k)(ln(k/pi)+0.4228)':>32s}"
    f" {'DVR nu(0)':>10s} {'|E0 shoot/DVR-1|':>17s}")
BIG = {}
for k in KBIG:
    E0 = shoot_E0(k)
    nu0 = J_quad(k, E0) / (2 * np.pi)
    q0 = np.sqrt(2 * E0) * E0 ** (1 / k) / k
    mod = gamma_wall(q0) / np.pi
    asym = 1 - (2 / k) * (np.log(k / np.pi) + 1 - np.euler_gamma)
    dv = DATA[k]["nu"][0] if k in DATA else np.nan
    dE = abs(E0 / DATA[k]["E"][0] - 1) if k in DATA else np.nan
    BIG[k] = dict(E0=E0, nu0=nu0, mod=mod)
    log(f"{k:6d} {E0:14.10f} {nu0:11.6f} {mod:15.6f} {asym:32.6f} {dv:10.6f} {dE:17.1e}")
log(f"   box limit: E0 = pi^2/8 = {np.pi**2 / 8:.10f}, nu = 1")
log()

# ----------------------------------------------------------------------------------------
# E. single exponential wall: exact reflection phase, analytic vs ODE
# ----------------------------------------------------------------------------------------
log("E. reflection phase off one exponential wall, gamma(q), q = p*l  (pi = hard wall, pi/2 = smooth)")
log(f"{'q':>7s} {'gamma/pi analytic':>18s} {'gamma/pi ODE':>14s} {'diff':>9s} {'1/2 + 1/(12 pi q)':>18s}")
QCHK = [0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
ODE = []
for qq in QCHK:
    ga = gamma_wall(qq) / np.pi
    go = gamma_wall_ode(qq) / np.pi
    ODE.append(go)
    log(f"{qq:7.2f} {ga:18.10f} {go:14.10f} {go - ga:9.1e} {0.5 + 1 / (12 * np.pi * qq):18.6f}")
qhalf = optimize.brentq(lambda qq: gamma_wall(qq) / np.pi - 0.75, 0.01, 10)
q06 = optimize.brentq(lambda qq: gamma_wall(qq) / np.pi - 0.6, 0.01, 10)
log(f"   gamma = 3pi/4 (half way) at q = {qhalf:.4f};  gamma/pi = 0.6 at q = {q06:.4f}")
log("   i.e. a wall acts 'half hard' when its thickness l is ~1/11 of the reduced wavelength 1/p")
log("   context (abstracts/bibliographic records checked by web search, full texts not read): energy-dependent")
log("   turning-point 'phase loss' replacing pi/2: H. Friedrich & J. Trost, PRL 76, 4869 (1996); exact reflection")
log("   phase at an evanescent-wave mirror: C. Henkel et al., Laser Phys. 4, 1042 (1994), arXiv:quant-ph/0301080.")
log()

# ----------------------------------------------------------------------------------------
# Figure 2
# ----------------------------------------------------------------------------------------
style()
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.5, 4.4))
cols = dict(zip(KS, [SERIES[0], SERIES[2], SERIES[3], SERIES[1], SERIES[4], SERIES[6]]))
for lev, txt, off, va in ((0.5, "½ smooth (π/2 per turning point)", -0.008, "top"),
                         (1.0, "1 hard walls (π per wall) = box, k→∞", 0.008, "bottom")):
    ax.axhline(lev, color=INK2, lw=0.8, ls=":", zorder=0)
    ax.text(0.55, lev + off, txt, color=INK2, fontsize=7.5, va=va)
ax.axhline(0.6, color=INK2, lw=0.5, ls="-", alpha=0.35, zorder=0)
for k in KS:
    Dk = DATA[k]
    ax.semilogx(Dk["n"] + 0.5, Dk["nu"], color=cols[k], lw=1.4, label=f"|x|^{k}")
    if np.isfinite(CROSS[k]["n06"]):
        ax.plot(CROSS[k]["n06"] + 0.5, 0.6, "o", ms=4, color=cols[k], mfc="white")
ax.set_xlabel("n + ½  (log scale)")
ax.set_ylabel("effective offset  ν_eff = J(E_n)/2πħ − n")
ax.set_title("Steep walls: hard at low n, smooth again at high n")
ax.set_ylim(0.45, 1.05)
ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.6), fontsize=7.5,
          title="open circle: ν_eff back at 0.6", title_fontsize=7)

qq = np.logspace(-2.3, 2.0, 300)
bx.semilogx(qq, [gamma_wall(x) / np.pi for x in qq], color="#191919", lw=1.6,
            label="one exponential wall, exact γ(q)/π")
bx.semilogx(qq[qq > 0.15], 0.5 + 1 / (12 * np.pi * qq[qq > 0.15]), color=INK2, lw=1, ls="--",
            label="asymptote ½ + 1/(12πq)")
bx.semilogx(QCHK, ODE, "x", color="#191919", ms=6, label="ODE check of γ(q)")
for k in KS[1:]:
    Dk = DATA[k]
    bx.semilogx(Dk["q"], Dk["nu"], "o", ms=2.6, color=cols[k], alpha=0.85, label=f"|x|^{k}, levels")
kb = [k for k in KBIG if k > 64]
bx.semilogx([np.sqrt(2 * BIG[k]["E0"]) * BIG[k]["E0"] ** (1 / k) / k for k in kb], [BIG[k]["nu0"] for k in kb],
            "s", ms=4, color=SERIES[7], mfc="white", label="ground state, k = 128…2048")
for lev in (0.5, 1.0):
    bx.axhline(lev, color=INK2, lw=0.8, ls=":", zorder=0)
bx.set_xlabel("q = p · ℓ  = momentum × wall thickness (ℓ = x_t/k)")
bx.set_ylabel("ν_eff  (= γ/π for two equal walls)")
bx.set_title("All walls collapse onto one curve")
bx.set_ylim(0.45, 1.05)
bx.set_xlim(5e-3, 100)
bx.legend(fontsize=6.8, loc="upper right")
fig.tight_layout()
(Path(__file__).resolve().parents[2].parent / "figures" / "k3" / "sa1").mkdir(parents=True, exist_ok=True)
save(fig, "k3/sa1/fig2_steep_wall_crossover.png")

Path(__file__).with_name(Path(__file__).stem + "_out.txt").write_text("\n".join(OUT) + "\n")
