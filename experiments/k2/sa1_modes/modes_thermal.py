"""K2.sa1 -- EM modes of a 1 m perfectly conducting (PEC) cube, Weyl law, thermal light.

Run from the project root:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    .venv/bin/python experiments/k2/sa1_modes/modes_thermal.py | tee experiments/k2/sa1_modes/output.txt

Dimensionless variables used throughout (L = 1 m):
    x   = k L / pi = |n|                  (mode "radius" in the integer lattice), dimensionless
    tau = k_B T L / (hbar c pi) = T/theta (theta = hbar c pi / (k_B L) ~ 7.19 mK), dimensionless
    energies are in units of hbar c pi / L  (J), so U = (hbar c pi / L) * u(tau)

Parts
  A  polarisation / zero-index rule: field-form argument + Yee-lattice curl-curl eigenproblem
  B  exact mode counting N(x) up to x = 2000, the identity with the Z^3 ball count,
     Weyl law with surface/edge/corner terms tested on the heat trace and on Gaussian-smoothed N(x)
  C  thermal light: exact Bose-Einstein sums vs Stefan-Boltzmann vs corrected Weyl (Mellin) expansion,
     T_1%, lowest mode, Casimir energy recovered from the T^0 term
  D  numbers at 293.15 K and 2.725 K (U, photon number, C_V), continuum vs finite-size
"""
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np
import mpmath as mp
import scipy.sparse as sp
from scipy.optimize import brentq
from scipy.sparse.linalg import eigsh
from scipy.signal import fftconvolve
from scipy.special import ndtr, zeta as szeta

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import style, save, SERIES, c, hbar, k_B, sigma_SB  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

t0 = time.time()
L = 1.0                                   # m
V = L ** 3                                # m^3
E_unit = hbar * c * np.pi / L             # J, energy unit hbar c pi / L
theta = E_unit / k_B                      # K, temperature unit
a_rad = np.pi ** 2 * k_B ** 4 / (15 * hbar ** 3 * c ** 3)   # J m^-3 K^-4
GAMMA_E = float(mp.euler)
ZETA3 = float(mp.zeta(3))

style()


def hdr(s):
    print("\n" + "=" * 78 + "\n" + s + "\n" + "=" * 78)


hdr("0. constants")
print(f"hbar c = {hbar*c:.6e} J m;  energy unit hbar c pi/L = {E_unit:.6e} J")
print(f"theta = hbar c pi/(k_B L) = {theta*1e3:.6f} mK")
print(f"a = pi^2 k^4/(15 hbar^3 c^3) = {a_rad:.6e} J m^-3 K^-4;  4 sigma/c = {4*sigma_SB/c:.6e}")

# ---------------------------------------------------------------------------------------------
hdr("A. polarisation rule (field forms) and Yee-lattice check")
print("""Field forms (PEC box [0,L]^3, k_i = n_i pi/L, n_i >= 0):
  E_x = A_x cos(k_x x) sin(k_y y) sin(k_z z)
  E_y = A_y sin(k_x x) cos(k_y y) sin(k_z z)
  E_z = A_z sin(k_x x) sin(k_y y) cos(k_z z)
 Each tangential E component vanishes on the walls (a sin factor in each transverse coordinate).
 div E = -(k.A) sin sin sin = 0  =>  k.A = 0.
  all n_i >= 1      : A in the plane orthogonal to k            -> 2 modes (one TE_z + one TM_z)
  exactly one n_i=0 : the two components carrying sin(0) vanish;
                      the survivor is along the zero axis, k.A = 0 automatically -> 1 mode
  two or three zeros: every component carries a sin(0)          -> 0 modes
 (H follows from curl E; it obeys B_normal = 0 automatically.)""")


def yee_operators(M):
    """Sparse curl C (edges -> faces) and gradient G (nodes -> edges) on an M^3 Yee grid, h = 1,
    restricted to interior (non-PEC) edges and interior nodes."""
    D = sp.diags([-np.ones(M), np.ones(M)], [0, 1], shape=(M, M + 1), format="csr")
    In, Ic = sp.identity(M + 1, format="csr"), sp.identity(M, format="csr")
    k3 = lambda a, b, cc: sp.kron(a, sp.kron(b, cc, format="csr"), format="csr")
    # curl components (rows: faces Bx (n,c,c), By (c,n,c), Bz (c,c,n); cols: Ex (c,n,n), Ey (n,c,n), Ez (n,n,c))
    C = sp.bmat([
        [None, -k3(In, Ic, D), k3(In, D, Ic)],
        [k3(Ic, In, D), None, -k3(D, In, Ic)],
        [-k3(Ic, D, In), k3(D, Ic, In), None],
    ], format="csr")
    G = sp.vstack([k3(D, In, In), k3(In, D, In), k3(In, In, D)], format="csr")
    # interior masks
    inn = np.zeros(M + 1, bool); inn[1:M] = True
    allc = np.ones(M, bool)
    m3 = lambda a, b, cc: (a[:, None, None] & b[None, :, None] & cc[None, None, :]).ravel()
    emask = np.concatenate([m3(allc, inn, inn), m3(inn, allc, inn), m3(inn, inn, allc)])
    nmask = m3(inn, inn, inn)
    assert abs(C @ G).max() == 0, "discrete curl grad must vanish"
    return C[:, emask], G[emask][:, nmask]


def rule_mult(n):
    z = sum(1 for v in n if v == 0)
    return 2 if z == 0 else (1 if z == 1 else 0)


def yee_predicted(M):
    lam, mult, trip = [], [], []
    for n in product(range(M), repeat=3):
        m = rule_mult(n)
        if m:
            lam.append(sum(4 * np.sin(v * np.pi / (2 * M)) ** 2 for v in n))
            mult.append(m)
            trip.append(n)
    return np.array(lam), np.array(mult), trip


for M in (6, 8, 10):
    ts = time.time()
    Cr, Gr = yee_operators(M)
    A = (Cr.T @ Cr).toarray()
    ev = np.linalg.eigvalsh(A)
    nzero = int(np.sum(ev < 1e-9))
    phys = np.sort(ev[ev >= 1e-9])
    lam, mult, _ = yee_predicted(M)
    pred = np.sort(np.repeat(lam, mult))
    ok = len(pred) == len(phys)
    dmax = np.abs(pred - phys).max() if ok else np.nan
    print(f"M={M:2d}: unknowns {A.shape[0]:5d}, zero modes {nzero} (expected (M-1)^3 = {(M-1)**3}), "
          f"nonzero {len(phys)} (rule predicts {len(pred)} = (M-1)^2(2M+1) = {(M-1)**2*(2*M+1)}), "
          f"max |lambda_Yee - lambda_rule| = {dmax:.2e}  [{time.time()-ts:.1f}s]")

# finer grid: lowest ~150 physical levels with a grad-div penalty (gradient modes pushed up)
M = 16
s_pen = 40.0
Cr, Gr = yee_operators(M)
A = (Cr.T @ Cr + s_pen * (Gr @ Gr.T)).tocsc()
ts = time.time()
ev, vec = eigsh(A, k=160, sigma=-1e-3, which="LM")
order = np.argsort(ev); ev, vec = ev[order], vec[:, order]
div = np.linalg.norm(Gr.T @ vec, axis=0)
phys24 = ev[div < 1e-6]
lam, mult, trip = yee_predicted(M)
pred24 = np.sort(np.repeat(lam, mult))[:len(phys24)]
print(f"M={M}: {len(phys24)} of 160 lowest eigenvectors are divergence-free "
      f"(lowest gradient-mode eigenvalue predicted {s_pen*3*4*np.sin(np.pi/(2*M))**2:.3f}); "
      f"max |lambda_Yee - lambda_rule| over them = {np.abs(pred24-phys24).max():.2e}  [{time.time()-ts:.1f}s]")

# level table: Yee (M=24) degenerate groups vs rule, labelled by continuum triple class
xy = (M / np.pi) * np.sqrt(phys24)                # Yee omega L/(c pi)
cls = {}                                          # discrete eigenvalue -> list of (sorted triple, multiplicity)
for n in product(range(8), repeat=3):
    m = rule_mult(n)
    if m:
        lamd = round(sum(4 * np.sin(v * np.pi / (2 * M)) ** 2 for v in n), 10)
        key = tuple(sorted(n, reverse=True))
        d = cls.setdefault(lamd, {})
        d[key] = d.get(key, 0) + m
groups, start = [], 0
for i in range(1, len(phys24) + 1):
    if i == len(phys24) or phys24[i] - phys24[i - 1] > 1e-8 * phys24[i]:
        groups.append((phys24[start:i].mean(), i - start)); start = i
groups = groups[:-1]                              # last group may be cut by k = 160
lam_keys = np.array(sorted(cls))
print(f"\nlowest {min(30, len(groups))} Yee (M={M}) degenerate groups vs the 2/1/0 rule "
      f"(x_cont = |n|; x_Yee = M sqrt(lambda)/pi)")
print("  x_Yee    Yee mult | class (triple: rule mult)   |n|^2  x_cont   f_cont [MHz]  hbar w/k_B [mK]")
n_match = 0
for lamg, sz in groups[:30]:
    j = np.argmin(abs(lam_keys - lamg))
    d = cls[lam_keys[j]]
    rm = sum(d.values())
    n_match += (rm == sz) and abs(lam_keys[j] - lamg) < 1e-8
    trip0 = next(iter(d))
    q = sum(v * v for v in trip0)
    desc = ", ".join(f"{t}:{m}" for t, m in d.items())
    f = c * np.sqrt(q) / (2 * L)
    print(f"  {M*np.sqrt(lamg)/np.pi:6.4f}  {sz:4d}     | {desc:26s} {rm:3d}  {q:4d}  {np.sqrt(q):6.3f}  "
          f"{f/1e6:9.2f}   {hbar*2*np.pi*f/k_B*1e3:8.3f}")
print(f"groups whose Yee multiplicity == rule multiplicity: {n_match}/{min(30, len(groups))}")
print("(continuum degeneracies that are accidental, e.g. |n|^2 = 17 = (4,1,0)+(3,2,2) or 18 = (4,1,1)+(3,3,0), "
      "split on the lattice into their rule-predicted parts)")

# ---------------------------------------------------------------------------------------------
hdr("B. exact mode counting and the Weyl law")
XMAX = 2000
NMAX = XMAX ** 2
ts = time.time()
k = np.arange(1, XMAX + 1, dtype=np.int64)
sq = k * k
p1 = np.zeros(NMAX + 1); p1[sq] = 1.0                        # [N = k^2, k >= 1]
s2 = (sq[:, None] + sq[None, :]).ravel(); s2 = s2[s2 <= NMAX]
p2 = np.bincount(s2, minlength=NMAX + 1).astype(np.float64)  # #(a,b >= 1) with a^2+b^2 = N  (exact ints)
p3f = fftconvolve(p2, p1)[:NMAX + 1]
p3 = np.rint(p3f)
err_int = np.abs(p3f - p3).max()
modes = (2 * p3 + 3 * p2).astype(np.int64)                  # rule: 2 x (all n_i>=1) + 3 x (one zero)
# independent count: full Z^3 ball shell counts r3
r1 = np.zeros(NMAX + 1); r1[0] = 1; r1[sq] = 2
r2 = 4 * p2 + 4 * p1; r2[0] = 1
r3f = fftconvolve(r2, r1)[:NMAX + 1]
r3 = np.rint(r3f).astype(np.int64)
err_int = max(err_int, np.abs(r3f - r3).max())
print(f"shell counts to N = {NMAX:.1e} (x <= {XMAX}) built in {time.time()-ts:.1f}s; max FFT rounding offset {err_int:.1e}")
# brute-force check for x <= 40
nb = np.arange(0, 41)
L3 = nb[:, None, None] ** 2 + nb[None, :, None] ** 2 + nb[None, None, :] ** 2
Z = (nb[:, None, None] == 0).astype(int) + (nb[None, :, None] == 0) + (nb[None, None, :] == 0)
W = np.where(Z == 0, 2, np.where(Z == 1, 1, 0))
bf = np.bincount(L3.ravel(), weights=W.ravel(), minlength=1601)[:1601]
print(f"brute-force (all triples 0..40) vs convolution shell counts, N <= 1600: identical = {np.array_equal(bf.astype(np.int64), modes[:1601])}")
# identity 4*modes(N) = r3(N) - 6 [N nonzero square] - [N = 0]
ident = r3 - 6 * p1.astype(np.int64); ident[0] -= 1
print(f"identity 4*modes(N) == r3(N) - 6[N=k^2,k>=1] - [N=0] holds for all N <= {NMAX:.0e}: {np.array_equal(4*modes, ident)}")
print("  => N(x) = (1/4) #{n in Z^3 : |n| <= x} - (3/2) floor(x) - 1/4   (exact, for x >= 0)")
Ncum = np.cumsum(modes)
for xx in (10, 100, 1000, 2000):
    Nx = Ncum[xx * xx]
    weyl = np.pi / 3 * xx ** 3
    print(f"  x = kL/pi = {xx:5d}: N = {Nx:14d}   Weyl-only (pi/3)x^3 = {weyl:18.2f}   "
          f"+edge+corner = {weyl - 1.5*xx + 0.5:18.2f}   N - Weyl-only = {Nx - weyl:10.2f}")

# heat trace K(t) = sum_modes exp(-t x^2), direct sum over shells (independent of theta-function algebra)
nz = np.nonzero(modes)[0]
wz = modes[nz].astype(np.float64)
xz = np.sqrt(nz.astype(np.float64))
c3, c2, c1, c0 = np.pi ** 1.5 / 4, 0.0, -0.75 * np.sqrt(np.pi), 0.5
tt = np.logspace(-5, 0.5, 120)
Kt = np.array([np.sum(wz * np.exp(-t * nz)) for t in tt])
fitmask = tt <= 0.3
Bm = np.vstack([tt ** -1.5, tt ** -1.0, tt ** -0.5, np.ones_like(tt), tt ** 0.5]).T
coef, *_ = np.linalg.lstsq(Bm[fitmask] / Kt[fitmask, None], np.ones(fitmask.sum()), rcond=None)
print("\nheat trace K(t) = sum exp(-t x^2), fit on 1e-5 <= t <= 0.3 (relative LSQ), basis t^-3/2, t^-1, t^-1/2, 1, t^1/2:")
names = ["volume  t^-3/2", "surface t^-1  ", "edge    t^-1/2", "corner  t^0   ", "(none)  t^+1/2"]
for nm, cf, pr in zip(names, coef, [c3, c2, c1, c0, 0.0]):
    print(f"  {nm}: fitted {cf:+.12f}   predicted {pr:+.12f}   diff {cf-pr:+.2e}")
rem = Kt - (c3 * tt ** -1.5 + c1 * tt ** -0.5 + c0)
rem_pred = 1.5 * ((np.pi / tt) ** 1.5 - (np.pi / tt) ** 0.5) * np.exp(-np.pi ** 2 / tt)
for t in (1e-3, 0.1, 0.5, 1.0, 2.0):
    i = np.argmin(abs(tt - t))
    print(f"  t = {tt[i]:.3g}: K - (3-term) = {rem[i]:+.3e}   leading-image prediction {rem_pred[i]:+.3e}")

# Gaussian-smoothed staircase N_sigma(x) = sum_modes Phi((x - x_j)/sigma)
sig = 1.0
xg = np.linspace(20, 400, 96)
sel = xz <= 400 + 12 * sig
Ns = np.zeros_like(xg)
for i, xv in enumerate(xg):
    Ns[i] = np.sum(wz[sel] * ndtr((xv - xz[sel]) / sig))
res_s = Ns - np.pi / 3 * (xg ** 3 + 3 * sig ** 2 * xg)
cf_s = np.polyfit(xg, res_s, 2)
print(f"\nGaussian-smoothed N (sigma = {sig} in x), 20 <= x <= 400, residual after the smoothed volume term")
print(f"  quadratic fit: x^2 coef {cf_s[0]:+.3e} (surface; predicted 0), x coef {cf_s[1]:+.8f} (edge; predicted -1.5), "
      f"const {cf_s[2]:+.6f} (corner; predicted +0.5)")
print(f"  max |residual - (-1.5 x + 0.5)| = {np.abs(res_s - (-1.5*xg + 0.5)).max():.2e}")
# raw staircase residual, for the figure and to show the size of lattice-point fluctuations
xr = np.linspace(1, 400, 4000)
Nraw = Ncum[np.floor(xr ** 2).astype(np.int64)]
res_raw = Nraw - np.pi / 3 * xr ** 3
cf_raw = np.polyfit(xr[xr > 20], res_raw[xr > 20], 2)
print(f"  raw (unsmoothed) N(x): quadratic fit x^2 {cf_raw[0]:+.2e}, x {cf_raw[1]:+.3f}, const {cf_raw[2]:+.2f}; "
      f"rms fluctuation about -1.5x+0.5 for 300<x<400: {np.std((res_raw+1.5*xr-0.5)[xr>300]):.1f}")

# ---------------------------------------------------------------------------------------------
hdr("C. thermal light in the cube")
mp.mp.dps = 30


def theta3(t):          # sum_{n in Z} exp(-pi n^2 t)
    return mp.jtheta(3, 0, mp.e ** (-mp.pi * t))


def Lam(w):             # pi^-w Gamma(w) E3(w), E3(w) = sum' |n|^-2w over Z^3 (Riemann/Ewald split)
    f = lambda t: (t ** (w - 1) + t ** (mp.mpf(1) / 2 - w)) * (theta3(t) ** 3 - 1)
    return mp.quad(f, [1, 4, 16, mp.inf]) - 1 / w - 1 / (mp.mpf(3) / 2 - w)


def E3(w):
    w = mp.mpf(w)
    return mp.pi ** w * Lam(w) / mp.gamma(w)


def Zmode(s):           # spectral zeta of the EM cube, Z(s) = sum_modes x^-s = E3(s/2)/4 - (3/2) zeta(s)
    return E3(mp.mpf(s) / 2) / 4 - mp.mpf(3) / 2 * mp.zeta(s)


E3_2 = E3(2)
E3_half = E3(mp.mpf(1) / 2)
Zm1 = Zmode(-1)
Zm3 = Zmode(-3)
Z0 = Zmode(mp.mpf("1e-20"))
direct_E3_2 = np.sum(r3[1:] / np.arange(1, NMAX + 1, dtype=np.float64) ** 2) + 4 * np.pi / np.sqrt(NMAX + 0.5)
Zfp = E3_half / 4 - mp.mpf(3) / 2 * mp.euler
eps_C = float(Zm1) / 2                     # Casimir energy in units of hbar c pi / L
print(f"Epstein E3(2) = sum'|n|^-4 = {float(E3_2):.10f}  (direct lattice sum + tail: {direct_E3_2:.6f})")
print(f"Z(0) = {float(Z0):.10f} (should be +1/2: corner term)")
print(f"Z(-1) = {float(Zm1):.10f}  -> zeta-regularised zero-point energy E_Cas = (hbar/2) sum omega = "
      f"{eps_C:.10f} hbar c pi/L = {np.pi*eps_C:.10f} hbar c/L")
print(f"   closed form (hbar c/8L)[pi/2 - E3(2)/(2 pi^2)] = {float((mp.pi/2 - E3_2/(2*mp.pi**2))/8):.10f} hbar c/L")
print(f"Z finite part at s=1: Z_fp = E3(1/2)/4 - (3/2) gamma_E = {float(Zfp):.10f}  (E3(1/2) = {float(E3_half):.8f}, "
      f"E3(1) = pi E3(1/2) = {float(mp.pi*E3_half):.8f})")
print(f"Z(-3) = {float(Zm3):.6e}")


def u_exact(tau):       # U / (hbar c pi / L)
    m = xz < 60 * tau
    return np.sum(wz[m] * xz[m] / np.expm1(xz[m] / tau))


def n_exact(tau):
    m = xz < 60 * tau
    return np.sum(wz[m] / np.expm1(xz[m] / tau))


def cv_exact(tau):      # C_V / k_B
    m = xz < 60 * tau
    y = xz[m] / tau
    return np.sum(wz[m] * (y / (2 * np.sinh(y / 2))) ** 2)


def u_sb(tau):
    return np.pi ** 5 * tau ** 4 / 15


def u_weyl(tau, order=4):
    terms = [u_sb(tau), -np.pi ** 2 * tau ** 2 / 4, tau / 2, -eps_C]
    return sum(terms[:order])


def n_weyl(tau, order=6):
    terms = [2 * np.pi * ZETA3 * tau ** 3, -1.5 * tau * np.log(tau), float(Zfp) * tau, -0.25,
             float(Zm1) / (12 * tau), -float(Zm3) / (720 * tau ** 3)]
    return sum(terms[:order])


def cv_weyl(tau, order=3):
    terms = [4 * np.pi ** 5 * tau ** 3 / 15, -np.pi ** 2 * tau / 2, 0.5]
    return sum(terms[:order])


tau_max_exact = XMAX / 60.0
print(f"\nexact sums use all modes with x < 60 tau; feasible here for tau <= {tau_max_exact:.1f} "
      f"(T <= {tau_max_exact*theta*1e3:.0f} mK)")
print("\n  T [mK]    tau     U_exact/U_SB   (U_exact - U_4term)/U_exact   N_exact - N_weyl(6 terms)   C_exact/C_weyl - 1")
for T_mK in (1.0, 1.5, 2.0, 3.0, 5.0, 7.19, 10.0, 15.0, 24.0, 50.0, 100.0, 200.0):
    tau = T_mK * 1e-3 / theta
    ue = u_exact(tau)
    print(f"  {T_mK:7.2f} {tau:7.3f}   {ue/u_sb(tau):12.8f}   {(ue-u_weyl(tau))/ue:+.3e}"
          f"                  {n_exact(tau)-n_weyl(tau):+.3e}              {cv_exact(tau)/cv_weyl(tau)-1:+.3e}")

# T_1%: highest T where |U/(aT^4V) - 1| reaches 0.01
T_grid = np.logspace(np.log10(0.3e-3), np.log10(0.3), 1500)
dev = np.array([u_exact(T / theta) / u_sb(T / theta) - 1 for T in T_grid])
cross = np.nonzero(np.diff(np.sign(np.abs(dev) - 0.01)))[0]
print(f"\n|U/aT^4V - 1| = 1% crossings on 0.3 mK..300 mK grid: {len(cross)} crossing(s); "
      f"dev monotone in T: {bool(np.all(np.diff(dev) > 0))}")
f_dev = lambda T: u_exact(T / theta) / u_sb(T / theta) - 1 + 0.01
T1 = brentq(f_dev, T_grid[cross[-1]], T_grid[cross[-1] + 1], xtol=1e-12)
T1_edge = theta * np.sqrt(15 / (4 * np.pi ** 3 * 0.01))
T1_w = theta * brentq(lambda tau: u_weyl(tau) / u_sb(tau) - 0.99, 1, 10, xtol=1e-14)
print(f"T_1% (exact modes)                         = {T1*1e3:.4f} mK  (tau = {T1/theta:.4f})")
print(f"T_1% (Weyl: edge term only, 15/(4pi^3 tau^2) = 0.01) = {T1_edge*1e3:.4f} mK")
print(f"T_1% (Weyl: edge + corner + Casimir terms)  = {T1_w*1e3:.4f} mK")
# where does discreteness (beyond the 4-term smooth expansion) reach 1% ?
dev4 = np.array([abs(u_exact(T / theta) / u_weyl(T / theta) - 1) for T in T_grid])
c4 = np.nonzero(dev4 >= 0.01)[0]
T_disc = brentq(lambda T: abs(u_exact(T / theta) / u_weyl(T / theta) - 1) - 0.01,
                T_grid[c4[-1]], T_grid[c4[-1] + 1], xtol=1e-12)
print(f"highest T where |U_exact/U_4term - 1| >= 1% (lattice discreteness visible): {T_disc*1e3:.4f} mK "
      f"(tau = {T_disc/theta:.4f})")
# decay rate of the remainder
taus_r = np.linspace(0.10, 0.75, 14)
rr = np.array([abs(u_exact(t) - u_weyl(t)) for t in taus_r])
ok_r = rr > 1e-13 * np.array([u_exact(t) for t in taus_r])
slope = np.polyfit(taus_r[ok_r], np.log(rr[ok_r]), 1)[0]
Bf = np.vstack([np.ones(ok_r.sum()), np.log(taus_r[ok_r]), taus_r[ok_r]]).T
cf_r, *_ = np.linalg.lstsq(Bf, np.log(rr[ok_r]), rcond=None)
print(f"|U_exact - U_4term| for 0.10 < tau < 0.75: pure exponential fit exp({slope:.2f} tau); "
      f"fit A tau^p exp(b tau): p = {cf_r[1]:.2f}, b = {cf_r[2]:.2f}  (expectation b = -4 pi^2 = {-4*np.pi**2:.2f}, "
      f"i.e. exp(-2L * 2 pi k_B T/(hbar c)))")

# lowest mode
x1 = np.sqrt(2.0)
f1 = c * x1 / (2 * L)
print(f"\nlowest mode: (1,1,0) and permutations, 1 polarisation each -> 3 modes; x = sqrt2")
print(f"  omega_1 = c pi sqrt2 / L = {2*np.pi*f1:.6e} rad/s,  f_1 = {f1/1e6:.4f} MHz,  lambda = {c/f1:.4f} m")
print(f"  hbar omega_1 / k_B = {hbar*2*np.pi*f1/k_B*1e3:.4f} mK")
print(f"  next: (1,1,1) x2 at {c*np.sqrt(3)/2/1e6:.2f} MHz ({theta*np.sqrt(3)*1e3:.3f} mK); "
      f"(2,1,0) x6 at {c*np.sqrt(5)/2/1e6:.2f} MHz ({theta*np.sqrt(5)*1e3:.3f} mK)")

# Casimir energy from the T^0 term of the exact thermal energy
taus_c = np.linspace(1.0, 25.0, 25)
t0term = np.array([u_exact(t) - u_weyl(t, 3) for t in taus_c])
print(f"\nT^0 term: u_exact - (pi^5 tau^4/15 - pi^2 tau^2/4 + tau/2) for 1 <= tau <= 25:")
print(f"  mean {t0term.mean():+.10f}, spread {t0term.max()-t0term.min():.2e}  (units hbar c pi/L)")
print(f"  -> {np.pi*t0term.mean():+.8f} hbar c/L ;  predicted -E_Cas = {-np.pi*eps_C:+.8f} hbar c/L")

# ---------------------------------------------------------------------------------------------
hdr("D. the 1 m cube at 20 C and at 2.725 K")
print("(exact-mode values from the corrected-Weyl/Mellin expansion, which matched the exact mode sums above;\n"
      " U and C_V expansions have no further power-law terms, N_gamma's next term is quoted as its error)")
for T in (293.15, 2.725):
    tau = T / theta
    U_c, U_x = E_unit * u_sb(tau), E_unit * u_weyl(tau)
    N_c, N_x = 2 * np.pi * ZETA3 * tau ** 3, n_weyl(tau, 5)
    N_err = abs(float(Zm3) / (720 * tau ** 3))
    C_c, C_x = k_B * cv_weyl(tau, 1), k_B * cv_weyl(tau)
    varN = np.pi ** 3 * tau ** 3 / 3                   # continuum Bose variance sum n(n+1)
    sdU = T * np.sqrt(k_B * C_c)
    print(f"\nT = {T} K: tau = {tau:.6f}")
    print(f"  U   continuum aT^4V = {U_c:.6e} J ; exact-mode = {U_x:.6e} J ; shift {U_x-U_c:+.3e} J "
          f"(rel {(U_x-U_c)/U_c:+.2e}); thermal sd of U = sqrt(k T^2 C) = {sdU:.2e} J")
    print(f"  N_g continuum 2 zeta3/pi^2 (kT/hbar c)^3 V = {N_c:.6e} ; exact-mode = {N_x:.6e} (+-{N_err:.1e}) ; "
          f"shift {N_x-N_c:+.4e} (rel {(N_x-N_c)/N_c:+.2e}); sd of N = {np.sqrt(varN):.2e}")
    print(f"  C_V continuum 4aT^3V = {C_c:.6e} J/K ; exact-mode = {C_x:.6e} J/K ; rel shift {(C_x-C_c)/C_c:+.2e}")
    print(f"  a T^4 V check: {a_rad*T**4*V:.6e} J ; 4 a T^3 V = {4*a_rad*T**3*V:.6e} J/K")

# ---------------------------------------------------------------------------------------------
hdr("E. figures")
# 1. Yee staircase vs rule
fig, ax = plt.subplots(figsize=(6.4, 4.0))
xs = np.sort(xy)
cont_all = []
for n in product(range(8), repeat=3):
    m = rule_mult(n)
    cont_all += [np.sqrt(sum(v * v for v in n))] * m
cont_all = np.sort(cont_all)
cont_all = cont_all[cont_all <= xs.max() + 0.05]
ax.step(cont_all, np.arange(1, len(cont_all) + 1), where="post", color=SERIES[0], label="continuum, 2/1/0 polarisation rule")
ax.step(xs, np.arange(1, len(xs) + 1), where="post", color=SERIES[1], ls="--",
        label=f"Yee curl-curl eigenproblem, {M}$^3$ grid (div-free modes)")
xx = np.linspace(0, xs.max(), 200)
ax.plot(xx, np.pi / 3 * xx ** 3 - 1.5 * xx + 0.5, color=SERIES[2], lw=1.0, label=r"Weyl: $(\pi/3)x^3 - 1.5x + 0.5$")
ax.set_xlabel(r"$x = \omega L/(c\pi)$")
ax.set_ylabel("number of modes with frequency below x")
ax.set_title("PEC cube: mode staircase, rule vs independent lattice eigenproblem")
ax.legend(loc="upper left")
save(fig, "k2/sa1_yee_staircase.png")

# 2. Weyl residual: raw and smoothed
fig, ax = plt.subplots(figsize=(6.4, 4.0))
ax.plot(xr, res_raw, color=SERIES[0], lw=0.4, alpha=0.6, label=r"exact $N(x) - (\pi/3)x^3$ (raw staircase)")
ax.plot(xg, res_s, "o", ms=3, color=SERIES[1], label=r"Gaussian-smoothed ($\sigma=1$), smoothed volume term removed")
ax.plot(xr, -1.5 * xr + 0.5, color=SERIES[2], lw=1.2, label=r"edge + corner terms: $-\frac{3}{2}x + \frac{1}{2}$")
ax.set_xlabel(r"$x = kL/\pi$")
ax.set_ylabel(r"$N(x) - (\pi/3)\,x^3$")
ax.set_title("Beyond Weyl: no surface term, edge term -3x/2, corner +1/2")
ax.legend(loc="lower left")
save(fig, "k2/sa1_weyl_residual.png")

# 3. heat trace remainder
fig, ax = plt.subplots(figsize=(6.4, 4.0))
m = rem_pred > 1e-300
ax.semilogy(1 / tt, np.abs(rem) + 1e-300, "o", ms=3, color=SERIES[0], label="|K(t) - volume - edge - corner|, exact mode sum")
ax.semilogy(1 / tt[m], rem_pred[m], color=SERIES[1], lw=1.2, label=r"first image term $\frac{3}{2}[(\pi/t)^{3/2}-(\pi/t)^{1/2}]e^{-\pi^2/t}$")
ax.set_xlim(0, 4)
ax.set_ylim(1e-14, 10)
ax.set_xlabel("1/t")
ax.set_ylabel("remainder")
ax.set_title(r"Heat trace $\sum e^{-t x^2}$: three terms exact up to $e^{-\pi^2/t}$")
ax.legend(loc="upper right")
save(fig, "k2/sa1_heat_trace.png")

# 4. U / aT^4V
fig, ax = plt.subplots(figsize=(6.4, 4.0))
Tg = np.logspace(np.log10(0.5e-3), np.log10(0.3), 400)
ue_ = np.array([u_exact(T / theta) for T in Tg])
ax.semilogx(Tg * 1e3, ue_ / u_sb(Tg / theta), color=SERIES[0], lw=2.2, label="exact mode sum (Bose-Einstein)")
ax.semilogx(Tg * 1e3, u_weyl(Tg / theta, 2) / u_sb(Tg / theta), color=SERIES[1], ls="--", label="Weyl: volume + edge")
ax.semilogx(Tg * 1e3, u_weyl(Tg / theta, 4) / u_sb(Tg / theta), color=SERIES[2], ls=":", lw=2,
            label="Weyl: volume + edge + corner + Casimir")
ax.axhline(0.99, color=SERIES[7], lw=0.8, label="1% below Stefan-Boltzmann")
ax.axvline(T1 * 1e3, color=SERIES[3], lw=0.8, label=f"T_1% = {T1*1e3:.1f} mK")
ax.axvline(hbar * 2 * np.pi * f1 / k_B * 1e3, color=SERIES[6], lw=0.8, label=r"lowest mode $\hbar\omega_1/k_B$ = 10.2 mK")
ax.set_ylim(0, 1.1)
ax.set_xlabel("temperature T [mK]  (1 m PEC cube)")
ax.set_ylabel(r"$U(T) / (a T^4 V)$")
ax.set_title("Thermal light in the cube vs Stefan-Boltzmann")
ax.legend(loc="lower right")
save(fig, "k2/sa1_thermal_ratio.png")

# 5. Casimir from the T^0 term
fig, ax = plt.subplots(figsize=(6.4, 4.0))
taus5 = np.linspace(0.15, 25, 300)
y5 = np.array([np.pi * (u_exact(t) - u_weyl(t, 3)) for t in taus5])
ax.plot(taus5 * theta * 1e3, y5, color=SERIES[0], lw=4, alpha=0.5, label=r"exact $U - [aT^4V - \frac{\pi L}{4}\frac{(k_BT)^2}{\hbar c} + \frac{1}{2}k_BT]$")
ax.axhline(-np.pi * eps_C, color=SERIES[1], ls="--", label=f"$-E_{{Cas}}$ = {-np.pi*eps_C:.4f} $\\hbar c/L$ (Epstein zeta)")
ax.set_xscale("log")
ax.set_xlabel("temperature T [mK]")
ax.set_ylabel(r"remainder  [$\hbar c / L$]")
ax.set_ylim(-np.pi * eps_C - 0.06, -np.pi * eps_C + 0.06)
ax.set_title("The T$^0$ term of the thermal energy is minus the Casimir energy")
ax.legend(loc="upper right")
save(fig, "k2/sa1_casimir_from_thermal.png")

print(f"\ntotal runtime {time.time()-t0:.1f}s")
