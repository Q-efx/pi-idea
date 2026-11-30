"""K2 lead: independent re-verification of every key number reported by the K2 subagents.

Nothing here imports the subagents' code. Each block recomputes a number by my own route:
  1. Epstein lattice sum Z3(2) = sum' |n|^-4 (Ewald/theta split, written from scratch)
     -> EM cube Casimir finite part, scalar Dirichlet cube
  2. brute-force exponential-cutoff mode sum for the PEC cube (own shell counts), divergent
     terms subtracted analytically, finite part extrapolated
  3. parallel plates: closed-form exponential-cutoff sum, finite part -pi^2/720
  4. Casimir piston force via my own anisotropic Ewald box energy (finite differences)
  5. exact Bose-Einstein sums over the cube modes: T_1%, the T^0 term (= -E_Cas), photon numbers, C_V
  6. Planck oscillator with/without zero-point energy: why the T^0 term is -E_Cas (sympy)
  7. Casimir plates <-> blackbody duality (pure number check)
  8. cosmology: rho_crit c^2, Omega_r, age, equality epochs (quad, independent of sa4's ODE)
  9. Weyl counting identity spot check by brute force

Run from the project root:
  OMP_NUM_THREADS=1 .venv/bin/python experiments/k2/verify_k2.py | tee experiments/k2/verify_output.txt
Units: hbar = c = 1 inside the Casimir blocks (energies in hbar c / L); SI where stated.
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy import integrate, optimize, special

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import c, hbar, k_B  # noqa: E402

import mpmath as mp  # noqa: E402

t0 = time.time()
hc = hbar * c
CHECKS = []


def check(name, got, want, tol, rel=True):
    err = abs(got - want) / (abs(want) if rel and want != 0 else 1.0)
    ok = err <= tol
    CHECKS.append((name, ok))
    print(f"  [{'OK ' if ok else 'BAD'}] {name}: got {got:.12g}  want {want:.12g}  ({'rel' if rel else 'abs'} err {err:.1e}, tol {tol:.0e})")
    return ok


def head(t):
    print("\n" + "=" * 78 + "\n" + t + "\n" + "=" * 78)


# ---------------------------------------------------------------- 1. Epstein / Ewald
def gamma_m12(x):
    """Upper incomplete Gamma(-1/2, x) = 2 e^-x / sqrt(x) - 2 sqrt(pi) erfc(sqrt(x))."""
    return 2 * np.exp(-x) / np.sqrt(x) - 2 * np.sqrt(np.pi) * special.erfc(np.sqrt(x))


def epstein_s2(a1, a2, a3, nmax=None):
    """Z_Q(2) = sum'_{n in Z^3} (a1^2 n1^2 + a2^2 n2^2 + a3^2 n3^2)^-2 by the theta split at t = 1.

    Z_Q(s) = pi^s/Gamma(s) [ sum' Gamma(s, pi Q)(pi Q)^-s + (1/V) sum' Gamma(3/2-s, pi Q*)(pi Q*)^(s-3/2)
                              + 1/(V (s-3/2)) - 1/s ],   Q* = sum m_i^2/a_i^2,  V = a1 a2 a3.
    """
    a = np.array([a1, a2, a3], float)
    V = a.prod()
    cut = 40.0  # keep terms with pi*Q < cut (e^-40 ~ 4e-18)
    # direct sum
    r = [np.arange(-int(np.ceil(np.sqrt(cut / np.pi) / ai)) - 1, int(np.ceil(np.sqrt(cut / np.pi) / ai)) + 2) for ai in a]
    n1, n2, n3 = np.meshgrid(*r, indexing="ij")
    Q = (a[0] * n1) ** 2 + (a[1] * n2) ** 2 + (a[2] * n3) ** 2
    Q = Q[Q > 0]
    x = np.pi * Q
    direct = np.sum((1 + x) * np.exp(-x) / x**2)  # Gamma(2, x) = (1 + x) e^-x
    # dual sum
    r = [np.arange(-int(np.ceil(np.sqrt(cut / np.pi) * ai)) - 1, int(np.ceil(np.sqrt(cut / np.pi) * ai)) + 2) for ai in a]
    m1, m2, m3 = np.meshgrid(*r, indexing="ij")
    Qs = (m1 / a[0]) ** 2 + (m2 / a[1]) ** 2 + (m3 / a[2]) ** 2
    Qs = Qs[Qs > 0]
    y = np.pi * Qs
    dual = np.sum(gamma_m12(y) * np.sqrt(y)) / V
    return np.pi**2 * (direct + dual + 1 / (V * 0.5) - 0.5)


def E_em_box(a1, a2, a3):
    """Finite (zeta) part of the interior EM zero-point energy of a PEC box, units hbar c."""
    return (1 / 8) * (-(a1 * a2 * a3) / (2 * np.pi**2) * epstein_s2(a1, a2, a3) + (np.pi / 6) * (1 / a1 + 1 / a2 + 1 / a3))


head("1. Epstein lattice sum and the cube's Casimir finite part (my own Ewald code)")
Z32 = epstein_s2(1.0, 1.0, 1.0)
# brute-force sanity: partial sum to R plus continuum tail 4 pi / R
R = 60
g = np.arange(-R, R + 1)
n1, n2, n3 = np.meshgrid(g, g, g, indexing="ij")
q = (n1**2 + n2**2 + n3**2).astype(float)
qq = q[(q > 0) & (q <= R * R)]
brute = np.sum(1 / qq**2) + 4 * np.pi / R
print(f"  Z3(2) Ewald = {Z32:.13f}   brute force |n|<=60 + tail 4pi/R = {brute:.6f}")
check("Z3(2) vs subagent sa2 value 16.5323159597617", Z32, 16.5323159597617, 1e-12)
E_cube = E_em_box(1, 1, 1)
print(f"  E_EM(cube) = (1/8)[pi/2 - Z3(2)/(2 pi^2)] = {E_cube:.12f} hbar c/L   (SI, L = 1 m: {E_cube*hc:.4e} J)")
check("EM cube finite part (sa1, sa2: 0.0916574270)", E_cube, 0.0916574270, 1e-9)
# scalar Dirichlet: S3 = (1/8)[Z3 - 3 Z2 + 3 Z1] at s = -1/2, all in units pi/L
Z3m = -Z32 / (2 * np.pi**2)                                     # = Z_Lambda(-1/2) L / 1
S2sq = 4 * float(mp.zeta(1.5) * mp.dirichlet(1.5, [0, 1, 0, -1]))  # sum' over Z^2 of |n|^-3 = 4 zeta(3/2) beta(3/2)
Z2m = -S2sq / (4 * np.pi)
Z1m = -np.pi / 6
E_dir = 0.5 * (Z3m - 3 * Z2m + 3 * Z1m) / 8
print(f"  square-lattice sum' |n|^-3 = 4 zeta(3/2) beta(3/2) = {S2sq:.10f}")
print(f"  E_Dirichlet(cube) = {E_dir:.12f} hbar c/L")
check("scalar Dirichlet cube (sa2: -0.0157321825)", E_dir, -0.0157321825, 1e-8)

# ---------------------------------------------------------------- 2. brute-force cutoff sum
head("2. Brute-force exponential-cutoff mode sum of the PEC cube (own shell counts)")
Nmax = 1_000_000
sq = np.zeros(Nmax + 1)
k = np.arange(1, int(np.sqrt(Nmax)) + 1)
sq[k * k] = 1.0                                    # positive integers squared


def conv(u, v):
    n = len(u) + len(v) - 1
    L2 = 1 << (n - 1).bit_length()
    w = np.fft.irfft(np.fft.rfft(u, L2) * np.fft.rfft(v, L2), L2)[: Nmax + 1]
    return np.rint(w)


p2 = conv(sq, sq)                                  # ordered pairs of positive ints
p3 = conv(p2, sq)                                  # ordered triples of positive ints
w = 2 * p3 + 3 * p2                                # EM weights: 2 if all > 0, 1 if exactly one zero
print(f"  first weights W(N), N = 0..12: {w[:13].astype(int).tolist()}")
Ns = np.arange(Nmax + 1, dtype=np.longdouble)
rootN = np.sqrt(Ns)
eps_list = np.array([0.30, 0.25, 0.20, 0.16, 0.13, 0.10, 0.08, 0.065])
rem = []
for eps in eps_list:
    e = np.longdouble(eps)
    S = np.sum(w.astype(np.longdouble) * rootN * np.exp(-e * rootN))
    div = (np.longdouble(24) * np.pi / e**4 - 6 / e**2) / 4   # (1/4)[24 pi/eps^4 - 3*2/eps^2]
    rem.append(float((S - div) * np.pi / 2))                   # E L/(hbar c) = (pi/2) * sum
rem = np.array(rem)
# remainder = E_fin + c2 eps^2 + c4 eps^4  (no odd powers, no log: box heat kernel has no t^1/2 term)
A = np.vstack([np.ones_like(eps_list), eps_list**2, eps_list**4]).T
coef, *_ = np.linalg.lstsq(A, rem, rcond=None)
A2 = A[2:, :2]
coef2, *_ = np.linalg.lstsq(A2, rem[2:], rcond=None)
for eps, r_ in zip(eps_list, rem):
    print(f"    eps = lam*pi/L = {eps:5.3f}: E(lam) - volume - edge = {r_:.10f}")
print(f"  extrapolated eps -> 0: {coef[0]:.10f} (3-term fit), {coef2[0]:.10f} (2-term fit, small eps)")
check("brute-force finite part vs Ewald", coef[0], E_cube, 2e-6)

# ---------------------------------------------------------------- 3. plates
head("3. Parallel PEC plates, exponential cutoff, closed form (mpmath 40 digits)")
mp.mp.dps = 40


def plates_energy(d, lam):
    """E/A in hbar c units: (1/2) sum_n g_n int d^2k/(2pi)^2 omega e^-lam omega, g_0 = 1, g_n = 2."""
    f = lambda kap: mp.e**(-lam * kap) * (kap**2 / lam + 2 * kap / lam**2 + 2 / lam**3) / (2 * mp.pi)
    s = f(0) + 2 * mp.nsum(lambda n: f(n * mp.pi / d), [1, mp.inf])
    return s / 2


d = mp.mpf(1)
for lam in [mp.mpf("0.1"), mp.mpf("0.03"), mp.mpf("0.01")]:
    fin = plates_energy(d, lam) - 3 * d / (mp.pi**2 * lam**4)
    print(f"    lam/d = {float(lam):5.3f}: E/A - 3d/(pi^2 lam^4) = {float(fin):.12f}")
# the remainder is -pi^2/720 + pi^4 lam^2/(5040 d^5) + O(lam^4) (sa2's sympy series); remove the lam^2 term
print(f"    minus the O(lam^2) term pi^4 lam^2/5040: {float(fin - mp.pi**4 * lam**2 / 5040):.12f}")
check("plates finite part (lam/d = 0.01, lam^2 term removed) vs -pi^2/720",
      float(fin - mp.pi**4 * lam**2 / 5040), -np.pi**2 / 720, 1e-8)
mp.mp.dps = 15

# ---------------------------------------------------------------- 4. piston
head("4. EM Casimir piston in a 1 x 1 PEC tube (own anisotropic Ewald, central differences)")
Ltot = 30.0
h = 1e-3


def Etot(x):
    return E_em_box(1, 1, x) + E_em_box(1, 1, Ltot - x)


sa2_table = {0.5: -4.3425148404e-01, 1.0: -7.6127574199e-03, 2.0: -8.3827407037e-06}
for x, ref in sa2_table.items():
    F = -(Etot(x + h) - Etot(x - h)) / (2 * h)
    F2 = -(Etot(x + h / 2) - Etot(x - h / 2)) / h
    Fr = (4 * F2 - F) / 3                                    # Richardson on the step size
    Flone = -(E_em_box(1, 1, x + h) - E_em_box(1, 1, x - h)) / (2 * h)
    print(f"    x/a = {x}: piston F = {Fr:+.8e} hbar c/a^2 ; lone box -dE_fin/dx = {Flone:+.6e}")
    check(f"piston force at x = {x} (sa2 table)", Fr, ref, 3e-6 if x < 2 else 1e-3)
sigma_inf = (E_em_box(1, 1, 31.0) - E_em_box(1, 1, 29.0)) / 2
print(f"  slope of E_fin(1,1,c) for large c (the 'phantom outward pull' of a lone box) = {sigma_inf:.10f}")
# E_fin(1,1,c) ~ -SIGMA c for large c, so a lone box's finite-part "force" -dE/dc tends to +SIGMA (outward)
check("SIGMA = S2/(16 pi^2), S2 = 4 zeta(2) Catalan (E_fin ~ -SIGMA c)", -sigma_inf, 4 * float(mp.zeta(2) * mp.catalan) / (16 * np.pi**2), 1e-8)

# ---------------------------------------------------------------- 5. thermal
head("5. Exact Bose-Einstein sums over the 1 m cube's modes")
L = 1.0
theta = hc * np.pi / (k_B * L)                     # temperature unit: tau = T/theta
a_rad = np.pi**2 * k_B**4 / (15 * hbar**3 * c**3)
ws = w.astype(float)
xN = np.sqrt(np.arange(Nmax + 1, dtype=float))     # x = |n| = kL/pi


def U_exact(T):
    tau = T / theta
    m = (xN > 0) & (xN < 60 * tau)
    xx = xN[m]
    return np.sum(ws[m] * xx / np.expm1(xx / tau)) * hc * np.pi / L     # J


def U_4term(T):
    tau = T / theta
    return (np.pi**5 * tau**4 / 15 - np.pi**2 * tau**2 / 4 + tau / 2) * hc * np.pi / L - E_cube * hc / L


print(f"  theta = hbar c pi/(k_B L) = {theta*1e3:.6f} mK; lowest mode x = sqrt2: f = {c*np.sqrt(2)/(2*L)/1e6:.4f} MHz, "
      f"hbar w/k_B = {hbar*c*np.pi*np.sqrt(2)/L/k_B*1e3:.4f} mK")
T1 = optimize.brentq(lambda T: U_exact(T) / (a_rad * T**4 * L**3) - 0.99, 0.010, 0.060, xtol=1e-9)
print(f"  T_1% (exact mode sum, U/aT^4V = 0.99) = {T1*1e3:.4f} mK")
check("T_1% (sa1: 24.2685 mK)", T1 * 1e3, 24.2685, 2e-5)
for frac in (0.98, 0.90, 0.50):
    Tf = optimize.brentq(lambda T: U_exact(T) / (a_rad * T**4 * L**3) - frac, 0.001, 0.060, xtol=1e-9)
    print(f"  the cube holds {100*frac:.0f}% of the infinite-space aT^4V at T = {Tf*1e3:.3f} mK")
T1_edge = theta * np.sqrt(15 / (4 * np.pi**3) / 0.01)
print(f"  edge-term-only estimate 15/(4 pi^3 tau^2) = 1%: {T1_edge*1e3:.3f} mK (my pre-registered pencil value: 25 mK)")
for tau in (3.0, 6.0, 12.0):
    T = tau * theta
    t0term = (U_exact(T) / (hc * np.pi / L) - (np.pi**5 * tau**4 / 15 - np.pi**2 * tau**2 / 4 + tau / 2)) * np.pi
    print(f"    tau = {tau:4.1f}: [U_exact - (T^4 + T^2 + T terms)] = {t0term:+.9f} hbar c/L")
check("T^0 term of U(T) = -E_Cas", t0term, -E_cube, 1e-6)
for T in (293.15, 2.725):
    U = a_rad * T**4 * L**3
    Nph = 2 * special.zeta(3) / np.pi**2 * (k_B * T / hc) ** 3 * L**3
    Cv = 4 * a_rad * T**3 * L**3
    print(f"  T = {T:7.3f} K: U = {U:.6e} J, photons = {Nph:.6e}, C_V = {Cv:.6e} J/K")
check("photons at 293.15 K (sa1 5.110745e14)", 2 * special.zeta(3) / np.pi**2 * (k_B * 293.15 / hc) ** 3, 5.110745e14, 1e-6)
check("C_V at 2.725 K (sa1 6.123652e-14)", 4 * a_rad * 2.725**3, 6.123652e-14, 1e-6)

# ---------------------------------------------------------------- 6. Planck oscillator series
head("6. Why the T^0 term is -E_Cas: one oscillator, with and without zero-point energy")
import sympy as sp  # noqa: E402

y = sp.symbols("y", positive=True)                  # y = hbar w / k_B T
without = sp.series(y / (sp.exp(y) - 1), y, 0, 5).removeO()
with_zp = sp.series(y / (sp.exp(y) - 1) + y / 2, y, 0, 5).removeO()
print(f"  <E>/kT without zero point: {sp.expand(without)}")
print(f"  <E>/kT with    zero point: {sp.expand(with_zp)}   (no y^1 term = no T^0 term)")
print("  -> high T: each mode gives kT - hbar w/2 + ...; summed and regularised, sum(hbar w/2) = E_Cas,")
print("     and the 'number of modes' (zeta(0) = heat-kernel constant) = 1/2 gives the +kT/2 term.")
CHECKS.append(("Planck series with ZPE has no constant term", sp.expand(with_zp).coeff(y, 1) == 0))

# ---------------------------------------------------------------- 7. duality
head("7. Casimir plates <-> blackbody (same zeta(4) = pi^4/90)")
dd = 1e-6
u_cas = -np.pi**2 * hc / (720 * dd**4)
T_dual = hc / (2 * k_B * dd)
u_bb = a_rad * T_dual**4
print(f"  d = 1 um: Casimir energy density {u_cas:.4e} J/m^3; blackbody at T = hbar c/(2 k_B d) = {T_dual:.1f} K: {u_bb:.4e} J/m^3")
check("u_Casimir / u_blackbody(T = hbar c / 2 k d) = -1/3", u_cas / u_bb, -1 / 3, 1e-12)
print(f"  zeta(4) = {float(mp.zeta(4)):.15f} = pi^4/90 = {np.pi**4/90:.15f}")

# ---------------------------------------------------------------- 8. cosmology
head("8. Cosmology (independent quadrature; same inputs as sa4)")
G = 6.67430e-11
Mpc = 3.0856775814913673e22
H0 = 67.4e3 / Mpc
rho_c = 3 * H0**2 / (8 * np.pi * G)
Tcmb = 2.7255
u_gam = a_rad * Tcmb**4
Om_g = u_gam / (rho_c * c**2)
Om_r = Om_g * (1 + 3.046 * 7 / 8 * (4 / 11) ** (4 / 3))
Om_m = 0.315
Om_L = 1 - Om_m - Om_r
Hof = lambda a: H0 * np.sqrt(Om_r / a**4 + Om_m / a**3 + Om_L)
Gyr = 365.25 * 86400 * 1e9
age = integrate.quad(lambda a: 1 / (a * Hof(a)), 0, 1, epsabs=0, epsrel=1e-12, limit=200)[0] / Gyr
print(f"  rho_crit c^2 x 1 m^3 = {rho_c*c**2:.4e} J;  Omega_r = {Om_r:.4e};  Omega_L = {Om_L:.6f}")
print(f"  today in 1 m^3: radiation {Om_r*rho_c*c**2:.4e} J (photons {u_gam:.4e} J), matter {Om_m*rho_c*c**2:.4e} J, "
      f"Lambda {Om_L*rho_c*c**2:.4e} J")
print(f"  age = {age:.4f} Gyr (Julian years); a_eq(r=m) = {Om_r/Om_m:.4e}; a(m=L) = {(Om_m/Om_L)**(1/3):.5f}")
check("age (sa4: 13.7907 Gyr)", age, 13.7907, 2e-5)
check("total in comoving 1 m^3 today (sa4: 7.669e-10 J)", rho_c * c**2, 7.669e-10, 2e-4)
check("radiation today (sa4: 7.063e-14 J)", Om_r * rho_c * c**2, 7.063e-14, 2e-4)

# ---------------------------------------------------------------- 9. Weyl identity
head("9. Mode-count identity N(x) = (1/4)#{Z^3: |n| <= x} - (3/2) floor(x) - 1/4 (brute force)")
g = np.arange(0, 41)
l, m_, n_ = np.meshgrid(g, g, g, indexing="ij")
nz = (l > 0).astype(int) + (m_ > 0) + (n_ > 0)
pol = np.where(nz == 3, 2, np.where(nz == 2, 1, 0))
r2 = (l**2 + m_**2 + n_**2).ravel()
pol = pol.ravel()
gz = np.arange(-40, 41)
A1, A2, A3 = np.meshgrid(gz, gz, gz, indexing="ij")
rz = (A1**2 + A2**2 + A3**2).ravel()
bad = 0
for x in np.linspace(0.5, 39.5, 400):
    lhs = pol[r2 <= x * x].sum()
    rhs = 0.25 * np.count_nonzero(rz <= x * x) - 1.5 * np.floor(x) - 0.25
    bad += lhs != rhs
print(f"  400 radii in 0.5..39.5: mismatches = {bad}")
CHECKS.append(("Weyl counting identity", bad == 0))

# ---------------------------------------------------------------- 10. thermal circle
head("10. One mode's energy as a sum around the thermal (imaginary-time) circle")
# Matsubara: sum_{n in Z} 1/(w^2 + nu_n^2) = (beta/(2w)) coth(beta w/2), nu_n = 2 pi n / beta (hbar = k_B = 1)
# => <E> = (w/2) coth(w/2T) = (w^2 T) sum_n 1/(w^2 + (2 pi n T)^2): zero-point + Bose, from one circle of circumference 1/T
for wT in (0.1, 1.0, 10.0):
    T_ = 1.0
    w_ = wT * T_
    nmax = 2_000_000
    n = np.arange(1, nmax + 1, dtype=float)
    part = 1 / w_**2 + 2 * np.sum(1 / (w_**2 + (2 * np.pi * n * T_) ** 2))
    part += 2 / (4 * np.pi**2 * T_**2 * nmax)            # tail of the sum, ~ int dn/(2 pi n T)^2
    E_circle = w_**2 * T_ * part
    E_exact = 0.5 * w_ / np.tanh(0.5 * w_ / T_)
    print(f"  hbar w/k_B T = {wT:5.1f}: circle sum {E_circle:.10f}  vs (hbar w/2) coth = {E_exact:.10f}  (Bose part {w_/np.expm1(w_/T_):.6f}, ZPE {w_/2:.6f})")
check("Matsubara circle sum = (hbar w/2) coth(hbar w/2kT) at hbar w = 10 kT", E_circle, E_exact, 1e-9)
print("  -> as T -> 0 the circle's circumference hbar/k_B T grows without bound and only hbar w/2 survives.")

head("SUMMARY")
nbad = sum(not ok for _, ok in CHECKS)
print(f"  {len(CHECKS) - nbad}/{len(CHECKS)} checks passed; runtime {time.time() - t0:.1f} s")
