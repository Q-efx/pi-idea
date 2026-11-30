"""K3.sa1 / H5: the vacuum of one mode = one Maslov pi; Casimir sign flip from one extra pi per round trip.

Part 1 (per mode): each cavity mode is a harmonic oscillator. EBK with two smooth turning points
  (Maslov phase pi/2 each, mu = 2) is exact:  J(E_n) = oint p dq = 2 pi hbar (n + 1/2),
  so E_0 = hbar omega * mu/4 = hbar omega/2 and the ground-state phase-space area is pi*hbar.
  Checked here with a sinc-DVR for omega = 2.7 (units hbar = m = 1).

Part 2 (differences): massless scalar field, hbar = c = 1.  Zero-point sum (1/2) sum omega with a cutoff.
  1D plates distance a:   DD k = n pi/a (n>=1), NN k = n pi/a (n>=0), DN k = (n+1/2) pi/a
  1D ring of length L:    periodic k = 2 pi n/L, antiperiodic k = 2 pi (n+1/2)/L  (n in Z)
  3D plates (per unit area):  (1/2) sum_n int d^2k/(2pi)^2 omega e^{-eps omega},  omega^2 = k^2 + k_n^2
  The cutoff-dependent part is identified by fitting a Laurent polynomial in eps to the
  regularised sums (computed at 60 digits); the eps^0 coefficient is the finite (physical) part.
  General round-trip phase: k_n = (n + theta) pi/a -> finite part -(pi/4a) B_2(theta) (1D),
  +(pi^2/48 a^3) B_4(theta) (3D).

K2 owns the full cube vacuum sum: here only per-mode statements and differences.

Run from project root:  .venv/bin/python experiments/k3/sa1/casimir_phase.py
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy import linalg

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import INK2, SERIES, save, style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

mp.mp.dps = 60
OUT = []


def log(s=""):
    print(s)
    OUT.append(str(s))


# ----------------------------------------------------------------------------------------
# Part 1: one mode
# ----------------------------------------------------------------------------------------
log("H5 part 1: one cavity mode = one harmonic oscillator  (units hbar = m = 1 for the numerics)")
log("  statement: E_0 = hbar*omega * mu/4 with mu = 2 (two smooth turning points, phase pi/2 each);")
log("             equivalently E_0 = hbar*omega * (total Maslov phase per cycle = pi) / (2 pi) = hbar*omega/2,")
log("             and the ground-state orbit encloses J(E_0) = oint p dq = 2 pi E_0/omega = pi*hbar.")
log("  dimensions: [hbar*omega] = J s * 1/s = J;  [oint p dq] = kg m/s * m = J s = [hbar];  pi, mu/4 pure numbers.")
omega = 2.7
h, X = 0.06, 9.0
x = np.arange(-X, X + 0.5 * h, h)
d = np.subtract.outer(np.arange(x.size), np.arange(x.size)).astype(float)
T = np.where(d == 0, np.pi**2 / 3, 2.0 / np.where(d == 0, 1.0, d) ** 2) * np.where(np.abs(d) % 2 == 0, 1.0, -1.0)
H = T / (2 * h * h)
H[np.diag_indices_from(H)] += 0.5 * omega**2 * x**2
E = linalg.eigh(H, eigvals_only=True, subset_by_index=[0, 15])
J = 2 * np.pi * E / omega                      # closed form of oint p dq for x^2 omega^2/2
nu = J / (2 * np.pi) - np.arange(16)
log(f"  sinc-DVR, omega = {omega}: max_n<=15 |E_n/(hbar omega) - (n+1/2)| = {np.max(np.abs(E / omega - np.arange(16) - 0.5)):.1e};"
    f"  max |nu_eff - 1/2| = {np.max(np.abs(nu - 0.5)):.1e}")
log(f"  ground state: E_0/(hbar omega) = {E[0] / omega:.13f},  J(E_0)/(pi hbar) = {J[0] / np.pi:.13f}")
log("  (the potential-independent check for HO, Morse, half-HO, box is in ebk_spectra_out.txt)")
log()


# ----------------------------------------------------------------------------------------
# Part 2: Casimir sums
# ----------------------------------------------------------------------------------------
def laurent_fit(f, eps_list, pmin, nterms):
    """Exact solve of f(eps) = sum_{j=0}^{nterms-1} c_j eps^(pmin+j) through nterms points (60 digits)."""
    A = mp.matrix(nterms, nterms)
    b = mp.matrix(nterms, 1)
    for i, e in enumerate(eps_list[:nterms]):
        for j in range(nterms):
            A[i, j] = e ** (pmin + j)
        b[i] = f(e)
    c = mp.lu_solve(A, b)
    return {pmin + j: c[j] for j in range(nterms)}


def sum_1d_plates(eps, a, theta, cutoff="exp", direct=False):
    """(1/2) sum_{n>=0} omega_n f(eps omega_n), omega_n = (n+theta) pi/a (theta=1: DD, 0: NN, 1/2: DN)."""
    u = mp.pi / a
    if cutoff == "exp" and not direct:
        x = eps * u
        q = mp.exp(-x)
        # sum_{n>=0} (n+theta) q^(n+theta) = q^theta [theta/(1-q) + q/(1-q)^2]
        return 0.5 * u * q**theta * (theta / (1 - q) + q / (1 - q) ** 2)
    s = mp.mpf(0)
    n = 0
    while True:
        w = (n + theta) * u
        t = w * (mp.exp(-eps * w) if cutoff == "exp" else mp.exp(-(eps * w) ** 2))
        s += t
        if n > 5 and t < mp.mpf(10) ** (-mp.mp.dps - 5):
            break
        n += 1
    return 0.5 * s


def sum_ring(eps, L, theta):
    """(1/2) sum_{n in Z} |k_n| e^{-eps|k_n|}, k_n = 2 pi (n + theta)/L, 0 <= theta < 1 (twisted ring)."""
    u = 2 * mp.pi / L
    x = eps * u
    q = mp.exp(-x)

    def half(t):  # sum_{n>=0} (n+t) q^(n+t)
        return q**t * (t / (1 - q) + q / (1 - q) ** 2)

    # positive branch n + theta (n >= 0) and negative branch |n + theta| = m - theta (m >= 1) = (m' + 1 - theta), m' >= 0
    return 0.5 * u * (half(theta) + half(1 - theta))


def sum_3d_plates(eps, a, theta):
    """Per unit area: (1/2) sum_{n>=0} (1/2pi) e^{-eps k_n} (k_n^2/eps + 2 k_n/eps^2 + 2/eps^3), k_n = (n+theta) pi/a."""
    u = mp.pi / a
    q = mp.exp(-eps * u)
    A0 = 1 / (1 - q)
    A1 = q / (1 - q) ** 2
    A2 = q * (1 + q) / (1 - q) ** 3
    S0 = q**theta * A0                                   # sum (n+theta)^0 q^(n+theta)
    S1 = q**theta * (A1 + theta * A0)
    S2 = q**theta * (A2 + 2 * theta * A1 + theta**2 * A0)
    return (1 / (4 * mp.pi)) * (u**2 * S2 / eps + 2 * u * S1 / eps**2 + 2 * S0 / eps**3)


def sum_3d_plates_direct(eps, a, theta):
    u = mp.pi / a
    s = mp.mpf(0)
    n = 0
    while True:
        k = (n + theta) * u
        t = mp.exp(-eps * k) * (k**2 / eps + 2 * k / eps**2 + 2 / eps**3)
        s += t
        if n > 5 and t < mp.mpf(10) ** (-mp.mp.dps + 5):
            break
        n += 1
    return s / (4 * mp.pi)


a = mp.mpf(1)
L = mp.mpf(1)
EPS1 = [mp.mpf(0.02) + mp.mpf(0.01) * i for i in range(20)]       # eps/a in [0.02, 0.21]
log("H5 part 2: Casimir energies, hbar = c = 1, scalar field; a = L = 1 (finite parts scale as 1/a, 1/L, 1/a^3)")
log("  closed-form sums checked against direct term-by-term summation (exp cutoff):")
for nm, th in (("DD", 1), ("NN", 0), ("DN", mp.mpf(0.5))):
    e = mp.mpf("0.037")
    log(f"     1D {nm}: |closed - direct| at eps=0.037: {mp.nstr(abs(sum_1d_plates(e, a, th) - sum_1d_plates(e, a, th, direct=True)), 3)}")
for nm, th in (("DD", 1), ("DN", mp.mpf(0.5))):
    e = mp.mpf("0.05")
    log(f"     3D {nm}: |closed - direct| / value at eps=0.05: "
        f"{mp.nstr(abs(sum_3d_plates(e, a, th) / sum_3d_plates_direct(e, a, th) - 1), 3)}")
log()

log("  1D, exponential cutoff e^{-eps omega}: Laurent fit E(eps) = c_-2/eps^2 + c_-1/eps + c_0 + c_1 eps + ...")
log(f"  {'config':22s} {'c_-2':>16s} {'c_-1':>10s} {'c_0 (finite)':>20s} {'predicted':>20s} {'diff':>9s}")
PRED1 = {"plates DD": -mp.pi / (24 * a), "plates NN": -mp.pi / (24 * a), "plates DN": mp.pi / (48 * a),
         "ring periodic": -mp.pi / (6 * L), "ring antiperiodic": mp.pi / (12 * L)}
FUNCS1 = {"plates DD": lambda e: sum_1d_plates(e, a, 1), "plates NN": lambda e: sum_1d_plates(e, a, 0),
          "plates DN": lambda e: sum_1d_plates(e, a, mp.mpf(0.5)),
          "ring periodic": lambda e: sum_ring(e, L, 0), "ring antiperiodic": lambda e: sum_ring(e, L, mp.mpf(0.5))}
FIN1 = {}
for nm, f in FUNCS1.items():
    c = laurent_fit(f, EPS1, -2, 20)
    FIN1[nm] = c[0]
    log(f"  {nm:22s} {mp.nstr(c[-2], 12):>16s} {mp.nstr(c[-1], 2):>10s} {mp.nstr(c[0], 15):>20s}"
        f" {mp.nstr(PRED1[nm], 15):>20s} {mp.nstr(c[0] - PRED1[nm], 2):>9s}")
log(f"  a/(2 pi) = {mp.nstr(a / (2 * mp.pi), 12)}: the divergent coefficient is the same within each pair (bulk energy"
    " density 1/(2 pi eps^2) times the length); c_-1 = 0.")
log(f"  ratios:  DN/DD = {mp.nstr(FIN1['plates DN'] / FIN1['plates DD'], 15)},  "
    f"antiperiodic/periodic = {mp.nstr(FIN1['ring antiperiodic'] / FIN1['ring periodic'], 15)}")
diffs = [sum_1d_plates(e, a, mp.mpf(0.5)) - sum_1d_plates(e, a, 1) for e in (mp.mpf("0.1"), mp.mpf("0.01"), mp.mpf("0.001"))]
log(f"  no subtraction needed for differences: E_DN(eps) - E_DD(eps) at eps = 0.1, 0.01, 0.001 = "
    f"{', '.join(mp.nstr(v, 12) for v in diffs)}  -> pi/(16a) = {mp.nstr(mp.pi / 16, 12)}")
log()

log("  1D, Gaussian cutoff e^{-(eps omega)^2}: divergent part changes, finite part does not")
EPSG = [mp.mpf(0.02) + mp.mpf(0.005) * i for i in range(16)]   # Gaussian: asymptotic series, keep eps small
for nm, th, pr in (("plates DD", 1, -mp.pi / 24), ("plates DN", mp.mpf(0.5), mp.pi / 48)):
    c = laurent_fit(lambda e, th=th: sum_1d_plates(e, a, th, cutoff="gauss"), EPSG, -2, 16)
    log(f"  {nm:22s} c_-2 = {mp.nstr(c[-2], 12)} (a/(4 pi) = {mp.nstr(a / (4 * mp.pi), 12)}),"
        f" c_0 = {mp.nstr(c[0], 12)} (predicted {mp.nstr(pr, 12)})")
log()

log("  3D parallel plates, per unit area, exponential cutoff in omega:")
log(f"  {'config':10s} {'c_-4':>14s} {'c_-3':>14s} {'c_-2':>9s} {'c_-1':>9s} {'c_0 (finite)':>20s} {'predicted':>20s}")
EPS3 = [mp.mpf(0.02) + mp.mpf(0.01) * i for i in range(24)]
PRED3 = {"DD": -mp.pi**2 / (1440 * a**3), "NN": -mp.pi**2 / (1440 * a**3), "DN": 7 * mp.pi**2 / (11520 * a**3)}
FIN3 = {}
for nm, th in (("DD", 1), ("NN", 0), ("DN", mp.mpf(0.5))):
    c = laurent_fit(lambda e, th=th: sum_3d_plates(e, a, th), EPS3, -4, 24)
    FIN3[nm] = c[0]
    log(f"  {nm:10s} {mp.nstr(c[-4], 10):>14s} {mp.nstr(c[-3], 10):>14s} {mp.nstr(c[-2], 2):>9s} {mp.nstr(c[-1], 2):>9s}"
        f" {mp.nstr(c[0], 14):>20s} {mp.nstr(PRED3[nm], 14):>20s}")
log(f"  bulk 3a/(2 pi^2) = {mp.nstr(3 * a / (2 * mp.pi**2), 10)} (identical for all: a-dependent divergence);"
    f" surface 1/(4 pi) = {mp.nstr(1 / (4 * mp.pi), 10)}:")
log("  the eps^-3 term is -1/(4pi) (DD), +1/(4pi) (NN), 0 (DN): a-INdependent, so it differs between the configurations")
log("  but cancels in the force -dE/da; only the a-dependent divergence must be (and is) identical.")
log(f"  ratio DN/DD = {mp.nstr(FIN3['DN'] / FIN3['DD'], 15)}   (-7/8 = {mp.nstr(mp.mpf(-7) / 8, 15)})")
log()

log("  Hurwitz zeta check: zeta(s, 1/2) = (2^s - 1) zeta(s)")
for s in (mp.mpf(-1), mp.mpf(-3), mp.mpf("0.37"), mp.mpf("2.5")):
    lhs = mp.zeta(s, mp.mpf(0.5))
    rhs = (2**s - 1) * mp.zeta(s)
    log(f"     s = {mp.nstr(s, 3):>5s}: zeta(s,1/2) = {mp.nstr(lhs, 15):>20s},  (2^s-1) zeta(s) = {mp.nstr(rhs, 15):>20s}")
log(f"  zeta-regularised: 1D E = (pi/2a) zeta(-1, theta): DD (theta=1) {mp.nstr(mp.pi / 2 * mp.zeta(-1, 1), 12)},"
    f" DN (theta=1/2) {mp.nstr(mp.pi / 2 * mp.zeta(-1, 0.5), 12)}")
log(f"                    3D e = -(pi^2/12a^3) zeta(-3, theta): DD {mp.nstr(-mp.pi**2 / 12 * mp.zeta(-3, 1), 12)},"
    f" DN {mp.nstr(-mp.pi**2 / 12 * mp.zeta(-3, 0.5), 12)};  ratio zeta(-3,1/2)/zeta(-3) = "
    f"{mp.nstr(mp.zeta(-3, 0.5) / mp.zeta(-3), 12)}")
log("  EM (perfect plates): PEC-PEC = Dirichlet + Neumann scalar = 2 x (-pi^2/1440a^3) = -pi^2/(720 a^3) (Casimir 1948);")
log("  PEC facing an infinitely permeable plate: both polarisations get k_n = (n+1/2) pi/a -> 2 x (+7 pi^2/11520 a^3)"
    " = +(7/8) pi^2/(720 a^3), repulsive.")
log("  Literature: E = +(7/8) pi^2/(720 a^3) is called 'Boyer's repulsive result' in Milton et al., Int. J. Mod. Phys. A 27,")
log("  1260014 (2012), arXiv:1111.5367, citing T. H. Boyer, Phys. Rev. A 9, 2078 (1974) (primary paper not read).")
log()

# ----------------------------------------------------------------------------------------
# Part 3: general round-trip phase
# ----------------------------------------------------------------------------------------
log("  General phase per round trip phi (sum of the two reflection phases, mod 2 pi): k_n = (n + theta) pi/a, theta = phi/2pi")
log("  (Dirichlet wall: reflection phase pi; Neumann wall: 0.  DD: phi = 2pi = 0, NN: 0, DN: pi.)")
log("  predicted finite parts: 1D -(pi/4a) B2(theta)  -> normalised E/|E_DD| = -6 B2(theta);"
    "  3D (pi^2/48a^3) B4(theta) -> e/|e_DD| = 30 B4(theta)")
log(f"  {'phi/pi':>7s} {'1D fit/|DD|':>14s} {'-6 B2':>10s} {'ring fit/|P|':>13s} {'3D fit/|DD|':>14s} {'30 B4':>10s}")
TH = [mp.mpf(i) / 12 for i in range(0, 13)]
SCAN = []
for th in TH:
    t1 = th if th > 0 else mp.mpf(1)      # theta = 0 and 1 describe the same spectrum up to the omega = 0 mode
    c1 = laurent_fit(lambda e: sum_1d_plates(e, a, t1), EPS1, -2, 20)[0] / (mp.pi / 24)
    cr = laurent_fit(lambda e: sum_ring(e, L, th % 1), EPS1, -2, 20)[0] / (mp.pi / 6)
    c3 = laurent_fit(lambda e: sum_3d_plates(e, a, th), EPS3, -4, 24)[0] / (mp.pi**2 / 1440)
    b2 = -6 * mp.bernpoly(2, th)
    b4 = 30 * mp.bernpoly(4, th)
    SCAN.append((float(2 * th), float(c1), float(cr), float(c3)))
    log(f"  {mp.nstr(2 * th, 4):>7s} {mp.nstr(c1, 10):>14s} {mp.nstr(b2, 6):>10s} {mp.nstr(cr, 10):>13s}"
        f" {mp.nstr(c3, 10):>14s} {mp.nstr(b4, 6):>10s}")
z2 = 0.5 - 0.5 / np.sqrt(3)
z4 = float(mp.findroot(lambda t: mp.bernpoly(4, t), 0.24))
log(f"  sign change of the 1D energy at theta = 1/2 - 1/(2 sqrt 3) = {z2:.6f} (phi = {2 * z2:.4f} pi);"
    f" 3D at theta = {z4:.6f} (phi = {2 * z4:.4f} pi)")
log()
log("  one-line remark for K2: the divergent bulk part (3D scalar: 3/(2 pi^2 eps^4) per volume, x2 for EM) is the same")
log("  in every configuration with the same volume; it is K2's 'full cube vacuum' and is not computed further here.")

# ----------------------------------------------------------------------------------------
# Figure 3
# ----------------------------------------------------------------------------------------
style()
fig, ax = plt.subplots(figsize=(7.2, 4.3))
tt = np.linspace(0, 1, 401)
ax.plot(2 * tt, -6 * (tt**2 - tt + 1 / 6), color=SERIES[0], lw=1.8, label="1D plates & ring:  −6·B₂(φ/2π)")
ax.plot(2 * tt, 30 * (tt**4 - 2 * tt**3 + tt**2 - 1 / 30), color=SERIES[1], lw=1.8,
        label="3D plates (per area):  30·B₄(φ/2π)")
S = np.array(SCAN)
ax.plot(S[:, 0], S[:, 1], "o", ms=5, color=SERIES[0], mfc="white", label="cutoff sum, 1D plates")
ax.plot(S[:, 0], S[:, 2], "x", ms=6, color=SERIES[0], label="cutoff sum, twisted ring")
ax.plot(S[:, 0], S[:, 3], "s", ms=4.5, color=SERIES[1], mfc="white", label="cutoff sum, 3D plates")
ax.axhline(0, color=INK2, lw=0.8)
ax.annotate("DD / NN (or periodic ring):\nattractive, −π/24a, −π²/1440a³", xy=(0.0, -1.0), xytext=(0.55, -0.62),
            fontsize=7.5, color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
ax.annotate("DN (one extra π per round trip):\n+½ (1D, ring)  and  +7/8 (3D): repulsive", xy=(1.0, 0.875),
            xytext=(0.03, 0.72), fontsize=7.5, color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
ax.set_xlabel("total reflection phase per round trip  φ / π")
ax.set_ylabel("finite Casimir energy / |value for DD|")
ax.set_title("One extra π per round trip flips the Casimir sign")
ax.set_xlim(-0.05, 2.05)
ax.set_ylim(-1.15, 1.05)
ax.legend(fontsize=7, loc="lower center", ncol=2)
fig.tight_layout()
(Path(__file__).resolve().parents[2].parent / "figures" / "k3" / "sa1").mkdir(parents=True, exist_ok=True)
save(fig, "k3/sa1/fig3_casimir_phase.png")

Path(__file__).with_name(Path(__file__).stem + "_out.txt").write_text("\n".join(OUT) + "\n")
