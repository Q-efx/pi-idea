"""K3.sa1 / H1: does the Maslov pi make the zero-point energy?

EBK quantisation  J(E) = oint p dq = 2 pi hbar (n + mu/4)
  smooth turning point -> phase pi/2 (mu += 1), hard wall -> phase pi (mu += 2).

Units: hbar = m = 1, H = -1/2 d^2/dx^2 + V(x). Energies in units of hbar^2/(m L^2) for
the length unit L of each potential (all potentials below are written in these units).

"Exact" eigenvalues:
  * full-line potentials: Colbert-Miller sinc-DVR (uniform grid, spectral accuracy),
  * hard wall at x = 0: Colbert-Miller sine-DVR on (0, X) (wall built into the basis),
  * convergence check: every spectrum is recomputed on a refined grid (h*0.7, domain +15 %),
  * solver validation against the analytic spectra (HO, Morse, half-HO, box, bouncer=Airy).

Diagnostic: nu_eff(n) = J(E_n^exact)/(2 pi hbar) - n, to compare with mu/4.

Run from project root:  .venv/bin/python experiments/k3/sa1/ebk_spectra.py
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import sys
from pathlib import Path

import numpy as np
from scipy import integrate, linalg, optimize, special

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import INK2, SERIES, save, style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

OUT = []


def log(s=""):
    print(s)
    OUT.append(str(s))


# ----------------------------------------------------------------------------------------
# exact eigenvalues: DVR
# ----------------------------------------------------------------------------------------
def sinc_dvr(V, xmin, xmax, h, nev):
    """Colbert-Miller DVR on the whole line (J. Chem. Phys. 96, 1982 (1992), eq. A7)."""
    x = np.arange(xmin, xmax + 0.5 * h, h)
    d = np.subtract.outer(np.arange(x.size), np.arange(x.size)).astype(float)
    sign = np.where(np.abs(d) % 2 == 0, 1.0, -1.0)
    with np.errstate(divide="ignore"):
        T = np.where(d == 0, np.pi**2 / 3.0, 2.0 / np.where(d == 0, 1.0, d) ** 2)
    H = sign * T / (2.0 * h * h)
    H[np.diag_indices_from(H)] += V(x)
    return linalg.eigh(H, eigvals_only=True, subset_by_index=[0, nev - 1])


def sine_dvr(V, a, b, nint, nev):
    """Colbert-Miller DVR on (a, b) with psi(a) = psi(b) = 0 (eq. A6); exact for the box."""
    L = b - a
    i = np.arange(1, nint)
    x = a + L * i / nint
    I, J = np.meshgrid(i, i, indexing="ij")
    sign = np.where((I - J) % 2 == 0, 1.0, -1.0)
    with np.errstate(divide="ignore"):
        off = 1.0 / np.sin(np.pi * (I - J) / (2 * nint)) ** 2 - 1.0 / np.sin(np.pi * (I + J) / (2 * nint)) ** 2
    diag = (2 * nint**2 + 1) / 3.0 - 1.0 / np.sin(np.pi * i / nint) ** 2
    T = sign * off
    T[np.diag_indices_from(T)] = diag
    H = np.pi**2 / (4.0 * L * L) * T          # hbar^2/(2m) * pi^2/(2 L^2) with hbar = m = 1
    H[np.diag_indices_from(H)] += V(x)
    return linalg.eigh(H, eigvals_only=True, subset_by_index=[0, nev - 1])


# ----------------------------------------------------------------------------------------
# EBK: action integral by quadrature
# ----------------------------------------------------------------------------------------
def turning_point(V, E, x_in, x_out):
    """Root of V(x) = E between x_in (allowed) and x_out (forbidden)."""
    return optimize.brentq(lambda x: V(x) - E, x_in, x_out, xtol=1e-15, rtol=1e-15, maxiter=500)


def action(V, E, left, right, x0):
    """J(E) = oint p dq = 2 int_a^b sqrt(2(E - V)) dx.
    left/right: ('wall', x_wall) or ('smooth', x_far). x0: a point inside the well.
    Smooth ends carry the sqrt endpoint singularity -> quad weight 'alg' with exponent 1/2."""
    a = left[1] if left[0] == "wall" else turning_point(V, E, x0, left[1])
    b = right[1] if right[0] == "wall" else turning_point(V, E, x0, right[1])
    al = 0.5 if left[0] == "smooth" else 0.0
    be = 0.5 if right[0] == "smooth" else 0.0

    def g(x):
        num = 2.0 * (E - V(x))
        den = max(x - a, 0.0) ** al * max(b - x, 0.0) ** be
        return np.sqrt(max(num, 0.0)) / den if den > 0 else 0.0

    val, err = integrate.quad(g, a, b, weight="alg", wvar=(al, be), epsabs=0.0, epsrel=1e-13, limit=500)
    return 2.0 * val


def ebk_energy(Jf, n, mu, Elo, Ehi):
    target = 2.0 * np.pi * (n + mu / 4.0)
    while Jf(Ehi) < target:
        Ehi *= 1.5
    return optimize.brentq(lambda E: Jf(E) - target, Elo, Ehi, xtol=1e-14, rtol=1e-15, maxiter=500)


# ----------------------------------------------------------------------------------------
# the potentials
# ----------------------------------------------------------------------------------------
D_M, A_M = 50.0, 1.0                     # Morse: lambda = sqrt(2 D)/a = 10 -> 10 bound states
LAM_M = np.sqrt(2.0 * D_M) / A_M
import mpmath as mp  # noqa: E402

mp.mp.dps = 25
AIRY = np.array([float(-mp.airyaizero(k)) for k in range(1, 202)])   # |a_n|, n = 1..201 (mpmath, 25 digits)
AIRY_SCIPY = -special.ai_zeros(201)[0]                                 # check only
NTAB = 16

POT = {}


def add(key, **kw):
    POT[key] = kw


add("HO", label="harmonic  x²/2", mu=2, group="smooth+smooth",
    V=lambda x: 0.5 * x * x, ends=(("smooth", -50.0), ("smooth", 50.0)), x0=0.0,
    Jexact=lambda E: 2 * np.pi * E, Eexact=lambda n: n + 0.5,
    solver=("sinc", -12.0, 12.0, 0.1), nmax=NTAB - 1)
add("quartic", label="quartic  x⁴", mu=2, group="smooth+smooth",
    V=lambda x: x**4, ends=(("smooth", -50.0), ("smooth", 50.0)), x0=0.0,
    Jexact=lambda E: 4 * np.sqrt(2) * E**0.75 * special.beta(0.25, 1.5) / 4,
    Eexact=None, solver=("sinc", -6.5, 6.5, 0.03), nmax=80)
add("Morse", label=f"Morse  D(1−e^(−ax))², D={D_M:g}, a={A_M:g}", mu=2, group="smooth+smooth",
    V=lambda x: D_M * (1 - np.exp(-A_M * x)) ** 2, ends=(("smooth", -20.0), ("smooth", 400.0)), x0=0.0,
    Jexact=lambda E: 2 * np.pi * np.sqrt(2) * (np.sqrt(D_M) - np.sqrt(D_M - E)) / A_M,
    Eexact=lambda n: D_M - 0.5 * A_M**2 * (LAM_M - n - 0.5) ** 2,
    solver=("sinc", -2.5, 60.0, 0.04), nmax=9)
add("halfHO", label="half-oscillator  wall + x²/2", mu=3, group="wall+smooth",
    V=lambda x: 0.5 * x * x, ends=(("wall", 0.0), ("smooth", 50.0)), x0=1e-6,
    Jexact=lambda E: np.pi * E, Eexact=lambda n: 2 * n + 1.5,
    solver=("sine", 0.0, 12.0, 0.08), nmax=NTAB - 1)
add("bouncer", label="bouncer  wall + x", mu=3, group="wall+smooth",
    V=lambda x: x, ends=(("wall", 0.0), ("smooth", 1e4)), x0=1e-6,
    Jexact=lambda E: 4 * np.sqrt(2) / 3 * E**1.5, Eexact=lambda n: AIRY[n] / 2 ** (1 / 3),
    solver=("sine", 0.0, 30.0, 0.05), nmax=200)
add("box", label="box  [−1, 1]", mu=4, group="wall+wall",
    V=lambda x: 0.0 * x, ends=(("wall", -1.0), ("wall", 1.0)), x0=0.0,
    Jexact=lambda E: 4 * np.sqrt(2 * E), Eexact=lambda n: np.pi**2 * (n + 1) ** 2 / 8,
    solver=("sine", -1.0, 1.0, 0.01), nmax=NTAB - 1)


def dvr_levels(P, refine=False):
    kind, a, b, h = P["solver"]
    nev = min(P["nmax"] + 1, NTAB) if P["Eexact"] is not None else P["nmax"] + 1
    if refine:
        h *= 0.7
        if kind == "sinc":
            a, b = (a * 1.15, b * 1.15) if a < 0 else (a, b * 1.15)
        elif P is not POT["box"]:
            b *= 1.15
    if kind == "sinc":
        return sinc_dvr(P["V"], a, b, h, nev)
    return sine_dvr(P["V"], a, b, int(round((b - a) / h)), nev)


# ----------------------------------------------------------------------------------------
log("K3.sa1 / H1  EBK (Maslov) offsets vs exact eigenvalues.  Units: hbar = m = 1, H = -1/2 d2/dx2 + V")
log("nu_eff(n) = J(E_exact)/(2 pi) - n  should equal mu/4  (1/2: two smooth turning points,"
    " 3/4: wall + smooth, 1: two walls)")
log()

# ---- 1. exact eigenvalues + convergence ----
log("1. Exact eigenvalues: DVR, convergence (base vs refined grid) and validation vs analytic spectra")
log(f"{'potential':10s} {'grid':>28s} {'n used':>7s} {'max|dE/E| base-refined':>24s} {'max|dE/E| vs analytic':>22s}")
EX = {}
for key, P in POT.items():
    E1 = dvr_levels(P)
    E2 = dvr_levels(P, refine=True)
    nchk = len(E1)
    conv = np.max(np.abs(E1 - E2) / np.abs(E2))
    kind, a, b, h = P["solver"]
    if P["Eexact"] is not None:
        Ean = np.array([P["Eexact"](n) for n in range(nchk)])
        val = np.max(np.abs(E2 - Ean) / Ean)
        Eref = np.array([P["Eexact"](n) for n in range(P["nmax"] + 1)])
        src = "analytic"
    else:
        val = np.nan
        Eref = E2
        src = "DVR refined"
    EX[key] = dict(E=Eref, conv=conv, val=val, src=src)
    log(f"{key:10s} {kind + f'-DVR [{a:g},{b:g}] h={h:g}':>28s} {nchk:7d} {conv:24.1e} {val:22.1e}")
log("  -> HO/Morse/half-HO/box/bouncer: the DVR reproduces the analytic spectra, so the method is validated;")
log("     the quartic is trusted to the base-vs-refined difference (see digits below).")
for key in EX:
    d = EX[key]["conv"] if EX[key]["src"] == "DVR refined" else EX[key]["val"]
    log(f"     {key:8s}: E used = {EX[key]['src']:11s}; DVR agrees to {max(d, 1e-16):.1e} rel. "
        f"-> ~{int(-np.log10(max(d, 1e-16)))} digits")
log()

# bouncer: exact = Airy zeros (mpmath); cross-check with scipy.special.ai_zeros
dz = np.abs(AIRY_SCIPY - AIRY) / AIRY
log(f"   bouncer exact E_n = |a_(n+1)|/2^(1/3) from mpmath.airyaizero; scipy.special.ai_zeros agrees to max rel {dz.max():.1e}"
    f" (n=0..200)")
log("   note: the sine-DVR converges only algebraically for the bouncer (V=|x| kink in the odd extension at the wall),")
log("   hence its 1e-8 agreement; the Airy zeros are used as the exact values.")
log()

# ---- 2. quadrature accuracy of J(E) ----
log("2. Action J(E) by quadrature vs closed form (sanity check of the quadrature)")
for key, P in POT.items():
    errs = []
    for E in EX[key]["E"][: min(16, len(EX[key]['E']))]:
        Jq = action(P["V"], E, P["ends"][0], P["ends"][1], P["x0"])
        errs.append(abs(Jq / P["Jexact"](E) - 1))
    log(f"   {key:8s}: max |J_quad/J_closed - 1| over n<=15 = {max(errs):.1e}")
log()

# ---- 3. EBK vs exact table ----
log("3. EBK energies E_EBK (solve J = 2 pi (n + mu/4)) vs exact; relative error (E_EBK - E)/E")
RES = {}
for key, P in POT.items():
    Jf = lambda E, P=P: action(P["V"], E, P["ends"][0], P["ends"][1], P["x0"])  # noqa: E731
    Eex = EX[key]["E"]
    nn = np.arange(len(Eex))
    Ehi0 = D_M * (1 - 1e-6) if key == "Morse" else 2.0
    Eebk = []
    for n in nn:
        if key == "Morse":
            Eebk.append(optimize.brentq(lambda E: Jf(E) - 2 * np.pi * (n + 0.5), 1e-3, Ehi0, xtol=1e-14))
        else:
            Eebk.append(ebk_energy(Jf, n, P["mu"], 1e-3, Ehi0))
    Eebk = np.array(Eebk)
    nu = np.array([Jf(E) / (2 * np.pi) for E in Eex]) - nn
    RES[key] = dict(n=nn, Eex=Eex, Eebk=Eebk, rel=(Eebk - Eex) / Eex, nu=nu)

log(f"{'n':>3s} " + " ".join(f"{k:>22s}" for k in POT))
log(f"{'':>3s} " + " ".join(f"{'E_exact   relerr':>22s}" for k in POT))
for n in range(NTAB):
    row = f"{n:3d} "
    for key in POT:
        R = RES[key]
        if n < len(R["n"]):
            row += f" {R['Eex'][n]:11.6f} {R['rel'][n]:+10.2e}"
        else:
            row += f" {'-':>22s}"
    log(row)
log()

# ---- 4. nu_eff table ----
log("4. Effective offset nu_eff(n) = J(E_exact)/(2 pi) - n   [mu/4 = 0.5, 0.5, 0.5, 0.75, 0.75, 1]")
log(f"{'n':>3s} " + " ".join(f"{k:>14s}" for k in POT))
for n in range(NTAB):
    row = f"{n:3d} "
    for key in POT:
        R = RES[key]
        row += f" {R['nu'][n]:14.10f}" if n < len(R["n"]) else f" {'-':>14s}"
    log(row)
log()
log("   precision of nu_eff: delta nu = delta E / (level spacing); with the DVR/analytic accuracy above this is")
for key in POT:
    R = RES[key]
    sp = np.diff(R["Eex"])[: NTAB - 1].min()
    dE = (EX[key]["conv"] if EX[key]["src"] == "DVR refined" else 1e-15) * R["Eex"][: NTAB].max()
    log(f"     {key:8s}: |delta nu| <~ {max(dE / sp, 1e-15):.0e}")
log()
log("   exactness check: max_n |nu_eff - mu/4| over the computed n")
for key, P in POT.items():
    dev = np.abs(RES[key]["nu"] - P["mu"] / 4)
    log(f"     {key:8s} (mu/4 = {P['mu'] / 4:4.2f}): max |dev| = {dev.max():.1e}  (n = 0..{len(dev) - 1})")
log()

# ---- 5. convergence of the non-exact ones: power law in n ----
log("5. How fast nu_eff -> mu/4 for the non-exact cases (quartic, bouncer)")
log("   prediction (scratchpad, before running): quartic  nu-1/2 ~ (1/12pi)/(n+1/2) = 0.02653/(n+1/2);"
    "  bouncer nu-3/4 ~ 5/(72 pi^2)/(n+3/4) = 0.007036/(n+3/4)")
FITS = {}
for key, c_pred in (("quartic", 1 / (12 * np.pi)), ("bouncer", 5 / (72 * np.pi**2))):
    R = RES[key]
    m4 = POT[key]["mu"] / 4
    s = R["n"] + m4
    y = R["nu"] - m4
    sel = R["n"] >= 10
    p, lc = np.polyfit(np.log(s[sel]), np.log(y[sel]), 1)
    # two-term fit with fixed exponent 1:  y = c/s + d/s^3
    A = np.vstack([1 / s[sel], 1 / s[sel] ** 3]).T
    (c2, d2), *_ = np.linalg.lstsq(A, y[sel], rcond=None)
    FITS[key] = dict(p=-p, c=np.exp(lc), c2=c2, d2=d2, cpred=c_pred)
    log(f"   {key:8s}: free power-law fit n=10..{R['n'][-1]}:  nu - mu/4 = {np.exp(lc):.5f} (n+mu/4)^-{-p:.4f}")
    log(f"   {'':8s}  fixed-exponent fit c/(n+mu/4) + d/(n+mu/4)^3: c = {c2:.6f} (predicted {c_pred:.6f},"
        f" ratio {c2 / c_pred:.4f}), d = {d2:+.2e}")
log()
log("   EBK error highlights:")
for key in ("quartic", "bouncer"):
    R = RES[key]
    log(f"     {key:8s}: rel. error n=0: {R['rel'][0]:+.4e}, n=1: {R['rel'][1]:+.4e}, n=2: {R['rel'][2]:+.4e},"
        f" n=5: {R['rel'][5]:+.2e}, n=15: {R['rel'][15]:+.2e}")
log(f"     quartic E_0 exact = {RES['quartic']['Eex'][0]:.12f}, EBK = {RES['quartic']['Eebk'][0]:.12f};"
    f"  scaled to H = p^2 + x^4 (x 2^(2/3)): {RES['quartic']['Eex'][0] * 2 ** (2 / 3):.12f}")
log(f"     bouncer E_0 exact = |a_1|/2^(1/3) = {RES['bouncer']['Eex'][0]:.12f}, EBK = {RES['bouncer']['Eebk'][0]:.12f}")
log()

# ----------------------------------------------------------------------------------------
# Figure 1
# ----------------------------------------------------------------------------------------
style()
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.5, 4.4), gridspec_kw=dict(width_ratios=[1.15, 1]))
specs = [("HO", SERIES[0], "o", "-"), ("Morse", SERIES[6], "s", "--"), ("quartic", SERIES[2], "D", "-"),
         ("halfHO", SERIES[1], "o", "-"), ("bouncer", SERIES[3], "^", "-"), ("box", SERIES[7], "s", "-")]
for lev, txt in ((0.5, "½  two smooth turning points (π/2 + π/2 = π)"),
                 (0.75, "¾  wall + smooth (π + π/2)"), (1.0, "1  two walls (π + π = 2π)")):
    ax.axhline(lev, color=INK2, lw=0.8, ls=":", zorder=0)
    ax.text(15.3, lev + 0.008, txt, color=INK2, fontsize=7.5, ha="right", va="bottom")
for key, col, mk, ls in specs:
    R = RES[key]
    sel = R["n"] < NTAB
    ax.plot(R["n"][sel], R["nu"][sel], ls=ls, marker=mk, ms=4.5, color=col, mfc="white" if key == "Morse" else col,
            label=POT[key]["label"], lw=1.2)
ax.set_xlabel("quantum number n")
ax.set_ylabel("effective offset  ν_eff = J(E_exact)/2πħ − n")
ax.set_title("EBK offsets sort by turning-point type")
ax.set_xlim(-0.5, 15.5)
ax.set_ylim(0.42, 1.08)
ax.legend(loc="center", bbox_to_anchor=(0.62, 0.64), fontsize=7.2)

floor = 1e-16
for key, col, mk, ls in specs:
    R = RES[key]
    m4 = POT[key]["mu"] / 4
    y = np.maximum(np.abs(R["nu"] - m4), floor)
    bx.loglog(R["n"] + m4, y, ls="none", marker=mk, ms=3.2, color=col, mfc="white" if key == "Morse" else col,
              label=POT[key]["label"].split("  ")[0])
ss = np.logspace(np.log10(0.5), np.log10(220), 50)
bx.loglog(ss, FITS["quartic"]["cpred"] / ss, color=SERIES[2], lw=1, ls="--", label="predicted (1/12π)/(n+½)")
bx.loglog(ss, FITS["bouncer"]["cpred"] / ss, color=SERIES[3], lw=1, ls="--", label="predicted (5/72π²)/(n+¾)")
bx.set_xlabel("n + μ/4")
bx.set_ylabel("|ν_eff − μ/4|")
bx.set_title("Deviation from μ/4: exact cases sit at round-off")
bx.set_ylim(3e-17, 0.3)
bx.text(0.45, 2.2e-16, "double-precision round-off (exact zeros drawn at 1e-16)", fontsize=7, color=INK2)
bx.legend(fontsize=7, loc="center right", ncol=1)
fig.tight_layout()
(Path(__file__).resolve().parents[2].parent / "figures" / "k3" / "sa1").mkdir(parents=True, exist_ok=True)
save(fig, "k3/sa1/fig1_ebk_offsets.png")

Path(__file__).with_name(Path(__file__).stem + "_out.txt").write_text("\n".join(OUT) + "\n")
