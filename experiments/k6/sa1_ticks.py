"""K6.sa1 / T1: the tick dictionary and the observability of ticks.

Run from the project root:
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k6/sa1_ticks.py

Part 1  Tick table.  Every row: energy E (J, eV), ticks per second f = E/h, tick length h/E,
        mass equivalent E/c^2, and whether the tick is observable (a lone pointer = global phase,
        or an energy *difference* = a transition / beat frequency).
        Dimensions are checked twice, independently:
          (i)  explicit SI exponent bookkeeping (class Q, exponents of kg, m, s);
          (ii) sympy.physics.units, converting each formula to base units and reading the powers.
        Output: experiments/k6/sa1_tick_table.csv, figures/k6/sa1_tick_ladder.png
Part 2  Observability.
        (a) H -> H + C*1 changes no probability and no expectation value (float64 and 50-digit mpmath).
            A lone energy eigenstate: every probability is constant in time.
        (b) Ramsey interferometer, integrated in the LAB frame (both levels' absolute phases tick at
            omega_g, omega_e; the laser ticks at omega_L).  The fringe depends only on the detuning
            delta = omega_L - (omega_e - omega_g); shifting both levels by C leaves it unchanged.
        (c) Two-arm interferometer with internal energy m c^2: P = cos^2(m c^2 dtau / 2 hbar), only the
            proper-time DIFFERENCE dtau enters.  For a Cs atom the arm-difference frequency of a
            recoiling atom equals f_C (lambda_C/lambda)^2 / 2 = h/(2 m lambda^2): the recoil frequency.
        Output: figures/k6/sa1_observability.png
"""
import csv
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))

import matplotlib.pyplot as plt  # noqa: E402
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from scipy import constants as K  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.linalg import expm  # noqa: E402
from sympy.physics import units as u  # noqa: E402

from common import INK2, SERIES, c, e, h, hbar, m_e, m_p, save, style  # noqa: E402

(ROOT / "figures" / "k6").mkdir(parents=True, exist_ok=True)

# ----------------------------------------------------------------------------- inputs (with sources)
F_H1S2S = 2_466_061_413_187_035.0   # Hz, Parthey et al., PRL 107, 203001 (2011) (web search, MPQ page/arXiv:1107.3101)
F_H1S2S_2013 = 2_466_061_413_187_018.0  # Hz, Matveev et al., PRL 110, 230801 (2013) (web search, abstract)
F_CS = 9_192_631_770.0              # Hz, exact by definition: SI Brochure 9th ed. (2019); BIPM "SI base unit: second"
LAMBDA_GREEN = 532e-9               # m, a common green laser pointer (frequency-doubled Nd:YAG/YVO4)
F_MAINS = 50.0                      # Hz, European mains
T_USER = 60.0                       # s, the user's tick
M_CS = 132.905451961 * K.atomic_mass  # kg; Cs-133 atomic mass (value to verify against AME/CODATA)
LAMBDA_CS = 852.347e-9              # m, Cs D2 line (approximate; illustrative only)


# ----------------------------------------------------------------------------- (i) SI exponent bookkeeping
class Q:
    """A number with SI dimension exponents (kg, m, s)."""

    def __init__(self, v, d=(0, 0, 0)):
        self.v, self.d = float(v), tuple(int(x) for x in d)

    def __mul__(self, o):
        o = o if isinstance(o, Q) else Q(o)
        return Q(self.v * o.v, [a + b for a, b in zip(self.d, o.d)])

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = o if isinstance(o, Q) else Q(o)
        return Q(self.v / o.v, [a - b for a, b in zip(self.d, o.d)])

    def __rtruediv__(self, o):
        return Q(o) / self

    def __pow__(self, n):
        return Q(self.v ** n, [a * n for a in self.d])


DIM_J, DIM_S, DIM_HZ, DIM_KG = (1, 2, -2), (0, 0, 1), (0, 0, -1), (1, 0, 0)
qh = Q(h, (1, 2, -1))          # J s
qc = Q(c, (0, 1, -1))          # m/s
qme, qmp = Q(m_e, DIM_KG), Q(m_p, DIM_KG)
qJ = Q(1.0, DIM_J)
qeV = Q(e, DIM_J)


def row_from_energy(name, formula, E, observable, source, extra=""):
    f = E / qh
    T = qh / E
    m = E / qc ** 2
    assert E.d == DIM_J, (name, E.d)
    assert f.d == DIM_HZ, (name, f.d)
    assert T.d == DIM_S, (name, T.d)
    assert m.d == DIM_KG, (name, m.d)
    return dict(system=name, formula=formula, E_J=E.v, E_eV=E.v / e, f_Hz=f.v, tick_s=T.v,
                mass_kg=m.v, observable=observable, source=source, note=extra)


def build_table():
    rows = []
    rows.append(row_from_energy(
        "electron Compton tick (lone pointer)", "h/(m_e c^2)", qme * qc ** 2,
        "NO: global phase of a lone particle; shows only as a difference, e.g. m c^2 * (proper-time "
        "difference of two arms)/hbar",
        "CODATA via scipy.constants"))
    rows.append(row_from_energy(
        "Zitterbewegung / pi-ring relative tick", "h/(2 m_e c^2)", 2 * qme * qc ** 2,
        "FORMALLY (a +-mc^2 difference) in one-particle Dirac theory; a free electron in QFT has no "
        "+-mc^2 superposition; Zitterbewegung seen only in simulators (K4 #25, K5)",
        "K4 h6_ring.py; K5"))
    rows.append(row_from_energy(
        "proton Compton tick (lone pointer)", "h/(m_p c^2)", qmp * qc ** 2,
        "NO: global phase (as for the electron)", "CODATA via scipy.constants"))
    rows.append(row_from_energy(
        "1 J (lone energy)", "h/(1 J)", qJ,
        "NO as a lone energy (global phase)", "definition"))
    E = qh * Q(F_H1S2S, DIM_HZ)
    rows.append(row_from_energy(
        "hydrogen 1S-2S transition", "1/f, f = 2 466 061 413 187 035 Hz", E,
        "YES: an energy difference (transition frequency), measured to 4.2e-15",
        "Parthey et al. PRL 107, 203001 (2011); Matveev et al. PRL 110, 230801 (2013): ...018(11) Hz",
        "two-photon transition, laser at f/2 (243 nm)"))
    E = qh * qc / Q(LAMBDA_GREEN, (0, 1, 0))
    rows.append(row_from_energy(
        "green photon, 532 nm", "lambda/c", E,
        "YES: an optical frequency (the field oscillation is the beat between photon numbers n and n+1; "
        "atomic transitions are differences)", "f = c/lambda"))
    rows.append(row_from_energy(
        "1 eV (unit conversion only)", "h/(1 eV)", qeV, "n/a: a unit conversion (h = 1 convention)",
        "definition"))
    E = qh * Q(F_CS, DIM_HZ)
    rows.append(row_from_energy(
        "Cs-133 hyperfine (defines the SI second)", "1/(9 192 631 770 Hz)", E,
        "YES: a transition (energy difference). 1 s = 9 192 631 770 of these ticks, exactly",
        "SI Brochure 9th ed. (2019); BIPM web page 'SI base unit: second'"))
    E = qh * Q(F_MAINS, DIM_HZ)
    rows.append(row_from_energy(
        "50 Hz mains, one quantum h*f", "1/(50 Hz)", E,
        "YES: the voltage pointer (a coherent state; its oscillation is the beat between neighbouring "
        "photon numbers). Pointer tick 20 ms; the energy split (lamp flicker) repeats every 10 ms",
        "E2, K4 #12"))
    E = qh / Q(T_USER, DIM_S)
    rows.append(row_from_energy(
        "the user's 60 s tick", "Delta E = h/(60 s)", E,
        "ONLY as a difference (a two-level splitting h/60 s, e.g. a proton spin precessing in "
        "B = 0.39 nT); as a lone energy it is a global phase",
        "K1 14:25; this script", "mass equivalent = Delta E / c^2"))
    return rows


# ----------------------------------------------------------------------------- (ii) sympy cross-check
def sympy_dims(expr):
    """Return exponents of (kg, m, s) of a sympy unit expression, after conversion to SI base units."""
    q = u.convert_to(expr, [u.kilogram, u.meter, u.second])
    pw = q.as_powers_dict()
    return tuple(int(pw.get(b, 0)) for b in (u.kilogram, u.meter, u.second)), q


def sympy_check():
    hS = sp.Float(h) * u.joule * u.second
    cS = sp.Float(c) * u.meter / u.second
    me = sp.Float(m_e) * u.kilogram
    mpS = sp.Float(m_p) * u.kilogram
    Hz = 1 / u.second
    exprs = {
        "electron Compton tick (lone pointer)": hS / (me * cS ** 2),
        "Zitterbewegung / pi-ring relative tick": hS / (2 * me * cS ** 2),
        "proton Compton tick (lone pointer)": hS / (mpS * cS ** 2),
        "1 J (lone energy)": hS / u.joule,
        "hydrogen 1S-2S transition": 1 / (sp.Float(F_H1S2S) * Hz),
        "green photon, 532 nm": sp.Float(LAMBDA_GREEN) * u.meter / cS,
        "1 eV (unit conversion only)": hS / (sp.Float(e) * u.joule),
        "Cs-133 hyperfine (defines the SI second)": 1 / (sp.Float(F_CS) * Hz),
        "50 Hz mains, one quantum h*f": 1 / (sp.Float(F_MAINS) * Hz),
        "the user's 60 s tick": sp.Float(T_USER) * u.second,
    }
    out = {}
    for k, ex in exprs.items():
        d, q = sympy_dims(ex)
        assert d == (0, 0, 1), (k, d, q)
        out[k] = float(q / u.second)
    # energy of the user's tick and its mass, via sympy
    dE = hS / (sp.Float(T_USER) * u.second)
    d, _ = sympy_dims(dE)
    assert d == DIM_J
    dm = dE / cS ** 2
    d, _ = sympy_dims(dm)
    assert d == DIM_KG
    # the user's chain "2 pi = 100 N m * c^2 with c^2 = (100 m/s)^2": dimension only (not chased)
    chain = 100 * u.newton * u.meter * (100 * u.meter / u.second) ** 2
    d_chain, _ = sympy_dims(chain)
    return out, d_chain


# ----------------------------------------------------------------------------- Part 2a: constant shift
def shift_test(seed=1, d=6, Cs=(1.0, 1e2, 1e4)):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    H = (A + A.conj().T) / 2
    B = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    O = (B + B.conj().T) / 2
    psi0 = rng.normal(size=d) + 1j * rng.normal(size=d)
    psi0 /= np.linalg.norm(psi0)
    ts = np.linspace(0, 10, 41)
    res = {}
    for C in Cs:
        dP = dO = 0.0
        for t in ts:
            p1 = expm(-1j * H * t) @ psi0
            p2 = expm(-1j * (H + C * np.eye(d)) * t) @ psi0
            dP = max(dP, np.max(np.abs(np.abs(p1) ** 2 - np.abs(p2) ** 2)))
            dO = max(dO, abs(np.vdot(p1, O @ p1).real - np.vdot(p2, O @ p2).real))
        res[C] = (dP, dO)
    # 50-digit check at the largest C and one time: exact arithmetic shows the difference is 0 to 1e-45
    mp.mp.dps = 50
    Hm = mp.matrix(H.tolist())
    Cm = mp.mpf(Cs[-1])
    t = mp.mpf(7)
    U1 = mp.expm(-1j * Hm * t)
    U2 = mp.expm(-1j * (Hm + Cm * mp.eye(d)) * t)
    v = mp.matrix(psi0.tolist())
    a1, a2 = U1 * v, U2 * v
    dmp = max(abs(abs(a1[k]) ** 2 - abs(a2[k]) ** 2) for k in range(d))
    # lone energy eigenstate: probabilities in a random basis do not move at all
    w, V = np.linalg.eigh(H)
    eig = V[:, 2]
    Wb = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]
    P0 = np.abs(Wb.conj().T @ eig) ** 2
    dmax = 0.0
    for t in ts:
        Pt = np.abs(Wb.conj().T @ (expm(-1j * H * t) @ eig)) ** 2
        dmax = max(dmax, np.max(np.abs(Pt - P0)))
    return res, float(dmp), dmax


# ----------------------------------------------------------------------------- Part 2b: lab-frame Ramsey
def ramsey_lab_vec(wLs, wg, we, Omega, tp, TR, rtol=1e-11, atol=1e-12):
    """Lab-frame two-level atom (hbar = 1), levels wg, we; laser frequencies wLs (one per run).

    Coupling (Omega/2) e^{-i wL t}|e><g| + h.c. during the two pulses (rotating-wave form, but written
    and integrated in the lab frame, so every absolute phase e^{-i wg t}, e^{-i we t} is carried along).
    Sequence: pulse tp, free TR, pulse tp.  One ODE for all laser frequencies at once.
    Returns P_e for every wL and the number of RHS evaluations."""
    n = len(wLs)
    wLs = np.asarray(wLs, float)

    def rhs_factory(coupled):
        def rhs(t, y):
            cg, ce = y[:n], y[n:]
            if coupled:
                ph = np.exp(-1j * wLs * t)
                dg = -1j * (wg * cg + 0.5 * Omega * np.conj(ph) * ce)
                de = -1j * (we * ce + 0.5 * Omega * ph * cg)
            else:
                dg = -1j * wg * cg
                de = -1j * we * ce
            return np.concatenate([dg, de])
        return rhs

    y = np.concatenate([np.ones(n, complex), np.zeros(n, complex)])
    t0 = 0.0
    nfev = 0
    for dur, coupled in ((tp, True), (TR, False), (tp, True)):
        sol = solve_ivp(rhs_factory(coupled), (t0, t0 + dur), y, method="DOP853", rtol=rtol, atol=atol)
        y = sol.y[:, -1]
        nfev += sol.nfev
        t0 += dur
    return np.abs(y[n:]) ** 2, nfev


def ramsey_rot(deltas, Omega, tp, TR):
    """Rotating frame (independent route): i a' = H_rot a, H_rot = [[0, O/2], [O/2, -delta]]."""
    out = []
    for d in deltas:
        Hp = np.array([[0, Omega / 2], [Omega / 2, -d]], complex)
        Hf = np.array([[0, 0], [0, -d]], complex)
        U = expm(-1j * Hp * tp) @ expm(-1j * Hf * TR) @ expm(-1j * Hp * tp)
        out.append(abs(U[1, 0]) ** 2)
    return np.array(out)


# ----------------------------------------------------------------------------- Part 2c: two arms, Compton
def two_arm(dtaus, tau_abs, omega_C):
    """Two arms with internal phase omega_C * tau_arm (hbar = 1); output port probability."""
    out = []
    for tau in tau_abs:
        a1 = np.exp(-1j * omega_C * (tau + dtaus))
        a2 = np.exp(-1j * omega_C * tau) * np.ones_like(dtaus)
        out.append(np.abs((a1 + a2) / 2) ** 2)
    return np.array(out)


def fmt(x):
    return f"{x:.4e}"


def main():
    t_start = time.time()
    style()
    print("=" * 100)
    print("PART 1: tick table (dimensions checked twice)")
    rows = build_table()
    sym, d_chain = sympy_check()
    for r in rows:
        rel = abs(sym[r["system"]] - r["tick_s"]) / r["tick_s"]
        assert rel < 1e-12, (r["system"], rel)
        r["sympy_tick_rel_diff"] = rel
    rows.sort(key=lambda r: r["tick_s"])
    out_csv = ROOT / "experiments" / "k6" / "sa1_tick_table.csv"
    with open(out_csv, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    print(f"{'system':44s} {'E (J)':>11s} {'E (eV)':>11s} {'f (Hz)':>11s} {'tick (s)':>11s} {'E/c^2 (kg)':>11s}")
    for r in rows:
        print(f"{r['system']:44s} {fmt(r['E_J']):>11s} {fmt(r['E_eV']):>11s} {fmt(r['f_Hz']):>11s} "
              f"{fmt(r['tick_s']):>11s} {fmt(r['mass_kg']):>11s}")
    print("  all rows: SI-exponent bookkeeping OK, sympy units OK (tick in s, E in J, m in kg);"
          " max rel. diff sympy vs float:",
          f"{max(r['sympy_tick_rel_diff'] for r in rows):.1e}")
    print(f"  -> {out_csv}")
    # extra numbers quoted in the report
    print(f"  1S-2S: 2011 vs 2013 values differ by {F_H1S2S - F_H1S2S_2013:.0f} Hz "
          f"({(F_H1S2S - F_H1S2S_2013) / F_H1S2S:.1e} rel.); tick = {1 / F_H1S2S:.6e} s")
    print(f"  Cs tick = {1 / F_CS:.12e} s; mains: pointer tick {1e3 / F_MAINS:.1f} ms, "
          f"energy split repeats every {0.5e3 / F_MAINS:.1f} ms")
    print(f"  user's chain 100 N m * (100 m/s)^2 has SI exponents (kg, m, s) = {d_chain}: "
          "kg m^4 s^-4, not J (kg m^2 s^-2). Not chased further (standing instruction).")
    gp = K.physical_constants["proton gyromag. ratio"][0]
    ge = K.physical_constants["electron gyromag. ratio"][0]
    B_p = 2 * np.pi / T_USER / gp
    B_e = 2 * np.pi / T_USER / ge
    print(f"  60 s tick as a Larmor period: proton spin B = {B_p:.3e} T, electron spin B = {B_e:.3e} T")
    print(f"  SI 2019 (h, c, Delta nu_Cs fixed): 1 kg <-> Compton frequency c^2/h = {c ** 2 / h:.5e} Hz "
          f"= {c ** 2 / h / F_CS:.5e} Cs ticks per second")
    print(f"  proton spin in Earth-like 50 uT: Larmor frequency {gp * 50e-6 / (2 * np.pi):.1f} Hz")

    # ladder figure
    fig, ax = plt.subplots(figsize=(9.0, 4.6))
    cat_col = {"diff": SERIES[0], "lone": SERIES[1], "unit": INK2, "formal": SERIES[6]}
    def cat(r):
        o = r["observable"]
        if o.startswith("YES"):
            return "diff"
        if o.startswith("NO"):
            return "lone"
        if o.startswith("FORMALLY"):
            return "formal"
        if o.startswith("ONLY"):
            return "diff"
        return "unit"
    labels_done = set()
    lab = {"diff": "observable: an energy difference (transition, beat)",
           "lone": "lone energy: a global phase, unobservable alone",
           "formal": "difference only in 1-particle Dirac theory",
           "unit": "unit conversion"}
    for i, r in enumerate(rows):
        k = cat(r)
        ax.scatter(r["tick_s"], i, s=46, color=cat_col[k], zorder=3,
                   label=lab[k] if k not in labels_done else None)
        labels_done.add(k)
        ax.annotate(f"{r['system']}   {r['tick_s']:.3g} s", (r["tick_s"], i), xytext=(8, -3),
                    textcoords="offset points", fontsize=7.5, color="#191919")
    ax.set_xscale("log")
    ax.set_xlim(1e-35, 1e9)
    ax.set_yticks([])
    ax.set_ylim(-0.8, len(rows) - 0.2)
    ax.set_xlabel("tick length h/E (s)   [one full 2π turn of the pointer]")
    ax.set_title("The tick ladder: tick = h / energy (Planck relation), 1 eV ≙ 241.8 THz")
    ax.legend(loc="upper left", fontsize=7.5)
    save(fig, "k6/sa1_tick_ladder.png")

    print("=" * 100)
    print("PART 2a: H -> H + C*1 (constant shift)")
    res, dmp, deig = shift_test()
    for C, (dP, dO) in res.items():
        print(f"  C = {C:8.0e}: max|dP| = {dP:.2e}, max|d<O>| = {dO:.2e}  (float64; grows ~1e-16*C*t: rounding)")
    print(f"  mpmath 50 digits, C = 1e4, t = 7: max|dP| = {dmp:.1e}")
    print(f"  lone energy eigenstate, random basis, t in [0,10]: max |P(t) - P(0)| = {deig:.1e}")

    print("=" * 100)
    print("PART 2b: lab-frame Ramsey (hbar = 1, dimensionless units)")
    w0, Omega, tp, TR = 50.0, np.pi / (2 * 0.05), 0.05, 2.0
    deltas = np.linspace(-6.5, 6.5, 131)
    P_rot = ramsey_rot(deltas, Omega, tp, TR)
    curves = {}
    for C in (0.0, 300.0, 1000.0):
        t0 = time.time()
        P, nfev = ramsey_lab_vec(w0 + deltas, C, C + w0, Omega, tp, TR)
        curves[C] = P
        print(f"  offset C = {C:6.0f} (both levels): max|P_lab - P_rot| = {np.max(np.abs(P - P_rot)):.1e}, "
              f"vs C=0: {np.max(np.abs(P - curves[0.0])):.1e}   ({nfev} rhs evals, {time.time() - t0:.1f} s)")
    # changed DIFFERENCE: upper level +2 -> fringe shifts by 2 in delta_nominal
    P_shift, _ = ramsey_lab_vec(w0 + deltas, 0.0, w0 + 2.0, Omega, tp, TR)
    i0 = np.argmax(P_rot)
    i1 = np.argmax(P_shift)
    print(f"  difference changed by +2: central fringe moves from delta = {deltas[i0]:+.3f} "
          f"to {deltas[i1]:+.3f}; max|P_shift - P(delta-2)| = "
          f"{np.max(np.abs(P_shift - ramsey_rot(deltas - 2.0, Omega, tp, TR))):.1e}")
    print(f"  fringe spacing 2pi/T_R = {2 * np.pi / TR:.4f}; Ramsey central fringe P = {P_rot[i0]:.6f}")

    print("=" * 100)
    print("PART 2c: two arms with internal energy m c^2 (only proper-time differences enter)")
    dt = np.linspace(0, 4 * np.pi, 9)
    Ps = two_arm(dt, [0.0, 123.456, 9.87e3], 1.0)
    print(f"  omega_C = 1: P(dtau) for absolute tau = 0, 123.456, 9870: max spread = "
          f"{np.max(np.ptp(Ps, axis=0)):.1e}; P = cos^2(dtau/2) error {np.max(np.abs(Ps[0] - np.cos(dt / 2) ** 2)):.1e}")
    fC = M_CS * c ** 2 / h
    lamC = h / (M_CS * c)
    fr_compton = fC * (lamC / LAMBDA_CS) ** 2 / 2
    fr_recoil = h / (2 * M_CS * LAMBDA_CS ** 2)
    print(f"  Cs: Compton frequency m c^2/h = {fC:.4e} Hz, lambda_C = {lamC:.4e} m")
    print(f"  one-photon recoil: f_C (lambda_C/lambda)^2/2 = {fr_compton:.4f} Hz; h/(2 m lambda^2) = "
          f"{fr_recoil:.4f} Hz; rel. diff {abs(fr_compton - fr_recoil) / fr_recoil:.1e} (identity)")
    for n in (1, 10):
        v = n * h / (M_CS * LAMBDA_CS)
        print(f"  {n:2d} photon recoils: v = {v * 1e3:.3f} mm/s, arm-difference frequency f_C v^2/(2c^2) = "
              f"{fC * v ** 2 / (2 * c ** 2):.4e} Hz  (scales as 1/m, not m)")

    # observability figure: Ramsey
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    ax.plot(deltas, P_rot, color="#191919", lw=3.0, alpha=0.25, label="rotating frame (formula route)")
    styles = [("-", 1.6), ("--", 1.6), (":", 2.2)]
    for (C, P), (ls, lw), col in zip(curves.items(), styles, SERIES):
        ax.plot(deltas, P, ls=ls, lw=lw, color=col, label=f"lab frame, both levels shifted by C = {C:.0f}")
    ax.plot(deltas, P_shift, color=SERIES[7], lw=1.4, label="lab frame, gap changed by +2 (fringe moves)")
    ax.set_xlabel("laser detuning from the nominal gap, ω_L − 50   (1/time unit, ħ = 1)")
    ax.set_ylabel("probability of the upper level after Ramsey sequence")
    ax.set_title("Only differences tick: a common energy shift moves no fringe")
    ax.set_ylim(-0.02, 1.25)
    ax.legend(loc="upper center", ncol=2, fontsize=7)
    save(fig, "k6/sa1_observability.png")
    print(f"done in {time.time() - t_start:.1f} s")


if __name__ == "__main__":
    main()
