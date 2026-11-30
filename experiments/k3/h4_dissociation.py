"""K3 / H4 - are the E2 pi and the Maslov pi the same phenomenon?  A double-dissociation test (v2, after review).

Two different "pi"s appear in the oscillator story:
  * E2 pi (classical): the kinetic/potential energy SPLIT s(t) = K/E repeats after HALF A PERIOD IN TIME
    (the 100 Hz flicker on 50 Hz mains).  Test: A_odd = max_t |s(t + T/2) - s(t)|  (0 <=> half-period split).
    NB: as an ANGLE statement the pi-period is a tautology for every 1D well: define the signed angle on the
    energy circle, theta = atan2(sgn(x - x_min) sqrt(V/E), sgn(p) sqrt(K/E)); then K/E = cos^2 theta identically.
    The physics is whether theta advances uniformly enough in TIME - that needs mirror symmetry (K1.sa1).
  * Maslov pi (quantum): the Maslov INDEX mu counts quarter turns per cycle (smooth turning point 1, hard wall 2);
    the loop phase is mu*pi/2.  mu = 2 gives the oscillator's "pi per cycle".  We read mu from the high-n limit
    nu_eff(n) = J(E_n)/(2 pi hbar) - n  ->  mu/4.  (nu_eff = 1/2 EXACTLY measures EBK accuracy, not the index:
    the quartic has mu = 2 exactly although nu_eff(0) = 0.581; the isotonic well x^2/2 + g/x^2 has an
    n-independent nu_eff != 1/2 because its 1/x^2 core is not a turning point at all.)

If the two were one phenomenon they would always come together (hbar = m = 1, H = p^2/2 + V):
  HO          x^2/2                                   half-period split: yes   mu = 2 (pi)
  Morse       D (1 - e^{-a x})^2, D = 50, a = 1       no                       mu = 2 (pi)
  quartic     x^4                                     yes                      mu = 2 (pi)
  piecewise   x^2/2 (x<0),  (16/9) x^2/2 (x>0)        no (isochronous!)        mu = 2 (pi)
  walled HO   x^2/2 with hard walls at x = +-1        yes                      mu = 4 (2 pi = no pi)
Morse/piecewise: Maslov pi without the E2 pi.  Walled HO: E2 pi without the Maslov pi.

Panel (a): the harmonic "tower" of 2:1 covers, SO(2,1) <- Sp(2,R) <- Mp(2): energy split period pi, coordinate
2 pi, wave amplitude 4 pi.  The 4 pi curve is shown as an observable: the on-axis phase of a graded-index (GRIN)
fundamental mode against a plane-wave reference beam (Gouy-type measurement), which is identical to the spin-1/2
interferometer curve.  For a trapped particle the same phase is only observable against a second trap.

Run from the project root:  .venv/bin/python experiments/k3/h4_dissociation.py
"""
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.integrate import IntegrationWarning, quad, solve_ivp
from scipy.linalg import eigh, expm
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import INK2, SERIES, save, style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

OUT = []


def say(s=""):
    print(s)
    OUT.append(s)


D_M, A_M = 50.0, 1.0
W_L, W_R = 1.0, 4.0 / 3.0
B_W = 1.0          # wall position of the walled HO
G_ISO = 1.0        # isotonic coupling

POT = {
    "HO": dict(V=lambda x: 0.5 * x**2, dV=lambda x: x),
    "Morse": dict(V=lambda x: D_M * (1 - np.exp(-A_M * x))**2,
                  dV=lambda x: 2 * D_M * A_M * (1 - np.exp(-A_M * x)) * np.exp(-A_M * x)),
    "quartic": dict(V=lambda x: x**4, dV=lambda x: 4 * x**3),
    "piecewise": dict(V=lambda x: 0.5 * np.where(x < 0, W_L**2, W_R**2) * x**2,
                      dV=lambda x: np.where(x < 0, W_L**2, W_R**2) * x),
}
LABEL = {"HO": "harmonic", "Morse": "Morse (asymmetric)", "quartic": "quartic x⁴ (symmetric)",
         "piecewise": "piecewise ω_L=1, ω_R=4/3 (isochronous)", "walled": "harmonic + hard walls at ±1",
         "isotonic": "isotonic x²/2 + 1/x² (singular core)"}
COLOR = {"HO": SERIES[0], "Morse": SERIES[6], "quartic": SERIES[2], "piecewise": SERIES[1],
         "walled": SERIES[4], "isotonic": INK2}


def turning_points(V, E):
    xR = brentq(lambda x: V(x) - E, 0.0, 60.0)
    lo = -1.0
    while V(lo) < E:
        lo *= 2
    xL = brentq(lambda x: V(x) - E, lo, 0.0)
    return xL, xR


def action(V, E, walls=None):
    xL, xR = turning_points(V, E)
    if walls is not None:
        xL, xR = max(xL, walls[0]), min(xR, walls[1])
    f = lambda x: np.sqrt(max(2 * (E - V(x)), 0.0))
    return 2 * quad(f, xL, xR, limit=400, epsabs=1e-13, epsrel=1e-13, points=[0.0] if xL < 0 < xR else None)[0]


def period(V, E):
    xL, xR = turning_points(V, E)
    mid, half = 0.5 * (xR + xL), 0.5 * (xR - xL)   # x = mid + half*sin(u) removes the 1/sqrt end singularities
    f = lambda u: half * np.cos(u) / np.sqrt(max(2 * (E - V(mid + half * np.sin(u))), 1e-300))
    u0 = np.arcsin(np.clip(-mid / half, -1, 1))     # split at x = 0 (kink of the piecewise potential)
    with warnings.catch_warnings():                 # quad cannot reach 1e-12; checked vs closed forms in main()
        warnings.simplefilter("ignore", IntegrationWarning)
        return 2 * (quad(f, -np.pi / 2, u0, limit=400, epsabs=1e-13, epsrel=1e-12)[0]
                    + quad(f, u0, np.pi / 2, limit=400, epsabs=1e-13, epsrel=1e-12)[0])


def trajectory(name, E):
    """Return (T, s(t), x(t), p(t)) callables for one period, starting at the left turning point (or wall)."""
    if name == "piecewise":  # exact piecewise-sinusoidal solution (kink in V'' at 0)
        tR, tL = np.pi / W_R, np.pi / W_L
        T = tR + tL

        def s_of(t):
            t = np.mod(t, T)
            return np.where(t < tR, np.cos(W_R * t)**2, np.cos(W_L * (t - tR))**2)
        return T, s_of, None, None
    if name == "walled":  # harmonic arcs between walls at +-B_W (E > B_W^2/2): exact
        a = np.sqrt(2 * E)
        t1 = np.arcsin(B_W / a)
        T = 4 * t1

        def s_of(t):
            u = np.mod(t, T)
            tau = np.where(u < t1, u, np.where(u < 3 * t1, 2 * t1 - u, u - 4 * t1))  # triangle wave
            x = a * np.sin(tau)
            return 1 - x**2 / (2 * E)
        return T, s_of, None, None
    V, dV = POT[name]["V"], POT[name]["dV"]
    xL, _ = turning_points(V, E)
    T = period(V, E)
    sol = solve_ivp(lambda t, y: [y[1], -dV(y[0])], [0, 1.5 * T], [xL, 0.0], method="DOP853",
                    rtol=1e-12, atol=1e-12, dense_output=True)
    return T, (lambda t: 0.5 * sol.sol(t)[1]**2 / E), (lambda t: sol.sol(t)[0]), (lambda t: sol.sol(t)[1])


def split_asymmetry(name, E, nt=4001):
    T, s_of, _, _ = trajectory(name, E)
    t = np.linspace(0, T, nt)
    return float(np.max(np.abs(s_of(t + T / 2) - s_of(t)))), T


def sinc_T(n, h):
    i = np.arange(n)
    d = i[:, None] - i[None, :]
    with np.errstate(divide="ignore"):
        return np.where(d == 0, np.pi**2 / 3, 2.0 * (-1.0)**d / np.where(d == 0, 1, d)**2) / (2 * h**2)


def dvr_levels(V, a, b, n_grid, nlev, vectors=False):
    x = np.linspace(a, b, n_grid)
    Hm = sinc_T(n_grid, x[1] - x[0]) + np.diag(V(x))
    if vectors:
        w, v = eigh(Hm, subset_by_index=[0, nlev - 1])
        return w, v, x
    return eigh(Hm, eigvals_only=True, subset_by_index=[0, nlev - 1])


def box_levels(V, a, b, nbasis, nlev, nquad=2000):
    """Galerkin in the sine basis of the box [a, b] (hard walls), Gauss-Legendre matrix elements."""
    L = b - a
    xq, wq = np.polynomial.legendre.leggauss(nquad)
    x = a + (xq + 1) * L / 2
    w = wq * L / 2
    n = np.arange(1, nbasis + 1)
    phi = np.sqrt(2 / L) * np.sin(np.outer(n, x - a) * np.pi / L)
    Hm = np.diag(0.5 * (n * np.pi / L)**2) + (phi * (w * V(x))) @ phi.T
    return eigh(Hm, eigvals_only=True, subset_by_index=[0, nlev - 1])


GRIDS = {"HO": (-12, 12, 241, 361), "Morse": (-2.5, 40, 851, 1201),
         "quartic": (-6, 6, 401, 601), "piecewise": (-14, 12, 521, 781)}
NLEV = {"HO": 30, "Morse": 10, "quartic": 30, "piecewise": 30}


def main():
    style()
    say("=" * 78)
    say("K3 / H4  double dissociation (v2): E2 half-period split  vs  Maslov index  (hbar = m = 1)")
    say("=" * 78)

    # --- classical: split asymmetry in TIME ------------------------------------------------
    say("A_odd = max_t |s(t+T/2) - s(t)|,  s = K/E   (0 <=> the energy split repeats every half period in time)")
    energies = {"HO": [0.1, 1.0, 10.0], "quartic": [0.1, 1.0, 10.0], "piecewise": [0.1, 1.0, 10.0],
                "walled": [0.75, 2.0, 10.0],
                "Morse": list(D_M * np.array([0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9]))}
    A = {}
    for name, Es in energies.items():
        A[name] = []
        for E in Es:
            a_odd, T = split_asymmetry(name, E)
            A[name].append(a_odd)
            say(f"  {name:9s} E = {E:8.3f}  T = {T:9.5f}   A_odd = {a_odd:.3e}")
    say(f"  period checks: HO T = {period(POT['HO']['V'], 1.0):.12f} (2pi = {2*np.pi:.12f});"
        f"  Morse T(E=25) = {period(POT['Morse']['V'], 25.0):.10f}"
        f" (exact 2pi/(a sqrt(2(D-E))) = {2*np.pi/(A_M*np.sqrt(2*(D_M-25.0))):.10f});"
        f"  piecewise T = {period(POT['piecewise']['V'], 1.0):.10f} (exact pi/wR + pi/wL = {np.pi/W_R+np.pi/W_L:.10f})")

    # the angle statement is a tautology: signed energy-circle angle for Morse at E = 25
    T, s_of, x_of, p_of = trajectory("Morse", 25.0)
    t = np.linspace(0, T, 20001)
    x, p = x_of(t), p_of(t)
    K, Vv = 0.5 * p**2, POT["Morse"]["V"](x)
    th = np.unwrap(np.arctan2(np.sign(x) * np.sqrt(Vv / 25.0), np.sign(p) * np.sqrt(np.maximum(K, 0) / 25.0)))
    say("  angle vs time (Morse, E = 25): signed energy-circle angle theta = atan2(sgn x sqrt(V/E), sgn p sqrt(K/E))")
    say(f"     max |K/E - cos^2 theta| = {np.max(np.abs(K/25.0 - np.cos(th)**2)):.1e}  (identity: the pi-period in ANGLE is automatic)")
    unif = th[0] + 2 * np.pi * t / T
    i0 = np.argmin(np.abs(th[: len(t) // 2] - 0.0))
    say(f"     theta advances {(th[-1]-th[0])/np.pi:.6f} pi per period and exactly {(th[10000]-th[0])/np.pi:.6f} pi per half period"
        f" (turning point to turning point takes T/2 in ANY well, by time reversal),")
    say(f"     but it is not uniform: theta passes 0 (all energy kinetic) at t = {t[i0]/T:.4f} T instead of 0.25 T;"
        f" max |theta - uniform| = {np.max(np.abs(th-unif))/np.pi:.4f} pi")
    say("     -> the split repeats every pi of angle for any well; it repeats every T/2 of TIME only if mirror-symmetric")

    # --- quantum: Maslov index from nu_eff -> mu/4 -----------------------------------------
    say("")
    say("nu_eff(n) = J(E_n)/2pi - n  ->  mu/4 (Maslov index mu; loop phase mu*pi/2)")
    NU = {}
    for name in ["HO", "Morse", "quartic", "piecewise"]:
        a, b, n0, n1 = GRIDS[name]
        V = POT[name]["V"]
        E0 = dvr_levels(V, a, b, n0, NLEV[name])
        E1 = dvr_levels(V, a, b, n1, NLEV[name])
        conv = np.max(np.abs(E1 - E0) / np.abs(E1))
        nu = np.array([action(V, E) / (2 * np.pi) - n for n, E in enumerate(E1)])
        NU[name] = nu
        say(f"  {name:9s} grid convergence max|dE/E| = {conv:.1e};  nu_eff(0,1,2,last) = "
            f"{nu[0]:.7f} {nu[1]:.7f} {nu[2]:.7f} ... {nu[-1]:.7f} (n={len(nu)-1})")
    # walled HO: sine-basis Galerkin
    Vw = POT["HO"]["V"]
    Ew = box_levels(Vw, -B_W, B_W, 160, 30)
    Ew2 = box_levels(Vw, -B_W, B_W, 220, 30)
    NU["walled"] = np.array([action(Vw, E, walls=(-B_W, B_W)) / (2 * np.pi) - n for n, E in enumerate(Ew2)])
    say(f"  walled    basis convergence max|dE/E| = {np.max(np.abs(Ew2-Ew)/Ew2):.1e};  E_0 = {Ew2[0]:.10f};  nu_eff(0,1,2,last) = "
        f"{NU['walled'][0]:.7f} {NU['walled'][1]:.7f} {NU['walled'][2]:.7f} ... {NU['walled'][-1]:.7f}")
    # isotonic: analytic spectrum E_n = 2n + 1 + sqrt(1+8g)/2, J(E) = pi (E - sqrt(2g)); DVR check
    niso = np.arange(30)
    Eiso = 2 * niso + 1 + 0.5 * np.sqrt(1 + 8 * G_ISO)
    Viso = lambda x: 0.5 * x**2 + G_ISO / x**2
    Eiso_dvr = box_levels(Viso, 0.0, 14.0, 400, 5, nquad=4000)
    Jiso_q = 2 * quad(lambda x: np.sqrt(max(2 * (Eiso[3] - Viso(x)), 0)),
                      *[brentq(lambda x: Viso(x) - Eiso[3], 1e-6, 1.0), brentq(lambda x: Viso(x) - Eiso[3], 1.0, 20)],
                      limit=200, epsabs=1e-12)[0]
    NU["isotonic"] = np.pi * (Eiso - np.sqrt(2 * G_ISO)) / (2 * np.pi) - niso
    say(f"  isotonic  g = {G_ISO}: E_n = 2n + 1 + sqrt(1+8g)/2; sine-basis check max|dE| (n<5) = {np.max(np.abs(Eiso_dvr-Eiso[:5])):.1e};"
        f" J closed form pi(E - sqrt(2g)) vs quadrature (n=3): {np.pi*(Eiso[3]-np.sqrt(2*G_ISO)):.10f} vs {Jiso_q:.10f}")
    say(f"            nu_eff = {NU['isotonic'][0]:.7f} for EVERY n (predicted (1 + sqrt(1+8g)/2 - sqrt(2g))/2 = "
        f"{(1 + 0.5*np.sqrt(1+8*G_ISO) - np.sqrt(2*G_ISO))/2:.7f}): EBK offset != turning-point count for a 1/x^2 core")
    # half-oscillator: U(T) = +i (Z4, not a sign)
    Eh = box_levels(POT["HO"]["V"], 0.0, 12.0, 200, 8)
    ph = np.exp(-1j * np.pi * Eh)  # its own classical period is pi
    say(f"  half-oscillator (wall + smooth point, mu = 3): eigenphases of U(T = pi) = {np.round(ph, 9)[:4]} ... -> U(T) = +i * 1")
    say("            (Maslov phases come in quarter turns, Z4: HO mu=2 -> -1, half-HO mu=3 -> +i, box mu=4 -> +1)")

    # quantum version of the E2 split: parity selection + equal spacing
    say("")
    say("quantum E2 check: <K>(t) contains frequencies E_m - E_n with <m|p^2|n> != 0")
    for name in ["HO", "quartic", "Morse"]:
        a, b, n0, _ = GRIDS[name]
        w, v, xg = dvr_levels(POT[name]["V"], a, b, n0, 8, vectors=True)
        Vmat = v.T @ (POT[name]["V"](xg)[:, None] * v)
        p2 = 2 * (np.diag(w) - Vmat)
        odd = max(abs(p2[m, n]) for m in range(8) for n in range(8) if (m - n) % 2)
        gaps = np.diff(w)[:5]
        say(f"  {name:8s} max |<m|p^2|n>| over odd m-n = {odd:.1e};  level gaps E_n+1 - E_n = {np.round(gaps, 6)}")
    say("  -> <K>(t) has period T/2 for every state only in the HO (parity: even m-n only; equal gaps). The quartic keeps")
    say("     the parity rule but its gaps are unequal, so <K>(t) is not periodic at all; Morse has odd m-n lines.")

    # --- verdict ------------------------------------------------------------------------
    say("")
    say("verdict:  half-period split (E2 pi, in time)  vs  Maslov index mu (loop phase mu*pi/2; pi iff mu = 2)")
    mu_of = {"HO": 2, "Morse": 2, "quartic": 2, "piecewise": 2, "walled": 4}
    for name in ["HO", "Morse", "quartic", "piecewise", "walled"]:
        e2 = "yes" if max(A[name]) < 1e-8 else "no"
        nu_hi = NU[name][-1]
        say(f"  {name:10s} split: {e2:4s}  nu_eff(highest n) = {nu_hi:.5f}  -> mu = {mu_of[name]}  "
            f"({'pi per cycle' if mu_of[name] == 2 else '2pi per cycle = no pi'})")
    say("  -> Morse and piecewise: Maslov pi WITHOUT the half-period split.  Walled HO: half-period split WITHOUT the")
    say("     Maslov pi.  The two pi's occur independently (double dissociation).  In the pure HO they are adjacent")
    say("     rungs of one tower of 2:1 covers (SO(2,1) <- Sp(2,R) <- Mp(2)); U(T/2) = e^{-i pi/2} * parity.")

    # --- tower (panel a) ------------------------------------------------------------------
    thg = np.linspace(0, 4 * np.pi, 801)
    sz = np.diag([0.5, -0.5])
    chi = np.array([1, 1]) / np.sqrt(2)
    I_spin = np.array([0.5 * (1 + np.real(chi.conj() @ expm(-1j * t_ * sz) @ chi)) for t_ in thg])
    E0_HO = dvr_levels(POT["HO"]["V"], -12, 12, 361, 1)[0]
    th_m = np.linspace(0, 4 * np.pi, 33)
    I_grin = 0.5 * (1 + np.cos(E0_HO * th_m))  # on-axis GRIN mode phase -(1/2) g z vs plane wave
    say("")
    say(f"tower: HO ground energy (DVR) E_0 = {E0_HO:.13f} -> GRIN fundamental-mode phase vs plane wave after one ray"
        f" period = -{E0_HO*2:.12f} pi;  spin-1/2 I(2pi) = {I_spin[np.argmin(abs(thg-2*np.pi))]:.1e}, I(4pi) = {I_spin[-1]:.12f}")

    # --- figure ---------------------------------------------------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(16.5, 5.0))
    ax = axs[0]
    ax.plot(thg / np.pi, np.sin(thg)**2, color=SERIES[3], label="energy share K/E (E2): period π")
    ax.plot(thg / np.pi, 0.5 * (1 + np.cos(thg)), color=SERIES[1], ls="--", label="classical coordinate ½(1+q/A): period 2π")
    ax.plot(thg / np.pi, I_spin, color=SERIES[0], lw=2.4, label="spin-½ interferometer (θ = precession): 4π")
    ax.plot(th_m / np.pi, I_grin, "o", ms=5, mfc="white", color=SERIES[2],
            label="GRIN fundamental mode vs plane-wave\nreference beam (θ = g·z, Gouy-type): 4π")
    for v_ in (1, 2, 4):
        ax.axvline(v_, color=INK2, lw=0.6, ls=":")
    ax.set_xlabel("turning angle θ  [units of π]")
    ax.set_ylabel("normalised signal")
    ax.set_title("(a) Harmonic case: one tower of 2:1 covers")
    ax.set_ylim(-0.02, 1.45)
    ax.legend(loc="upper center", fontsize=7.2)

    ax = axs[1]
    EM = np.array(energies["Morse"]) / D_M
    ax.semilogy(EM, np.maximum(A["Morse"], 1e-17), "o-", color=COLOR["Morse"], label=LABEL["Morse"])
    for name, mk in [("piecewise", "s-"), ("walled", "D-"), ("quartic", "^-"), ("HO", "v-")]:
        Es = np.array(energies[name])
        ax.semilogy(Es / Es.max(), np.maximum(A[name], 1e-17), mk, color=COLOR[name], label=LABEL[name])
    ax.axhspan(1e-18, 1e-9, color="#e7e7e7", lw=0)
    ax.text(0.5, 4e-14, "below integrator tolerance (1e-9):\nsplit repeats every T/2  (E2 π present)",
            ha="center", fontsize=7.5, color=INK2)
    ax.set_ylim(1e-17, 3)
    ax.set_xlabel("energy  (E/D for Morse; E/E_max for the others)")
    ax.set_ylabel("A_odd = max |s(t+T/2) − s(t)|")
    ax.set_title("(b) Classical: does the split repeat every T/2?")
    ax.legend(loc="center right", fontsize=7.2)

    ax = axs[2]
    for name, mk in [("walled", "D-"), ("isotonic", "--"), ("piecewise", "s-"), ("quartic", "^-"),
                     ("Morse", "o-"), ("HO", "v-")]:
        nu = NU[name]
        ax.plot(np.arange(len(nu)), nu, mk, ms=3.5, lw=1.2, color=COLOR[name], label=LABEL[name])
    for y_, txt in [(0.5, "μ = 2: π per cycle"), (1.0, "μ = 4: 2π per cycle (no π)")]:
        ax.axhline(y_, color=INK2, lw=0.6, ls=":")
        ax.text(29, y_ + 0.012, txt, ha="right", fontsize=7.5, color=INK2)
    ax.set_ylim(0.45, 1.08)
    ax.set_xlabel("quantum number n")
    ax.set_ylabel("ν_eff(n) = J(E_n)/2πħ − n   (→ μ/4)")
    ax.set_title("(c) Quantum: Maslov index from ν_eff → μ/4")
    ax.legend(loc="center right", fontsize=7.2)
    fig.tight_layout()
    (HERE.parent.parent / "figures" / "k3").mkdir(parents=True, exist_ok=True)
    save(fig, "k3/h4_dissociation.png")
    (HERE / "h4_dissociation_out.txt").write_text("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
