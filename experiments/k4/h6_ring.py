"""K4 / H6 - the pi ring of E5 against the quantum speed limits.

E5's pi ring: energy E = m_e c^2 circulates at c with half a phase turn (pi) per trip,
so E * T_trip = pi * hbar  ->  T_trip = pi*hbar/E.
Margolus-Levitin (single step): t_perp >= pi*hbar / (2 <E - E0>).
Naively T_trip = 2 * t_ML(E).  But "2x" depends on WHICH state and WHICH energy, so we
look at five readings of "100% change" for the ring:

  (a) the ring as ONE energy eigenstate             -> it never changes (F = 1 forever)
  (b) 50/50 with a zero-energy partner (vacuum)     -> orthogonal after exactly one trip
  (c) Zitterbewegung: 50/50 of +mc^2 and -mc^2      -> orthogonal after half a trip
      (c') same, as a 1D Dirac wave packet of width sigma (not exactly orthogonal)
  (d) rotation angle instead of time (generator J_z): a spin-1/2 interferometer arm turned
      by phi; orthogonal after exactly one full turn phi = 2*pi
  (e) uniform N-level "ring clock" with mean energy E above ground: tick time -> pi*hbar/E

Units in the numerics: hbar = m = c = 1, so mc^2 = 1 and T_trip = pi.
Dimensions: E*t / hbar is a pure number (J*s / J*s); phi * J / hbar likewise (rad * J*s / J*s).
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import SERIES, INK2, c, hbar, m_e, save, style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

(Path(__file__).resolve().parents[2] / "figures" / "k4").mkdir(exist_ok=True)


def survival(weights, energies, t):
    """<psi0|psi_t> for psi0 = sum sqrt(w_n)|E_n>  (hbar = 1)."""
    w = np.asarray(weights, float); E = np.asarray(energies, float)
    return np.exp(-1j * np.outer(np.atleast_1d(t), E)) @ w


def first_zero(weights, energies, t_max, n=20001):
    """first t>0 where |A(t)| = 0 (or None): first local minimum of F below 1e-6, refined."""
    from scipy.optimize import minimize_scalar
    t = np.linspace(0, t_max, n)
    F = np.abs(survival(weights, energies, t)) ** 2
    loc = np.where((F[1:-1] <= F[:-2]) & (F[1:-1] <= F[2:]) & (F[1:-1] < 1e-4))[0] + 1
    if len(loc) == 0:
        return None, F.min()
    i = loc[0]
    r = minimize_scalar(lambda x: abs(survival(weights, energies, x)[0]) ** 2,
                        bounds=(t[i - 1], t[i + 1]), method="bounded", options={"xatol": 1e-14})
    return r.x, r.fun


def bounds(weights, energies):
    w = np.asarray(weights, float); E = np.asarray(energies, float)
    mean = w @ E; spread = np.sqrt(w @ E**2 - mean**2); E0 = E[w > 0].min()
    t_MT = np.pi / (2 * spread) if spread > 0 else np.inf
    t_ML = np.pi / (2 * (mean - E0)) if mean > E0 else np.inf
    return t_MT, t_ML, spread, mean - E0


def main():
    style()
    print("=" * 78)
    print("K4/H6  The pi ring vs the quantum speed limits")
    print("=" * 78)

    # ---------------- SI numbers ----------------
    E = m_e * c**2
    r_pi = hbar / (2 * m_e * c)
    T_trip = 2 * np.pi * r_pi / c
    print(f"  E = m_e c^2 = {E:.6e} J,  pi-ring radius hbar/(2mc) = {r_pi:.6e} m")
    print(f"  T_trip = 2 pi r / c = {T_trip:.6e} s ;  pi*hbar/E = {np.pi*hbar/E:.6e} s"
          f"  (phase per trip E*T/hbar = {E*T_trip/hbar/np.pi:.12f} pi)")
    t_ML_full = np.pi * hbar / (2 * E)
    print(f"  ML single step with <E-E0> = E (full level): {t_ML_full:.6e} s -> T_trip / t_ML = {T_trip/t_ML_full:.12f}")
    print(f"  ML long-sequence step h/(2E)              : {2*np.pi*hbar/(2*E):.6e} s -> equals T_trip: "
          f"{np.isclose(2*np.pi*hbar/(2*E), T_trip, rtol=1e-14)}")

    # ---------------- (a)-(c) two-level readings, hbar = m = c = 1 ----------------
    Tt = np.pi
    cases = {
        "(a) eigenstate |E=mc^2>": ([1.0], [1.0]),
        "(b) 50/50 {vacuum 0, ring mc^2}": ([0.5, 0.5], [0.0, 1.0]),
        "(c) ZB 50/50 {-mc^2, +mc^2}": ([0.5, 0.5], [-1.0, 1.0]),
    }
    print("\n  reading                              t_perp/T_trip   MT/T_trip  ML/T_trip  t/MT     t/ML")
    rows = {}
    for name, (w, En) in cases.items():
        tz, Fmin = first_zero(w, En, 3 * Tt)
        tMT, tML, dE, mE = bounds(w, En)
        rows[name] = (tz, tMT, tML)
        if tz is None:
            print(f"  {name:36s} never (min F = {Fmin:.3f})   MT, ML = inf (dE = {dE}, <E-E0> = {mE})")
        else:
            print(f"  {name:36s} {tz/Tt:12.9f}   {tMT/Tt:9.6f}  {tML/Tt:9.6f}  {tz/tMT:.9f} {tz/tML:.9f}")

    # ---------------- (c') 1D Dirac wave packet at rest, equal +/- energy mix ----------------
    # H_p = p sigma_x + sigma_z, E_p = sqrt(1+p^2); spinor chi = (1,1)/sqrt2 (equal +/- at p=0)
    # A(t) = Int |g(p)|^2 [cos(E_p t) - i (p/E_p) sin(E_p t)] dp,  position std sigma -> momentum std 1/(2 sigma)
    print("\n  (c') 1D Dirac packet at rest, chi=(1,1)/sqrt2, position width sigma (units hbar/mc):")
    print("     sigma   t_perp/T_trip  |A(t_perp)|  A(T_trip/2)  -pi/(16s^2)   max|Im A|  dE(mc^2)  t_perp/t_MT")
    p = np.linspace(-40, 40, 200001)
    packet = {}
    for sig in [0.5, 1.0, 2.0, 5.0, 10.0]:
        sp = 1 / (2 * sig)
        g2 = np.exp(-p**2 / (2 * sp**2)); g2 /= np.trapezoid(g2, p)
        Ep = np.sqrt(1 + p**2)

        def A(t):
            return np.trapezoid(g2 * (np.cos(Ep * t) - 1j * (p / Ep) * np.sin(Ep * t)), p)
        ts = np.linspace(0.3, 0.7, 801) * Tt
        Avals = np.array([A(t) for t in ts])
        absA = np.abs(Avals)
        imax = np.max(np.abs(Avals.imag))                # vanishes: p/E_p is odd, g^2 even
        k = np.argmax(Avals.real < 0)                    # first sign change of the (real) overlap
        t0 = brentq(lambda t: A(t).real, ts[k - 1], ts[k], xtol=1e-14)
        A_half = A(Tt / 2).real
        dE = np.sqrt(np.trapezoid(g2 * Ep**2, p))        # <H> = <p> = 0, <H^2> = <E_p^2>
        t_MT = np.pi / (2 * dE)                          # Mandelstam-Tamm bound for this packet
        A0 = abs(A(t0))
        packet[sig] = (ts, absA, t0, A0)
        print(f"     {sig:5.1f}   {t0/Tt:.6f}      {A0:.1e}   {A_half:+.4e}  {-np.pi/(16*sig**2):+.4e}"
              f"   {imax:.0e}   {dE:.5f}   {t0/t_MT:.6f}")
    print("     note: the 1-particle Dirac spectrum is unbounded below, so ML has no finite E0 here;"
          " only MT applies.")

    # ---------------- (d) rotation angle as the 'time' ----------------
    # Two interferometer arms |1>,|2>; arm 2 is rotated by phi about z.  Generator G = |2><2| (x) J_z.
    # state (|1>+|2>)/sqrt2 (x) |s>.  A(phi) = (1 + <s|exp(-i phi J_z)|s>)/2.
    print("\n  (d) rotation-angle speed limit: arm 2 of an interferometer turned by phi (generator J_z)")
    phis = np.linspace(0, 4 * np.pi, 4001)
    rot = {}
    for label, s_state, Gvals, Gw in [
        ("spin 1/2 along axis (m=+1/2)", "z", [0.0, 0.5], [0.5, 0.5]),
        ("spin 1/2 perpendicular (along x)", "x", [0.0, 0.5, -0.5], [0.5, 0.25, 0.25]),
        ("integer spin 1, m=+1", "z1", [0.0, 1.0], [0.5, 0.5]),
    ]:
        A = np.array([np.sum(np.array(Gw) * np.exp(-1j * np.array(Gvals) * ph)) for ph in phis])
        F = np.abs(A) ** 2
        Gw_ = np.array(Gw); Gv_ = np.array(Gvals)
        mean = Gw_ @ Gv_; dG = np.sqrt(Gw_ @ Gv_**2 - mean**2); Gmin = Gv_.min()
        phi_MT = np.pi / (2 * dG); phi_ML = np.pi / (2 * (mean - Gmin))
        phi0, Fz = first_zero(Gw, Gvals, 4 * np.pi, n=40001)
        rot[label] = (F, phi_MT, phi_ML, phi0)
        s = f"{phi0/np.pi:.6f} pi" if phi0 is not None else f"never (min F = {F.min():.3f})"
        print(f"     {label:34s} dJ = {dG:.4f} hbar  first orthogonal at {s:14s}"
              f"  MT bound {phi_MT/np.pi:.4f} pi  ML bound {phi_ML/np.pi:.4f} pi")
    print("     -> one full turn (2 pi) is a 100% change exactly when half-integer angular momentum is turned"
          " against an unturned reference;\n        the spin-along-axis case saturates both bounds (spread hbar/4)."
          " Integer spin: a full turn changes nothing.")

    # unpolarised neutrons (as in Rauch et al. 1975): rho = 1/2 (|path+><path+| x |up><up| + ... |down><down|)
    # full 4x4 density matrix, Uhlmann fidelity, and the quantum-Fisher-information (Bures) version of MT
    from scipy.linalg import sqrtm, expm
    path = np.array([1, 1]) / np.sqrt(2)
    rho = 0.5 * (np.kron(np.outer(path, path), np.diag([1.0, 0.0])) + np.kron(np.outer(path, path), np.diag([0.0, 1.0])))
    G = np.kron(np.diag([0.0, 1.0]), np.diag([0.5, -0.5]))         # J_z acts only in arm 2 (hbar = 1)
    lam, V = np.linalg.eigh(rho)
    FQ = sum(2 * (lam[i] - lam[j])**2 / (lam[i] + lam[j]) * abs(V[:, i].conj() @ G @ V[:, j])**2
             for i in range(4) for j in range(4) if lam[i] + lam[j] > 1e-12)
    dG_mix = np.sqrt(np.trace(rho @ G @ G).real - np.trace(rho @ G).real**2)
    sr = sqrtm(rho)
    worst = np.inf
    for ph in np.linspace(0.01, 2 * np.pi, 400):
        U = expm(-1j * ph * G)
        Fu = np.real(np.trace(sqrtm(sr @ U @ rho @ U.conj().T @ sr))) ** 2
        Lb = np.arccos(np.sqrt(min(Fu, 1.0)))
        worst = min(worst, ph * np.sqrt(FQ) / 2 / Lb)
    U = expm(-1j * 2 * np.pi * G)
    F2pi = np.real(np.trace(sqrtm(sr @ U @ rho @ U.conj().T @ sr))) ** 2
    print(f"     unpolarised spin 1/2 (Rauch 1975 setup): Uhlmann F at one full turn = {abs(F2pi):.1e};"
          f" sqrt(F_Q)/2 = {np.sqrt(FQ)/2:.4f} hbar vs plain dJ = {dG_mix:.4f} hbar;"
          f" min over phi of [phi*sqrt(F_Q)/2] / Bures angle = {worst:.6f} (1 = saturated at every angle)")

    # ---------------- (e) uniform N-level ring clock ----------------
    print("\n  (e) uniform N-level 'ring clock' (levels 0..N-1, spacing D), mean energy E above ground:")
    print("      N      tick*E/(pi hbar)   (N-1)/N    numeric first-zero check")
    for N in [2, 3, 4, 8, 16, 64, 256]:
        D = 1.0; En = D * np.arange(N); w = np.full(N, 1 / N)
        Ebar = w @ En
        tick_exact = 2 * np.pi / (N * D)
        tz, _ = first_zero(w, En, 1.5 * tick_exact, n=40001)
        print(f"     {N:4d}      {tick_exact*Ebar/np.pi:.6f}        {(N-1)/N:.6f}    {tz*Ebar/np.pi:.6f}")
    print("     -> tick time -> pi*hbar/E: the pi-ring trip time is ML's long-run step h/(2E).")

    # ---------------- figure ----------------
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.8))
    ax = axs[0]
    t = np.linspace(0, 2 * Tt, 2001)
    styles = [("(a) eigenstate |E=mc^2>", SERIES[3], "-"), ("(b) 50/50 {vacuum 0, ring mc^2}", SERIES[0], "-"),
              ("(c) ZB 50/50 {-mc^2, +mc^2}", SERIES[1], "-")]
    for name, col, ls in styles:
        w, En = cases[name]
        ax.plot(t / Tt, np.abs(survival(w, En, t)) ** 2, color=col, ls=ls, label=name)
    ts, absA, tmin, Amin = packet[2.0]
    ax.plot(ts / Tt, absA**2, color=SERIES[2], ls="--", lw=1.4, label="(c') Dirac packet, width 2 hbar/mc")
    ax.axvline(0.5, color=INK2, lw=0.8, ls=":")
    ax.axvline(1.0, color=INK2, lw=0.8, ls=":")
    ax.text(0.51, 1.06, "MT = ML limit for (c)", fontsize=7, color=INK2)
    ax.text(1.01, 0.93, "MT = ML limit for (b)", fontsize=7, color=INK2)
    ax.set_xlabel("time / pi-ring trip time  (T_trip = pi hbar / mc^2)")
    ax.set_ylabel("fidelity |<start|now>|^2")
    ax.set_title("The pi ring in time: which state changes 100%?")
    ax.set_ylim(-0.03, 1.12)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7)

    ax = axs[1]
    for (label, (F, phi_MT, phi_ML, phi0)), col in zip(rot.items(), [SERIES[0], SERIES[1], SERIES[3]]):
        ax.plot(phis / (2 * np.pi), F, color=col, label=label)
    ax.axvline(1.0, color=INK2, lw=0.8, ls=":")
    ax.text(1.02, 1.04, "one full turn = MT = ML limit (spin 1/2 along axis)", fontsize=7, color=INK2)
    ax.set_xlabel("rotation of arm 2 / full turns  (phi / 2 pi)")
    ax.set_ylabel("fidelity |<start|now>|^2")
    ax.set_title("The pi ring in angle: a full turn as a 100% change")
    ax.set_ylim(-0.03, 1.12)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7)
    fig.tight_layout()
    save(fig, "k4/h6_ring.png")


if __name__ == "__main__":
    main()
