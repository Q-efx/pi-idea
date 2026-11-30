"""K4.sa1 / H5 task 6: open qubit dynamics (Lindblad, qutip) and open-system speed limits.

hbar = 1, rates in units of the Rabi frequency Omega (or gamma for pure decay).
Basis: e = basis(2,0) (sigma_z = +1, excited), g = basis(2,1); sigmam(): e -> g.
Fidelity with the (pure) initial state: F(t) = <psi0|rho_t|psi0>; Bures angle L = arccos sqrt(F).

Cases
 (a) amplitude damping from e, L = sqrt(gamma) sigma_-: 100% change only as t -> infinity.
 (b) Rabi drive H = (Omega/2) sigma_x from g, plus dephasing L = sqrt(gamma_phi/2) sigma_z
     (coherences decay at rate gamma_phi) and/or decay L = sqrt(gamma) sigma_-.
 (b') drive from e plus decay towards g (dissipation "helping" the change).
Bounds tested (initial state pure):
 DL-op  : Deffner & Lutz, PRL 111, 010402 (2013), Eq. (16):
          tau >= sin^2 L(tau) / Lambda_tau^op,  Lambda_tau^op = (1/tau) int_0^tau ||rho_dot_t||_op dt
          i.e.  1 - F(tau) <= int_0^tau ||rho_dot_t||_op dt.  (also the trace-norm version)
 dC     : del Campo, Egusquiza, Plenio, Huelga, PRL 110, 050403 (2013) (arXiv:1209.1737, Eq. 8):
          tau >= |f(tau) - 1| tr(rho0^2) / sqrt(tr[(L^dag rho0)^2]),  f = tr(rho0 rho_t)/tr(rho0^2)
          (time-independent Lindbladian; for pure rho0, f = F).
Run: .venv/bin/python experiments/k4/sa1_open.py
"""
import sys
from pathlib import Path

import numpy as np
import qutip as qt
from scipy.integrate import cumulative_trapezoid

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import matplotlib.pyplot as plt  # noqa: E402

from common import SERIES, save, style  # noqa: E402

E_ = qt.basis(2, 0)
G_ = qt.basis(2, 1)
SM = qt.sigmam()
OPTS = {"atol": 1e-12, "rtol": 1e-10, "nsteps": 100000}
HP = 0.5 * np.pi


def evolve(H, psi0, c_ops, T, n=8001):
    t = np.linspace(0, T, n)
    rho0 = qt.ket2dm(psi0)
    res = qt.mesolve(H, rho0, t, c_ops, options=OPTS)
    L = qt.liouvillian(H, c_ops)
    F, nop, ntr = [], [], []
    for r in res.states:
        F.append(qt.expect(rho0, r))
        rd = qt.vector_to_operator(L * qt.operator_to_vector(r))
        ev = np.linalg.eigvalsh(rd.full())
        nop.append(np.max(np.abs(ev)))
        ntr.append(np.sum(np.abs(ev)))
    F = np.real(np.array(F))
    Iop = cumulative_trapezoid(nop, t, initial=0.0)
    Itr = cumulative_trapezoid(ntr, t, initial=0.0)
    # del Campo: || L^dag(rho0) ||_HS with L^dag(X) = i[H,X] + sum c^dag X c - 1/2 {c^dag c, X}
    X = rho0.full()
    Hm = H.full()
    Ld = 1j * (Hm @ X - X @ Hm)
    for c in c_ops:
        cm = c.full()
        cd = cm.conj().T
        Ld += cd @ X @ cm - 0.5 * (cd @ cm @ X + X @ cd @ cm)
    vdc = np.sqrt(np.real(np.trace(Ld @ Ld)))
    return t, F, Iop, Itr, vdc


def first_cross(t, F, Fs):
    idx = np.nonzero(F <= Fs)[0]
    if len(idx) == 0:
        return None
    j = idx[0]
    if j == 0:
        return 0.0
    return t[j - 1] + (Fs - F[j - 1]) * (t[j] - t[j - 1]) / (F[j] - F[j - 1])


def first_min(t, F):
    """First local minimum of F (the first 'dip'), refined by a parabola through 3 points."""
    d = np.diff(F)
    idx = np.nonzero((d[:-1] < 0) & (d[1:] >= 0))[0]
    j = (idx[0] + 1) if len(idx) else int(np.argmin(F))
    if 0 < j < len(t) - 1:
        y0, y1, y2 = F[j - 1], F[j], F[j + 1]
        den = y0 - 2 * y1 + y2
        off = 0.5 * (y0 - y2) / den if den > 0 else 0.0
        h = t[1] - t[0]
        return t[j] + off * h, y1 - 0.25 * (y0 - y2) * off
    return t[j], F[j]


def ratios_at(t, F, Iop, Itr, vdc, tau):
    """tau_QSL / tau for DL-op, DL-tr and del Campo at time tau."""
    Ft = np.interp(tau, t, F)
    io = np.interp(tau, t, Iop)
    it = np.interp(tau, t, Itr)
    s2 = 1 - Ft
    return s2 / io, s2 / it, (s2 / vdc) / tau


def case_a():
    print("=== (a) amplitude damping from |e>, gamma = 1 ===")
    H = 0 * qt.sigmaz()
    t, F, Iop, Itr, vdc = evolve(H, E_, [SM], 12.0)
    print(f"  max |F - exp(-t)| = {np.max(np.abs(F - np.exp(-t))):.1e};  F(12) = {F[-1]:.2e} > 0 (never 0)")
    print(f"  ||L^dag rho0||_HS = {vdc:.6f} (expected gamma = 1)")
    print(f"  {'F*':>6} {'tau':>8} {'DL-op':>8} {'DL-tr':>8} {'dC':>8}   (tau_QSL/tau; <= 1 means the bound holds)")
    rows = []
    for Fs in [0.9, 0.5, 0.1, 0.01, 0.001]:
        tau = first_cross(t, F, Fs)
        r = ratios_at(t, F, Iop, Itr, vdc, tau)
        rows.append((Fs, tau) + r)
        print(f"  {Fs:6g} {tau:8.4f} {r[0]:8.5f} {r[1]:8.5f} {r[2]:8.5f}   (dC predicted {(1 - Fs) / np.log(1 / Fs):.5f})")
    return (t, F, Iop, Itr, vdc), rows


def case_b():
    print("\n=== (b) Rabi drive H = (Omega/2) sigma_x from |g>, Omega = 1 ===")
    H = 0.5 * qt.sigmax()
    out = {}
    print(f"  {'noise':>22} {'F_min(1st dip)':>14} {'t_dip':>7} {'tau(0.1)':>9} {'/tau_U':>7} {'tau(0.01)':>9}"
          f" {'/tau_U':>7} | DL-op  DL-tr  dC  at tau(0.1)")
    tauU = {Fs: 2 * np.arccos(np.sqrt(Fs)) for Fs in [0.1, 0.01]}
    cases = [("unitary", []),
             ("dephasing 0.05", [np.sqrt(0.05 / 2) * qt.sigmaz()]),
             ("dephasing 0.1", [np.sqrt(0.1 / 2) * qt.sigmaz()]),
             ("dephasing 0.3", [np.sqrt(0.3 / 2) * qt.sigmaz()]),
             ("dephasing 1.0", [np.sqrt(1.0 / 2) * qt.sigmaz()]),
             ("decay 0.1", [np.sqrt(0.1) * SM]),
             ("decay 0.3", [np.sqrt(0.3) * SM]),
             ("decay 1.0", [np.sqrt(1.0) * SM]),
             ("deph 0.1 + decay 0.1", [np.sqrt(0.05) * qt.sigmaz(), np.sqrt(0.1) * SM])]
    for name, cops in cases:
        t, F, Iop, Itr, vdc = evolve(H, G_, cops, 3 * np.pi, n=12001)
        tdip, Fdip = first_min(t, F)
        taus = {Fs: first_cross(t, F, Fs) for Fs in [0.1, 0.01]}
        cells = []
        for Fs in [0.1, 0.01]:
            if taus[Fs] is None:
                cells.append(f"{'never':>9} {'-':>7}")
            else:
                cells.append(f"{taus[Fs]:9.4f} {taus[Fs] / tauU[Fs]:7.4f}")
        if taus[0.1] is not None:
            r = ratios_at(t, F, Iop, Itr, vdc, taus[0.1])
            rs = f"{r[0]:.3f}  {r[1]:.3f}  {r[2]:.3f}"
        else:
            rs = "-"
        print(f"  {name:>22} {Fdip:14.6f} {tdip:7.4f} " + " ".join(cells) + f" | {rs}")
        out[name] = (t, F, Iop, Itr, vdc)
    print("  check over every time 0 < tau <= 3pi: max tau_QSL/tau (must be <= 1)")
    for name, (t, F, Iop, Itr, vdc) in out.items():
        m = t > 1e-3
        print(f"    {name:>22}: DL-op {np.max((1 - F[m]) / Iop[m]):.6f}   DL-tr {np.max((1 - F[m]) / Itr[m]):.6f}"
              f"   dC {np.max((1 - F[m]) / vdc / t[m]):.6f}")
    print(f"  unitary pi-pulse: tau_perp = pi/Omega = {np.pi:.4f}; DL-op ratio there should be 2/pi = {2 / np.pi:.4f}")
    t, F, Iop, Itr, vdc = out["unitary"]
    r = ratios_at(t, F, Iop, Itr, vdc, np.pi)
    print(f"    measured DL-op {r[0]:.5f}, DL-tr {r[1]:.5f} (expect 1/pi = {1 / np.pi:.5f}), dC {r[2]:.5f}"
          f" (expect 1/(sqrt2*pi/2) = {1 / (np.sqrt(2) * np.pi / 2):.5f})")
    # scan of the first-dip fidelity vs dephasing rate
    print("\n  scan: first-dip fidelity vs gamma_phi/Omega (dephasing only), vs approx (1 - exp(-pi g/(2 Omega)))/2")
    scan = []
    for gphi in [0.0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0]:
        cops = [np.sqrt(gphi / 2) * qt.sigmaz()] if gphi > 0 else []
        t, F, Iop, Itr, vdc = evolve(H, G_, cops, 2.5 * np.pi, n=8001)
        tdip, Fdip = first_min(t, F)
        tau01 = first_cross(t, F, 0.1)
        approx = 0.5 * (1 - np.exp(-np.pi * gphi / 2))
        nodip = tdip > 0.98 * t[-1]       # no interior minimum: overdamped, F -> 1/2 monotonically
        scan.append((gphi, 0.5 if nodip else Fdip, tdip, tau01, nodip))
        note = "  (no dip: gamma_phi >= 2 Omega, F decreases monotonically to 1/2)" if nodip else ""
        print(f"    g/Omega={gphi:5.2f}: F_dip={Fdip:.5f} (approx {approx:.5f})  t_dip*Omega={tdip:.4f}"
              f"  tau(0.1)/tau_U={'never' if tau01 is None else f'{tau01 / tauU[0.1]:.4f}'}{note}")
    return out, scan


def case_bprime():
    print("\n=== (b') drive from |e> with decay towards |g> (dissipation helping) ===")
    H = 0.5 * qt.sigmax()
    for gam in [0.0, 0.3, 1.0, 3.0]:
        cops = [np.sqrt(gam) * SM] if gam > 0 else []
        t, F, Iop, Itr, vdc = evolve(H, E_, cops, 6 * np.pi, n=12001)
        tdip, Fdip = first_min(t, F)
        tau01 = first_cross(t, F, 0.1)
        r = ratios_at(t, F, Iop, Itr, vdc, tau01) if tau01 is not None else (np.nan,) * 3
        print(f"  gamma/Omega={gam:3.1f}: F_dip={Fdip:.6f} at t*Omega={tdip:.4f};  min F over 6pi = {F.min():.6f};"
              f"  tau(0.1)={tau01 if tau01 is None else round(tau01, 4)}  DL-op {r[0]:.3f}  dC {r[2]:.3f}")


def figure(a_data, b_out, scan):
    style()
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.5))
    ax = axes[0]
    for (name, col) in [("unitary", "#191919"), ("dephasing 0.1", SERIES[0]), ("dephasing 0.3", SERIES[2]),
                        ("dephasing 1.0", SERIES[3]), ("decay 0.3", SERIES[1]), ("decay 1.0", SERIES[4])]:
        t, F = b_out[name][0], b_out[name][1]
        L = np.arccos(np.sqrt(np.clip(F, 0, 1)))
        lab = "unitary π-pulse" if name == "unitary" else name.replace("dephasing", "dephasing γφ/Ω =").replace(
            "decay", "decay γ/Ω =")
        ax.plot(t, L, color=col, lw=2.2 if name == "unitary" else 1.5, label=lab)
    ax.set_xticks([0, HP, np.pi, 1.5 * np.pi, 2 * np.pi, 2.5 * np.pi, 3 * np.pi])
    ax.set_xticklabels(["0", "π/2", "π", "3π/2", "2π", "5π/2", "3π"])
    ax.set_yticks([0, np.pi / 8, np.pi / 4, 3 * np.pi / 8, HP])
    ax.set_yticklabels(["0", "π/8", "π/4", "3π/8", "π/2"])
    ax.set_ylim(0, 2.3)
    ax.set_xlabel("Ω·t   (Rabi phase; π = full flip)")
    ax.set_ylabel("Bures angle L = arccos√⟨g|ρ_t|g⟩")
    ax.set_title("driven qubit: noise removes the 100% point")
    ax.legend(loc="upper center", fontsize=7, ncol=2)
    ax = axes[1]
    g = np.array([s[0] for s in scan])
    nd = np.array([s[4] for s in scan])
    Fd = np.array([s[1] for s in scan])
    ax.plot(g[~nd], Fd[~nd], "o-", color=SERIES[0], label="first-dip fidelity F_min (numerics)")
    if nd.any():
        ax.scatter(g[nd], Fd[nd], s=40, facecolor="white", edgecolor=SERIES[0], zorder=4,
                   label="γφ ≥ 2Ω: no dip, F → 1/2 only as t → ∞")
    ax.axhline(0.5, color="#666666", lw=0.8, ls=":")
    ax.text(0.02, 0.51, "fully mixed limit: only 50% change", fontsize=7.5, color="#666666")
    gg = np.linspace(0, 2, 200)
    ax.plot(gg, 0.5 * (1 - np.exp(-np.pi * gg / 2)), "--", color=SERIES[1],
            label="weak-noise estimate (1 − e^(−πγφ/2Ω))/2")
    ax.set_xlabel("dephasing rate γφ / Ω")
    ax.set_ylabel("smallest fidelity in the first dip")
    ax.set_title("how far from 100% change")
    ax.set_ylim(0, 0.55)
    ax.legend(loc="lower right", fontsize=7.5)
    ax = axes[2]
    t, F, Iop, Itr, vdc = a_data
    m = (t > 0.02)
    s2 = 1 - F[m]
    ax.plot(t[m], s2 / Iop[m], color=SERIES[0], lw=2, label="amplitude damping: Deffner–Lutz (op norm)")
    ax.plot(t[m], s2 / vdc / t[m], color=SERIES[0], lw=1.5, ls="--", label="amplitude damping: del Campo et al.")
    tb, Fb, Iob, Itb, vdcb = b_out["unitary"]
    mb = (tb > 0.02) & (tb <= np.pi)
    ax.plot(tb[mb], (1 - Fb[mb]) / Iob[mb], color=SERIES[1], lw=2, label="unitary Rabi: Deffner–Lutz (op norm)")
    tb, Fb, Iob, Itb, vdcb = b_out["dephasing 0.3"]
    tau_end = tb[np.argmin(Fb[tb < 1.5 * np.pi])]
    mb = (tb > 0.02) & (tb <= tau_end)
    ax.plot(tb[mb], (1 - Fb[mb]) / Iob[mb], color=SERIES[2], lw=2, label="Rabi + dephasing 0.3: Deffner–Lutz (op)")
    ax.axhline(1.0, color="#191919", lw=1.0, ls=":", label="τ_QSL = τ (bound saturated)")
    ax.set_xlabel("elapsed time τ   (units 1/γ resp. 1/Ω)")
    ax.set_ylabel("τ_QSL / τ   (≤ 1: bound holds)")
    ax.set_title("open-system bounds: hold; DL tight only for decay")
    ax.set_xlim(0, 6)
    ax.set_ylim(0, 1.1)
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.86), fontsize=7)
    fig.tight_layout()
    save(fig, "k4/sa1_open.png")


if __name__ == "__main__":
    a_data, _ = case_a()
    b_out, scan = case_b()
    case_bprime()
    figure(a_data, b_out, scan)
