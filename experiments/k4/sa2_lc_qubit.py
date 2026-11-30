"""K4.sa2 - H2 parts 1 and 2: the LC circuit as a qubit, and as a coherent state.

Part 1 (classical LC <-> two-level map)
    X = q/sqrt(2C), Y = i*sqrt(L/2)   (both in sqrt(J)),  X^2 + Y^2 = E
    dX/dt = w*Y,  dY/dt = -w*X        (w = 1/sqrt(LC))
    => v = (X, Y)/sqrt(E) obeys  i*hb*dv/dt = H v  with  H = -hb*w*sigma_y
    for ANY constant hb with units J*s (it cancels): levels -+hb*w, splitting 2*hb*w.
    Survival |<v0|v(t)>|^2 = cos^2(w t) = E_C/E = cos^2(dE_split*t/(2hb)).

Part 2 (the same circuit as a quantum coherent state |alpha>, nbar = E/(hbar w))
    F(t) = |<alpha|alpha e^{-iwt}>|^2 = exp(-2 nbar (1 - cos wt)) = exp(-4 nbar sin^2(wt/2))
    Delta E = hbar w sqrt(nbar);  MT time  pi/(2 w sqrt(nbar));  classical "100% moved" at T/4.

Run from the project root:  .venv/bin/python experiments/k4/sa2_lc_qubit.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from common import INK2, SERIES, hbar, h, save, style

import matplotlib.pyplot as plt

# ---------------- the E2 circuit ----------------
f = 50.0
w = 2 * np.pi * f
T = 1 / f
Lh = 1.0
C = 1 / (Lh * w**2)
U0 = 325.0
E = 0.5 * C * U0**2
q0 = C * U0

sy = np.array([[0, -1j], [1j, 0]])
sz = np.array([[1, 0], [0, -1]], dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)


def leapfrog(q, i, dt, n):
    out = np.empty((n + 1, 2)); out[0] = q, i
    a = lambda q: -q / (Lh * C)
    for k in range(n):
        ih = i + 0.5 * dt * a(q)
        q = q + dt * ih
        i = ih + 0.5 * dt * a(q)
        out[k + 1] = q, i
    return out


def part1():
    print("=" * 78)
    print("Part 1: LC circuit <-> qubit")
    print("=" * 78)
    print(f"  L = {Lh} H, C = {C*1e6:.4f} uF, U0 = {U0} V, E = {E:.6f} J, w = {w:.4f} rad/s, T/4 = {T/4*1e3:.3f} ms")
    # classical: symplectic integration, 20000 steps per period, 1 period
    nper = 20000
    dt = T / nper
    traj = leapfrog(q0, 0.0, dt, nper)
    t = np.arange(nper + 1) * dt
    X = traj[:, 0] / np.sqrt(2 * C)
    Y = traj[:, 1] * np.sqrt(Lh / 2)
    EC_share = X**2 / (X**2 + Y**2)
    # check the linear equation numerically: finite-difference dv/dt vs w*J v
    v = np.column_stack([X, Y]) / np.sqrt(E)
    dv = np.gradient(v, dt, axis=0)
    Jv = w * np.column_stack([v[:, 1], -v[:, 0]])
    print(f"  max |dv/dt - w(Y,-X)|/w (finite diff, interior) = {np.max(np.abs(dv[2:-2]-Jv[2:-2]))/w:.2e}")

    results = {}
    for label, hb in [("hbar (CODATA)", hbar), ("hb = 1 J s", 1.0), ("hb = E/w (own action J)", E / w)]:
        H = -hb * w * sy
        evals = np.linalg.eigvalsh(H)
        psi0 = np.array([1.0, 0.0], dtype=complex)
        Hm = (psi0.conj() @ H @ psi0).real
        dH = np.sqrt((psi0.conj() @ H @ H @ psi0).real - Hm**2)
        # evolve: psi(t) = expm(-i H t / hb) psi0
        psi = np.array([expm(-1j * H * tt / hb) @ psi0 for tt in t])
        surv = np.abs(psi @ psi0.conj())**2
        diff_EC = np.max(np.abs(surv - EC_share))
        diff_vec = np.max(np.abs(psi - v))  # complex amplitudes vs classical real vector
        t_MT = np.pi * hb / (2 * dH)
        t_ML = np.pi * hb / (2 * (Hm - evals.min()))
        split = evals.max() - evals.min()
        results[label] = (evals, split, dH, t_MT, t_ML, diff_EC, diff_vec, psi)
        print(f"  [{label}]  levels = {evals[0]:+.4e}, {evals[1]:+.4e} J; splitting = {split:.4e} J "
              f"= {split/(hb*w):.4f} hb*w; DeltaH = {dH/(hb*w):.4f} hb*w")
        print(f"      splitting/hb = {split/hb:.4f} rad/s = 2w ({split/hb/(2*np.pi):.2f} Hz: E2's flicker)")
        print(f"      max|qubit survival - E_C/E (leapfrog)| = {diff_EC:.2e};  max|psi(t) - (X,Y)/sqrt(E)| = {diff_vec:.2e}")
        print(f"      t_MT = pi hb/(2 DeltaH) = {t_MT*1e3:.6f} ms,  t_ML = pi hb/(2<H-E0>) = {t_ML*1e3:.6f} ms")

    # measured first zero of E_C (exact solution) and of the leapfrog share
    t_zero_exact = brentq(lambda tt: np.cos(w * tt), 0.1 * T, 0.4 * T)
    idx = np.where(np.diff(np.sign(X)) != 0)[0][0]
    t_zero_lf = t[idx] - X[idx] * (t[idx + 1] - t[idx]) / (X[idx + 1] - X[idx])
    print(f"  measured t_perp (E_C = 0): exact {t_zero_exact*1e3:.6f} ms, leapfrog {t_zero_lf*1e3:.6f} ms")
    print(f"  ratio t_perp / t_MT = {t_zero_lf / results['hbar (CODATA)'][3]:.6f}")

    # the three angles at full transfer
    tq = T / 4
    psi_q = expm(-1j * (-hbar * w * sy) * tq / hbar) @ np.array([1, 0], dtype=complex)
    b0 = np.array([(np.array([1, 0]) @ s @ np.array([1, 0])).real for s in (sx, sy, sz)])
    bq = np.array([(psi_q.conj() @ s @ psi_q).real for s in (sx, sy, sz)])
    bloch_angle = np.arccos(np.clip(b0 @ bq, -1, 1))
    fs_angle = np.arccos(abs(psi_q.conj() @ np.array([1, 0])))
    # relative phase between the two energy components
    ev, V = np.linalg.eigh(-hbar * w * sy)
    c0 = V.conj().T @ np.array([1, 0], dtype=complex)
    rel_phase = ((ev[1] - ev[0]) * tq / hbar)
    print(f"  at t = T/4: phase-space angle w t = {w*tq/np.pi:.4f} pi; FS angle = {fs_angle/np.pi:.4f} pi; "
          f"Bloch angle = {bloch_angle/np.pi:.4f} pi; relative phase of energy components = {rel_phase/np.pi:.4f} pi; "
          f"weights {np.abs(c0)**2}")
    return t, EC_share, results


def part2():
    print("=" * 78)
    print("Part 2: the same circuit as a quantum coherent state")
    print("=" * 78)
    nbar = E / (hbar * w) - 0.5      # E = hbar w (nbar + 1/2)
    dE = hbar * w * np.sqrt(nbar)
    print(f"  hbar w = {hbar*w:.4e} J;  nbar = E/(hbar w) - 1/2 = {nbar:.4e} quanta;  Delta E = hbar w sqrt(nbar) = {dE:.4e} J")
    print(f"  (dimension check: E/(hbar w) = J/(J s * 1/s) = 1;  Delta E in J)")
    t_MT = np.pi * hbar / (2 * dE)
    t_ML = np.pi * hbar / (2 * hbar * w * nbar)
    print(f"  MT orthogonality bound pi hbar/(2 Delta E) = pi/(2 w sqrt(nbar)) = {t_MT:.4e} s")
    print(f"  ML orthogonality bound pi hbar/(2 <E-E0>)  = pi/(2 w nbar)       = {t_ML:.4e} s")

    def t_at(F, nb):
        return (2 / w) * np.arcsin(np.sqrt(np.log(1 / F) / (4 * nb)))

    rows = []
    for F in [0.5, 1e-2, 1e-6, 1e-12]:
        tF = t_at(F, nbar)
        mt_F = hbar * np.arccos(np.sqrt(F)) / dE          # MT/Bhattacharyya bound for fidelity F
        rows.append((F, tF, mt_F))
        print(f"  F = {F:7.0e}: reached at t = {tF:.4e} s;  MT-fidelity bound hbar*arccos(sqrt F)/DeltaE = {mt_F:.4e} s "
              f"(ratio {tF/mt_F:.3f});  t*w*sqrt(nbar) = {tF*w*np.sqrt(nbar):.4f} vs sqrt(ln 1/F) = {np.sqrt(np.log(1/F)):.4f}")
    log10F_T4 = -2 * nbar / np.log(10)
    print(f"  at the classical full transfer t = T/4 = {T/4*1e3:.1f} ms: log10 F = -2 nbar/ln10 = {log10F_T4:.3e}")
    print(f"  T/4 / t(F=1e-2) = {(T/4)/t_at(1e-2, nbar):.3e};  sqrt(nbar) = {np.sqrt(nbar):.3e}")
    print(f"  minimum F over a cycle (at t = T/2): exp(-4 nbar) -> never exactly orthogonal")

    # small-nbar Fock-space check of the formula and of Delta E
    print("  Fock-space check (truncated basis, numpy):")
    from scipy.special import gammaln
    for nb in [1.0, 4.0, 25.0, 100.0]:
        N = int(nb + 12 * np.sqrt(nb) + 40)
        n = np.arange(N)
        alpha = np.sqrt(nb)
        logc = -nb / 2 + n * np.log(alpha) - 0.5 * gammaln(n + 1)
        cn = np.exp(logc)
        norm = np.sum(cn**2)
        En = hbar * w * (n + 0.5)
        p = cn**2 / norm
        dEn = np.sqrt(np.sum(p * En**2) - np.sum(p * En)**2)
        tt = np.linspace(0, T, 2001)
        A = np.array([np.sum(p * np.exp(-1j * En * x / hbar)) for x in tt])
        Fnum = np.abs(A)**2
        Fan = np.exp(-2 * nb * (1 - np.cos(w * tt)))
        print(f"    nbar = {nb:6.1f}: N = {N}, norm-1 = {norm-1:.1e}, DeltaE/(hbar w sqrt nbar) = {dEn/(hbar*w*np.sqrt(nb)):.6f}, "
              f"max|F_num - F_formula| = {np.max(np.abs(Fnum-Fan)):.1e}")
    return nbar, dE, t_MT, t_ML, rows


def figure(t, EC_share, res1, nbar, t_MT, rows):
    style()
    fig, axs = plt.subplots(1, 3, figsize=(15.5, 4.6))
    # (a) classical share vs qubit survival
    ax = axs[0]
    psi = res1["hbar (CODATA)"][7]
    surv = np.abs(psi[:, 0])**2
    ms = slice(None, None, 400)
    ax.plot(t * 1e3, surv * 100, color=SERIES[0], lw=2.0, label=r"qubit: $|\langle\psi_0|\psi(t)\rangle|^2$, $H=-\hbar\omega\sigma_y$")
    ax.plot(t[ms] * 1e3, EC_share[ms] * 100, "o", ms=4, color=SERIES[1], label=r"LC circuit: $E_C/E$ (leapfrog)")
    ax.axvline(T / 4 * 1e3, color=INK2, lw=0.8, ls="--")
    ax.text(T / 4 * 1e3 + 0.3, 55, "T/4 = 5 ms\n= MT time πħ/(2ΔE)\n= ML time", fontsize=8, color=INK2, va="center",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
    ax.set_xlabel("time t (ms)")
    ax.set_ylabel("share still 'in the start state' (%)")
    ax.set_title("Same curve: cos²(ωt) = cos²(ΔE_split·t/2ħ)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.36))

    # (b) which pi
    ax = axs[1]
    tt = np.linspace(0, T / 2, 801)
    ax.plot(tt * 1e3, w * tt / np.pi, color=SERIES[0], lw=2.0, label="LC phase-space angle ωt")
    fs = np.arccos(np.abs(np.cos(w * tt)))
    ax.plot(tt * 1e3, fs / np.pi, color=SERIES[2], lw=1.6, ls="--", label="Fubini–Study angle arccos|⟨ψ₀|ψ⟩|")
    ax.plot(tt * 1e3, 2 * w * tt / np.pi, color=SERIES[1], lw=2.0,
            label="Bloch rotation angle = relative phase of the\n±ħω components = split angle 2ωt")
    ax.axvline(T / 4 * 1e3, color=INK2, lw=0.8, ls=":")
    ax.axhline(1, color=INK2, lw=0.6, ls=":")
    ax.axhline(0.5, color=INK2, lw=0.6, ls=":")
    ax.set_xlabel("time t (ms)")
    ax.set_ylabel("angle (units of π)")
    ax.set_title("Which π: at full transfer (5 ms)\nquarter turn π/2 in phase space, π on the Bloch sphere")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.48))

    # (c) coherent state vs classical
    ax = axs[2]
    tl = np.logspace(-20, np.log10(1.25 * T / 4), 4000)
    oneminusF = -np.expm1(-4 * nbar * np.sin(w * tl / 2)**2)
    ax.semilogx(tl, oneminusF * 100, color=SERIES[0], lw=2.0, label=f"quantum state: 1 − |⟨α|α(t)⟩|²  (n̄ = {nbar:.1e})")
    ax.semilogx(tl, np.sin(w * tl)**2 * 100, color=SERIES[1], lw=2.0, label="classical: energy moved C→L, sin²(ωt)")
    ax.axvline(t_MT, color=SERIES[0], lw=0.8, ls="--")
    ax.annotate(f"MT bound π/(2ω√n̄) = {t_MT:.1e} s;\ndots: F = 1e-2, 1e-6", xy=(t_MT, 70), xytext=(1e-16, 70),
                fontsize=8, color=SERIES[0], va="center", arrowprops=dict(arrowstyle="->", color=SERIES[0], lw=0.8))
    ax.axvline(T / 4, color=SERIES[1], lw=0.8, ls="--")
    ax.annotate("T/4 = 5 ms", xy=(T / 4, 30), xytext=(1e-7, 30), fontsize=8, color=SERIES[1], va="center",
                arrowprops=dict(arrowstyle="->", color=SERIES[1], lw=0.8))
    for F, tF, _ in rows[1:3]:
        ax.plot([tF], [(1 - F) * 100], "o", color=SERIES[0], ms=4)
    ax.set_xlim(1e-20, 1.25 * T / 4)
    ax.set_xlabel("time t (s, log scale)")
    ax.set_ylabel("change (%)")
    ax.set_title("'100% different' depends on what you compare:\nquantum state ~1e-18 s, energy split 5 ms")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.36))
    fig.tight_layout()
    save(fig, "k4/sa2_lc_qubit.png")


def main():
    t, EC_share, res1 = part1()
    nbar, dE, t_MT, t_ML, rows = part2()
    figure(t, EC_share, res1, nbar, t_MT, rows)


if __name__ == "__main__":
    main()
