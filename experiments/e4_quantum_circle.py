"""E4 - The quantum version: the circle is real here.

A particle in a box, in a mix of its three lowest energy states:
    psi(x,t) = sum_n c_n * phi_n(x) * exp(-i E_n t / hbar)
  * every term is a pointer going round a circle at angular speed E_n/hbar
    -> energy IS a rotation speed (E = hbar*omega); time runs on, the angle wraps
  * the total probability is 100% at every instant (unitarity)
  * the probability inside a sub-region (our 'cube') changes - by exactly the
    probability current through its edge (the same ledger as E3)
  * shifting ALL energies by a constant changes nothing observable:
    only energy DIFFERENCES matter (the same reason vacuum energy is only
    seen through differences, e.g. the Casimir effect)
Units: hbar = m = box length = 1, so E_n = n^2 pi^2 / 2.
"""
import numpy as np

from common import INK2, SERIES, save, style
import matplotlib.pyplot as plt

ns = np.array([1, 2, 3])
c_n = np.array([0.72, 0.55, 0.42]); c_n = c_n / np.linalg.norm(c_n)
E_n = ns**2 * np.pi**2 / 2
a = 1 / 3                                  # the 'cube' is the region 0 <= x <= a


def psi(x, t, shift=0.0):
    ph = np.exp(-1j * np.outer(t, E_n + shift))                 # (T, 3)
    phi = np.sqrt(2) * np.sin(np.outer(ns, x) * np.pi)          # (3, X)
    return (ph * c_n) @ phi


def dpsi_dx(x, t):
    ph = np.exp(-1j * np.outer(t, E_n))
    dphi = np.sqrt(2) * (ns[:, None] * np.pi) * np.cos(np.outer(ns, x) * np.pi)
    return (ph * c_n) @ dphi


def main():
    style()
    print("=" * 78)
    print("E4  Quantum circle: particle in a box (hbar = m = L = 1)")
    print("=" * 78)
    x = np.linspace(0, 1, 3001)
    dx = x[1] - x[0]
    T_beat = 2 * np.pi / (E_n[1] - E_n[0])
    t = np.linspace(0, 2 * T_beat, 6001)
    P = np.abs(psi(x, t))**2
    norm = np.trapezoid(P, x, axis=1)
    inside = x <= a
    P_in = np.trapezoid(P[:, inside], x[inside], axis=1)
    ps, dps = psi(np.array([a]), t)[:, 0], dpsi_dx(np.array([a]), t)[:, 0]
    J = np.imag(np.conj(ps) * dps)                               # probability current at x = a
    out = np.concatenate([[0], np.cumsum(0.5 * (J[1:] + J[:-1]) * np.diff(t))])

    print(f"  energy shares |c_n|^2 = {np.round(c_n**2, 3)} (sum {np.sum(c_n**2):.12f}), never change")
    print(f"  total probability: min {norm.min():.9f}  max {norm.max():.9f}  -> 100% always")
    print(f"  probability inside the 'cube' [0, 1/3]: from {100*P_in.min():.1f}% to {100*P_in.max():.1f}%")
    print(f"  ledger: inside + flowed out - start = {np.max(np.abs(P_in + out - P_in[0])):.1e}")
    P_shift = np.abs(psi(x, t[::50], shift=1000.0))**2
    print(f"  add +1000 to every energy: max change in |psi|^2 = {np.max(np.abs(P_shift - P[::50])):.1e}")
    print("    -> absolute energy is invisible; only differences E_m - E_n show up:")
    T_rev = 2 * np.pi / E_n[0]
    t2 = np.array([0.1, 0.1 + T_rev])
    rev = np.max(np.abs(np.abs(psi(x, t2[:1]))**2 - np.abs(psi(x, t2[1:]))**2))
    print(f"       sloshing frequencies (E_m-E_n)/2pi; the whole pattern repeats every")
    print(f"       4/pi = {T_rev:.4f} (checked: max difference {rev:.1e}); 'beat period' = 2pi/(E2-E1) = {T_beat:.4f}")
    print("  harmonic oscillator ground state: E0 = hbar*w/2, its circle in phase space")
    print("    encloses area 2*pi*E0/w = pi*hbar  -> even the 'empty' state fills an area pi.")

    fig, axs = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [1, 1.25, 1.25]})
    ax = axs[0]
    th = np.linspace(0, 2 * np.pi, 200)
    tk = 0.13 * T_beat
    for k, (cn, En) in enumerate(zip(c_n, E_n)):
        ax.plot(cn * np.cos(th), cn * np.sin(th), color=SERIES[k], lw=1.2,
                label=f"state n={k+1}: share {100*cn**2:.0f}%, turns {En/E_n[0]:.0f}× as fast")
        z = cn * np.exp(-1j * En * tk)
        ax.annotate("", (z.real, z.imag), (0, 0),
                    arrowprops=dict(arrowstyle="-|>", color=SERIES[k], lw=2.0))
    ax.set_aspect("equal"); ax.set_xlim(-0.8, 0.8); ax.set_ylim(-0.8, 0.8)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15))
    ax.set_xlabel("real part"); ax.set_ylabel("imaginary part")
    ax.set_title("Each energy = a pointer on a circle")

    ax = axs[1]
    for k, frac in enumerate([0.0, 0.33, 0.66]):
        i = int(frac * T_beat / (t[1] - t[0]))
        ax.plot(x, P[i], color=SERIES[k], lw=1.8, label=f"t = {frac:.2f} × beat period")
    ax.axvspan(0, a, color="#e7e7e7", alpha=0.6, lw=0)
    ax.set_ylim(0, P.max() * 1.12)
    ax.text(a / 2, P.max() * 1.06, "the 'cube'", ha="center", color=INK2, fontsize=8)
    ax.set_xlabel("position in the box"); ax.set_ylabel("probability density")
    ax.set_title("Probability sloshes around…")
    ax.legend(loc="upper right")

    ax = axs[2]
    ax.stackplot(t / T_beat, 100 * P_in, 100 * out, 100 * (norm - P_in - out),
                 colors=[SERIES[0], SERIES[2], "#e7e7e7"], edgecolor="#ffffff", linewidth=0.6,
                 labels=["inside the 'cube'", "net flowed out of it", "was elsewhere from the start"])
    ax.set_xlim(0, 2); ax.set_ylim(0, 100)
    ax.set_xlabel("time (beat periods)"); ax.set_ylabel("probability (%)")
    ax.set_title("…but the total is 100% at every instant")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2)
    fig.tight_layout()
    save(fig, "e4_quantum_circle.png")


if __name__ == "__main__":
    main()
