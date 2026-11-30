"""E2 - The energy circle: '100% always, only the forms change'.

An LC circuit (electric energy in the capacitor <-> magnetic energy in the coil)
at mains frequency 50 Hz. In rescaled coordinates
    X = q / sqrt(2C),   Y = i * sqrt(L/2)      ->  X^2 + Y^2 = E_total
the state is a point on a circle. Divide by E_total and it is the UNIT circle:
    (E_C/E) + (E_L/E) = cos^2(theta) + sin^2(theta) = 1  = 100%
The angle theta = omega*t runs on forever (time is not cyclic), but the point
wraps around the circle.

Checks:
  * the energy split repeats every half-turn  (period pi in theta, not 2*pi)
  * the area of the circle in phase space equals E * T   (units J*s = N*m*s)
  * a naive integrator (Euler) silently CREATES energy; a symplectic one keeps the circle
"""
import numpy as np

from common import INK2, SERIES, save, style

import matplotlib.pyplot as plt

f = 50.0                       # Hz, mains
omega = 2 * np.pi * f
T = 1 / f
Lh = 1.0                       # coil inductance [H]
C = 1 / (Lh * omega**2)        # capacitor [F]  (~10.1 uF)
U0 = 325.0                     # peak voltage of 230 V mains
q0, i0 = C * U0, 0.0
E0 = 0.5 * C * U0**2


def energies(q, i):
    return q**2 / (2 * C), 0.5 * Lh * i**2


def euler(q, i, dt, n):
    out = np.empty((n + 1, 2)); out[0] = q, i
    for k in range(n):
        q, i = q + i * dt, i - q / (Lh * C) * dt
        out[k + 1] = q, i
    return out


def leapfrog(q, i, dt, n):
    out = np.empty((n + 1, 2)); out[0] = q, i
    a = lambda q: -q / (Lh * C)
    for k in range(n):
        i_half = i + 0.5 * dt * a(q)
        q = q + dt * i_half
        i = i_half + 0.5 * dt * a(q)
        out[k + 1] = q, i
    return out


def main():
    style()
    print("=" * 78)
    print("E2  The energy circle (LC circuit at 50 Hz)")
    print("=" * 78)
    steps_per_T, periods = 200, 3
    dt = T / steps_per_T
    n = steps_per_T * periods
    t = np.arange(n + 1) * dt
    th = omega * t

    exact = np.column_stack([q0 * np.cos(th), -q0 * omega * np.sin(th)])
    eu = euler(q0, i0, dt, n)
    lf = leapfrog(q0, i0, dt, n)

    EC, EL = energies(*exact.T)
    share_C = EC / (EC + EL)
    print(f"  L = {Lh} H, C = {C*1e6:.3f} uF, E_total = {E0:.4f} J")
    print(f"  max |E_C/E + E_L/E - 1| (exact)        = {np.max(np.abs(share_C + EL/(EC+EL) - 1)):.1e}")

    # period of the energy split
    spec = np.abs(np.fft.rfft(share_C[:-1] - share_C[:-1].mean()))
    freqs = np.fft.rfftfreq(n, dt)
    f_share = freqs[np.argmax(spec)]
    print(f"  current/voltage repeat at f = {f:.0f} Hz (a full turn, 2*pi)")
    print(f"  the ENERGY SPLIT repeats at   {f_share:.0f} Hz (a half turn, pi)")
    print("    -> this is why a lamp on 50 Hz mains flickers at 100 Hz:")
    print("       p(t) = U0*I0*cos^2(wt) = (U0*I0/2)(1 + cos 2wt)")

    # phase-space area: canonical pair (q, Phi = L*i)
    q, i = exact[:steps_per_T + 1].T
    Phi = Lh * i
    area = 0.5 * abs(np.dot(q, np.roll(Phi, -1)) - np.dot(Phi, np.roll(q, -1)))
    print(f"  area of the phase-space circle  = {area:.6e} J*s")
    print(f"  E_total * T                     = {E0*T:.6e} J*s   (ratio {area/(E0*T):.5f})")
    print("    -> energy x time of one turn = area of the circle. Unit J*s = N*m*s.")
    print("       In quantum physics this area comes in steps of h = 6.626e-34 J*s.")

    Etot_eu = np.sum(energies(*eu.T), axis=0) / E0
    Etot_lf = np.sum(energies(*lf.T), axis=0) / E0
    print(f"  after {periods} turns: Euler total = {Etot_eu[-1]*100:.1f}%   "
          f"leapfrog total = {Etot_lf[-1]*100:.4f}% (max dev {np.max(np.abs(Etot_lf-1))*100:.3f}%)")

    # ---------- figure ----------
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [1, 1.5, 1.2]})
    ax = axs[0]
    sc = lambda s: (s[:, 0] / np.sqrt(2 * C) / np.sqrt(E0), s[:, 1] * np.sqrt(Lh / 2) / np.sqrt(E0))
    ax.plot(*sc(eu), color=SERIES[1], lw=1.2, label="naive Euler steps (spirals out)")
    ax.plot(*sc(lf), color=SERIES[0], lw=2.0, label="leapfrog steps (stays on circle)")
    ax.set_aspect("equal")
    ax.set_xlabel(r"$\sqrt{E_C/E_0}$  (electric share, signed)")
    ax.set_ylabel(r"$\sqrt{E_L/E_0}$  (magnetic share, signed)")
    ax.set_title("The state lives on a circle")
    ax.text(0, 0, "radius² = 100%", ha="center", va="center", color=INK2, fontsize=9)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.3))

    ax = axs[1]
    x = th / np.pi
    m = x <= 4
    ax.stackplot(x[m], share_C[m] * 100, (1 - share_C[m]) * 100,
                 colors=[SERIES[0], SERIES[1]], alpha=0.85, edgecolor="#ffffff", linewidth=0.8,
                 labels=["electric (capacitor)", "magnetic (coil)"])
    ax.set_xlim(0, 4); ax.set_ylim(0, 100)
    ax.set_xticks([0, 1, 2, 3, 4], ["0", "π", "2π", "3π", "4π"])
    ax.set_xlabel("phase angle θ = ωt  (keeps growing: time runs on)")
    ax.set_ylabel("share of total energy (%)")
    ax.set_title("Always 100% — the split repeats every π")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)

    ax = axs[2]
    ax.plot(t / T, Etot_eu * 100, color=SERIES[1], label="naive Euler")
    ax.plot(t / T, Etot_lf * 100, color=SERIES[0], lw=2.0, label="leapfrog (symplectic)")
    ax.set_xlabel("time (number of turns)")
    ax.set_ylabel("total energy (% of start)")
    ax.set_title("Conservation must be built in")
    ax.annotate(f"{Etot_eu[-1]*100:.0f}% — energy from nothing", (t[-1] / T, Etot_eu[-1] * 100),
                xytext=(-6, 4), textcoords="offset points", ha="right", fontsize=8, color=INK2)
    ax.legend(loc="upper left")
    fig.tight_layout()
    save(fig, "e2_energy_circle.png")


if __name__ == "__main__":
    main()
