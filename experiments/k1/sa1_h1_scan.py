"""K1.sa1 / H1.3: odd-harmonic weight A_odd of the split s(t) = K/E versus energy.

Prediction (Lindstedt, derived before the run): for V = w0^2 x^2/2 + alpha x^3 + ...
    s(phi) = sin^2 phi + (alpha A / w0^2)(cos phi - cos 3 phi) + O(A^2),   E = w0^2 A^2/2 + O(A^4)
    => A_odd = 8 alpha^2 A^2 / w0^4 = 16 alpha^2 E / w0^6       (slope 1 in log-log)
    Morse (1-e^-x)^2  = x^2 - x^3 + ...      : w0^2 = 2, alpha = -1   -> A_odd ~ 2 E
    Toda  e^x - 1 - x = x^2/2 + x^3/6 + ...  : w0 = 1,  alpha = 1/6   -> A_odd ~ (4/9) E
Control: piecewise-harmonic k1=1, k2=4 -> A_odd independent of E (scale invariance).

Run: .venv/bin/python experiments/k1/sa1_h1_scan.py
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import sa1_integrators as I  # noqa: E402
from sa1_h1_split import turning_points, T_quadrature, a_odd, piecewise_exact_s  # noqa: E402

N = 2 ** 13
CS6 = I.coefs(6)
z = np.zeros(1)


def scan(kind, Es, Tfun):
    out = []
    for E in Es:
        xm, xp = turning_points(kind, z, E)
        T = Tfun(E)
        xs, ps = I.run1d(kind, z, xm, 0.0, T / N, N, CS6, 1)
        dE = I.max_rel_energy_error(I.energy1d(kind, z, xs, ps))
        s = 0.5 * ps[:N] ** 2 / E
        A, _ = a_odd(s)
        closure = abs(xs[-1] - xm) + abs(ps[-1])      # returns to start after T?
        out.append((E, A, dE, closure))
    return np.array(out)


def main():
    style()
    Es_m = np.logspace(-4, np.log10(0.95), 22)
    Es_t = np.logspace(-4, 1, 22)
    morse = scan(I.MORSE, Es_m, lambda E: 2 * np.pi / np.sqrt(2 * (1 - E)))
    toda = scan(I.TODA, Es_t, lambda E: T_quadrature(I.TODA, z, E))
    t = np.arange(N) * (np.pi + np.pi / 2) / N
    A_pw, _ = a_odd(piecewise_exact_s(t, 1.0, 4.0))

    for name, res, pref in (("Morse", morse, 2.0), ("Toda", toda, 4.0 / 9.0)):
        print(f"{name}: A_odd vs E   (prediction A_odd ~ {pref:.4f} E for E -> 0)")
        print(f"   {'E':>9s} {'A_odd':>11s} {'A_odd/pred':>10s} {'local slope':>11s} {'dE/E':>8s} {'closure':>8s}")
        lE, lA = np.log(res[:, 0]), np.log(res[:, 1])
        slope = np.gradient(lA, lE)
        for (E, A, dE, cl), sl in zip(res, slope):
            print(f"   {E:9.2e} {A:11.4e} {A / (pref * E):10.6f} {sl:11.4f} {dE:8.1e} {cl:8.1e}")
        # fit of the ratio r(E) = 1 + b E on the 6 smallest energies
        r = res[:6, 1] / (pref * res[:6, 0])
        b = np.polyfit(res[:6, 0], r, 1)
        print(f"   linear fit A_odd/pred = {b[1]:.6f} + {b[0]:.3f} E  (6 lowest E)")
        print(f"   max rel energy error over the scan: {res[:, 2].max():.1e}")
    print(f"piecewise k1=1,k2=4: A_odd = {A_pw:.6f} (exact solution, E drops out of s(t))")
    par = np.array([1.0, 4.0])
    Tpw = np.pi + np.pi / 2
    for E in (1e-3, 1.0, 1e3):
        xs, ps = I.run1d(I.PIECE, par, -np.sqrt(2 * E), 0.0, Tpw / N, N, CS6, 1)
        dE = I.max_rel_energy_error(I.energy1d(I.PIECE, par, xs, ps))
        A, _ = a_odd(0.5 * ps[:N] ** 2 / E)
        print(f"   integrator check E={E:7.0e}: A_odd = {A:.6f}, max rel energy error {dE:.1e}")

    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    EE = np.logspace(-4.3, 1.2, 100)
    ax.loglog(morse[:, 0], morse[:, 1], "o", color=SERIES[0], ms=4.5, label="Morse (simulation)")
    ax.loglog(EE[EE < 1], 2 * EE[EE < 1], "-", color=SERIES[0], lw=1, alpha=0.7,
              label="Morse prediction 2E")
    ax.loglog(toda[:, 0], toda[:, 1], "s", color=SERIES[1], ms=4.5, label="Toda (simulation)")
    ax.loglog(EE, 4 / 9 * EE, "-", color=SERIES[1], lw=1, alpha=0.7, label="Toda prediction (4/9)E")
    ax.loglog(EE, np.full_like(EE, A_pw), "--", color=SERIES[2], lw=1.4,
              label=f"piecewise k₁=1, k₂=4 (exact): {A_pw:.3f}")
    ax.text(1.0e-4, 3.6e-2, "mirror-symmetric wells\n(harmonic, pendulum, quartic):\nA_odd ≤ 1e-21 (numerical floor)",
            fontsize=7.5, color="#666666", va="bottom")
    ax.set_xlabel("energy E (Morse dissociates at E = 1)")
    ax.set_ylabel("odd-harmonic weight A_odd of s(t)")
    ax.set_ylim(1e-5, 4)
    ax.set_title("H1: odd harmonics of the split = asymmetry of the well")
    ax.legend(loc="lower right", fontsize=7.5)
    save(fig, "k1/sa1_h1_aodd_scan.png")


if __name__ == "__main__":
    main()
