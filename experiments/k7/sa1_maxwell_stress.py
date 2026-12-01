"""K7.sa1 A4.1 + A4.3 - Magnetism as a stress of the field that is present.

Two long parallel wires along z at (+-d/2, 0), currents I1 (left) and I2 (right).
Maxwell stress (magnetostatics): T_ij = (B_i B_j - 1/2 delta_ij B^2)/mu0; the force on
everything inside a closed surface is F_i = closed-integral T_ij n_j dA, n outward
(Griffiths, Introduction to Electrodynamics, sec. 8.2 - edition to verify).
Force per length on the right wire, from:
  (1) the mid-plane x = 0 (outward normal of the half-space x > 0 is -x):  F_x = -int T_xx dy
  (2) a circle of radius R around the right wire (trapezoid rule, spectral convergence)
  (3) a big circle around BOTH wires: total force must vanish (action = reaction)
vs  mu0 I1 I2 / (2 pi d)  (B = mu0 I/(2 pi r): Ampere's law on a circle of length 2 pi r).
A4.3: magnetic pressure / tension numbers.

Run:  .venv/bin/python experiments/k7/sa1_maxwell_stress.py   (about 5 s)
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import SERIES, INK2, mu0, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

D = 1.0      # m
I = 1.0      # A


def B(x, y, I1, I2):
    """field of wire 1 at (-d/2,0) carrying I1 and wire 2 at (+d/2,0) carrying I2 (+z)."""
    bx = by = 0.0
    for xc, Ic in ((-D / 2, I1), (D / 2, I2)):
        dx, dy = x - xc, y
        r2 = dx * dx + dy * dy
        bx = bx - mu0 * Ic * dy / (2 * np.pi * r2)
        by = by + mu0 * Ic * dx / (2 * np.pi * r2)
    return bx, by


def T(x, y, I1, I2):
    bx, by = B(x, y, I1, I2)
    b2 = bx * bx + by * by
    return (bx * bx - 0.5 * b2) / mu0, bx * by / mu0, (by * by - 0.5 * b2) / mu0   # Txx, Txy, Tyy


def midplane_force(I1, I2):
    fx = -quad(lambda y: T(0.0, y, I1, I2)[0], -np.inf, np.inf, epsabs=0, epsrel=1e-13, limit=400)[0]
    fy = -quad(lambda y: T(0.0, y, I1, I2)[1], -np.inf, np.inf, epsabs=0, epsrel=1e-13, limit=400)[0]
    return fx, fy


def circle_force(I1, I2, xc, R, n):
    th = 2 * np.pi * np.arange(n) / n
    x = xc + R * np.cos(th)
    y = R * np.sin(th)
    nx, ny = np.cos(th), np.sin(th)
    txx, txy, tyy = T(x, y, I1, I2)
    dl = 2 * np.pi * R / n
    return (txx * nx + txy * ny).sum() * dl, (txy * nx + tyy * ny).sum() * dl


def main():
    print("=" * 78)
    print("K7.sa1 A4.1  Two wires: force from the Maxwell stress of the field")
    print("=" * 78)
    out = {}
    F_ref = mu0 * I * I / (2 * np.pi * D)
    print(f"  mu0 = {mu0:.11e} (scipy CODATA); mu0 I^2/(2 pi d) = {F_ref:.12e} N/m (I = 1 A, d = 1 m)")
    for label, I1, I2 in (("parallel", I, I), ("antiparallel", -I, I)):
        fx, fy = midplane_force(I1, I2)
        sign = -1 if I1 * I2 > 0 else 1                  # expected: attraction pulls the right wire to -x
        rel = abs(fx - sign * F_ref) / F_ref
        conv = []
        for n in (8, 16, 32, 64, 128):
            cx, cy = circle_force(I1, I2, D / 2, 0.3 * D, n)
            conv.append((n, cx, abs(cx - sign * F_ref) / F_ref))
        big = circle_force(I1, I2, 0.0, 3.0 * D, 256)
        out[label] = dict(midplane_Fx=fx, midplane_Fy=fy, rel_err_midplane=rel,
                          circle=[(n, c, e) for n, c, e in conv], big_circle_total=big)
        print(f"  {label}: mid-plane F_x = {fx:+.12e} N/m (rel. error {rel:.1e}), F_y = {fy:.1e}"
              f"  -> {'ATTRACTION' if fx < 0 else 'REPULSION'}")
        print("     circle R = 0.3 d around the right wire, trapezoid with n points: " +
              ", ".join(f"n={n}: {e:.1e}" for n, c, e in conv))
        print(f"     big circle around both wires: total force ({big[0]:.1e}, {big[1]:.1e}) N/m (action = reaction)")
        # where on the mid-plane
        y = np.array([0.0, 0.25, 0.5, 1.0, 2.0])
        bx, by = B(0.0, y, I1, I2)
        txx = T(0.0, y, I1, I2)[0]
        print("     on the mid-plane: " + "; ".join(
            f"y={yy:.2f}: B=({a*1e7:+.3f},{b*1e7:+.3f})e-7 T, Txx={t*1e8:+.3f}e-8 Pa" for yy, a, b, t in zip(y, bx, by, txx)))
    # dimension and pi: F/l = mu0 I^2/(2 pi d): [N/A^2][A^2]/[m] = N/m
    print(f"  with the pre-2019 definition mu0 = 4 pi 1e-7 the pi cancels: F/l = 2e-7 N/m at 1 A, 1 m; "
          f"today mu0/(4 pi 1e-7) - 1 = {mu0/(4*np.pi*1e-7)-1:.2e}")

    # ------------------------------------------------------------- A4.3 numbers
    print("\n" + "=" * 78)
    print("K7.sa1 A4.3  Magnetic pressure and tension: numbers")
    print("=" * 78)
    P0 = 101325.0
    E_air = P0 / 0.4                             # thermal energy of 1 m^3 of air, p V/(g-1)
    rows = {}
    for label, Bv in (("1 T (lab magnet)", 1.0), ("Earth's field ~50 uT (to verify: 25-65 uT)", 50e-6),
                      ("sunspot umbra ~0.3 T (~3 kG, to verify)", 0.3), ("MRI 3 T", 3.0)):
        pm = Bv ** 2 / (2 * mu0)
        rows[label] = dict(B=Bv, pressure_Pa=pm, pressure_atm=pm / P0, energy_in_cube_J=pm * 1.0,
                           tension_Pa=Bv ** 2 / mu0)
        print(f"  {label:45s}: B^2/(2 mu0) = {pm:.4g} Pa = {pm/P0:.4g} atm; tension along field lines "
              f"B^2/mu0 = {Bv**2/mu0:.4g} Pa; energy in 1 m^3 = {pm:.4g} J ({pm/E_air:.3g} x the air's {E_air/1e3:.0f} kJ)")
    out["magnetic_numbers"] = rows
    Beq = np.sqrt(2 * mu0 * P0)
    print(f"  field whose magnetic pressure equals 1 atm: B = sqrt(2 mu0 p0) = {Beq:.4f} T")
    out["B_equal_1atm"] = Beq
    # flux tube in pressure balance, same temperature: density deficit and buoyancy
    print("  flux tube in a gas, p_in + B^2/(2 mu0) = p_out, same T => rho_in/rho_out = 1 - B^2/(2 mu0 p_out):")
    for Bv, pout, lab in ((0.1, P0, "0.1 T in air at 1 atm"), (0.3, 1.0e4, "0.3 T, p_out = 1e4 Pa (quiet photosphere at tau = 1, value to verify)")):
        frac = Bv ** 2 / (2 * mu0 * pout)
        print(f"     {lab}: rho_in/rho_out = {1-frac:.4f}"
              + (" (impossible: no balance at this height; the outside pressure must be >= B^2/2mu0 = 36 kPa, i.e. deeper"
                 " down - the umbra is seen depressed: Wilson depression, Loeptien et al. 2020)" if frac > 1 else
                 f"; buoyancy per volume = {frac:.3g} rho_out g, pushed up by the heavier surroundings"))
    out["flux_tube"] = "see log"
    (HERE / "sa1_maxwell_stress.json").write_text(json.dumps(out, indent=1, default=float))

    # ---------------------------------------------------------------- figure
    style()
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.9))
    xs = np.linspace(-1.6, 1.6, 320)          # even counts: the grid never hits a wire exactly
    ys = np.linspace(-1.3, 1.3, 260)
    X, Y = np.meshgrid(xs, ys)
    for k, (label, I1, I2) in enumerate((("parallel currents: attract", I, I), ("antiparallel: repel", -I, I))):
        ax = axs[k]
        bx, by = B(X, Y, I1, I2)
        mag = np.hypot(bx, by)
        ax.streamplot(X, Y, bx, by, color=np.log10(mag), cmap="Blues", density=1.4, linewidth=0.8,
                      arrowsize=0.6)
        ax.axvline(0, color=SERIES[1], lw=1.4)
        ax.plot([-D / 2, D / 2], [0, 0], "o", color="#191919", ms=7)
        ax.text(-D / 2, -0.18, "⊙" if I1 > 0 else "⊗", ha="center", fontsize=12)
        ax.text(D / 2, -0.18, "⊙", ha="center", fontsize=12)
        ax.set_aspect("equal")
        ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.3, 1.3)
        ax.set_xlabel("x / d"); ax.set_ylabel("y / d")
        ax.set_title(label)
        ax.text(0.05, 1.15, "mid-plane", color=SERIES[1], fontsize=8)
        ax.grid(False)
    ax = axs[2]
    yy = np.linspace(-4, 4, 801)
    for k, (label, I1, I2) in enumerate((("parallel: field lines CROSS the plane → tension (pulls)", I, I),
                                         ("antiparallel: field lines LIE in the plane → pressure (pushes)", -I, I))):
        ax.plot(yy, T(0.0, yy, I1, I2)[0] * 1e7, color=SERIES[k], lw=2.0, label=label)
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_xlabel("position along the mid-plane, y / d")
    ax.set_ylabel("stress T_xx on the mid-plane (10⁻⁷ Pa at 1 A, 1 m)")
    ax.set_title("The stress is where the field is; 0 where B = 0")
    ax.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    save(fig, "k7/sa1_maxwell_stress.png")


if __name__ == "__main__":
    main()
