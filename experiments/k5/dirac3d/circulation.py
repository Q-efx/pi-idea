"""K5.sa3 task 5 figure: how charge and energy circulate inside a positive-energy spin-up Dirac packet at rest.

Lines: semi-analytic radial route (radial.py). Markers: 3D FFT grid, z = 0 plane, points on the +x axis.
Charge "velocity field" v_q = j/rho, energy "velocity field" v_E = P c^2/eps (P = Belinfante momentum density).
Both are purely azimuthal for this state (radial.py docstring); Omega = v_phi / r_perp.

Run from the project root:
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k5/dirac3d/circulation.py
Writes figures/k5/dirac_circulation.png.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
from common import SERIES, save, style  # noqa: E402
from dcore import Grid3D, densities, make_state  # noqa: E402
from radial import radial_fields, radial_observables  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402


def axis_points(sigma, N, L):
    g = Grid3D(N, L)
    pk, px = make_state(g, sigma)
    d = densities(g, pk, px)
    pl = d["plane"]
    n = N // 2
    rp = pl["r_perp"][1:n, 0]                          # +x axis, y = 0, z = 0
    sl = (slice(1, n), 0)
    return dict(r=rp, Oq=pl["j_phi"][sl] / (pl["rho"][sl] * rp), OE=pl["P_phi"][sl] / (pl["eps"][sl] * rp),
                jq=pl["j_phi"][sl] / d["norm"], PE=pl["P_phi"][sl] / d["H"],
                ratio=(pl["j_phi"][sl] / pl["rho"][sl]) / (pl["P_phi"][sl] / pl["eps"][sl]),
                jrad_max=float(np.nanmax(np.abs(pl["j_rad"]))), jphi_max=float(np.nanmax(np.abs(pl["j_phi"]))))


def main():
    style()
    sigmas = (0.2, 0.5, 1.0, 3.0, 10.0)
    R = {s: radial_observables(radial_fields(s)) for s in sigmas}
    p10 = axis_points(10.0, 48, 140.0)
    p1 = axis_points(1.0, 64, 20.0)
    print("3D z=0 plane: max |j_radial| / max |j_phi| =", p10["jrad_max"] / p10["jphi_max"], p1["jrad_max"] / p1["jphi_max"])

    fig, axs = plt.subplots(2, 2, figsize=(11.5, 8.4))
    # (a) rigid rotation: angular velocities
    ax = axs[0, 0]
    for s, ls, pts in ((10.0, "-", p10), (1.0, "--", p1)):
        o, p = R[s]
        m = p["r"] < 3 * s
        ax.plot(p["r"][m] / s, p["Omega_q"][m] * s**2, color=SERIES[0], ls=ls, label=f"charge  Ω_q = j_φ/(ρ r_⊥),  σ = {s:g}")
        ax.plot(p["r"][m] / s, p["Omega_E"][m] * s**2, color=SERIES[1], ls=ls,
                label=f"energy  Ω_E = P_φc²/(ε r_⊥),  σ = {s:g}")
        k = pts["r"] < 3 * s
        ax.plot(pts["r"][k] / s, pts["Oq"][k] * s**2, "o", color=SERIES[0], ms=4, mfc="none")
        ax.plot(pts["r"][k] / s, pts["OE"][k] * s**2, "o", color=SERIES[1], ms=4, mfc="none")
    ax.plot([], [], "o", color="#666666", mfc="none", ms=4, label="3D FFT grid (z = 0, +x axis)")
    ax.axhline(0.5, color="#999999", lw=0.8, ls=":")
    ax.axhline(0.25, color="#999999", lw=0.8, ls=":")
    ax.set_xlabel("cylindrical radius r_⊥ / σ   (z = 0 plane)")
    ax.set_ylabel("angular velocity Ω · σ²   [c · λ̄_C]")
    ax.set_ylim(0, 0.62)
    ax.set_title("Both rotate rigidly; charge twice as fast as energy")
    ax.legend(loc="lower left", fontsize=7)

    # (b) azimuthal flows per unit charge and per unit energy, sigma = 10
    ax = axs[0, 1]
    s = 10.0
    o, p = R[s]
    m = p["r"] < 3.5 * s
    jq = p["jt"] / o["norm"]                           # j_phi / Q  (z = 0: sin theta = 1)
    PE = p["Pt"] / o["H"]                              # P_phi c^2 / E_total
    ax.plot(p["r"][m] / s, jq[m] * s**3, color=SERIES[0], label="charge flow  j_φ / Q")
    ax.plot(p["r"][m] / s, PE[m] * s**3, color=SERIES[1], label="energy flow  P_φ c² / E_total")
    ax.plot(p["r"][m] / s, 2 * PE[m] * s**3, color=SERIES[1], ls=":", lw=2, label="2 × energy flow")
    k = p10["r"] < 3.5 * s
    ax.plot(p10["r"][k] / s, p10["jq"][k] * s**3, "o", color=SERIES[0], ms=4, mfc="none", label="3D FFT grid")
    ax.plot(p10["r"][k] / s, p10["PE"][k] * s**3, "o", color=SERIES[1], ms=4, mfc="none")
    ax.set_xlabel("cylindrical radius r_⊥ / σ   (z = 0 plane)")
    ax.set_ylabel("azimuthal flow density · σ³   [c]")
    ax.set_title(f"Azimuthal flows, wide packet σ = {s:g} ħ/mc")
    ax.legend(loc="upper right", fontsize=7)

    # (c) the velocity-field ratio vs r for several widths
    ax = axs[1, 0]
    for i, s in enumerate(sigmas):
        o, p = R[s]
        m = (p["r"] > 0.05 * s) & (p["r"] < 3 * s)
        ax.plot(p["r"][m] / s, p["ratio"][m], color=SERIES[i], label=f"σ = {s:g} ħ/mc")
    k = (p1["r"] > 0.05) & (p1["r"] < 3)
    ax.plot(p1["r"][k], p1["ratio"][k], "o", color=SERIES[2], ms=4, mfc="none", label="3D FFT grid, σ = 1")
    k = p10["r"] < 30
    ax.plot(p10["r"][k] / 10, p10["ratio"][k], "o", color=SERIES[4], ms=4, mfc="none", label="3D FFT grid, σ = 10")
    ax.axhline(2.0, color="#999999", lw=0.8, ls=":")
    ax.set_ylim(1.3, 2.1)
    ax.set_xlabel("radius r / σ   (ratio is independent of the polar angle)")
    ax.set_ylabel("(j/ρ) / (P c²/ε)")
    ax.set_title("Charge speed / energy speed, point by point")
    ax.legend(loc="lower right", fontsize=7, ncol=2)

    # (d) cumulative moment and angular momentum inside a sphere of radius R, sigma = 1
    ax = axs[1, 1]
    s = 1.0
    o, p = R[s]
    F = radial_fields(s)
    r, wr = F["r"], F["wr"]
    shell = (2.0 / 3.0) * 4 * np.pi * wr * r**3        # int over a shell of r sin^2(theta) (.)
    cum = lambda h: np.cumsum(shell * h)               # noqa: E731
    m = r < 6 * s
    ax.plot(r[m], 2 * 0.5 * cum(p["jt"])[m], color="#191919", lw=2.2, label="μ_z(<R) / μ_B, total")
    ax.plot(r[m], 2 * 0.5 * cum(p["jspin"])[m], color=SERIES[1], label="  spin part")
    ax.plot(r[m], 2 * 0.5 * cum(p["jconv"])[m], color=SERIES[0], label="  convection part")
    ax.plot(r[m], 2 * 0.5 * cum(p["jpol"])[m], color=SERIES[4], label="  polarisation part")
    ax.plot(r[m], 2 * cum(p["Pt"])[m], color=SERIES[2], ls="--", label="J_z(<R) / (ħ/2), Belinfante")
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set_xlabel("sphere radius R  [ħ/mc]")
    ax.set_ylabel("cumulative value inside R (Dirac units)")
    ax.set_title("Where μ and J sit, σ = 1 ħ/mc")
    ax.legend(loc="center right", fontsize=7)
    fig.tight_layout()
    save(fig, "k5/dirac_circulation.png")

    for s in sigmas:
        o, p = R[s]
        i = np.searchsorted(p["r"], s)
        print(f"sigma={s:5.1f}: Omega_q*s^2={p['Omega_q'][i] * s**2:.5f}  Omega_E*s^2={p['Omega_E'][i] * s**2:.5f}  "
              f"ratio(r=sigma)={p['ratio'][i]:.5f}  v_q(r=sigma)/c={p['Omega_q'][i] * s:.4f}  "
              f"max v_q/c={np.max(p['jt'] / p['rho']):.4f} at r={p['r'][np.argmax(p['jt'] / p['rho'])]:.3f}  "
              f"max v_E/c={np.max(p['Pt'] / p['eps']):.4f}")


if __name__ == "__main__":
    main()
