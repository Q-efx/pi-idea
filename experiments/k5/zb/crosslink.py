"""K5.sa1 / H1 cross-link with K4: when does an equal +mc^2 / -mc^2 superposition first become
orthogonal to its start, compared with the quantum speed-limit time pi*hbar/(2 mc^2) and the ZB period?

(i)  two-level state (|+> + |->)/sqrt2 at p = 0: <psi0|psi_t> = cos(mc^2 t/hbar).
(ii) 1D Dirac packets (Gaussian x chi(theta)) on the grid, exact propagator:
     overlap(t) = <psi(0)|psi(t)>, first zero / minimum, Mandelstam-Tamm time pi*hbar/(2 Delta E).
(iii) where the trembling particle is at that moment (1D <x>, <v>; 2D: antipode of the ZB circle).

Run from the project root:  .venv/bin/python experiments/k5/zb/crosslink.py
"""
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from zbcore import (SERIES, Grid1D, R_PI, chi, evolve_exact_1d, mean_v, mean_x, packet1d, save, si_units,
                    style, to_k, to_x)

GREY = "#666666"


def main():
    style()
    si = si_units()
    print(f"[i] two-level: |<psi0|psi_t>| = |cos t| -> first zero at t = pi/2 (units hbar/mc^2)")
    print(f"    tau_perp = pi hbar/(2 m c^2) = {si['tau_perp']:.6e} s; ZB period pi hbar/(m c^2) = {si['T_ZB']:.6e} s "
          f"= 2 tau_perp; Mandelstam-Tamm with Delta E = mc^2: pi hbar/(2 Delta E) = tau_perp (saturated);")
    print("    Margolus-Levitin with <E> - E_min = mc^2 - (-mc^2)... uses E_min = -mc^2: pi hbar/(2 (<E>-E_min)) = tau_perp (saturated)")
    print("    after one full ZB period the state is exp(-i pi) psi0 = -psi0 (global phase pi)")
    fig, ax = plt.subplots(figsize=(6.8, 4.0))
    t = np.linspace(0, 2 * np.pi, 801)
    ax.plot(t / np.pi, np.cos(t) ** 2, color=GREY, lw=2.2, label=r"two-level, $p=0$: $\cos^2(mc^2t/\hbar)$")
    rows = []
    for j, (sigma, th) in enumerate([(10.0, np.pi / 2), (1.0, np.pi / 2), (0.3, np.pi / 2), (10.0, np.pi / 3)]):
        g = Grid1D.for_packet(sigma, 0.0, 2 * np.pi)
        psi0 = packet1d(g, sigma, 0.0, chi(th))
        pk = to_k(psi0)
        nk = np.sum(np.abs(pk) ** 2)

        def ov(tt):
            return np.sum(np.conj(pk) * evolve_exact_1d(pk, g.k, tt)) / nk

        O = np.array([ov(tt) for tt in t])
        # energy moments in k space: <H>, <H^2> = <E^2>
        a, b = pk
        Ha, Hb = a + g.k * b, g.k * a - b
        H1 = np.real(np.sum(np.conj(a) * Ha + np.conj(b) * Hb)) / nk
        H2 = np.real(np.sum((np.abs(a) ** 2 + np.abs(b) ** 2) * (1 + g.k**2))) / nk
        dE = np.sqrt(H2 - H1**2)
        tau_MT = np.pi / (2 * dE)
        imax = np.max(np.abs(O.imag))
        m = t < 0.75 * np.pi
        if imax < 1e-10 and np.any(O.real[m] < 0):       # real overlap that changes sign -> exact zero
            i0 = np.where(O.real[m] < 0)[0][0]
            tz = brentq(lambda s: ov(s).real, t[i0 - 1], t[i0])
            ps = to_x(evolve_exact_1d(pk, g.k, tz))
            xz, vz = mean_x(ps, g), mean_v(ps, g)
            v0 = mean_v(psi0, g)
            txt = f"first exact zero at t* = {tz:.5f} = {tz / (np.pi / 2):.5f} (pi/2); <x>(t*)-<x>(0) = {xz - mean_x(psi0, g):+.4f}, <v>: {v0:+.3f} -> {vz:+.3f}"
        else:
            tz = np.nan
            k0 = np.argmin(np.abs(O[m]))
            txt = (f"never orthogonal: min |overlap| = {np.abs(O[m][k0]):.4f} at t = {t[m][k0] / (np.pi / 2):.4f} (pi/2) "
                   f"(|w+ - w-| = |cos th| = {abs(np.cos(th)):.4f} at p=0)")
        print(f"[ii] sigma={sigma}, theta={th:.4f}: Delta E = {dE:.5f} mc^2, tau_MT = {tau_MT:.5f} = {tau_MT / (np.pi / 2):.5f} (pi/2); "
              f"max|Im overlap| = {imax:.1e}; {txt}; |overlap(pi)| = {abs(ov(np.pi)):.5f}, phase(overlap(pi)) = {np.angle(ov(np.pi)) / np.pi:+.4f} pi")
        rows.append((sigma, th, dE, tau_MT, tz))
        lab = rf"packet $\sigma={sigma:g}$, $\theta={'\\pi/2' if th == np.pi / 2 else '\\pi/3'}$"
        ax.plot(t / np.pi, np.abs(O) ** 2, color=SERIES[j], lw=1.3, label=lab)
    ax.axvline(0.5, color=GREY, ls="--", lw=1, label=r"$\tau_\perp=\pi\hbar/2mc^2$ (speed limit)")
    ax.axvline(1.0, color=GREY, ls=":", lw=1, label=r"ZB period $\pi\hbar/mc^2$")
    ax.set_xlabel(r"$t$  [$\pi\hbar/mc^2$ = one ZB period]")
    ax.set_ylabel(r"survival probability $|\langle\psi(0)|\psi(t)\rangle|^2$")
    ax.set_title(r"Orthogonality of the $\pm mc^2$ mixture")
    ax.legend(fontsize=7, loc="upper right")
    ax.set_ylim(-0.02, 1.3)
    save(fig, "k5/zb_crosslink.png")
    print("[iii] 2D (H = sigma.p + sigma_z) at p = 0, <sigma_z> = 0: r(t) = R_pi (sin 2t, 1 - cos 2t) -> at t = pi/2 the "
          f"particle is at the antipode (0, 2 R_pi) = (0, {2 * R_PI}) lambda_C-bar, i.e. one Compton wavelength-bar "
          f"({si['lambda_C_bar']:.4e} m) from its start, moving the opposite way.")


if __name__ == "__main__":
    main()
