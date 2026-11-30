"""K5.sa1 / H1 - 1D Dirac: numerical checks before any physics claim.

1. split-step Fourier (Strang, alpha.p in k space, beta + V in x space) vs the exact k-space
   propagator exp(-iH_k t) = cos(E t) - i sin(E t) H_k/E: error vs dt (expect O(dt^2)).
2. exact grid <x>(t) (from |psi(x)|^2) vs per-k Bloch-precession formula vs continuum quadrature.
3. potential wiring: constant V0 must only add the global phase exp(-i V0 t).
4. resolution: narrow packet (sigma = 0.05 lambda_C) amplitude vs dx and vs box length.
5. control: positive-energy projection P+ psi -> no trembling.

Run from the project root:  .venv/bin/python experiments/k5/zb/zb1d_checks.py
"""
import numpy as np
import matplotlib.pyplot as plt

from zbcore import (SERIES, Grid1D, R_PI, analytic_1d, bloch_decomposition_1d, chi, evolve_exact_1d,
                    first_period_amplitude, mean_v, mean_x, packet1d, project_energy_1d, save,
                    split_step_1d, style, to_k, to_x, x_from_decomposition)


def l2(psi, g):
    return np.sqrt(np.sum(np.abs(psi) ** 2) * g.dx)


def check_split_step():
    print("[1] split-step vs exact propagator")
    sigma, p0, th, ph = 2.0, 0.5, np.pi / 3, 0.7          # complex spinor: tests the C (offset) term
    T = 4 * np.pi
    g = Grid1D.for_packet(sigma, p0, T)
    psi0 = packet1d(g, sigma, p0, chi(th, ph))
    ex = to_x(evolve_exact_1d(to_k(psi0), g.k, T))
    print(f"    grid L={g.L:.1f} N={g.N} dx={g.dx:.4f}; T = 4 pi")
    dts, errs, xerrs = [], [], []
    for nsteps in [64, 128, 256, 512, 1024, 2048]:
        dt = T / nsteps
        rec = max(1, nsteps // 64)
        psiT, obs = split_step_1d(psi0, g, dt, nsteps, record_every=rec, observe=lambda p: mean_x(p, g))
        tt = dt * rec * np.arange(1, len(obs) + 1)
        xex = np.array([mean_x(to_x(evolve_exact_1d(to_k(psi0), g.k, t)), g) for t in tt])
        err = l2(psiT - ex, g)
        dts.append(dt)
        errs.append(err)
        xerrs.append(np.max(np.abs(np.array(obs) - xex)))
        print(f"    dt={dt:.5f}  ||psi_split - psi_exact|| = {err:.3e}   max|<x>_split - <x>_exact| = {xerrs[-1]:.3e}")
    order = np.polyfit(np.log(dts), np.log(errs), 1)[0]
    print(f"    fitted order of the error in dt: {order:.3f} (Strang: 2)")
    return np.array(dts), np.array(errs), np.array(xerrs), order


def check_formulas():
    print("[2] exact grid <x>(t) vs per-k Bloch formula vs continuum quadrature")
    rows = []
    for sigma, p0, th, ph in [(0.3, 0.0, np.pi / 2, 0.0), (2.0, 0.5, np.pi / 3, 0.7), (5.0, 1.5, 2.0, 0.0)]:
        T = 4 * np.pi
        g = Grid1D.for_packet(sigma, p0, T)
        psi0 = packet1d(g, sigma, p0, chi(th, ph))
        pk = to_k(psi0)
        t = np.linspace(0, T, 513)
        xg = np.array([mean_x(to_x(evolve_exact_1d(pk, g.k, tt)), g) for tt in t])
        vg = np.array([mean_v(to_x(evolve_exact_1d(pk, g.k, tt)), g) for tt in t])
        dec = bloch_decomposition_1d(pk, g.k)
        xb = xg[0] + x_from_decomposition(dec, t)
        an = analytic_1d(t, sigma, p0, th, ph)
        xa = xg[0] + an["c_off"] + an["v_d"] * t + an["X"]
        # Ehrenfest check: d<x>/dt = <sigma_x>
        dxdt = np.gradient(xg, t)
        e1, e2 = np.max(np.abs(xg - xb)), np.max(np.abs(xg - xa))
        e3 = np.max(np.abs(dxdt[2:-2] - vg[2:-2]))
        rows.append((sigma, p0, th, ph, e1, e2, e3))
        print(f"    sigma={sigma}, p0={p0}, theta={th:.3f}, phi={ph}: max|grid - Bloch(k)| = {e1:.2e}, "
              f"max|grid - continuum| = {e2:.2e}, max|d<x>/dt - <v>| (FD) = {e3:.2e}")
    return rows


def check_potential():
    print("[3] constant potential V0 = 0.37: split-step result must equal exact * exp(-i V0 T)")
    sigma, p0, T, V0 = 2.0, 0.0, np.pi, 0.37
    g = Grid1D.for_packet(sigma, p0, T)
    psi0 = packet1d(g, sigma, p0, chi(np.pi / 2))
    nst = 2048
    psiV, _ = split_step_1d(psi0, g, T / nst, nst, V=np.full(g.N, V0))
    psi0V, _ = split_step_1d(psi0, g, T / nst, nst)
    err = l2(psiV - psi0V * np.exp(-1j * V0 * T), g)
    print(f"    ||psi_V - psi_0 e^(-i V0 T)|| = {err:.2e}")
    return err


def check_resolution():
    print("[4] narrow packet sigma = 0.05: first-period amplitude vs dx and box length")
    sigma, p0, th = 0.05, 0.0, np.pi / 2
    t = np.linspace(0, np.pi, 257)
    res = []
    for dx in [0.32, 0.16, 0.08, 0.04, 0.02, 0.01, 0.005, 0.0025]:
        for L in [40.0, 80.0]:
            N = int(round(L / dx))
            g = Grid1D(N * dx, N)
            psi0 = packet1d(g, sigma, p0, chi(th))
            pk = to_k(psi0)
            dec = bloch_decomposition_1d(pk, g.k)
            xg = np.array([mean_x(to_x(evolve_exact_1d(pk, g.k, tt)), g) for tt in t])
            X = xg - xg[0] - dec["c_off"] - dec["v_d"] * t
            A = first_period_amplitude(t, X)
            res.append((dx, L, np.pi / dx / (1 / (2 * sigma)), A, dec["v_d"]))
            print(f"    dx={dx:<7} L={L:<5} k_max/sigma_p={np.pi / dx * 2 * sigma:6.1f}  A/R_pi = {A / R_PI:.6f}"
                  f"   v_d = {dec['v_d']:.6f}")
    an = analytic_1d(t, sigma, p0, th, n=40001)
    A_an = first_period_amplitude(t, an["X"])
    print(f"    continuum quadrature: A/R_pi = {A_an / R_PI:.6f}, v_d = {an['v_d']:.6f}")
    return res, A_an


def check_projection():
    print("[5] control: positive-energy projection")
    out = []
    for sigma in [0.1, 1.0, 10.0]:
        T = 4 * np.pi
        g = Grid1D.for_packet(sigma, 0.0, T)
        psi0 = packet1d(g, sigma, 0.0, chi(np.pi / 2))
        for sign in [+1, -1]:
            pk = project_energy_1d(to_k(psi0), g.k, sign)
            pk /= np.sqrt(np.sum(np.abs(to_x(pk)) ** 2) * g.dx)
            t = np.linspace(0, T, 129)
            vs = np.array([mean_v(to_x(evolve_exact_1d(pk, g.k, tt)), g) for tt in t])
            xs = np.array([mean_x(to_x(evolve_exact_1d(pk, g.k, tt)), g) for tt in t])
            fit = np.polyfit(t, xs, 1)
            resid = np.max(np.abs(xs - np.polyval(fit, t)))
            out.append((sigma, sign, np.ptp(vs), resid))
            print(f"    sigma={sigma:5}, P{'+' if sign > 0 else '-'}: peak-to-peak <v> = {np.ptp(vs):.2e}, "
                  f"max |<x> - linear fit| = {resid:.2e}  (cf. R_pi = 0.5)")
    return out


def main():
    style()
    dts, errs, xerrs, order = check_split_step()
    check_formulas()
    check_potential()
    res, A_an = check_resolution()
    check_projection()

    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
    ax[0].loglog(dts, errs, "o-", color=SERIES[0], label=r"$\|\psi_{split}-\psi_{exact}\|$ at $t=4\pi$")
    ax[0].loglog(dts, xerrs, "s-", color=SERIES[1], label=r"max $|\langle x\rangle_{split}-\langle x\rangle_{exact}|$")
    ax[0].loglog(dts, errs[0] * (dts / dts[0]) ** 2, ":", color="#666666", label=r"$\propto dt^2$")
    ax[0].set_xlabel(r"time step $dt$  [$\hbar/mc^2$]")
    ax[0].set_ylabel("error")
    ax[0].set_title(f"Split-step vs exact propagator (order {order:.2f})")
    ax[0].legend()
    r = np.array(res)
    for j, L in enumerate([40.0, 80.0]):
        m = r[:, 1] == L
        ax[1].semilogx(r[m, 0], r[m, 3] / R_PI, "o-" if j == 0 else "x--", color=SERIES[j],
                       label=f"grid, box L = {L:.0f}")
    ax[1].axhline(A_an / R_PI, color="#666666", ls=":", label="continuum quadrature")
    ax[1].set_xlabel(r"grid spacing $dx$  [$\bar\lambda_C$]")
    ax[1].set_ylabel(r"first-period ZB amplitude / $R_\pi$")
    ax[1].set_title(r"Resolution, narrow packet $\sigma=0.05\,\bar\lambda_C$")
    ax[1].invert_xaxis()
    ax[1].legend()
    save(fig, "k5/zb_1d_checks.png")


if __name__ == "__main__":
    main()
