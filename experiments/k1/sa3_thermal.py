"""K1.sa3 (b): statistics of the equalised (thermalised) FPUT state, and the beta-FPUT parity check.

1. Thermalised runs (after a burn-in >> t_eq): mean INSTANTANEOUS xi = e^S/N and PR/N of the mode shares,
   compared with the Dirichlet(1,...,1) (= Boltzmann, uniform on the simplex) Monte-Carlo value (P4).
   Block-averaged standard errors. Also measures T = <P_k^2> and s2 = <omega_k^2 Q_k^2> and the
   "two-gamma" refinement: E_k = K_k + U_k with K ~ Gamma(1/2, T), U ~ Gamma(1/2, s2).
2. Distribution of N*e_k over modes and times vs Beta(1,N-1) (exact Dirichlet marginal) and e^{-x}.
3. Parity: beta-FPUT, mode 1, noise = 0 vs 1e-8 (energy fraction in the other modes).
Figures: figures/k1/sa3_dirichlet.png, figures/k1/sa3_parity_beta.png
"""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import fput as F  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402


def snapshots(N, alpha, beta, state, n, spacing, dt):
    """n phase-space snapshots separated by `spacing` (continuing from `state`)."""
    qs, ps = np.empty((n, N)), np.empty((n, N))
    H0, err = None, 0.0
    for i in range(n):
        _, _, _, info = F.run_fput(N, alpha, beta, state0=state, t_max=spacing, dt=dt, n_samples=2,
                                   full=True)
        state = (info["q"], info["p"])
        if H0 is None:
            H0 = info["H"][0]
        err = max(err, abs(info["H"][-1] - H0) / H0)
        qs[i], ps[i] = state
    return qs, ps, err, state


def block_se(x, nb=20):
    b = np.array_split(x, nb)
    m = np.array([bb.mean() for bb in b])
    return m.std(ddof=1) / np.sqrt(nb)


def two_gamma_xi(N, T, s2, n=100000, seed=2):
    rng = np.random.default_rng(seed)
    E = rng.gamma(0.5, T, size=(n, N)) + rng.gamma(0.5, s2, size=(n, N))
    e = E / E.sum(1, keepdims=True)
    return F.xi(e).mean(), F.pr(e).mean()


def thermal_case(N, alpha, beta, eps, burn, dt, n=8000, spacing=200.0, noise=0.0):
    t0 = time.time()
    _, _, err0, info = F.run_fput(N, alpha, beta, energy=eps * N, t_max=burn, dt=dt, n_samples=201,
                                  noise=noise, full=True)
    qs, ps, err1, _ = snapshots(N, alpha, beta, (info["q"], info["p"]), n, spacing, dt)
    S, w = F.mode_matrix(N), F.omegas(N)
    Q, P = qs @ S.T, ps @ S.T
    K, U = 0.5 * P ** 2, 0.5 * (w * Q) ** 2
    E = K + U
    e = E / E.sum(1, keepdims=True)
    xi_i, pr_i = F.xi(e), F.pr(e)
    Tm, s2 = (2 * K).mean(), (2 * U).mean()
    d_xi, d_pr = F.dirichlet_xi(N, n=100000)
    g_xi, g_pr = two_gamma_xi(N, Tm, s2)
    xi_avg = F.xi(F.shares(E.mean(0)))[0]
    print(f"N={N:3d} {'alpha' if alpha else 'beta '} eps={eps:<6g} burn={burn:.0e}: "
          f"<xi_inst>={xi_i.mean():.4f}±{block_se(xi_i):.4f} (Dirichlet {d_xi:.4f}, two-gamma {g_xi:.4f});"
          f" <PR/N>={pr_i.mean():.4f}±{block_se(pr_i):.4f} (Dir {d_pr:.4f}, 2g {g_pr:.4f});"
          f" s2/T={s2/Tm:.3f}; xi(time-avg E_k)={xi_avg:.4f}; rel_err={max(err0, err1):.1e};"
          f" {time.time()-t0:.0f}s", flush=True)
    return dict(e=e, E=E, N=N, xi=xi_i, pr=pr_i, d_xi=d_xi, g_xi=g_xi, ratio=s2 / Tm, xi_avg=xi_avg,
                spacing=spacing)


def main():
    style()
    print("--- 1. instantaneous xi in the thermalised state vs Dirichlet (P4) ---")
    cases = {}
    for N in (16, 32, 64):
        cases[("beta", N, 0.1)] = thermal_case(N, 0.0, 1.0, 0.1, burn=2e5, dt=0.1, noise=1e-8)
    for eps in (0.03, 0.3, 1.0):
        cases[("beta", 32, eps)] = thermal_case(32, 0.0, 1.0, eps, burn=3e6 if eps < 0.1 else 2e5,
                                                dt=0.1 if eps < 0.3 else 0.05, noise=1e-8)
    cases[("alpha", 32, 0.01)] = thermal_case(32, 1.0, 0.0, 0.01, burn=2e6, dt=0.1)
    # dt-halving check on one case
    thermal_case(32, 0.0, 1.0, 0.1, burn=2e5, dt=0.05, noise=1e-8)

    # ---- figure: distribution of N e_k ----
    fig, ax = plt.subplots(figsize=(6.5, 4))
    x = np.linspace(0, 10, 400)
    bins = np.linspace(0, 10, 41)
    for i, key in enumerate([("beta", 16, 0.1), ("beta", 64, 0.1), ("alpha", 32, 0.01)]):
        c = cases[key]
        Ne = (c["N"] * c["e"]).ravel()
        h, b = np.histogram(Ne, bins=bins, density=True)
        ax.plot(0.5 * (b[1:] + b[:-1]), h, "o", ms=3.5, color=SERIES[i],
                label=f"{key[0]}-FPUT, N = {key[1]}, ε = {key[2]:g}")
    for i, N in enumerate((16, 64)):
        ax.plot(x, (N - 1) / N * (1 - x / N) ** (N - 2), "-", lw=0.9, color=SERIES[i], alpha=0.7,
                label=f"Dirichlet marginal Beta(1, N−1), N = {N}")
    ax.plot(x, np.exp(-x), "--", color="#333333", lw=1.0, label="Boltzmann  e$^{-x}$")
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 1.5)
    ax.set_xlabel("x = N · e$_k$  (mode energy in units of the mean)")
    ax.set_ylabel("probability density")
    ax.set_title("Equalised FPUT: mode-energy distribution over modes and times")
    ax.legend(fontsize=7, loc="lower left")
    save(fig, "k1/sa3_dirichlet.png")
    for key in [("beta", 16, 0.1), ("beta", 32, 0.1), ("beta", 64, 0.1), ("alpha", 32, 0.01)]:
        c = cases[key]
        Ne = (c["N"] * c["e"]).ravel()
        print(f"   {key}: mean N e = {Ne.mean():.3f}, var = {Ne.var():.3f} (Dirichlet var "
              f"{(c['N']-1)/(c['N']+1):.3f}), P(N e > 3) = {(Ne > 3).mean():.4f} "
              f"(Beta {(1-3/c['N'])**(c['N']-1):.4f}, e^-3 = {np.exp(-3):.4f})")

    # ---- 2b. xi of window-averaged energies vs window length W ----
    print("--- 2b. xi of the energies averaged over a window W (beta, eps=0.1, N=32 and alpha eps=0.01) ---")
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    for i, key in enumerate([("beta", 32, 0.1), ("beta", 32, 1.0), ("alpha", 32, 0.01)]):
        c = cases[key]
        E = c["E"]
        Ws, dev = [], []
        for m in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512):
            nb = len(E) // m
            if nb < 8:
                break
            Eb = E[: nb * m].reshape(nb, m, -1).mean(1)
            x = F.xi(F.shares(Eb))
            Ws.append(m * c["spacing"])
            dev.append(1 - x.mean())
        Ws, dev = np.array(Ws), np.array(dev)
        sl = np.polyfit(np.log(Ws[-5:]), np.log(dev[-5:]), 1)[0]
        print(f"   {key}: W = {Ws[0]:g}..{Ws[-1]:g}: 1-<xi_W> = " + ", ".join(f"{d:.4f}" for d in dev)
              + f"; slope (last 5) = {sl:.2f}")
        ax.plot(Ws, dev, "o-", color=SERIES[i], ms=4, label=f"{key[0]}-FPUT, N = 32, ε = {key[2]:g}")
        if key == ("beta", 32, 1.0):
            ref = (Ws, dev[-1] * Ws[-1] / Ws)
    ax.plot(*ref, "--", color="#555555", lw=0.9, label="∝ 1/W")
    ax.axhline(0.02, color="#999999", ls=":", lw=0.9)
    ax.text(Ws[0], 0.022, "a '98 %' plateau would sit here", fontsize=7, color="#777777")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("averaging window W (time units)")
    ax.set_ylabel("1 − ξ of the window-averaged energies")
    ax.set_title("Time-averaged equalisation has no plateau below 100 %")
    ax.legend(loc="lower left", fontsize=7)
    save(fig, "k1/sa3_window.png")

    # ---- 3. parity ----
    print("--- 3. beta-FPUT parity: even-mode share, N=32, eps=0.1 ---")
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    for i, noise in enumerate((0.0, 1e-8)):
        t, Ek, w, err, info = F.run_fput_log(32, 0.0, 1.0, energy=0.1 * 32, t_max=1e6, dt=0.1,
                                             n_per_chunk=400, t_first=10.0, noise=noise)
        ev = Ek[:, 1::2].sum(1) / Ek.sum(1)  # modes 2, 4, ... (0-based index 1, 3, ...)
        xi_c = F.xi(F.shares(F.weighted_running_mean(Ek, w)))
        k = np.where(ev > 0.25)[0]
        print(f"   noise={noise:g}: even share at t=1e2,1e3,1e4: {ev[np.searchsorted(t,1e2)]:.2e}, "
              f"{ev[np.searchsorted(t,1e3)]:.2e}, {ev[np.searchsorted(t,1e4)]:.2e}; first t with even "
              f"share > 0.25: {t[k[0]] if len(k) else np.nan:.3g}; final cum xi {xi_c[-1]:.3f}; "
              f"rel_err={err:.1e}")
        ax.plot(t[1:], np.maximum(ev[1:], 1e-36), color=SERIES[i], lw=1.0,
                label=f"seed energy in other modes = {noise:g}" + ("  (round-off only)" if noise == 0 else ""))
    ax.axhline(0.5, color="#777777", ls="--", lw=0.8, label="equal share: 16 of 32 modes are even")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-36, 2)
    ax.set_xlabel("time t")
    ax.set_ylabel("energy share in even modes (2, 4, …)")
    ax.set_title("β-FPUT, N = 32, ε = 0.1: the parity manifold breaks anyway")
    ax.legend(loc="lower right", fontsize=7)
    save(fig, "k1/sa3_parity_beta.png")


if __name__ == "__main__":
    main()
