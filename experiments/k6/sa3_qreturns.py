"""K6.sa3 - B1 (last part): quantum return times of the survival probability F(t) = |<psi0|psi(t)>|^2.

F(t) = |sum_n p_n e^{-i E_n t}|^2 with p_n = |<n|psi0>|^2 fluctuates around IPR = sum p_n^2 = 1/D_eff.
Measured: mean waiting time tau_bar(F*) between entries into {F >= F*} (event-safe stepping on
delta = sqrt(2(1 - sqrt F)), Lipschitz constant dE/hbar, same kernel as sa3_kac_returns.py).
Systems: equal-weight random spectra (M = 8, 16, 32 levels, E_n ~ U(0, 2pi));
random-field XXZ chain (J = Delta = 1, W = 1, Sz = 0) N = 6 (D = 20) and N = 8 (D = 70), Neel start;
GOE D = 20, 70 (spectral std 1), start = basis vector.
Predictions (research/SCRATCHPAD.md [K6.sa3] 14:59 Q7 and 15:31 Q7b, posted before this ran):
  Rice/random phasors:  tau_bar = sqrt(pi/(lam2 F* D_eff)) exp(F* D_eff),  lam2 = sum p^2 (E-Ebar_w)^2 / sum p^2
  large-deviation fix:  x exp(F*^2 s4 / (4 s2^4)),  s_k = sum p_n^k
  few levels, F* -> 1:  Kac torus law (2 pi)^(M-1) sqrt(prod p) / (V_{M-2} delta^(M-2) dE).
Added after the first run (not a prediction): the exact Kac flux of the ergodic flow on T^D, i.e. the
up-crossing rate (1/2) E[|dF/dt| delta(F - F*)] under uniform phases, evaluated by Monte Carlo.
Run from the project root:  .venv/bin/python experiments/k6/sa3_qreturns.py      (~3 min)
"""
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit
from scipy.special import gamma

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "experiments/k6"))
from common import style, save, SERIES, INK2  # noqa: E402
from sa3_kac_returns import scan  # noqa: E402
from sa3_chain import basis, hamiltonian  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

style()


def preds(E, p, Fs):
    s2, s4 = np.sum(p ** 2), np.sum(p ** 4)
    Deff = 1 / s2
    w = p ** 2 / s2
    lam2 = np.sum(w * (E - np.sum(w * E)) ** 2)
    rice = np.sqrt(np.pi / (lam2 * Fs * Deff)) * np.exp(Fs * Deff)
    ld = rice * np.exp(Fs ** 2 * s4 / (4 * s2 ** 4))
    M = p.size
    dE = np.sqrt(p @ (E - p @ E) ** 2)
    d = np.sqrt(2 * (1 - np.sqrt(Fs)))
    k = M - 2
    Vk = np.pi ** (k / 2) / gamma(k / 2 + 1)
    with np.errstate(over="ignore"):
        kac = (2 * np.pi) ** (M - 1) * np.sqrt(np.prod(p)) / (Vk * d ** k * dE)
    return rice, ld, kac, Deff, lam2, dE


@njit(cache=False)
def kac_flux_mc(E, p, Fs, hs, nsamp, seed):
    """Exact Kac flux for the ergodic flow on T^D: up-crossing rate of F = |sum p e^{i phi}|^2 at F*,
    = (1/2) E_uniform[ |dF/dt| delta(F - F*) ], estimated with bins of width h around each F*."""
    np.random.seed(seed)
    D = E.size
    nF = Fs.size
    acc = np.zeros(nF)
    cnt = np.zeros(nF, dtype=np.int64)
    for _ in range(nsamp):
        ar = 0.0
        ai = 0.0
        br = 0.0
        bi = 0.0
        for k in range(D):
            ph = 2.0 * np.pi * np.random.random()
            c = np.cos(ph)
            s_ = np.sin(ph)
            ar += p[k] * c
            ai += p[k] * s_
            br += p[k] * E[k] * c
            bi += p[k] * E[k] * s_
        F = ar * ar + ai * ai
        Fdot = 2.0 * (ar * bi - ai * br)  # 2 Im(conj(A) B)
        for j in range(nF):
            if abs(F - Fs[j]) < 0.5 * hs[j]:
                acc[j] += abs(Fdot)
                cnt[j] += 1
    rate = 0.5 * acc / (nsamp * hs)
    return rate, cnt


def run(E, p, Fs, T):
    d = np.sqrt(2 * (1 - np.sqrt(Fs)))  # decreasing in F*
    order = np.argsort(d)[::-1]
    deltas = d[order]
    dE = np.sqrt(p @ (E - p @ E) ** 2)
    nent, npass, nstep, _ = scan(np.zeros(E.size), E / (2 * np.pi), p, dE, deltas, T, 0.02 * deltas[-1] / dE)
    n = np.empty_like(nent)
    n[order] = nent
    return n, nstep


def main():
    t_all = time.time()
    rng = np.random.default_rng(7)
    scan(np.array([1.0]), np.array([0.0]), np.array([1.0]), 1.0, np.array([0.5]), 1.0, 0.01)
    systems = []  # (name, E, p, x_max = largest F* D_eff probed, T_run); budgets set for <= ~2 min total
    for M, xmax, T in [(8, 7.6, 3e6), (16, 9.0, 6e5), (32, 10.0, 1e6)]:
        E = rng.uniform(0, 2 * np.pi, M)
        systems.append((f"equal weights, M={M}", E, np.full(M, 1 / M), xmax, T))
    for N, xmax, T in [(6, 8.0, 1e6), (8, 9.0, 1e6)]:
        st, idx, spins = basis(N)
        h = rng.uniform(-1, 1, N)
        H, diag, bonds = hamiltonian(N, h, st, idx, spins)
        E, V = np.linalg.eigh(H)
        neel = idx[sum(1 << i for i in range(0, N, 2))]
        systems.append((f"XXZ chain N={N} (D={st.size}), W=1, Néel", E, V[neel] ** 2, xmax, T))
    for D, xmax, T in [(20, 6.0, 1e6), (70, 9.0, 1e6)]:
        A = rng.normal(size=(D, D))
        E, V = np.linalg.eigh((A + A.T) / np.sqrt(2 * D))
        systems.append((f"GOE D={D}", E, V[0] ** 2, xmax, T))
    res = []
    print("=" * 96)
    print("quantum return times: tau_bar(F*) = mean time between entries into {F >= F*}")
    print("=" * 96)
    kac_flux_mc(np.array([0.0, 1.0]), np.array([0.5, 0.5]), np.array([0.5]), np.array([0.1]), 10, 1)
    MC = {"equal weights, M=8": 6e7, "XXZ chain N=6": 6e7, "GOE D=20": 6e7, "XXZ chain N=8": 2.5e7}
    for name, E, p, xmax, T in systems:
        Deff = 1 / np.sum(p ** 2)
        Fs = np.linspace(2.0, min(xmax, 0.95 * Deff), 10) / Deff
        rice, ld, kac, Deff, lam2, dE = preds(E, p, Fs)
        t0 = time.time()
        n, nstep = run(E, p, Fs, T)
        tau = T / np.maximum(n, 1)
        print(f"\n{name}: D_eff = {Deff:.2f}, sqrt(lam2) = {np.sqrt(lam2):.3f}, dE = {dE:.3f}, T = {T:.0e}, "
              f"{nstep:.2e} steps, {time.time()-t0:.1f} s", flush=True)
        nmc = [v for k_, v in MC.items() if name.startswith(k_)]
        if nmc:
            t1 = time.time()
            hs = np.minimum(0.3 / Deff, 0.1 * (1 - Fs))
            rate, cnt = kac_flux_mc(E, p, Fs, hs, int(nmc[0]), 11)
            kmc = np.where(cnt >= 20, 1 / np.maximum(rate, 1e-300), np.nan)
            print(f"    exact Kac flux by Monte Carlo over uniform phases: {int(nmc[0]):.1e} samples, "
                  f"{time.time()-t1:.1f} s", flush=True)
        else:
            kmc = np.full(Fs.size, np.nan)
            cnt = np.zeros(Fs.size, dtype=int)
        res.append((name, Fs, tau, n, rice, ld, kac, Deff, lam2, kmc))
        print("    F*      F*Deff  entries    tau_bar     Rice      Rice*LD     Kac(torus)  meas/Rice  meas/(Rice*LD)"
              "  Kac-MC (bin count)  meas/Kac-MC")
        for j in range(Fs.size):
            print(f"    {Fs[j]:.4f}  {Fs[j]*Deff:6.2f}  {n[j]:8d}  {tau[j]:10.4g}  {rice[j]:10.4g}  {ld[j]:10.4g}  "
                  f"{kac[j]:10.4g}  {tau[j]/rice[j]:8.3f}  {tau[j]/ld[j]:8.3f}   {kmc[j]:10.4g} ({cnt[j]:7d})  "
                  f"{tau[j]/kmc[j]:7.3f}", flush=True)
    # ---------------- figure
    fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.5))
    for j, (name, Fs, tau, n, rice, ld, kac, Deff, lam2, kmc) in enumerate(res[:3]):
        ok = n >= 10
        ax[0].semilogy(Fs[ok], tau[ok], "o", ms=3.5, color=SERIES[j], label=name)
        ax[0].semilogy(Fs, rice, "-", lw=1, color=SERIES[j], alpha=0.7)
        ax[0].semilogy(Fs, ld, "--", lw=1, color=SERIES[j], alpha=0.7)
        kk = (kac < 10 * tau.max()) & (Fs > 0.5) & (j == 0)  # torus law only meaningful for few levels
        ax[0].semilogy(Fs[kk], kac[kk], ":", lw=1.4, color=SERIES[j])
        ax[0].semilogy(Fs, kmc, "+", ms=8, color=SERIES[j])
    ax[0].plot([], [], "k-", lw=1, label="Rice (random phasors)")
    ax[0].plot([], [], "k--", lw=1, label="Rice × large-deviation term")
    ax[0].plot([], [], "k:", lw=1.4, label="Kac torus power law (F*→1)")
    ax[0].plot([], [], "k+", ms=8, label="exact Kac flux (Monte Carlo)")
    ax[0].set_xlabel("return threshold F*  (overlap with the start)")
    ax[0].set_ylabel("mean waiting time  [1/ω units]")
    ax[0].set_title("Equal-weight levels: exponential in F*·M,\nbending over to Kac's power law near 100%")
    ax[0].legend(loc="upper left", fontsize=7)
    for j, (name, Fs, tau, n, rice, ld, kac, Deff, lam2, kmc) in enumerate(res[3:]):
        ok = n >= 10
        x = Fs * Deff
        norm = np.sqrt(lam2 * Fs * Deff / np.pi)
        col = SERIES[j + 3]
        ax[1].semilogy(x[ok], (tau * norm)[ok], "o", ms=3.5, color=col, label=f"{name} (D_eff={Deff:.0f})")
        ax[1].semilogy(x, ld * norm, "--", lw=1, color=col, alpha=0.8)
        ax[1].semilogy(x, kmc * norm, "+", ms=8, color=col)
    xx = np.linspace(1.8, 9.2, 100)
    ax[1].semilogy(xx, np.exp(xx), "-", color=INK2, lw=1, label="e^{F*·D_eff}  (Rice, no fit)")
    ax[1].plot([], [], "k--", lw=1, label="Rice × large-deviation term (own p_n)")
    ax[1].plot([], [], "k+", ms=8, label="exact Kac flux (Monte Carlo)")
    ax[1].set_xlabel("F* · D_eff   (D_eff = 1/Σp_n² = effective number of occupied levels)")
    ax[1].set_ylabel("τ̄ · √(λ₂F*D_eff/π)")
    ax[1].set_title("Spin chains and GOE: exponential in F*·D_eff\n(D_eff grows like e^S)")
    ax[1].legend(loc="upper left", fontsize=7)
    fig.tight_layout()
    save(fig, "k6/sa3_qreturns.png")
    print(f"\ntotal runtime {time.time()-t_all:.0f} s")


if __name__ == "__main__":
    main()
