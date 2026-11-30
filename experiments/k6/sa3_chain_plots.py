"""K6.sa3 - B1 figures and tables from experiments/k6/sa3_chain_results.npz (run sa3_chain.py first).

Figures: figures/k6/sa3_porter_thomas.png, figures/k6/sa3_meter.png, figures/k6/sa3_thermal.png.
Run from the project root:  .venv/bin/python experiments/k6/sa3_chain_plots.py     (~5 s)
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

style()
R = np.load(ROOT / "experiments/k6/sa3_chain_results.npz")
NS = [8, 10, 12, 14]
DS = {8: 70, 10: 252, 12: 924, 14: 3432}
WS = [0.5, 1.0, 8.0]
G1 = np.exp(np.euler_gamma - 1)
G2 = 2 * np.exp(np.euler_gamma - 2)


def hist(ax, x, color, label, bins):
    h, e = np.histogram(x, bins=bins, density=True)
    c = 0.5 * (e[1:] + e[:-1])
    ok = h > 0
    ax.semilogy(c[ok], h[ok], "o", ms=3, color=color, label=label)


def ks_exp(x):
    x = np.sort(x)
    F = 1 - np.exp(-x)
    n = x.size
    return np.max(np.maximum(np.arange(1, n + 1) / n - F, F - np.arange(n) / n))


def main():
    # ---------------------------------------------------------------- table
    print("=" * 100)
    print("B1 summary (means over realisations; meter = e^S/D)")
    print("=" * 100)
    print(" N    D    W    <r>     snap(mid) diag(mid) snap/(0.655 diag)  snap(Neel) diag(Neel)  eig    eig(local-mean)"
          "  imb_DE  beta_Neel  D*m_start(mid)")
    for N in NS:
        for W in WS:
            k = f"N{N}_W{W:g}_"
            sm, dm = R[k + "late_mid"].mean(), R[k + "diag_mid"].mean()
            print(f"{N:2d} {DS[N]:5d} {W:4.1f}  {R[k+'r'].mean():.4f}  {sm:.4f}    {dm:.4f}    {sm/(G1*dm):.4f}"
                  f"             {R[k+'late_neel'].mean():.4f}    {R[k+'diag_neel'].mean():.4f}     "
                  f"{R[k+'eig_meter'].mean():.4f} {R[k+'eig_meter_scaled'].mean():.4f}         "
                  f"{R[k+'imb_neel_DE'].mean():6.3f}  {np.nanmean(R[k+'beta_neel']):7.3f}    {R[k+'return_mid'].mean():.2f}")
        g = f"GOE{DS[N]}_"
        print(f"   GOE D={DS[N]}:  <r>={R[g+'r'].mean():.4f}  snap={R[g+'late'].mean():.4f}  diag={R[g+'diag'].mean():.4f}"
              f"  snap/(0.655 diag)={R[g+'late'].mean()/(G1*R[g+'diag'].mean()):.4f}  eig={R[g+'eig'].mean():.4f}"
              f"  D*m_start={R[g+'ret'].mean():.3f}  Deff/D={R[g+'deff'].mean()/DS[N]:.3f}")
    print(f"reference: e^(gamma-1) = {G1:.4f} (complex PT), 2 e^(gamma-2) = {G2:.4f} (real PT); "
          "GOE <r> = 0.5307, Poisson 0.3863 (Atas et al. 2013)")
    k = "N14_W1_"
    print(f"\nKS distance to Exp(1): chain N=14 W=1 mid raw D p = {ks_exp(R[k+'hist_mid_raw']):.4f}, "
          f"scaled p/m = {ks_exp(R[k+'hist_mid_scaled']):.4f}; GOE 3432 raw = {ks_exp(R['GOE3432_hist_raw']):.4f}; "
          f"W=8 Neel scaled = {ks_exp(R['N14_W8_hist_neel_scaled']):.4f}")
    print("\ndiagonal ensemble vs thermal (mean |DE - X| over sites/bonds, mean over realisations)")
    print(" N    D    W   start   |DE-can| Sz   |DE-mc| Sz   |DE-can| bond   |DE-mc| bond")
    for W in WS:
        for N in NS:
            k = f"N{N}_W{W:g}_"
            print(f"{N:2d} {DS[N]:5d} {W:4.1f}  mid    {R[k+'dev_can_sz'].mean():.5f}      {R[k+'dev_mc_sz'].mean():.5f}"
                  f"      {R[k+'dev_can_b'].mean():.5f}       {R[k+'dev_mc_b'].mean():.5f}")
            print(f"{N:2d} {DS[N]:5d} {W:4.1f}  Neel   {R[k+'dev_can_sz_neel'].mean():.5f}      "
                  f"{R[k+'dev_mc_sz_neel'].mean():.5f}      {R[k+'dev_can_b_neel'].mean():.5f}       "
                  f"{R[k+'dev_mc_b_neel'].mean():.5f}")
    for W in [1.0, 8.0]:
        for st in ["", "_neel"]:
            for obs in ["mc_sz", "can_sz", "mc_b", "can_b"]:
                y = np.array([R[f"N{N}_W{W:g}_dev_{obs}{st}"].mean() for N in NS])
                sl = np.polyfit(np.log([DS[N] for N in NS]), np.log(y), 1)[0]
                print(f"  W={W:g} start={'Neel' if st else 'mid'} {obs:7s}: slope d ln|dev| / d ln D = {sl:+.3f}")

    # ---------------------------------------------------------------- Porter-Thomas figure
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    bins = np.linspace(0, 12, 49)
    hist(ax[0], R["GOE3432_hist_raw"], SERIES[0], "GOE D=3432: D·p_s", bins)
    hist(ax[0], R["N14_W1_hist_mid_raw"], SERIES[1], "chain N=14, W=1: D·p_s (raw)", bins)
    hist(ax[0], R["N14_W1_hist_mid_scaled"], SERIES[2], "chain N=14, W=1: p_s / ⟨p_s⟩_time", bins)
    hist(ax[0], R["N14_W8_hist_mid_raw"], SERIES[7], "chain N=14, W=8 (MBL-like): D·p_s", bins)
    xx = np.linspace(0.01, 12, 200)
    ax[0].semilogy(xx, np.exp(-xx), "-", color=INK2, lw=1.2, label="complex Porter–Thomas e^(−x)")
    ax[0].semilogy(xx, np.exp(-xx / 2) / np.sqrt(2 * np.pi * xx), "--", color=INK2, lw=1, label="real Porter–Thomas (χ²₁)")
    ax[0].set_ylim(1e-5, 30)
    ax[0].set_xlabel("x = share relative to its mean")
    ax[0].set_ylabel("probability density")
    ax[0].set_title("Snapshot shares |⟨s|ψ(t)⟩|² (late times):\nexponential = complex Porter–Thomas")
    ax[0].legend(loc="upper right", fontsize=7)
    hist(ax[1], R["GOE3432_hist_eig"], SERIES[0], "GOE D=3432 eigenvectors: D·|⟨s|n⟩|²", bins)
    hist(ax[1], R["N14_W1_hist_eig_raw"], SERIES[1], "chain N=14, W=1: raw", bins)
    hist(ax[1], R["N14_W1_hist_eig_scaled"], SERIES[2], "chain N=14, W=1: ÷ local mean", bins)
    ax[1].semilogy(xx, np.exp(-xx / 2) / np.sqrt(2 * np.pi * xx), "--", color=INK2, lw=1, label="real Porter–Thomas (χ²₁)")
    ax[1].semilogy(xx, np.exp(-xx), "-", color=INK2, lw=1.2, label="complex Porter–Thomas e^(−x)")
    ax[1].set_ylim(1e-5, 30)
    ax[1].set_xlabel("x = share relative to its mean")
    ax[1].set_ylabel("probability density")
    ax[1].set_title("Eigenvector shares (real Hamiltonian):\nreal Porter–Thomas χ²₁")
    ax[1].legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    save(fig, "k6/sa3_porter_thomas.png")

    # ---------------------------------------------------------------- meter figure
    T = R["TIMES"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    tt = T[1:]
    ax[0].semilogx(tt, R["GOE3432_meter_t"].mean(0)[1:], color=SERIES[0], label="GOE D=3432 (t in 1/σ_H)")
    ax[0].semilogx(tt, R["N14_W1_meter_t_mid"].mean(0)[1:], color=SERIES[1], label="chain W=1, mid-spectrum start")
    ax[0].semilogx(tt, R["N14_W1_meter_t_neel"].mean(0)[1:], color=SERIES[2], label="chain W=1, Néel start")
    ax[0].semilogx(tt, R["N14_W8_meter_t_neel"].mean(0)[1:], color=SERIES[7], label="chain W=8 (MBL-like), Néel")
    ax[0].axhline(G1, color=INK2, lw=0.8, ls="--")
    ax[0].text(0.025, G1 + 0.015, "e^(γ−1) = 0.655 (K1's classical snapshot)", fontsize=7, color=INK2)
    ax[0].set_xlabel("time t  [ħ/J]")
    ax[0].set_ylabel("equality meter e^S / D")
    ax[0].set_title("N=14 (D=3432): the snapshot meter rises\nto a plateau below 0.655")
    ax[0].legend(loc="center left", fontsize=7)
    ax[0].set_ylim(0, 0.75)
    Ns = np.array(NS)
    ax[1].plot(Ns, [R[f"GOE{DS[N]}_late"].mean() for N in NS], "o-", color=SERIES[0], label="GOE snapshot")
    for j, (W, st, lab, col) in enumerate([(1.0, "mid", "chain W=1 mid", SERIES[1]),
                                           (1.0, "neel", "chain W=1 Néel", SERIES[2]),
                                           (8.0, "neel", "chain W=8 Néel", SERIES[7])]):
        ax[1].plot(Ns, [R[f"N{N}_W{W:g}_late_{st}"].mean() for N in NS], "o-", color=col, label=lab + " snapshot")
        ax[1].plot(Ns, [G1 * R[f"N{N}_W{W:g}_diag_{st}"].mean() for N in NS], "x", ms=7, color=col)
    ax[1].plot([], [], "kx", label="0.655 × time-averaged meter (prediction)")
    ax[1].axhline(G1, color=INK2, lw=0.8, ls="--")
    ax[1].set_xlabel("chain length N   (D = 70, 252, 924, 3432)")
    ax[1].set_ylabel("late-time e^S / D")
    ax[1].set_title("Snapshot meter = 0.655 × time-averaged meter")
    ax[1].legend(loc="lower right", bbox_to_anchor=(1.0, 0.07), fontsize=7)
    ax[1].set_xticks(NS)
    ax[1].set_ylim(0, 0.75)
    fig.tight_layout()
    save(fig, "k6/sa3_meter.png")

    # ---------------------------------------------------------------- thermal figure
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    Dv = np.array([DS[N] for N in NS])
    for (W, st, lab, col, mk) in [(1.0, "", "W=1 mid start", SERIES[1], "o"), (1.0, "_neel", "W=1 Néel", SERIES[2], "s"),
                                  (8.0, "_neel", "W=8 Néel", SERIES[7], "^")]:
        ax.loglog(Dv, [R[f"N{N}_W{W:g}_dev_mc_sz{st}"].mean() for N in NS], mk + "-", color=col,
                  label=f"{lab}: |DE − microcanonical|")
        ax.loglog(Dv, [R[f"N{N}_W{W:g}_dev_can_sz{st}"].mean() for N in NS], mk + "--", color=col, mfc="none",
                  label=f"{lab}: |DE − canonical|")
    ax.loglog(Dv, 0.3 * Dv ** -0.5, ":", color=INK2, lw=1, label="∝ D^(−1/2)")
    ax.set_xlabel("Hilbert-space dimension D")
    ax.set_ylabel("mean |⟨Sᶻ_i⟩_DE − ⟨Sᶻ_i⟩_thermal|")
    ax.set_title("Time average vs thermal prediction (local spins)")
    ax.legend(loc="lower left", fontsize=6.5)
    fig.tight_layout()
    save(fig, "k6/sa3_thermal.png")


if __name__ == "__main__":
    main()
