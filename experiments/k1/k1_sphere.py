"""K1 headline figure: return or equalise? The share vector on the sphere.

Top row: the share vector a = (sqrt(s1), sqrt(s2), sqrt(s3)) on the unit sphere (positive octant).
  (a) RETURN, linear: 3 coupled oscillators (sites), energy started at site 1.
  (b) RETURN, nonlinear but low energy: the historic FPUT chain (N = 32, alpha = 1/4).
  (c) EQUALISE: FPUT chain at high energy (beta = 1, eps = 0.3).
  For the FPUT chain the 32 modes are grouped as [1], [2,3], [4..32]; the plotted shares are the TRUE
  energy fractions of these groups (no rescaling). The orange X marks the perfectly equal split:
  the centre (1,1,1)/sqrt3 for 3 oscillators, but sqrt(1/32, 2/32, 29/32) for the mode groups
  (equal energy in every one of the 32 modes puts 29/32 of it in the big group).
  NOTE the bases: (a) measures shares over OSCILLATORS (sites), (b, c) over WAVES (normal modes).
Bottom row: "how equal, in %" = xi = e^S/N of the shares (3 sites for (a), all 32 modes for (b, c)):
  thin = the instantaneous split (a snapshot), thick = the split averaged over time so far.
  Panel (a) also shows the same 3-oscillator chain measured over its 3 MODES: frozen for ever.

Run from the project root (about 10 s):
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k1/k1_sphere.py
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Line3DCollection  # noqa: E402

from common import AXIS, GRID, INK, INK2, SERIES, save, style  # noqa: E402
from fput import T1, run_fput  # noqa: E402
from sa2_linear import linear_share_path  # noqa: E402

N = 32
GROUPS = [[1], [2, 3], list(range(4, N + 1))]
SIZES = np.array([len(g) for g in GROUPS], dtype=float)
TIME_CMAP = LinearSegmentedColormap.from_list("time", ["#c9def7", SERIES[0], "#0d3b73"])


def xi(s):
    s = np.atleast_2d(s)
    with np.errstate(divide="ignore", invalid="ignore"):
        lg = np.where(s > 0, np.log(np.where(s > 0, s, 1.0)), 0.0)
    return np.exp(-(s * lg).sum(1)) / s.shape[1]


def cum_xi(s):
    """xi of the shares averaged from t = 0 up to each sample (uniform sampling)."""
    cm = np.cumsum(s, axis=0) / np.arange(1, len(s) + 1)[:, None]
    return xi(cm / cm.sum(1, keepdims=True))


def group_sphere(Ek):
    """True energy fractions of the mode groups -> point on the unit sphere."""
    g = np.stack([Ek[:, np.asarray(G) - 1].sum(1) for G in GROUPS], axis=1)
    g /= g.sum(1, keepdims=True)
    return np.sqrt(g)


def chain_mode_shares(N=3, omega0=1.0, kappa=0.1):
    """Normal-mode energy shares of the fixed-end chain started with x_1 = 1, p = 0 (constant in time)."""
    K = np.diag(np.full(N, omega0**2 + 2 * kappa)) - kappa * (np.eye(N, k=1) + np.eye(N, k=-1))
    w2, U = np.linalg.eigh(K)
    E = 0.5 * w2 * U[0, :]**2
    return E / E.sum()


def draw_octant(ax, corners):
    """Positive octant of the unit sphere seen straight down the diagonal (1,1,1):
    a curved triangle whose corners are 'everything in one form' and whose centre is 'equal split'."""
    u = np.linspace(0, np.pi / 2, 10)[1:-1]
    ph = np.linspace(0, np.pi / 2, 80)
    for th in u:                                   # light interior grid
        ax.plot(np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th) * np.ones_like(ph),
                color=GRID, lw=0.6, zorder=1)
        ax.plot(np.sin(ph) * np.cos(th), np.sin(ph) * np.sin(th), np.cos(ph), color=GRID, lw=0.6, zorder=1)
    for (i, j) in ((0, 1), (1, 2), (2, 0)):        # the three edges (one form empty)
        e = np.zeros((len(ph), 3)); e[:, i] = np.cos(ph); e[:, j] = np.sin(ph)
        ax.plot(*e.T, color=AXIS, lw=1.2, zorder=1)
    for k, txt in enumerate(corners):
        v = np.zeros(3); v[k] = 1.0
        if k == 2:                                 # top corner: label to its right, clear of the title
            ax.text(*(1.0 * v), "   " + txt.replace("\n", " "), fontsize=8, color=INK2, ha="left",
                    va="center", zorder=6)
        else:
            ax.text(*(1.13 * v), txt, fontsize=8, color=INK2, ha="center", va="center", zorder=6)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_zlim(0, 1)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=np.degrees(np.arcsin(1 / np.sqrt(3))), azim=45)
    ax.set_axis_off()


def path_on_sphere(ax, a, t, title, corners, target, extra=None):
    draw_octant(ax, corners)
    seg = np.stack([a[:-1], a[1:]], axis=1)
    lc = Line3DCollection(seg, cmap=TIME_CMAP, lw=1.2, zorder=2)
    lc.set_array(t[:-1])
    ax.add_collection(lc)
    c = np.asarray(target, dtype=float)
    ax.scatter(*(1.01 * a[0]), s=60, color=INK, depthshade=False, label="start", zorder=7)
    ax.scatter(*(1.01 * c), s=110, marker="X", color=SERIES[1], edgecolor="white", linewidth=0.8,
               depthshade=False, label="perfectly equal split", zorder=8)
    if extra is not None:
        ax.scatter(*(1.01 * extra), s=150, marker="*", color=SERIES[2], edgecolor="white", linewidth=0.8,
                   depthshade=False, label="time average of the split", zorder=9)
    ax.set_title(title, fontsize=10, pad=14)
    ax.legend(loc="upper left", fontsize=7, bbox_to_anchor=(-0.02, 1.0))
    return lc


def meter(ax, t, inst, cum, title, refs, xlabel, legend_loc="lower right", frozen=None):
    ax.plot(t, 100 * inst, color=SERIES[4], lw=0.5, alpha=0.6, label="snapshot (split at that instant)")
    ax.plot(t, 100 * cum, color=SERIES[0], lw=2.0, label="time-averaged split so far")
    if frozen is not None:
        ax.plot(t, np.full_like(t, 100 * frozen[0]), color=SERIES[2], lw=2.0, ls="--", label=frozen[1])
    for y, txt, dy in refs:
        ax.axhline(y, color=INK2, lw=0.8, ls=":")
        ax.text(t[1], y + dy, txt, fontsize=7, color=INK2, va="center")
    ax.set_xscale("log")
    ax.set_ylim(0, 105)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("how equal: ξ = e^S/N  [%]")
    ax.set_title(title, fontsize=10)
    ax.legend(loc=legend_loc, fontsize=7)


def main():
    style()
    print("K1 headline figure: return (linear, FPUT low energy) vs equalise (FPUT high energy)")
    # ---- (a) linear, 3 sites
    tA, aA = linear_share_path(N=3, omega0=1.0, kappa=0.1, t_max=250.0, n_samples=5000, init="site1")
    d = np.linalg.norm(aA - aA[0], axis=1)
    beat = (tA > 60)
    i_ret = np.argmin(np.where(beat, d, 9))
    tAl, aAl = linear_share_path(N=3, omega0=1.0, kappa=0.1, t_max=3e4, n_samples=60001, init="site1")
    sA = aAl**2
    avgA = np.sqrt(sA.mean(0))
    xiA, cxiA = xi(sA), cum_xi(sA)
    print(f"  (a) linear N=3: closest return after one beat: |a-a0| = {d[i_ret]:.3f} at t = {tA[i_ret]:.0f}; "
          f"time-average a = {np.round(avgA, 3)}, xi(time-average) = {cxiA[-1]:.4f}, "
          f"mean snapshot xi = {xiA.mean():.3f}")

    # ---- (b) FPUT low energy (historic), (c) FPUT high energy
    tB, EB, errB = run_fput(N, 0.25, 0.0, amp=1.0, t_max=1.1e4, dt=0.1, n_samples=4001)
    aB = group_sphere(EB)
    g3max = (aB[:, 2]**2).max()
    g2max = (aB[:, 1]**2).max()
    e1 = EB[:, 0] / EB.sum(1)
    iB = np.argmax(np.where(tB / T1(N) > 100, e1, 0))
    tC, EC, errC = run_fput(N, 0.0, 1.0, energy=0.3 * N, t_max=2e4, dt=0.05, n_samples=4001, noise=1e-8)
    aC = group_sphere(EC)
    late = tC > 5e3
    avgC = np.sqrt((aC[late]**2).mean(0))
    print(f"  (b) FPUT alpha=1/4, eps={EB[0].sum()/N:.1e}: mode-1 share back to {e1[iB]:.4f} at "
          f"t = {tB[iB]/T1(N):.1f} T1; rel. energy error {errB:.1e}")
    target = np.sqrt(SIZES / SIZES.sum())
    print(f"  (b) largest share during the excursion: modes 2-3 {g2max:.3f}, modes 4-32 {g3max:.3f}")
    print(f"  (c) FPUT beta=1, eps=0.3: late sphere point {np.round(avgC, 3)} "
          f"(equal-split target {np.round(target, 3)}); rel. energy error {errC:.1e}")
    sm = chain_mode_shares()
    xi_modesA = xi(sm)[0]
    print(f"  (a) the same chain over its 3 modes: shares {np.round(sm, 3)} frozen, xi = {xi_modesA:.3f}")

    # long runs for the meters
    tBl, EBl, errBl = run_fput(N, 0.25, 0.0, amp=1.0, t_max=1e5, dt=0.1, n_samples=20001)
    tCl, ECl, errCl = run_fput(N, 0.0, 1.0, energy=0.3 * N, t_max=1e5, dt=0.05, n_samples=20001, noise=1e-8)
    sB, sC = EBl / EBl.sum(1, keepdims=True), ECl / ECl.sum(1, keepdims=True)
    xiB, cxiB, xiC, cxiC = xi(sB), cum_xi(sB), xi(sC), cum_xi(sC)
    snapC = xiC[tCl > 1e4].mean()
    print(f"  meters: (b) xi of time-average at t=1e5: {cxiB[-1]:.3f}, snapshot mean {xiB.mean():.3f}; "
          f"(c) xi of time-average at t=1e5: {cxiC[-1]:.4f}, snapshot mean (t>1e4) {snapC:.3f} "
          f"(Dirichlet 0.668); energy errors {errBl:.1e}, {errCl:.1e}")

    # ---- figure
    fig = plt.figure(figsize=(15, 9.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.45, 1], hspace=0.16, wspace=0.12)
    ax1, ax2, ax3 = (fig.add_subplot(gs[0, k], projection="3d", computed_zorder=False) for k in range(3))
    lab_sites = ("all in\noscillator 1", "all in\noscillator 2", "all in\noscillator 3")
    lab_modes = ("all in\nmode 1", "all in\nmodes 2–3", "all in\nmodes 4–32")
    lc1 = path_on_sphere(ax1, aA, tA, "RETURN · 3 coupled oscillators (linear)\n"
                         "split over the 3 oscillators\nout and back, never settles", lab_sites, np.ones(3) / np.sqrt(3),
                         extra=avgA)
    lc2 = path_on_sphere(ax2, aB, tB / T1(N), "RETURN · FPUT chain, low energy\nsplit over its 32 waves (modes)\n"
                   f"after {tB[iB]/T1(N):.0f} swings {100*e1[iB]:.1f}% is back in mode 1", lab_modes, target)
    lc3 = path_on_sphere(ax3, aC, tC / T1(N), "EQUALISE · FPUT chain, high energy\nsplit over its 32 waves (modes)\n"
                   "wanders to the equal split and jitters around it", lab_modes, target, extra=avgC)
    for ax, lc, lab in ((ax1, lc1, "time t  (1/ω₀)"), (ax2, lc2, "time  (swings of mode 1)"),
                        (ax3, lc3, "time  (swings of mode 1)")):
        cb = fig.colorbar(lc, ax=ax, shrink=0.45, pad=0.0, location="bottom")
        cb.set_label(lab, fontsize=8)
        cb.ax.tick_params(labelsize=7)

    b1, b2, b3 = (fig.add_subplot(gs[1, k]) for k in range(3))
    meter(b1, tAl[1:], xiA[1:], cxiA[1:], f"3 oscillators: average stops at {100*cxiA[-1]:.1f}%",
          [(100, "100% = perfectly equal", 3.0), (100 * cxiA[-1], f"dotted {100*cxiA[-1]:.1f}%:\nwhere the\naverage stops", -16)],
          "time t  (1/ω₀)", legend_loc="lower right",
          frozen=(xi_modesA, f"same chain measured over its 3 modes: frozen at {100*xi_modesA:.0f}%"))
    meter(b2, tBl[1:], xiB[1:], cxiB[1:], "FPUT, low energy: stays far from equal",
          [(100, "100%", 3.0)], "time t  (√(m/κ); one swing = 66)", legend_loc="center left")
    meter(b3, tCl[1:], xiC[1:], cxiC[1:], "FPUT, high energy: average → 100%, snapshot ≈ 67%",
          [(100, "100%", 3.0), (66.8, "Boltzmann spread: 66.8%", 3.5)], "time t  (√(m/κ); one swing = 66)")
    fig.suptitle("Return or equalise?  The energy split as a point on a sphere "
                 "(✕ = perfectly equal split)", fontsize=13, fontweight="bold", y=0.995)
    save(fig, "k1/k1_sphere_return_vs_equalise.png")


if __name__ == "__main__":
    main()
