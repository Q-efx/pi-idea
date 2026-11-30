"""K1.sa2 - H2 item 5: the N = 3 share path a(t) on the unit sphere (positive octant).

Three panels: weak coupling short time (looks like one closed curve, near-perfect state
transfer), weak coupling long time (fills a 2D region), strong coupling (fills a 2D region).
Also prints the near-resonance  w1 + w3 - 2 w2  that sets how long the "curve" phase lasts.
Run from the project root:  .venv/bin/python experiments/k1/sa2_sphere.py
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402,F401
from mpl_toolkits.mplot3d.art3d import Line3DCollection  # noqa: E402
from sa2_linear import chain, initial_state, exact_time_average_shares, linear_share_path  # noqa: E402

style()

for name, om, ka in [("weak", 1.0, 0.1), ("strong", 0.0, 1.0)]:
    w = chain(3, om, ka)["w"]
    print(f"{name}: w = {np.round(w, 6)}, beat freqs w2-w1 = {w[1]-w[0]:.5f}, w3-w2 = {w[2]-w[1]:.5f}, "
          f"w1+w3-2w2 = {w[0]+w[2]-2*w[1]:.2e}  (weak-coupling estimate -kappa^2/2 = {-ka**2/2:.2e})")
    if name == "weak":
        print(f"   -> the share path nearly closes after one beat 2pi/(w2-w1) = {2*np.pi/(w[1]-w[0]):.1f}; "
              f"it drifts away on the scale 2pi/|w1+w3-2w2| = {2*np.pi/abs(w[0]+w[2]-2*w[1]):.0f}")


def coverage(a, nbin=40):
    """fraction of (phi, cos theta)-cells of the octant visited: a crude 'is it 2D' indicator."""
    phi = np.arctan2(a[:, 1], a[:, 0])
    ct = a[:, 2]
    H, _, _ = np.histogram2d(phi, ct, bins=nbin, range=[[0, np.pi / 2], [0, 1]])
    return np.mean(H > 0)


panels = [
    ("weak κ = 0.1, t ≤ 120 (one beat)", dict(omega0=1.0, kappa=0.1, t_max=120.0, n_samples=6000)),
    ("weak κ = 0.1, t ≤ 30000", dict(omega0=1.0, kappa=0.1, t_max=30000.0, n_samples=300000)),
    ("strong ω0 = 0, κ = 1, t ≤ 30000", dict(omega0=0.0, kappa=1.0, t_max=30000.0, n_samples=300000)),
]
fig = plt.figure(figsize=(16, 6.6))
u = np.linspace(0, np.pi / 2, 30)
v = np.linspace(0, np.pi / 2, 30)
for j, (title, kw) in enumerate(panels):
    t, a = linear_share_path(N=3, init="site1", **kw)
    ch = chain(3, kw["omega0"], kw["kappa"])
    sb, _ = exact_time_average_shares(ch, *initial_state(ch, "site1"))
    abar = np.sqrt(sb)
    print(f"{title}: start a0 = {np.round(a[0], 4)}, time-average point sqrt(<s>) = {np.round(abar, 4)}, "
          f"occupied octant cells (40x40) = {coverage(a):.3f}, min|a-a0| for t>10 = "
          f"{np.min(np.linalg.norm(a[t > 10] - a[0], axis=1)):.4f}")
    ax = fig.add_subplot(1, 3, j + 1, projection="3d")
    U, V = np.meshgrid(u, v)
    ax.plot_wireframe(np.cos(U) * np.sin(V), np.sin(U) * np.sin(V), np.cos(V), color="#c2c2c2", lw=0.3)
    if kw["t_max"] <= 200:
        seg = np.stack([a[:-1], a[1:]], axis=1)
        lc = Line3DCollection(seg, cmap="viridis", lw=1.4)
        lc.set_array(t[:-1])
        ax.add_collection(lc)
        cb = fig.colorbar(lc, ax=ax, shrink=0.6, pad=0.0, orientation="horizontal")
    else:
        sc = ax.scatter(a[:, 0], a[:, 1], a[:, 2], c=t, cmap="viridis", s=0.2, alpha=0.8, lw=0)
        cb = fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.0, orientation="horizontal")
    cb.set_label("time t", fontsize=8)
    ax.scatter(*a[0], color=SERIES[7], s=60, marker="o", depthshade=False, label="start a(0)")
    ax.scatter(*abar, color=SERIES[1], s=80, marker="*", depthshade=False, label="time-average √⟨s⟩")
    e = np.ones(3) / np.sqrt(3)
    ax.scatter(*e, color="#191919", s=60, marker="X", depthshade=False, label="equal shares (1,1,1)/√3")
    ax.set_xlabel("a₁ (site 1)")
    ax.set_ylabel("a₂ (site 2)")
    ax.set_zlabel("a₃ (site 3)")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_zlim(0, 1)
    ax.view_init(elev=28, azim=40)
    ax.set_title(title, fontsize=10)
    if j == 0:
        ax.legend(fontsize=7, loc="upper left")
fig.suptitle("N = 3 chain: share vector a = (√s₁, √s₂, √s₃) on the unit sphere, energy started at site 1",
             fontsize=11, fontweight="bold")
fig.subplots_adjust(left=0.0, right=1.0, wspace=0.02, top=0.92)
save(fig, "k1/sa2_sphere_N3.png")
