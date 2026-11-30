"""K1.sa2 - H2 bonus: a disordered linear chain does not even equalise on time average.

N = 32, on-site frequencies w0_i ~ U[0.5, 1.5] (fixed seeds), weak kappa, energy started
at the middle site 16 (x_16 = 1, rest 0, p = 0). Exact infinite-time averages
(eigendecomposition; frequencies are non-degenerate, checked).
Run from the project root:  .venv/bin/python experiments/k1/sa2_disorder.py
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from sa2_linear import chain, initial_state, exact_time_average_shares, xi, pr_over_n  # noqa: E402

style()
N, J = 32, 16  # start site (1-based)
SEED = 2026


def disorder_w0(seed):
    return np.random.default_rng(seed).uniform(0.5, 1.5, N)


def case(w0, kappa):
    ch = chain(N, w0, kappa)
    sb, _ = exact_time_average_shares(ch, *initial_state(ch, f"site{J}"))
    ipr_modes = np.mean(1.0 / np.sum(ch["Phi"] ** 4, axis=0))  # mean participation number of eigenvectors
    return sb, np.min(np.diff(ch["w"])), ipr_modes


print(f"N={N}, start at site {J}, w0_i ~ U[0.5,1.5] (seed {SEED})")
print(f"{'chain':>28} {'<s_start>':>10} {'xi(<s>)':>8} {'PR/N(<s>)':>10} {'sites with <s> > 1e-3':>22} "
      f"{'min dw':>9} {'mean mode PR':>12}")
res = {}
for kappa in [0.05, 0.2]:
    for name, w0 in [("uniform w0=1", 1.0), ("disordered", disorder_w0(SEED))]:
        sb, dw, prm = case(w0, kappa)
        res[(name, kappa)] = sb
        print(f"{name + f', kappa={kappa}':>28} {sb[J-1]:>10.4f} {xi(sb):>8.4f} {pr_over_n(sb):>10.4f} "
              f"{np.sum(sb > 1e-3):>22d} {dw:>9.2e} {prm:>12.2f}")

print("\n20 disorder realisations (seeds 1..20): time-averaged share kept by the start site")
for kappa in [0.05, 0.2]:
    keep = np.array([case(disorder_w0(sd), kappa)[0][J - 1] for sd in range(1, 21)])
    xis = np.array([xi(case(disorder_w0(sd), kappa)[0]) for sd in range(1, 21)])
    print(f"  kappa={kappa}: <s_start> mean {keep.mean():.3f}, min {keep.min():.3f}, max {keep.max():.3f};"
          f"  xi(<s>) mean {xis.mean():.3f}, max {xis.max():.3f}   (uniform chain: <s_start> = "
          f"{res[('uniform w0=1', kappa)][J-1]:.4f}, P3-type 1.5/(N+1) = {1.5/(N+1):.4f})")

fig, ax = plt.subplots(figsize=(8, 4.2))
i = np.arange(1, N + 1)
for j, (name, kappa) in enumerate([("uniform w0=1", 0.05), ("disordered", 0.05), ("disordered", 0.2)]):
    ax.semilogy(i, res[(name, kappa)], "-", marker=".", color=SERIES[j], label=f"{name}, κ = {kappa}")
ax.axhline(1 / N, color="#666666", ls=":", lw=0.9, label="equal shares 1/N")
ax.axvline(J, color="#c2c2c2", lw=0.8)
ax.set_ylim(1e-12, 2)
ax.set_xlabel("site i")
ax.set_ylabel("time-averaged share ⟨s_i⟩ (log scale)")
ax.set_title(f"N = 32, energy started at site {J}: disorder keeps it there forever (Anderson)")
ax.legend(fontsize=8, loc="lower left")
save(fig, "k1/sa2_disorder.png")
