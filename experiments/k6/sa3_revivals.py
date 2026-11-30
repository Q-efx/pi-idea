"""K6.sa3 - T4a: returning = all ticks line up (box, Talbot fractions, harmonic oscillator).

Units hbar = m = L = 1 (box) and hbar = m = omega = 1 (oscillator).
Box: E_n = n^2 pi^2 / 2, pointer n turns E_n t / (2 pi) times; at T_rev = 4/pi = 4 m L^2/(pi hbar)
every pointer has made exactly n^2 whole turns (ticks)  ->  exact revival.
Checks (predictions posted in research/SCRATCHPAD.md [K6.sa3] 14:59, before running):
  1. full revival at T_rev (E4's 3-level state and a narrow Gaussian packet),
  2. half revival  psi(T/2) = -psi0(L - x)  (mirror image),
  3. Talbot fractions psi(p T/q) = sum_k a_k psi0~(x + 2 L k / q), a_k Gauss sums,
  4. oscillator: psi(T) = -psi0 (zero-point half tick), psi(T/2) = -i psi0(-x).
Two ways to evaluate phases: (a) naive floating point, t = 4/pi; (b) exact phase 2 pi frac(n^2 tau)
with tau = t/T_rev rational. (a) is limited by rounding of t (~1e-16 * 2 pi n_max^2).
Run from the project root:  .venv/bin/python experiments/k6/sa3_revivals.py     (~5 s)
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

style()
TREV = 4 / np.pi


# ---------------------------------------------------------------- box
def box_coeffs_gauss(x0=0.3, sx=0.025, k0=0.0, nmax=200, nq=12000):
    """Sine-series coefficients of a Gaussian packet (odd extension), normalised."""
    x = (np.arange(nq) + 0.5) / nq
    g = np.exp(-(x - x0) ** 2 / (4 * sx ** 2) + 1j * k0 * x)
    n = np.arange(1, nmax + 1)
    phi = np.sqrt(2) * np.sin(np.outer(n, np.pi * x))
    c = phi @ g / nq
    return n, c / np.linalg.norm(c)


def box_psi(n, c, x, phases):
    """psi(x) = sum_n c_n e^{-i phase_n} sqrt2 sin(n pi x)."""
    return (np.sqrt(2) * np.sin(np.outer(x, n * np.pi))) @ (c * np.exp(-1j * phases))


def phases_naive(n, t):
    return (n ** 2 * np.pi ** 2 / 2) * t


def phases_exact(n, p, q):
    """2 pi frac(n^2 p / q) computed in integers: tau = p/q exactly."""
    return 2 * np.pi * ((n.astype(np.int64) ** 2 * p) % q) / q


def gauss_coeffs(p, q):
    m = np.arange(q)
    return np.array([np.exp(-2j * np.pi * (p * m ** 2 + k * m) / q).sum() / q for k in range(q)])


def main():
    print("=" * 78)
    print("T4a  box revivals (hbar = m = L = 1), T_rev = 4/pi =", TREV)
    print("=" * 78)
    x = np.linspace(0, 1, 2001)
    # E4's 3-level state
    n3 = np.arange(1, 4)
    c3 = np.sqrt(np.array([0.52, 0.303, 0.177]))
    c3 = c3 / np.linalg.norm(c3)
    psi0 = box_psi(n3, c3, x, np.zeros(3))
    err_naive3 = np.abs(box_psi(n3, c3, x, phases_naive(n3, TREV)) - psi0).max()
    F3 = abs(np.vdot(c3, c3 * np.exp(-1j * phases_naive(n3, TREV)))) ** 2
    print(f"E4 3-level state: max|psi(T_rev)-psi0| = {err_naive3:.1e} (naive t=4/pi), 1-F = {1 - F3:.1e}")
    print("ticks made by each pointer at T_rev = E_n T_rev/(2 pi hbar) = n^2:",
          [f"{v:.12f}" for v in (n3 ** 2 * np.pi ** 2 / 2) * TREV / (2 * np.pi)])

    n, c = box_coeffs_gauss()
    w = np.abs(c) ** 2
    print(f"Gaussian packet: n-content mean {np.sum(n * w):.2f}, std {np.sqrt(np.sum(n**2*w)-np.sum(n*w)**2):.2f}, "
          f"tail weight n>150: {w[n > 150].sum():.1e}")
    psi0 = box_psi(n, c, x, np.zeros(n.size))
    rows = []
    e_naive = np.abs(box_psi(n, c, x, phases_naive(n, TREV)) - psi0).max()
    e_exact = np.abs(box_psi(n, c, x, phases_exact(n, 1, 1)) - psi0).max()
    print(f"full revival: max|psi(T_rev)-psi0| = {e_naive:.1e} (naive), {e_exact:.1e} (exact phases)")
    rows.append(("1/1", e_naive, e_exact))
    # half revival: mirror image
    mirror = -box_psi(n, c, 1 - x, np.zeros(n.size))
    e_half = np.abs(box_psi(n, c, x, phases_exact(n, 1, 2)) - mirror).max()
    e_half_n = np.abs(box_psi(n, c, x, phases_naive(n, TREV / 2)) - mirror).max()
    print(f"half revival: max|psi(T/2) + psi0(L-x)| = {e_half_n:.1e} (naive), {e_half:.1e} (exact)")
    # Talbot fractions
    print("Talbot fractions psi(p/q T_rev) = sum_k a_k psi0~(x + 2k/q):")
    print("   p/q   copies(|a_k|>0)   |a_k|^2 of copies          max error (exact phases / naive)")
    for p, q in [(1, 3), (1, 4), (1, 5), (2, 5), (1, 6), (3, 7), (5, 8)]:
        a = gauss_coeffs(p, q)
        pred = sum(a[k] * box_psi(n, c, x + 2 * k / q, np.zeros(n.size)) for k in range(q) if abs(a[k]) > 1e-12)
        got = box_psi(n, c, x, phases_exact(n, p, q))
        got_n = box_psi(n, c, x, phases_naive(n, TREV * p / q))
        nz = np.abs(a) > 1e-12
        print(f"  {p}/{q}   {nz.sum():3d}             {np.round(np.abs(a[nz])**2, 4)}   "
              f"{np.abs(got - pred).max():.1e} / {np.abs(got_n - pred).max():.1e}")
        rows.append((f"{p}/{q}", np.abs(got_n - pred).max(), np.abs(got - pred).max()))

    # ------------------------------------------------------------ oscillator
    print("=" * 78)
    print("harmonic oscillator (hbar = m = omega = 1): ticks at T = 2 pi are n + 1/2")
    xo = np.linspace(-9, 9, 1801)
    nmax = 40
    # Hermite functions by stable recurrence
    H = np.zeros((nmax + 1, xo.size))
    H[0] = np.pi ** -0.25 * np.exp(-xo ** 2 / 2)
    H[1] = np.sqrt(2) * xo * H[0]
    for k in range(2, nmax + 1):
        H[k] = np.sqrt(2 / k) * xo * H[k - 1] - np.sqrt((k - 1) / k) * H[k - 2]
    rng = np.random.default_rng(1)
    co = (rng.normal(size=nmax + 1) + 1j * rng.normal(size=nmax + 1)) * np.exp(-np.arange(nmax + 1) / 8)
    co /= np.linalg.norm(co)
    En = np.arange(nmax + 1) + 0.5
    psi0o = co @ H
    psiT = (co * np.exp(-1j * En * 2 * np.pi)) @ H
    psiT2 = (co * np.exp(-1j * En * np.pi)) @ H
    psi0m = co @ H[:, ::-1]  # psi0(-x) on the symmetric grid
    print(f"  max|psi(T) + psi0|        = {np.abs(psiT + psi0o).max():.1e}   (global phase -1 = e^(-i pi): the zero-point half tick)")
    print(f"  max|psi(T/2) + i psi0(-x)| = {np.abs(psiT2 + 1j * psi0m).max():.1e}")
    print(f"  <psi0|psi(T)> = {np.vdot(co, co*np.exp(-1j*En*2*np.pi)):.12f}   -> |.|^2 = 1, F = 1")

    # ------------------------------------------------------------ figure: snapshots + F(t)
    tt = np.linspace(0, 1, 1601)
    xx = np.linspace(0, 1, 800)
    S = np.sqrt(2) * np.sin(np.outer(xx, n * np.pi))
    Ft = np.array([abs(np.sum(w * np.exp(-2j * np.pi * n ** 2 * tau))) ** 2 for tau in tt])
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.6), gridspec_kw={"width_ratios": [1, 1.15]})
    snaps = [(0, 1, "t = 0: start"), (1, 4, "t = ¼: 2 half-copies"), (1, 3, "t = ⅓: 3 third-copies"),
             (1, 2, "t = ½: mirror image"), (1, 1, "t = 1: back (100%)")]
    off = 0.0
    dens0 = np.abs(S @ c) ** 2
    scale = 1.0 / dens0.max()
    for j, (p_, q_, lab) in enumerate(snaps):
        ph = phases_exact(n, p_ % q_ if q_ > 1 else 0, q_)
        d = np.abs(S @ (c * np.exp(-1j * ph))) ** 2 * scale
        ax[0].plot(xx, d + off, color=SERIES[j], lw=1.2, label=lab)
        off += 1.15
    ax[0].set_xlabel("position x / L")
    ax[0].set_ylabel("|ψ(x)|²  (stacked, offset)")
    ax[0].set_yticks([])
    ax[0].set_title("Fractional revivals (Talbot):\nthe packet splits into copies and re-forms")
    ax[0].legend(loc="upper right", fontsize=7, ncol=1, bbox_to_anchor=(1.0, 1.0))
    ax[0].set_ylim(-0.1, off + 0.9)
    fr = [0, 1 / 4, 1 / 3, 1 / 2, 2 / 3, 3 / 4, 1]
    frl = ["0", "¼", "⅓", "½", "⅔", "¾", "1"]
    ax[1].set_xticks(fr)
    ax[1].set_xticklabels(frl)
    ax[1].plot(tt, Ft, color=SERIES[0], lw=1.0, label="return probability F = |⟨ψ₀|ψ(t)⟩|²")
    ax[1].set_xlabel("time  t / T_rev   (T_rev = 4mL²/(πħ))")
    ax[1].set_ylabel("F")
    ax[1].set_title("Back to 100% when every pointer\nhas made whole ticks (n² each)")
    ax[1].legend(loc="upper center")
    ax[1].set_ylim(-0.02, 1.08)
    fig.tight_layout()
    save(fig, "k6/sa3_talbot.png")
    np.savetxt(ROOT / "experiments/k6/sa3_revivals_table.csv",
               np.array([[r[1], r[2]] for r in rows]), delimiter=",",
               header="rows: " + " ".join(r[0] for r in rows) + " ; cols: max error naive, max error exact phases")


if __name__ == "__main__":
    main()
