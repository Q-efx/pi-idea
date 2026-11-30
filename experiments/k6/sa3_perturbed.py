"""K6.sa3 - T4b: revival quality of a perturbed box, E_n = (n^2 + eps n^3) * hbar*omega.

Time in units of T_rev = 2 pi/omega (= 4 m L^2/(pi hbar) for the box). Pointer n turns
(n^2 + eps n^3) tau times. Packet: Gaussian occupation p_n ~ exp(-(n-n0)^2/(2 sigma^2)).
F(tau) = |sum_n p_n exp(-2 pi i (n^2 + eps n^3) tau)|^2.

Predictions (research/SCRATCHPAD.md [K6.sa3] 14:59 and 15:12, posted before this script ran):
  small eps:  1 - F_max = 4 pi^2 eps^2 R,  R = Var(n^3) - Cov(n^2,n^3)^2/Var(n^2),
              optimal time shift eta* = -eps Cov/Var  (~ -(3/2) eps n0)
  chirp:      F_max ~ [1 + (eps/eps_c)^2]^(-1/2),  eps_c = 1/(6 pi n0 sigma^2)
  wide window [0.75, 1.25]: re-locked revivals at eps_m = m/(3 n0 (n0-m)), tau = (n0-m)/n0
  rational eps = p/q: first exact revival at q (p q even) or q/2 (p, q both odd).
Measured: F_max on the tracked branch (window +-half a classical period around 1+eta*),
F_max in the wide window, and exact/near revival times for rational eps.
Run from the project root:  .venv/bin/python experiments/k6/sa3_perturbed.py     (~40 s)
"""
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

style()
PACKETS = [(10, 1.5), (20, 2.0), (30, 1.0), (40, 4.0)]
GOLD = (np.sqrt(5) - 1) / 2
ETA_MAX = 0.1  # the tracked branch is reported only while |eta*| <= 0.1 T_rev


def packet(n0, s):
    n = np.arange(max(1, int(n0 - 10 * s)), int(n0 + 10 * s) + 2)
    p = np.exp(-(n - n0) ** 2 / (2 * s * s))
    return n.astype(np.int64), p / p.sum()


def fid(tau, n, p, eps):
    """F(tau); phases reduced mod 1 term by term (n^2 tau and eps n^3 tau)."""
    tau = np.atleast_1d(tau)
    nf = n.astype(float)
    ph = np.mod(np.outer(tau, nf ** 2), 1.0) + np.mod(np.outer(tau, eps * nf ** 3), 1.0)
    return np.abs(np.exp(-2j * np.pi * ph) @ p) ** 2


def regression(n, p):
    x = n.astype(float) ** 2
    y = n.astype(float) ** 3
    mx, my = p @ x, p @ y
    vx = p @ (x - mx) ** 2
    vy = p @ (y - my) ** 2
    cxy = p @ ((x - mx) * (y - my))
    return vy - cxy ** 2 / vx, cxy / vx


def local_max(n, p, eps, lo, hi, ngrid):
    g = np.linspace(lo, hi, ngrid)
    f = fid(g, n, p, eps)
    k = int(np.argmax(f))
    a, b = g[max(k - 1, 0)], g[min(k + 1, ngrid - 1)]
    r = minimize_scalar(lambda t: -fid(t, n, p, eps)[0], bounds=(a, b), method="bounded",
                        options={"xatol": 1e-13})
    return -r.fun, r.x


def top_maxima(n, p, eps, lo, hi, ngrid, ntop=12):
    g = np.linspace(lo, hi, ngrid)
    f = fid(g, n, p, eps)
    idx = np.where((f[1:-1] >= f[:-2]) & (f[1:-1] >= f[2:]))[0] + 1
    idx = idx[np.argsort(f[idx])[::-1][:ntop]]
    out = []
    dg = g[1] - g[0]
    for k in idx:
        r = minimize_scalar(lambda t: -fid(t, n, p, eps)[0], bounds=(g[k] - dg, g[k] + dg),
                            method="bounded", options={"xatol": 1e-13})
        out.append((-r.fun, r.x))
    out.sort(reverse=True)
    return out


def main():
    eps_list = 10 ** np.arange(-7.0, -0.99, 0.125) * GOLD  # "irrational" multiples
    res = {}
    print("=" * 86)
    print("T4b  E_n = n^2 + eps n^3: revival quality vs eps (tau = t/T_rev)")
    print("=" * 86)
    for n0, s in PACKETS:
        n, p = packet(n0, s)
        R, beta = regression(n, p)
        epsc = 1 / (6 * np.pi * n0 * s * s)
        tcl = 1 / (2 * n0)
        nb, nw, tb = [], [], []
        for eps in eps_list:
            eta = -eps * beta
            half = 0.5 / (2 * n0 + 3 * eps * n0 ** 2)  # half a classical period
            fb, t_b = local_max(n, p, eps, 1 + eta - half, 1 + eta + half, 801)
            if abs(eta) > ETA_MAX:  # branch has left the neighbourhood of T_rev: undefined
                fb, t_b = np.nan, np.nan
            ngw = int(0.5 / (0.05 / (4 * np.pi * n0 * s))) + 1
            fw, t_w = local_max(n, p, eps, 0.75, 1.25, ngw)
            nb.append(fb)
            nw.append(fw)
            tb.append(t_b)
        nb, nw, tb = map(np.array, (nb, nw, tb))
        res[(n0, s)] = (nb, nw, tb, R, beta, epsc)
        print(f"\npacket n0={n0}, sigma={s}: levels {n[0]}..{n[-1]}, R = {R:.6g}, "
              f"4pi^2 R = {4*np.pi**2*R:.4g}, eps_c = {epsc:.3g}, classical period {tcl:.4g} T_rev")
        print("   eps        1-F_branch   pred 4pi^2eps^2R  ratio    F_branch  chirp pred  tau_branch  "
              "1+eta*      F_wide")
        for i, eps in enumerate(eps_list):
            if i % 4:
                continue
            pr = 4 * np.pi ** 2 * eps ** 2 * R
            ch = (1 + (eps / epsc) ** 2) ** -0.5
            print(f"  {eps:9.3e}  {1-nb[i]:10.3e}  {pr:12.3e}  {(1-nb[i])/pr if pr>0 else 0:8.4f}  "
                  f"{nb[i]:9.5f}  {ch:9.5f}  {tb[i]:.8f}  {1-eps*beta:.8f}  {nw[i]:.5f}")
        small = np.nan_to_num(1 - nb, nan=1.0) < 1e-3
        if small.any():
            rat = (1 - nb[small]) / (4 * np.pi ** 2 * eps_list[small] ** 2 * R)
            print(f"  small-eps regime (1-F<1e-3, {small.sum()} points): ratio measured/predicted "
                  f"= {rat.min():.5f} .. {rat.max():.5f}")
    # ---------------------------------------------------------------- re-locking (wide window), n0=20
    n0, s = 20, 2.0
    n, p = packet(n0, s)
    print("\nre-locked revivals in the wide window, n0=20, sigma=2: predicted eps_m = m/(3 n0 (n0-m))")
    fine = np.geomspace(2e-4, 6e-3, 600)
    Fw_fine, tw_fine, Fb_fine = [], [], []
    R20, beta20 = regression(n, p)
    for eps in fine:
        f, t = local_max(n, p, eps, 0.75, 1.25, 30000)
        Fw_fine.append(f)
        tw_fine.append(t)
        half = 0.5 / (2 * n0 + 3 * eps * n0 ** 2)
        Fb_fine.append(local_max(n, p, eps, 1 - eps * beta20 - half, 1 - eps * beta20 + half, 801)[0])
    Fw_fine, tw_fine, Fb_fine = np.array(Fw_fine), np.array(tw_fine), np.array(Fb_fine)
    for m in [1, 2, 3, 4, 5]:
        em = m / (3 * n0 * (n0 - m))
        f, t = local_max(n, p, em, (n0 - m) / n0 - 0.004, (n0 - m) / n0 + 0.004, 4001)
        # best eps near em
        sel = (fine > em * 0.8) & (fine < em * 1.25)
        k = np.argmax(np.where(sel, Fw_fine, -1))
        print(f"  m={m}: eps_m = {em:.4e}, tau_pred = {(n0-m)/n0:.4f} -> F = {f:.4f} at tau {t:.5f};"
              f"  scan peak F = {Fw_fine[k]:.4f} at eps = {fine[k]:.4e}, tau {tw_fine[k]:.5f};"
              f"  k^3 estimate 1-4pi^2 15 s^6 eps^2 = {1-4*np.pi**2*15*s**6*em**2:.4f}")

    # ---------------------------------------------------------------- rational eps
    print("\nrational eps = p/q, packet n0=20, sigma=2 (levels 1..41): first exact revival")
    print("   p/q    predicted   exact check |1-F| at pred.   max F before pred. (at tau)   F at q/2")
    rat_rows = []
    for (pp, qq) in [(1, 7), (2, 7), (3, 7), (1, 8), (3, 8), (4, 13), (5, 13), (1, 5), (2, 9)]:
        eps = pp / qq
        tpred = Fraction(qq, 2) if (pp % 2 == 1 and qq % 2 == 1) else Fraction(qq, 1)
        # exact phases with integers: frac((n^2 + p n^3/q) tau)
        ph = [(Fraction(int(k) ** 2) + Fraction(pp * int(k) ** 3, qq)) * tpred % 1 for k in n]
        Fe = abs(np.sum(p * np.exp(-2j * np.pi * np.array([float(x) for x in ph])))) ** 2
        ph2 = [(Fraction(int(k) ** 2) + Fraction(pp * int(k) ** 3, qq)) * Fraction(qq, 2) % 1 for k in n]
        Fh = abs(np.sum(p * np.exp(-2j * np.pi * np.array([float(x) for x in ph2])))) ** 2
        tp = float(tpred)
        tops = top_maxima(n, p, eps, 0.02, tp - 0.02, int((tp - 0.04) / 2e-4), ntop=6)
        print(f"  {pp}/{qq}   tau = {str(tpred):5s}   {abs(1-Fe):.1e}            "
              f"{tops[0][0]:.6f} (tau {tops[0][1]:.4f})              {Fh:.4f}")
        rat_rows.append((pp, qq, tp, Fe, tops[0][0], tops[0][1]))

    # ---------------------------------------------------------------- figures
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    for j, (n0, s) in enumerate(PACKETS):
        nb, nw, tb, R, beta, epsc = res[(n0, s)]
        ax[0].loglog(eps_list, 1 - nb, "o", ms=3.5, color=SERIES[j], label=f"n₀={n0}, σ={s:g}")
        ee = eps_list[4 * np.pi ** 2 * eps_list ** 2 * R < 0.3]
        ax[0].loglog(ee, 4 * np.pi ** 2 * ee ** 2 * R, "-", lw=1, color=SERIES[j], alpha=0.7)
        ax[0].loglog(eps_list, 1 - (1 + (eps_list / epsc) ** 2) ** -0.5, ":", lw=1, color=SERIES[j])
    ax[0].set_xlabel("ε  (E_n ∝ n² + εn³)")
    ax[0].set_ylabel("1 − F_max   (best revival near T_rev)")
    ax[0].set_title("Revival defect near T_rev: dots measured,\nlines 4π²ε²R (predicted), dotted chirp law")
    ax[0].set_ylim(1e-12, 2)
    ax[0].legend(loc="lower right")
    n0, s = 20, 2.0
    nb, nw, tb, R, beta, epsc = res[(n0, s)]
    ax[1].semilogx(fine, Fw_fine, color=SERIES[1], lw=1.2, label="best F in window 0.75–1.25 T_rev")
    ax[1].semilogx(fine, Fb_fine, color=SERIES[0], lw=1.2, ls="--", label="tracked revival branch (near 1+η*)")
    ax[1].set_xticks([2e-4, 5e-4, 1e-3, 2e-3, 5e-3])
    ax[1].set_xticklabels(["2e-4", "5e-4", "1e-3", "2e-3", "5e-3"])
    ax[1].minorticks_off()
    for m in [1, 2, 3, 4, 5]:
        em = m / (3 * n0 * (n0 - m))
        ax[1].axvline(em, color=INK2, lw=0.6, ls=":")
    ax[1].text(1 / (3 * 20 * 19), 1.02, "ε_m = m/(3n₀(n₀−m))", fontsize=7, color=INK2)
    ax[1].set_xlabel("ε")
    ax[1].set_ylabel("F_max")
    ax[1].set_ylim(0, 1.08)
    ax[1].set_title("n₀=20, σ=2: the revival re-locks\nat later classical periods (predicted ε_m)")
    ax[1].legend(loc="lower left")
    fig.tight_layout()
    save(fig, "k6/sa3_perturbed.png")
    np.savez(ROOT / "experiments/k6/sa3_perturbed.npz", eps=eps_list,
             **{f"branch_{a}_{b}": res[(a, b)][0] for a, b in PACKETS},
             **{f"wide_{a}_{b}": res[(a, b)][1] for a, b in PACKETS},
             fine=fine, Fw_fine=Fw_fine, rational=np.array(rat_rows))


if __name__ == "__main__":
    main()
