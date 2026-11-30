"""K1.sa2 - H2: linear chains return but never equalise.

Items (see experiments/k1/sa2_report.md):
 1. normal-mode shares are constant to machine precision
 2. exact time-averaged site shares vs lead prediction P3; strong coupling; kappa sweep
 3. equalisation measures xi = e^S/N and PR/N: instantaneous vs running average,
    and the instantaneous distribution vs Dirichlet(1) (P4) and the chain's own Gibbs ensemble

Run from the project root:  .venv/bin/python experiments/k1/sa2_h2.py   (~1 min)
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from sa2_linear import (chain, initial_state, evolve, site_energies, mode_energies, energy,  # noqa: E402
                        exact_time_average_shares, running_average_shares, xi, pr_over_n)

style()
WEAK = dict(omega0=1.0, kappa=0.1)
STRONG = dict(omega0=0.0, kappa=1.0)
NS = [2, 3, 8, 32]
RSEED = 7  # the "one random initial condition"


def p3_shares(N):
    s = np.full(N, 1.0 / (N + 1))
    s[0] = s[-1] = 1.5 / (N + 1)
    if N == 1:
        s[0] = 1.0
    return s


# =============================================================================== item 1
print("=" * 78)
print("ITEM 1: normal-mode energies along the exact solution (2000 random times in [0,1e5])")
print(f"{'N':>3} {'coupling':>8} {'init':>7} {'max|eps_k(t)-eps_k(0)|/H':>26} {'max|sum E_i/H-1|':>18} "
      f"{'min|w_k-w_l|':>13}")
rng = np.random.default_rng(1)
tt = np.sort(rng.uniform(0, 1e5, 2000))
for N in NS:
    for cname, cp in [("weak", WEAK), ("strong", STRONG)]:
        ch = chain(N, **cp)
        dw = np.min(np.diff(ch["w"])) if N > 1 else np.nan
        for init in ["site1", "random"]:
            x0, p0 = initial_state(ch, init, RSEED)
            H = energy(ch, x0, p0)
            x, p = evolve(ch, x0, p0, tt)
            e0 = mode_energies(ch, x0, p0)[0]
            dev = np.max(np.abs(mode_energies(ch, x, p) - e0)) / H
            sumdev = np.max(np.abs(site_energies(ch, x, p).sum(1) / H - 1))
            print(f"{N:>3} {cname:>8} {init:>7} {dev:>26.1e} {sumdev:>18.1e} {dw:>13.2e}")

# =============================================================================== item 2
print("=" * 78)
print("ITEM 2: exact time-averaged site shares  <s_i> = sum_k (eps_k/2H)[phi_k(i)^2 + phi_k^T M_i phi_k / w_k^2]")
print("  check vs brute-force average over 200000 random times in [0, 1e8] (Monte Carlo):")
for N in [3, 8, 32]:
    for cname, cp in [("weak", WEAK), ("strong", STRONG)]:
        ch = chain(N, **cp)
        x0, p0 = initial_state(ch, "site1")
        sb, _ = exact_time_average_shares(ch, x0, p0)
        rng = np.random.default_rng(2)
        acc = np.zeros(N)
        n_mc = 200000
        for chunk in range(10):
            t = rng.uniform(0, 1e8, n_mc // 10)
            x, p = evolve(ch, x0, p0, t)
            acc += site_energies(ch, x, p).sum(0)
        smc = acc / n_mc / energy(ch, x0, p0)
        print(f"  N={N:>2} {cname:>6}: max|MC - exact| = {np.max(np.abs(smc - sb)):.1e}  "
              f"(max <s_i> = {sb.max():.4f})")

print("\n  P3 comparison, start = site 1 (x_1=1, rest 0, p=0). Values shown as (N+1)*<s_i>; P3: 1.5 | 1 | ... | 1.5")
print(f"  {'N':>3} {'coupling':>16} {'(N+1)s1':>8} {'(N+1)s2':>8} {'(N+1)s_mid':>10} {'(N+1)sN':>8} "
      f"{'xi_avg':>7} {'P3 xi':>7} {'PR/N avg':>8} {'s1(t=0)':>8}")
avg_tables = {}
for N in NS:
    p3 = p3_shares(N)
    for cname, cp in [("kappa=0.001", dict(omega0=1.0, kappa=0.001)), ("kappa=0.01", dict(omega0=1.0, kappa=0.01)),
                      ("kappa=0.05", dict(omega0=1.0, kappa=0.05)), ("weak k=0.1", WEAK),
                      ("strong w0=0,k=1", STRONG)]:
        ch = chain(N, **cp)
        x0, p0 = initial_state(ch, "site1")
        sb, mshare = exact_time_average_shares(ch, x0, p0)
        avg_tables[(N, cname)] = (sb, mshare)
        s0 = site_energies(ch, x0[None], p0[None])[0] / energy(ch, x0, p0)
        mid = sb[N // 2] if N > 2 else np.nan
        s2 = sb[1] if N > 1 else np.nan
        print(f"  {N:>3} {cname:>16} {(N+1)*sb[0]:>8.4f} {(N+1)*s2:>8.4f} {(N+1)*mid:>10.4f} "
              f"{(N+1)*sb[-1]:>8.4f} {xi(sb):>7.4f} {xi(p3):>7.4f} {pr_over_n(sb):>8.4f} {s0[0]:>8.4f}")

print("\n  random (Gibbs-like, seed 7) initial condition: time-averaged shares are fixed by the frozen mode content")
for N in NS:
    for cname, cp in [("weak", WEAK), ("strong", STRONG)]:
        ch = chain(N, **cp)
        x0, p0 = initial_state(ch, "random", RSEED)
        sb, ms = exact_time_average_shares(ch, x0, p0)
        s0 = site_energies(ch, x0[None], p0[None])[0] / energy(ch, x0, p0)
        print(f"  N={N:>2} {cname:>6}: xi(<s>) = {xi(sb):.4f}  PR/N(<s>) = {pr_over_n(sb):.4f}  "
              f"max/min <s_i>*N = {N*sb.max():.3f}/{N*sb.min():.3f}   xi(s(0)) = {xi(s0):.3f}  "
              f"xi(mode shares, frozen) = {xi(ms):.3f}")

# disorder in initial conditions: distribution of xi(<s>) over 2000 random Gibbs starts, N=32 weak
ch = chain(32, **WEAK)
vals = []
for sd in range(2000):
    x0, p0 = initial_state(ch, "random", 1000 + sd)
    vals.append(xi(exact_time_average_shares(ch, x0, p0)[0]))
vals = np.array(vals)
print(f"  N=32 weak, 2000 random starts: xi(<s>) mean {vals.mean():.4f}, min {vals.min():.4f}, max {vals.max():.4f}")

# kappa sweep
print("\n  kappa sweep (omega0=1, site-1 start): xi(<s>)")
kap = np.logspace(-3, 3, 61)
sweep = {}
for N in [3, 8, 32]:
    sweep[N] = np.array([xi(exact_time_average_shares(chain(N, 1.0, k), *initial_state(chain(N, 1.0, k), "site1"))[0])
                         for k in kap])
    ch0 = chain(N, **STRONG)
    sweep[(N, "w0=0")] = xi(exact_time_average_shares(ch0, *initial_state(ch0, "site1"))[0])
    i01 = np.argmin(np.abs(kap - 0.1))
    print(f"  N={N:>2}: kappa=0.001 {sweep[N][0]:.4f}  kappa=0.1 {sweep[N][i01]:.4f}  kappa=1000 {sweep[N][-1]:.4f}"
          f"  omega0=0 limit {sweep[(N, 'w0=0')]:.4f}  P3 {xi(p3_shares(N)):.4f}  "
          f"min over sweep {sweep[N].min():.4f}")

# =============================================================================== item 3
print("=" * 78)
print("ITEM 3: instantaneous xi = e^S/N and PR/N (20000 random times in [0,1e7]) vs thermal references")
rng_d = np.random.default_rng(11)


def dirichlet_stats(N, n=200000):
    s = rng_d.dirichlet(np.ones(N), size=n)
    return xi(s), pr_over_n(s)


def gibbs_site_shares(ch, n=100000):
    """canonical (Gibbs) ensemble of the chain: x ~ N(0, K^-1), p ~ N(0, 1)."""
    g = rng_d.standard_normal((n, ch["N"])) / ch["w"]
    x = g @ ch["Phi"].T
    p = rng_d.standard_normal((n, ch["N"]))
    E = site_energies(ch, x, p)
    return E / E.sum(1, keepdims=True)


inst = {}
print(f"  {'N':>3} {'case':>22} {'E[xi]':>7} {'sd':>6} {'E[PR/N]':>8} {'xi(modes)':>10} {'xi(<s>)':>8}")
for N in [3, 8, 16, 32, 64]:
    xd, prd = dirichlet_stats(N)
    inst[(N, "Dirichlet(1)")] = xd
    print(f"  {N:>3} {'Dirichlet(1) [P4]':>22} {xd.mean():>7.4f} {xd.std():>6.3f} {prd.mean():>8.4f}")
    for cname, cp in [("weak", WEAK), ("strong", STRONG)]:
        ch = chain(N, **cp)
        sg = gibbs_site_shares(ch)
        inst[(N, f"Gibbs {cname}")] = xi(sg)
        print(f"  {N:>3} {'Gibbs ' + cname:>22} {xi(sg).mean():>7.4f} {xi(sg).std():>6.3f} {pr_over_n(sg).mean():>8.4f}")
        for init in ["site1", "random"]:
            x0, p0 = initial_state(ch, init, RSEED)
            t = np.random.default_rng(3).uniform(0, 1e7, 20000)
            x, p = evolve(ch, x0, p0, t)
            s = site_energies(ch, x, p) / energy(ch, x0, p0)
            sb, ms = exact_time_average_shares(ch, x0, p0)
            xs = xi(s)
            inst[(N, f"chain {cname} {init}")] = xs
            inst[(N, f"modes {cname} {init}")] = xi(ms)
            print(f"  {N:>3} {'chain ' + cname + ' ' + init:>22} {xs.mean():>7.4f} {xs.std():>6.3f} "
                  f"{pr_over_n(s).mean():>8.4f} {xi(ms):>10.4f} {xi(sb):>8.4f}")
# mode-share xi under Dirichlet (thermal: fluctuates) vs chain (frozen)
print(f"  e^(gamma-1) = {np.exp(np.euler_gamma - 1):.4f} (N->inf limit of Dirichlet(1) E[xi])")

# =============================================================================== figures
# F1: site shares move, mode shares frozen (N=8 weak, site 1)
N = 8
ch = chain(N, **WEAK)
x0, p0 = initial_state(ch, "site1")
t = np.linspace(0, 600, 12001)
x, p = evolve(ch, x0, p0, t)
H = energy(ch, x0, p0)
s = site_energies(ch, x, p) / H
m = mode_energies(ch, x, p) / H
fig, axs = plt.subplots(2, 1, figsize=(8, 5.6), sharex=True)
for j, i in enumerate([0, 1, 4, 7]):
    axs[0].plot(t, s[:, i], color=SERIES[j], lw=0.9, label=f"site {i+1}")
axs[0].set_ylabel("site share $s_i(t)$")
axs[0].set_title("N = 8 chain (ω0 = 1, κ = 0.1), all energy put at site 1: site shares keep moving")
axs[0].legend(loc="upper right", ncol=4)
for k in range(N):
    axs[1].plot(t, m[:, k], color=SERIES[k % len(SERIES)], lw=1.2, label=f"mode {k+1}")
axs[1].set_ylabel("normal-mode share $ε_k/H$")
axs[1].set_xlabel("time t (units of 1/ω0)")
axs[1].set_title(f"...while the normal-mode shares are frozen (max change {np.max(np.abs(m - m[0])):.0e})")
axs[1].legend(loc="upper right", ncol=4)
save(fig, "k1/sa2_modes_frozen.png")

# F2: time-averaged shares vs site
fig, axs = plt.subplots(1, 2, figsize=(10, 4))
for ax, N in zip(axs, [8, 32]):
    i = np.arange(1, N + 1)
    ax.plot(i, (N + 1) * p3_shares(N), "o", color="#191919", ms=5, mfc="none",
            label="P3 (weak-coupling limit)")
    for j, (cname, lab) in enumerate([("kappa=0.01", "ω0=1, κ=0.01"), ("weak k=0.1", "ω0=1, κ=0.1"),
                                      ("strong w0=0,k=1", "ω0=0, κ=1 (strong)")]):
        ax.plot(i, (N + 1) * avg_tables[(N, cname)][0], "-", marker=".", color=SERIES[j], label=lab)
    chr_ = chain(N, **WEAK)
    sbr, _ = exact_time_average_shares(chr_, *initial_state(chr_, "random", RSEED))
    ax.plot(i, (N + 1) * sbr, "-", marker=".", color=SERIES[3], label="random start, κ=0.1")
    ax.axhline(1.0 * (N + 1) / N, color="#666666", lw=0.8, ls=":", label="equal shares 1/N")
    ax.set_xlabel("site i")
    ax.set_ylabel("(N+1) × time-averaged share ⟨s_i⟩")
    fig.suptitle("Time-averaged site shares: fixed by the normal-mode content, not equal", fontsize=11, fontweight="bold")
    ax.set_title(f"N = {N}, start at site 1")
    ax.legend(fontsize=7)
save(fig, "k1/sa2_time_average.png")

# F3: running average xi(T) and instantaneous xi(t)
fig, axs = plt.subplots(1, 2, figsize=(11, 4))
Tg = np.logspace(0, 7, 400)
for j, N in enumerate([3, 8, 32]):
    ch = chain(N, **WEAK)
    x0, p0 = initial_state(ch, "site1")
    ra = running_average_shares(ch, x0, p0, Tg)
    axs[0].semilogx(Tg, xi(ra), color=SERIES[j], label=f"N = {N}: running average")
    axs[0].axhline(xi(p3_shares(N)), color=SERIES[j], ls="--", lw=0.8, label=f"N = {N}: P3 {xi(p3_shares(N)):.3f}")
axs[0].axhline(1.0, color="#666666", ls=":", lw=0.8)
axs[0].set_xlabel("averaging time T")
axs[0].set_ylabel("ξ = e^S/N of the running-average shares")
axs[0].set_title("Time average: ξ climbs, then stops below 1")
axs[0].legend(fontsize=7, loc="lower right")
axs[0].set_ylim(0, 1.03)
N = 32
ch = chain(N, **WEAK)
x0, p0 = initial_state(ch, "site1")
t = np.linspace(0, 3000, 30001)
x, p = evolve(ch, x0, p0, t)
s = site_energies(ch, x, p) / energy(ch, x0, p0)
axs[1].plot(t, xi(s), color=SERIES[0], lw=0.6, label="instantaneous ξ(t)")
ra = running_average_shares(ch, x0, p0, t[1:])
axs[1].plot(t[1:], xi(ra), color=SERIES[1], lw=1.6, label="ξ of running average")
axs[1].axhline(inst[(32, "Dirichlet(1)")].mean(), color=SERIES[2], ls="--", lw=1.0,
               label=f"Dirichlet(1) mean {inst[(32, 'Dirichlet(1)')].mean():.3f} (P4)")
axs[1].set_xlabel("time t")
axs[1].set_ylabel("ξ = e^S/N")
axs[1].set_title("N = 32, κ = 0.1, start at site 1")
axs[1].legend(fontsize=7, loc="lower right")
axs[1].set_ylim(0, 1.03)
save(fig, "k1/sa2_xi_running.png")

# F4: distribution of instantaneous xi (N=32): site shares look thermal, mode shares are frozen
fig, axs = plt.subplots(1, 2, figsize=(11, 4))
bins = np.linspace(0.3, 0.95, 66)
N = 32
for j, (key, lab) in enumerate([("Dirichlet(1)", "Dirichlet(1) (P4, 'thermal')"),
                                ("Gibbs weak", "Gibbs ensemble of the chain, κ=0.1"),
                                ("chain weak site1", "one trajectory, κ=0.1, site-1 start"),
                                ("chain weak random", "one trajectory, κ=0.1, random start"),
                                ("chain strong site1", "one trajectory, ω0=0 κ=1, site-1 start")]):
    axs[0].hist(inst[(N, key)], bins=bins, density=True, histtype="step", lw=1.4, color=SERIES[j], label=lab)
axs[0].set_xlabel("instantaneous ξ of the SITE shares")
axs[0].set_ylabel("probability density")
axs[0].set_title("N = 32: a snapshot of the linear chain looks thermal")
axs[0].set_ylim(0, 10.5)
axs[0].legend(fontsize=7, loc="upper left")
rng_m = np.random.default_rng(5)
xm = xi(rng_m.dirichlet(np.ones(N), size=200000))
axs[1].hist(xm, bins=bins, density=True, histtype="step", lw=1.4, color=SERIES[0],
            label="thermal: mode shares Dirichlet(1), fluctuate")
for j, (key, lab) in enumerate([("modes weak site1", "chain κ=0.1, site-1 start"),
                                ("modes weak random", "chain κ=0.1, random start"),
                                ("modes strong site1", "chain ω0=0, κ=1, site-1 start")]):
    axs[1].axvline(inst[(N, key)], color=SERIES[j + 2], lw=2.0, label=f"{lab}: frozen at {inst[(N, key)]:.3f}")
axs[1].set_xlabel("instantaneous ξ of the NORMAL-MODE shares")
axs[1].set_ylabel("probability density")
axs[1].set_title("...but its normal-mode shares never move")
axs[1].set_ylim(0, 10.5)
axs[1].legend(fontsize=7, loc="upper left")
save(fig, "k1/sa2_xi_distribution.png")

# F5: kappa sweep
fig, ax = plt.subplots(figsize=(7, 4))
for j, N in enumerate([3, 8, 32]):
    ax.semilogx(kap, sweep[N], color=SERIES[j], label=f"N = {N}, exact (ω0 = 1)")
    ax.axhline(xi(p3_shares(N)), color=SERIES[j], ls=":", lw=0.9, label=f"N = {N}, P3 (κ→0)")
    ax.axhline(sweep[(N, "w0=0")], color=SERIES[j], ls="--", lw=0.9, label=f"N = {N}, ω0 = 0 limit")
ax.set_xlabel("coupling κ / ω0²")
ax.set_ylabel("ξ of the time-averaged site shares")
ax.set_title("How equal is the time average? (start at site 1)")
ax.legend(fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16))
save(fig, "k1/sa2_kappa_sweep.png")
