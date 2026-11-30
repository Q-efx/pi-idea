"""K6.sa3 - T4c: near-return statistics ("how often do all ticks nearly line up?").

State psi(t) = sum_n sqrt(p_n) e^{-i w_n t} |n>, equal weights p_n = 1/M.
Distance to the start, global phase removed:
    delta(t) = min_chi || psi(t) - e^{i chi} psi(0) || = sqrt(2 (1 - |A(t)|)),  A = sum_n p_n e^{-i w_n t}.
Event-safe stepping: delta is Lipschitz with constant dE/hbar (the Fubini-Study speed of the state,
Anandan-Aharonov), so a step h = |delta - delta_j| / dE cannot jump over a threshold delta_j
(floor h_min = 0.02 delta_min / dE: visits shallower than ~2% of delta_min may be missed).
Measured: tau_bar(delta) = T_run / (number of entries into {delta(t) < delta}).

Systems
  (a) box  w_n = 2 pi (n^2 + eps n^3), n = 1..M, time in T_rev; M = 3, 4, 6, 10; eps = golden 0.618...
  (b) generic incommensurate spectra, w_n = 2 pi u_n, u_n ~ U(0,1); M = 3, 4, 5.
Predictions (research/SCRATCHPAD.md [K6.sa3] 14:59, 15:24; posted before this ran):
  (a) tau_bar = pi sqrt(det Q2) / (N_ret delta sigma_E)  [T_rev]  -> exponent -1 for every M
      Q2 = Cov_p(n^2, n^3), sigma_E = std_p(n^2 + eps n^3), N_ret = gcd of 2x2 minors (22 for M=3, else 2)
  (b) tau_bar = (2 pi)^(M-1) sqrt(prod p_n) / (V_{M-2} delta^(M-2) dE)  -> exponent -(M-2)
  records: best returns at tau = A/2 with A = B (mod 2) minimising |eps A - B|; delta_rec = pi|eps A - B| sqrt(det Q2)/sigma_E.
Run from the project root:  .venv/bin/python experiments/k6/sa3_kac_returns.py     (~2-3 min)
"""
import sys
import time
from itertools import combinations
from math import gcd
from pathlib import Path

import numpy as np
from numba import njit
from scipy.optimize import minimize_scalar
from scipy.special import gamma

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

style()
GOLD = (np.sqrt(5) - 1) / 2


@njit(cache=False)
def scan(a, b, p, dE, deltas, T, hmin):
    """phases 2 pi (frac(a_n t) + frac(b_n t)); returns entries, passes, minimum delta seen after exit."""
    M = a.shape[0]
    nd = deltas.shape[0]
    inside = np.ones(nd, dtype=np.bool_)
    exited = np.zeros(nd, dtype=np.bool_)
    armed = np.zeros(nd, dtype=np.bool_)
    nent = np.zeros(nd, dtype=np.int64)
    npass = np.zeros(nd, dtype=np.int64)
    t = 0.0
    nstep = 0
    dmin_after = 10.0
    while t < T:
        re = 0.0
        im = 0.0
        for k in range(M):
            ph = 2.0 * np.pi * (((a[k] * t) % 1.0) + ((b[k] * t) % 1.0))
            re += p[k] * np.cos(ph)
            im -= p[k] * np.sin(ph)
        absA = np.sqrt(re * re + im * im)
        d = np.sqrt(max(2.0 * (1.0 - absA), 0.0))
        gap = 10.0
        for j in range(nd):
            dj = deltas[j]
            if d < dj:
                if not inside[j]:
                    inside[j] = True
                    if exited[j]:
                        nent[j] += 1
                    if armed[j]:
                        npass[j] += 1
                        armed[j] = False
            else:
                if inside[j]:
                    inside[j] = False
                    exited[j] = True
                if d > 2.0 * dj:
                    armed[j] = True
            g = abs(d - dj)
            if g < gap:
                gap = g
        if exited[nd - 1] and d < dmin_after:
            dmin_after = d
        h = gap / dE
        if h < hmin:
            h = hmin
        t += h
        nstep += 1
    return nent, npass, nstep, dmin_after


def n_ret(ns):
    ns = [int(x) for x in ns]
    rows = [(n * n - ns[0] ** 2, n ** 3 - ns[0] ** 3) for n in ns[1:]]
    g = 0
    for r1, r2 in combinations(rows, 2):
        g = gcd(g, abs(r1[0] * r2[1] - r1[1] * r2[0]))
    return g


def unit_ball(k):
    return np.pi ** (k / 2) / gamma(k / 2 + 1)


def box_pred(M, eps):
    n = np.arange(1, M + 1, dtype=float)
    p = np.full(M, 1 / M)
    C = np.cov(np.vstack([n ** 2, n ** 3]), aweights=p, bias=True)
    u = n ** 2 + eps * n ** 3
    sE = np.sqrt(p @ (u - p @ u) ** 2)
    return np.pi * np.sqrt(np.linalg.det(C)) / (n_ret(n) * sE), C, sE


def generic_pred(w, p):
    M = w.size
    dE = np.sqrt(p @ (w - p @ w) ** 2)
    return (2 * np.pi) ** (M - 1) * np.sqrt(np.prod(p)) / (unit_ball(M - 2) * dE), M - 2


def fit_slope(d, tau, sel):
    x, y = np.log(d[sel]), np.log(tau[sel])
    return np.polyfit(x, y, 1)[0]


def records_box(M, eps, tmax, Amax=600):
    """measured record returns (fine grid + refinement) vs lattice prediction."""
    n = np.arange(1, M + 1, dtype=float)
    p = np.full(M, 1 / M)
    wmax = 2 * np.pi * (n[-1] ** 2 + eps * n[-1] ** 3)
    dt = 1 / (wmax * 6)
    u = n ** 2 + eps * n ** 3
    dE = 2 * np.pi * np.sqrt(p @ (u - p @ u) ** 2)  # Lipschitz constant of delta(t)

    def delta_of(t):
        ph = 2 * np.pi * (np.mod(np.outer(np.atleast_1d(t), n ** 2), 1) + np.mod(np.outer(np.atleast_1d(t), eps * n ** 3), 1))
        A = np.abs(np.exp(-1j * ph) @ p)
        return np.sqrt(np.maximum(2 * (1 - A), 0))
    recs = []
    best = 10.0
    t0 = 0.05
    chunk = 200000
    while t0 < tmax:
        g = t0 + dt * np.arange(chunk)
        g = g[g < tmax]
        d = delta_of(g)
        # a dip below 'best' between grid points must show a grid local minimum below best + dE*dt
        idx = np.where((d[1:-1] <= d[:-2]) & (d[1:-1] <= d[2:]) & (d[1:-1] < best + dE * dt))[0] + 1
        for k in idx:
            r = minimize_scalar(lambda t: delta_of(t)[0], bounds=(g[k] - dt, g[k] + dt), method="bounded",
                                options={"xatol": 1e-12})
            if r.fun < best:
                best = r.fun
                recs.append((r.x, r.fun))
        t0 = g[-1] + dt if g.size else tmax
    # prediction: lattice points (A/2, B/2), A = B mod 2
    _, C, sE = box_pred(M, eps)
    cst = np.pi * np.sqrt(np.linalg.det(C)) / sE
    pred = []
    bestp = 10.0
    for A in range(1, Amax + 1):
        B0 = int(round(eps * A))
        cands = [B for B in (B0 - 1, B0, B0 + 1) if (A - B) % 2 == 0]
        B = min(cands, key=lambda B: abs(eps * A - B))
        e = abs(eps * A - B)
        if e * cst < bestp:
            bestp = e * cst
            pred.append((A / 2, e * cst, A, B))
    return recs, pred


def torus_minima(M, G, dmax):
    """All distinct local minima of delta on T^2 (theta1, theta2) with depth < dmax, and their
    quadratic forms Q = Hessian(delta^2)/2. Post-hoc diagnostic (added after the first run showed
    a crossover in the box Kac ratio)."""
    from scipy.optimize import minimize
    n = np.arange(1, M + 1, dtype=float)
    p = np.full(M, 1 / M)

    def f(x):
        return 2 * (1 - abs(np.sum(p * np.exp(-1j * (n ** 2 * x[0] + n ** 3 * x[1])))))
    th = np.linspace(0, 2 * np.pi, G, endpoint=False)
    d2 = np.empty((G, G), dtype=np.float32)
    for i0 in range(0, G, 200):
        T1 = th[i0:i0 + 200][:, None]
        A = np.zeros((T1.shape[0], G), complex)
        for k in range(M):
            A += p[k] * np.exp(-1j * (n[k] ** 2 * T1 + n[k] ** 3 * th[None, :]))
        d2[i0:i0 + 200] = 2 * (1 - np.abs(A))
    is_min = np.ones_like(d2, bool)
    for s1 in (-1, 0, 1):
        for s2 in (-1, 0, 1):
            if s1 or s2:
                is_min &= d2 <= np.roll(np.roll(d2, s1, 0), s2, 1)
    cand = np.argwhere(is_min & (d2 < dmax ** 2))
    found = []
    for i, j in cand:
        r = minimize(f, [th[i], th[j]], method="BFGS", options=dict(gtol=1e-13))
        x = r.x % (2 * np.pi)
        if any(np.hypot(*np.angle(np.exp(1j * (x - y)))) < 1e-4 for y, _, _ in found):
            continue
        h = 1e-5
        H = np.empty((2, 2))
        for a in range(2):
            for b in range(2):
                ea, eb = np.eye(2)[a] * h, np.eye(2)[b] * h
                H[a, b] = (f(x + ea + eb) - f(x + ea - eb) - f(x - ea + eb) + f(x - ea - eb)) / (4 * h * h)
        found.append((x, np.sqrt(max(r.fun, 0.0)), H / 2))
    found.sort(key=lambda z: z[1])
    return found


def kac_extended(minima, eps, deltas):
    v = 2 * np.pi * np.array([1.0, eps])
    rate = np.zeros(deltas.size)
    for x, d, Q in minima:
        if np.linalg.det(Q) <= 0:
            continue
        r = np.sqrt(np.maximum(deltas ** 2 - d ** 2, 0.0))
        rate += 2 * r * np.sqrt(v @ Q @ v) / np.sqrt(np.linalg.det(Q)) / (2 * np.pi) ** 2
    return 1 / rate


def main():
    t_start = time.time()
    print("=" * 90)
    print("T4c  near-return statistics: tau_bar(delta) = mean time between entries into delta-ball")
    print("=" * 90)
    out = {}
    # warm-up compile
    scan(np.array([1.0]), np.array([0.0]), np.array([1.0]), 1.0, np.array([0.5]), 1.0, 0.01)
    # ---------------- (a) box
    eps = GOLD
    cfg_box = {3: (0.004, 4e4), 4: (0.005, 1.0e5), 6: (0.01, 1.2e5), 10: (0.02, 6e4)}
    for M, (dmin, T) in cfg_box.items():
        n = np.arange(1, M + 1, dtype=float)
        p = np.full(M, 1 / M)
        a, b = n ** 2, eps * n ** 3
        u = a + b
        dE = 2 * np.pi * np.sqrt(p @ (u - p @ u) ** 2)
        deltas = np.geomspace(0.6, dmin, 14)
        t0 = time.time()
        nent, npass, nstep, dmn = scan(a, b, p, dE, deltas, T, 0.02 * dmin / dE)
        k_pred, C, sE = box_pred(M, eps)
        tau = T / np.maximum(nent, 1)
        out[("box", M)] = (deltas, tau, nent, npass, k_pred / deltas, T)
        sel = (deltas <= 0.1) & (nent >= 30)
        sl = fit_slope(deltas, tau, sel)
        print(f"\n(a) box M={M}, eps={eps:.6f}: N_ret={n_ret(n)}, Kac tau*delta = {k_pred:.4f} T_rev, "
              f"T_run={T:.0e} T_rev, {nstep:.2e} steps, {time.time()-t0:.1f} s")
        print(f"    fitted exponent (delta<=0.1, >=30 entries) = {sl:.3f}  (predicted -1)")
        print("    delta     entries   passes   tau_bar     Kac pred    ratio")
        for j in range(deltas.size):
            print(f"    {deltas[j]:.4f}  {nent[j]:8d} {npass[j]:8d}  {tau[j]:10.4g}  {k_pred/deltas[j]:10.4g}  "
                  f"{tau[j]/(k_pred/deltas[j]):6.3f}")
    # ---------------- post hoc: non-exact near-return points on T^2 (M = 4, 6)
    print("\npost hoc: local minima of delta on the 2-torus and the extended Kac prediction")
    ext = {}
    for M, G in [(4, 2000), (6, 4000)]:
        mins = torus_minima(M, G, 0.62)
        deltas, tau, nent = out[("box", M)][:3]
        ext[M] = kac_extended(mins, eps, deltas)
        depths = np.round([m[1] for m in mins], 4)
        uq, cnt = np.unique(depths, return_counts=True)
        print(f"  M={M}: {len(mins)} minima with depth < 0.62; (depth, count) for the lowest: "
              + ", ".join(f"({a:.4f}, {b})" for a, b in list(zip(uq, cnt))[:6]))
        print("    delta    tau_meas   Kac(exact returns only)   Kac(all minima)   ratio meas/all")
        for j in range(deltas.size):
            print(f"    {deltas[j]:.4f}  {tau[j]:9.4g}  {out[('box', M)][4][j]:10.4g}            "
                  f"{ext[M][j]:10.4g}        {tau[j]/ext[M][j]:.3f}")
    # ---------------- (b) generic spectra
    rng = np.random.default_rng(2026)
    cfg_gen = {3: (0.004, 2e5), 4: (0.012, 6e6), 5: (0.035, 2.5e7)}
    for M, (dmin, T) in cfg_gen.items():
        u = rng.uniform(0, 1, M)
        p = np.full(M, 1 / M)
        w = 2 * np.pi * u
        k_pred, expo = generic_pred(w, p)
        dE = np.sqrt(p @ (w - p @ w) ** 2)
        deltas = np.geomspace(0.6, dmin, 14)
        t0 = time.time()
        nent, npass, nstep, dmn = scan(np.zeros(M), u, p, dE, deltas, T, 0.02 * dmin / dE)
        tau = T / np.maximum(nent, 1)
        pred = k_pred / deltas ** expo
        out[("gen", M)] = (deltas, tau, nent, npass, pred, T)
        sel = (deltas <= 0.15) & (nent >= 30)
        sl = fit_slope(deltas, tau, sel)
        print(f"\n(b) generic M={M}: u = {np.round(u, 4)}, T_run={T:.0e}, {nstep:.2e} steps, {time.time()-t0:.1f} s")
        print(f"    fitted exponent (delta<=0.15, >=30 entries) = {sl:.3f}  (predicted {-expo})")
        print("    delta     entries   passes   tau_bar     Kac pred    ratio")
        for j in range(deltas.size):
            print(f"    {deltas[j]:.4f}  {nent[j]:8d} {npass[j]:8d}  {tau[j]:10.4g}  {pred[j]:10.4g}  "
                  f"{tau[j]/pred[j]:6.3f}")
    # ---------------- records / continued fractions
    print("\nrecord returns (box, eps = golden), measured vs lattice prediction tau = A/2, A = B mod 2")
    rec_out = {}
    for M, tmax in [(4, 300.0), (6, 120.0)]:
        recs, pred = records_box(M, GOLD, tmax)
        rec_out[M] = (recs, pred)
        print(f"  M={M}: measured records (tau, delta):")
        print("    " + ", ".join(f"({t:.3f}, {d:.3g})" for t, d in recs[-12:]))
        pp = [x for x in pred if x[0] <= tmax]
        print("    predicted (tau=A/2, delta, A, B): " + ", ".join(f"({t:g}, {d:.3g}, {A}, {B})" for t, d, A, B in pp))
    # ---------------- figure
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    for j, M in enumerate(cfg_box):
        d, tau, nent, npass, pred, T = out[("box", M)]
        ok = nent >= 10
        ax[0].loglog(d[ok], tau[ok], "o", ms=4, color=SERIES[j], label=f"box n²+εn³, M={M}")
        ax[0].loglog(d, pred, "-", lw=1, color=SERIES[j], alpha=0.8)
        if M in ext:
            ax[0].loglog(d, ext[M], "--", lw=1, color=SERIES[j], alpha=0.8)
    ax[0].plot([], [], "k-", lw=1, label="Kac, exact returns")
    ax[0].plot([], [], "k--", lw=1, label="Kac, + near-return points\n(post hoc, M=4, 6)")
    ax[0].set_xlabel("return tolerance δ = min‖ψ(t) − e^{iχ}ψ₀‖")
    ax[0].set_ylabel("mean time between returns  [T_rev]")
    ax[0].set_title("Perturbed box: two clock hands → τ ∝ 1/δ\nfor every M (lines: Kac prediction)")
    ax[0].legend(loc="lower left", fontsize=7)
    for j, M in enumerate(cfg_gen):
        d, tau, nent, npass, pred, T = out[("gen", M)]
        ok = nent >= 10
        ax[1].loglog(d[ok], tau[ok], "o", ms=4, color=SERIES[j + 4], label=f"random spectrum, M={M}")
        ax[1].loglog(d, pred, "-", lw=1, color=SERIES[j + 4], alpha=0.8)
    ax[1].set_xlabel("return tolerance δ")
    ax[1].set_ylabel("mean time between returns  [1/ω units]")
    ax[1].set_title("Incommensurate levels: M−1 hands → τ ∝ δ^−(M−2)\n(lines: Kac prediction, no fit)")
    ax[1].legend(loc="upper right")
    fig.tight_layout()
    save(fig, "k6/sa3_kac_returns.png")
    # records figure
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    recs, pred = rec_out[4]
    tr, dr = np.array(recs).T
    ax.loglog(tr, dr, "o", ms=5, color=SERIES[0], label="measured record returns (M=4)")
    tp = np.array([x[0] for x in pred if x[0] <= 300])
    dp = np.array([x[1] for x in pred if x[0] <= 300])
    ax.loglog(tp, dp, "x", ms=7, color=SERIES[1], label="predicted: τ = A/2, A ≡ B (mod 2),\nbest |εA − B| (ε = golden ratio − 1)")
    ax.set_xlabel("time  t / T_rev")
    ax.set_ylabel("closest return so far  δ")
    ax.set_title("Close returns: records sit at the predicted\ncontinued-fraction times τ = A/2")
    ax.legend(loc="lower left")
    fig.tight_layout()
    save(fig, "k6/sa3_records.png")
    np.savez(ROOT / "experiments/k6/sa3_kac_returns.npz",
             **{f"{k[0]}_{k[1]}": np.vstack([v[0], v[1], v[2], v[3], v[4]]) for k, v in out.items()})
    print(f"\ntotal runtime {time.time()-t_start:.0f} s")


if __name__ == "__main__":
    main()
