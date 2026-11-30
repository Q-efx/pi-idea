"""K6.sa4 summary mode: rebuild all B2 tables and figures from the checkpoints (no integration).

    OMP_NUM_THREADS=1 .venv/bin/python experiments/k6/sa4_analyze.py        # ~5 s, ~0.3 GB
Writes experiments/k6/sa4_summary.txt and figures/k6/sa4_*.png (only for campaigns that exist).
Campaigns are produced by experiments/k6/sa4_chain.sh (see sa4_runs.py for names and costs).
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import sa4_core as C  # noqa: E402
import sa4_runs as R  # noqa: E402
from common import style, save, SERIES, INK2  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

S = R.specs()
OUT = []
K1_ALPHA = {0.2: (0.282, 0.550), 0.1: (0.294, 0.426), 0.05: (0.297, 0.358)}  # K1 #24 (fput.py)
XI_EQ = 0.9   # T_eq criterion: cumulative xi >= 0.9 (K1 convention)


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def load(name):
    if name not in S or not (C.CKPT / f"{name}.npz").exists():
        return None
    c = C.Campaign(S[name])
    r = c.results()
    r["done"] = c.done
    r["wall"] = c.wall_used
    return r


def at(r, T, key="xi_cum"):
    i = np.searchsorted(r["t"], T * 0.9999)
    return r[key][i] if i < r["t"].size else np.full(r[key].shape[1], np.nan)


def window_xi(r, t1, t2):
    """xi of the mode energies averaged over [t1, t2] (from cumulative means), per seed."""
    i1, i2 = np.searchsorted(r["t"], t1 * 0.9999), np.searchsorted(r["t"], t2 * 0.9999)
    if i2 >= r["t"].size:
        return np.full(r["Ebar"].shape[1], np.nan)
    a, b = r["t"][i1], r["t"][i2]
    Ew = (r["Ebar"][i2] * b - r["Ebar"][i1] * a) / (b - a)
    return C.xi(C.shares(Ew))


def t_cross(r, thr=XI_EQ, key="xi_cum"):
    """First record time where xi >= thr, per seed (nan if never)."""
    out = np.full(r[key].shape[1], np.nan)
    for m in range(out.size):
        idx = np.nonzero(r[key][:, m] >= thr)[0]
        if idx.size:
            out[m] = r["t"][idx[0]]
    return out


def mean_se(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return np.nan, np.nan, np.nan
    return x.mean(), (x.std(ddof=1) / np.sqrt(x.size) if x.size > 1 else np.nan), (x.std(ddof=1) if x.size > 1 else np.nan)


# ------------------------------------------------------------------ (1) anchor convergence
def anchor_section():
    p("## (1) Anchor IC (alpha, eps=1e-3, mode 1, p=0): single trajectories")
    p("run                     xi_cum(1e6) xi_cum(1e7) xi_cum(1e8)  rise 1e7->1e8  lam(1e8)   max relerr  wall")
    rows = []
    for sch, dts in (("y4", (0.2, 0.1, 0.05, 0.025)), ("y6a", (0.2, 0.1, 0.05))):
        for dt in dts:
            r = load(f"a_anchor_{sch}_{dt}")
            if r is None:
                continue
            x6, x7, x8 = at(r, 1e6)[0], at(r, 1e7)[0], at(r, 1e8)[0]
            lam = r["lam"][-1, 0]
            p(f"a_anchor_{sch}_{dt:<6}      {x6:.3f}       {x7:.3f}       {x8:.3f}        {x8 - x7:+.3f}      "
              f"{lam:.2e}   {r['relerr'][-1, 0]:.1e}   {r['wall']:.0f}s{'' if r['done'] else ' (running)'}")
            rows.append((sch, dt, r))
    for dt, (x7, x8) in K1_ALPHA.items():
        p(f"K1 fput.py y4 dt={dt:<5}          -           {x7:.3f}       {x8:.3f}        {x8 - x7:+.3f}")
    k1 = HERE / "sa4_ckpt" / "k1repro_fput_0.2.log"
    if k1.exists():
        p("K1's own fput.py re-run here (k1_check_long.py 0.2): " + k1.read_text().strip())
    r_nt = load("a_anchor_y4_0.2_nt")
    if r_nt is not None and r_nt["done"]:
        p(f"own y4 dt=0.2 without the tangent code path (round-off-level difference only): "
          f"xi_cum(1e7) {at(r_nt, 1e7)[0]:.3f}, xi_cum(1e8) {at(r_nt, 1e8)[0]:.3f}")
    if not rows:
        return
    ref = load("a_anchor_y6a_0.05")
    if ref is not None and ref["done"]:
        p("predictability horizon: first t where the snapshot shares differ from y6a dt=0.05 by L1 > 0.1 / > 0.5")
        eref = C.shares(ref["E"][:, 0])
        for sch, dt, r in rows:
            if (sch, dt) == ("y6a", 0.05) or r["t"].size != ref["t"].size:
                continue
            d = np.abs(C.shares(r["E"][:, 0]) - eref).sum(axis=1)
            t1 = r["t"][np.argmax(d > 0.1)] if np.any(d > 0.1) else np.nan
            t5 = r["t"][np.argmax(d > 0.5)] if np.any(d > 0.5) else np.nan
            p(f"   {sch} dt={dt}: {t1:.2g} / {t5:.2g}")
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    ls = {"y4": "-", "y6a": "--"}
    cidx = {0.2: 0, 0.1: 1, 0.05: 2, 0.025: 3}
    for sch, dt, r in rows:
        ax.semilogx(r["t"], r["xi_cum"][:, 0], ls[sch], color=SERIES[cidx[dt]], lw=1.4,
                    label=f"{sch}, dt = {dt}")
    for dt, (x7, x8) in K1_ALPHA.items():
        ax.plot([1e7, 1e8], [x7, x8], "o", color=SERIES[cidx[dt]], ms=6, mfc="none", mew=1.5)
    ax.plot([], [], "o", color=INK2, mfc="none", label="K1 (fput.py), same IC and dt")
    ax.set_xlabel("time t (units of sqrt(m/kappa))")
    ax.set_ylabel("cumulative xi = e^S/N of time-averaged shares")
    ax.set_title("alpha-FPUT, eps = 1e-3, mode-1 start: same IC, different integrators")
    ax.set_xlim(1e2, 1.2e8)
    ax.legend(fontsize=7, loc="upper left")
    save(fig, "k6/sa4_anchor_convergence.png")


# ------------------------------------------------------------------ (2) near-anchor ensembles
ENS_A = ["a_ulp_y4_0.2", "a_m1n_y4_0.2", "a_m1n_y4_0.05", "a_m1n_y6a_0.1", "a_lowk_y4_0.2", "a_long_y4_0.2", "a_long_y6a_0.2"]
ENS_B = ["b_m1n_y4_0.1", "b_m1n_y6a_0.2", "b_lowk_y4_0.1", "b_long_y4_0.2"]


def ensemble_section(names, title, fig_name):
    p("")
    p(f"## {title}")
    p("campaign            M  xi_cum(1e6) mean±se   xi_cum(1e7) mean±se   xi_cum(1e8) mean±se (sd)   "
      "rise 1e7->1e8 mean±se   window xi[1e7,1e8]   lam(1e8) mean [min,max]   max relerr")
    rs = []
    for n in names:
        r = load(n)
        if r is None:
            continue
        M = r["xi_cum"].shape[1]
        x6, x7, x8 = at(r, 1e6), at(r, 1e7), at(r, 1e8)
        m6, s6, _ = mean_se(x6)
        m7, s7, _ = mean_se(x7)
        m8, s8, d8 = mean_se(x8)
        mr, sr, _ = mean_se(x8 - x7)
        wx = window_xi(r, 1e7, 1e8)
        lam = r["lam"][-1]
        lam_s = (f"{np.nanmean(lam):.2e} [{np.nanmin(lam):.1e},{np.nanmax(lam):.1e}]"
                 if S[n]["lyap"] else "      -")
        p(f"{n:18s} {M:2d}  {m6:.3f}±{s6:.3f}          {m7:.3f}±{s7:.3f}          {m8:.3f}±{s8:.3f} ({d8:.3f})"
          f"          {mr:+.3f}±{sr:.3f}           {np.nanmean(wx):.3f}            {lam_s}   "
          f"{r['relerr'][-1].max():.1e}{'' if r['done'] else '  (running, t=%.2g)' % r['t'][-1]}")
        p(f"   per seed xi_cum(1e8): {np.round(x8, 3)}")
        sel = (r["t"] >= 1e7) & (r["t"] <= 1e8 * 1.0001)
        if sel.any():
            sn = r["xi_snap"][sel]
            p(f"   snapshot xi over records in [1e7,1e8]: mean {np.nanmean(sn):.3f}, per-seed means "
              f"{np.round(np.nanmean(sn, axis=0), 3)} (Boltzmann/Dirichlet snapshot value for N=32: 0.668)")
        rs.append((n, r))
    if not rs:
        return rs
    done = [(n, r) for n, r in rs if r["done"]]
    for i in range(len(done)):
        for j in range(i + 1, len(done)):
            (na, ra), (nb, rb) = done[i], done[j]
            for lab, T0 in (("xi_cum(1e8)", None), ("rise 1e7->1e8", 1e7)):
                xa, xb = at(ra, 1e8), at(rb, 1e8)
                if T0:
                    xa, xb = xa - at(ra, T0), xb - at(rb, T0)
                ma, sa, _ = mean_se(xa)
                mb, sb, _ = mean_se(xb)
                z = (ma - mb) / np.sqrt(sa ** 2 + sb ** 2)
                p(f"   compare {lab}: {na} - {nb} = {ma - mb:+.3f} +- {np.sqrt(sa ** 2 + sb ** 2):.3f}  ({z:+.1f} s.e.)")
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    for i, (n, r) in enumerate(rs):
        col = SERIES[i % len(SERIES)]
        for m in range(r["xi_cum"].shape[1]):
            ax.semilogx(r["t"], r["xi_cum"][:, m], color=col, lw=0.5, alpha=0.35)
        ax.semilogx(r["t"], np.nanmean(r["xi_cum"], axis=1), color=col, lw=2.0,
                    label=f"{n} (mean of {r['xi_cum'].shape[1]})")
    ax.set_xlabel("time t")
    ax.set_ylabel("cumulative xi (thin: single seeds)")
    ax.set_title(title)
    ax.set_xlim(1e2, 1.2e8)
    ax.legend(fontsize=7, loc="upper left")
    save(fig, fig_name)
    return rs


# ------------------------------------------------------------------ (3) Lyapunov
def lyap_section(groups, fig_name):
    p("")
    p("## Finite-time maximal Lyapunov exponent lambda(t) (tangent map), mean over seeds")
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    i = 0
    for n in groups:
        r = load(n)
        if r is None or not S[n]["lyap"]:
            continue
        lam = r["lam"]
        line = "  ".join(f"{T:.0e}:{np.nanmean(at(r, T, 'lam')):.2e}" for T in (1e4, 1e5, 1e6, 1e7, 1e8)
                         if T <= r["t"][-1] * 1.0001)
        p(f"{n:20s} {line}")
        ax.loglog(r["t"], np.nanmean(lam, axis=1), color=SERIES[i % 8], lw=1.8, label=n)
        if lam.shape[1] > 1:
            ax.fill_between(r["t"], np.nanmin(lam, axis=1), np.nanmax(lam, axis=1), color=SERIES[i % 8],
                            alpha=0.12, lw=0)
        i += 1
    tt = np.logspace(3, 8, 50)
    ax.loglog(tt, 3 * np.log(tt) / tt, ":", color=INK2, lw=1.2, label="~ ln(t)/t (regular-orbit decay)")
    ax.set_xlabel("time t")
    ax.set_ylabel("finite-time Lyapunov exponent lambda(t)")
    ax.set_title("Is the low-energy chain chaotic? (band: min-max over seeds)")
    ax.legend(fontsize=7, loc="lower left")
    save(fig, fig_name)


def t_window(r, thr=XI_EQ):
    """First record time t where xi of the energies averaged over [t/2, t] >= thr, per seed."""
    t = r["t"]
    M = r["Ebar"].shape[1]
    out = np.full(M, np.nan)
    for i in range(1, t.size):
        j = np.searchsorted(t, t[i] / 2 * 0.9999)
        if j >= i or t[j] < 1e3:
            continue
        Ew = (r["Ebar"][i] * t[i] - r["Ebar"][j] * t[j]) / (t[i] - t[j])
        x = C.xi(C.shares(Ew))
        for m in range(M):
            if np.isnan(out[m]) and x[m] >= thr:
                out[m] = t[i]
    return out


def gmean_range(x, tmax):
    """Geometric mean over seeds; seeds that never cross count as t_max (-> lower bound)."""
    y = np.where(np.isfinite(x), x, tmax)
    return np.exp(np.mean(np.log(y))), y.min(), y.max(), int(np.sum(~np.isfinite(x)))


def scan_section():
    p("")
    p("## (4) Equipartition-time scans (mode 1 + 1e-8 noise, 8 seeds, y6a dt=0.2)")
    p("criterion A: cumulative xi >= 0.9 (K1); criterion B: xi of the [t/2, t] window average >= 0.9")
    res = {}
    for model, scan, eps_target in (("a", R.A_SCAN, 1e-3), ("b", R.B_SCAN, 1e-2), ("bl", R.BL_SCAN, 1e-2)):
        p(f"model {model}:  eps     T_A gmean [min,max] (#not reached)      T_B gmean [min,max] (#nr)     "
          f"lam(t_max) mean [min,max]    max relerr   xi_cum(t_max) mean")
        rows = []
        for eps, tmax in sorted(scan.items(), reverse=True):
            r = load(f"{model}_scan_{eps}")
            if r is None or not r["done"]:
                continue
            ta, tb = t_cross(r), t_window(r)
            ga, a0, a1, na = gmean_range(ta, tmax)
            gb, b0, b1, nb = gmean_range(tb, tmax)
            lam = r["lam"][-1]
            p(f"         {eps:<7} {ga:9.3g} [{a0:.2g},{a1:.2g}] ({na})            {gb:9.3g} [{b0:.2g},{b1:.2g}] ({nb})"
              f"        {lam.mean():.2e} [{lam.min():.1e},{lam.max():.1e}]   {r['relerr'][-1].max():.1e}"
              f"   {r['xi_cum'][-1].mean():.3f}")
            rows.append((eps, ga, gb, na, nb, lam.mean(), lam.min(), lam.max(), tmax))
        res[model] = (rows, eps_target)
        full = [(e, ga, gb) for e, ga, gb, na, nb, *_ in rows if na == 0 and nb == 0]
        if len(full) >= 3:
            le = np.log10([f[0] for f in full])
            for lab, k in (("A", 1), ("B", 2)):
                lt = np.log10([f[k] for f in full])
                sl, ic = np.polyfit(le, lt, 1)
                sl2, ic2 = np.polyfit(le[-3:], lt[-3:], 1)  # three lowest eps
                ext = 10 ** (ic + sl * np.log10(eps_target))
                ext2 = 10 ** (ic2 + sl2 * np.log10(eps_target))
                loc = np.diff(lt) / np.diff(le)
                p(f"   fit T_{lab} ~ eps^{sl:.2f} over all fully-crossed eps -> T_{lab}({eps_target:g}) = {ext:.2g};"
                  f" 3 lowest eps: eps^{sl2:.2f} -> {ext2:.2g}; local slopes {np.round(loc, 2)}")
                res[model] += ((lab, sl, ic, sl2, ic2),)
        lam_rows = [(e, lm) for e, ga, gb, na, nb, lm, *_ in rows if na == 0 and nb == 0]  # chaotic (equalised) points only
        if len(lam_rows) >= 3:
            le = np.log10([x[0] for x in lam_rows])
            ll = np.log10([x[1] for x in lam_rows])
            sl, ic = np.polyfit(le, ll, 1)
            p(f"   lambda(t_max) ~ eps^{sl:.2f} over the equalised scan points -> extrapolated lambda({eps_target:g}) = "
              f"{10 ** (ic + sl * np.log10(eps_target)):.2g}")
    style()
    for model, lab in (("a", "alpha-FPUT, mode-1 start"), ("b", "beta-FPUT, mode-1 start"),
                       ("bl", "beta-FPUT, random phases in modes 1-4")):
        if model not in res or not res[model][0]:
            continue
        rows, eps_target = res[model][0], res[model][1]
        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        e = np.array([x[0] for x in rows])
        for k, (name, col) in enumerate((("A: cumulative xi >= 0.9", SERIES[0]),
                                         ("B: window [t/2,t] xi >= 0.9", SERIES[1]))):
            T = np.array([x[1 + k] for x in rows])
            nr = np.array([x[3 + k] for x in rows])
            ax.loglog(e[nr == 0], T[nr == 0], "o", color=col, label=name)
            if np.any(nr > 0):
                ax.loglog(e[nr > 0], T[nr > 0], "^", color=col, mfc="none", label=f"{name[:1]}: lower bound")
        for fit in res[model][2:]:
            labf, sl, ic, sl2, ic2 = fit
            col = SERIES[0] if labf == "A" else SERIES[1]
            ee = np.logspace(np.log10(eps_target), np.log10(e.max()), 50)
            ax.loglog(ee, 10 ** (ic + sl * np.log10(ee)), "-", color=col, lw=0.9, alpha=0.7,
                      label=f"{labf}: power-law fit eps^{sl:.1f}")
            full_e = np.sort([x[0] for x in rows if x[3] == 0 and x[4] == 0])
            ee2 = np.logspace(np.log10(eps_target), np.log10(full_e[min(2, full_e.size - 1)]), 30)
            ax.loglog(ee2, 10 ** (ic2 + sl2 * np.log10(ee2)), ":", color=col, lw=1.1,
                      label=f"{labf}: 3 lowest eps, eps^{sl2:.1f}")
        # direct runs at the target energy (points if crossed, open triangles = lower bound t_max)
        direct = {"a": "a_long_y4_0.2", "b": "b_m1n_y4_0.1", "bl": "b_lowk_y4_0.1"}[model]
        rd = load(direct)
        if rd is not None and rd["done"]:
            tm = rd["t"][-1]
            for k, (fn, col) in enumerate(((t_cross, SERIES[0]), (t_window, SERIES[1]))):
                g, lo, hi, nr = gmean_range(fn(rd), tm)
                if nr == 0:
                    ax.loglog([eps_target], [g], "s", color=col, ms=7,
                              label=f"{'AB'[k]}: direct run at eps={eps_target:g} ({direct})")
                else:
                    ax.loglog([eps_target], [g], "^", color=col, ms=8, mfc="none", mew=1.5,
                              label=f"{'AB'[k]}: direct run, {nr}/8 seeds not reached by t={tm:.0e}")
        ax.axvline(eps_target, color=INK2, lw=1, ls="--")
        ax.axhline(1e8, color=INK2, lw=0.8, ls=":")
        ax.text(eps_target * 1.15, 1.25e8, "t = 1e8", color=INK2, fontsize=7)
        ax.set_xlabel("energy per particle eps")
        ax.set_ylabel("T_eq (geometric mean over 8 seeds)")
        ax.set_title(f"Time to equal sharing: {lab}, N = 32", fontsize=10)
        ax.legend(fontsize=6.5, loc="upper right")
        save(fig, f"k6/sa4_teq_{model}.png")
    # lambda(eps) figure
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    k = 0
    for model, lab in (("a", "alpha, mode-1 start"), ("b", "beta, mode-1 start"), ("bl", "beta, modes 1-4 random phases")):
        if model not in res or not res[model][0]:
            continue
        rows = res[model][0]
        e = np.array([x[0] for x in rows])
        lm = np.array([x[5] for x in rows])
        lo = np.array([x[6] for x in rows])
        hi = np.array([x[7] for x in rows])
        ax.errorbar(e, lm, yerr=[lm - lo, hi - lm], fmt="o-", color=SERIES[k], capsize=2,
                    label=f"{lab} scan (mean, min-max of 8 seeds, at t_max)")
        k += 1
    for name, model, col in (("a_m1n_y6a_0.1", "alpha eps=1e-3, mode 1", SERIES[3]), ("b_m1n_y4_0.1", "beta eps=0.01, mode 1", SERIES[4]),
                             ("b_lowk_y4_0.1", "beta eps=0.01, modes 1-4", SERIES[5])):
        r = load(name)
        if r is not None and r["done"]:
            lam = r["lam"][-1]
            e0 = S[name]["eps"]
            ax.errorbar([e0], [lam.mean()], yerr=[[lam.mean() - lam.min()], [lam.max() - lam.mean()]], fmt="s",
                        color=col, capsize=2, label=f"{model}, t = 1e8 ({name})")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("energy per particle eps")
    ax.set_ylabel("maximal Lyapunov exponent lambda")
    ax.set_title("Chaos strength vs energy, N = 32 (finite-time values)")
    ax.legend(fontsize=7, loc="upper left")
    save(fig, "k6/sa4_lambda_eps.png")


def high_fraction_window(r, kmin=9):
    """Energy fraction in modes k >= kmin of the [t/2, t] window average, shape (R, M)."""
    t = r["t"]
    out = np.full(r["Ebar"].shape[:2], np.nan)
    for i in range(1, t.size):
        j = np.searchsorted(t, t[i] / 2 * 0.9999)
        if j >= i:
            continue
        Ew = (r["Ebar"][i] * t[i] - r["Ebar"][j] * t[j]) / (t[i] - t[j])
        out[i] = Ew[:, kmin - 1:].sum(axis=1) / Ew.sum(axis=1)
    return out


def leak_section(names, fig_name, title):
    p("")
    p(f"## {title}: window-averaged energy fraction in modes k >= 9 (equipartition: 24/32 = 0.75)")
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    i = 0
    for n in names:
        r = load(n)
        if r is None:
            continue
        h = high_fraction_window(r)
        vals = "  ".join(f"{T:.0e}: {np.nanmean(h[np.searchsorted(r['t'], T * 0.9999)]):.3f}"
                         for T in (1e5, 1e6, 1e7, 1e8) if T <= r["t"][-1] * 1.0001)
        p(f"{n:18s} mean over seeds  {vals}")
        col = SERIES[i % 8]
        for m in range(h.shape[1]):
            ax.semilogx(r["t"], h[:, m], color=col, lw=0.5, alpha=0.3)
        ax.semilogx(r["t"], np.nanmean(h, axis=1), color=col, lw=2, label=f"{n} (mean)")
        i += 1
    ax.axhline(0.75, color=INK2, lw=1, ls=":")
    ax.text(1.5e3, 0.76, "equal sharing (24 of 32 modes)", color=INK2, fontsize=7, va="bottom")
    ax.set_xlabel("time t")
    ax.set_ylabel("energy fraction in modes 9-32 (window [t/2, t])")
    ax.set_title(title)
    ax.set_xlim(1e3, 1.2e8)
    ax.set_ylim(0, 0.83)
    ax.legend(fontsize=7, loc="center left")
    save(fig, fig_name)


def long_section(name="a_long_y4_0.2", refname="a_m1n_y4_0.2", label="alpha-FPUT, eps = 1e-3", fig_name="k6/sa4_long_alpha.png"):
    r = load(name)
    if r is None:
        return
    p("")
    sp = S[name]
    p(f"## (5) {label}, pushed to t = {sp['t_max']:.0e} ({name}, {len(sp['seeds'])} seeds, {sp['scheme']} dt={sp['dt']}; "
      f"reached t={r['t'][-1]:.3g})")
    ref = load(refname) if refname else None
    if ref is not None and r["t"][-1] >= 1e8:
        same = np.max(np.abs(at(r, 1e8) - at(ref, 1e8)[:8]))
        same_alg = (S[name]["scheme"], S[name]["dt"]) == (S[refname]["scheme"], S[refname]["dt"])
        kind = "determinism check (same scheme and dt)" if same_alg else "consistency check (different dt)"
        p(f"   {kind} vs {refname} seeds 0-7 at t=1e8: max |diff xi_cum| = {same:.1e}")
    h = high_fraction_window(r)
    for T in (1e7, 3e7, 1e8, 2e8, 3e8, 4e8, 5e8, 1e9):
        if T > r["t"][-1] * 1.0001:
            break
        i = np.searchsorted(r["t"], T * 0.9999)
        xc = r["xi_cum"][i]
        wx = window_xi(r, T / 2, T)
        p(f"   t={T:.0e}: cum xi {xc.mean():.3f} [{xc.min():.3f},{xc.max():.3f}]  window[t/2,t] xi {np.nanmean(wx):.3f}"
          f"  E(k>=9) {np.nanmean(h[i]):.3f}  snapshot xi {r['xi_snap'][i].mean():.3f}  relerr {r['relerr'][i].max():.1e}")
    ta, tb = t_cross(r), t_window(r)
    p(f"   per seed T_A (cum xi>=0.9): {ta}")
    p(f"   per seed T_B (window xi>=0.9): {tb}")
    if fig_name is None:
        return
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    for m in range(r["xi_cum"].shape[1]):
        ax.semilogx(r["t"], r["xi_cum"][:, m], color=SERIES[0], lw=0.6, alpha=0.4)
    ax.semilogx(r["t"], r["xi_cum"].mean(axis=1), color=SERIES[0], lw=2.2, label="cumulative xi (mean of 8; thin: single seeds)")
    wxs = np.array([window_xi(r, T / 2, T) for T in r["t"]])
    ax.semilogx(r["t"], np.nanmean(wxs, axis=1), color=SERIES[1], lw=2.0, label="window xi, [t/2, t] (mean of 8)")
    rc = load("a_long_y6a_0.2") if name == "a_long_y4_0.2" else None
    if rc is not None and rc["t"].size > 10:
        wc = np.array([window_xi(rc, T / 2, T) for T in rc["t"]])
        ax.semilogx(rc["t"], np.nanmean(wc, axis=1), "--", color=SERIES[4], lw=1.6,
                    label=f"window xi, y6a accuracy control (mean of {wc.shape[1]})")
    ax.semilogx(r["t"], r["xi_snap"].mean(axis=1), color=SERIES[2], lw=1.0, alpha=0.8,
                label="snapshot xi (mean of 8)")
    ax.axhline(1.0, color=INK2, lw=0.8, ls=":")
    ax.axhline(0.668, color=SERIES[2], lw=0.8, ls=":")
    ax.text(1.5e2, 0.675, "snapshot value when equalised (0.668)", color=SERIES[2], fontsize=7)
    ax.set_xlabel("time t")
    ax.set_ylabel("equality meter xi")
    ax.set_title(f"{label}, N = 32, mode-1 start: the long run")
    ax.set_xlim(1e2, 1.2e9)
    ax.set_ylim(0, 1.18)
    ax.legend(fontsize=7, loc="upper left")
    save(fig, fig_name)


def verdict_figure():
    """Headline: window-averaged xi ([t/2, t]) vs t, mean and seed range, for the three key cases."""
    cases = [("a_long_y4_0.2", "a_m1n_y6a_0.1", "alpha, eps=1e-3, mode-1 start", SERIES[0]),
             ("b_long_y4_0.2", "b_m1n_y4_0.1", "beta, eps=0.01, mode-1 start", SERIES[1]),
             ("b_lowk_y4_0.1", None, "beta, eps=0.01, random phases in modes 1-4", SERIES[2])]
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    any_ = False
    for name, fallback, lab, col in cases:
        r = load(name)
        if r is None or r["t"].size < 10:
            r = load(fallback) if fallback else None
            if r is None:
                continue
        any_ = True
        sel = r["t"] >= 2e3
        t = r["t"][sel]
        wx = np.array([window_xi(r, T / 2, T) for T in t])
        ax.semilogx(t, np.nanmean(wx, axis=1), color=col, lw=2, label=f"{lab} (mean of {wx.shape[1]})")
        ax.fill_between(t, np.nanmin(wx, axis=1), np.nanmax(wx, axis=1), color=col, alpha=0.15, lw=0)
    if not any_:
        return
    ax.axhline(1.0, color=INK2, lw=0.8, ls=":")
    ax.text(2.5e3, 0.965, "equal sharing", color=INK2, fontsize=7)
    ax.set_xlabel("time t (slowest wave period = 66)")
    ax.set_ylabel("xi of energies averaged over [t/2, t]")
    ax.set_title("Never or not yet? N = 32 FPUT chains at low energy")
    ax.set_xlim(2e3, 1.2e9)
    ax.set_ylim(0, 1.05)
    ax.legend(fontsize=7, loc="center left")
    save(fig, "k6/sa4_verdict.png")


def main():
    anchor_section()
    verdict_figure()
    long_section()
    long_section("b_long_y4_0.2", "b_m1n_y4_0.1", "beta-FPUT, eps = 0.01", "k6/sa4_long_beta.png")
    long_section("a_long_y6a_0.2", None, "alpha-FPUT, eps = 1e-3, y6a accuracy control (4 seeds)", None)
    ra = ensemble_section(ENS_A, "(2) alpha, eps=1e-3: ensembles (thick: mean; thin: single seeds)", "k6/sa4_ensemble_alpha.png")
    rb = ensemble_section(ENS_B, "(3) beta, eps=0.01: ensembles (thick: mean; thin: single seeds)", "k6/sa4_ensemble_beta.png")
    lyap_section(["a_anchor_y4_0.05", "a_anchor_y6a_0.1", "a_m1n_y4_0.05", "a_m1n_y6a_0.1",
                  "a_lowk_y4_0.2", "b_m1n_y4_0.1", "b_m1n_y6a_0.2", "b_lowk_y4_0.1"], "k6/sa4_lyapunov.png")
    leak_section(ENS_A, "k6/sa4_leak_alpha.png", "alpha, eps=1e-3: energy leaking to short waves")
    leak_section(ENS_B, "k6/sa4_leak_beta.png", "beta, eps=0.01: energy leaking to short waves")
    scan_section()
    (HERE / "sa4_summary.txt").write_text("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
