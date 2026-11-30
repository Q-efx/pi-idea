"""K8.sa4 summary mode for D1 (beta-FPUT, mode-1 start, eps = 0.01, N scan; q-breathers) and D2
(alpha-FPUT, eps = 1e-3: 6th-order control to 1e9, N = 16 / 64): rebuilds the tables and figures from the
checkpoints (no integration).

    OMP_NUM_THREADS=1 .venv/bin/python experiments/k8/sa4_analyze.py        # ~10 s
Reads experiments/k8/sa4_ckpt/*.npz (K8 campaigns), experiments/k6/sa4_ckpt/*.npz (K6 campaigns, read
only) and experiments/k8/sa4_qb_scan_N*.csv; writes experiments/k8/sa4_summary.txt and figures/k8/sa4_*.png.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "experiments" / "k8"))
import sa4_runs as R8  # noqa: E402  (redirects sa4_core.CKPT to experiments/k8/sa4_ckpt)
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

C = R8.C
_spec = importlib.util.spec_from_file_location("k6_sa4_runs", ROOT / "experiments" / "k6" / "sa4_runs.py")
R6 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R6)
S8, S6 = R8.specs(), R6.specs()
K8DIR, K6DIR = ROOT / "experiments" / "k8" / "sa4_ckpt", ROOT / "experiments" / "k6" / "sa4_ckpt"
OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def load(name, k6=False):
    spec, d = (S6, K6DIR) if k6 else (S8, K8DIR)
    if name not in spec or not (d / f"{name}.npz").exists():
        return None
    old = C.CKPT
    C.CKPT = d
    try:
        c = C.Campaign(spec[name])
    finally:
        C.CKPT = old
    r = c.results()
    r.update(done=c.done, wall=c.wall_used, N=spec[name]["N"], eps=spec[name]["eps"], spec=spec[name],
             t_end=c.block * c.nsub * spec[name]["dt"])
    return r


def window_E(r, i):
    """mode energies averaged over [t_i/2, t_i] (from the cumulative means); None if not available."""
    t = r["t"]
    j = np.searchsorted(t, t[i] / 2 * 0.9999)
    if j >= i or t[j] < 1e3:
        return None
    return (r["Ebar"][i] * t[i] - r["Ebar"][j] * t[j]) / (t[i] - t[j])


def t_window(r, thr=0.9):
    M = r["Ebar"].shape[1]
    out = np.full(M, np.nan)
    for i in range(1, r["t"].size):
        Ew = window_E(r, i)
        if Ew is None:
            continue
        x = C.xi(C.shares(Ew))
        for m in range(M):
            if np.isnan(out[m]) and x[m] >= thr:
                out[m] = r["t"][i]
    return out


def t_cross(r, thr=0.9):
    out = np.full(r["xi_cum"].shape[1], np.nan)
    for m in range(out.size):
        idx = np.nonzero(r["xi_cum"][:, m] >= thr)[0]
        if idx.size:
            out[m] = r["t"][idx[0]]
    return out


def even_fraction(r):
    """snapshot energy fraction in the even modes (parity breaking of the odd invariant subspace)."""
    return r["E"][:, :, 1::2].sum(axis=2) / r["E"].sum(axis=2)


def t_even(r, thr=1e-3):
    ev = even_fraction(r)
    out = np.full(ev.shape[1], np.nan)
    for m in range(ev.shape[1]):
        idx = np.nonzero(ev[:, m] > thr)[0]
        if idx.size:
            out[m] = r["t"][idx[0]]
    return out


def gm(x, tmax):
    """geometric mean over seeds (seeds that never crossed count as tmax -> lower bound), min, max, #nr."""
    y = np.where(np.isfinite(x), x, tmax)
    return np.exp(np.mean(np.log(y))), np.nanmin(y), np.nanmax(y), int(np.sum(~np.isfinite(x)))


def R_of(N, eps, beta=1.0):
    return 6 * beta * eps * N * (N + 1) / np.pi ** 2


def period1(N):
    return 2 * np.pi / C.omegas(N)[0]


def fmt(g):
    v, lo, hi, nr = g
    s = f"{v:.2e} [{lo:.1e}, {hi:.1e}]"
    return s + (f" ({nr} not reached: lower bound)" if nr else "")


# ------------------------------------------------------------------ D1
D1_K8 = {16: "b16_m1n_y4_0.1", 24: "b24_m1n_y4_0.1", 31: "b31_m1n_y4_0.1_s4", 33: "b33_m1n_y4_0.1",
         34: "b34_m1n_y4_0.1", 36: "b36_m1n_y4_0.1", 37: "b37_m1n_y4_0.1_s4",
         40: "b40_m1n_y4_0.1", 44: "b44_m1n_y4_0.1", 48: "b48_m1n_y4_0.1", 56: "b56_m1n_y4_0.1",
         64: "b64_m1n_y4_0.1"}


def d1_rows():
    rows = []
    for N in sorted(set(D1_K8) | {32}):
        r = load("b_m1n_y4_0.1", k6=True) if N == 32 else load(D1_K8[N])
        if r is None:
            continue
        rows.append((N, 0.01, r, "K6" if N == 32 else "K8"))
    # K6's N = 32 eps scan (y6a dt 0.2, 8 seeds) for the R comparison
    scan = []
    for eps in (0.012, 0.015, 0.02, 0.03, 0.05, 0.1):
        r = load(f"b_scan_{eps}", k6=True)
        if r is not None:
            scan.append((32, eps, r, "K6 scan"))
    return rows, scan


def d1_section():
    rows, scan = d1_rows()
    p("## D1: beta-FPUT, mode-1 start (+1e-8 noise, 8 seeds), beta*eps = 0.01: N scan")
    p("R = 6 beta E (N+1)/pi^2 (FIK); lam_deloc = 3 beta E (N+1)/(8 pi^2) (= R/16 for q0 = 1)")
    p("N   R      t_end   T_A gmean [min,max]            T_B gmean [min,max]            T_even>1e-3 gmean     "
      "lambda(t_end) mean       xi_cum(end) mean   shares 1/3/5/7 (cum. mean)   max relerr")
    table = []
    for N, eps, r, src in rows + scan:
        ta, tb, te = t_cross(r), t_window(r), t_even(r)
        tend = r["t"][-1]
        sh = C.shares(r["Ebar"][-1]).mean(axis=0)
        lam = r["lam"][-1]
        line = (f"{N:3d} {R_of(N, eps):6.2f} {tend:7.1e}  {fmt(gm(ta, tend)):30s} {fmt(gm(tb, tend)):30s} "
                f"{gm(te, tend)[0]:8.2e} ({gm(te, tend)[3]} nr)  {np.nanmean(lam):.2e} [{np.nanmin(lam):.1e},{np.nanmax(lam):.1e}]  "
                f"{np.mean(r['xi_cum'][-1]):.3f}   {sh[0]:.3f}/{sh[2]:.3f}/{sh[4]:.3f}/{sh[6]:.3f}   "
                f"{np.max(r['relerr'][-1]):.1e}   [{src}{', eps=' + str(eps) if src == 'K6 scan' else ''}]")
        p(line)
        table.append(dict(N=N, eps=eps, R=R_of(N, eps), src=src, ta=ta, tb=tb, te=te, tend=tend, lam=lam,
                          T1=period1(N), r=r))
    r1e9 = load("b_long_y4_0.2", k6=True)
    for t in table:
        if t["N"] == 32 and t["src"] == "K6" and r1e9 is not None:
            t["tend_long"] = r1e9["t"][-1]
    if r1e9 is not None:
        p(f"K6 N = 32 to t = {r1e9['t'][-1]:.0e} (8 seeds, y4 dt 0.2): xi_cum {np.mean(r1e9['xi_cum'][-1]):.3f}, "
          f"even-mode snapshot fraction max {np.nanmax(even_fraction(r1e9)):.1e}")
    for name in ("b28_long_y4_0.2", "b36_long_y4_0.2"):
        rl = load(name)
        if rl is not None:
            ta, te = t_cross(rl), t_even(rl)
            p(f"{name}: t_end {rl['t'][-1]:.2e}, T_A {np.round(ta / 1e6, 1)} (1e6), T_even {np.round(te / 1e6, 2)} (1e6), "
              f"xi_cum {np.round(rl['xi_cum'][-1], 3)}")
    for name in ("b36_m1n_y6a_0.2", "b40_m1n_y6a_0.2"):
        rl = load(name)
        if rl is not None:
            ta, tb, te = t_cross(rl), t_window(rl), t_even(rl)
            p(f"{name} (second integrator, seeds 0-3): T_A {np.round(ta / 1e6, 2)}, T_B {np.round(tb / 1e6, 2)}, "
              f"T_even {np.round(te / 1e6, 3)} (1e6); lambda {np.round(rl['lam'][-1] * 1e5, 2)} e-5")
    return table


def growth_rates(r, lo=1e-6, hi=1e-2):
    """per seed: slope of ln(even-mode snapshot fraction) vs t over the records where it lies in [lo, hi]."""
    ev = even_fraction(r)
    out = np.full(ev.shape[1], np.nan)
    for m in range(ev.shape[1]):
        i = np.nonzero((ev[:, m] > lo) & (ev[:, m] < hi))[0]
        if i.size >= 4 and np.any(ev[:, m] > hi):
            j = i[i < np.argmax(ev[:, m] > hi)]
            if j.size >= 4:
                out[m] = np.polyfit(r["t"][j], np.log(ev[j, m]), 1)[0]
    return out


def qb_eps_table():
    """q0 = 1 QB at beta*eps = 0.01 from all experiments/k8/sa4_qb_eps0.01*.csv (later files override)."""
    qb = {}
    for f in sorted(x for x in (ROOT / "experiments" / "k8").glob("sa4_qb_eps0.01*.csv") if "failed" not in x.name):
        d = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)
        for row in np.atleast_1d(d):
            qb[int(row["N"])] = row
    return qb


def growth_section(table):
    qb = qb_eps_table()
    p("")
    p("## D1: even-mode ENERGY growth rate of the 8-seed ensembles vs the QB's Floquet energy rate 2 ln|mu|/T (beta*eps = 0.01)")
    p("N    R      observed rate mean [min,max]                       QB: max|mu| (mode)   2 ln|mu|/T   observed / QB")
    for t in table:
        if t["src"] == "K6 scan":
            continue
        g = growth_rates(t["r"])
        q = qb.get(t["N"])
        qr = 2 * q["rate_tr"] if q is not None else np.nan
        qs = (f"{q['max_tr']:.5f} ({int(q['mode_tr'])})   {qr:.2e}" if q is not None else "no QB found / n.c.")
        obs = (f"{np.nanmean(g):.2e} [{np.nanmin(g):.1e}, {np.nanmax(g):.1e}] ({np.sum(np.isfinite(g))} seeds)"
               if np.isfinite(g).any() else "no growth to 1e-2")
        ratio = np.nanmean(g) / qr if (q is not None and qr > 0 and np.isfinite(g).any()) else np.nan
        p(f"{t['N']:3d} {t['R']:6.2f}   {obs:50s} {qs:28s} {ratio:.2f}")


def nscan_section():
    f = ROOT / "experiments" / "k8" / "sa4_d1_nscan.csv"
    if not f.exists():
        return None
    d = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)
    qb = qb_eps_table()
    ff = ROOT / "experiments" / "k8" / "sa4_qb_eps0.01_failed.csv"
    failed = set(int(x) for x in np.atleast_1d(np.genfromtxt(ff, delimiter=",", skip_header=1, usecols=0))) if ff.exists() else set()
    p("")
    p("## D1 fine N scan (experiments/k8/sa4_qb.py scan nscan): 4 seeds per N, mode-1 start + 1e-8 noise, y4 dt 0.1, t <= 6e5")
    p("N   R      #broken (even > 1e-3)  t_even median   energy rate mean   max even (median)   QB at eps=0.01: max|mu| (mode)  "
      "2ln|mu|/T   rate/QB   verdict")
    out = []
    agree = 0
    tot = 0
    for N in np.unique(d["N"]):
        m = d["N"] == N
        te, rate, ev = d[d.dtype.names[4]][m], d["obs_rate"][m], d["even_max"][m]
        nb = int(np.sum(np.isfinite(te)))
        q = qb.get(int(N))
        if q is None and int(N) in failed:
            qs, qst, qr = "no QB on the continued branch", "none", np.nan
        elif q is None:
            qs, qst, qr = "QB not computed", "nc", np.nan
        else:
            qr = 2 * q["rate_tr"]
            qst = "stable" if q["max_tr"] - 1 < 1e-5 and q["max_in"] - 1 < 1e-5 else "unstable"
            qs = f"{q['max_tr']:.5f} ({int(q['mode_tr'])})"
        frozen = nb == 0
        if qst in ("stable", "unstable"):
            tot += 1
            agree += int(frozen == (qst == "stable"))
        ratio = np.nanmean(rate) / qr if (np.isfinite(qr) and qr > 0 and np.isfinite(rate).any()) else np.nan
        p(f"{int(N):2d} {d['R'][m][0]:6.2f}   {nb}/{m.sum()}                    {np.nanmedian(te) if nb else np.nan:9.3g}     "
          f"{np.nanmean(rate) if np.isfinite(rate).any() else np.nan:9.2e}         {np.median(ev):9.2e}          {qs:30s} "
          f"{qr:9.2e}   {ratio:5.2f}   {'frozen' if frozen else 'broken'} / QB {qst}")
        out.append(dict(N=int(N), R=d["R"][m][0], frozen=frozen, te=np.nanmedian(te) if nb else np.nan, qst=qst,
                        rate=np.nanmean(rate) if np.isfinite(rate).any() else np.nan, qr=qr))
    p(f"frozen <=> QB linearly stable: agrees in {agree} of {tot} N where the QB was found")
    return out


def d1_figures(table):
    style()
    # (a) T_A, T_B, T_even vs N at eps = 0.01
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    nscan = [t for t in table if t["src"] != "K6 scan"]
    for key, lab, col, mk in (("ta", "T_A: cumulative xi >= 0.9", SERIES[0], "o"),
                              ("tb", "T_B: window [t/2, t] xi >= 0.9", SERIES[1], "s"),
                              ("te", "parity break: even modes > 1e-3", SERIES[2], "^")):
        for t in nscan:
            x = t[key]
            ok = np.isfinite(x)
            if ok.any():
                ax.plot(np.full(ok.sum(), t["N"]), x[ok], mk, color=col, alpha=0.35, ms=4)
                ax.plot(t["N"], np.exp(np.mean(np.log(x[ok]))), mk, color=col, ms=8)
            if (~ok).any():
                tend = t.get("tend_long", t["tend"])
                ax.plot(t["N"], tend, mk, color=col, mfc="white", ms=8)
                ax.annotate("", xy=(t["N"], tend * 3.0), xytext=(t["N"], tend),
                            arrowprops=dict(arrowstyle="->", color=col, lw=1.4))
        ax.plot([], [], mk, color=col, label=lab)
    ax.plot([], [], "o", color=INK2, mfc="white", label="open + arrow: not reached by the end of the run")
    ax.set_yscale("log")
    ax.set_ylim(5e3, 2e10)
    ax.set_xlabel("chain length N (beta*eps = 0.01, mode-1 start)")
    ax.set_ylabel("time (units of sqrt(m/kappa))")
    ax.set_title("beta-FPUT, slowest-wave start: frozen at some N, broken at others")
    ax.legend(fontsize=7, loc="upper right")
    save(fig, "k8/sa4_d1_times_vs_N.png")
    # (b) times vs R, in mode-1 periods: N scan vs K6's N = 32 eps scan
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    for grp, col, lab in ((nscan, SERIES[0], "eps = 0.01, N = 16-64 (K8)"),
                          ([t for t in table if t["src"] == "K6 scan"] + [t for t in table if t["N"] == 32 and t["src"] == "K6"],
                           SERIES[1], "N = 32, eps = 0.01-0.1 (K6 runs)")):
        for key, mk, fill in (("ta", "o", "full"), ("te", "^", "none")):
            Rs, ys, lb = [], [], []
            for t in grp:
                x = t[key]
                ok = np.isfinite(x)
                if ok.any():
                    Rs.append(t["R"])
                    ys.append(np.exp(np.mean(np.log(x[ok]))) / t["T1"])
                else:
                    ax.annotate("", xy=(t["R"], 2.2 * t["tend"] / t["T1"]), xytext=(t["R"], t["tend"] / t["T1"]),
                                arrowprops=dict(arrowstyle="->", color=col, lw=1.2))
            o = np.argsort(Rs)
            ax.plot(np.array(Rs)[o], np.array(ys)[o], mk + "-", color=col, mfc=col if fill == "full" else "white",
                    label=f"{lab}: {'T_A' if key == 'ta' else 'parity break'}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("R = 6 beta E (N+1) / pi^2")
    ax.set_ylabel("time / slowest-wave period")
    ax.set_title("Does R alone decide? (same R, different N)")
    ax.legend(fontsize=7, loc="lower left")
    save(fig, "k8/sa4_d1_vs_R.png")
    # (c) even-mode growth (seed medians) for several N
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    k = 0
    for t in nscan:
        ev = even_fraction(t["r"])
        ax.loglog(t["r"]["t"], np.median(ev, axis=1), color=SERIES[k % len(SERIES)], label=f"N = {t['N']} (R = {t['R']:.1f})")
        k += 1
    ax.set_xlabel("time")
    ax.set_ylabel("energy fraction in even modes (median of 8 seeds)")
    ax.set_title("Break-out goes through the even modes (parity breaking)")
    ax.set_ylim(1e-12, 1)
    ax.legend(fontsize=7, loc="lower right")
    save(fig, "k8/sa4_d1_even_modes.png")


def nscan_figure(rows):
    if not rows:
        return
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    col = {"stable": SERIES[2], "unstable": SERIES[1], "none": INK2, "nc": "#b8b8b8"}
    lab = {"stable": "q-breather linearly stable", "unstable": "q-breather unstable",
           "none": "q-breather branch not continuable to this R", "nc": "q-breather not computed"}
    seen = set()
    for r in rows:
        c = col[r["qst"]]
        l = lab[r["qst"]] if r["qst"] not in seen else None
        seen.add(r["qst"])
        if r["frozen"]:
            ax.plot(r["N"], 6e5, "o", mfc="white", mec=c, ms=8, mew=1.8, label=l)
            ax.annotate("", xy=(r["N"], 1.6e6), xytext=(r["N"], 6.6e5), arrowprops=dict(arrowstyle="->", color=c, lw=1.4))
        else:
            ax.plot(r["N"], r["te"], "o", color=c, ms=7, label=l)
    ax.plot([], [], "o", mfc="white", mec=INK2, label="open + arrow: frozen to t = 6e5 (all 4 seeds)")
    ax.set_yscale("log")
    ax.set_ylim(1e4, 3e6)
    ax.set_xlabel("chain length N (beta*eps = 0.01, mode-1 start, 4 seeds per N)")
    ax.set_ylabel("time when the even modes pass 1e-3 (median)")
    ax.set_title("Frozen or not: N by N, with the slowest-wave q-breather's stability")
    ax.legend(fontsize=7, loc="upper left")
    save(fig, "k8/sa4_d1_nscan.png")


def qb_section():
    p("")
    p("## D1: q-breather (q0 = 1) Floquet stability vs R (own Newton/Floquet code, experiments/k8/sa4_qb.py)")
    p("validation (FIK q0 = 3, N = 32): experiments/k8/sa4_qb_validate.csv")
    vf = ROOT / "experiments" / "k8" / "sa4_qb_validate.csv"
    if vf.exists():
        v = np.genfromtxt(vf, delimiter=",", names=True, dtype=None, encoding=None)
        for row in v:
            p(f"   R {row['R']:.2f}: transverse max|mu| {row['max_tr']:.6f}  (mode {row['mode_tr']})  FIK formula "
              f"{1 + np.pi ** 3 / (4 * 33 ** 2) * np.sqrt(max(row['R'] - 1, 0)):.6f}")
    data = {}
    for f in sorted((ROOT / "experiments" / "k8").glob("sa4_qb_scan_N*.csv")):
        d = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)
        data[int(d["N"][0])] = d
    tol = 1e-5
    for N in sorted(data):
        d = data[N]
        un_tr = d["max_tr"] > 1 + tol
        un_in = d["max_in"] > 1 + tol
        def runs(mask):
            out, start = [], None
            for i, m in enumerate(mask):
                if m and start is None:
                    start = i
                if (not m or i == len(mask) - 1) and start is not None:
                    end = i if m else i - 1
                    out.append(f"[{d['R'][start]:.2f}, {d['R'][end]:.2f}]")
                    start = None
            return " ".join(out) if out else "none"
        R01 = R_of(N, 0.01)
        i = np.argmin(np.abs(d["R"] - R01))
        p(f"N = {N:3d}: unstable (|mu| > 1 + {tol:g}) transverse for R in {runs(un_tr)}; in-class for R in {runs(un_in)}; "
          f"scanned up to R = {d['R'][-1]:.1f}.  At eps = 0.01 (R = {R01:.2f}; nearest grid R = {d['R'][i]:.2f}): "
          f"max|mu| tr {d['max_tr'][i]:.5f} (mode {d['mode_tr'][i]}), in {d['max_in'][i]:.5f}; QB shares 1/3/5/7 = "
          f"{d['s1'][i]:.3f}/{d['s3'][i]:.3f}/{d['s5'][i]:.3f}/{d['s7'][i]:.3f}")
    return data


def qb_figure(data, table):
    if not data:
        return
    qbe = qb_eps_table()
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    for k, N in enumerate(sorted(data)):
        d = data[N]
        g = np.maximum(np.maximum(d["max_tr"], d["max_in"]) - 1, 1e-7)
        ax.semilogy(d["R"], g, "-", color=SERIES[k % len(SERIES)], label=f"N = {N}")
        q = qbe.get(N)
        if q is not None:      # the breather exactly at beta*eps = 0.01 (sa4_qb_eps0.01*.csv)
            ge = max(max(q["max_tr"], q["max_in"]) - 1, 1e-7)
            ax.plot(q["R"], ge, "*", color=SERIES[k % len(SERIES)], ms=11, mec="k", mew=0.5)
    ax.axvline(1.0, color=INK2, ls="--", lw=1)
    ax.text(1.05, 2e-1, "FIK: R = 1", color=INK2, fontsize=7)
    ax.plot([], [], "*", color=INK2, ms=10, label="at beta*eps = 0.01 exactly")
    ax.set_xscale("log")
    ax.set_ylim(5e-8, 3)
    ax.set_xlabel("R = 6 beta E (N+1) / pi^2")
    ax.set_ylabel("max |Floquet multiplier| - 1  (floor 1e-7 = stable)")
    ax.set_title("q-breather from the slowest wave (q0 = 1): linear stability")
    ax.legend(fontsize=7, loc="lower left", bbox_to_anchor=(0.0, 0.1), ncol=2)
    save(fig, "k8/sa4_qb_floquet.png")


# ------------------------------------------------------------------ D2
def nontoda(N, eps, alpha=1.0):
    """non-Toda quartic remainder sum alpha^2 r^4/6 relative to H, time-averaged over one slowest period
    on the harmonic mode-1 orbit (order-of-magnitude scale, as K6 sa4_modham.py)."""
    q, _ = C.initial_state(N, alpha, 0.0, eps * N, "anchor")
    S, w = C.mode_matrix(N), C.omegas(N)
    Q1 = (S @ q)[0]
    ph = np.linspace(0, 2 * np.pi, 64, endpoint=False)
    vals = []
    for f in ph:
        qq = S[:, 0] * Q1 * np.cos(f)
        r = np.diff(np.concatenate([[0.0], qq, [0.0]]))
        vals.append(np.sum(alpha ** 2 * r ** 4 / 6))
    return np.mean(vals) / (eps * N)


def d2_section():
    p("")
    p("## D2: alpha-FPUT, eps = 1e-3, mode-1 start (+1e-8 noise)")
    ry4 = load("a_long_y4_0.2", k6=True)
    ry6 = load("a32_long_y6a_0.2_to1e9")
    out = {}
    for lab, r in (("K6 y4 dt 0.2, 8 seeds", ry4), ("y6a dt 0.2, seeds 0-3 (K6 to 5e8, K8 5e8 -> 1e9)", ry6)):
        if r is None:
            continue
        p(f"{lab}: t_end = {r['t'][-1]:.3g}")
        for T in (1e8, 2e8, 3e8, 5e8, 7e8, 1e9):
            i = np.searchsorted(r["t"], T * 0.9999)
            if i >= r["t"].size:
                continue
            Ew = window_E(r, i)
            wx = C.xi(C.shares(Ew)) if Ew is not None else np.full(r["xi_cum"].shape[1], np.nan)
            hi = C.shares(Ew)[:, 8:].sum(axis=1) if Ew is not None else np.nan
            p(f"   t={T:.0e}: cum xi {r['xi_cum'][i].mean():.3f} [{r['xi_cum'][i].min():.3f},{r['xi_cum'][i].max():.3f}]  "
              f"window xi {np.nanmean(wx):.3f}  modes 9-32 {np.nanmean(hi):.3f}  snapshot xi {r['xi_snap'][i].mean():.3f}  "
              f"max relerr {r['relerr'][i].max():.1e}")
        ta, tb = t_cross(r), t_window(r)
        p(f"   per seed T_A: {np.round(ta / 1e8, 2)} (1e8);  T_B: {np.round(tb / 1e8, 2)} (1e8); "
          f"T_B gmean {fmt(gm(tb, r['t'][-1]))}")
        out[lab] = r
    p("N dependence (y6a dt 0.2, 4 seeds; tangent map at N = 16 only):")
    for N, name in ((16, "a16_m1n_y6a_0.2"), (64, "a64_m1n_y6a_0.2")):
        r = load(name)
        if r is None:
            p(f"   N = {N}: not run")
            continue
        ta, tb = t_cross(r), t_window(r)
        hi = None
        i = r["t"].size - 1
        Ew = window_E(r, i)
        frac_hi = C.shares(Ew)[:, N // 4:].sum(axis=1).mean() if Ew is not None else np.nan
        p(f"   N = {N}: t_end {r['t'][-1]:.3g}; T_A {fmt(gm(ta, r['t'][-1]))}; T_B {fmt(gm(tb, r['t'][-1]))}; "
          f"cum xi {np.round(r['xi_cum'][-1], 3)}; window xi(end) {np.round(C.xi(C.shares(Ew)), 3) if Ew is not None else 'nan'}; "
          f"energy in modes > N/4 (window) {frac_hi:.3f} (equipartition {1 - (N // 4) / N:.2f}); "
          f"lambda {np.round(r['lam'][-1] * 1e5, 3)} e-5; max relerr {r['relerr'][-1].max():.1e}")
        out[N] = r
    p("Modified-Hamiltonian scale: non-Toda remainder sum alpha^2 r^4/6 relative to H on the harmonic mode-1 orbit:")
    for N in (16, 32, 64):
        p(f"   N = {N}: {nontoda(N, 1e-3):.2e}")
    return out


def d2_figure(out):
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    k = 0
    for lab, r in out.items():
        wx = np.array([C.xi(C.shares(window_E(r, i))) if window_E(r, i) is not None else np.full(r["xi_cum"].shape[1], np.nan)
                       for i in range(r["t"].size)])
        name = lab if isinstance(lab, str) else f"N = {lab}, y6a dt 0.2"
        if isinstance(lab, str):
            name = ("N = 32, " + lab)
        ax.semilogx(r["t"], np.nanmean(wx, axis=1), color=SERIES[k], lw=2, label=name)
        ax.fill_between(r["t"], np.nanmin(wx, axis=1), np.nanmax(wx, axis=1), color=SERIES[k], alpha=0.15, lw=0)
        k += 1
    ax.axhline(0.9, color=INK2, ls="--", lw=1)
    ax.set_xlabel("time t")
    ax.set_ylabel("window xi of shares averaged over [t/2, t]")
    ax.set_title("alpha-FPUT, eps = 1e-3, slowest-wave start (band = seed range)")
    ax.set_xlim(1e4, 1.2e9)
    ax.legend(fontsize=7, loc="upper left")
    save(fig, "k8/sa4_d2_alpha.png")


def main():
    table = d1_section()
    if table:
        growth_section(table)
        d1_figures(table)
    nrows = nscan_section()
    nscan_figure(nrows)
    data = qb_section()
    qb_figure(data, table)
    out = d2_section()
    if out:
        d2_figure(out)
    (ROOT / "experiments" / "k8" / "sa4_summary.txt").write_text("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
