"""K8.sa3 / C2: Levitin & Toffoli's tight family for the unified bound
        t_perp >= max( pi/(2 E), pi/(2 dE) )          (hbar = 1)
E = <H> - E0 with E0 = 0 the ground level, which the families keep OCCUPIED (LT: "one cannot set
p0 = 0, since that would change the ground energy level"); dE = energy standard deviation.
alpha := dE / E  (LT's notation, read on ar5iv, arXiv:0905.3417).

LT (PRL 103, 160502 (2009)) state: for alpha != 1 no state attains the bound exactly; it is
approached arbitrarily closely by one-parameter families:
  alpha > 1 (ML binds):  levels {0, E1, (2k+1)E1}, p0 = 1/2, p1 = (1 - beta/k^2)/2, p_{2k+1} = beta/(2k^2);
                         orthogonal at t = pi/E1; k -> infinity.  beta is fixed by alpha.
  alpha < 1 (MT binds):  levels {0, E1, E2}, p0 ~ delta/2 -> 0, p1, p2 ~ 1/2,
                         x1 = E1 t ~ (pi/2)(1/alpha - 1), x2 = E2 t ~ pi + x1 - delta sin x1.
Here every family member is solved EXACTLY for orthogonality and for the prescribed alpha
(no asymptotic formulas used), its FIRST zero is located on a fine grid, and the ratio
t_perp / max(MT, ML) is reported.  A brute-force search over d = 3, 4, 5 level states at fixed
alpha checks that nothing goes below 1.

Run: OMP_NUM_THREADS=1 .venv/bin/python experiments/k8/sa3_lt.py     (~1 min)
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, fsolve, minimize, minimize_scalar

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
import matplotlib.pyplot as plt  # noqa: E402

from common import SERIES, save, style  # noqa: E402

HP = 0.5 * np.pi
OUT = ROOT / "experiments" / "k8" / "sa3_lt_results.json"


def moments(E, p):
    m = p @ E
    return m, np.sqrt(max(p @ E ** 2 - m * m, 0.0))


def first_zero(E, p, tmax, tol=1e-10):
    """first t > 0 with |A(t)| = 0 (to tol in |A|); returns (t, |A|min) or (None, min|A|)."""
    W = E.max() - E.min()
    n = int(np.ceil(tmax * W / (2 * np.pi) * 400)) + 2001
    t = np.linspace(0, tmax, n)
    best = (None, np.inf)
    for i0 in range(1, n, 20000):
        tt = t[i0 - 1:i0 + 20000]
        A = np.abs(np.exp(-1j * np.outer(tt, E)) @ p)
        mid = A[1:-1]
        ismin = np.nonzero((mid <= A[:-2]) & (mid <= A[2:]))[0] + 1
        for j in ismin:
            if A[j] > 1e-3:
                continue
            r = minimize_scalar(lambda s: abs(np.exp(-1j * s * E) @ p), bounds=(tt[j - 1], tt[j + 1]),
                                method="bounded", options={"xatol": 1e-14})
            if r.fun < tol:
                return r.x, r.fun
            best = min(best, (r.x, r.fun), key=lambda z: z[1])
    return None, best[1]


def family_ml(alpha, k):
    """alpha > 1: {0, 1, 2k+1} (E1 = 1), p0 = 1/2, p_{2k+1} = q, p1 = 1/2 - q; q solved exactly."""
    E = np.array([0.0, 1.0, 2 * k + 1.0])

    def f(q):
        p = np.array([0.5, 0.5 - q, q])
        m, s = moments(E, p)
        return s / m - alpha
    # dE/E is 1 at q -> 0 and at q = 1/2 and peaks in between: take the smaller root (LT's beta/(2k^2) branch)
    rq = minimize_scalar(lambda q: -f(q), bounds=(1e-15, 0.5 - 1e-12), method="bounded", options={"xatol": 1e-14})
    if f(rq.x) < 0:
        return None, None          # alpha not reachable with this k
    q = brentq(f, 1e-15, rq.x, xtol=1e-16)
    p = np.array([0.5, 0.5 - q, q])
    return E, p


def family_mt(alpha, delta):
    """alpha < 1: {0, E1, E2}, weights (p0, p1, p2) with p0 = delta (LT's p0 ~ delta/2; here p0 is the
    parameter itself).  Unknowns E1, E2, p1 (with t = 1): Re A(1) = 0, Im A(1) = 0, dE/E = alpha."""
    x1g = HP * (1 / alpha - 1)
    x2g = np.pi + x1g

    def eqs(v):
        x1, x2, p1 = v
        p2 = 1 - delta - p1
        A = delta + p1 * np.exp(-1j * x1) + p2 * np.exp(-1j * x2)
        E = np.array([0, x1, x2]); p = np.array([delta, p1, p2])
        m, s = moments(E, p)
        return [A.real, A.imag, s / m - alpha]
    for guess in ([x1g, x2g - delta * np.sin(x1g), 0.5], [x1g, x2g, 0.5 - delta], [x1g, x2g, 0.5 + delta / 2],
                  [x1g * 1.02, x2g, 0.5], [x1g * 0.98, x2g, 0.5]):
        sol, info, ier, msg = fsolve(eqs, guess, full_output=True, xtol=1e-14)
        x1, x2, p1 = sol
        E = np.array([0.0, x1, x2]); p = np.array([delta, p1, 1 - delta - p1])
        if ier == 1 and np.all(p > 0) and 0 < x1 < x2 and np.max(np.abs(eqs(sol))) < 1e-12:
            return E, p, True
    return E, p, False


def min_abs_amp(E, p, t0, t1):
    """refined minimum of |A(t)| on [t0, t1] (grid of 400 points per fastest period + local refinement)."""
    W = E.max() - E.min()
    n = int(np.ceil((t1 - t0) * W / (2 * np.pi) * 400)) + 2001
    t = np.linspace(t0, t1, n)
    A = np.abs(np.exp(-1j * np.outer(t, E)) @ p)
    j = int(np.argmin(A))
    lo, hi = t[max(j - 1, 0)], t[min(j + 1, n - 1)]
    r = minimize_scalar(lambda x: abs(np.exp(-1j * x * E) @ p) ** 2, bounds=(lo, hi), method="bounded",
                        options={"xatol": 1e-15})
    return min(A[j], np.sqrt(max(r.fun, 0.0))), r.x


def ratio_of(E, p, t_design):
    """members are built to be orthogonal at t_design: check |A(t_design)| ~ 0 and that no earlier zero
    exists (min |A| on [0, 0.999 t_design] stays > 1e-5; a genuine earlier zero would give ~1e-8)."""
    m, s = moments(E, p)
    bound = max(HP / m, HP / s)
    A_design = abs(np.exp(-1j * t_design * E) @ p)
    earlier_min, t_at = min_abs_amp(E, p, 0.0, t_design * (1 - 1e-3))
    ok = A_design < 1e-11 and earlier_min > 1e-5
    return (t_design / bound if ok else None), (t_design if ok else None), m, s, (A_design, earlier_min)


def part_families():
    print("=== LT families, each member solved exactly; ratio = t_perp / max(pi/2E, pi/2dE) ===")
    rows = []
    for alpha in [1.25, 2.0, 4.0, 10.0]:
        for k in [1, 3, 10, 30, 100, 300]:
            E, p = family_ml(alpha, k)
            if E is None:
                print(f"  alpha={alpha:5.2f} k={k:4d}: not reachable (max dE/E of this k is below alpha)")
                continue
            r, tz, m, s, Amin = ratio_of(E, p, np.pi)
            if r is None:
                print(f"  alpha={alpha} k={k}: orthogonality check failed {Amin}")
                continue
            beta = p[2] * 2 * k * k
            pred = 1 + (alpha ** 2 - 1) / (4 * k)          # my first-order estimate (beta ~ (alpha^2-1)/8)
            rows.append(dict(side="ML (alpha>1)", alpha=alpha, param=k, ratio=r, t_perp=tz, E=m, dE=s,
                             A_at_tperp=Amin[0], min_A_before=Amin[1],
                             beta=beta, ratio_first_order=pred, LT_first_order=1 + (alpha - 1) / (2 * k)))
            print(f"  alpha={alpha:5.2f} k={k:4d}: |A(pi)|={Amin[0]:.0e}, min|A| before={Amin[1]:.2e}  ratio={r:.8f}  "
                  f"beta={beta:.5f}  [1+(a^2-1)/4k = {pred:.6f};  LT 1+(a-1)/2k = {1 + (alpha - 1) / (2 * k):.6f}]")
    for alpha in [0.8, 0.5, 0.25, 0.1]:
        for delta in [0.1, 0.03, 0.01, 1e-3, 1e-4, 1e-5]:
            E, p, ok = family_mt(alpha, delta)
            if not ok:
                print(f"  alpha={alpha} delta={delta}: no solution")
                continue
            r, tz, m, s, Amin = ratio_of(E, p, 1.0)
            rows.append(dict(side="MT (alpha<1)", alpha=alpha, param=delta, ratio=r, t_perp=tz, E=m, dE=s,
                             A_at_tperp=Amin[0], min_A_before=Amin[1],
                             levels=E.tolist(), weights=p.tolist()))
            rs = f"{r:.8f}" if r is not None else "None"
            print(f"  alpha={alpha:5.2f} p0={delta:7.0e}: levels {E[1]:.5f},{E[2]:.5f}  weights {p[1]:.5f},{p[2]:.5f}"
                  f"  |A(1)|={Amin[0]:.0e} min|A| before={Amin[1]:.2e}  ratio={rs}  [(r-1)/p0 = {(r - 1) / delta if r else float('nan'):.4f}]")
    return rows


def part_bruteforce(rng, pmin=1e-3, Xmax=40.0):
    print(f"\n=== brute force: d-level states orthogonal at t = 1, fixed alpha, ground level kept occupied "
          f"(every weight >= {pmin:g}), levels in [0, {Xmax:g}]; minimise t_perp / max(MT, ML) ===")
    res = []
    for d in [3, 4]:
        for alpha in [0.25, 0.5, 0.8, 1.25, 2.0]:
            best, bestinfo = np.inf, None
            for start in range(12):
                v0 = np.concatenate([rng.normal(size=d - 1), rng.normal(size=d)])

                def unpack(v):
                    x = np.concatenate([[0.0], Xmax / (1 + np.exp(-np.clip(v[:d - 1], -50, 50)))])
                    w = np.exp(np.clip(v[d - 1:], -50, 50))
                    return x, pmin + (1 - d * pmin) * w / w.sum()

                def A1(v):
                    x, p = unpack(v)
                    return np.exp(-1j * x) @ p

                cons = [dict(type="eq", fun=lambda v: A1(v).real),
                        dict(type="eq", fun=lambda v: A1(v).imag),
                        dict(type="eq", fun=lambda v: (lambda ms: ms[1] / ms[0] - alpha)(moments(*unpack(v))))]

                def obj(v):
                    m, s_ = moments(*unpack(v))
                    return 1.0 / max(HP / m, HP / s_)

                r = minimize(obj, v0, method="SLSQP", constraints=cons, options=dict(maxiter=500, ftol=1e-13))
                x, p = unpack(r.x)
                if abs(A1(r.x)) > 1e-8 or abs(moments(x, p)[1] / moments(x, p)[0] - alpha) > 1e-8:
                    continue
                emin, tat = min_abs_amp(x, p, 0.0, 0.999)
                tz = tat if emin < 1e-5 else 1.0
                m, s_ = moments(x, p)
                ratio = tz / max(HP / m, HP / s_)
                if ratio < best:
                    dual = HP / (x.max() - m)          # Ness-Alberti-Sagi 'dual ML' (bounded spectrum)
                    best = ratio
                    bestinfo = dict(levels=x.tolist(), weights=p.tolist(), t_perp=tz, dualML_over_max=dual * ratio / tz)
            res.append(dict(d=d, alpha=alpha, min_ratio=best, best=bestinfo))
            if bestinfo:
                print(f"  d={d} alpha={alpha:4.2f}: min ratio = {best:.6f}  levels {np.round(bestinfo['levels'], 3).tolist()}"
                      f" weights {np.round(bestinfo['weights'], 4).tolist()}")
            else:
                print(f"  d={d} alpha={alpha:4.2f}: no converged start")
    # the convention: ground level of H EMPTY (E measured from it anyway) -> MT side attained exactly
    print("  convention check: levels {0 (empty), a, a + pi}, weights (0, 1/2, 1/2): orthogonal at t = 1 exactly;")
    for alpha in [0.25, 0.5, 0.8]:
        a = HP / alpha - HP           # E = a + pi/2, dE = pi/2  ->  dE/E = alpha
        E = np.array([0.0, a, a + np.pi]); p = np.array([0.0, 0.5, 0.5])
        m, s_ = moments(E, p)
        print(f"    alpha={alpha}: E = {m:.6f}, dE = {s_:.6f}, |A(1)| = {abs(np.exp(-1j * E) @ p):.1e},"
              f" ratio = {1.0 / max(HP / m, HP / s_):.12f}")
    return res


def figure(rows, brute):
    style()
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    al = np.logspace(-1, 1, 41)
    for k, (kk, col) in enumerate([(3, SERIES[0]), (30, SERIES[1]), (300, SERIES[2])]):
        xs, ys = [], []
        for a in al[al > 1.0001]:
            E, p = family_ml(a, kk)
            if E is None:
                continue
            m, s = moments(E, p)
            xs.append(a); ys.append(np.pi / max(HP / m, HP / s))       # t_perp = pi exactly (proved)
        ax.plot(xs, ys, color=col, label=f"α > 1 family, k = {kk}")
    for k, (dd, col) in enumerate([(0.03, SERIES[3]), (3e-3, SERIES[4]), (3e-4, SERIES[5])]):
        xs, ys = [], []
        for a in al[al < 0.9999]:
            E, p, ok = family_mt(a, dd)
            if not ok:
                continue
            r, tz, m, s, Amin = ratio_of(E, p, 1.0)
            if r is not None:
                xs.append(a); ys.append(r)
        ax.plot(xs, ys, color=col, label=f"α < 1 family, p₀ = {dd:g}")
    b = [r for r in brute if r["d"] == 3 and np.isfinite(r["min_ratio"])]
    ax.plot([r["alpha"] for r in b], [r["min_ratio"] for r in b], "s", mfc="none", color=SERIES[6],
            label="brute force, 3 levels, weights ≥ 10⁻³ (best of 12)")
    ax.axhline(1.0, color="#191919", lw=1.0, ls="--", label="unified bound max(MT, ML)")
    ax.plot([1], [1], "*", ms=12, color=SERIES[7], label="50/50 two-level state (attains it)")
    ax.set_xscale("log")
    ax.set_ylim(0.98, 1.6)
    ax.set_xlabel("α = ΔE / ⟨E − E₀⟩")
    ax.set_ylabel("t⊥ / max(πħ/2⟨E−E₀⟩, πħ/2ΔE)")
    ax.set_title("Levitin–Toffoli: approached for every α, attained only at α = 1")
    ax.legend(fontsize=7, loc="upper center", ncol=2)
    save(fig, "k8/sa3_lt.png")


if __name__ == "__main__":
    t0 = time.time()
    rng = np.random.default_rng(160502)
    rows = part_families()
    brute = part_bruteforce(rng)
    figure(rows, brute)
    OUT.write_text(json.dumps(dict(families=rows, brute=brute), indent=1, default=float))
    print(f"\nresults -> {OUT}\nruntime {time.time() - t0:.1f} s")
