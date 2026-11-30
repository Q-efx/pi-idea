"""K4.sa2 - H2 part 3(c): Margolus-Levitin-type constant for REAL orthogonality.

Spectrum: non-negative weights p_k at frequencies w_k >= 0 (one-sided power spectrum of a
real signal, DC allowed). Survival amplitude (normalised autocorrelation of the analytic signal)
    C(tau) = sum_k p_k exp(i w_k tau),      real autocorrelation R(tau) = Re C(tau).
Question: what is the smallest possible <w>_+ * tau at a zero of
    (i)  C (complex orthogonality)   -> ML gives pi/2
    (ii) R = Re C only (real orthogonality, the ordinary L^2 inner product of real signals)?
With x = w*tau this is a linear programme over distributions of x >= 0:
    min E[x]  s.t.  E[cos x] = 0  (and E[sin x] = 0 for (i)).
Prediction (session lead): two-point {0, x*}, tan(x*/2) = x*, constant x*/(1-cos x*) ~ 1.38.

Also checked by LP: the MT constants  min sqrt(E[x^2]) s.t. E[cos x] = 0  (real, two-sided rms)
and  min std(x) s.t. E[e^{ix}] = 0  (complex, one-sided sigma).
Then a brute-force random search over K-line spectra (K = 2..6) and Nelder-Mead refinement.

Run from the project root:  .venv/bin/python experiments/k4/sa2_real_ml_constant.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.optimize import brentq, linprog, minimize

from common import INK2, SERIES, save, style

import matplotlib.pyplot as plt

rng = np.random.default_rng(20261130)


def analytic():
    xs = brentq(lambda x: np.tan(x / 2) - x, 2.0, 2.9)
    c = xs / (1 - np.cos(xs))
    p = 1 / (1 - np.cos(xs))
    print(f"  analytic: tan(x*/2) = x*  ->  x* = {xs:.10f} rad = {xs/np.pi:.6f} pi")
    print(f"            constant c_R = x*/(1-cos x*) = 1/sin x* = {c:.10f}   (pi/2 = {np.pi/2:.10f}, ratio {c/(np.pi/2):.6f})")
    print(f"            optimal spectrum: weight {1-p:.6f} at w = 0 (DC), weight {p:.6f} at w = x*/tau")
    # global check: cos x >= 1 - x/c for all x >= 0
    xx = np.linspace(1e-9, 200, 2_000_001)
    gap = np.cos(xx) - (1 - xx / c)
    print(f"            min over x in (0,200] of cos x - (1 - x/c_R) = {gap.min():.2e} at x = {xx[np.argmin(gap)]:.6f}")
    return xs, c


def lp_checks():
    print("  linear programmes on a grid x in [0, 30], dx = 1e-3:")
    x = np.arange(0, 30, 1e-3)
    ones = np.ones_like(x)
    out = {}
    # (ii) real: min E[x] s.t. E[cos x] = 0
    r = linprog(x, A_eq=np.vstack([ones, np.cos(x)]), b_eq=[1, 0], bounds=(0, None), method="highs")
    supp = x[r.x > 1e-9]
    out["ML_real"] = r.fun
    print(f"    ML real   min E[x] | E cos = 0             = {r.fun:.6f}  support {np.round(supp, 4)} weights {np.round(r.x[r.x>1e-9], 4)}")
    # (i) complex: + E[sin x] = 0
    r = linprog(x, A_eq=np.vstack([ones, np.cos(x), np.sin(x)]), b_eq=[1, 0, 0], bounds=(0, None), method="highs")
    supp = x[r.x > 1e-9]
    out["ML_complex"] = r.fun
    print(f"    ML cplx   min E[x] | E e^ix = 0            = {r.fun:.6f}  support {np.round(supp, 4)} weights {np.round(r.x[r.x>1e-9], 4)}"
          f"  (pi/2 = {np.pi/2:.6f})")
    # MT real: min E[x^2] s.t. E cos x = 0 (x >= 0 suffices since x^2, cos are even)
    r = linprog(x**2, A_eq=np.vstack([ones, np.cos(x)]), b_eq=[1, 0], bounds=(0, None), method="highs")
    supp = x[r.x > 1e-9]
    out["MT_real"] = np.sqrt(r.fun)
    print(f"    MT real   min sqrt(E[x^2]) | E cos = 0     = {np.sqrt(r.fun):.6f}  support {np.round(supp, 4)}")
    # MT complex: min Var(x) s.t. E e^{ix} = 0 : scan the mean m, min E[x^2] at fixed mean is an LP
    best = (np.inf, None)
    for m in np.linspace(0.8, 6.0, 105):
        r = linprog(x**2, A_eq=np.vstack([ones, x, np.cos(x), np.sin(x)]), b_eq=[1, m, 0, 0],
                    bounds=(0, None), method="highs")
        if r.status == 0:
            var = r.fun - m**2
            if var < best[0]:
                best = (var, m, x[r.x > 1e-9])
    out["MT_complex"] = np.sqrt(best[0])
    print(f"    MT cplx   min std(x) | E e^ix = 0 (scan m) = {np.sqrt(best[0]):.6f} at mean {best[1]:.3f}, support {np.round(best[2], 4)}")
    return out


def first_zero(w, p, tau_max, ngrid=3000):
    """first zero of R(tau) = sum p cos(w tau) on (0, tau_max]; vectorised over rows."""
    tau = np.linspace(0, tau_max, ngrid + 1)[1:]
    R = np.einsum("nk,nkt->nt", p, np.cos(w[:, :, None] * tau[None, None, :]))
    neg = R <= 0
    has = neg.any(axis=1)
    idx = np.argmax(neg, axis=1)
    return tau, R, has, idx


def refine_zero(w, p, t_lo, t_hi):
    f = lambda t: np.dot(p, np.cos(w * t))
    if f(t_lo) <= 0:
        return t_lo
    return brentq(f, t_lo, t_hi, xtol=1e-13)


def brute_force(c_R):
    print("  brute-force random spectra (frequencies scaled so <w>_+ = 1; bound says tau0 >= c_R):")
    records = []
    nsamp = 2000
    for K in range(2, 7):
        for chunk in range(15):
            w = rng.uniform(0, 4, size=(nsamp, K))
            # with probability 1/2 put the lowest line exactly at DC
            dc = rng.random(nsamp) < 0.5
            w[dc, 0] = 0.0
            p = rng.dirichlet(np.ones(K) * rng.choice([0.3, 1.0, 3.0]), size=nsamp)
            mean = np.sum(p * w, axis=1)
            ok = mean > 1e-6
            w, p, mean = w[ok], p[ok], mean[ok]
            w = w / mean[:, None]
            tau, R, has, idx = first_zero(w, p, tau_max=6.0, ngrid=1500)
            for n in np.where(has)[0]:
                i = idx[n]
                lo = tau[i - 1] if i > 0 else 1e-9
                t0 = refine_zero(w[n], p[n], lo, tau[i])
                wrms = np.sqrt(np.sum(p[n] * w[n]**2))
                records.append((K, t0, wrms * t0, w[n].copy(), p[n].copy()))
    vals = np.array([r[1] for r in records])
    mt = np.array([r[2] for r in records])
    print(f"    {len(records)} spectra with a zero of R:  min <w>tau0 = {vals.min():.6f}   "
          f"fraction below pi/2: {np.mean(vals < np.pi/2):.3f}   below c_R: {np.sum(vals < c_R - 1e-9)}")
    nodc = np.array([np.min(r[3]) > 1e-12 for r in records])
    print(f"    without a DC line: {nodc.sum()} spectra, min <w>tau0 = {vals[nodc].min():.6f}, fraction below pi/2 = {np.mean(vals[nodc] < np.pi/2):.3f}")
    print(f"    min w_rms*tau0 = {mt.min():.6f} (MT real bound pi/2 = {np.pi/2:.6f}; below: {np.sum(mt < np.pi/2 - 1e-9)})")
    # Nelder-Mead refinement from the 10 best samples
    order = np.argsort(vals)[:10]
    best = np.inf
    for j in order:
        K, t0, _, w0, p0 = records[j]

        def obj(z):
            ww = np.abs(z[:K])
            pp = np.exp(z[K:]); pp /= pp.sum()
            m = np.dot(pp, ww)
            if m <= 0:
                return 10.0
            ww = ww / m
            tt = np.linspace(1e-6, 4.0, 4001)
            RR = np.cos(np.outer(tt, ww)) @ pp
            k = np.argmax(RR <= 0)
            if RR[k] > 0:
                return 10.0
            if k == 0:
                return tt[0]
            return refine_zero(ww, pp, tt[k - 1], tt[k])

        z0 = np.concatenate([w0, np.log(p0 + 1e-12)])
        r = minimize(obj, z0, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-10, fatol=1e-12))
        if r.fun < best:
            best = r.fun
            ww = np.abs(r.x[:K]); pp = np.exp(r.x[K:]); pp /= pp.sum(); ww /= np.dot(pp, ww)
            best_spec = (ww, pp)
    order2 = np.argsort(best_spec[0])
    print(f"    Nelder-Mead refined minimum <w>tau0 = {best:.6f}  (c_R = {c_R:.6f});  "
          f"lines (w/<w>) {np.round(best_spec[0][order2], 4)} weights {np.round(best_spec[1][order2], 4)}")
    return vals, mt, best


def complex_three_point(n=400000):
    """random 3-line spectra with C(1) = 0 exactly (closed triangle of phasors)."""
    x = np.sort(rng.uniform(0, 3 * np.pi, size=(n, 3)), axis=1)
    x[rng.random(n) < 0.3, 0] = 0.0
    A = np.stack([np.ones((n, 3)), np.cos(x), np.sin(x)], axis=1)  # (n,3,3)
    b = np.array([1.0, 0.0, 0.0])
    good = np.abs(np.linalg.det(A)) > 1e-9
    p = np.full((n, 3), -1.0)
    p[good] = np.linalg.solve(A[good], np.broadcast_to(b, (good.sum(), 3))[..., None])[..., 0]
    ok = np.all(p >= 0, axis=1)
    x, p = x[ok], p[ok]
    mean = np.sum(p * x, axis=1)
    std = np.sqrt(np.sum(p * x**2, axis=1) - mean**2)
    mean_rel = mean - x[:, 0]
    print(f"  random 3-line spectra with C(tau=1) = 0 exactly: {ok.sum()} valid of {n}")
    print(f"    min sigma*tau = {std.min():.6f} (MT pi/2),  min <w>tau = {mean.min():.6f} (ML, ground at w=0),  "
          f"min (<w>-w_min)tau = {mean_rel.min():.6f} (ML, ground = lowest line)")
    return std, mean


def figure(xs, c_R, vals, std3, mean3):
    style()
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.4))
    ax = axs[0]
    x = np.linspace(0, 3 * np.pi, 800)
    ax.plot(x, np.cos(x), color=SERIES[0], lw=2.0, label="cos x  (one spectral line at x = ωτ)")
    ax.plot(x, 1 - x / c_R, color=SERIES[1], lw=1.6, label=f"chord from the DC point (0,1), slope −1/{c_R:.4f}")
    ax.plot(x, 1 - 2 * x / np.pi, color=SERIES[2], lw=1.2, ls="--", label="slope −2/π: cos x dips below it, so no π/2 bound for R")
    ax.plot([0, xs], [1, np.cos(xs)], "o", color=SERIES[1], ms=5)
    ax.plot([c_R], [0], "s", color=SERIES[1], ms=6)
    ax.annotate(f"⟨ωτ⟩ = {c_R:.4f}\n(R = 0 reached)", (c_R, 0), xytext=(c_R + 0.9, 0.45), fontsize=8, color=INK2,
                arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
    ax.annotate(f"tangent at x* = {xs:.4f}\ntan(x*/2) = x*", (xs, np.cos(xs)), xytext=(xs + 1.2, -0.9), fontsize=8,
                color=INK2, arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_ylim(-1.2, 1.15)
    ax.set_xlabel("x = ω τ  (rad)")
    ax.set_ylabel("contribution to R(τ) = Σ p cos(ωτ)")
    ax.set_title("Real orthogonality: the cheapest spectrum is DC + one line")
    ax.legend(loc="upper right", fontsize=7.5)

    ax = axs[1]
    bins = np.linspace(1.2, 4.0, 113)
    ax.set_yscale("log")
    ax.hist(vals, bins=bins, color=SERIES[0], alpha=0.8, label="R(τ₀) = 0: random spectra, ⟨ω⟩₊τ₀")
    ax.hist(mean3[mean3 < 4], bins=bins, color=SERIES[1], alpha=0.6, label="C(τ₀) = 0 (complex): random 3-line, ⟨ω⟩₊τ₀")
    ax.axvline(c_R, color=SERIES[0], lw=1.2, ls="--")
    ax.axvline(np.pi / 2, color=SERIES[1], lw=1.2, ls="--")
    ax.text(c_R - 0.02, ax.get_ylim()[1] * 0.5, f"{c_R:.3f}", color=SERIES[0], ha="right", fontsize=8)
    ax.text(np.pi / 2 + 0.03, ax.get_ylim()[1] * 0.5, "π/2", color=SERIES[1], fontsize=8)
    ax.set_xlabel("⟨ω⟩₊ · τ₀  (dimensionless)")
    ax.set_ylabel("number of random spectra (log scale)")
    ax.set_title("Nothing beats the bounds: real 1.380, complex π/2")
    ax.legend(loc="upper right", fontsize=7.5)
    fig.tight_layout()
    save(fig, "k4/sa2_real_ml_constant.png")


def main():
    print("=" * 78)
    print("ML-type constant for real orthogonality (Re C = 0)")
    print("=" * 78)
    xs, c_R = analytic()
    lp = lp_checks()
    vals, mt, best = brute_force(c_R)
    std3, mean3 = complex_three_point()
    figure(xs, c_R, vals, std3, mean3)


if __name__ == "__main__":
    main()
