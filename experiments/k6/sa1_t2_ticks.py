"""K6.sa1 / T2: how many ticks can energy buy?

Run from the project root:
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k6/sa1_t2_ticks.py

hbar = 1 (so h = 2 pi).  Exactly periodic states: integer levels n_k >= 0, the lowest OCCUPIED level is
n = 0 (E0 = 0), g = gcd of the occupied levels, return period T = 2 pi / g (h/g in SI).

Two meanings of a tick
- return tick: the state comes back exactly (up to a global phase), period T, whatever happens between;
- complete tick: within one period the state also becomes orthogonal (0% -> 100% -> 0%).

Claims tested (ratios r = (return ticks per second) / (2 <E-E0>/h) = g / (2 <E-E0>) in these units)
 (C1) complete ticks: r <= 1 (ML twice: there and back), equality only for 50/50 two-level states;
      MT version r_MT = g / (2 dE) <= 1.
 (C2) return ticks: NOT bounded by <E-E0>: r can be arbitrarily large (99/1 two-level: r = 50).
 (C3) proven envelope (this work, elementary): r <= 1 / (1 - sqrt(F_min)), F_min = min fidelity in a period.
      Proof: |A| >= p0 - (1 - p0) and <E-E0> >= g (1 - p0).  Equality only for two occupied levels.
      Looser alternative: ML-gen twice, r <= pi / (2 alpha(F_min)) (alpha from K4 sa1_qsl).
 (C4) range bound: return ticks/s <= (E_max - E0)/h, equality iff two occupied levels (trivial).
 (C5) MT side, conjecture: r_MT <= 1/sqrt(1 - F_min) (the two-level curve); proven only the looser
      MT-gen twice: r_MT <= pi / (2 arccos sqrt(F_min)).
Ensembles: random (Dirichlet) weights on random integer levels, d = 2..8; dominant-ground weights;
complete-tick states from polynomials with a unit-circle root; LP-tuned complete-tick states on random
level sets (random interior points of the polytope {p >= 0, sum p = 1, A(theta*) = 0}).
Output: experiments/k6/sa1_t2_summary.txt, figures/k6/sa1_t2_ticks.png
"""
import sys
import time
from functools import reduce
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "experiments" / "k4"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import linprog, minimize_scalar  # noqa: E402

from common import INK2, SERIES, h, save, style  # noqa: E402
from sa1_qsl import alpha_ml  # noqa: E402  (K4, Hoernedal-Soennerborn alpha(F), imported unchanged)

(ROOT / "figures" / "k6").mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261130)
ZERO = 1e-7          # |A| below this after refinement counts as an exact zero (orthogonality)


# ----------------------------------------------------------------------------- one state
def analyse(n, p):
    """n: integer levels (n.min() == 0 occupied), p: weights. Returns a dict of tick quantities."""
    keep = p > 0
    n, p = np.asarray(n)[keep].astype(int), np.asarray(p)[keep] / p[keep].sum()
    assert n.min() == 0
    g = reduce(gcd, [int(x) for x in n if x > 0], 0)
    T = 2 * np.pi / g
    Em = float(np.dot(p, n))
    dE = float(np.sqrt(max(np.dot(p, (n - Em) ** 2), 0.0)))
    nmax = int(n.max())
    M = 48 * (nmax // g) + 64
    th = np.linspace(0.0, T, M + 1)
    A = np.exp(-1j * np.outer(th, n)) @ p
    absA = np.abs(A)

    # local minima on the grid (interior), refined in LOCAL coordinates u = theta - theta_k:
    # scipy's bounded Brent stops at |dx| ~ sqrt(eps)*|x|, so refining in theta itself would locate a zero
    # near theta ~ 5 only to |A| ~ 1e-7 (bug found in the first run; see scratchpad).
    loc = np.where((absA[1:-1] <= absA[:-2]) & (absA[1:-1] <= absA[2:]))[0] + 1
    step = th[1] - th[0]
    mins = []
    for k in loc:
        c0 = th[k]

        def f(uu, c0=c0):
            return abs(np.dot(p, np.exp(-1j * n * (c0 + uu))))

        r = minimize_scalar(f, bounds=(-step, step), method="bounded", options={"xatol": 1e-16})
        mins.append((c0 + r.x, min(r.fun, absA[k])))
    if mins:
        amin = min(m[1] for m in mins)
    else:
        amin = absA[1:-1].min()
    zeros = [t for t, a in mins if a < ZERO]
    # exact identity for real weights and levels that are multiples of g: |A(T - theta)| = |A(theta)|.
    # Checked on the grid; used to recover the partner of a zero pair that straddles T/2 inside one grid
    # cell (happens for 4 LP-tuned states with theta* very close to T/2).
    mirror_err = float(np.max(np.abs(absA - absA[::-1])))
    found = sorted(zeros)
    allz = sorted(set(np.round(found + [T - t for t in found], 12)))
    out = dict(d=len(n), g=g, T=T, Em=Em, dE=dE, nmax=nmax, amin=float(amin), Fmin=float(amin) ** 2,
               complete=len(zeros) > 0, n=n, p=p, mirror_err=mirror_err)
    if zeros:
        out["t_first"] = min(allz)
        out["t_last"] = max(allz)
        out["t_first_direct"] = min(found)
        out["mirror_added"] = abs(min(allz) - min(found)) > 1e-9
    out["r"] = g / (2 * Em)
    out["r_MT"] = g / (2 * dE) if dE > 0 else np.inf
    return out


# ----------------------------------------------------------------------------- ensembles
def random_levels(d, L):
    others = rng.choice(np.arange(1, L + 1), size=d - 1, replace=False)
    return np.concatenate([[0], np.sort(others)])


def ens_random(N_per_d=1200):
    out = []
    for d in range(2, 9):
        for _ in range(N_per_d):
            n = random_levels(d, 4 * d)
            p = rng.dirichlet(np.ones(d))
            out.append(analyse(n, p))
    return out


def ens_dominant(N_per_d=400):
    out = []
    for d in range(2, 9):
        for _ in range(N_per_d):
            n = random_levels(d, 4 * d)
            p0 = rng.uniform(0.5, 0.999)
            rest = rng.dirichlet(np.ones(d - 1)) * (1 - p0)
            out.append(analyse(n, np.concatenate([[p0], rest])))
    return out


def poly_mul(a, b):
    return np.convolve(a, b)


def ens_poly(N=3000):
    """Coefficients of (1 + 2a z^m + z^2m) Q(z) or (1 + z^m) Q(z): every such polynomial has a root on |z|=1."""
    out = []
    tries = 0
    while len(out) < N and tries < 20 * N:
        tries += 1
        m = int(rng.integers(1, 4))
        if rng.random() < 0.5:
            fac = np.zeros(2 * m + 1)
            fac[0] = fac[-1] = 1.0
            fac[m] = 2 * rng.uniform(0, 1)
            s = int(rng.integers(1, 4))
        else:
            fac = np.zeros(m + 1)
            fac[0] = fac[-1] = 1.0
            s = int(rng.integers(1, 5))
        deg = int(rng.integers(0, 10))
        supp = np.unique(np.concatenate([[0], rng.integers(0, deg + 1, size=s - 1)]))
        Q = np.zeros(deg + 1)
        Q[supp] = rng.uniform(0.05, 1.0, size=len(supp))
        P = poly_mul(fac, Q)
        P[P < 1e-15] = 0.0
        nz = np.nonzero(P)[0]
        if not (2 <= len(nz) <= 8):
            continue
        n = nz - nz[0]
        out.append(analyse(n, P[nz]))
    return out


def ens_two_level_5050():
    return [analyse(np.array([0, m]), np.array([0.5, 0.5])) for m in (1, 2, 3, 7)]


def ens_lp(N=1500):
    """Random interior points of {p >= 0, sum p = 1, sum p e^{-i n theta*} = 0} on random integer levels."""
    out = []
    tries = 0
    while len(out) < N and tries < 10 * N:
        tries += 1
        d = int(rng.integers(3, 9))
        n = random_levels(d, 4 * d)
        g = reduce(gcd, [int(x) for x in n if x > 0], 0)
        th = rng.uniform(0.05, 0.95) * 2 * np.pi / g
        Aeq = np.vstack([np.ones(d), np.cos(n * th), np.sin(n * th)])
        beq = np.array([1.0, 0.0, 0.0])
        verts = []
        for _ in range(6):
            res = linprog(rng.normal(size=d), A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * d, method="highs")
            if res.status == 0:
                verts.append(res.x)
        if not verts:
            continue
        w = rng.dirichlet(np.ones(len(verts)))
        p = np.clip(np.sum([wi * v for wi, v in zip(w, verts)], axis=0), 0, None)
        if p[0] <= 1e-9 or np.count_nonzero(p > 1e-9) < 3:
            continue                      # need n = 0 occupied (E0 = lowest occupied level)
        p[p <= 1e-9] = 0.0
        # polish onto the constraints (HiGHS feasibility tolerance is ~1e-7): least-norm correction on the support
        sup = p > 0
        As = Aeq[:, sup]
        p[sup] -= As.T @ np.linalg.solve(As @ As.T, As @ p[sup] - beq)
        if p.min() < 0 or abs(np.dot(p, np.exp(-1j * n * th))) > 1e-13:
            continue
        out.append(analyse(n, p))
    return out


# ----------------------------------------------------------------------------- checks
def summarise(name, S, lines):
    S = [s for s in S]
    comp = [s for s in S if s["complete"]]
    r = np.array([s["r"] for s in S])
    rmt = np.array([s["r_MT"] for s in S])
    amin = np.array([s["amin"] for s in S])
    env = 1.0 / (1.0 - np.minimum(amin, 1 - 1e-15))
    viol_env = int(np.sum(r > env * (1 + 1e-9)))
    two_level_conj = 1.0 / np.sqrt(np.maximum(1.0 - amin ** 2, 1e-300))
    viol_mtconj = int(np.sum(rmt > two_level_conj * (1 + 1e-9)))
    mt_twice = np.pi / (2 * np.arccos(np.clip(amin, 0, 1)))
    viol_mt2 = int(np.sum(rmt > mt_twice * (1 + 1e-9)))
    range_ok = all(s["g"] <= s["nmax"] for s in S)
    range_eq = all((s["g"] == s["nmax"]) == (s["d"] == 2) for s in S)
    naive = int(np.sum(r > 1 + 1e-12))
    L = [f"[{name}] states: {len(S)}  (d = {min(s['d'] for s in S)}..{max(s['d'] for s in S)}); "
         f"complete ticks (orthogonal within a period): {len(comp)}",
         f"   return ticks beating 2<E-E0>/h (r > 1): {naive} ({100 * naive / len(S):.1f}%); max r = {r.max():.3g}; "
         f"closest approach of non-complete states min sqrt(Fmin) = "
         f"{min([x['amin'] for x in S if not x['complete']], default=float('nan')):.2e}",
         f"   envelope r <= 1/(1-sqrt Fmin): violations {viol_env}; min slack env/r = {np.min(env / r):.6f}",
         f"   range bound g <= n_max: {range_ok}; equality iff two occupied levels: {range_eq}",
         f"   MT: two-level curve r_MT <= 1/sqrt(1-Fmin) violations {viol_mtconj} "
         f"(min slack {np.min(two_level_conj / rmt):.6f}); MT-twice violations {viol_mt2}"]
    if comp:
        rc = np.array([s["r"] for s in comp])
        rcm = np.array([s["r_MT"] for s in comp])
        mlf = np.array([s["t_first"] * s["Em"] / (np.pi / 2) for s in comp])
        mlb = np.array([(s["T"] - s["t_last"]) * s["Em"] / (np.pi / 2) for s in comp])
        sym = max(s["mirror_err"] for s in comp)
        n_mirror = sum(s["mirror_added"] for s in comp)
        sat = [s for s in comp if s["r"] > 1 - 1e-9]
        sat_ok = all(s["d"] == 2 and abs(s["p"][0] - 0.5) < 1e-9 for s in sat)
        # NEW: orthogonal moment not at half the period (phi = g t_first != pi)  =>  r <= 1/2
        off = [s for s in comp if abs(s["t_first"] - s["T"] / 2) > 1e-6 * s["T"]]
        mid = [s for s in comp if abs(s["t_first"] - s["T"] / 2) <= 1e-6 * s["T"]]
        if off:
            ro = np.array([s["r"] for s in off])
            eq = [s for s in off if s["r"] > 0.5 - 1e-9]
            eq_ok = all(set((s["n"] // s["g"]).tolist()) == {0, 1, 2} and abs(s["p"][0] - s["p"][2]) < 1e-9
                        for s in eq)
            L_off = (f"   first zero NOT at T/2: {len(off)} states, max r = {ro.max():.12f} (predicted <= 1/2), "
                     f"violations {int(np.sum(ro > 0.5 + 1e-9))}; at r = 1/2: {len(eq)} states, all "
                     f"support {{0,g,2g}} with p0 = p2: {eq_ok}")
        else:
            L_off = "   first zero NOT at T/2: none"
        rmid = max([s["r"] for s in mid], default=float("nan"))
        L_mid = f"   first zero exactly at T/2: {len(mid)} states, max r = {rmid:.12f}"
        nonc = [s for s in S if not s["complete"]]
        if nonc:
            L_mid += f"; closest approach of the non-complete states: min sqrt(Fmin) = {min(x['amin'] for x in nonc):.2e}"
        zmax = max(s["amin"] for s in comp)
        L += [f"   complete ticks: max r = {rc.max():.12f} (bound 1), max r_MT = {rcm.max():.12f} (bound 1); "
              f"violations r>1: {int(np.sum(rc > 1 + 1e-9))}, r_MT>1: {int(np.sum(rcm > 1 + 1e-9))}",
              f"   ML first leg t_first<E>/(pi/2) min = {mlf.min():.9f}; return leg (T - t_last) min = "
              f"{mlb.min():.9f}; max | |A(t)| - |A(T-t)| | on the grid = {sym:.1e}; first zero recovered "
              f"from its mirror partner in {n_mirror} states",
              f"   states with r > 1 - 1e-9: {len(sat)}; all of them 50/50 two-level: {sat_ok}",
              f"   median r of complete ticks = {np.median(rc):.3f}; max |A| at the detected zeros = {zmax:.1e}",
              L_off, L_mid]
    for x in L:
        print(x)
    lines.extend(L)
    return comp


def main():
    t0 = time.time()
    style()
    lines = []
    ens = {}
    for name, fn in (("random", ens_random), ("dominant-ground", ens_dominant), ("polynomial (complete)", ens_poly),
                     ("LP-tuned (complete)", ens_lp), ("50/50 two-level", ens_two_level_5050)):
        t1 = time.time()
        ens[name] = fn()
        print(f"  ({name}: {time.time() - t1:.1f} s)")
        summarise(name, ens[name], lines)

    # the 99/1 example and the per-d violation fractions of the random ensemble
    ex = analyse(np.array([0, 1]), np.array([0.99, 0.01]))
    s = (f"99/1 two-level: Fmin = {ex['Fmin']:.4f}, r = {ex['r']:.3f} (return ticks per second = "
         f"{ex['r']:.0f} x 2<E-E0>/h), envelope 1/(1-sqrt Fmin) = {1 / (1 - ex['amin']):.3f}")
    print(s)
    lines.append(s)
    R = ens["random"]
    s = "random ensemble, fraction with r > 1 by d: " + ", ".join(
        f"d={d}: {np.mean([x['r'] > 1 for x in R if x['d'] == d]):.3f}" for d in range(2, 9))
    print(s)
    lines.append(s)
    comp_all = [x for k in ("random", "dominant-ground") for x in ens[k] if x["complete"]]
    s = f"random + dominant ensembles: accidental exact orthogonality in {len(comp_all)} states"
    print(s)
    lines.append(s)

    # SI interpretation
    E1 = 1.0
    s = [f"1 J above E0: complete ticks/s <= 2E/h = {2 * E1 / h:.4e}; single 100% changes/s <= 4E/h = "
         f"{4 * E1 / h:.4e} (= Lloyd's 2E/(pi hbar)); cycling rate 2E/h = E/(pi hbar)",
         f"complete 60 s tick: needs <E-E0> >= h/(2*60 s) = {h / 120:.4e} J and dE >= {h / 120:.4e} J; "
         f"saturated by a 50/50 pair split by h/60 s = {h / 60:.4e} J",
         f"return tick of 60 s with 1% excited weight: <E-E0> = 0.01 h/60 s = {0.01 * h / 60:.3e} J "
         f"(below the complete-tick minimum by 50x)"]
    for x in s:
        print(x)
    lines.extend(s)
    (ROOT / "experiments" / "k6" / "sa1_t2_summary.txt").write_text("\n".join(lines) + "\n")

    # ------------------------------------------------------------------ figure
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
    cols = {"random": SERIES[0], "dominant-ground": SERIES[3], "polynomial (complete)": SERIES[2],
            "LP-tuned (complete)": SERIES[6], "50/50 two-level": SERIES[7]}
    xs = np.linspace(0, 0.995, 400)
    alpha_curve = np.array([alpha_ml(x ** 2) for x in xs])
    for ax, key, title in ((axes[0], "r", "ML side: per unit of mean energy above E₀"),
                           (axes[1], "r_MT", "MT side: per unit of energy spread ΔE")):
        for name, S in ens.items():
            x = np.array([q["amin"] for q in S])
            y = np.array([q[key] for q in S])
            big = name == "50/50 two-level"
            ax.scatter(x, y, s=28 if big else 4, alpha=1.0 if big else 0.35, color=cols[name],
                       marker="*" if big else "o", label=name, zorder=4 if big else 2, linewidths=0)
        if key == "r":
            ax.plot(xs, 1 / (1 - xs), color="#191919", lw=1.4, label="proven envelope 1/(1−√F_min)")
            ax.plot(xs, np.pi / (2 * alpha_curve), color=INK2, lw=1.2, ls="--",
                    label="looser: generalised ML applied twice")
            ax.set_ylabel("return ticks per second ÷ (2⟨E−E₀⟩/h)")
        else:
            ax.plot(xs, 1 / np.sqrt(1 - xs ** 2), color="#191919", lw=1.4, label="two-level curve 1/√(1−F_min)")
            ax.plot(xs, np.pi / (2 * np.arccos(xs)), color=INK2, lw=1.2, ls="--",
                    label="proven: generalised MT applied twice")
            ax.set_ylabel("return ticks per second ÷ (2ΔE/h)")
        ax.axhline(1.0, color=SERIES[1], lw=1.0, ls=":")
        ax.set_yscale("log")
        ax.set_ylim(4e-3, 400)
        ax.set_xlim(-0.02, 1.0)
        ax.set_xlabel("closest approach √F_min in one period  (0 = complete tick)")
        ax.set_title(title)
        ax.annotate("complete ticks sit at x = 0:\nall ≤ 1 (= 1 only for 50/50 two-level)", (0.005, 0.2),
                    xytext=(0.30, 0.012), textcoords="data", fontsize=7.5, color=SERIES[1],
                    arrowprops=dict(arrowstyle="->", color=SERIES[1], lw=0.8))
    axes[0].legend(loc="upper left", fontsize=7, markerscale=2.5)
    axes[1].legend(loc="upper left", fontsize=7, markerscale=2.5)
    fig.suptitle("How many ticks does energy buy?  Complete ticks are capped; mere returns are not",
                 fontsize=11, fontweight="bold")
    save(fig, "k6/sa1_t2_ticks.png")
    print(f"done in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
