"""K4.sa2 - H3: the percent <-> angle <-> energy x time dictionary.

"x % change"  :=  1 - F,   F = |<psi0|psi_t>|^2  (fidelity / survival probability)
Bloch angle   theta = 2 arccos sqrt(1-x)      ( x = sin^2(theta/2) )
Fubini-Study  theta/2 = arccos sqrt(1-x)
MT for fidelity F (Mandelstam-Tamm 1945 / Bhattacharyya 1983 / Anandan-Aharonov 1990):
     Delta E * t >= hbar * arccos sqrt(F) = hbar * theta/2
ML for fidelity F (Giovannetti-Lloyd-Maccone 2003 numerically; Hoernedal-Soennerborn 2023 analytically):
     <E - E0> * t >= hbar * alpha(F),
     alpha(F) = min over two-level states (1-p at E0, p at E1), phi = (E1-E0) t / hbar,
                of p*phi subject to 4 p (1-p) sin^2(phi/2) = 1 - F.
     HS 2023 Eq. (5) form: alpha(d) = min_{z^2 <= d} (1+z)/2 * arccos((2d - 1 - z^2)/(1 - z^2)).

Checks: (i) both forms of alpha agree, (ii) random + optimised d-level states (d <= 8) never beat
MT or alpha, (iii) the optimal 2-level states reach x % change exactly at the predicted time
(evolved with qutip), (iv) small-x slope alpha ~ (c_R/2) x with c_R = 1.380 (real-signal constant).

Writes experiments/k4/sa2_dictionary.csv and figures/k4/sa2_dictionary.png.
Run from the project root:  .venv/bin/python experiments/k4/sa2_dictionary.py
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar

from common import INK2, SERIES, e as q_e, h, hbar, save, style

import matplotlib.pyplot as plt

rng = np.random.default_rng(7)
C_R = 1.3800501397
OUT_CSV = Path(__file__).resolve().parent / "sa2_dictionary.csv"


# ------------------------------------------------------------------ bounds
def fs_angle(x):
    return np.arccos(np.sqrt(1 - x))


def alpha_phi(x):
    """min p*phi over two-level states reaching 1-F = x.  Returns (alpha, p*, phi*)."""
    if x <= 0:
        return 0.0, 0.0, np.nan
    lo = 2 * np.arcsin(np.sqrt(x))  # need sin^2(phi/2) >= x

    def val(phi):
        s2 = np.sin(phi / 2)**2
        p = (1 - np.sqrt(max(1 - x / s2, 0.0))) / 2
        return p * phi

    grid = np.linspace(lo, np.pi, 20001)
    v = np.array([val(g) for g in grid])
    k = int(np.argmin(v))
    a, b = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    if b > a:
        r = minimize_scalar(val, bounds=(a, b), method="bounded", options=dict(xatol=1e-13))
        phi = r.x if r.fun < v[k] else grid[k]
    else:
        phi = grid[k]
    s2 = np.sin(phi / 2)**2
    p = (1 - np.sqrt(max(1 - x / s2, 0.0))) / 2
    return p * phi, p, phi


def alpha_HS(d):
    """Hoernedal & Soennerborn 2023, Eq. (5): min over z^2 <= d."""
    if d >= 1:
        return 0.0
    zs = np.linspace(-np.sqrt(d), np.sqrt(d), 200001)
    arg = np.clip((2 * d - 1 - zs**2) / (1 - zs**2), -1, 1)
    v = (1 + zs) / 2 * np.arccos(arg)
    k = int(np.argmin(v))
    f = lambda z: (1 + z) / 2 * np.arccos(np.clip((2 * d - 1 - z**2) / (1 - z**2), -1, 1))
    r = minimize_scalar(f, bounds=(zs[max(k - 1, 0)], zs[min(k + 1, len(zs) - 1)]), method="bounded",
                        options=dict(xatol=1e-14))
    return min(r.fun, v[k])


# ------------------------------------------------------------------ d-level search
def first_time(E, p, target_F, tmax, dt):
    """first t with |sum p e^{-iEt}|^2 <= target_F (hbar = 1); np.nan if not reached."""
    t = np.arange(0, tmax + dt, dt)
    A = np.exp(-1j * np.outer(t, E)) @ p
    F = np.abs(A)**2
    idx = np.where(F <= target_F)[0]
    if len(idx) == 0:
        return np.nan
    k = idx[0]
    if k == 0:
        return 0.0
    g = lambda tt: abs(np.dot(p, np.exp(-1j * E * tt)))**2 - target_F
    return brentq(g, t[k - 1], t[k], xtol=1e-14)


def random_search(targets, ds=(2, 3, 4, 6, 8), n_per=4000):
    """random states: E0 = 0 occupied, other energies U(0,1), Dirichlet weights."""
    res = {x: dict(ml=np.inf, mt=np.inf, n=0) for x in targets}
    t = np.arange(0, 80, 0.01)
    for d in ds:
        for chunk in range(n_per // 500):
            n = 500
            E = np.column_stack([np.zeros(n), rng.uniform(0, 1, size=(n, d - 1))])
            conc = rng.choice([0.2, 0.5, 1.0, 3.0])
            p = rng.dirichlet(np.ones(d) * conc, size=n)
            Em = np.sum(p * E, axis=1)
            dE = np.sqrt(np.sum(p * E**2, axis=1) - Em**2)
            A = np.zeros((n, len(t)), dtype=complex)
            for j in range(d):
                A += p[:, j, None] * np.exp(-1j * E[:, j, None] * t[None, :])
            F = np.abs(A)**2
            for x in targets:
                hit = F <= 1 - x
                has = hit.any(axis=1)
                kk = np.argmax(hit, axis=1)
                for i in np.where(has)[0]:
                    k = kk[i]
                    t_lo = t[k - 1] if k > 0 else 0.0
                    # conservative: true crossing is in (t_lo, t_k]; refine only if near the bound
                    a = alpha_cache[x]
                    if Em[i] * t_lo < 1.05 * a or dE[i] * t_lo < 1.05 * fs_angle(x):
                        g = lambda tt: abs(np.dot(p[i], np.exp(-1j * E[i] * tt)))**2 - (1 - x)
                        ts = brentq(g, t_lo, t[k], xtol=1e-13) if k > 0 else 0.0
                    else:
                        ts = t_lo
                    res[x]["ml"] = min(res[x]["ml"], Em[i] * ts / a)
                    res[x]["mt"] = min(res[x]["mt"], dE[i] * ts / fs_angle(x))
                    res[x]["n"] += 1
    return res


def optimise(x, d, which, starts=6):
    """Nelder-Mead over d-level states minimising <E-E0> t (ML) or Delta E t (MT) to reach x."""
    best = np.inf
    bound = alpha_cache[x] if which == "ml" else fs_angle(x)

    def obj(z):
        E = np.concatenate([[0.0], np.abs(z[:d - 1])])
        w = np.exp(z[d - 1:] - np.max(z[d - 1:])); p = w / w.sum()
        Em = np.dot(p, E)
        s = Em if which == "ml" else np.sqrt(max(np.dot(p, E**2) - Em**2, 0))
        if s < 1e-9:
            return 10.0
        E = E / s  # normalise the resource to 1: objective = t*
        tmax = 4 * bound
        dt = min(2e-3, 0.05 / max(E.max(), 1e-9))
        ts = first_time(E, p, 1 - x, tmax, dt)
        return 10.0 if np.isnan(ts) else ts / bound

    a_, p_, phi_ = alpha_phi(x)
    p_opt = p_ if which == "ml" else 0.5
    z_near = np.concatenate([[1.0], rng.uniform(0.1, 1, d - 2),
                             np.log([1 - p_opt, p_opt] + [1e-3] * (d - 2))])
    inits = [z_near + rng.normal(0, 0.05, 2 * d - 1) for _ in range(2)]
    inits += [np.concatenate([rng.uniform(0.1, 1, d - 1), rng.normal(0, 1, d)]) for _ in range(starts)]
    for z0 in inits:
        r = minimize(obj, z0, method="Nelder-Mead", options=dict(maxiter=1200, xatol=1e-9, fatol=1e-11))
        best = min(best, r.fun)
    return best


# ------------------------------------------------------------------ main
XS = [0.01, 0.02, 0.10, 0.25, 0.50, 0.75, 0.90, 0.98, 0.99, 1.00]
alpha_cache = {}


def main():
    style()
    print("=" * 100)
    print("H3: percent <-> angle <-> energy x time")
    print("=" * 100)
    eV = q_e
    rows = []
    print("  alpha two ways (my phi-minimisation vs Hoernedal-Soennerborn Eq. 5):")
    for x in XS:
        a, p, phi = alpha_phi(x)
        aHS = alpha_HS(1 - x)
        alpha_cache[x] = a
        print(f"    x = {x*100:5.1f}%: alpha_phi = {a:.10f} (p* = {p:.6f}, phi* = {phi:.6f} = {phi/np.pi:.5f} pi)   "
              f"alpha_HS = {aHS:.10f}   diff {a-aHS:+.1e}")
        th = 2 * fs_angle(x)
        rows.append(dict(
            change_pct=x * 100, fidelity=1 - x,
            bloch_angle_rad=th, bloch_angle_deg=np.degrees(th), bloch_angle_over_pi=th / np.pi,
            fs_angle_rad=th / 2,
            MT_min_dEt_hbar=th / 2, MT_min_dEt_h=th / 2 / (2 * np.pi),
            ML_min_Et_hbar=a, ML_min_Et_h=a / (2 * np.pi), GLM_alpha_2_over_pi=2 * a / np.pi,
            ML_opt_p=p, ML_opt_phi_over_pi=phi / np.pi if np.isfinite(phi) else np.nan,
            MT_time_at_1eV_s=hbar * th / 2 / eV, ML_time_at_1eV_s=hbar * a / eV,
            MT_time_at_1J_s=hbar * th / 2, ML_time_at_1J_s=hbar * a))

    # small-x slope
    for x in [1e-4, 1e-3, 1e-2]:
        a, _, phi = alpha_phi(x)
        print(f"  small x = {x:.0e}: alpha/x = {a/x:.6f}  (C_R/2 = {C_R/2:.6f}),  phi* = {phi:.5f} (x* = 2.33112);"
              f"  MT: arccos sqrt(1-x)/sqrt(x) = {fs_angle(x)/np.sqrt(x):.6f}")

    # dictionary table
    print("\n  Markdown dictionary table:\n")
    print("| change x | Bloch angle θ | θ (deg) | θ/π | FS angle θ/2 | min ΔE·t (ħ) | min ΔE·t (h) | min ⟨E−E₀⟩·t (ħ) | min ⟨E−E₀⟩·t (h) | MT time @ ΔE = 1 eV | ML time @ ⟨E−E₀⟩ = 1 eV | MT time @ 1 J | ML time @ 1 J |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['change_pct']:g} % | {r['bloch_angle_rad']:.4f} | {r['bloch_angle_deg']:.2f}° | {r['bloch_angle_over_pi']:.4f} | "
              f"{r['fs_angle_rad']:.4f} | {r['MT_min_dEt_hbar']:.4f} | {r['MT_min_dEt_h']:.4f} | {r['ML_min_Et_hbar']:.4f} | "
              f"{r['ML_min_Et_h']:.4f} | {r['MT_time_at_1eV_s']:.3e} s | {r['ML_time_at_1eV_s']:.3e} s | "
              f"{r['MT_time_at_1J_s']:.3e} s | {r['ML_time_at_1J_s']:.3e} s |")
    with open(OUT_CSV, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.10g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"\n  csv -> {OUT_CSV}")

    # (iii) evolve the optimal two-level states with qutip (scaled units: energies in eV, time in hbar/eV)
    import qutip as qt
    print("\n  qutip check: optimal 2-level states, resource = 1 eV; first time F = 1 - x vs prediction")
    worst = 0.0
    for x in XS:
        for which in ("MT", "ML"):
            if which == "MT":
                p, E1, pred = 0.5, 2.0, fs_angle(x)          # Delta E = E1/2 = 1 eV
            else:
                a, p, phi = alpha_phi(x)
                E1 = 1.0 / p                                # <E - E0> = p E1 = 1 eV
                pred = a
            H = qt.Qobj(np.diag([0.0, E1]))
            psi0 = qt.Qobj(np.array([[np.sqrt(1 - p)], [np.sqrt(p)]]))
            tl = np.linspace(0, 1.3 * pred + 1e-3, 4001)
            out = qt.sesolve(H, psi0, tl, e_ops=[], options=dict(atol=1e-12, rtol=1e-10))
            F = np.array([abs(psi0.overlap(s))**2 for s in out.states])
            g = lambda tt: abs((1 - p) + p * np.exp(-1j * E1 * tt))**2 - (1 - x)
            if x < 1:
                k = np.where(F <= 1 - x)[0][0]
                # refine with the exact 2-level formula inside the bracket
                ts = brentq(g, tl[k - 1], tl[k], xtol=1e-15) if g(tl[k]) <= 0 < g(tl[k - 1]) else tl[k]
            else:  # 100 %: F touches 0; locate the minimum
                k = int(np.argmin(F))
                ts = minimize_scalar(g, bounds=(tl[k - 1], tl[k + 1]), method="bounded",
                                     options=dict(xatol=1e-15)).x
                print(f"    x = 100% {which}: min F on the qutip grid = {F[k]:.1e}; exact min F = {g(ts):.1e}")
            rel = ts / pred - 1
            worst = max(worst, abs(rel)) if x < 1 else worst
            if x in (0.01, 0.5, 0.99, 1.0):
                print(f"    x = {x*100:5.1f}% {which}: predicted t = {pred*hbar/eV:.6e} s, measured {ts*hbar/eV:.6e} s "
                      f"(rel {rel:+.1e}; qutip grid point {tl[k]*hbar/eV:.6e} s, F there {F[k]:.6f})")
    print(f"    worst relative deviation (x < 100%) = {worst:.1e}")

    # (ii) random and optimised d-level states
    targets = [0.1, 0.5, 0.9, 0.99]
    print("\n  random d-level states (d = 2,3,4,6,8; E0 = 0 occupied), min ratio measured/bound:")
    rs = random_search(targets)
    for x in targets:
        print(f"    x = {x*100:4.0f}%: {rs[x]['n']} states reached it; min <E>t/alpha = {rs[x]['ml']:.8f}; "
              f"min DeltaE t/arccos sqrt(1-x) = {rs[x]['mt']:.8f}")
    print("  Nelder-Mead optimisation over d-level states (6 random + 2 near-optimal starts each; 10 = no start reached x):")
    opt = {}
    for x in targets:
        for d in (3, 5, 8):
            ml = optimise(x, d, "ml")
            mt = optimise(x, d, "mt")
            opt[(x, d)] = (ml, mt)
            print(f"    x = {x*100:4.0f}%, d = {d}: min <E>t/alpha = {ml:.8f}, min DeltaE t/MT = {mt:.8f}")

    # ------------------------------------------------------------------ figure
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8))
    ax = axs[0]
    xx = np.linspace(0.0005, 0.9999, 400)
    ax.plot(xx * 100, fs_angle(xx) / np.pi, color=SERIES[0], lw=2.0, label="MT: min ΔE·t = ħ·arccos√(1−x)  (= ħ·θ/2)")
    al = np.array([alpha_phi(v)[0] for v in xx])
    ax.plot(xx * 100, al / np.pi, color=SERIES[1], lw=2.0, label="ML (tight, HS 2023): min ⟨E−E₀⟩·t = ħ·α")
    ax.plot(xx * 100, C_R / 2 * xx / np.pi, color=SERIES[1], lw=0.9, ls=":", label="small-x slope: α ≈ (1.380/2)·x")
    for x in targets:
        ys_ml = [opt[(x, d)][0] * alpha_cache[x] / np.pi for d in (3, 5, 8) if opt[(x, d)][0] < 9.9]
        ys_mt = [opt[(x, d)][1] * fs_angle(x) / np.pi for d in (3, 5, 8) if opt[(x, d)][1] < 9.9]
        ax.plot([x * 100] * len(ys_mt), ys_mt, "o", color=SERIES[0], mfc="none", ms=7, mew=1.3)
        ax.plot([x * 100] * len(ys_ml), ys_ml, "s", color=SERIES[1], mfc="none", ms=7, mew=1.3)
    ax.plot([], [], "o", color=SERIES[0], mfc="none", label="best d-level state found (d = 3, 5, 8), ΔE·t")
    ax.plot([], [], "s", color=SERIES[1], mfc="none", label="best d-level state found, ⟨E−E₀⟩·t")
    ax.axhline(0.5, color=INK2, lw=0.6, ls=":")
    ax.text(40, 0.512, "π/2 · ħ = h/4  (100 % change)", fontsize=8, color=INK2)
    ax.set_xlabel("change x = 1 − |⟨ψ₀|ψ_t⟩|²  (%)")
    ax.set_ylabel("minimum energy × time  (units of πħ = h/2)")
    ax.set_title("Price of an x % change")
    ax.set_xlim(0, 100); ax.set_ylim(0, 0.56)
    ax.legend(loc="lower right", fontsize=7)

    ax = axs[1]
    th = np.linspace(0, np.pi, 400)
    ax.plot(th / np.pi, np.sin(th / 2)**2 * 100, color=SERIES[0], lw=2.0, label="x = sin²(θ/2) = (1 − cos θ)/2")
    ax.plot(th / np.pi, th / np.pi * 100, color=INK2, lw=0.8, ls="--", label="naive linear 'π = 100 %'")
    for x, lab in [(0.25, "25 % = π/3"), (0.5, "50 % = π/2"), (0.75, "75 % = 2π/3"), (1.0, "100 % = π"),
                   (0.01, "1 % = 0.064π"), (0.99, "99 % = 0.936π")]:
        t_ = 2 * fs_angle(x) / np.pi
        ax.plot([t_], [x * 100], "o", color=SERIES[1], ms=5)
        off = {1.0: (-4, -22), 0.99: (-14, 2)}.get(x, (6, -12))
        ax.annotate(lab, (t_, x * 100), xytext=off, textcoords="offset points",
                    fontsize=8, color=INK2, ha="right" if x > 0.9 else "left")
    ax.set_xlabel("Bloch angle θ (units of π)")
    ax.set_ylabel("change x (%)")
    ax.set_title("Percent ↔ angle: 100 % ↔ θ = π, but not linearly")
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    save(fig, "k4/sa2_dictionary.png")


if __name__ == "__main__":
    main()
