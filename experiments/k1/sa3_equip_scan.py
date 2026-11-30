"""K1.sa3 (b): equalisation scan for the fixed-end FPUT chain, energy initially in mode 1.

Usage (from the project root):  .venv/bin/python experiments/k1/sa3_equip_scan.py alpha|beta
  alpha: alpha=1, beta=0   (alpha-FPUT at (alpha, eps) == alpha=1 at alpha^2*eps)
  beta : alpha=0, beta=1   (beta-FPUT at (beta, eps)  == beta=1 at beta*eps); other modes seeded
         with an energy fraction 1e-8 (random phases) to break the odd-mode parity manifold.

Measures (shares e_k = E_k / sum E_k of the harmonic mode energies):
  xi = exp(S)/N, S = -sum e ln e ;  PR/N = 1/(N sum e^2)
  * instantaneous (per sample), late mean over t in [t_max/2, t_max]
  * of the cumulative time average of E_k from t=0  ("xi_cum(t)")
  * of the late-window time average of E_k over [t_max/2, t_max]  ("xi_late", the map value)
  t_eq     = first t with xi_cum(t) >= 0.9   (thermal value of xi_cum -> 1)
  t_eq_ins = first t with the 25-sample running mean of the instantaneous xi >= 0.9 * Dirichlet E[xi]
Figures: figures/k1/sa3_xi_time_<model>.png, figures/k1/sa3_map_<model>.png
"""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import fput as F  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

MODELS = {
    "alpha": dict(alpha=1.0, beta=0.0, noise=0.0,
                  eps32=[1e-4, 2e-4, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2],
                  epsN=[1e-3, 2e-3, 5e-3, 1e-2],
                  skip=[(64, 1e-2)],  # a bond crossed the cubic barrier r=-1 there (min r=-1.02)
                  dt=lambda eps: 0.2 if eps <= 1e-3 else 0.1,
                  tmax=lambda eps: 1e7),
    "beta": dict(alpha=0.0, beta=1.0, noise=1e-8,
                 eps32=[3e-3, 1e-2, 2e-2, 3e-2, 0.1, 0.3, 1.0],
                 epsN=[1e-2, 3e-2, 0.1, 0.3],
                 dt=lambda eps: 0.1 if eps <= 0.1 else 0.05,
                 tmax=lambda eps: 1e7 if eps < 0.3 else 1e6),
}
DIRICHLET = {N: F.dirichlet_xi(N, n=100000)[0] for N in (16, 32, 64)}


def analyse(t, Ek, w, N):
    e = F.shares(Ek)
    xi_i, pr_i = F.xi(e), F.pr(e)
    cum = F.weighted_running_mean(Ek, w)
    xi_c = F.xi(F.shares(cum))
    late = t >= t[-1] / 2
    Elate = (Ek[late] * w[late, None]).sum(0) / w[late].sum()
    el = F.shares(Elate)
    xi_late, pr_late = F.xi(el)[0], F.pr(el)[0]
    xi_i_late = np.average(xi_i[late], weights=w[late])
    pr_i_late = np.average(pr_i[late], weights=w[late])
    k = np.where(xi_c >= 0.9)[0]
    t_eq = t[k[0]] if len(k) else np.nan
    ker = np.ones(25)
    sm = np.convolve(xi_i, ker, mode="same") / np.convolve(np.ones_like(xi_i), ker, mode="same")
    k2 = np.where(sm >= 0.9 * DIRICHLET[N])[0]
    t_eq_ins = t[k2[0]] if len(k2) else np.nan
    return dict(t=t, xi_i=xi_i, sm=sm, xi_c=xi_c, xi_late=xi_late, pr_late=pr_late,
                xi_i_late=xi_i_late, pr_i_late=pr_i_late, t_eq=t_eq, t_eq_ins=t_eq_ins)


def main(model):
    m = MODELS[model]
    style()
    print(f"model={model}: alpha={m['alpha']} beta={m['beta']} noise={m['noise']}; "
          f"Dirichlet E[xi]: " + ", ".join(f"N={n}: {v:.4f}" for n, v in DIRICHLET.items()))
    print(" N   eps      dt   t_max   rel_err   min_r   xi_late PR_late | xi_inst PR_inst (late mean)"
          " |  t_eq(cum xi>=0.9)  t_eq_ins   wall")
    res = {}
    runs = [(32, e) for e in m["eps32"]] + [(n, e) for n in (16, 64) for e in m["epsN"]
                                             if (n, e) not in m.get("skip", [])]
    for N, eps in runs:
        t0 = time.time()
        dt, tmax = m["dt"](eps), m["tmax"](eps)
        t, Ek, w, err, info = F.run_fput_log(N, m["alpha"], m["beta"], energy=eps * N, t_max=tmax,
                                             dt=dt, n_per_chunk=400, noise=m["noise"])
        r = analyse(t, Ek, w, N)
        r.update(err=err, info=info, tmax=tmax)
        res[(N, eps)] = r
        esc = " ESCAPED" if info["escaped"] else ""
        print(f"{N:3d} {eps:8.1e} {dt:4.2f} {tmax:7.0e} {err:9.1e} {info['min_r']:7.3f}   "
              f"{r['xi_late']:.3f}   {r['pr_late']:.3f} |  {r['xi_i_late']:.3f}   {r['pr_i_late']:.3f}"
              f"         |  {r['t_eq']:10.3g}  {r['t_eq_ins']:10.3g}  {time.time()-t0:5.1f}s{esc}",
              flush=True)

    # ---- figure 1: xi vs time, N=32 ----
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
    for i, eps in enumerate(m["eps32"]):
        r = res[(32, eps)]
        lab = f"ε = {eps:g}"
        axs[0].plot(r["t"][1:], r["sm"][1:], color=SERIES[i], lw=0.9, label=lab)
        axs[1].plot(r["t"][1:], r["xi_c"][1:], color=SERIES[i], lw=1.4, label=lab)
    axs[0].axhline(DIRICHLET[32], color="#555555", ls="--", lw=0.9)
    axs[0].text(1.5, DIRICHLET[32] + 0.02, f"Dirichlet/Boltzmann  E[ξ] = {DIRICHLET[32]:.3f}",
                fontsize=7, color="#555555")
    axs[1].axhline(1.0, color="#555555", ls="--", lw=0.9)
    axs[1].axhline(0.9, color="#999999", ls=":", lw=0.9)
    for ax in axs:
        ax.set_xscale("log")
        ax.set_ylim(0, 1.05)
        ax.set_xlabel("time t  (units √(m/κ);  T$_1$ = %.0f)" % F.T1(32))
    axs[0].set_ylabel("ξ of the instantaneous shares (25-sample mean)")
    axs[1].set_ylabel("ξ of the time-averaged energies (from t=0)")
    axs[0].set_title(f"{model}-FPUT, N = 32: snapshot equalisation")
    axs[1].set_title(f"{model}-FPUT, N = 32: time-averaged equalisation")
    axs[1].legend(loc="upper left", fontsize=7)
    save(fig, f"k1/sa3_xi_time_{model}.png")

    # ---- figure 2: map xi_late vs eps and N, t_eq vs eps ----
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
    for i, N in enumerate((16, 32, 64)):
        eps_list = [e for e in (m["eps32"] if N == 32 else m["epsN"]) if (N, e) in res]
        xl = [res[(N, e)]["xi_late"] for e in eps_list]
        axs[0].plot(eps_list, xl, "o-", color=SERIES[i], label=f"N = {N}, time-averaged")
        te = np.array([res[(N, e)]["t_eq"] for e in eps_list])
        ok = np.isfinite(te)
        axs[1].plot(np.array(eps_list)[ok], te[ok], "o-", color=SERIES[i], label=f"N = {N}")
        tm = np.array([res[(N, e)]["tmax"] for e in eps_list])
        axs[1].plot(np.array(eps_list)[~ok], tm[~ok], "^", color=SERIES[i], mfc="none", ms=7)
    xi32 = [res[(32, e)]["xi_i_late"] for e in m["eps32"]]
    axs[0].plot(m["eps32"], xi32, "s--", color=SERIES[3], ms=4, label="N = 32, instantaneous (mean)")
    axs[0].axhline(DIRICHLET[32], color="#555555", ls=":", lw=0.9)
    axs[0].set_xscale("log")
    axs[0].set_ylim(0, 1.05)
    axs[0].set_xlabel("energy density ε = E/N")
    axs[0].set_ylabel("ξ = e$^S$/N  (late window [t$_{max}$/2, t$_{max}$])")
    axs[0].set_title(f"{model}-FPUT: how equalised at t$_{{max}}$")
    axs[0].legend(loc="upper left", fontsize=7)
    axs[1].set_xscale("log")
    axs[1].set_yscale("log")
    axs[1].set_xlabel("energy density ε = E/N")
    axs[1].set_ylabel("t$_{eq}$  (cumulative ξ ≥ 0.9)")
    axs[1].set_title("time to equalise (open ▲ = not reached by t$_{max}$)")
    axs[1].legend(loc="upper right", fontsize=7)
    save(fig, f"k1/sa3_map_{model}.png")

    # local slopes d ln t_eq / d ln eps between neighbouring eps with finite t_eq
    for N in (16, 32, 64):
        el = np.array([e for e in (m["eps32"] if N == 32 else m["epsN"]) if (N, e) in res])
        te = np.array([res[(N, e)]["t_eq"] for e in el])
        txt = []
        for i in range(len(el) - 1):
            a, b = te[i], te[i + 1]
            if np.isfinite(b):
                if np.isfinite(a):
                    txt.append(f"[{el[i]:g},{el[i+1]:g}]: {np.log(b/a)/np.log(el[i+1]/el[i]):.1f}")
                else:  # lower bound: t_eq(el[i]) > t_max
                    tm = res[(N, el[i])]["tmax"]
                    txt.append(f"[{el[i]:g},{el[i+1]:g}]: < {np.log(b/tm)/np.log(el[i+1]/el[i]):.1f}")
        print(f"N={N}: local slopes d ln t_eq/d ln eps: " + "; ".join(txt))

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "alpha")
