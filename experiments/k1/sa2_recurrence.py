"""K1.sa2 - H6a: measured recurrence times of a linear chain (N = 2, 3; full-phase check at N = 4).

tau(delta): return to within delta of the start
  * on the share sphere:          |a(t) - a(0)| < delta,   a_i = sqrt(E_i/H)
  * in full phase space:          D(t) = |z(t) - z(0)|_G / |z(0)|_G < delta,
    energy metric |z|_G^2 = p.p + x.K.x = 2H (Euclidean in normal coordinates).
Exact solution, event-safe adaptive stepping: both distances are Lipschitz in t with
constant w_max (proof in the report), so a step h = (|d - delta_j|)/w_max cannot jump
over a threshold; a floor h_min = 0.02 delta/w_max means visits shallower than ~1% of
delta may be missed.
Measured: first return tau_1 (first entry after first exit), the Kac mean return
interval tau_bar = T_run / (number of entries), and tau_pass = T_run / (number of entries
that follow an excursion beyond 2 delta; removes fast-wiggle re-entries). Figure: tau_pass.
Prediction (written to the scratchpad before running): nu = d - 1 for a FLOW on a d-torus;
full phase space d = N -> nu = N-1; share sphere: codimension N-1 -> nu = N-2 (generic start).
Full-phase prefactor: tau_bar = (2pi)^N sqrt(prod w_k) / (V_{N-1} delta^{N-1} sqrt(sum w_k om_k^2)).
Run from the project root:  .venv/bin/python experiments/k1/sa2_recurrence.py   (~2-3 min)
"""
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit
from scipy.special import gamma

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from sa2_linear import chain, initial_state, mode_coeffs, energy, site_energies  # noqa: E402

style()
DELTAS = np.array([0.3, 0.2, 0.15, 0.1, 0.07, 0.05, 0.035, 0.025, 0.018, 0.013, 0.01])


@njit(cache=False)
def scan(w, Phi, A, B, om0, kappa, H, a0, metric, deltas, Tmax, L):
    N = w.shape[0]
    nd = deltas.shape[0]
    inside = np.ones(nd, dtype=np.bool_)
    exited = np.zeros(nd, dtype=np.bool_)
    first_ret = -np.ones(nd)
    nent = np.zeros(nd, dtype=np.int64)
    npass = np.zeros(nd, dtype=np.int64)  # entries counted only after an excursion beyond 2*delta
    armed = np.zeros(nd, dtype=np.bool_)
    t_in = np.zeros(nd)
    q = np.empty(N)
    pq = np.empty(N)
    x = np.empty(N)
    p = np.empty(N)
    E = np.empty(N)
    t = 0.0
    nstep = 0
    while t < Tmax:
        for k in range(N):
            c = np.cos(w[k] * t)
            s = np.sin(w[k] * t)
            q[k] = A[k] * c + B[k] / w[k] * s
            pq[k] = -A[k] * w[k] * s + B[k] * c
        if metric == 0:
            for i in range(N):
                xi_ = 0.0
                pi_ = 0.0
                for k in range(N):
                    xi_ += Phi[i, k] * q[k]
                    pi_ += Phi[i, k] * pq[k]
                x[i] = xi_
                p[i] = pi_
            for i in range(N):
                E[i] = 0.5 * p[i] * p[i] + 0.5 * om0[i] * om0[i] * x[i] * x[i]
            for sidx in range(N + 1):  # springs; walls fully to the end sites
                xl = x[sidx - 1] if sidx >= 1 else 0.0
                xr = x[sidx] if sidx <= N - 1 else 0.0
                U = 0.5 * kappa * (xr - xl) ** 2
                if sidx >= 1 and sidx <= N - 1:
                    E[sidx - 1] += 0.5 * U
                    E[sidx] += 0.5 * U
                elif sidx == 0:
                    E[0] += U
                else:
                    E[N - 1] += U
            d2 = 0.0
            for i in range(N):
                v = E[i] / H
                ai = np.sqrt(v) if v > 0 else 0.0
                d2 += (ai - a0[i]) ** 2
            d = np.sqrt(d2)
        else:
            d2 = 0.0
            for k in range(N):
                q0 = A[k]
                p0 = B[k]
                d2 += w[k] * w[k] * (q[k] - q0) ** 2 + (pq[k] - p0) ** 2
            d = np.sqrt(d2 / (2.0 * H))
        # threshold bookkeeping
        gap = 1e300
        dnear = deltas[0]
        for j in range(nd):
            if d > 2.0 * deltas[j]:
                armed[j] = True
            if d < deltas[j]:
                if armed[j]:
                    npass[j] += 1
                    armed[j] = False
                if not inside[j]:
                    inside[j] = True
                    if exited[j]:
                        nent[j] += 1
                        if first_ret[j] < 0:
                            first_ret[j] = t
            else:
                if inside[j]:
                    inside[j] = False
                    exited[j] = True
            g = abs(d - deltas[j])
            if g < gap:
                gap = g
                dnear = deltas[j]
        h = gap / L
        hmin = 0.02 * dnear / L
        if h < hmin:
            h = hmin
        for j in range(nd):
            if inside[j]:
                t_in[j] += h
        t += h
        nstep += 1
    return first_ret, nent, npass, t_in, nstep


def kac_full(w, wk, delta):
    """Kac/flux prediction of the mean return interval in full phase space (small delta)."""
    N = len(w)
    VN1 = np.pi ** ((N - 1) / 2) / gamma((N + 1) / 2)
    return (2 * np.pi) ** N * np.sqrt(np.prod(wk)) / (VN1 * delta ** (N - 1) * np.sqrt(np.sum(wk * w**2)))


def run_case(N, cp, init, metric, Tmax, seed=5):
    ch = chain(N, **cp)
    x0, p0 = initial_state(ch, init, seed)
    A, B = mode_coeffs(ch, x0, p0)
    H = energy(ch, x0, p0)
    a0 = np.sqrt(np.clip(site_energies(ch, x0[None], p0[None])[0] / H, 0, None))
    L = ch["w"].max()
    fr, ne, npas, tin, ns = scan(ch["w"], ch["Phi"], A, B, ch["om0"], ch["kappa"], H, a0, metric, DELTAS, Tmax, L)
    wk = 0.5 * (B**2 + ch["w"] ** 2 * A**2) / H
    return dict(first=fr, n=ne, tbar=np.where(ne > 0, Tmax / np.maximum(ne, 1), np.nan), frac=tin / Tmax,
                npass=npas, tpass=np.where(npas > 0, Tmax / np.maximum(npas, 1), np.nan),
                nstep=ns, w=ch["w"], wk=wk, a0=a0)


def fit(delta, tau, mask):
    m = mask & np.isfinite(tau) & (tau > 0)
    if m.sum() < 3:
        return np.nan, np.nan
    X = np.log(delta[m])
    Y = np.log(tau[m])
    P, cov = np.polyfit(X, Y, 1, cov=True)
    return -P[0], np.sqrt(cov[0, 0])


WEAK = dict(omega0=1.0, kappa=0.1)
STRONG = dict(omega0=0.0, kappa=1.0)
TRUN = {(2, "share"): 1e5, (2, "full"): 1e6, (3, "share"): 1e6, (3, "full"): 1e7}  # run lengths
cases = []
for N in [2, 3]:
    for cname, cp in [("weak", WEAK), ("strong", STRONG)]:
        for init in ["site1", "random"]:
            for metric, mname in [(0, "share"), (1, "full")]:
                cases.append((N, cname, cp, init, metric, mname, TRUN[(N, mname)]))
for cname, cp in [("weak", WEAK), ("strong", STRONG)]:
    for metric, mname in [(0, "share"), (1, "full")]:  # added after first run: generic start with equal mode energies
        cases.append((3, cname, cp, "eqmodes", metric, mname, TRUN[(3, mname)]))
for cname, cp in [("weak", WEAK), ("strong", STRONG)]:
    cases.append((4, cname, cp, "random", 1, "full", 1e7))

pred_nu = {("share", 2): 0, ("share", 3): 1, ("full", 2): 1, ("full", 3): 2, ("full", 4): 3}
t0 = time.perf_counter()
results = {}
print(f"deltas: {DELTAS}")
print(f"{'N':>2} {'coupl':>6} {'init':>7} {'metric':>6} {'nu_pred':>7} {'nu(tbar)':>13} {'nu(tau1)':>13} {'nu(pass)':>13} "
      f"{'tbar(0.1)':>10} {'tbar(0.01)':>10} {'n(0.01)':>8} {'Kac tbar(0.01)':>14} {'steps':>9}")
for (N, cname, cp, init, metric, mname, T) in cases:
    r = run_case(N, cp, init, metric, T)
    results[(N, cname, init, mname)] = r
    ok = (DELTAS <= 0.1) & (r["n"] >= 20)
    nu_b, enu_b = fit(DELTAS, r["tbar"], ok)
    nu_1, enu_1 = fit(DELTAS, r["first"], (DELTAS <= 0.1) & (r["first"] > 0))
    nu_p, enu_p = fit(DELTAS, r["tpass"], (DELTAS <= 0.1) & (r["npass"] >= 20))
    r["nu_bar"], r["nu_1"], r["nu_pass"] = (nu_b, enu_b), (nu_1, enu_1), (nu_p, enu_p)
    kac = kac_full(r["w"], r["wk"], 0.01) if mname == "full" else np.nan
    i01, i001 = np.where(DELTAS == 0.1)[0][0], len(DELTAS) - 1
    print(f"{N:>2} {cname:>6} {init:>7} {mname:>6} {pred_nu[(mname, N)]:>7} {nu_b:>7.2f}±{enu_b:<5.2f} "
          f"{nu_1:>7.2f}±{enu_1:<5.2f} {nu_p:>7.2f}±{enu_p:<5.2f} {r['tbar'][i01]:>10.3g} {r['tbar'][i001]:>10.3g} {r['n'][i001]:>8d} "
          f"{kac:>14.3g} {r['nstep']:>9.2e}", flush=True)
print(f"[time {time.perf_counter() - t0:.0f} s]")
for key, r in results.items():
    if key[0] == 3 and key[3] == "full":
        print(f"  mode shares eps_k/H, N=3 {key[1]:>6} {key[2]:>7}: {np.round(r['wk'], 4)}")

print("\nfull phase space: measured tbar / Kac-flux prediction, per delta (should -> 1 for small delta)")
for key, r in results.items():
    if key[3] == "full":
        ratio = r["tbar"] / np.array([kac_full(r["w"], r["wk"], d) for d in DELTAS])
        print(f"  N={key[0]} {key[1]:>6} {key[2]:>6}: " + " ".join(f"{v:5.2f}" for v in ratio)
              + f"   (n at smallest delta = {r['n'][-1]})")

print("\nshare sphere: tbar per delta, and ratio tbar_full/tbar_share at delta = 0.03 (N = 3)")
for key, r in results.items():
    if key[3] == "share":
        print(f"  N={key[0]} {key[1]:>6} {key[2]:>6}: tbar " + " ".join(f"{v:8.3g}" for v in r["tbar"]))
        print(f"  {'':>16} tpass" + " ".join(f"{v:8.3g}" for v in r["tpass"]))
        j25 = np.where(np.isclose(DELTAS, 0.025))[0][0]
        print(f"  {'':>16} local slope nu over delta in [0.01, 0.025] (tpass): "
              f"{np.log(r['tpass'][-1] / r['tpass'][j25]) / np.log(DELTAS[j25] / DELTAS[-1]):.2f}")
for cname in ["weak", "strong"]:
    for init in ["site1", "random", "eqmodes"]:
        rf, rs = results[(3, cname, init, "full")], results[(3, cname, init, "share")]
        j = np.where(np.isclose(DELTAS, 0.035))[0][0]
        print(f"  N=3 {cname:>6} {init:>6}: tbar_full/tbar_share at delta=0.035 = {rf['tbar'][j] / rs['tbar'][j]:.3g}"
              f"  -> c = ratio*delta/(2pi) = {rf['tbar'][j] / rs['tbar'][j] * 0.035 / (2*np.pi):.3g}")

# ------------------------------------------------------------------ extrapolation to N = 8, 32
print("\nextrapolation: Kac-flux mean return interval in full phase space at delta = 0.01 "
      "(time unit 1/omega0 for weak, 1/sqrt(kappa) for strong)")
for N in [3, 8, 32]:
    for cname, cp in [("weak", WEAK), ("strong", STRONG)]:
        for init in ["site1", "random"]:
            ch = chain(N, **cp)
            x0, p0 = initial_state(ch, init, 5)
            A, B = mode_coeffs(ch, x0, p0)
            wk = 0.5 * (B**2 + ch["w"] ** 2 * A**2) / energy(ch, x0, p0)
            semi = 0.01 / np.sqrt(wk)
            tb = kac_full(ch["w"], wk, 0.01)
            print(f"  N={N:>2} {cname:>6} {init:>6}: log10 tbar_full(0.01) = {np.log10(tb):7.1f}   "
                  f"(largest ellipsoid semi-axis {semi.max():.2f} rad, must be << pi;  "
                  f"log10 tbar_share ~ {np.log10(tb * 0.01 / (2*np.pi)):.1f} if one phase fewer)")
age = 13.8e9 * 3.156e7  # age of the universe in seconds (13.8 Gyr, Planck 2018 value, to verify exact digits)
print(f"  for scale: age of universe ~ {age:.2e} s = 10^{np.log10(age):.1f} s; for omega0 = 2pi x 1 Hz "
      f"(t unit 0.16 s) that is 10^{np.log10(age*2*np.pi):.1f} time units")

# ------------------------------------------------------------------ figure
fig, axs = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True)
COL = {(2, "share"): SERIES[0], (2, "full"): SERIES[1], (3, "share"): SERIES[2], (3, "full"): SERIES[6],
       (4, "full"): SERIES[7]}
LS = {"site1": "--", "random": "-.", "eqmodes": "-"}
MK = {"share": "s", "full": "o"}
for ax, cname in zip(axs, ["weak", "strong"]):
    for N in [2, 3, 4]:
        for init in ["site1", "random", "eqmodes"]:
            for mname in ["share", "full"]:
                key = (N, cname, init, mname)
                if key not in results:
                    continue
                r = results[key]
                m = r["npass"] >= 5
                ax.loglog(DELTAS[m], r["tpass"][m], LS[init], marker=MK[mname], ms=3.5, lw=1.3,
                          color=COL[(N, mname)], label=f"N={N} {mname}, {init}: ν={r['nu_pass'][0]:.2f}")
                if mname == "full" and init in ("eqmodes", "random") and N >= 3:
                    ax.loglog(DELTAS, [kac_full(r["w"], r["wk"], d) for d in DELTAS], ":", color="#191919",
                              lw=0.8)
    ax.loglog([], [], ":", color="#191919", lw=0.8, label="Kac-flux prediction (full phase space)")
    ax.set_xlabel("return distance δ")
    ax.set_title(("weak: ω0 = 1, κ = 0.1" if cname == "weak" else "strong: ω0 = 0, κ = 1"))
    ax.legend(fontsize=6.2, ncol=2, loc="upper left")
    ax.invert_xaxis()
    ax.set_ylim(1, 3e8)
axs[0].set_ylabel("mean return interval τ̄(δ) (time units)")
fig.suptitle("Recurrence of an N-mode linear chain: full state ν = N−1, share vector ν = N−2 (generic start)",
             fontsize=11, fontweight="bold")
save(fig, "k1/sa2_recurrence.png")
