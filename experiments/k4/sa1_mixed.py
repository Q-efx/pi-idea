"""K4.sa1 / H5 task 5: mixed states under unitary evolution vs speed limits.

hbar = 1. Uhlmann fidelity F(rho0, rho_t) = (tr sqrt(sqrt(rho0) rho_t sqrt(rho0)))^2,
Bures angle A = arccos sqrt(F) in [0, pi/2].
Bounds tested at the FIRST time tau the fidelity reaches F*:
  MT-Uhlmann : tau >= A / dH,           dH^2 = tr(rho0 H^2) - tr(rho0 H)^2   (Uhlmann 1992)
  MT-QFI     : tau >= A / (sqrt(F_Q)/2), F_Q = quantum Fisher information of rho0 w.r.t. H
               (Bures metric ds^2 = F_Q dt^2 / 4; F_Q <= 4 dH^2, so this is tighter)
  ML-purif   : tau >= alpha(F) / (tr(rho0 H) - E0)   (pure-state Hoernedal-Soennerborn bound applied
               to a purification; Uhlmann F >= purified overlap^2 makes it valid; cf. GLM 2003)
Ensembles (d = 2, 3, 4, 8, 16; GUE Hamiltonians):
  HS      : Hilbert-Schmidt random full-rank states  (G G^dag / tr, G d x d Ginibre)
  rank-d/2: random states of rank floor(d/2) (can in principle become orthogonal; d = 2, 3 -> pure)
  depol   : (1-q)|psi><psi| + q 1/d, q ~ U(0, 1), psi Haar
Also: minimal reachable fidelity over the unitary orbit, F_floor = (sum_i sqrt(l_i^down l_i^up))^2.
Run: .venv/bin/python experiments/k4/sa1_mixed.py
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt  # noqa: E402

from common import SERIES, save, style  # noqa: E402
from sa1_qsl import alpha_ml, gue, haar_state  # noqa: E402

SEED = 5
DIMS = [2, 3, 4, 8, 16]
ENSEMBLES = ["HS", "rank-d/2", "depol"]
NSAMP = 200
TARGETS = [0.9, 0.5, 0.1, 0.01]
TWIN = 80.0          # window in units of 1/dH
TOL = 1e-9
HP = 0.5 * np.pi


class MixedEvolution:
    """rho_t = U rho0 U^dag, computed in the eigenbasis of H."""

    def __init__(self, H, rho0):
        self.E, V = np.linalg.eigh(H)
        self.E0 = self.E.min()
        self.r = V.conj().T @ rho0 @ V                        # rho0 in H eigenbasis
        lam, W = np.linalg.eigh(self.r)
        lam = np.clip(lam, 0, None)
        self.lam = lam
        self.S = (W * np.sqrt(lam)) @ W.conj().T              # sqrt(rho0)
        self.dEjk = self.E[:, None] - self.E[None, :]
        Hd = np.diag(self.E)
        self.Emean = float(np.real(np.trace(self.r @ Hd)))
        self.dH = float(np.sqrt(max(np.real(np.trace(self.r @ Hd @ Hd)) - self.Emean ** 2, 0)))
        Hw = W.conj().T @ Hd @ W                              # H in rho0 eigenbasis
        L1, L2 = np.meshgrid(lam, lam, indexing="ij")
        s = L1 + L2
        m = s > 1e-14
        self.FQ = float(2 * np.sum(((L1 - L2) ** 2)[m] / s[m] * np.abs(Hw[m]) ** 2))
        ls = np.sort(lam)
        self.Ffloor = float(np.sum(np.sqrt(ls * ls[::-1])) ** 2)

    def F(self, t):
        t = np.atleast_1d(np.asarray(t, dtype=float))
        ph = np.exp(-1j * t[:, None, None] * self.dEjk[None])
        rt = self.r[None] * ph
        M = self.S[None] @ rt @ self.S[None]
        M = 0.5 * (M + np.conj(np.swapaxes(M, 1, 2)))
        ev = np.clip(np.linalg.eigvalsh(M), 0, None)
        return np.sum(np.sqrt(ev), axis=1) ** 2

    def f1(self, t):
        return float(self.F(np.array([t]))[0])


def first_time(ev, Fs, t, Fg, margin=0.05):
    below = np.nonzero(Fg <= Fs)[0]
    jc = below[0] if len(below) else len(t)
    jmax = min(jc, len(t) - 1)
    if jmax >= 2:
        mid = Fg[1:jmax]
        cand = np.nonzero((mid <= Fg[:jmax - 1]) & (mid <= Fg[2:jmax + 1]) & (mid < Fs + margin))[0] + 1
        for j in cand:
            r = minimize_scalar(ev.f1, bounds=(t[j - 1], t[j + 1]), method="bounded",
                                options={"xatol": 1e-12})
            if r.fun <= Fs:
                return brentq(lambda s: ev.f1(s) - Fs, t[j - 1], r.x, xtol=1e-13)
    if jc >= len(t):
        return None
    a, b = t[jc - 1], t[jc]
    fa, fb = ev.f1(a) - Fs, ev.f1(b) - Fs
    if fa <= 0:
        return a
    if fb > 0:
        return b
    return brentq(lambda s: ev.f1(s) - Fs, a, b, xtol=1e-13)


def random_rho(kind, d, rng):
    if kind == "HS":
        G = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    elif kind == "rank-d/2":
        r = max(1, d // 2)
        G = rng.normal(size=(d, r)) + 1j * rng.normal(size=(d, r))
    elif kind == "depol":
        q = rng.uniform(0, 1)
        psi = haar_state(d, rng)
        return (1 - q) * np.outer(psi, psi.conj()) + q * np.eye(d) / d
    rho = G @ G.conj().T
    return rho / np.trace(rho).real


def run():
    rng = np.random.default_rng(SEED)
    rows = []
    t0 = time.time()
    for d in DIMS:
        for kind in ENSEMBLES:
            for _ in range(NSAMP):
                H = gue(d, rng)
                rho0 = random_rho(kind, d, rng)
                ev = MixedEvolution(H, rho0)
                W = ev.E.max() - ev.E.min()
                dt = 2 * np.pi / (W * 32)
                T = TWIN / ev.dH
                if d == 2:
                    T = min(T, 1.02 * 2 * np.pi / W)
                t = np.arange(0, T + dt, dt)
                Fg = ev.F(t)
                j = int(np.argmin(Fg[1:])) + 1
                r = minimize_scalar(ev.f1, bounds=(t[j - 1], t[min(j + 1, len(t) - 1)]), method="bounded",
                                    options={"xatol": 1e-12})
                Fmin, tmin = (r.fun, r.x) if r.fun < Fg[j] else (Fg[j], t[j])
                row = dict(d=d, kind=kind, dH=ev.dH, FQ=ev.FQ, Eab=ev.Emean - ev.E0, Fmin=Fmin, tmin=tmin,
                           Ffloor=ev.Ffloor, purity=float(np.sum(ev.lam ** 2)))
                for Fs in TARGETS:
                    tau = first_time(ev, Fs, t, Fg) if Fmin <= Fs else None
                    row[f"tau_{Fs}"] = np.nan if tau is None else tau
                rows.append(row)
        print(f"  d={d:3d} done ({time.time() - t0:.1f}s)", flush=True)
    return rows


def bounds(r, F):
    A = np.arccos(np.sqrt(min(max(F, 0.0), 1.0)))
    return A / r["dH"], A / (np.sqrt(r["FQ"]) / 2), alpha_ml(F) / r["Eab"]


def summarize(rows):
    print("\n=== H5 mixed states: tau / bound (hbar = 1) ===")
    print(f"samples: {len(rows)}  (d in {DIMS}, ensembles {ENSEMBLES}, {NSAMP} each)")
    names = ["MT-Uhlmann", "MT-QFI", "ML-purif"]
    res = {}
    print(f"{'ensemble':>9} {'target':>6} {'n':>5} | " + " | ".join(f"{n:>10} min/med" for n in names)
          + " | violations")
    for kind in ENSEMBLES:
        for Fs in TARGETS + [None]:
            R = []
            for r in rows:
                if r["kind"] != kind:
                    continue
                if Fs is None:
                    F, tau = r["Fmin"], r["tmin"]
                else:
                    F, tau = Fs, r[f"tau_{Fs}"]
                    if not np.isfinite(tau):
                        continue
                b = bounds(r, F)
                R.append([tau / x for x in b] + [r["d"], r["purity"]])
            if not R:
                print(f"{kind:>9} {str(Fs):>6} {0:5d} | (never reached)")
                continue
            a = np.array(R)
            res[(kind, Fs)] = a
            viol = [int(np.sum(a[:, k] < 1 - TOL)) for k in range(3)]
            print(f"{kind:>9} {'Fmin' if Fs is None else Fs:>6} {len(a):5d} | "
                  + " | ".join(f"{a[:, k].min():8.4f} {np.median(a[:, k]):7.3f}" for k in range(3))
                  + f" | {viol}")
    print("\nminima over strictly mixed samples only (purity < 1; rank-d/2 at d = 2, 3 is rank 1 = pure):")
    for Fs in TARGETS:
        a = [res[(k, Fs)] for k in ENSEMBLES if (k, Fs) in res]
        a = np.vstack(a)
        a = a[a[:, 4] < 1 - 1e-9]
        print(f"  F*={Fs:<5}: n={len(a):4d}  min MT-Uhlmann {a[:, 0].min():.4f}  MT-QFI {a[:, 1].min():.4f}"
              f"  ML-purif {a[:, 2].min():.4f}")
    # orthogonality and the floor
    print("\nmixedness ceiling: Fmin observed vs F_floor = (sum sqrt(l_down l_up))^2")
    for kind in ENSEMBLES:
        sub = [r for r in rows if r["kind"] == kind]
        below = sum(1 for r in sub if r["Fmin"] < r["Ffloor"] - 1e-9)
        reach = sum(1 for r in sub if r["Fmin"] < 1e-6)
        print(f"  {kind:>9}: Fmin < floor in {below}/{len(sub)} (must be 0);  "
              f"median floor {np.median([r['Ffloor'] for r in sub]):.3f};  "
              f"median Fmin/floor {np.median([r['Fmin'] / max(r['Ffloor'], 1e-300) for r in sub if r['Ffloor'] > 1e-9] or [np.nan]):.3f};"
              f"  Fmin<1e-6 in {reach}/{len(sub)}")
    print("\nF_Q / (4 dH^2) (QFI-MT gain over Uhlmann-MT): median by ensemble: " + ", ".join(
        f"{k} {np.median([r['FQ'] / (4 * r['dH'] ** 2) for r in rows if r['kind'] == k]):.3f}" for k in ENSEMBLES))
    return res


def saturating_example():
    """Degenerate gap omega=1, rho0 = mixture of m equal superpositions in m disjoint 2-level blocks."""
    print("\n=== mixed state that saturates: rho0 = (1/m) sum_k |+_k><+_k|, H = sum_k |1_k><1_k| ===")
    for m in [1, 2, 3]:
        d = 2 * m
        H = np.diag([0.0, 1.0] * m)
        rho = np.zeros((d, d))
        for k in range(m):
            v = np.zeros(d)
            v[2 * k] = v[2 * k + 1] = 1 / np.sqrt(2)
            rho += np.outer(v, v) / m
        ev = MixedEvolution(H, rho)
        r = minimize_scalar(ev.f1, bounds=(3.0, 3.3), method="bounded", options={"xatol": 1e-13})
        A = HP
        print(f"  m={m}: F at t={r.x:.10f} is {r.fun:.1e};  tau/MT-Uhlmann={r.x / (A / ev.dH):.8f}"
              f"  tau/MT-QFI={r.x / (A / (np.sqrt(ev.FQ) / 2)):.8f}  tau/ML={r.x / (HP / (ev.Emean - ev.E0)):.8f}")


def qubit_ceiling_figure(res):
    """Depolarised equal-weight qubit: Bures angle vs dH*t, and ratio ECDFs."""
    style()
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.7))
    ax = axes[0]
    H = np.diag([0.0, 1.0])
    plus = np.array([1, 1]) / np.sqrt(2)
    x = np.linspace(0, 1.25 * np.pi, 600)
    for q, col in zip([0.0, 0.1, 0.3, 0.6, 0.9], [SERIES[0], SERIES[2], SERIES[3], SERIES[1], SERIES[4]]):
        rho = (1 - q) * np.outer(plus, plus) + q * np.eye(2) / 2
        ev = MixedEvolution(H, rho)
        t = x / ev.dH
        A = np.arccos(np.sqrt(np.clip(ev.F(t), 0, 1)))
        ax.plot(x, A, color=col, lw=1.8, label=f"q = {q:g}: ceiling arcsin(1−q) = {np.arcsin(1 - q):.3f}")
    ax.plot([0, HP, x[-1]], [0, HP, HP], color="#191919", lw=1.2, ls="--", label="MT bound (A ≤ ΔH·t/ħ)")
    ax.set_xticks([0, np.pi / 4, HP, 3 * np.pi / 4, np.pi])
    ax.set_xticklabels(["0", "π/4", "π/2", "3π/4", "π"])
    ax.set_yticks([0, np.pi / 8, np.pi / 4, 3 * np.pi / 8, HP])
    ax.set_yticklabels(["0", "π/8", "π/4", "3π/8", "π/2"])
    ax.set_ylim(0, 1.75)
    ax.set_xlabel("accumulated  ΔH·t/ħ")
    ax.set_ylabel("Bures angle A = arccos√F (Uhlmann)")
    ax.set_title("noisy qubit (1−q)|+⟩⟨+| + q·𝟙/2: no 100% change")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.87), fontsize=7.5)
    ax = axes[1]
    names = ["MT-Uhlmann (ΔH)", "MT-QFI (√F_Q/2)", "ML via purification"]
    a = np.vstack([res[(k, 0.1)] for k in ENSEMBLES if (k, 0.1) in res])
    a = a[a[:, 4] < 1 - 1e-9]          # drop the pure samples (rank-d/2 at d = 2, 3)
    for k, (nm, col) in enumerate(zip(names, [SERIES[0], SERIES[2], SERIES[1]])):
        v = np.sort(a[:, k])
        ax.plot(v, np.arange(1, len(v) + 1) / len(v), color=col, lw=1.8, label=f"{nm}: min {v[0]:.3f}")
    ax.axvline(1.0, color="#191919", lw=1.2, ls="--", label="ratio = 1 (bound saturated)")
    ax.set_xscale("log")
    ax.set_xlim(0.9, 30)
    ax.set_xticks([1, 2, 5, 10, 20])
    ax.set_xticklabels(["1", "2", "5", "10", "20"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel("τ / bound at F* = 0.1   (all mixed samples that reach it)")
    ax.set_ylabel("cumulative fraction of samples")
    ax.set_title(f"random mixed states (n = {len(a)}): no ratio below 1")
    ax.legend(loc="lower right", fontsize=7.5)
    fig.tight_layout()
    save(fig, "k4/sa1_mixed.png")


if __name__ == "__main__":
    saturating_example()
    rows = run()
    res = summarize(rows)
    qubit_ceiling_figure(res)
