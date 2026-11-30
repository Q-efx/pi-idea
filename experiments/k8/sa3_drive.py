"""K8.sa3 / C1 (driving): can a time-dependent Hamiltonian H(t) reach a 100% change
faster than the static speed-limit price?

hbar = 1 (E*t is a phase in radians).  Pure states only.

What is tested, and what is held fixed
  (MT-t)  Anandan-Aharonov form of Mandelstam-Tamm for any H(t):
              int_0^tau sigma_E(t) dt  >=  arccos sqrt F(tau)
          sigma_E(t) = energy spread of the INSTANTANEOUS state in the INSTANTANEOUS H(t).
          (Fubini-Study speed = sigma_E, so path length >= geodesic distance.)
  (ML-t)  the naive driven Margolus-Levitin form
              int_0^tau (<H(t)> - E0(t)) dt  >=  alpha(F(tau))      [alpha(0) = pi/2]
          E0(t) = ground energy of H(t).  Expected to FAIL (Hoernedal & Soennerborn,
          PRA 108, 052421 (2023); Okuyama-Takahashi-Ohzeki comment arXiv:1802.00995).
  (norm)  eigenvalue spread E_max(t) - E_min(t) <= Omega  =>  sigma_E <= Omega/2  =>
          t_perp >= pi/Omega.  Brachistochrone under this constraint.
  (trace) Carlini et al. constraint tr(H~^2)/2 = w^2 (H~ traceless)  =>  sigma_E <= w  =>
          t_perp >= pi/(2w).

Parts
  A  random piecewise-constant drives (exact within segments), d = 2,3,4,6
  A' random smooth drives (DOP853), d = 2,4
  B  adversarial Nelder-Mead on piecewise drives: minimise the MT-t ratio and the ML-t ratio
  C  brachistochrone: optimise piecewise drives under the norm / trace constraint
  D  tilted co-rotating field (Hoernedal-Soennerborn construction): MT saturated by a state
     that is NOT 50/50 in the instantaneous eigenbasis; ML-t ratio = tan(theta/2) -> 0
  E  commuting drives: ML-t holds (control)

Run: OMP_NUM_THREADS=1 .venv/bin/python experiments/k8/sa3_drive.py      (~2-3 min)
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq, minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "experiments" / "k4"))
from sa1_qsl import alpha_ml  # noqa: E402  (K4 tight ML function alpha(F); alpha(0) = pi/2)

HP = 0.5 * np.pi
FSTARS = [0.5, 0.1, 0.01, 0.001]
OUT = ROOT / "experiments" / "k8" / "sa3_drive_results.json"


# ----------------------------------------------------------------------------- helpers
def gue(d, rng):
    X = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    return (X + X.conj().T) / 2.0


def haar(d, rng):
    v = rng.normal(size=d) + 1j * rng.normal(size=d)
    return v / np.linalg.norm(v)


class PiecewiseDrive:
    """Exact evolution under H_k on [t_k, t_k + dt_k).  Within a segment the energy
    distribution is conserved, so sigma_E and <H>-E0 are constant there."""

    def __init__(self, Hs, dts, psi0):
        self.psi0 = psi0
        self.segs = []
        psi = psi0.copy()
        t0 = 0.0
        Is, Iml = 0.0, 0.0
        for H, dt in zip(Hs, dts):
            e, V = np.linalg.eigh(H)
            c = V.conj().T @ psi
            p = np.abs(c) ** 2
            Em = float(p @ e)
            sig = float(np.sqrt(max(p @ e ** 2 - Em ** 2, 0.0)))
            ml = Em - e[0]
            b = (psi0.conj() @ V) * c           # A(s) = sum_n b_n exp(-i e_n s)
            a = V.conj().T @ psi0               # psi0 in the segment eigenbasis
            self.segs.append(dict(t0=t0, dt=dt, e=e, b=b, a=a, c=c, sig=sig, ml=ml, Is0=Is, Iml0=Iml))
            psi = V @ (np.exp(-1j * e * dt) * c)
            t0 += dt
            Is += sig * dt
            Iml += ml * dt
        self.T = t0
        self.psiT = psi

    @staticmethod
    def _F(seg, s):
        A = np.exp(-1j * np.outer(np.atleast_1d(s), seg["e"])) @ seg["b"]
        return np.abs(A) ** 2

    def first_passage(self, Fstar, nper=48):
        """first time F <= Fstar; returns (tau, int sigma, int (<H>-E0)) or None."""
        for seg in self.segs:
            W = seg["e"][-1] - seg["e"][0]
            n = min(20001, max(8, int(np.ceil(seg["dt"] * W / (2 * np.pi) * nper)) + 1))
            s = np.linspace(0.0, seg["dt"], n)
            F = self._F(seg, s)
            idx = np.nonzero(F <= Fstar)[0]
            # also refine local minima close to the target (narrow dips)
            cand = []
            if len(F) >= 3:
                mid = F[1:-1]
                ismin = (mid <= F[:-2]) & (mid <= F[2:]) & (mid < Fstar + 0.05)
                cand = list(np.nonzero(ismin)[0] + 1)
            first = idx[0] if len(idx) else None
            hit = None
            for j in cand:
                if first is not None and j > first:
                    break
                from scipy.optimize import minimize_scalar
                r = minimize_scalar(lambda x: float(self._F(seg, x)[0]), bounds=(s[j - 1], s[j + 1]),
                                    method="bounded", options={"xatol": 1e-13})
                if r.fun <= Fstar:
                    hit = brentq(lambda x: float(self._F(seg, x)[0]) - Fstar, s[j - 1], r.x, xtol=1e-14)
                    break
            if hit is None and first is not None:
                if first == 0:
                    hit = 0.0
                else:
                    hit = brentq(lambda x: float(self._F(seg, x)[0]) - Fstar, s[first - 1], s[first],
                                 xtol=1e-14)
            if hit is not None:
                return seg["t0"] + hit, seg["Is0"] + seg["sig"] * hit, seg["Iml0"] + seg["ml"] * hit
        return None

    def every_time_margin(self, nper=48):
        """min over a fine time grid of [int sigma - arccos sqrt F] (must be >= 0) and the
        min of the ratio where F < 0.9."""
        worst, worst_ratio = np.inf, np.inf
        for seg in self.segs:
            W = seg["e"][-1] - seg["e"][0]
            n = min(20001, max(8, int(np.ceil(seg["dt"] * W / (2 * np.pi) * nper)) + 1))
            s = np.linspace(0.0, seg["dt"], n)
            # accurate Fubini-Study angle: L = atan2(|psi - A psi0|, |A|) (no arccos rounding near F = 1)
            Psi = np.exp(-1j * np.outer(s, seg["e"])) * seg["c"][None, :]
            A = Psi @ seg["a"].conj()
            perp = np.linalg.norm(Psi - A[:, None] * seg["a"][None, :], axis=1)
            L = np.arctan2(perp, np.abs(A))
            F = np.abs(A) ** 2
            I = seg["Is0"] + seg["sig"] * s
            worst = min(worst, float(np.min(I - L)))
            m = F < 0.9
            if np.any(m):
                worst_ratio = min(worst_ratio, float(np.min(I[m] / L[m])))
        return worst, worst_ratio


def random_piecewise(d, M, rng, Ttot=None):
    Hs = [gue(d, rng) for _ in range(M)]
    w = rng.exponential(size=M)
    Ttot = Ttot if Ttot is not None else 6.0
    dts = Ttot * w / w.sum()
    return Hs, dts


# ----------------------------------------------------------------------------- part A
def part_A(rng):
    print("=== A: random piecewise-constant drives (exact) ===")
    print("  ratios at first passage of F*: R_MT = int sigma / arccos sqrt F*;  R_ML = int(<H>-E0) / alpha(F*)")
    rows = []
    allMT = {f: [] for f in FSTARS}
    allML = {f: [] for f in FSTARS}
    worst_margin = np.inf
    worst_every_ratio = np.inf
    n_tot = 0
    for d in [2, 3, 4, 6]:
        for M in [1, 4, 16, 64]:
            n = 250
            rMT = {f: [] for f in FSTARS}
            rML = {f: [] for f in FSTARS}
            for _ in range(n):
                Hs, dts = random_piecewise(d, M, rng, Ttot=6.0 * np.sqrt(d))
                drv = PiecewiseDrive(Hs, dts, haar(d, rng))
                n_tot += 1
                wm, wr = drv.every_time_margin()
                worst_margin = min(worst_margin, wm)
                worst_every_ratio = min(worst_every_ratio, wr)
                for f in FSTARS:
                    fp = drv.first_passage(f)
                    if fp is None:
                        continue
                    tau, Is, Iml = fp
                    rMT[f].append(Is / np.arccos(np.sqrt(f)))
                    rML[f].append(Iml / alpha_ml(f))
            for f in FSTARS:
                allMT[f] += rMT[f]
                allML[f] += rML[f]
            row = dict(d=d, M=M, n=n)
            for f in FSTARS:
                a = np.array(rMT[f]); b = np.array(rML[f])
                row[f"F{f}"] = dict(reached=len(a),
                                    MT_min=float(a.min()) if len(a) else None,
                                    MT_med=float(np.median(a)) if len(a) else None,
                                    ML_min=float(b.min()) if len(b) else None,
                                    ML_viol=int(np.sum(b < 1.0)) if len(b) else 0)
            rows.append(row)
            print(f"  d={d} M={M:2d}: " + "  ".join(
                f"F*={f}: n={row[f'F{f}']['reached']:3d} MTmin={row[f'F{f}']['MT_min'] or float('nan'):.4f}"
                f" MLviol={row[f'F{f}']['ML_viol']:3d}" for f in [0.5, 0.01]))
    summ = {}
    for f in FSTARS:
        a = np.array(allMT[f]); b = np.array(allML[f])
        summ[str(f)] = dict(n=len(a), MT_min=float(a.min()), MT_median=float(np.median(a)),
                            MT_viol=int(np.sum(a < 1 - 1e-12)),
                            ML_min=float(b.min()), ML_median=float(np.median(b)),
                            ML_viol=int(np.sum(b < 1.0)), ML_viol_frac=float(np.mean(b < 1.0)))
        print(f"  pooled F*={f:6g}: n={len(a):5d}  MT min {a.min():.6f} median {np.median(a):.3f} viol "
              f"{summ[str(f)]['MT_viol']} | ML-t min {b.min():.4f} median {np.median(b):.3f} "
              f"viol {summ[str(f)]['ML_viol']} ({100 * summ[str(f)]['ML_viol_frac']:.1f}%)")
    print(f"  every-time check over {n_tot} drives: min(int sigma - arccos sqrt F) = {worst_margin:.2e} "
          f"(>= 0 required); min ratio where F<0.9: {worst_every_ratio:.6f}")
    return dict(rows=rows, pooled=summ, n_drives=n_tot, every_time_min_margin=worst_margin,
                every_time_min_ratio=worst_every_ratio), allMT, allML


# ----------------------------------------------------------------------------- part A'
def part_A2(rng):
    print("\n=== A': random smooth drives H(t) = H0 + sum_k sin(nu_k t + phi_k) V_k (DOP853) ===")
    out = []
    viol = 0
    mins = {f: np.inf for f in FSTARS}
    mlv = {f: 0 for f in FSTARS}
    cnt = {f: 0 for f in FSTARS}
    for d in [2, 4]:
        for _ in range(60):
            H0 = gue(d, rng)
            Vs = [gue(d, rng) for _ in range(3)]
            nus = rng.uniform(0.5, 6.0, size=3)
            phs = rng.uniform(0, 2 * np.pi, size=3)

            def Hof(t):
                return H0 + sum(np.sin(nu * t + ph) * V for nu, ph, V in zip(nus, phs, Vs))

            psi0 = haar(d, rng)
            T = 8.0
            sol = solve_ivp(lambda t, y: -1j * (Hof(t) @ y), (0, T), psi0.astype(complex),
                            method="DOP853", rtol=1e-11, atol=1e-13, dense_output=True)
            tg = np.linspace(0, T, 8001)
            Y = sol.sol(tg).T
            Y /= np.linalg.norm(Y, axis=1)[:, None]
            F = np.abs(Y @ psi0.conj()) ** 2
            sig = np.empty(len(tg)); ml = np.empty(len(tg))
            for i, (t, y) in enumerate(zip(tg, Y)):
                H = Hof(t)
                Hy = H @ y
                Em = float(np.real(y.conj() @ Hy))
                sig[i] = np.sqrt(max(float(np.real(Hy.conj() @ Hy)) - Em ** 2, 0.0))
                ml[i] = Em - np.linalg.eigvalsh(H)[0]
            dt = tg[1] - tg[0]
            Is = np.concatenate([[0], np.cumsum(0.5 * (sig[1:] + sig[:-1]) * dt)])
            Iml = np.concatenate([[0], np.cumsum(0.5 * (ml[1:] + ml[:-1]) * dt)])
            L = np.arccos(np.sqrt(np.clip(F, 0, 1)))
            if np.min(Is - L) < -1e-6:
                viol += 1
            for f in FSTARS:
                j = np.nonzero(F <= f)[0]
                if len(j) == 0:
                    continue
                j = j[0]
                # linear interpolation of the crossing
                w = (F[j - 1] - f) / (F[j - 1] - F[j])
                Isj = Is[j - 1] + w * (Is[j] - Is[j - 1])
                Imj = Iml[j - 1] + w * (Iml[j] - Iml[j - 1])
                mins[f] = min(mins[f], Isj / np.arccos(np.sqrt(f)))
                cnt[f] += 1
                if Imj / alpha_ml(f) < 1:
                    mlv[f] += 1
    for f in FSTARS:
        print(f"  F*={f:6g}: reached {cnt[f]:3d}/120, MT-t min ratio {mins[f]:.5f}, ML-t violations {mlv[f]}")
    print(f"  every-time MT-t violations (margin < -1e-6): {viol} of 120")
    return dict(n=120, MT_every_time_viol=viol,
                per_F={str(f): dict(reached=cnt[f], MT_min=mins[f], ML_viol=mlv[f]) for f in FSTARS})


# ----------------------------------------------------------------------------- part B
def herm_from_params(x, d, cap=None):
    if cap is not None:
        x = cap * np.tanh(np.asarray(x) / cap)      # bounded entries: |H_ij| <= cap (keeps grids finite)
    H = np.zeros((d, d), complex)
    iu = np.triu_indices(d, 1)
    k = 0
    H[np.diag_indices(d)] = x[k:k + d]; k += d
    m = len(iu[0])
    H[iu] = x[k:k + m] + 1j * x[k + m:k + 2 * m]
    H = H + np.triu(H, 1).conj().T
    return H


CAP = 40.0


def part_B(rng):
    print("\n=== B: adversarial search (Nelder-Mead over 4-segment drives, equal durations, T = 1;"
          f" matrix entries bounded by {CAP:g}) ===")
    res = {}
    for d in [2, 3]:
        npar = d * d
        M = 4
        psi0 = np.zeros(d, complex); psi0[0] = 1.0
        for target in [0.5, 0.01]:
            for which in ["MT", "ML"]:
                best = np.inf
                for start in range(8):
                    x0 = rng.normal(size=M * npar) * 3.0

                    def obj(x):
                        Hs = [herm_from_params(x[i * npar:(i + 1) * npar], d, cap=CAP) for i in range(M)]
                        drv = PiecewiseDrive(Hs, [0.25] * M, psi0)
                        fp = drv.first_passage(target)
                        if fp is None:
                            Fend = abs(psi0.conj() @ drv.psiT) ** 2
                            return 10.0 + Fend
                        tau, Is, Iml = fp
                        if which == "MT":
                            return Is / np.arccos(np.sqrt(target))
                        return Iml / alpha_ml(target)

                    r = minimize(obj, x0, method="Nelder-Mead",
                                 options=dict(maxiter=3000, maxfev=3000, xatol=1e-10, fatol=1e-12))
                    best = min(best, r.fun)
                res[f"d{d}_F{target}_{which}"] = float(best)
                print(f"  d={d} F*={target:5g} minimise {which}-t ratio: best = {best:.6f}")
    return res


# ----------------------------------------------------------------------------- part C
def unit_vec(a, b):
    return np.array([np.sin(a) * np.cos(b), np.sin(a) * np.sin(b), np.cos(a)])


SX = np.array([[0, 1], [1, 0]], complex)
SY = np.array([[0, -1j], [1j, 0]], complex)
SZ = np.array([[1, 0], [0, -1]], complex)


def part_C(rng):
    print("\n=== C: brachistochrone under a fixed spread (norm) or trace constraint ===")
    out = {}
    Om = 1.0
    # qubit, H_k = (Om/2) n_k . sigma  (eigenvalue spread exactly Om)
    psi0 = np.array([1, 0], complex)
    for M in [1, 8]:
        for Tfac in [0.5, 0.9, 1.0]:
            T = Tfac * np.pi / Om
            best = np.inf
            for start in range(12):
                x0 = rng.uniform(0, np.pi, size=2 * M)

                def obj(x):
                    U = np.eye(2, dtype=complex)
                    for k in range(M):
                        n = unit_vec(x[2 * k], x[2 * k + 1])
                        H = 0.5 * Om * (n[0] * SX + n[1] * SY + n[2] * SZ)
                        U = expm(-1j * H * T / M) @ U
                    return abs(psi0.conj() @ U @ psi0) ** 2

                r = minimize(obj, x0, method="Nelder-Mead", options=dict(maxiter=6000, xatol=1e-12, fatol=1e-15))
                best = min(best, r.fun)
            pred = np.cos(0.5 * Om * T) ** 2
            out[f"qubit_norm_M{M}_T{Tfac}"] = dict(Fmin=float(best), predicted=float(pred))
            print(f"  qubit, spread Om, M={M}, T = {Tfac:.1f} pi/Om: min F(T) = {best:.3e}  (static optimum "
                  f"cos^2(Om T/2) = {pred:.3e})")
    # d = 3, 4: eigenvalues in [-Om/2, Om/2] (norm) or traceless with tr H^2 / 2 = w^2 (Carlini)
    for d in [3, 4]:
        npar = d * d
        M = 4
        e0 = np.zeros(d, complex); e0[0] = 1
        for cons in ["norm", "trace"]:
            for Tfac in [0.9, 1.0]:
                # norm: t_perp = pi/Om ; trace: t_perp = pi/(2w) with w = 1
                T = Tfac * (np.pi / Om if cons == "norm" else np.pi / 2)
                best = np.inf
                for start in range(4):
                    x0 = rng.normal(size=M * npar)

                    def obj(x):
                        U = np.eye(d, dtype=complex)
                        for k in range(M):
                            A = herm_from_params(x[k * npar:(k + 1) * npar], d)
                            ev, V = np.linalg.eigh(A)
                            if cons == "norm":
                                lam = 0.5 * Om * np.tanh(ev)          # spread <= Om
                            else:
                                lam = ev - ev.mean()
                                nrm = np.sqrt(0.5 * np.sum(lam ** 2))
                                lam = lam / max(nrm, 1e-12)             # tr H^2 / 2 = 1
                            H = (V * lam) @ V.conj().T
                            U = expm(-1j * H * T / M) @ U
                        return abs(e0.conj() @ U @ e0) ** 2

                    r = minimize(obj, x0, method="BFGS", options=dict(maxiter=3000, gtol=1e-13))
                    best = min(best, r.fun)
                pred = np.cos(Tfac * np.pi / 2) ** 2
                out[f"d{d}_{cons}_T{Tfac}"] = dict(Fmin=float(best), predicted=float(pred))
                print(f"  d={d} {cons:5s} constraint, T = {Tfac:.1f} x t_perp: min F(T) = {best:.3e} "
                      f"(predicted cos^2({Tfac:.1f} pi/2) = {pred:.3e})")
    return out


# ----------------------------------------------------------------------------- part D
def part_D():
    print("\n=== D: tilted co-rotating field (Hoernedal-Soennerborn 2023 construction), <H - E0> = 1 ===")
    print("  H(t) = (w/2)(1 - b(t).sigma), b = cos(th) n(t) + sin(th) z,  n(t) on the equator co-rotating")
    rows = []
    for th in [np.pi / 2, np.pi / 4, np.pi / 8, np.pi / 16, np.pi / 32, np.pi / 64]:
        eps = 1.0
        w = 2 * eps / (1 - np.cos(th))
        Om_r = w * np.sin(th)          # angular speed of the Bloch vector (to be confirmed numerically)

        def H_of(t, sgn):
            ph = sgn * Om_r * t
            n = np.array([np.cos(ph), np.sin(ph), 0.0])
            b = np.cos(th) * n + np.array([0, 0, np.sin(th)])
            return 0.5 * w * (np.eye(2) - (b[0] * SX + b[1] * SY + b[2] * SZ))

        psi0 = np.array([1, 1], complex) / np.sqrt(2)   # Bloch vector +x
        # find the co-rotation sense that keeps the state locked to n(t)
        best = None
        for sgn in [+1, -1]:
            tq = 0.1 / Om_r
            s = solve_ivp(lambda t, y: -1j * (H_of(t, sgn) @ y), (0, tq), psi0, method="DOP853",
                          rtol=1e-12, atol=1e-14)
            y = s.y[:, -1]
            nx = 2 * np.real(np.conj(y[0]) * y[1]); ny = 2 * np.imag(np.conj(y[0]) * y[1])
            err = np.hypot(nx - np.cos(sgn * Om_r * tq), ny - np.sin(sgn * Om_r * tq))
            if best is None or err < best[1]:
                best = (sgn, err)
        sgn = best[0]
        tpred = np.pi / Om_r
        T = 1.3 * tpred
        sol = solve_ivp(lambda t, y: -1j * (H_of(t, sgn) @ y), (0, T), psi0, method="DOP853",
                        rtol=1e-12, atol=1e-14, dense_output=True)
        tg = np.linspace(0, T, 20001)
        Y = sol.sol(tg).T
        Y /= np.linalg.norm(Y, axis=1)[:, None]
        F = np.abs(Y @ psi0.conj()) ** 2
        sig = np.empty(len(tg)); ml = np.empty(len(tg))
        for i, (t, y) in enumerate(zip(tg, Y)):
            H = H_of(t, sgn)
            Hy = H @ y
            Em = float(np.real(y.conj() @ Hy))
            sig[i] = np.sqrt(max(float(np.real(Hy.conj() @ Hy)) - Em ** 2, 0.0))
            ml[i] = Em - np.linalg.eigvalsh(H)[0]
        j = int(np.argmin(F))
        Ff = lambda t: abs(psi0.conj() @ (sol.sol(t) / np.linalg.norm(sol.sol(t)))) ** 2  # noqa: E731
        from scipy.optimize import minimize_scalar
        r = minimize_scalar(Ff, bounds=(tg[max(j - 1, 0)], tg[min(j + 1, len(tg) - 1)]), method="bounded",
                            options={"xatol": 1e-14})
        tperp, Fmin = r.x, r.fun
        m = tg <= tperp
        Is = np.trapezoid(sig[m], tg[m]) + sig[m][-1] * (tperp - tg[m][-1])
        Im = np.trapezoid(ml[m], tg[m]) + ml[m][-1] * (tperp - tg[m][-1])
        row = dict(theta_over_pi=th / np.pi, w=w, t_perp=tperp, t_perp_pred=tpred, F_min=Fmin,
                   sigma_mean=float(sig[m].mean()), sigma_pred=eps / np.tan(th / 2),
                   ml_mean=float(ml[m].mean()),
                   MT_ratio=Is / HP, ML_ratio=Im / HP, ML_ratio_pred=float(np.tan(th / 2)),
                   norm_ratio=tperp * w / np.pi, norm_ratio_pred=1 / np.sin(th),
                   weight_upper=float(np.sin(th / 2) ** 2))
        rows.append(row)
        print(f"  th={th / np.pi:.4f}pi  w={w:9.3f}  t_perp={tperp:.6f} (pred {tpred:.6f})  F_min={Fmin:.1e}  "
              f"int sigma/(pi/2)={row['MT_ratio']:.6f}  int<H-E0>/(pi/2)={row['ML_ratio']:.6f} "
              f"(tan(th/2)={row['ML_ratio_pred']:.6f})  t_perp*w/pi={row['norm_ratio']:.4f}  "
              f"instantaneous excited weight={row['weight_upper']:.4f}")
    return rows


# ----------------------------------------------------------------------------- part E
def part_E(rng):
    print("\n=== E: commuting drives H(t) = sum_k f_k(t) D_k, D_k diagonal (control: ML-t should hold) ===")
    viol = {f: 0 for f in FSTARS}
    mins = {f: np.inf for f in FSTARS}
    n = 0
    for d in [2, 3, 5]:
        for _ in range(200):
            Ds = [np.diag(rng.normal(size=d)) for _ in range(3)]
            M = 16
            fk = rng.normal(size=(M, 3))
            Hs = [sum(f * D for f, D in zip(row, Ds)) for row in fk]
            dts = rng.exponential(size=M); dts *= 8.0 / dts.sum()
            drv = PiecewiseDrive(Hs, dts, haar(d, rng))
            n += 1
            for f in FSTARS:
                fp = drv.first_passage(f)
                if fp is None:
                    continue
                r = fp[2] / alpha_ml(f)
                mins[f] = min(mins[f], r)
                viol[f] += int(r < 1 - 1e-9)
    for f in FSTARS:
        print(f"  F*={f:6g}: ML-t min ratio {mins[f]:.4f}, violations {viol[f]} (of {n} drives)")
    return {str(f): dict(ML_min=mins[f], viol=viol[f]) for f in FSTARS}


def figure(figA, figD):
    import matplotlib.pyplot as plt
    from common import SERIES, save, style
    style()
    allMT, allML = figA
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))
    for k, f in enumerate([0.5, 0.01]):
        a = np.sort(np.array(allMT[f])); b = np.sort(np.array(allML[f]))
        ax[0].plot(a, np.arange(1, len(a) + 1) / len(a), color=SERIES[0], ls=["-", "--"][k],
                   label=f"time-dependent MT, F* = {f:g}  (min {a.min():.6f})")
        ax[0].plot(b, np.arange(1, len(b) + 1) / len(b), color=SERIES[1], ls=["-", "--"][k],
                   label=f"naive driven ML, F* = {f:g}  ({100 * np.mean(b < 1):.1f}% below 1)")
    ax[0].axvline(1.0, color="#191919", lw=1)
    ax[0].set_xscale("log")
    ax[0].set_xlim(0.3, 100)
    ax[0].set_xlabel("ratio  (energy × time actually used) / (bound)   at the first passage of F*")
    ax[0].set_ylabel("fraction of 4,000 random drives")
    ax[0].set_title("Random drives H(t), d = 2…6")
    ax[0].legend(fontsize=7, loc="lower right")
    th = np.array([r["theta_over_pi"] for r in figD])
    ax[1].plot(th, [r["MT_ratio"] for r in figD], "o-", color=SERIES[0],
               label="∫σ_E dt / (π/2): spread held fixed → exactly 1")
    ax[1].plot(th, [r["ML_ratio"] for r in figD], "s-", color=SERIES[1],
               label="∫⟨H−E₀⟩dt / (π/2) = tan(θ/2) → 0")
    ax[1].plot(th, [r["norm_ratio"] for r in figD], "^-", color=SERIES[2],
               label="t⊥·Ω / π (eigenvalue spread Ω held fixed) = 1/sin θ")
    ax[1].axhline(1.0, color="#191919", lw=1)
    ax[1].set_xscale("log"); ax[1].set_yscale("log")
    from matplotlib.ticker import NullFormatter
    ax[1].xaxis.set_minor_formatter(NullFormatter())
    ax[1].set_xticks(th)
    ax[1].set_xticklabels([f"1/{int(round(1 / x))}" for x in th])
    ax[1].set_xlabel("tilt θ/π of the co-rotating field from the state")
    ax[1].set_ylabel("price actually paid / static price")
    ax[1].set_title("Tilted co-rotating field: which price is beaten?")
    ax[1].legend(fontsize=7, loc="lower right")
    save(fig, "k8/sa3_drive.png")


if __name__ == "__main__":
    # usage: sa3_drive.py [A|A2|B|C|D|E ...]   (default: all parts; each part writes its own json)
    import functools
    print = functools.partial(print, flush=True)  # noqa: A001
    parts = sys.argv[1:] or ["A", "A2", "B", "C", "D", "E"]
    for part in parts:
        t0 = time.time()
        rng = np.random.default_rng({"A": 1, "A2": 2, "B": 3, "C": 4, "D": 5, "E": 6}[part] + 20261130)
        if part == "A":
            res, allMT, allML = part_A(rng)
            np.savez(ROOT / "experiments" / "k8" / "sa3_drive_ratios.npz",
                     **{f"MT_{f}": np.array(allMT[f]) for f in FSTARS},
                     **{f"ML_{f}": np.array(allML[f]) for f in FSTARS})
        else:
            res = dict(A2=part_A2, B=part_B, C=part_C, E=part_E)[part](rng) if part != "D" else part_D()
        out = OUT.with_name(f"sa3_drive_{part}.json")
        out.write_text(json.dumps(res, indent=1, default=float))
        print(f"  part {part}: results -> {out.name}, runtime {time.time() - t0:.1f} s")
        if part == "A":
            figA = (allMT, allML)
        if part == "D":
            figD = res
    if "A" in parts and "D" in parts:
        figure(figA, figD)
