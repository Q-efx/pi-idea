"""K8.sa3 / C1 (memory): a qubit coupled to a Lorentzian (non-Markovian) reservoir.
Damped Jaynes-Cummings model (RWA), T = 0, one excitation.

hbar = 1.  Interaction picture at the qubit frequency w0 unless stated.

Model
  Lorentzian spectral density, centred at the qubit frequency + Delta, half-width lam,
  total coupling g^2 = int J(w) dw:
      J(w) = (g^2/pi) * lam / ((w - Delta)^2 + lam^2)       (Breuer-Petruccione's gamma0 = 2 g^2/lam)
  Bath correlation C(t) = g^2 exp(-i Delta t - lam |t|).
  Excited amplitude c_e(t) = G(t) c_e(0);  G solves G'' + (lam + i Delta) G' + g^2 G = 0, G(0)=1, G'(0)=0.
  Markovian/non-Markovian border (Deffner-Lutz; Breuer-Petruccione): gamma0 = lam/2  <=>  g = lam/2.

Three independent computations of G(t)
  (1) analytic roots of s^2 + (lam + i Delta) s + g^2 = 0
  (2) pseudomode (Garraway 1997): qubit + one mode, H = g(s+ a + s- a^+) + Delta a^+a, Lindblad sqrt(2 lam) a
      (qutip mesolve)
  (3) the TOTAL closed system: qubit + N discrete bath modes, single-excitation sector, exact eigh.
      Quadrature w_k = Delta + lam tan(u_k), u_k uniform  =>  all couplings equal, g_k = g/sqrt(N),
      sum g_k^2 = g^2 exactly (no tail truncation).  Recurrence time ~ 2N/lam.

Bounds tested
  * total system MT:  sigma_tot * t >= arccos |<Psi0|Psi_t>|, sigma_tot = g for the start |e,vac>
  * total system ML:  <H - E_min> t >= ... (E_min = lowest occupied level of the discrete model)
  * reduced qubit Bures speed v_B(t) = sqrt(F_Q,red)/2 <= sigma_tot (QFI monotonicity under the partial trace)
  * Deffner-Lutz (PRL 111, 010402 (2013), Eq. 16, 20) on the REDUCED qubit:
        tau_QSL / tau = sin^2 L(tau) / int_0^tau ||rho_dot|| dt     (op, HS, trace norms)
Run: OMP_NUM_THREADS=1 .venv/bin/python experiments/k8/sa3_memory.py     (~1-2 min)
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import qutip as qt
from scipy.optimize import brentq, minimize_scalar

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
import matplotlib.pyplot as plt  # noqa: E402

from common import SERIES, save, style  # noqa: E402

HP = 0.5 * np.pi
OUT = ROOT / "experiments" / "k8" / "sa3_memory_results.json"
OPTS = {"atol": 1e-12, "rtol": 1e-10, "nsteps": 200000}


# ----------------------------------------------------------------------------- analytic G
def G_analytic(t, g, lam, Delta=0.0):
    t = np.asarray(t, dtype=float)
    b = lam + 1j * Delta
    disc = np.sqrt(b * b - 4 * g * g + 0j)
    s1, s2 = (-b + disc) / 2, (-b - disc) / 2
    if abs(s1 - s2) < 1e-12:            # critical damping
        return np.exp(s1 * t) * (1 - s1 * t)
    return (s1 * np.exp(s2 * t) - s2 * np.exp(s1 * t)) / (s1 - s2)


def t1_formula(g, lam):
    """first zero of G at resonance (exists iff g > lam/2)."""
    x = lam / (2 * g)
    if x >= 1:
        return None
    return (HP + np.arcsin(x)) / (g * np.sqrt(1 - x * x))


def first_zero_numeric(g, lam, tmax):
    t = np.linspace(0, tmax, 200001)
    Gt = G_analytic(t, g, lam).real
    idx = np.nonzero(np.sign(Gt[1:]) != np.sign(Gt[:-1]))[0]
    if len(idx) == 0:
        return None
    j = idx[0]
    return brentq(lambda s: G_analytic(s, g, lam).real, t[j], t[j + 1], xtol=1e-15)


# ----------------------------------------------------------------------------- discrete bath
class DiscreteBath:
    def __init__(self, g, lam, N, Delta=0.0):
        u = -HP + (np.arange(N) + 0.5) * np.pi / N
        self.wk = Delta + lam * np.tan(u)
        self.gk = np.full(N, g / np.sqrt(N))
        H = np.zeros((N + 1, N + 1))
        H[0, 1:] = self.gk
        H[1:, 0] = self.gk
        H[np.arange(1, N + 1), np.arange(1, N + 1)] = self.wk
        self.E, V = np.linalg.eigh(H)
        self.w = V[0, :] ** 2            # weights of |e,vac> on the eigenstates
        self.sigma = np.sqrt(self.w @ self.E ** 2 - (self.w @ self.E) ** 2)
        self.Emean = self.w @ self.E
        occ = self.w > 1e-14
        self.Emin_occ = self.E[occ].min()

    def ce(self, t):
        t = np.atleast_1d(t)
        out = np.empty(len(t), complex)
        for i0 in range(0, len(t), 2000):
            tt = t[i0:i0 + 2000]
            out[i0:i0 + 2000] = np.exp(-1j * np.outer(tt, self.E)) @ self.w
        return out


# ----------------------------------------------------------------------------- pseudomode
def pseudomode_Pe(g, lam, t, Delta=0.0, ncut=4):
    a = qt.tensor(qt.qeye(2), qt.destroy(ncut))
    sm = qt.tensor(qt.sigmam(), qt.qeye(ncut))   # qutip: basis(2,0) = excited (sigma_z = +1)
    H = g * (sm.dag() * a + sm * a.dag()) + Delta * a.dag() * a
    psi0 = qt.tensor(qt.basis(2, 0), qt.basis(ncut, 0))
    res = qt.mesolve(H, qt.ket2dm(psi0), t, [np.sqrt(2 * lam) * a], e_ops=[sm.dag() * sm], options=OPTS)
    return np.real(np.array(res.expect[0]))


# ----------------------------------------------------------------------------- parts
def part_validate():
    print("=== 1. three independent computations of P_e(t) = |G(t)|^2 (start |e>, resonance) ===")
    rows = []
    g = 1.0
    t = np.linspace(0, 12, 2401)
    for lam in [0.0, 0.5, 1.0, 1.6, 3.0]:
        Pa = np.abs(G_analytic(t, g, lam)) ** 2
        bath = DiscreteBath(g, lam if lam > 0 else 1e-9, 3000) if lam > 0 else None
        Pp = pseudomode_Pe(g, lam, t)
        dpm = float(np.max(np.abs(Pp - Pa)))
        if bath is not None:
            Pb = np.abs(bath.ce(t)) ** 2
            dba = float(np.max(np.abs(Pb - Pa)))
            sig = float(bath.sigma)
            imag = float(np.max(np.abs(bath.ce(t).imag)))
        else:
            dba, sig, imag = float("nan"), float("nan"), float("nan")
        rows.append(dict(lam=lam, max_dev_pseudomode=dpm, max_dev_discrete=dba, sigma_tot_discrete=sig,
                         max_imag_ce_discrete=imag))
        print(f"  g=1 lam={lam:3.1f}: max|P_pseudo - P_analytic| = {dpm:.1e}; max|P_bath(N=3000) - P_analytic|"
              f" = {dba:.1e}; sigma_tot(bath) = {sig:.12f}; max|Im c_e| (bath) = {imag:.1e}")
    return rows


def part_zeros():
    print("\n=== 2. exact orthogonality (P_e = 0) vs memory: first zero t1, compared with the total-system MT "
          "time pi/(2 sigma_tot) = pi/(2g) ===")
    print("  (discrete bath: c_e(t) is REAL by spectral symmetry, so its zeros are exact sign changes; 'dev' ="
          " max|c_e - G| on [0, t_zero], 'env' = |G| scale e^{-lam t/2} at the zero; reliable if env >> dev)")
    g = 1.0
    rows = []
    for x in [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0, 1.2, 2.0]:
        lam = 2 * g * x
        tf = t1_formula(g, lam)
        tn = (first_zero_numeric(g, lam, 200.0) if lam > 0 else HP / g) if tf is not None else None
        row = dict(x=x, lam=lam, t1_formula=tf, t1_numeric=tn,
                   ratio_to_MT=(tf * g / HP if tf is not None else None),
                   ratio_pred=((1 + 2 / np.pi * np.arcsin(x)) / np.sqrt(1 - x * x) if x < 1 else None))
        if x >= 1:
            tt = np.linspace(0, 60, 60001)
            P = np.abs(G_analytic(tt, g, lam)) ** 2
            row["continuum_monotone"] = bool(np.all(np.diff(P) <= 1e-15))
            row["continuum_P_at_60"] = float(P[-1])
        if lam > 0:
            bath = DiscreteBath(g, lam, 3000)
            tt = np.linspace(0, 200, 200001)
            ce = bath.ce(tt).real
            idx = np.nonzero(np.sign(ce[1:]) != np.sign(ce[:-1]))[0]
            if len(idx):
                j = idx[0]
                tb = brentq(lambda s_: bath.ce(s_)[0].real, tt[j], tt[j + 1], xtol=1e-14)
                m = tt <= tb
                dev = float(np.max(np.abs(ce[m] - G_analytic(tt[m], g, lam).real)))
                env = float(np.exp(-lam * tb / 2))
                row.update(t1_bath=tb, bath_dev=dev, bath_env=env, bath_reliable=bool(env > 100 * dev))
        rows.append(row)
        if tf is None:
            print(f"  x=lam/2g={x:4.2f}: continuum: NO zero (P_e monotone: {row['continuum_monotone']}, "
                  f"P_e(60/g) = {row['continuum_P_at_60']:.1e});  discrete bath first zero at t = "
                  f"{row.get('t1_bath', float('nan')):.3f} where env = {row.get('bath_env', float('nan')):.1e} vs dev "
                  f"{row.get('bath_dev', float('nan')):.1e} -> reliable: {row.get('bath_reliable')}")
        else:
            tbs = (f"bath {row['t1_bath']:.10f} (env {row['bath_env']:.1e}, dev {row['bath_dev']:.1e}, reliable "
                   f"{row['bath_reliable']})") if "t1_bath" in row else "bath -"
            print(f"  x={x:4.2f}: t1 formula {tf:.10f}, root {tn:.10f}, {tbs};  t1/(pi/2g) = {row['ratio_to_MT']:.6f}")
    return rows


def part_total_bounds():
    print("\n=== 3. total-system bounds on the discrete model (qubit + 3000 modes), start |e,vac> ===")
    g = 1.0
    rows = []
    for lam in [0.2, 1.0, 1.8, 4.0]:
        bath = DiscreteBath(g, lam, 3000)
        t = np.linspace(0, 40, 40001)
        ce = bath.ce(t)
        # 1 - |c_e|^2 without cancellation: c_e = 1 - D, D = sum_n w_n (1 - e^{-i E_n t})
        D = np.concatenate([(1 - np.exp(-1j * np.outer(tc, bath.E))) @ bath.w for tc in np.array_split(t, 20)])
        one_minus_F = np.clip(2 * D.real - np.abs(D) ** 2, 0, 1)
        L = np.arctan2(np.sqrt(one_minus_F), np.abs(ce))
        margin = float(np.min(bath.sigma * t - L))
        m = np.abs(ce) ** 2 < 0.9
        ratio = float(np.min(bath.sigma * t[m] / L[m])) if np.any(m) else float("nan")
        mlE = bath.Emean - bath.Emin_occ
        # reduced-qubit Bures speed vs total sigma
        p = np.abs(ce) ** 2
        dp = np.gradient(p, t)
        with np.errstate(divide="ignore", invalid="ignore"):
            vB = np.abs(dp) / (2 * np.sqrt(np.clip(p * one_minus_F, 1e-300, None)))
        ok = (p > 1e-6) & (p < 1 - 1e-6)
        vmax = float(np.max(vB[ok]) / bath.sigma)
        rows.append(dict(lam=lam, sigma_tot=float(bath.sigma), MT_min_margin=margin, MT_min_ratio_F_lt_0p9=ratio,
                         ML_E_above_Emin=float(mlE), vB_max_over_sigma=vmax))
        print(f"  lam={lam:3.1f}: sigma_tot = {bath.sigma:.10f}; min_t(sigma t - arccos|c_e|) = {margin:.2e};"
              f" min ratio (F<0.9) = {ratio:.6f}; <E - E_min(occ)> = {mlE:.1f} (ML time {HP / mlE:.2e});"
              f" max_t v_Bures(qubit)/sigma_tot = {vmax:.6f}")
    return rows


def part_other_starts():
    print("\n=== 4. other starts, detuning, counter-rotating terms ===")
    out = {}
    g, lam = 1.0, 0.4
    # (a) start cos(a)|e> + sin(a)|g>, qubit frequency w0 in the lab frame: F = <psi0|rho|psi0>
    w0 = 20.0
    t = np.linspace(0, 30, 300001)
    G = G_analytic(t, g, lam) * np.exp(-1j * w0 * t)   # lab-frame excited amplitude factor
    res = []
    for a in [0.0, 0.05, 0.2, np.pi / 4, 1.2, np.pi / 2 - 0.01]:
        c, s = np.cos(a), np.sin(a)
        pe = c * c * np.abs(G) ** 2
        coh = c * s * G                       # <e|rho|g>
        F = c * c * pe + s * s * (1 - pe) + 2 * c * s * np.real(coh)
        j = int(np.argmin(F))
        res.append(dict(a=a, Fmin=float(F[j]), t_at=float(t[j])))
        print(f"  start cos(a)|e>+sin(a)|g>, a={a:.3f}: min_t F_red = {F[j]:.3e} at t = {t[j]:.3f}"
              f"  (value at a zero of G: F = s^2 = {s ** 2:.3e}; for a = pi/4 the envelope is (1-|G|)/2)")
    tq = np.pi / w0
    nm = (1 - abs(G_analytic(tq, g, lam))) / 2
    mk = (1 - np.exp(-(2 * g * g / lam) * tq / 2)) / 2
    print(f"  |+> start, t = pi/w0: residual F = (1-|G|)/2 = {nm:.4e} (memory, lam={lam}) vs {mk:.4e} for Markovian "
          f"amplitude damping with the same gamma0 = 2g^2/lam = {2 * g * g / lam:.1f}; Zeno estimate (g pi/w0)^2/4 = "
          f"{(g * np.pi / w0) ** 2 / 4:.4e}")
    out["starts"] = res
    out["plus_residual"] = dict(memory=float(nm), markov_same_gamma0=float(mk), zeno_estimate=(g * np.pi / w0) ** 2 / 4)
    # (b) detuning
    det = []
    t = np.linspace(0, 40, 400001)
    for D in [0.0, 0.01, 0.03, 0.1, 0.3, 1.0]:
        for lam_ in [0.0, 0.4]:
            P = np.abs(G_analytic(t, g, lam_, D)) ** 2
            # first local minimum
            d = np.diff(P)
            idx = np.nonzero((d[:-1] < 0) & (d[1:] >= 0))[0]
            j = idx[0] + 1 if len(idx) else int(np.argmin(P))
            r = minimize_scalar(lambda s: abs(G_analytic(s, g, lam_, D)) ** 2, bounds=(t[j - 1], t[j + 1]),
                                method="bounded", options={"xatol": 1e-14})
            pred = D * D / (D * D + 4 * g * g) if lam_ == 0 else None
            det.append(dict(Delta=D, lam=lam_, Pmin_first_dip=float(r.fun), t_dip=float(r.x), closed_pred=pred))
            ps = f"(closed-JC formula D^2/(D^2+4g^2) = {pred:.3e})" if pred is not None else ""
            print(f"  detuning D={D:5.2f}, lam={lam_:.1f}: first-dip min P_e = {r.fun:.3e} at t = {r.x:.4f} {ps}")
    out["detuning"] = det
    # (c) counter-rotating (Rabi) coupling, pseudomode in the lab frame, w0 = wc = 1
    rabi = []
    for gg in [0.01, 0.03, 0.1, 0.3]:
        for lam_rel in [0.0, 0.2]:
            ncut = 8 if gg < 0.2 else 20
            a = qt.tensor(qt.qeye(2), qt.destroy(ncut))
            sm = qt.tensor(qt.sigmam(), qt.qeye(ncut))
            H = 1.0 * sm.dag() * sm + 1.0 * a.dag() * a + gg * (sm + sm.dag()) * (a + a.dag())
            Hrwa = 1.0 * sm.dag() * sm + 1.0 * a.dag() * a + gg * (sm.dag() * a + sm * a.dag())
            lam_ = lam_rel * gg
            cops = [np.sqrt(2 * lam_) * a] if lam_ > 0 else []
            tz = t1_formula(gg, lam_) if lam_ > 0 else HP / gg
            T = 1.6 * tz
            tt = np.linspace(0, T, int(T / 0.01) + 1)
            psi0 = qt.ket2dm(qt.tensor(qt.basis(2, 0), qt.basis(ncut, 0)))
            out_pe = []
            for HH in [H, Hrwa]:
                r = qt.mesolve(HH, psi0, tt, cops, e_ops=[sm.dag() * sm], options=OPTS)
                out_pe.append(np.real(np.array(r.expect[0])))
            Pn, Pr = out_pe
            win = (tt > 0.5 * tz) & (tt < 1.5 * tz)
            jn = np.nonzero(win)[0][np.argmin(Pn[win])]
            jr = np.nonzero(win)[0][np.argmin(Pr[win])]
            rabi.append(dict(g=gg, lam=lam_, Pmin_nonRWA=float(Pn[jn]), t_nonRWA=float(tt[jn]),
                             Pmin_RWA=float(Pr[jr]), t_RWA=float(tt[jr]), t1_RWA_formula=tz,
                             Pmin_over_g2=float(Pn[jn] / gg ** 2)))
            print(f"  Rabi coupling g/w0={gg:4.2f}, lam={lam_:.3f}: min P_e near t1: non-RWA {Pn[jn]:.3e} "
                  f"(/(g/w0)^2 = {Pn[jn] / gg ** 2:.3f}) vs RWA {Pr[jr]:.1e} (grid dt 0.01)")
    out["rabi"] = rabi
    return out


def dl_ratio(g, lam, tau, n=200001):
    """Deffner-Lutz op/HS/trace-norm ratios on the reduced qubit, start |e>.
    rho = diag(p, 1-p) (interaction picture; the lab-frame phase does not enter for this start)."""
    t = np.linspace(0, tau, n)
    p = np.abs(G_analytic(t, g, lam)) ** 2
    dp = np.gradient(p, t)
    I = np.trapezoid(np.abs(dp), t)
    s2 = 1 - p[-1]
    return s2 / I, s2 / (np.sqrt(2) * I), s2 / (2 * I)


def part_dl():
    print("\n=== 5. Deffner-Lutz 'speed-up' on the reduced qubit (their setting: lam = 50, tau = 1, gamma0 varied) ===")
    lam, tau = 50.0, 1.0
    rows = []
    # gamma0 at which the first zero t1 equals tau
    gstar = brentq(lambda gg: t1_formula(gg, lam) - tau, lam / 2 * (1 + 1e-9), 10 * lam)
    g0star = 2 * gstar ** 2 / lam
    print(f"  predicted onset (t1 = tau): gamma0* = {g0star:.4f}  (Markov border gamma0 = lam/2 = {lam / 2})")
    for gamma0 in [1, 5, 10, 20, 24, 25, 25.2, 25.3, 25.35, 25.4, 25.5, 26, 30, 40, 60, 100, 200, 400]:
        g = np.sqrt(gamma0 * lam / 2)
        rop, rhs, rtr = dl_ratio(g, lam, tau)
        t1 = t1_formula(g, lam)
        rows.append(dict(gamma0=gamma0, g=g, t1=t1, op=rop, hs=rhs, tr=rtr))
        t1s = f"{t1:.4f}" if t1 is not None else "  -   "
        print(f"  gamma0={gamma0:6.2f}  t1={t1s}  tau_QSL/tau: op {rop:.6f}  HS {rhs:.6f}  tr {rtr:.6f}")
    # every-tau check: op ratio == 1 for tau <= t1
    g = 2.0; lam2 = 1.0
    t1 = t1_formula(g, lam2)
    taus = np.linspace(0.05, 3 * t1, 60)
    r = np.array([dl_ratio(g, lam2, ta, 40001)[0] for ta in taus])
    before = r[taus <= t1]
    after = r[taus > t1 * 1.001]
    print(f"  g=2, lam=1 (t1={t1:.4f}): op ratio for tau<=t1: min {before.min():.6f} max {before.max():.6f};"
          f" after t1: min {after.min():.4f}")
    return dict(lam=lam, tau=tau, gamma0_onset=g0star, rows=rows,
                every_tau=dict(g=g, lam=lam2, t1=t1, before_min=float(before.min()), before_max=float(before.max()),
                               after_min=float(after.min())),
                curve=dict(taus=taus.tolist(), op=r.tolist()))


def part_fixed():
    print("\n=== 6. what is held fixed: (a) fixed total coupling g (sigma_tot), (b) fixed Markov rate gamma0 ===")
    out = {}
    g = 1.0
    t = np.linspace(0, 40, 400001)
    resa = []
    for lam in [0.0, 0.5, 1.0, 1.5, 1.9, 4.0, 20.0]:
        P = np.abs(G_analytic(t, g, lam)) ** 2
        row = dict(lam=lam, gamma0=(2 * g * g / lam if lam > 0 else None))
        for Fs in [0.5, 0.1, 0.01]:
            j = np.nonzero(P <= Fs)[0]
            row[f"t_{Fs}"] = float(t[j[0]]) if len(j) else None
        row["t1"] = t1_formula(g, lam) if lam > 0 else HP / g
        resa.append(row)
        print(f"  (a) g=1, lam={lam:4.1f}: t(F=0.5)={row['t_0.5']}, t(F=0.1)={row['t_0.1']}, t(F=0.01)={row['t_0.01']},"
              f" t1={row['t1']}")
    out["fixed_g"] = resa
    resb = []
    gamma0 = 1.0
    for lam in [np.inf, 10.0, 3.0, 1.0, 0.5, 0.3, 0.1]:
        if np.isinf(lam):
            P = np.exp(-gamma0 * t)
            g = None
        else:
            g = np.sqrt(gamma0 * lam / 2)
            P = np.abs(G_analytic(t, g, lam)) ** 2
        row = dict(lam=lam, g=g)
        for Fs in [0.5, 0.1, 0.01]:
            j = np.nonzero(P <= Fs)[0]
            row[f"t_{Fs}"] = float(t[j[0]]) if len(j) else None
        row["t1"] = (t1_formula(g, lam) if g is not None else None)
        row["MT_time"] = (HP / g if g is not None else 0.0)
        resb.append(row)
        print(f"  (b) gamma0=1, lam={lam}: t(F=0.5)={row['t_0.5']}, t(F=0.1)={row['t_0.1']}, "
              f"t(F=0.01)={row['t_0.01']}, t1={row['t1']}, total MT pi/2g={row['MT_time']}")
    out["fixed_gamma0"] = resb
    return out


def figures(zeros, dl):
    style()
    g = 1.0
    # --- figure 1: P_e(t) and t1 vs memory
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    t = np.linspace(0, 10, 2001)
    for k, lam in enumerate([0.0, 0.5, 1.6, 2.0, 4.0]):
        lab = {0.0: "λ = 0 (closed vacuum Rabi)", 2.0: "λ = 2g (border, γ₀ = λ/2)", 4.0: "λ = 4g (Markovian side)"}
        P = np.abs(G_analytic(t, g, lam)) ** 2
        ax[0].plot(t, P, color=SERIES[k], label=lab.get(lam, f"λ = {lam:g}g (memory)"))
    bath = DiscreteBath(g, 0.5, 3000)
    ts = np.linspace(0, 10, 41)
    ax[0].plot(ts, np.abs(bath.ce(ts)) ** 2, "o", ms=3.5, mfc="none", color=SERIES[1],
               label="λ = 0.5g: exact qubit + 3000 modes")
    ax[0].axvline(HP / g, color="#666666", ls=":", lw=1.2, label="total-system MT time π/(2g)")
    ax[0].set_xlabel("time  t·g   (g = total coupling = energy spread of qubit + bath)")
    ax[0].set_ylabel("overlap with the start  F = P_e(t)")
    ax[0].set_title("Qubit + Lorentzian bath, start |e⟩")
    ax[0].legend(loc="upper right", fontsize=7)
    xs = np.linspace(0, 0.995, 400)
    ax[1].plot(xs, (1 + 2 / np.pi * np.arcsin(xs)) / np.sqrt(1 - xs ** 2), color=SERIES[0],
               label="first exact zero t₁ (analytic)")
    xb = [r["x"] for r in zeros if r.get("bath_reliable") and r["t1_formula"] is not None]
    yb = [r["t1_bath"] * g / HP for r in zeros if r.get("bath_reliable") and r["t1_formula"] is not None]
    ax[1].plot(xb, yb, "o", mfc="none", color=SERIES[1], label="exact qubit + 3000 modes")
    ax[1].axhline(1.0, color=SERIES[3], lw=1.4, label="total-system price π/(2g) (MT)")
    ax[1].axvspan(1.0, 1.3, color="#e7e7e7")
    ax[1].text(1.02, 3.0, "Markovian side:\nnever exactly\northogonal", fontsize=7.5, color="#666666")
    ax[1].set_xlim(0, 1.3)
    ax[1].set_ylim(0, 8)
    ax[1].set_xlabel("bath width relative to coupling  x = λ/(2g)   (small x = long memory)")
    ax[1].set_ylabel("t₁ / (π/(2g))")
    ax[1].set_title("First exact 100% point vs memory (fixed g)")
    ax[1].legend(loc="upper left", fontsize=7.5)
    save(fig, "k8/sa3_memory.png")
    # --- figure 2: Deffner-Lutz ratio
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.0))
    lam, tau = dl["lam"], dl["tau"]
    gs = np.linspace(1, 400, 800)
    rr = []
    for gamma0 in gs:
        gg = np.sqrt(gamma0 * lam / 2)
        rr.append(dl_ratio(gg, lam, tau, 40001))
    rr = np.array(rr)
    ax[0].plot(gs, rr[:, 0], color=SERIES[0], label="operator norm (DL Eq. 16)")
    ax[0].plot(gs, rr[:, 1], color=SERIES[1], label="Hilbert–Schmidt norm (DL Eq. 20)")
    ax[0].plot(gs, rr[:, 2], color=SERIES[2], label="trace norm")
    ax[0].axvline(lam / 2, color="#666666", ls=":", lw=1)
    ax[0].text(lam / 2 + 4, 0.36, "γ₀ = λ/2", fontsize=7.5, color="#666666")
    ax[0].set_xlabel("coupling γ₀   (λ = 50, driving time τ = 1, as in Deffner & Lutz 2013)")
    ax[0].set_ylabel("τ_QSL / τ  (bound on the reduced qubit)")
    ax[0].set_title("Deffner–Lutz 'speed-up' = the bound drops below 1")
    ax[0].legend(loc="upper right", fontsize=7.5)
    c = dl["every_tau"]
    ax[1].plot(np.array(dl["curve"]["taus"]) / c["t1"], dl["curve"]["op"], "o-", ms=3, color=SERIES[0],
               label="operator-norm ratio, g = 2, λ = 1")
    ax[1].axvline(1.0, color=SERIES[3], lw=1.2, label="first exact zero t₁")
    ax[1].set_xlabel("driving time τ / t₁")
    ax[1].set_ylabel("τ_QSL / τ")
    ax[1].set_title("The ratio leaves 1 only after the first revival")
    ax[1].legend(loc="upper right", fontsize=7.5)
    save(fig, "k8/sa3_memory_dl.png")


if __name__ == "__main__":
    t0 = time.time()
    V = part_validate()
    Z = part_zeros()
    TB = part_total_bounds()
    OS = part_other_starts()
    DL = part_dl()
    FX = part_fixed()
    figures(Z, DL)
    OUT.write_text(json.dumps(dict(validate=V, zeros=Z, total_bounds=TB, other=OS,
                                   deffner_lutz={k: v for k, v in DL.items() if k != "curve"}, fixed=FX),
                              indent=1, default=lambda o: None if o is None else float(o)))
    print(f"\nresults -> {OUT}\nruntime {time.time() - t0:.1f} s")
