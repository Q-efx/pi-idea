"""K8.sa4 D1: q-breathers (QB) of the fixed-end beta-FPUT chain and their linear (Floquet) stability.

Model (as K1/K6): H = sum p^2/2 + sum_bonds [r^2/2 + beta r^4/4], fixed ends, N moving particles,
modes Q_k = sqrt(2/(N+1)) sum_j q_j sin(jk pi/(N+1)), omega_k = 2 sin(k pi/(2(N+1))).

A QB continued from mode q0 (Flach, Ivanchenko, Kanakov, arXiv:nlin/0508039 = PRE 73, 036618) is a
time-periodic orbit. For beta-FPUT it is time-reversal symmetric (turning point P = 0 at t = 0) and
obeys q(t + T/2) = -q(t), hence q(T/4) = 0. We solve for it by Newton shooting over a quarter period:
    unknowns  : Q_k(0) for all k of the parity class of q0 (k = q0 mod 2 ... within the invariant
                subspace k = q0, 3q0, 5q0, ... is NOT assumed; we use the full parity class of q0) and tau;
    conditions: Q_k(tau) = 0 for the same k, and H(Q(0), P = 0) = E.
    T = 4 tau.
Then the full 2N x 2N monodromy matrix over one period is integrated (variational equations,
DOP853, rtol = atol = 1e-12) and its eigenvalues (Floquet multipliers mu) give linear stability:
stable if max|mu| = 1 (within the accuracy, checked by |det M - 1| and by the symplectic pairing).
The perturbations split exactly into the parity class of q0 (in-subspace) and the other parity class
(transverse); we report max|mu| for each separately.

Validation: FIK's q0 = 3 case (E = 1.58, N = 32): the instability toward q0 +- 1 is predicted at
R = 6 beta E (N+1)/pi^2 = 1 + O(1/N^2) with |mu| = 1 + pi^3/(4(N+1)^2) sqrt(R-1).

    OMP_NUM_THREADS=1 .venv/bin/python experiments/k8/sa4_qb.py validate   # q0 = 3 check (~1 min)
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k8/sa4_qb.py scan <N>   # q0 = 1 scan along R for one N (< 5 min)
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k8/sa4_qb.py scan eps0.01  # q0 = 1 QB exactly at beta*eps = 0.01,
                                                                              # N = 16-64 (~3 min) -> sa4_qb_eps0.01.csv
Writes experiments/k8/sa4_qb_validate.csv and sa4_qb_scan_N<N>.csv (one process per N keeps each
run < 5 min: `scan 16`, `scan 24`, ...).
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "experiments" / "k8"


def mode_matrix(N):
    j = np.arange(1, N + 1)
    return np.sqrt(2.0 / (N + 1)) * np.sin(np.outer(j, j) * np.pi / (N + 1))


def omegas(N):
    return 2.0 * np.sin(np.arange(1, N + 1) * np.pi / (2.0 * (N + 1)))


def bonds(q):
    return np.diff(np.concatenate([[0.0], q, [0.0]]))


def force(q, beta):
    r = bonds(q)
    f = r + beta * r ** 3
    return f[1:] - f[:-1]


def energy(q, p, beta):
    r = bonds(q)
    return 0.5 * p @ p + np.sum(0.5 * r ** 2 + 0.25 * beta * r ** 4)


def rhs_var(t, y, N, beta, k):
    """state y = [q (N), p (N), dq (N*k), dp (N*k)] (variational columns)."""
    q, p = y[:N], y[N:2 * N]
    dq = y[2 * N:2 * N + N * k].reshape(N, k)
    dp = y[2 * N + N * k:].reshape(N, k)
    r = bonds(q)
    kk = 1.0 + 3.0 * beta * r ** 2           # V''(r) per bond (N+1)
    f = r + beta * r ** 3
    F = f[1:] - f[:-1]
    dr = np.vstack([dq[:1], np.diff(dq, axis=0), -dq[-1:]])   # (N+1, k)
    g = kk[:, None] * dr
    dF = g[1:] - g[:-1]
    return np.concatenate([p, F, dp.ravel(), dF.ravel()])


def flow(q0, p0, t, beta, cols_q=None, cols_p=None, rtol=1e-12):
    N = q0.size
    if cols_q is None:
        cols_q = np.zeros((N, 0))
        cols_p = np.zeros((N, 0))
    k = cols_q.shape[1]
    y0 = np.concatenate([q0, p0, cols_q.ravel(), cols_p.ravel()])
    sol = solve_ivp(rhs_var, (0.0, t), y0, method="DOP853", rtol=rtol, atol=rtol, args=(N, beta, k))
    y = sol.y[:, -1]
    return (y[:N], y[N:2 * N], y[2 * N:2 * N + N * k].reshape(N, k), y[2 * N + N * k:].reshape(N, k))


def find_qb(N, beta, E, q0=1, guess=None, tol=1e-11, maxit=30, verbose=False, accept=1e-8):
    """Newton shooting for the QB continued from mode q0 at total energy E.
    Returns dict(Q0 (N,), tau, T, Omega, iters, resid) with Q0 the mode amplitudes at the turning point."""
    S, w = mode_matrix(N), omegas(N)
    cls = np.arange(q0 % 2 if q0 % 2 else 2, N + 1, 2)            # parity class of q0 (1-based)
    if q0 % 2 == 1:
        cls = np.arange(1, N + 1, 2)
    else:
        cls = np.arange(2, N + 1, 2)
    idx = cls - 1
    if guess is None:
        Q = np.zeros(N)
        Q[q0 - 1] = 1.0
        g = lambda s: energy(S @ (s * Q), np.zeros(N), beta) - E
        s = brentq(g, 0.0, 10.0 * np.sqrt(E) / w[q0 - 1] + 10.0)
        Q = s * Q
        tau = np.pi / (2.0 * w[q0 - 1])
    else:
        Q, tau = guess[0].copy(), guess[1]
    n = idx.size
    for it in range(maxit):
        q = S @ Q
        qt, pt, dqt, dpt = flow(q, np.zeros(N), tau, beta, S[:, idx], np.zeros((N, n)))
        Qt, Pt = S @ qt, S @ pt
        res = np.concatenate([Qt[idx], [energy(q, np.zeros(N), beta) - E]])
        err = np.max(np.abs(res[:-1])) + abs(res[-1])
        if verbose:
            print(f"   it {it}: |res| = {err:.2e}, tau = {tau:.10f}")
        if err < tol:
            return dict(Q0=Q, tau=tau, T=4 * tau, Omega=2 * np.pi / (4 * tau), iters=it, resid=err, cls=cls)
        J = np.zeros((n + 1, n + 1))
        J[:n, :n] = (S @ dqt)[idx]            # dQ_cls(tau)/dQ_cls(0)
        J[:n, n] = Pt[idx]                    # dQ(tau)/dtau = P(tau)
        J[n, :n] = -(S @ force(q, beta))[idx]  # dH/dQ_k(0) at P = 0
        J[n, n] = 0.0
        dx = np.linalg.solve(J, -res)
        # damped step: shrink until the residual does not grow (the shooting problem is near-degenerate
        # because odd modes are nearly commensurate, omega_k ~ k omega_1)
        lam, improved = 1.0, False
        for _ in range(12):
            Qn = Q.copy()
            Qn[idx] += lam * dx[:n]
            tn = tau + lam * dx[n]
            qn = S @ Qn
            qq, _, _, _ = flow(qn, np.zeros(N), tn, beta)
            rn = np.concatenate([(S @ qq)[idx], [energy(qn, np.zeros(N), beta) - E]])
            if np.max(np.abs(rn[:-1])) + abs(rn[-1]) < err:
                improved = True
                break
            lam /= 2
        if not improved and err < accept:   # stuck at the round-off floor of the residual: accept
            return dict(Q0=Q, tau=tau, T=4 * tau, Omega=2 * np.pi / (4 * tau), iters=it, resid=err, cls=cls)
        Q, tau = Qn, tn
    if err < accept:   # round-off floor of the shooting residual (grows with N); accepted and recorded
        return dict(Q0=Q, tau=tau, T=4 * tau, Omega=2 * np.pi / (4 * tau), iters=maxit, resid=err, cls=cls)
    raise RuntimeError(f"no convergence (N={N}, beta={beta}, E={E}, q0={q0}): |res| = {err:.2e}")


def continue_qb(N, beta, E, q0=1, nsteps=24):
    """Continuation in energy from the harmonic limit (E/1e4) to E, Newton at every step; the guess at
    each step is the previous QB rescaled to the new energy (amplitudes x sqrt(E'/E))."""
    qb = None
    for Ei in np.geomspace(E * 1e-4, E, nsteps + 1):
        g = None if qb is None else (qb["Q0"] * np.sqrt(Ei / qb["E"]), qb["tau"])
        qb = find_qb(N, beta, Ei, q0, g)
        qb["E"] = Ei
    return qb


def floquet(N, beta, qb):
    """Full monodromy over one period; multipliers split by parity class (in-class / transverse)."""
    S = mode_matrix(N)
    q = S @ qb["Q0"]
    I = np.eye(N)
    # columns: all 2N directions in mode coordinates (Q_k, P_k), mapped to real space
    cq = np.hstack([S, np.zeros((N, N))])
    cp = np.hstack([np.zeros((N, N)), S])
    qT, pT, dq, dp = flow(q, np.zeros(N), qb["T"], beta, cq, cp)
    M = np.vstack([S @ dq, S @ dp])          # (2N, 2N) in mode coordinates (Q, P)
    closure = np.max(np.abs(np.concatenate([S @ qT - qb["Q0"], S @ pT])))
    out = dict(detM=np.linalg.det(M), closure=closure)
    for name, cls in (("in", qb["cls"]), ("tr", np.setdiff1d(np.arange(1, N + 1), qb["cls"]))):
        ii = np.concatenate([cls - 1, cls - 1 + N])
        mu = np.linalg.eigvals(M[np.ix_(ii, ii)])
        out[f"mu_{name}"] = mu
        out[f"max_{name}"] = np.max(np.abs(mu))
    # coupling between classes (must vanish by parity)
    cls = qb["cls"]
    oth = np.setdiff1d(np.arange(1, N + 1), cls)
    ii = np.concatenate([cls - 1, cls - 1 + N])
    jj = np.concatenate([oth - 1, oth - 1 + N])
    out["offblock"] = np.max(np.abs(M[np.ix_(ii, jj)])) if jj.size else 0.0
    return out


def R_param(N, beta, E):
    return 6.0 * beta * E * (N + 1) / np.pi ** 2


def mode_shares(N, beta, qb):
    """Time-averaged harmonic mode-energy shares along the QB (sampled over one period)."""
    S, w = mode_matrix(N), omegas(N)
    q = S @ qb["Q0"]
    ts = np.linspace(0, qb["T"], 129)[:-1]
    sol = solve_ivp(lambda t, y: np.concatenate([y[N:], force(y[:N], beta)]), (0, qb["T"]),
                    np.concatenate([q, np.zeros(N)]), method="DOP853", rtol=1e-11, atol=1e-11, t_eval=ts)
    Q, P = S @ sol.y[:N], S @ sol.y[N:]
    Ek = 0.5 * (P ** 2 + (w[:, None] * Q) ** 2)
    e = Ek.mean(axis=1)
    return e / e.sum()


def floquet_detail(N, beta, qb):
    """floquet() plus the mode composition of the most unstable transverse and in-class eigenvectors."""
    S, w = mode_matrix(N), omegas(N)
    q = S @ qb["Q0"]
    cq = np.hstack([S, np.zeros((N, N))])
    cp = np.hstack([np.zeros((N, N)), S])
    qT, pT, dq, dp = flow(q, np.zeros(N), qb["T"], beta, cq, cp)
    M = np.vstack([S @ dq, S @ dp])
    out = dict(detM=np.linalg.det(M),
               closure=np.max(np.abs(np.concatenate([S @ qT - qb["Q0"], S @ pT]))))
    for name, cls in (("in", qb["cls"]), ("tr", np.setdiff1d(np.arange(1, N + 1), qb["cls"]))):
        ii = np.concatenate([cls - 1, cls - 1 + N])
        mu, V = np.linalg.eig(M[np.ix_(ii, ii)])
        k = np.argmax(np.abs(mu))
        v = V[:, k]
        n = cls.size
        en = 0.5 * (np.abs(v[n:]) ** 2 + (w[cls - 1] * np.abs(v[:n])) ** 2)
        en = en / en.sum()
        out[f"max_{name}"] = np.abs(mu[k])
        out[f"arg_{name}"] = np.angle(mu[k])
        out[f"mode_{name}"] = int(cls[np.argmax(en)])
        out[f"wt_{name}"] = float(en.max())
    return out


def R_path(N, Rs, q0=1, beta=1.0, log=None, tag="", wall=None):
    """Continue the q0 QB of an N chain along increasing R = 6 beta E (N+1)/pi^2; Floquet at each R."""
    rows = []
    qb, Eprev = None, None
    t0 = time.time()
    for R in Rs:
        if wall is not None and time.time() - t0 > wall:
            print(f"  {tag} N={N}: wall-time guard reached at R = {R:.3g}; path truncated")
            break
        E = R * np.pi ** 2 / (6 * beta * (N + 1))
        try:
            if qb is None:
                qb = continue_qb(N, beta, E, q0)
            else:
                qb = _step(N, beta, E, q0, qb, Eprev)
        except RuntimeError as e:
            print(f"  {tag} N={N} R={R:.3g}: continuation failed ({e})")
            break
        Eprev = E
        fl = floquet_detail(N, beta, qb)
        sh = mode_shares(N, beta, qb)
        lam = 3 * beta * E * (N + 1) / (8 * np.pi ** 2 * q0 ** 2)
        row = dict(tag=tag, N=N, q0=q0, R=R, E=E, eps=E / N, beta=beta, lam_deloc=lam,
                   Omega_over_w=qb["Omega"] / omegas(N)[q0 - 1], max_in=fl["max_in"], max_tr=fl["max_tr"],
                   arg_tr=fl["arg_tr"], mode_tr=fl["mode_tr"], wt_tr=fl["wt_tr"], mode_in=fl["mode_in"],
                   detM_m1=fl["detM"] - 1, closure=fl["closure"],
                   s1=sh[0], s3=sh[2] if N >= 3 else 0, s5=sh[4] if N >= 5 else 0, s7=sh[6] if N >= 7 else 0,
                   s_q0=sh[q0 - 1])
        rows.append(row)
        msg = (f"  {tag} N={N:3d} R={R:6.3f} eps={E / N:.5f}: Omega/w={row['Omega_over_w']:.5f} "
               f"max|mu| in {fl['max_in']:.8f} (mode {fl['mode_in']}) tr {fl['max_tr']:.8f} (mode {fl['mode_tr']}, "
               f"{fl['wt_tr']:.2f}, arg {fl['arg_tr']:+.2f})  shares 1/3/5 {sh[0]:.3f}/{row['s3']:.3f}/{row['s5']:.3f}"
               f"  det-1 {row['detM_m1']:.0e}  ({time.time() - t0:.0f} s)")
        print(msg, flush=True)
    return rows


def _step(N, beta, E, q0, qb, Eprev, sub=4):
    """Continue from a converged QB at Eprev to E in `sub` geometric sub-steps."""
    cur = qb
    for Ei in np.geomspace(Eprev, E, sub + 1)[1:]:
        g = (cur["Q0"] * np.sqrt(Ei / cur["E"]), cur["tau"])
        cur = find_qb(N, beta, Ei, q0, g)
        cur["E"] = Ei
    return cur


def write_rows(rows, path):
    keys = list(rows[0].keys())
    with open(path, "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[k]:.10g}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")


def validate():
    """FIK q0 = 3 (their Fig. 8 setting N = 32): primary instability toward q0 +- 1 = 2, 4 at R = 1 + O(1/N^2),
    |mu| = 1 + pi^3/(4(N+1)^2) sqrt(R - 1). beta-FPUT with (beta, E) is equivalent to (1, beta*E), so R
    is scanned at beta = 1."""
    N = 32
    Rs = [0.5, 0.8, 0.9, 0.95, 1.0, 1.02, 1.05, 1.1, 1.2, 1.5, 2.0, 3.0]
    print(f"validation: q0 = 3, N = {N} (FIK arXiv:nlin/0508039, Sec. 5.3)")
    rows = R_path(N, Rs, q0=3, tag="fik3")
    for r in rows:
        r["fik_pred"] = 1 + np.pi ** 3 / (4 * (N + 1) ** 2) * np.sqrt(max(r["R"] - 1, 0))
        print(f"   R = {r['R']:.3f}: transverse max|mu| {r['max_tr']:.6f} vs FIK {r['fik_pred']:.6f}")
    write_rows(rows, OUT / "sa4_qb_validate.csv")


def scan(Ns=(16, 24, 32, 40, 48, 64), Rmax=30.0):
    """q0 = 1 QB at beta = 1 along R for several N (eps = R pi^2 / (6 N (N+1)))."""
    for N in Ns:
        f = 1 if N <= 48 else 2      # coarser grid for the large chains keeps one process < 5 min
        Rs = np.round(np.concatenate([np.arange(0.25, 3.0, 0.25 * f), np.arange(3.0, 10.0, 0.5 * f),
                                      np.arange(10.0, Rmax + 1e-9, 1.0 * f)]), 3)
        rows = R_path(N, Rs, q0=1, tag="q1", wall=270.0)
        write_rows(rows, OUT / f"sa4_qb_scan_N{N}.csv")
        print(f"wrote {OUT / f'sa4_qb_scan_N{N}.csv'}")


def at_eps(Ns, eps=0.01, beta=1.0, tag=""):
    """The q0 = 1 QB exactly at energy density eps for each N (continuation from the harmonic limit):
    Floquet multipliers and the growth rate ln|mu|/T per time unit (to compare with the even-mode growth
    rate of the mode-1 trajectories)."""
    rows = []
    t0 = time.time()
    for N in Ns:
        E = eps * N
        try:   # continuation along R in steps of 0.25 (4 Newton sub-steps each), as in the R scans
            Rt = R_param(N, beta, E)
            Rs = list(np.arange(0.25, Rt, 0.25)) + [Rt]
            qb = continue_qb(N, beta, Rs[0] * np.pi ** 2 / (6 * beta * (N + 1)), 1)
            for Ra, Rb in zip(Rs[:-1], Rs[1:]):
                qb = _step(N, beta, Rb * np.pi ** 2 / (6 * beta * (N + 1)), 1, qb, Ra * np.pi ** 2 / (6 * beta * (N + 1)))
        except RuntimeError as e:
            print(f"  N={N:3d}: QB continuation from the harmonic limit failed before eps = {eps} ({e})", flush=True)
            fl_ = OUT / f"sa4_qb_eps{eps:g}_failed.csv"
            if not fl_.exists():
                fl_.write_text("N,newton_residual_at_failure\n")
            with open(fl_, "a") as fh:
                fh.write(f"{N},{str(e).split('= ')[-1].rstrip(')')}\n")
            continue
        fl = floquet_detail(N, beta, qb)
        sh = mode_shares(N, beta, qb)
        row = dict(N=N, eps=eps, R=R_param(N, beta, E), T=qb["T"], Omega_over_w=qb["Omega"] / omegas(N)[0],
                   max_tr=fl["max_tr"], mode_tr=fl["mode_tr"], arg_tr=fl["arg_tr"], max_in=fl["max_in"],
                   rate_tr=np.log(fl["max_tr"]) / qb["T"], rate_in=np.log(fl["max_in"]) / qb["T"],
                   s1=sh[0], s3=sh[2], s5=sh[4], s7=sh[6], detM_m1=fl["detM"] - 1, resid=qb["resid"])
        rows.append(row)
        print(f"  N={N:3d} eps={eps} R={row['R']:.3f}: max|mu| tr {fl['max_tr']:.6f} (mode {fl['mode_tr']}, arg {fl['arg_tr']:+.2f}) "
              f"in {fl['max_in']:.6f}; growth rate {row['rate_tr']:.2e} per time unit; shares 1/3/5/7 "
              f"{sh[0]:.3f}/{sh[2]:.3f}/{sh[4]:.3f}/{sh[6]:.3f}  ({time.time() - t0:.0f} s)", flush=True)
        if rows:
            write_rows(rows, OUT / f"sa4_qb_eps{eps:g}{tag}.csv")   # rewritten after every N (partial results kept)


def qb_at(N, eps, beta=1.0):
    """QB at energy density eps by continuation along R in steps of 0.25 (as at_eps)."""
    E = eps * N
    Rt = R_param(N, beta, E)
    Rs = list(np.arange(0.25, Rt, 0.25)) + [Rt]
    qb = continue_qb(N, beta, Rs[0] * np.pi ** 2 / (6 * beta * (N + 1)), 1)
    for Ra, Rb in zip(Rs[:-1], Rs[1:]):
        qb = _step(N, beta, Rb * np.pi ** 2 / (6 * beta * (N + 1)), 1, qb, Ra * np.pi ** 2 / (6 * beta * (N + 1)))
    return qb


def traj(cases=((16, 0.01), (24, 0.01), (28, 0.01), (32, 0.01), (32, 0.015), (34, 0.01)), seeds=(0, 1, 2),
         t_max=3e5, noise=1e-8):
    """Trajectories started ON the q-breather vs on pure mode 1 (both + `noise` energy fraction in all other
    modes, random phases as K6's m1n family; Yoshida-4 dt 0.1, K6's integrator): even-mode energy fraction
    vs time, its growth rate (fit from 100x the initial level to min(1e-2, 0.3 x max)) and the QB's Floquet
    rate ln|mu|/T; the maximum even fraction reached (saturation vs break-out) is recorded."""
    sys.path.insert(0, str(ROOT / "experiments" / "k6"))
    import sa4_core as SC
    rows = ["N,eps,R,start,seed,qb_rate,obs_rate,t_even_1e-3,even_max"]
    t0 = time.time()
    for N, eps in cases:
        try:
            qb = qb_at(N, eps)
        except RuntimeError as e:
            print(f"N={N} eps={eps}: QB not found ({e})")
            continue
        fl = floquet_detail(N, 1.0, qb)
        rate_qb = np.log(fl["max_tr"]) / qb["T"]
        S, w = mode_matrix(N), omegas(N)
        Cc, Dd = SC.drift_kick("y4")
        for start in ("qb", "mode1"):
            for sd in seeds:
                if start == "qb":
                    Q0, P0 = qb["Q0"].copy(), np.zeros(N)
                else:
                    Q0, P0 = np.zeros(N), np.zeros(N)
                    Q0[0] = np.sqrt(2.0 * eps * N) / w[0]
                rng = np.random.default_rng(sd)
                ph = rng.uniform(0, 2 * np.pi, N)
                Ec = 0.5 * (P0 ** 2 + (w * Q0) ** 2).sum()
                a = np.sqrt(2.0 * noise * Ec / N)
                Q = Q0 + a * np.cos(ph) / w
                P = P0 + a * np.sin(ph)
                q, p_ = S @ Q, S @ P
                g = lambda sc: SC.hamiltonian((sc * q)[None, :], (sc * p_)[None, :], 0.0, 1.0)[0] - eps * N  # noqa: E731
                from scipy.optimize import brentq
                sc = brentq(g, 0.2, 5.0)
                qq, pp = (sc * q)[None, :].copy(), (sc * p_)[None, :].copy()
                Es, Ec_, rm = np.zeros((1, N)), np.zeros((1, N)), np.full(1, np.inf)
                ts, evs = [], []
                tau = 20.0
                nb = int(t_max / tau)
                for b in range(nb):
                    SC.advance_blocks(qq, pp, 0.0, 1.0, 0.1, Cc, Dd, int(tau / 0.1), 1, S, w, Es, Ec_, rm)
                    ev = Ec_[0, 1::2].sum() / Ec_[0].sum()
                    ts.append((b + 1) * tau)
                    evs.append(ev)
                    if ev > 0.05:
                        break
                ts, evs = np.array(ts), np.array(evs)
                # growth phase: from 100x the initial even-mode level up to min(1e-2, 0.3 x its maximum)
                lo, hi = 100 * evs[0], min(1e-2, 0.3 * evs.max())
                obs = np.nan
                if evs.max() > 10 * lo and hi > lo:
                    kend = np.argmax(evs > hi)
                    k = np.nonzero(evs[:kend] > lo)[0]
                    if k.size > 5:
                        obs = np.polyfit(ts[k], np.log(evs[k]), 1)[0]
                te = ts[np.argmax(evs > 1e-3)] if np.any(evs > 1e-3) else np.nan
                rows.append(f"{N},{eps},{R_param(N, 1.0, eps * N):.4f},{start},{sd},{rate_qb:.4e},{obs:.4e},{te:.4g},{evs.max():.3e}")
                print(f"N={N:2d} eps={eps} R={R_param(N, 1.0, eps * N):5.2f} start={start:5s} seed={sd}: QB rate {rate_qb:.2e} "
                      f"(|mu| {fl['max_tr']:.5f}, mode {fl['mode_tr']}); observed {obs:.2e}; t(even>1e-3) {te:.3g}; "
                      f"max even {evs.max():.1e} by t = {ts[-1]:.3g}  ({time.time() - t0:.0f} s)", flush=True)
        (OUT / "sa4_qb_traj.csv").write_text("\n".join(rows) + "\n")


def nscan(Ns=range(16, 49), eps=0.01, seeds=(0, 1, 2, 3), t_max=6e5, noise=1e-8):
    """Short ensembles of the mode-1 start (K6's m1n family: mode 1 + `noise` energy fraction spread over all
    other modes with random phases, default_rng(seed); Yoshida-4 dt 0.1) for every N: does the odd-parity
    frozen packet break within t_max (even-mode fraction > 1e-3), and at what growth rate?"""
    sys.path.insert(0, str(ROOT / "experiments" / "k6"))
    import sa4_core as SC
    rows = ["N,eps,R,seed,t_even_1e-3,obs_rate,even_max,xi_cum_end"]
    t0 = time.time()
    for N in Ns:
        S, w = mode_matrix(N), omegas(N)
        Cc, Dd = SC.drift_kick("y4")
        for sd in seeds:
            q, p_ = SC.initial_state(N, 0.0, 1.0, eps * N, "m1noise", sd, noise)
            qq, pp = q[None, :].copy(), p_[None, :].copy()
            Es, Ec_, rm = np.zeros((1, N)), np.zeros((1, N)), np.full(1, np.inf)
            tau = 20.0
            ts, evs = [], []
            for b in range(int(t_max / tau)):
                SC.advance_blocks(qq, pp, 0.0, 1.0, 0.1, Cc, Dd, int(tau / 0.1), 1, S, w, Es, Ec_, rm)
                ts.append((b + 1) * tau)
                evs.append(Ec_[0, 1::2].sum() / Ec_[0].sum())
            ts, evs = np.array(ts), np.array(evs)
            lo, hi = 100 * evs[0], min(1e-2, 0.3 * evs.max())
            obs = np.nan
            if evs.max() > 10 * lo and hi > lo:
                kend = np.argmax(evs > hi)
                k = np.nonzero(evs[:kend] > lo)[0]
                if k.size > 5:
                    obs = np.polyfit(ts[k], np.log(evs[k]), 1)[0]
            te = ts[np.argmax(evs > 1e-3)] if np.any(evs > 1e-3) else np.nan
            xc = SC.xi(SC.shares(Es / ts.size))[0]
            rows.append(f"{N},{eps},{R_param(N, 1.0, eps * N):.4f},{sd},{te:.4g},{obs:.4e},{evs.max():.3e},{xc:.4f}")
        r_ = [x.split(",") for x in rows[-len(seeds):]]
        print(f"N={N:2d} R={R_param(N, 1.0, eps * N):5.2f}: t(even>1e-3) {[x[4] for x in r_]}  rates {[x[5] for x in r_]}  "
              f"max even {[x[6] for x in r_]}  xi_cum {[x[7] for x in r_]}  ({time.time() - t0:.0f} s)", flush=True)
    (OUT / "sa4_d1_nscan.csv").write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "scan"
    if cmd == "validate":
        validate()
    elif cmd == "eps":
        at_eps(tuple(int(x) for x in sys.argv[2].split(",")), float(sys.argv[3]) if len(sys.argv) > 3 else 0.01)
    elif len(sys.argv) > 2 and sys.argv[2].startswith("epsN"):   # queue item "qb:epsN17-31": QB at eps = 0.01
        a_, b_ = (int(x) for x in sys.argv[2][4:].split("-"))
        at_eps(range(a_, b_ + 1), 0.01, tag=f"_N{a_}-{b_}")
    elif len(sys.argv) > 2 and sys.argv[2] == "nscan":    # queue item "qb:nscan"
        nscan()
    elif len(sys.argv) > 2 and sys.argv[2] == "traj":     # queue item "qb:traj"
        traj()
    elif len(sys.argv) > 2 and sys.argv[2].startswith("eps"):     # queue item "qb:eps0.01"
        at_eps((16, 24, 28, 32, 34, 36, 40, 48, 64), float(sys.argv[2][3:]))
    else:
        Ns = tuple(int(x) for x in sys.argv[2].split(",")) if len(sys.argv) > 2 else (16, 24, 32, 40, 48, 64)
        scan(Ns)
