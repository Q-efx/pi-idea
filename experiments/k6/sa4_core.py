"""K6.sa4 core: fixed-end FPUT integrators (own code), tangent dynamics, checkpointed campaigns.

Written for K6 B2 ("never or not yet"), independently of experiments/k1/fput.py (same model and
conventions so that results are comparable; fput.py is imported only in the self-test, to cross-check).

Model (identical to K1): N moving particles, fixed ends q_0 = q_{N+1} = 0,
    H = sum p_j^2/2 + sum_{bonds} [ r^2/2 + alpha r^3/3 + beta r^4/4 ],   r = q_{j+1} - q_j.
Harmonic modes Q_k = sqrt(2/(N+1)) sum_j q_j sin(jk pi/(N+1)), omega_k = 2 sin(k pi/(2(N+1))),
E_k = (P_k^2 + omega_k^2 Q_k^2)/2.  Equality meter xi = exp(S)/N of the shares e_k = E_k / sum E.

Integrators: symmetric compositions of the Strang (drift-kick-drift) leapfrog with stage weights w_i:
    "lf2"  : plain leapfrog (order 2)
    "y4"   : Yoshida/Suzuki triple jump (order 4, 3 force evaluations), the scheme of fput.py
    "y6a"  : Yoshida (1990) "solution A" (order 6, 7 force evaluations)
    "y6tj" : triple jump of y4 (order 6, 9 force evaluations)
The orders are checked numerically in `selftest` (observed 2.00 / 4.0 / 6.0 / 6.1), not trusted.
Layout: arrays of shape (M, N) = (trajectories, particles); each trajectory is integrated in turn with
the bond loop vectorised (0.062-0.067 us per y4 step at N=32 on the test machine, any M).

Tangent dynamics: exact linearisation of the numerical map (every drift/kick linearised), tangent
vector renormalised after every block -> finite-time maximal Lyapunov exponent of the map (-> flow as
dt -> 0). Checked against a finite-difference pair in `selftest`.

Averages: after every block of length tau_b (default 1.0) the harmonic mode energies are computed and
added to a running sum (uniform weights) -> cumulative time average (as K1's, but sampled densely).

Campaigns (`Campaign`): a spec dict + checkpoint experiments/k6/sa4_ckpt/<name>.npz holding q, p,
(dq, dp, log-sums for Lyapunov), the block counter, energy sums and log-spaced records.
`advance(budget)` integrates until t_max or until the wall-time budget is spent, then saves; running
again continues from the checkpoint.

    OMP_NUM_THREADS=1 .venv/bin/python experiments/k6/sa4_core.py selftest   # ~15 s
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k6/sa4_core.py bench      # ~20 s
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
CKPT = ROOT / "experiments" / "k6" / "sa4_ckpt"


# ---------------------------------------------------------------- composition coefficients
def stage_weights(scheme):
    if scheme == "lf2":
        return np.array([1.0])
    w1 = 1.0 / (2.0 - 2.0 ** (1.0 / 3.0))
    y4 = np.array([w1, 1.0 - 2.0 * w1, w1])
    if scheme == "y4":
        return y4
    if scheme == "y6tj":
        z1 = 1.0 / (2.0 - 2.0 ** (1.0 / 5.0))
        return np.concatenate([z1 * y4, (1.0 - 2.0 * z1) * y4, z1 * y4])
    if scheme == "y6a":
        # Yoshida (1990) 6th-order "solution A"; typed from memory -> order verified in selftest (6.0)
        w1, w2, w3 = -1.17767998417887, 0.235573213359357, 0.784513610477560
        w0 = 1.0 - 2.0 * (w1 + w2 + w3)
        return np.array([w3, w2, w1, w0, w1, w2, w3])
    raise ValueError(scheme)


def drift_kick(scheme):
    """Drift coefficients C (s+1) and kick coefficients D (s) of the merged DKD composition."""
    w = stage_weights(scheme)
    C = np.empty(w.size + 1)
    C[0] = w[0] / 2
    C[-1] = w[-1] / 2
    C[1:-1] = (w[:-1] + w[1:]) / 2
    return C, w.copy()


N_FORCE = {"lf2": 1, "y4": 3, "y6a": 7, "y6tj": 9}


def omegas(N):
    return 2.0 * np.sin(np.arange(1, N + 1) * np.pi / (2.0 * (N + 1)))


def mode_matrix(N):
    j = np.arange(1, N + 1)
    return np.sqrt(2.0 / (N + 1)) * np.sin(np.outer(j, j) * np.pi / (N + 1))


# ---------------------------------------------------------------- numba kernels (layout (M, N))
@njit(cache=True, fastmath=True)
def _mode_energies(qm, pm, S, w, E):
    N = qm.size
    for k in range(N):
        Qk = 0.0
        Pk = 0.0
        for j in range(N):
            Qk += S[k, j] * qm[j]
            Pk += S[k, j] * pm[j]
        E[k] = 0.5 * (Pk * Pk + w[k] * w[k] * Qk * Qk)


@njit(cache=True)
def hamiltonian(q, p, alpha, beta):
    M, N = q.shape
    H = np.zeros(M)
    for m in range(M):
        h = 0.0
        for j in range(N):
            h += 0.5 * p[m, j] * p[m, j]
        for j in range(N + 1):
            ql = q[m, j - 1] if j >= 1 else 0.0
            qr = q[m, j] if j < N else 0.0
            r = qr - ql
            h += 0.5 * r * r + alpha * r * r * r / 3.0 + beta * r * r * r * r / 4.0
        H[m] = h
    return H


@njit(cache=True, fastmath=True)
def advance_blocks(q, p, alpha, beta, dt, C, D, nsub, nblocks, S, w, Esum, Ecur, rmin):
    """For each trajectory: nblocks blocks of nsub steps; after each block add the mode energies
    to Esum[m]; the last block's energies are left in Ecur[m]; rmin[m] = smallest bond length."""
    M, N = q.shape
    ns = D.size
    dv = np.empty(N + 1)
    for m in range(M):
        qm = q[m]
        pm = p[m]
        Em = Ecur[m]
        rm = rmin[m]
        for b in range(nblocks):
            for _ in range(nsub):
                c = C[0] * dt
                for j in range(N):
                    qm[j] += c * pm[j]
                for s in range(ns):
                    r = qm[0]
                    dv[0] = r + alpha * r * r + beta * r * r * r
                    rm = min(rm, r)
                    for j in range(1, N):
                        r = qm[j] - qm[j - 1]
                        dv[j] = r + alpha * r * r + beta * r * r * r
                        rm = min(rm, r)
                    r = -qm[N - 1]
                    dv[N] = r + alpha * r * r + beta * r * r * r
                    rm = min(rm, r)
                    d = D[s] * dt
                    c = C[s + 1] * dt
                    for j in range(N):
                        pm[j] += d * (dv[j + 1] - dv[j])
                        qm[j] += c * pm[j]
            _mode_energies(qm, pm, S, w, Em)
            for k in range(N):
                Esum[m, k] += Em[k]
        rmin[m] = rm


@njit(cache=True, fastmath=True)
def advance_blocks_tan(q, p, dq, dp, alpha, beta, dt, C, D, nsub, nblocks, S, w, Esum, Ecur, rmin,
                       logsum):
    """As advance_blocks plus the tangent map; the tangent vector (dq, dp) is renormalised after
    every block and log(norm) is added to logsum[m]."""
    M, N = q.shape
    ns = D.size
    dv = np.empty(N + 1)
    kv = np.empty(N + 1)
    for m in range(M):
        qm = q[m]
        pm = p[m]
        xm = dq[m]
        ym = dp[m]
        Em = Ecur[m]
        rm = rmin[m]
        for b in range(nblocks):
            for _ in range(nsub):
                c = C[0] * dt
                for j in range(N):
                    qm[j] += c * pm[j]
                    xm[j] += c * ym[j]
                for s in range(ns):
                    r = qm[0]
                    dv[0] = r + alpha * r * r + beta * r * r * r
                    kv[0] = (1.0 + 2.0 * alpha * r + 3.0 * beta * r * r) * xm[0]
                    rm = min(rm, r)
                    for j in range(1, N):
                        r = qm[j] - qm[j - 1]
                        dv[j] = r + alpha * r * r + beta * r * r * r
                        kv[j] = (1.0 + 2.0 * alpha * r + 3.0 * beta * r * r) * (xm[j] - xm[j - 1])
                        rm = min(rm, r)
                    r = -qm[N - 1]
                    dv[N] = r + alpha * r * r + beta * r * r * r
                    kv[N] = (1.0 + 2.0 * alpha * r + 3.0 * beta * r * r) * (-xm[N - 1])
                    rm = min(rm, r)
                    d = D[s] * dt
                    c = C[s + 1] * dt
                    for j in range(N):
                        pm[j] += d * (dv[j + 1] - dv[j])
                        ym[j] += d * (kv[j + 1] - kv[j])
                        qm[j] += c * pm[j]
                        xm[j] += c * ym[j]
            _mode_energies(qm, pm, S, w, Em)
            for k in range(N):
                Esum[m, k] += Em[k]
            nn = 0.0
            for j in range(N):
                nn += xm[j] * xm[j] + ym[j] * ym[j]
            nn = np.sqrt(nn)
            logsum[m] += np.log(nn)
            for j in range(N):
                xm[j] /= nn
                ym[j] /= nn
        rmin[m] = rm


# ---------------------------------------------------------------- initial conditions
def _scale_to_energy(q1, p1, alpha, beta, energy):
    qq, pp = q1[None, :], p1[None, :]
    g = lambda s: hamiltonian(s * qq, s * pp, alpha, beta)[0] - energy
    hi = 2.0 * np.sqrt(energy)
    while g(hi) < 0:
        hi *= 1.5
    s = brentq(g, 0.0, hi, xtol=1e-15, rtol=1e-14)
    return s * q1, s * p1


def initial_state(N, alpha, beta, energy, family="anchor", seed=0, noise=1e-8, kmax=4):
    """One initial condition (q, p) with exact nonlinear H = energy.
    anchor : all energy in mode 1 as displacement, P = 0 (K1's anchor).
    m1noise: as fput.py with `noise`: (1-noise) in mode 1 (displacement), noise spread equally over
             the other N-1 modes with random phases from default_rng(seed) (same RNG use as fput.py).
    lowk   : energy split equally over modes 1..kmax with random phases from default_rng(seed).
    """
    S, w = mode_matrix(N), omegas(N)
    Q, P = np.zeros(N), np.zeros(N)
    if family == "anchor":
        Q[0] = np.sqrt(2.0) / w[0]
    elif family == "m1noise":
        Q[0] = np.sqrt(2.0 * (1.0 - noise)) / w[0]
        rng = np.random.default_rng(seed)
        ph = rng.uniform(0, 2 * np.pi, N - 1)
        a = np.sqrt(2.0 * noise / (N - 1))
        Q[1:] = a * np.cos(ph) / w[1:]
        P[1:] = a * np.sin(ph)
    elif family == "lowk":
        rng = np.random.default_rng(seed)
        ph = rng.uniform(0, 2 * np.pi, kmax)
        a = np.sqrt(2.0 / kmax)
        Q[:kmax] = a * np.cos(ph) / w[:kmax]
        P[:kmax] = a * np.sin(ph)
    else:
        raise ValueError(family)
    return _scale_to_energy(S @ Q, S @ P, alpha, beta, energy)


# ---------------------------------------------------------------- measures
def xi(e):
    """exp(entropy)/N of share vectors along the last axis."""
    with np.errstate(divide="ignore", invalid="ignore"):
        lg = np.where(e > 0, np.log(np.where(e > 0, e, 1.0)), 0.0)
    return np.exp(-(e * lg).sum(axis=-1)) / e.shape[-1]


def shares(E):
    return E / E.sum(axis=-1, keepdims=True)


# ---------------------------------------------------------------- campaigns
class Campaign:
    """Checkpointed batch run. spec keys: name, N, alpha, beta, eps, family, seeds (list), noise,
    kmax, scheme, dt, t_max, tau_b (block length, default 1), lyap (bool), rec_per_decade."""

    KEYS = ("N", "alpha", "beta", "eps", "family", "seeds", "scheme", "dt", "t_max")

    def __init__(self, spec):
        self.spec = dict(spec)
        self.path = CKPT / f"{spec['name']}.npz"
        CKPT.mkdir(parents=True, exist_ok=True)
        if self.path.exists():
            self._load()
        else:
            self._init()

    def _init(self):
        sp = self.spec
        N, M = sp["N"], len(sp["seeds"])
        energy = sp["eps"] * N
        qs, ps = [], []
        for sd in sp["seeds"]:
            q, p = initial_state(N, sp["alpha"], sp["beta"], energy, sp["family"], sd,
                                 sp.get("noise", 1e-8), sp.get("kmax", 4))
            qs.append(q)
            ps.append(p)
        self.q = np.ascontiguousarray(np.array(qs))
        self.p = np.ascontiguousarray(np.array(ps))
        self.H0 = hamiltonian(self.q, self.p, sp["alpha"], sp["beta"])
        tau_b, dt = sp.get("tau_b", 1.0), sp["dt"]
        self.nsub = int(round(tau_b / dt))
        assert abs(self.nsub * dt - tau_b) < 1e-12, "dt must divide tau_b"
        self.n_total = int(round(sp["t_max"] / tau_b))
        rpd = sp.get("rec_per_decade", 40)
        nd = np.log10(self.n_total)
        rb = np.unique(np.round(np.logspace(0, nd, int(nd * rpd) + 1)).astype(np.int64))
        rb = rb[(rb >= 1) & (rb <= self.n_total)]
        if rb[-1] != self.n_total:
            rb = np.append(rb, self.n_total)
        self.rec_blocks = rb
        R = rb.size
        self.rec_E = np.full((R, M, N), np.nan)      # snapshot mode energies
        self.rec_Ebar = np.full((R, M, N), np.nan)   # cumulative mean mode energies
        self.rec_H = np.full((R, M), np.nan)
        self.rec_lam = np.full((R, M), np.nan)
        self.rec_rmin = np.full((R, M), np.nan)
        self.block = 0
        self.Esum = np.zeros((M, N))
        self.rmin = np.full(M, np.inf)
        self.logsum = np.zeros(M)
        if sp.get("lyap", False):
            rng = np.random.default_rng(12345)
            d = rng.standard_normal((2, M, N))
            nrm = np.sqrt((d ** 2).sum(axis=(0, 2)))
            self.dq = np.ascontiguousarray(d[0] / nrm[:, None])
            self.dp = np.ascontiguousarray(d[1] / nrm[:, None])
        else:
            self.dq = self.dp = None
        self.wall_used = 0.0
        self.stop_at = -1.0

    def _load(self):
        z = np.load(self.path)  # own checkpoint; spec is stored as JSON (no pickle)
        saved = json.loads(str(z["spec"]))
        for k in self.KEYS:
            assert saved[k] == self.spec[k], f"spec mismatch for {k}: {saved[k]} vs {self.spec[k]}"
        for k in ("H0", "rec_blocks", "rec_E", "rec_Ebar", "rec_H", "rec_lam", "rec_rmin", "Esum",
                  "rmin", "logsum"):
            setattr(self, k, np.array(z[k]))
        self.q = np.ascontiguousarray(z["q"])
        self.p = np.ascontiguousarray(z["p"])
        self.block = int(z["block"])
        self.nsub = int(z["nsub"])
        self.n_total = int(z["n_total"])
        self.wall_used = float(z["wall_used"])
        self.stop_at = float(z["stop_at"]) if "stop_at" in z.files else -1.0
        if "dq" in z.files:
            self.dq = np.ascontiguousarray(z["dq"])
            self.dp = np.ascontiguousarray(z["dp"])
        else:
            self.dq = self.dp = None

    def save(self):
        d = dict(spec=np.array(json.dumps(self.spec)), q=self.q, p=self.p, H0=self.H0,
                 rec_blocks=self.rec_blocks, rec_E=self.rec_E, rec_Ebar=self.rec_Ebar,
                 rec_H=self.rec_H, rec_lam=self.rec_lam, rec_rmin=self.rec_rmin, Esum=self.Esum,
                 rmin=self.rmin, logsum=self.logsum, block=self.block, nsub=self.nsub,
                 n_total=self.n_total, wall_used=self.wall_used, stop_at=self.stop_at)
        if self.dq is not None:
            d.update(dq=self.dq, dp=self.dp)
        tmp = self.path.with_name(self.path.stem + "_tmp.npz")
        np.savez(tmp, **d)
        tmp.replace(self.path)

    @property
    def done(self):
        return self.block >= self.n_total

    def advance(self, budget=240.0, slab_max=None):
        sp = self.spec
        N, M = sp["N"], len(sp["seeds"])
        S, w = mode_matrix(N), omegas(N)
        C, D = drift_kick(sp["scheme"])
        a, b, dt = float(sp["alpha"]), float(sp["beta"]), float(sp["dt"])
        tau_b = self.nsub * dt
        if slab_max is None:  # aim at ~20 s per slab
            cost = 0.065e-6 * N_FORCE[sp["scheme"]] / 3 * self.nsub * M * (2.5 if self.dq is not None else 1)
            slab_max = max(1, int(20.0 / cost))
        Ecur = np.zeros_like(self.Esum)
        t_start = time.time()
        ri = int(np.searchsorted(self.rec_blocks, self.block, side="right"))
        while not self.done and time.time() - t_start < budget:
            target = self.rec_blocks[ri] if ri < self.rec_blocks.size else self.n_total
            nb = int(min(target - self.block, slab_max))
            if self.dq is None:
                advance_blocks(self.q, self.p, a, b, dt, C, D, self.nsub, nb, S, w, self.Esum, Ecur,
                               self.rmin)
            else:
                advance_blocks_tan(self.q, self.p, self.dq, self.dp, a, b, dt, C, D, self.nsub, nb,
                                   S, w, self.Esum, Ecur, self.rmin, self.logsum)
            self.block += nb
            if self.block == target and ri < self.rec_blocks.size:
                self.rec_E[ri] = Ecur
                self.rec_Ebar[ri] = self.Esum / self.block
                self.rec_H[ri] = hamiltonian(self.q, self.p, a, b)
                self.rec_lam[ri] = self.logsum / (self.block * tau_b)
                self.rec_rmin[ri] = self.rmin
                ri += 1
                if sp.get("early_stop"):  # scans: stop at 1.5 x the time when all seeds have xi_cum >= 0.9
                    t_now = self.block * tau_b
                    if self.stop_at < 0 and np.all(xi(shares(self.Esum)) >= 0.9):
                        self.stop_at = 1.5 * t_now
                    if 0 < self.stop_at <= t_now:
                        self.n_total = self.block
            if not np.all(np.isfinite(self.q)):
                print("  non-finite state; stopping")
                self.n_total = self.block
                break
        self.wall_used += time.time() - t_start
        self.save()
        return self.done

    def results(self):
        """dict with t (R,), xi_cum (R, M), xi_snap (R, M), relerr (R, M) (running max),
        lam (R, M), rmin, Ebar (R, M, N), E (R, M, N) -- only records already reached."""
        tau_b = self.nsub * self.spec["dt"]
        ok = np.isfinite(self.rec_H[:, 0])
        t = self.rec_blocks[ok] * tau_b
        Ebar, E = self.rec_Ebar[ok], self.rec_E[ok]
        err = np.maximum.accumulate(np.abs(self.rec_H[ok] - self.H0) / np.abs(self.H0), axis=0)
        return dict(t=t, xi_cum=xi(shares(Ebar)), xi_snap=xi(shares(E)), relerr=err,
                    lam=self.rec_lam[ok], rmin=self.rec_rmin[ok], Ebar=Ebar, E=E)


def run_until_done(spec, budget=240.0):
    """Advance a campaign within one process. Returns 0 if finished, 3 if more chunks are needed."""
    c = Campaign(spec)
    t0 = time.time()
    done = c.done or c.advance(budget)
    tau_b = c.nsub * spec["dt"]
    print(f"[{spec['name']}] t = {c.block * tau_b:.4g} / {spec['t_max']:.3g}  "
          f"({time.time() - t0:.0f} s this process, {c.wall_used:.0f} s total)  done={done}", flush=True)
    return 0 if done else 3


# ---------------------------------------------------------------- self tests
def _one(scheme, dt, t_end, alpha=1.0, beta=0.0, N=8, energy=0.5):
    q, p = initial_state(N, alpha, beta, energy, "lowk", 1, kmax=3)
    q, p = q[None, :].copy(), p[None, :].copy()
    C, D = drift_kick(scheme)
    S, w = mode_matrix(N), omegas(N)
    Es, Ec, rm = np.zeros((1, N)), np.zeros((1, N)), np.full(1, np.inf)
    advance_blocks(q, p, alpha, beta, dt, C, D, int(round(t_end / dt)), 1, S, w, Es, Ec, rm)
    return q[0], p[0]


def selftest():
    print("Order check (N=8, alpha=1, energy 0.5, modes 1-3, t=10): global error vs y6tj at dt=0.0025")
    ref_q, ref_p = _one("y6tj", 0.0025, 10.0)
    for scheme in ("lf2", "y4", "y6a", "y6tj"):
        dts = [0.2, 0.1, 0.05] if scheme != "lf2" else [0.02, 0.01, 0.005]
        errs = []
        for dt in dts:
            q, p = _one(scheme, dt, 10.0)
            errs.append(np.sqrt(np.sum((q - ref_q) ** 2 + (p - ref_p) ** 2)))
        o = [np.log2(errs[i] / errs[i + 1]) for i in range(2)]
        print(f"  {scheme:5s} dt={dts}: errors {['%.2e' % e for e in errs]}, observed order {o[0]:.2f}, {o[1]:.2f}")
    sys.path.insert(0, str(ROOT / "experiments" / "k1"))
    import fput as F
    N, eps = 32, 1e-3
    q0, p0 = initial_state(N, 1.0, 0.0, eps * N, "anchor")
    qf, pf = F._initial_state(N, 1.0, 0.0, eps * N, 1, 0, 0.0, None)
    print(f"  anchor IC vs fput.py: max|dq| = {np.max(np.abs(q0 - qf)):.1e}, max|dp| = {np.max(np.abs(p0 - pf)):.1e}")
    q1, _ = initial_state(N, 0.0, 1.0, 0.01 * N, "m1noise", seed=0, noise=1e-8)
    q2, _ = F._initial_state(N, 0.0, 1.0, 0.01 * N, 1, 0, 1e-8, None)
    print(f"  m1noise IC vs fput.py (seed 0, noise 1e-8): max|dq| = {np.max(np.abs(q1 - q2)):.1e}")
    t, Ek, err, info = F.run_fput(N, 1.0, 0.0, eps * N, t_max=1e3, dt=0.05, n_samples=2, full=True)
    q, p = q0[None, :].copy(), p0[None, :].copy()
    C, D = drift_kick("y4")
    S, w = mode_matrix(N), omegas(N)
    Es, Ec, rm = np.zeros((1, N)), np.zeros((1, N)), np.full(1, np.inf)
    advance_blocks(q, p, 1.0, 0.0, 0.05, C, D, 20, 1000, S, w, Es, Ec, rm)
    print(f"  y4 dt=0.05 to t=1e3 vs fput.py: max|dq| = {np.max(np.abs(q[0] - info['q'])):.1e};"
          f" E_1..3 {Ek[-1, :3]} vs {Ec[0, :3]}")
    # tangent map vs finite difference
    qa, pa = initial_state(N, 1.0, 0.0, 0.01 * N, "lowk", 3)
    qa, pa = qa[None, :].copy(), pa[None, :].copy()
    rng = np.random.default_rng(0)
    lq, lp = rng.standard_normal((1, N)), rng.standard_normal((1, N))
    n0 = np.sqrt((lq ** 2).sum() + (lp ** 2).sum())
    lq, lp = lq / n0, lp / n0
    h = 1e-8
    qb, pb = qa + h * lq, pa + h * lp
    qc, pc = qa.copy(), pa.copy()
    advance_blocks(qb, pb, 1.0, 0.0, 0.05, C, D, 20, 50, S, w, Es, Ec, rm)
    advance_blocks(qc, pc, 1.0, 0.0, 0.05, C, D, 20, 50, S, w, Es, Ec, rm)
    fd = np.sqrt(((qb - qc) ** 2).sum() + ((pb - pc) ** 2).sum()) / h
    ls = np.zeros(1)
    advance_blocks_tan(qa, pa, lq, lp, 1.0, 0.0, 0.05, C, D, 20, 50, S, w, Es, Ec, rm, ls)
    print(f"  tangent map: growth over t=50 linearised {np.exp(ls[0]):.6f} vs finite difference {fd:.6f};"
          f" same trajectory: {np.max(np.abs(qa - qc)):.1e}")


def bench():
    N = 32
    S, w = mode_matrix(N), omegas(N)
    for scheme in ("y4", "y6a"):
        C, D = drift_kick(scheme)
        for M in (1, 8):
            q = np.tile(initial_state(N, 1.0, 0.0, 0.032, "anchor")[0][None, :], (M, 1))
            p = np.zeros_like(q)
            Es, Ec, rm = np.zeros((M, N)), np.zeros((M, N)), np.full(M, np.inf)
            advance_blocks(q, p, 1.0, 0.0, 0.05, C, D, 20, 10, S, w, Es, Ec, rm)
            nb = 80000 // M
            t0 = time.perf_counter()
            advance_blocks(q, p, 1.0, 0.0, 0.05, C, D, 20, nb, S, w, Es, Ec, rm)
            el = time.perf_counter() - t0
            dq, dp, ls = np.ones_like(q) * 0.01, np.zeros_like(q), np.zeros(M)
            advance_blocks_tan(q, p, dq, dp, 1.0, 0.0, 0.05, C, D, 20, 10, S, w, Es, Ec, rm, ls)
            t0 = time.perf_counter()
            advance_blocks_tan(q, p, dq, dp, 1.0, 0.0, 0.05, C, D, 20, nb, S, w, Es, Ec, rm, ls)
            el2 = time.perf_counter() - t0
            print(f"  {scheme} M={M}: {el / (nb * 20 * M) * 1e6:.4f} us/step/traj (incl. 1 mode-energy"
                  f" sample per 20 steps); with tangent {el2 / (nb * 20 * M) * 1e6:.4f}")


if __name__ == "__main__":
    {"selftest": selftest, "bench": bench}[sys.argv[1] if len(sys.argv) > 1 else "selftest"]()
