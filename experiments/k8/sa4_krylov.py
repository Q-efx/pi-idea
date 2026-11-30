"""K8.sa4 D3: the random-field XXZ chain of K6 (sa3_chain.py) at N = 14-20 with Krylov/Chebyshev time
evolution: does the time-averaged equality meter tend to 1, and does "snapshot = e^(gamma-1) x time
average" (K6 claim 32) hold at larger N?

Model (identical to K6 sa3_chain.py): H = J sum_i (Sx Sx + Sy Sy + Delta Sz Sz)_{i,i+1} + sum_i h_i Sz_i,
h_i ~ U[-W, W], J = Delta = 1, open ends, sector Sz = 0 (D = C(N, N/2)). Starts: 3 "mid" product
configurations per realisation, drawn from the 12 configurations (not Neel) whose <s|H|s> is closest to
Tr H / D (K6's rule). Meters over the D configuration shares p_s:
    snapshot meter   = < e^{S(p(t))} / D >_t        (K6: 24 times in [200, 2000])
    time-avg meter   = e^{S(m)} / D, m_s = sum_n |c_n|^2 |<s|n>|^2   (diagonal ensemble, exact only by ED)
    factorisation ratio = snapshot / (e^{gamma-1} x time-avg meter)  (K6 claim 32: -> 1)

Time evolution: Chebyshev expansion of exp(-i H dt) (Bessel coefficients, truncated below 1e-15; spectral
bounds from Lanczos (eigsh) plus a 2% margin), sparse H (CSR), the 3 starts evolved as one block. The
accuracy is checked against full diagonalisation at N = 14 (`check`).

Time-average estimator for N >= 16 (no eigenvectors): m_hat = mean of p(t_k) over K samples t_k = t0 + k dt.
If the K samples are independent and p_s(t)/m_s ~ Exp(1) (complex Porter-Thomas, K6 claim 30), then
m_hat_s/m_s ~ Gamma(K)/K and E[S(m_hat)] = S(m) - (psi(K+1) - ln K) (same algebra as claim 32, which is
the case K = 1). Corrected estimator: meter_hat x exp(psi(K+1) - ln K). Its residual bias is MEASURED at
N = 10-14, where the same sampled estimator is compared with the exact diagonal ensemble (`ed`).

Envelope model (Gaussian local density of states, LDOS; a prediction made before the N >= 16 runs): each
configuration s has an LDOS with mean eps_s = <s|H|s> and variance sig_s^2 = sum_{t != s} H_ts^2
(= (J/2)^2 x number of flippable bonds). Taking it Gaussian, rho = (1/D) sum_s rho_s, and the ETH envelope
<|<s|n>|^2> = rho_s(E_n)/(D rho(E_n)), the diagonal ensemble is m_s = (1/D) int rho_0 rho_s / rho dE.
For N -> infinity (all variances ~ N) this gives an N-independent meter (1+x)^(-1/2) exp(x/(2(1+x))),
x = r^2/(2r+1), r = var(eps_s)/sig^2: about 0.974 at W = 1 and 0.993 at W = 0.5, i.e. NOT 1.

    .venv/bin/python experiments/k8/sa4_krylov.py check                    # Chebyshev vs ED, N = 14
    .venv/bin/python experiments/k8/sa4_krylov.py ed N W r0 r1             # ED reference + estimator calibration
    .venv/bin/python experiments/k8/sa4_krylov.py kry N W r0 r1            # Chebyshev runs (realisations r0..r1-1)
    .venv/bin/python experiments/k8/sa4_krylov.py model N W r0 r1          # envelope model only (no dynamics)
Each call appends one row per (realisation, start) to experiments/k8/sa4_chain_<mode>.csv; keep each call
< 5 min (choose r1 - r0). Realisation r uses default_rng([N, round(10 W), r, 8]) (fields, then starts).
"""
import sys
import time
from math import comb
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.special import jv, digamma

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "experiments" / "k8"
if len(sys.argv) > 1 and sys.argv[-1] == "--scratch":  # test runs: write CSVs elsewhere
    import tempfile
    OUT = Path(tempfile.gettempdir())
    sys.argv.pop()
J, DELTA = 1.0, 1.0
GAMMA = np.euler_gamma
T0, DT, K = 500.0, 25.0, 160           # sample times t0 + k dt, k = 0..K-1  (window [500, 4475])
LATE = np.linspace(200, 2000, 24)      # K6's snapshot times
NSTART = 3


# ------------------------------------------------------------------ model
def basis(N):
    from itertools import combinations
    st = np.array(sorted(sum(1 << i for i in c) for c in combinations(range(N), N // 2)), dtype=np.int64)
    spins = ((st[:, None] >> np.arange(N)) & 1).astype(np.int8)
    return st, spins


def realisation(N, W, r):
    rng = np.random.default_rng([N, int(round(10 * W)), r, 8])
    h = rng.uniform(-W, W, N)
    return h, rng


def hamiltonian(N, h, st, spins):
    D = st.size
    sz = spins.astype(float) - 0.5
    diag = J * DELTA * np.sum(sz[:, :-1] * sz[:, 1:], axis=1) + sz @ h
    rows, cols = [np.arange(D)], [np.arange(D)]
    vals = [diag]
    nflip = np.zeros(D)
    for i in range(N - 1):
        m = spins[:, i] != spins[:, i + 1]
        rr = np.nonzero(m)[0]
        cc = np.searchsorted(st, st[rr] ^ ((1 << i) | (1 << (i + 1))))
        rows.append(rr)
        cols.append(cc)
        vals.append(np.full(rr.size, J / 2))
        nflip += m
    H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))
    return H, diag, (J / 2) ** 2 * nflip


def mid_starts(N, st, diag, rng):
    neel = sum(1 << i for i in range(0, N, 2))
    s_neel = int(np.searchsorted(st, neel))
    order = np.argsort(np.abs(diag - diag.mean()))
    cands = [s for s in order[:12] if s != s_neel]
    return rng.choice(cands, size=NSTART, replace=False)


def meter(p):
    q = p[p > 0]
    return np.exp(-np.sum(q * np.log(q))) / p.size


def envelope_model(diag, var, starts, ngrid=1500, chunk=4000):
    """Gaussian-LDOS (ETH envelope) diagonal ensemble for each start; returns the model meters."""
    sig = np.sqrt(var)
    lo, hi = np.min(diag - 7 * sig), np.max(diag + 7 * sig)
    E = np.linspace(lo, hi, ngrid)
    dE = E[1] - E[0]
    D = diag.size
    rho = np.zeros(ngrid)
    for a in range(0, D, chunk):
        b = min(D, a + chunk)
        g = np.exp(-0.5 * ((E[None, :] - diag[a:b, None]) / sig[a:b, None]) ** 2) / (np.sqrt(2 * np.pi) * sig[a:b, None])
        rho += g.sum(axis=0)
    rho /= D
    out = []
    for s0 in starts:
        r0 = np.exp(-0.5 * ((E - diag[s0]) / sig[s0]) ** 2) / (np.sqrt(2 * np.pi) * sig[s0])
        wgt = np.where(rho > 1e-300, r0 / np.maximum(rho, 1e-300), 0.0) * dE
        m = np.empty(D)
        for a in range(0, D, chunk):
            b = min(D, a + chunk)
            g = np.exp(-0.5 * ((E[None, :] - diag[a:b, None]) / sig[a:b, None]) ** 2) / (np.sqrt(2 * np.pi) * sig[a:b, None])
            m[a:b] = g @ wgt / D
        m /= m.sum()
        out.append(meter(m))
    return np.array(out)


# ------------------------------------------------------------------ Chebyshev propagator
def bounds(H):
    emin = eigsh(H, k=1, which="SA", tol=1e-8, return_eigenvectors=False)[0]
    emax = eigsh(H, k=1, which="LA", tol=1e-8, return_eigenvectors=False)[0]
    return emin, emax


class Cheb:
    def __init__(self, H, dt, bnd, tol=1e-15):
        emin, emax = bnd
        w = emax - emin
        self.a = 0.5 * w * 1.02
        self.b = 0.5 * (emax + emin)
        self.Hs = ((H - self.b * sp.identity(H.shape[0], format="csr")) / self.a).tocsr()
        x = self.a * dt
        kmax = int(x + 15 * x ** (1 / 3) + 40)
        c = jv(np.arange(kmax), x)
        while abs(c[-1]) < tol and kmax > 10:
            kmax -= 1
            c = c[:kmax]
        self.c = c * (2.0 * (-1j) ** np.arange(kmax))
        self.c[0] /= 2.0
        self.phase = np.exp(-1j * self.b * dt)
        self.nterms = kmax

    def step(self, psi):
        """psi -> exp(-i H dt) psi; psi of shape (D, m)."""
        t0 = psi
        t1 = self.Hs @ psi
        acc = self.c[0] * t0 + self.c[1] * t1
        for k in range(2, self.nterms):
            t2 = 2.0 * (self.Hs @ t1) - t0
            acc += self.c[k] * t2
            t0, t1 = t1, t2
        return self.phase * acc


def evolve_to(H, psi, t, bnd, cache, dt_max=25.0):
    """exp(-i H t) psi with Chebyshev steps of length <= dt_max (propagators cached by step length)."""
    n = int(np.ceil(t / dt_max - 1e-9))
    if n == 0:
        return psi
    key = round(t / n, 9)
    if key not in cache:
        cache[key] = Cheb(H, t / n, bnd)
    for _ in range(n):
        psi = cache[key].step(psi)
    return psi


# ------------------------------------------------------------------ runs
def bias_factor(Kn):
    return np.exp(digamma(Kn + 1) - np.log(Kn))


class Acc:
    """Running sums for the sampled estimators (no storage of the K share vectors)."""
    def __init__(self, D, Kn):
        self.s1, self.s2, self.k, self.Kn, self.snap = np.zeros(D), np.zeros(D), 0, Kn, 0.0

    def add(self, p):
        (self.s1 if self.k < self.Kn // 2 else self.s2)[:] += p
        self.snap += meter(p)
        self.k += 1

    def stats(self):
        Kn, h = self.k, self.Kn // 2
        raw = meter((self.s1 + self.s2) / Kn)
        half1 = meter(self.s1 / h) * bias_factor(h)
        half2 = meter(self.s2 / (Kn - h)) * bias_factor(Kn - h)
        return raw, raw * bias_factor(Kn), half1, half2, self.snap / Kn


def append_rows(fname, header, rows):
    path = OUT / fname
    new = not path.exists()
    with open(path, "a") as f:
        if new:
            f.write(header + "\n")
        for r in rows:
            f.write(",".join(str(x) for x in r) + "\n")


HEAD = ("mode,N,W,real,start,D,model_meter,ta_exact,ta_raw,ta_corr,ta_half1,ta_half2,snap_samples,"
        "snap_late,ratio_exact,ratio_corr,deff,cheb_terms,seconds")


def run_ed(N, W, r0, r1):
    st, spins = basis(N)
    t_all = time.time()
    for r in range(r0, r1):
        t0 = time.time()
        h, rng = realisation(N, W, r)
        H, diag, var = hamiltonian(N, h, st, spins)
        starts = mid_starts(N, st, diag, rng)
        E, V = np.linalg.eigh(H.toarray())
        model = envelope_model(diag, var, starts)
        rows = []
        for j, s0 in enumerate(starts):
            c = V[s0]
            m = (V ** 2) @ (c ** 2)
            ta = meter(m)
            acc = Acc(st.size, K)
            for t in T0 + DT * np.arange(K):
                acc.add(np.abs(V @ (c * np.exp(-1j * E * t))) ** 2)
            raw, corr, h1, h2, snap = acc.stats()
            late = np.mean([meter(np.abs(V @ (c * np.exp(-1j * E * t))) ** 2) for t in LATE])
            rows.append(["ed", N, W, r, int(s0), st.size, f"{model[j]:.6f}", f"{ta:.6f}", f"{raw:.6f}",
                         f"{corr:.6f}", f"{h1:.6f}", f"{h2:.6f}", f"{snap:.6f}", f"{late:.6f}",
                         f"{late / (np.exp(GAMMA - 1) * ta):.6f}", f"{snap / (np.exp(GAMMA - 1) * corr):.6f}",
                         f"{1 / np.sum(c ** 4):.1f}", 0, f"{time.time() - t0:.1f}"])
        append_rows("sa4_chain_ed.csv", HEAD, rows)
        print(f"ed N={N} W={W} r={r}: exact {[x[7] for x in rows]} corr {[x[9] for x in rows]} "
              f"model {[x[6] for x in rows]} ({time.time() - t0:.1f} s)", flush=True)
    print(f"total {time.time() - t_all:.0f} s")


def run_kry(N, W, r0, r1, jsel=None):
    """jsel: optional subset of the 3 start indices (N = 20: one start per process keeps it < 5 min)."""
    st, spins = basis(N)
    t_all = time.time()
    for r in range(r0, r1):
        t0 = time.time()
        h, rng = realisation(N, W, r)
        H, diag, var = hamiltonian(N, h, st, spins)
        starts = mid_starts(N, st, diag, rng)
        if jsel is not None:
            starts = starts[list(jsel)]
        ns = len(starts)
        model = envelope_model(diag, var, starts)
        D = st.size
        psi = np.zeros((D, ns), dtype=complex)
        psi[starts, np.arange(ns)] = 1.0
        # K6 snapshot times (200 ... 2000), then the sampling window t0 + k dt
        bnd, cache = bounds(H), {}
        t_now, late = 0.0, []
        for t in LATE:
            psi = evolve_to(H, psi, t - t_now, bnd, cache)
            t_now = t
            late.append([meter(np.abs(psi[:, j]) ** 2) for j in range(ns)])
        psi = evolve_to(H, psi, T0 - t_now, bnd, cache)
        t_now = T0
        ch = Cheb(H, DT, bnd)
        accs = [Acc(D, K) for _ in range(ns)]
        for k in range(K):
            if k > 0:
                psi = ch.step(psi)
            for j in range(ns):
                accs[j].add(np.abs(psi[:, j]) ** 2)
        norm_err = np.max(np.abs(np.linalg.norm(psi, axis=0) - 1))
        late = np.array(late).mean(axis=0)
        rows = []
        for j in range(ns):
            raw, corr, h1, h2, snap = accs[j].stats()
            rows.append(["kry", N, W, r, int(starts[j]), D, f"{model[j]:.6f}", "nan", f"{raw:.6f}", f"{corr:.6f}",
                         f"{h1:.6f}", f"{h2:.6f}", f"{snap:.6f}", f"{late[j]:.6f}", "nan",
                         f"{snap / (np.exp(GAMMA - 1) * corr):.6f}", "nan", ch.nterms, f"{time.time() - t0:.1f}"])
        append_rows("sa4_chain_kry.csv", HEAD, rows)
        print(f"kry N={N} W={W} r={r}: corr {[x[9] for x in rows]} halves {[(x[10], x[11]) for x in rows]} "
              f"snap {[x[12] for x in rows]} model {[x[6] for x in rows]} |norm-1| {norm_err:.1e} "
              f"({time.time() - t0:.1f} s, {ch.nterms} terms/step)", flush=True)
    print(f"total {time.time() - t_all:.0f} s")


def run_model(N, W, r0, r1):
    st, spins = basis(N)
    for r in range(r0, r1):
        t0 = time.time()
        h, rng = realisation(N, W, r)
        H, diag, var = hamiltonian(N, h, st, spins)
        starts = mid_starts(N, st, diag, rng)
        model = envelope_model(diag, var, starts)
        append_rows("sa4_chain_model.csv", "mode,N,W,real,start,D,model_meter,seconds",
                    [["model", N, W, r, int(s), st.size, f"{model[j]:.6f}", f"{time.time() - t0:.1f}"]
                     for j, s in enumerate(starts)])
        print(f"model N={N} W={W} r={r}: {np.round(model, 4)} ({time.time() - t0:.1f} s)", flush=True)


def check(N=14, W=1.0, r=0):
    """Chebyshev vs exact diagonalisation: state error at several times; time per step."""
    st, spins = basis(N)
    h, rng = realisation(N, W, r)
    H, diag, var = hamiltonian(N, h, st, spins)
    starts = mid_starts(N, st, diag, rng)
    E, V = np.linalg.eigh(H.toarray())
    psi = np.zeros((st.size, NSTART), dtype=complex)
    psi[starts, np.arange(NSTART)] = 1.0
    lines = ["t,max_state_error,max_share_error,max_meter_error"]
    t_now = 0.0
    tic = time.time()
    bnd, cache = bounds(H), {}
    print(f"Lanczos bounds {bnd[0]:.6f} {bnd[1]:.6f} vs exact {E[0]:.6f} {E[-1]:.6f}")
    for t in (1.0, 10.0, 200.0, 500.0, 2000.0, 4475.0):
        psi = evolve_to(H, psi, t - t_now, bnd, cache)
        t_now = t
        err, perr, merr = 0.0, 0.0, 0.0
        for j, s0 in enumerate(starts):
            ex = V @ (V[s0] * np.exp(-1j * E * t))
            err = max(err, np.max(np.abs(psi[:, j] - ex)))
            perr = max(perr, np.max(np.abs(np.abs(psi[:, j]) ** 2 - np.abs(ex) ** 2)))
            merr = max(merr, abs(meter(np.abs(psi[:, j]) ** 2) - meter(np.abs(ex) ** 2)))
        lines.append(f"{t},{err:.3e},{perr:.3e},{merr:.3e}")
        print(f"t = {t:7.1f}: max |psi_cheb - psi_exact| = {err:.2e}, share error {perr:.1e}, meter error {merr:.1e}")
    print(f"Chebyshev wall {time.time() - tic:.1f} s for t = 4475 (3 starts), D = {st.size}, nnz = {H.nnz}")
    (OUT / "sa4_chain_check.csv").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a or a[0] == "check":
        check()
    else:
        fn = {"ed": run_ed, "kry": run_kry, "model": run_model}[a[0]]
        extra = ([tuple(int(x) for x in a[5].split(','))] if len(a) > 5 and a[0] == 'kry' else [])
        fn(int(a[1]), float(a[2]), int(a[3]), int(a[4]), *extra)
