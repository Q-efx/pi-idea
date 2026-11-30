"""K6 lead: independent re-check of the key subagent numbers, with code written from scratch.

Nothing is imported from experiments/k6/sa*.py or from round-1 track code (only common.py constants).
Each check prints PASS/FAIL with the measured value and the target. Run from the project root (~1-2 min):

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .venv/bin/python experiments/k6/k6_verify.py

Sections: A tick table (T1), B observability (T1), C turns (T1b), D ticks per energy (T2),
E ring clock / TUR (T3), F revivals and near-returns (T4), G quantum equalisation (B1), H K1 leftovers (B4).
(The long FPUT re-check of B2 is a separate script: k6_verify_fput.py.)
"""
import sys
from math import gcd
from functools import reduce
from pathlib import Path

import numpy as np
from scipy.linalg import expm, eigh
from scipy.optimize import minimize_scalar
from scipy import constants as K

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import h, hbar, c, e, m_e  # noqa: E402

RESULTS = []


def check(name, value, target, rtol=None, atol=None, cond=None):
    if cond is None:
        tol = (atol or 0.0) + (rtol or 0.0) * abs(target)
        cond = abs(value - target) <= tol
    RESULTS.append((name, bool(cond)))
    vs = f"{value:.6g}" if isinstance(value, (float, int, np.floating, np.integer)) else str(value)
    ts = f"{target:.6g}" if isinstance(target, (float, int, np.floating, np.integer)) else str(target)
    print(f"  [{'PASS' if cond else 'FAIL'}] {name}: {vs}  (target {ts})")


rng = np.random.default_rng(20261130)

# ---------------------------------------------------------------- A tick table
print("A  tick table (T1)")
check("electron Compton tick h/(m_e c^2) [s]", h / (m_e * c**2), 8.0933e-21, rtol=1e-4)
check("ZB / pi-ring relative tick h/(2 m_e c^2) [s]", h / (2 * m_e * c**2), 4.0466e-21, rtol=1e-4)
check("Cs-133 tick 1/9192631770 Hz [s]", 1 / 9192631770, 1.08783e-10, rtol=1e-5)
check("Cs-133 h*nu [eV]", h * 9192631770 / e, 3.8018e-5, rtol=1e-4)
f1s2s = 2466061413187035.0                     # Parthey et al. PRL 107, 203001 (2011)
check("H 1S-2S tick [s]", 1 / f1s2s, 4.0550e-16, rtol=1e-4)
check("H 1S-2S h*f [eV]", h * f1s2s / e, 10.199, rtol=1e-4)
dE60 = h / 60.0
check("user's 60 s tick: Delta E = h/60 s [J]", dE60, 1.1043e-35, rtol=1e-4)
check("  ... in eV", dE60 / e, 6.893e-17, rtol=1e-3)
check("  ... as a mass dE/c^2 [kg]", dE60 / c**2, 1.2287e-52, rtol=1e-4)
gp = K.physical_constants["proton gyromag. ratio"][0]
check("  ... proton spin Larmor field for a 60 s tick [nT]", 2 * np.pi / (60 * gp) * 1e9, 0.391, rtol=2e-3)
check("1 kg <-> c^2/h [Hz]", c**2 / h, 1.3564e50, rtol=1e-4)
check("complete ticks per second per joule, 2/h", 2 / h, 3.018e33, rtol=1e-3)
check("single 100% changes per second per joule, 4/h (Lloyd 2E/(pi hbar))", 2 / (np.pi * hbar), 6.037e33, rtol=1e-3)

# ---------------------------------------------------------------- B observability
print("B  observability (T1)")
d = 6
A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
H = (A + A.conj().T) / 2
psi0 = rng.normal(size=d) + 1j * rng.normal(size=d)
psi0 /= np.linalg.norm(psi0)
Ubasis = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]   # random measurement basis
worst = 0.0
for C in (1.0, 37.0, 1000.0):
    for t in (0.3, 1.7, 5.0):
        P1 = np.abs(Ubasis.conj().T @ (expm(-1j * H * t) @ psi0)) ** 2
        P2 = np.abs(Ubasis.conj().T @ (expm(-1j * (H + C * np.eye(d)) * t) @ psi0)) ** 2
        worst = max(worst, np.abs(P1 - P2).max())
check("H -> H + C*1 changes no probability (max over C<=1e3, t<=5)", worst, 0.0, atol=1e-9)

# ---------------------------------------------------------------- C turns
print("C  turns (T1b)")
R = lambda th: np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
sz = np.diag([1.0, -1.0])
U = lambda th: expm(-1j * th * sz / 2)
th = rng.uniform(-10, 10, 50)
check("SO(2): R(th)^-1 = R(-th) (max dev, 50 angles)", max(np.abs(np.linalg.inv(R(x)) - R(-x)).max() for x in th), 0, atol=1e-12)
check("SO(2): R(+2pi) = R(-2pi) = identity", max(np.abs(R(2 * np.pi) - np.eye(2)).max(), np.abs(R(-2 * np.pi) - np.eye(2)).max()), 0, atol=1e-14)
check("SU(2): U(2pi) = -1", np.abs(U(2 * np.pi) + np.eye(2)).max(), 0, atol=1e-14)
check("SU(2): U(4pi) = +1", np.abs(U(4 * np.pi) - np.eye(2)).max(), 0, atol=1e-14)
check("number: (2pi)^-1", 1 / (2 * np.pi), 0.159155, rtol=1e-5)
check("number: 2*pi^-1 = 2/pi (precedence)", 2 / np.pi, 0.636620, rtol=1e-5)


# ---------------------------------------------------------------- D ticks per energy
print("D  ticks per energy above E0 (T2), units hbar = 1, integer levels, lowest occupied = 0")


def amp(levels, p, t):
    return (p[None, :] * np.exp(-1j * np.outer(t, levels))).sum(1)


def fmin_period(levels, p, g):
    T = 2 * np.pi / g
    t = np.linspace(0, T, 4097)
    a = np.abs(amp(levels, p, t))
    i = int(np.argmin(a))
    lo, hi = t[max(i - 1, 0)], t[min(i + 1, len(t) - 1)]
    r = minimize_scalar(lambda x: abs(amp(levels, p, np.array([x]))[0]), bounds=(lo, hi), method="bounded",
                        options={"xatol": 1e-13})
    return min(a.min(), r.fun) ** 2


viol_env, n_states = 0, 0
for _ in range(3000):
    dd = rng.integers(2, 7)
    lv = np.sort(np.concatenate([[0], rng.choice(np.arange(1, 13), dd - 1, replace=False)]))
    p = rng.dirichlet(np.ones(dd) * rng.choice([0.3, 1.0, 3.0]))
    g = reduce(gcd, [int(x) for x in lv[1:]])
    Fm = fmin_period(lv, p, g)
    r = g / (2 * (p * lv).sum())                       # (ticks/s) / (2<E-E0>/h)
    n_states += 1
    if r > 1 / (1 - np.sqrt(Fm)) * (1 + 1e-9):
        viol_env += 1
check(f"return envelope r <= 1/(1-sqrt(F_min)): violations in {n_states} random periodic states", viol_env, 0, atol=0)
check("99/1 two-level state: return ticks exceed 2<E-E0>/h by", 1 / (2 * 0.01), 50.0, atol=1e-12)
# complete ticks built as (1 + 2a z + z^2) Q(z): zero on the unit circle at cos(phi) = -a, phi != pi
viol_half, n_c, max_r = 0, 0, 0.0
for _ in range(3000):
    a_ = rng.uniform(-0.95, 0.95)
    deg = rng.integers(0, 5)
    Q = rng.uniform(0, 1, deg + 1) * (rng.uniform(size=deg + 1) < 0.7)
    Q[0] = rng.uniform(0.2, 1.0)
    P = np.convolve([1.0, 2 * a_, 1.0], Q)
    if (P < -1e-15).any():
        continue
    P = np.clip(P, 0, None)
    lv = np.nonzero(P > 1e-14)[0]
    if reduce(gcd, [int(x) for x in lv[1:]]) != 1:
        continue
    p = P[lv] / P[lv].sum()
    n_c += 1
    r = 1 / (2 * (p * lv).sum())
    max_r = max(max_r, r)
    if r > 0.5 + 1e-12:
        viol_half += 1
check(f"off-midpoint complete ticks: r <= 1/2 (violations in {n_c})", viol_half, 0, atol=0)
check("  ... best off-midpoint r (equality needs {0,1,2}, p0 = p2)", max_r, 0.5, atol=1e-12, cond=max_r <= 0.5 + 1e-12)
check("  ... {0,1,2} with p = (0.3, 0.4, 0.3): orthogonal at cos(phi) = -2/3, r =", 1 / (2 * (0.4 + 0.6)), 0.5, atol=1e-15)

# ---------------------------------------------------------------- E ring clock
print("E  ring clock and TUR (T3): own tilted generator, finite differences of the top eigenvalue")


def ring_stats(kp, km):
    """Return (precision per tick, entropy per tick A) for a ring with forward kp[i] (i->i+1), backward km[i] (i->i-1)."""
    n = len(kp)

    def lam(s):
        L = np.zeros((n, n))
        for i in range(n):
            L[(i + 1) % n, i] += kp[i] * np.exp(s)
            L[(i - 1) % n, i] += km[i] * np.exp(-s)
            L[i, i] -= kp[i] + km[i]
        if n == 2:   # both neighbours coincide; still correct as a 2-state ring with two parallel edges
            pass
        return np.max(np.linalg.eigvals(L).real)

    hs = 2e-3
    l1, l2, l0 = lam(hs), lam(-hs), lam(0.0)
    l3, l4 = lam(2 * hs), lam(-2 * hs)
    J = (8 * (l1 - l2) - (l3 - l4)) / (12 * hs)                  # steps per unit time
    V = (-l3 + 16 * l1 - 30 * l0 + 16 * l2 - l4) / (12 * hs**2)
    A = float(np.sum(np.log(kp / km)))
    return n * J / V, A                                          # precision per lap = N J / V


for N_, A_ in [(3, 0.5), (5, 4.0), (10, 20.0)]:
    km = np.ones(N_)
    kp = km * np.exp(A_ / N_)
    prec, A = ring_stats(kp, km)
    check(f"uniform ring N={N_}, A={A_}: precision/tick = N tanh(A/2N)", prec, N_ * np.tanh(A_ / (2 * N_)), rtol=2e-6)
vt, vf, vc, minratio, maxratio = 0, 0, 0, 9.0, 0.0
for _ in range(300):
    N_ = int(rng.integers(2, 11))
    A_ = float(np.exp(rng.uniform(np.log(0.05), np.log(30))))
    km = np.exp(rng.uniform(-1.0, 1.0, N_))
    w = rng.dirichlet(3 * np.ones(N_))
    kp = km * np.exp(A_ * w)
    sc = kp.max()                      # rescale time (precision and A are invariant) for a well-conditioned generator
    prec, A = ring_stats(kp / sc, km / sc)
    ratio = prec / (A / 2)
    minratio, maxratio = min(minratio, ratio), max(maxratio, ratio)
    vt += ratio > 1 + 1e-5
    vf += prec < np.tanh(A / 2) * (1 - 1e-5)
    vc += prec > N_ * np.tanh(A / (2 * N_)) * (1 + 1e-5)
check("TUR precision <= Sigma/2k_B: violations in 300 random rings", vt, 0, atol=0)
check("floor precision >= tanh(A/2): violations", vf, 0, atol=0)
check("cap precision <= N tanh(A/2N): violations", vc, 0, atol=0)
print(f"     (TUR ratio range in this sample: {minratio:.4f} ... {maxratio:.6f})")
# reversible circle: A = 0 -> zero mean drift
km = np.exp(rng.uniform(-1, 1, 7))
kp = km.copy()
kp[0] *= 3.0
kp[3] /= 3.0     # non-uniform but A = 0
n = 7
L = np.zeros((n, n))
for i in range(n):
    L[(i + 1) % n, i] += kp[i]
    L[(i - 1) % n, i] += km[i]
    L[i, i] -= kp[i] + km[i]
wv, vv = np.linalg.eig(L)
pst = np.real(vv[:, np.argmax(wv.real)])
pst /= pst.sum()
Jnet = sum(pst[i] * kp[i] - pst[(i + 1) % n] * km[(i + 1) % n] for i in range(1))
check("A = 0 ring (non-uniform rates): net current", abs(Jnet), 0.0, atol=1e-12)

# ---------------------------------------------------------------- F revivals
print("F  revivals and near-returns (T4)")
nn = np.arange(1, 13)
cc = rng.normal(size=12) + 1j * rng.normal(size=12)
cc /= np.linalg.norm(cc)
En = nn**2 * np.pi**2 / 2
check("box (hbar=m=L=1): psi(4/pi) = psi(0), max |dc|", np.abs(cc * np.exp(-1j * En * 4 / np.pi) - cc).max(), 0, atol=1e-12)
n = np.arange(1, 42)
p = np.exp(-(n - 20.0) ** 2 / (2 * 2.0**2))
p /= p.sum()
eps = 1e-5


def F_tau(tau, eps_, n=n, p=p):
    return abs((p * np.exp(-2j * np.pi * (n**2 + eps_ * n**3) * tau)).sum()) ** 2


res = minimize_scalar(lambda x: -F_tau(x, eps), bounds=(0.99, 1.01), method="bounded", options={"xatol": 1e-14})
cov = np.cov(np.vstack([n**2, n**3]), aweights=p, bias=True)
Rres = cov[1, 1] - cov[0, 1] ** 2 / cov[0, 0]
check("perturbed box (n0=20, sigma=2, eps=1e-5): (1-F_max)/(4 pi^2 eps^2 R)", (1 + res.fun) / (4 * np.pi**2 * eps**2 * Rres), 1.0, rtol=0.01)
check("rational eps = 1/7 (p, q odd): exact revival at 3.5 T_rev, F =", F_tau(3.5, 1 / 7), 1.0, atol=1e-10)
check("rational eps = 2/7: no revival at 3.5 T_rev (F < 0.5)", F_tau(3.5, 2 / 7), 0.0, cond=F_tau(3.5, 2 / 7) < 0.5)
check("rational eps = 2/7: exact revival at 7 T_rev, F =", F_tau(7.0, 2 / 7), 1.0, atol=1e-10)
# records of the M = 4 box (levels 1..4, equal weights, eps = golden-ratio conjugate)
gold = (np.sqrt(5) - 1) / 2
n4 = np.arange(1, 5)
p4 = np.full(4, 0.25)
fr = n4**2 + gold * n4**3


def delta(tau):
    a = np.abs((p4[None, :] * np.exp(-2j * np.pi * np.outer(np.atleast_1d(tau), fr))).sum(1))
    return np.sqrt(np.clip(2 * (1 - np.minimum(a, 1.0)), 0, None))   # min over global phase of ||psi - e^{i chi} psi0||


best = []
for t0 in range(0, 200):
    t = np.linspace(t0 + 0.3 if t0 == 0 else t0, t0 + 1, 40001)
    dl = delta(t)
    loc = np.nonzero((dl[1:-1] < dl[:-2]) & (dl[1:-1] <= dl[2:]) & (dl[1:-1] < 0.1))[0] + 1
    for i in loc:
        r = minimize_scalar(lambda x: delta(x)[0], bounds=(t[i - 1], t[i + 1]), method="bounded", options={"xatol": 1e-12})
        best.append((r.x, r.fun))
best.sort()
records, cur = [], 9.0
for tt, dd in best:
    if dd < cur:
        records.append((tt, dd))
        cur = dd
print("     records (tau, delta):", ", ".join(f"({a:.3f}, {b:.4f})" for a, b in records))
for tau_p, d_p in [(10.5, 0.0614), (44.5, 0.0145), (188.5, 0.00342)]:
    near = [(a, b) for a, b in best if abs(a - tau_p) < 0.05]
    dd = min(b for a, b in near) if near else np.inf
    check(f"M=4 box near-return at tau ~ {tau_p}: delta", dd, d_p, rtol=0.02)
check("records with delta < 0.02 sit at tau = 44.5 and 188.5", [float(round(a, 1)) for a, b in records if b < 0.02], [44.5, 188.5],
      cond=[round(a, 1) for a, b in records if b < 0.02] == [44.5, 188.5])

# ---------------------------------------------------------------- G quantum equalisation
print("G  quantum equalisation (B1)")


def meter(prob):
    prob = prob / prob.sum()
    m = prob > 0
    return float(np.exp(-(prob[m] * np.log(prob[m])).sum()) / prob.size)


D = 1500
Ag = rng.normal(size=(D, D))
Hg = (Ag + Ag.T) / np.sqrt(2 * D)
wg, vg = eigh(Hg)
c0 = vg[0, :].copy()                       # start = basis vector e_0
snaps = [meter(np.abs(vg @ (c0 * np.exp(-1j * wg * t))) ** 2) for t in np.linspace(40, 80, 9)]
check("GOE D=1500 snapshot meter e^S/D -> e^(gamma-1) = 0.6552", float(np.mean(snaps)), np.exp(np.euler_gamma - 1), atol=0.01)
eigm = np.mean([meter(vg[:, k] ** 2) for k in range(0, D, 7)])
check("GOE eigenvector meter -> 2 e^(gamma-2) = 0.4821", float(eigm), 2 * np.exp(np.euler_gamma - 2), atol=0.01)

# XXZ chain, N = 12, Sz = 0 sector, W = 1, one disorder realisation, 'mid' start
Nc, W = 12, 1.0
states = [s for s in range(1 << Nc) if bin(s).count("1") == Nc // 2]
idx = {s: i for i, s in enumerate(states)}
Dc = len(states)
hfield = rng.uniform(-W, W, Nc)
Hc = np.zeros((Dc, Dc))
for i, s in enumerate(states):
    sz_ = np.array([0.5 if (s >> k) & 1 else -0.5 for k in range(Nc)])
    Hc[i, i] = (sz_[:-1] * sz_[1:]).sum() + (hfield * sz_).sum()
    for k in range(Nc - 1):
        if ((s >> k) & 1) != ((s >> (k + 1)) & 1):
            s2 = s ^ (1 << k) ^ (1 << (k + 1))
            Hc[idx[s2], i] += 0.5
wc, vc_ = eigh(Hc)
gaps = np.diff(wc[Dc // 4: 3 * Dc // 4])
rr = np.minimum(gaps[1:], gaps[:-1]) / np.maximum(gaps[1:], gaps[:-1])
print(f"     XXZ N=12 W=1: <r> = {rr.mean():.3f} (GOE 0.5307, Poisson 0.386)")
i0 = int(np.argmin(np.abs(np.diag(Hc) - np.trace(Hc) / Dc)))
cn = vc_[i0, :]
pdiag = (np.abs(vc_) ** 2) @ (np.abs(cn) ** 2)
snapc = np.mean([meter(np.abs(vc_ @ (cn * np.exp(-1j * wc * t))) ** 2) for t in np.linspace(500, 1000, 21)])
ratio = snapc / (np.exp(np.euler_gamma - 1) * meter(pdiag))
check("XXZ N=12 W=1: snapshot meter / (e^(gamma-1) x time-averaged meter)", float(ratio), 1.0, atol=0.06)
print(f"     (snapshot meter {snapc:.3f}, time-averaged meter {meter(pdiag):.3f})")

# ---------------------------------------------------------------- H K1 leftovers
print("H  K1 leftovers (B4): strong-coupling chain (omega0 = 0, kappa = 1), start x1 = 1, p = 0")
for Nl in (8, 32):
    Kmat = 2 * np.eye(Nl) - np.eye(Nl, k=1) - np.eye(Nl, k=-1)
    w2, phi = eigh(Kmat)
    Ak = phi[0, :]                                   # x(t) = sum_k A_k phi_k cos(w_k t)
    Cxx = (phi * (Ak**2 / 2)) @ phi.T                # <x_a x_b>
    Cpp = (phi * (Ak**2 * w2 / 2)) @ phi.T           # <p_a p_b>

    def site_energy(i):
        Ekin = Cpp[i, i] / 2
        Epot = 0.0
        if i == 0:
            Epot += Cxx[0, 0] / 2                     # wall spring, all of it
        if i == Nl - 1:
            Epot += Cxx[i, i] / 2
        for j_ in (i - 1, i + 1):
            if 0 <= j_ < Nl:                          # half of each internal spring
                Epot += 0.5 * (Cxx[i, i] + Cxx[j_, j_] - 2 * Cxx[i, j_]) / 2
        return Ekin + Epot

    tot = sum(site_energy(i) for i in range(Nl))
    check(f"N={Nl}: (N+1)<s_1> = 23/16", (Nl + 1) * site_energy(0) / tot, 23 / 16, atol=1e-12)
    check(f"N={Nl}: (N+1)<s_2> = 17/16", (Nl + 1) * site_energy(1) / tot, 17 / 16, atol=1e-12)
    check(f"N={Nl}: (N+1)<s_4> = 1", (Nl + 1) * site_energy(3) / tot, 1.0, atol=1e-12)

nf = sum(1 for _, ok in RESULTS if not ok)
print(f"\nk6_verify: {len(RESULTS) - nf}/{len(RESULTS)} PASS, {nf} FAIL")
