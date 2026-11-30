"""K2.sa2 (b): interior Casimir (zero-point) energy of a perfectly conducting cube.

Method (i)  brute-force cutoff mode sums
            E(lam) = (hbar/2) sum_modes omega f(lam omega)
            with f = exp(-x) and f = exp(-x^2), built from exact shell counts over
            N = l^2+m^2+n^2 (numpy FFT convolutions, longdouble sums), followed by
            least-squares fits with a deliberately over-complete set of powers
            lam^-4 ... lam^4 and log(lam), then a constrained fit for the finite part.
Method (ii) analytic continuation: Epstein zeta Z3(4) by Ewald/theta splitting and,
            independently, by the Chowla-Selberg (Bessel-K) series (casimir_lib.py).
Cross-check: scalar field with Dirichlet walls in the same cube.
Also: re-check of the polarisation rule by (1) linear algebra on the PEC mode
ansatz and (2) the exact spectrum of a Yee-lattice curl-curl operator.

Units: hbar = c = 1, lengths in units of the cube side L; eps = pi*lam/L.
Sign convention: E > 0 means "energy rises when... " nothing by itself -- see the
discussion printed at the end (only E differences / forces with cancelling
divergences are physical).
Run:  .venv/bin/python experiments/k2/sa2_casimir/casimir_cube.py
"""
import itertools
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.signal import fftconvolve

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import style, save, SERIES, c, hbar  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import casimir_lib as cl  # noqa: E402

mp.mp.dps = 30
LD = np.longdouble
PI_LD = LD("3.14159265358979323846264338327950288")
NMAX = 4_000_000          # largest N = |n|^2 kept in the shell counts


# ----------------------------------------------------------------------------------
# 1. polarisation rule
# ----------------------------------------------------------------------------------
def polarisation_rule_linear_algebra():
    """E = (A_x cos(kx x) sin(ky y) sin(kz z), A_y sin cos sin, A_z sin sin cos) satisfies the
    PEC condition (tangential E = 0) for k_i = pi n_i / L.  A component whose profile contains
    sin(0) vanishes identically; div E = 0 requires k . A = 0.  Number of polarisations =
    dim{A on non-vanishing components : k.A = 0}."""
    out = {}
    for pattern in itertools.product([0, 1], repeat=3):  # 1 = n_i > 0
        k = np.array(pattern, float) * np.array([1.0, 2.0, 3.0])  # generic nonzero values
        alive = [i for i in range(3) if all(pattern[j] for j in range(3) if j != i)]
        if not alive:
            out[pattern] = 0
            continue
        M = k[alive].reshape(1, -1)
        rank = np.linalg.matrix_rank(M) if np.any(M) else 0
        out[pattern] = len(alive) - rank
    return out


def yee_spectrum_check(N=8):
    """Exact spectrum of the Yee (staggered-grid) curl-curl operator in a PEC cube, N cells/side.
    Its nonzero eigenvalues must be sum_i (2/h)^2 sin^2(pi n_i/(2N)), n_i in [0, N-1], with the
    polarisation multiplicity rule w(n) -- if the rule were wrong, the lists would not match."""
    h = 1.0 / N
    idx = {}

    def add(key):
        idx[key] = len(idx)

    for i in range(N):
        for j in range(1, N):
            for k in range(1, N):
                add(("x", i, j, k))
    for i in range(1, N):
        for j in range(N):
            for k in range(1, N):
                add(("y", i, j, k))
    for i in range(1, N):
        for j in range(1, N):
            for k in range(N):
                add(("z", i, j, k))
    nE = len(idx)
    rows = []

    def e(comp, i, j, k):
        return idx.get((comp, i, j, k))  # None -> PEC zero

    def row(terms):
        r = np.zeros(nE)
        for coef, key in terms:
            if key is not None:
                r[key] += coef
        rows.append(r)

    for i in range(N + 1):          # B_x at (i, j+1/2, k+1/2) = dEz/dy - dEy/dz
        for j in range(N):
            for k in range(N):
                row([(1 / h, e("z", i, j + 1, k)), (-1 / h, e("z", i, j, k)),
                     (-1 / h, e("y", i, j, k + 1)), (1 / h, e("y", i, j, k))])
    for i in range(N):              # B_y at (i+1/2, j, k+1/2) = dEx/dz - dEz/dx
        for j in range(N + 1):
            for k in range(N):
                row([(1 / h, e("x", i, j, k + 1)), (-1 / h, e("x", i, j, k)),
                     (-1 / h, e("z", i + 1, j, k)), (1 / h, e("z", i, j, k))])
    for i in range(N):              # B_z at (i+1/2, j+1/2, k) = dEy/dx - dEx/dy
        for j in range(N):
            for k in range(N + 1):
                row([(1 / h, e("y", i + 1, j, k)), (-1 / h, e("y", i, j, k)),
                     (-1 / h, e("x", i, j + 1, k)), (1 / h, e("x", i, j, k))])
    C = np.array(rows)
    ev = np.linalg.eigvalsh(C.T @ C)
    nonzero = np.sort(ev[ev > 1e-8 * ev.max()])
    pred = []
    for n in itertools.product(range(N), repeat=3):
        z = sum(1 for x in n if x == 0)
        w = 2 if z == 0 else (1 if z == 1 else 0)
        val = sum((2 / h * np.sin(np.pi * x / (2 * N)))**2 for x in n)
        pred += [val] * w
    pred = np.sort(np.array(pred))
    nzero = int(np.sum(ev <= 1e-8 * ev.max()))
    ok = len(pred) == len(nonzero) and np.max(np.abs(pred - nonzero) / nonzero) < 1e-10
    # same check with a WRONG rule (2 polarisations also for one-zero modes)
    wrong = []
    for n in itertools.product(range(N), repeat=3):
        z = sum(1 for x in n if x == 0)
        w = 2 if z <= 1 else 0
        wrong += [sum((2 / h * np.sin(np.pi * x / (2 * N)))**2 for x in n)] * w
    return dict(N=N, nE=nE, n_nonzero=len(nonzero), n_pred=len(pred), n_zero=nzero,
                n_zero_expected=(N - 1)**3, match=ok,
                max_rel_dev=float(np.max(np.abs(pred - nonzero) / nonzero)) if len(pred) == len(nonzero) else None,
                n_wrong_rule=len(wrong))


# ----------------------------------------------------------------------------------
# 2. shell counts
# ----------------------------------------------------------------------------------
def shell_counts(nmax=NMAX):
    J = int(np.floor(np.sqrt(nmax)))
    p = np.zeros(nmax + 1)
    p[np.arange(1, J + 1)**2] = 1.0            # one-sided squares j >= 1
    pp = fftconvolve(p, p)[:nmax + 1]
    ppp = fftconvolve(pp, p)[:nmax + 1]
    err = max(np.max(np.abs(pp - np.rint(pp))), np.max(np.abs(ppp - np.rint(ppp))))
    pp = np.rint(pp).astype(np.int64)
    ppp = np.rint(ppp).astype(np.int64)
    W_em = 2 * ppp + 3 * pp                   # all >0: 2 pol;  exactly one zero: 1 pol
    W_d = ppp                                 # scalar Dirichlet: all > 0
    # cross-check against full-lattice counts r3 and the identity W = r3/4 - (3/2)[N=j^2>0] - (1/4)[N=0]
    r1 = 2 * p
    r1[0] = 1.0
    r3 = np.rint(fftconvolve(fftconvolve(r1, r1)[:nmax + 1], r1)[:nmax + 1]).astype(np.int64)
    sq = np.zeros(nmax + 1, np.int64)
    sq[np.arange(1, J + 1)**2] = 1
    lhs = 4 * W_em
    rhs = r3 - 6 * sq
    rhs[0] -= 1
    ident_ok = bool(np.all(lhs == rhs))
    # brute-force check for small N
    small = 2000
    cnt = np.zeros(small + 1, np.int64)
    m = int(np.sqrt(small)) + 1
    for l in range(m):
        for mm in range(m):
            for n in range(m):
                N = l * l + mm * mm + n * n
                if N <= small:
                    z = (l == 0) + (mm == 0) + (n == 0)
                    cnt[N] += 2 if z == 0 else (1 if z == 1 else 0)
    brute_ok = bool(np.all(cnt == W_em[:small + 1]))
    return W_em, W_d, dict(fft_round_err=float(err), identity_ok=ident_ok, brute_small_ok=brute_ok)


class ModeSum:
    def __init__(self, W):
        N = np.nonzero(W)[0]
        self.w = W[N].astype(LD)
        self.sq = np.sqrt(N.astype(LD))
        self.N = N.astype(LD)

    def exp(self, eps):
        eps = LD(eps)
        return PI_LD / 2 * np.sum(self.w * self.sq * np.exp(-eps * self.sq))

    def gauss(self, eps):
        eps = LD(eps)
        return PI_LD / 2 * np.sum(self.w * self.sq * np.exp(-eps * eps * self.N))


# ----------------------------------------------------------------------------------
# 3. fits (mpmath least squares, normal equations at 30 digits)
# ----------------------------------------------------------------------------------
def lsq(xs, ys, funcs):
    A = mp.matrix([[f(x) for f in funcs] for x in xs])
    y = mp.matrix(ys)
    # column scaling for conditioning
    sc = [mp.sqrt(mp.fsum(A[i, j]**2 for i in range(A.rows))) for j in range(A.cols)]
    for j in range(A.cols):
        for i in range(A.rows):
            A[i, j] /= sc[j]
    coef = mp.qr_solve(A, y)[0]
    return [coef[j] / sc[j] for j in range(A.cols)]


POW = lambda k: (lambda e: e**k)
LOG = lambda e: mp.log(e)


def main():
    style()
    out = {}
    print("=== (b) PEC cube: polarisation rule ===")
    rule = polarisation_rule_linear_algebra()
    for pat, n in sorted(rule.items(), key=lambda kv: -sum(kv[0])):
        print(f"  (n1>0, n2>0, n3>0) = {pat}: {n} polarisation(s)")
    yee = yee_spectrum_check(8)
    print(f"  Yee lattice N=8: {yee}")

    print("\n=== shell counts ===")
    W_em, W_d, chk = shell_counts()
    print(f"  N_max = {NMAX}, checks: {chk}")
    print(f"  first EM weights W(N), N=0..12: {W_em[:13].tolist()}")
    S_em, S_d = ModeSum(W_em), ModeSum(W_d)

    # analytic (method ii)
    Z3_ew = cl.epstein_ewald([1, 1, 1], 4)
    Z3_cs = cl.epstein_cube_chowla_selberg()
    E_em_z = mp.pi / 16 - Z3_ew / (16 * mp.pi**2)
    E_d_z = cl.E_dirichlet_box(1, 1, 1)
    Z2_3 = cl.epstein_ewald([1, 1], 3)
    E_d_closed = mp.pi / 16 * (-Z3_ew / (2 * mp.pi**3) + Z2_3 * 3 / (4 * mp.pi**2) - mp.mpf(1) / 2)
    print("\n=== method (ii): analytic continuation (Epstein zeta) ===")
    print(f"  Z3(4) Ewald/theta      = {mp.nstr(Z3_ew, 25)}")
    print(f"  Z3(4) Chowla-Selberg   = {mp.nstr(Z3_cs, 25)}")
    print(f"  E_EM(cube)  = (hbar c/L)[pi/16 - Z3(4)/(16 pi^2)] = {mp.nstr(E_em_z, 20)} hbar c/L")
    print(f"     general-box routine E_em_box(1,1,1)           = {mp.nstr(cl.E_em_box(1, 1, 1), 20)}")
    print(f"  E_Dir(cube) (scalar)  = {mp.nstr(E_d_z, 20)} hbar c/L   (closed form {mp.nstr(E_d_closed, 20)})")

    # ---------------- method (i): brute-force cutoff sums ----------------
    print("\n=== method (i): brute-force cutoff mode sums ===")
    cases = {
        # name: (summer, method, expected divergent coefficients {power: coef}, zeta value)
        "EM  exp  ": (S_em, "exp", {-4: 3 * mp.pi**2, -3: 0, -2: -3 * mp.pi / 4}, E_em_z),
        "EM  gauss": (S_em, "gauss", {-4: mp.pi**2 / 4, -3: 0, -2: -3 * mp.pi / 8}, E_em_z),
        "Dir exp  ": (S_d, "exp", {-4: 3 * mp.pi**2 / 2, -3: -3 * mp.pi**2 / 4, -2: 3 * mp.pi / 8}, E_d_z),
        "Dir gauss": (S_d, "gauss", {-4: mp.pi**2 / 8, -3: -3 * mp.pi**mp.mpf(2.5) / 32,
                                     -2: 3 * mp.pi / 16}, E_d_z),
    }
    eps_min = {"exp": 50 / np.sqrt(NMAX), "gauss": np.sqrt(50 / NMAX)}
    data = {}
    for name, (S, meth, div, ez) in cases.items():
        e0 = eps_min[meth] * 1.05
        eps = np.geomspace(e0, 0.8, 70)
        vals = [getattr(S, meth)(x) for x in eps]
        data[name] = (eps, vals)
        # convert longdouble -> mpf through its 20-digit str
        xs = [mp.mpf(float(x)) for x in eps]  # exact binary value (a decimal repr would be off by ~1e-17 rel.)
        eps = np.array([float(x) for x in xs])
        ys = [mp.mpf(str(v)) for v in vals]
        data[name] = (eps, xs, ys)

        # (A) over-complete free fit: which powers are present?
        win = [(x, y) for x, y in zip(xs, ys) if x <= 0.5]
        names = ["eps^-4", "eps^-3", "eps^-2", "eps^-1", "log eps", "eps^0", "eps^1", "eps^2", "eps^3", "eps^4"]
        funcs = [POW(-4), POW(-3), POW(-2), POW(-1), LOG, POW(0), POW(1), POW(2), POW(3), POW(4)]
        cf = lsq([w[0] for w in win], [w[1] for w in win], funcs)
        print(f"\n  [{name}] free fit, {len(win)} points, eps in [{float(win[0][0]):.4f}, {float(win[-1][0]):.3f}]"
              f"  (lam/L = eps/pi)")
        for nm, cc, p in zip(names, cf, [-4, -3, -2, -1, None, 0, 1, 2, 3, 4]):
            exp_s = ""
            if p in div:
                exp_s = f"   expected {mp.nstr(div[p], 10)}"
            elif p == 0:
                exp_s = f"   zeta value {mp.nstr(ez, 10)}"
            elif p in (-1, 1, 3) or p is None:
                exp_s = "   expected 0"
            print(f"     {nm:8s}: {mp.nstr(cc, 10):>18s}{exp_s}")

        # (B) constrained: subtract analytic divergent terms, fit c0 + c2 eps^2 + ... ; vary window/terms
        ests = []
        for emin_f in (1.0, 1.6, 2.5):
            for emax in (0.25, 0.4, 0.6, 0.8):
                for nterm in (2, 3, 4):
                    pts = [(x, y - sum(cc * x**p for p, cc in div.items()))
                           for x, y in zip(xs, ys) if xs[0] * emin_f <= x <= emax]
                    if len(pts) < nterm + 3:
                        continue
                    fl = [POW(0)] + [POW(2 * k) for k in range(1, nterm)]
                    cf2 = lsq([p[0] for p in pts], [p[1] for p in pts], fl)
                    ests.append(cf2[0])
        ests_f = np.array([float(e) for e in ests])
        med = np.median(ests_f)
        spread = (ests_f.max() - ests_f.min()) / 2
        out[name] = (med, spread, float(ez))
        print(f"  [{name}] constrained fits ({len(ests_f)} variants of window/terms): "
              f"E_fin = {med:.10f} +- {spread:.1e}   (zeta: {float(ez):.10f}, diff {med - float(ez):+.1e})")

    # ---------------- figures ----------------
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for i, (name, (S, meth, div, ez)) in enumerate(cases.items()):
        eps, xs, ys = data[name]
        R = np.array([float(y - sum(cc * x**p for p, cc in div.items())) for x, y in zip(xs, ys)])
        ax.plot(eps / np.pi, R, "-", color=SERIES[i], label=f"{name.strip()} cutoff")
    ax.axhline(float(E_em_z), color="#191919", lw=0.8, ls="--", label=f"EM zeta value +{float(E_em_z):.4f}")
    ax.axhline(float(E_d_z), color="#666666", lw=0.8, ls=":", label=f"scalar Dirichlet zeta value {float(E_d_z):.4f}")
    ax.set_xscale("log")
    ax.set_xlabel("cutoff length λ/L")
    ax.set_ylabel("E(λ) − divergent terms   [ħc/L]")
    ax.set_title("PEC cube: finite part of the cutoff mode sum")
    ax.set_ylim(-0.06, 0.13)
    ax.legend(loc="lower left", ncol=1)
    fig.tight_layout()
    save(fig, "k2/sa2_cube_finite_part.png")

    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for i, (name, (S, meth, div, ez)) in enumerate(cases.items()):
        eps, xs, ys = data[name]
        R = np.array([abs(float(y - sum(cc * x**p for p, cc in div.items()) - ez)) for x, y in zip(xs, ys)])
        ax.loglog(eps / np.pi, R, "o-", ms=2.5, color=SERIES[i], label=f"{name.strip()} cutoff")
    lr = np.array([1e-3, 0.25])
    ax.loglog(lr, 0.3 * lr**2, color="#999999", ls=":", lw=0.8, label="∝ λ² (guide)")
    ax.set_xlabel("cutoff length λ/L")
    ax.set_ylabel("|E(λ) − divergent terms − E_zeta|   [ħc/L]")
    ax.set_title("Cube: cutoff sums converge to the zeta value")
    ax.legend()
    fig.tight_layout()
    save(fig, "k2/sa2_cube_convergence.png")

    # ---------------- physical meaning ----------------
    print("\n=== is -dE_fin/dL a force? ===")
    print("  exp cutoff, EM: E(lam) = 3 L^3/(pi^2 lam^4) - 3 L/(4 pi lam^2) + E_fin/L + O(lam^2)   [hbar c]")
    print("  the edge term -3L/(4 pi lam^2) (= -(1/16 pi lam^2) x total edge length 12 L) depends on L;")
    print("  its L-derivative +3/(4 pi lam^2) exceeds -dE_fin/dL = 0.0917/L^2 unless lam > "
          f"{np.sqrt(3 / (4 * np.pi * float(E_em_z))):.2f} L")
    lam_p = c / 1.37e16  # gold-like plasma wavelength / 2 pi, order of magnitude only (to verify)
    print(f"  illustration (SPECULATIVE, exp cutoff stands in for a real metal): lam = c/omega_p ~ {lam_p:.2e} m")
    print(f"    edge term at L = 1 m: {3 * hbar * c / (4 * np.pi * lam_p**2):.2e} J  vs finite part "
          f"{float(E_em_z) * hbar * c:.2e} J")
    print("\n=== (d) SI values, L = 1 m ===")
    for name, val in (("EM cube E_fin", E_em_z), ("scalar Dirichlet cube E_fin", E_d_z)):
        print(f"  {name}: {float(val):+.6f} hbar c/L = {float(val) * hbar * c:+.4e} J")
    print(f"  plates d = 1 m, A = 1 m^2: E = {-np.pi**2 / 720 * hbar * c:+.4e} J,"
          f" force = {-np.pi**2 / 240 * hbar * c:+.4e} N")
    print(f"  ratio E_cube / E_plates(d=L, A=L^2) = {float(E_em_z) / (-np.pi**2 / 720):+.3f}")


if __name__ == "__main__":
    main()
