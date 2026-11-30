"""K3.sa3 Task B: one full turn of phase space gives -1 (the oscillator's "spin-1/2-like" sign).

hbar = m = omega = 1, H = p^2/2 + x^2/2, T = 2 pi.
B1  evolve arbitrary states for T/4, T/2, T, 2T with two independent methods:
      (a) sinc-DVR (Colbert-Miller) grid Hamiltonian, exact diagonalisation;
      (b) split-operator FFT (Strang), no diagonalisation at all.
    Check psi(T) = -psi(0), psi(2T) = +psi(0), psi(T/2) = e^{-i pi/2} psi(-x),
    psi(T/4) = e^{-i pi/4} F[psi] (F = unitary Fourier transform, kernel e^{-ixp}/sqrt(2pi)),
    |psi|^2 and the Wigner function (qutip) at T.
    Measurable version: same state held in traps omega and 2 omega for T: overlap = -1.
B2  (i) classical oscillator (E2 / LC): (q,p) -> (-q,-p) at T/2, energy split period T/2.
    (ii) anharmonic H + lambda x^4: U(T) no longer prop. to 1; eigenphase spread.
"""
import sys
from pathlib import Path

import numpy as np
from numpy.fft import fft, ifft, fftfreq
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.special import eval_hermite, gammaln
import qutip

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import style, save, SERIES, INK2  # noqa: E402,F401

HERE = Path(__file__).resolve().parent
OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


T = 2 * np.pi
N, L = 513, 16.0                      # odd N -> grid symmetric under x -> -x
x = np.linspace(-L, L, N)
dx = x[1] - x[0]


def hermite_fn(n, xx):
    """normalised HO eigenfunction (hbar=m=omega=1), log-safe prefactor."""
    lognorm = -0.5 * (n * np.log(2) + gammaln(n + 1) + 0.5 * np.log(np.pi))
    return np.exp(lognorm - xx**2 / 2) * eval_hermite(n, xx)


def dvr_H(Vx):
    i = np.arange(N)
    d = i[:, None] - i[None, :]
    with np.errstate(divide="ignore"):
        Tm = np.where(d == 0, np.pi**2 / 6, (-1.0)**d / np.where(d == 0, 1, d)**2) / dx**2
    return Tm + np.diag(Vx)


def norm(v):
    return np.sqrt(np.sum(np.abs(v)**2) * dx)


def inner(a, b):
    return np.sum(np.conj(a) * b) * dx


# --------------------------------------------------------------------- states
def make_states():
    rng = np.random.default_rng(7)
    c = (rng.normal(size=16) + 1j * rng.normal(size=16))
    s1 = sum(cc * hermite_fn(n, x) for n, cc in enumerate(c))
    sig, x0, p0 = 0.5, 2.0, -1.5   # squeezed (width 0.5 vs ground-state 1, r = ln 2), displaced, boosted
    s2 = np.exp(-(x - x0)**2 / (2 * sig**2) + 1j * p0 * x)
    s3 = np.exp(-(x / 2)**4) * (1 + 0.5 * np.sin(3 * x)) * np.exp(0.3j * x**2)
    a = 2.5
    s4 = np.exp(-(x - a * np.sqrt(2))**2 / 2) + np.exp(-(x + a * np.sqrt(2))**2 / 2)  # even cat, alpha=2.5
    out = {}
    for name, s in (("random Fock superposition n<=15", s1), ("displaced squeezed Gaussian", s2),
                    ("non-Gaussian (super-Gauss x ripple x chirp)", s3), ("even cat |a>+|-a>, a=2.5", s4)):
        s = s.astype(complex)
        out[name] = s / norm(s)
    return out


def fourier_unitary(psi):
    """F[psi](p) at p = x_j: (1/sqrt(2pi)) int psi(x') e^{-i p x'} dx'."""
    M = np.exp(-1j * np.outer(x, x)) * dx / np.sqrt(2 * np.pi)
    return M @ psi


def split_operator(psi, t, nsteps, omega=1.0):
    k = 2 * np.pi * fftfreq(N, dx)
    dt = t / nsteps
    eV = np.exp(-1j * 0.5 * omega**2 * x**2 * dt / 2)
    eT = np.exp(-1j * k**2 / 2 * dt)
    u = psi.copy()
    for _ in range(nsteps):
        u = eV * ifft(eT * fft(eV * u))
    return u


def fock_coeffs(psi, nmax=120):
    return np.array([inner(hermite_fn(n, x), psi) for n in range(nmax + 1)])


def wigner(psi, xv):
    c = fock_coeffs(psi)
    ket = qutip.Qobj(c.reshape(-1, 1))
    return qutip.wigner(ket, xv, xv), float(np.sum(np.abs(c)**2))   # W[p_index, x_index]


def b1():
    p("=" * 78)
    p("B1  harmonic oscillator, one classical period T = 2 pi  (hbar = m = omega = 1)")
    p("    phases below are of psi(t) relative to psi(0) of the SAME oscillator (a global phase!)")
    p("=" * 78)
    H = dvr_H(0.5 * x**2)
    E, Vv = eigh(H)
    p(f"  sinc-DVR grid: N={N}, x in [-{L},{L}], dx={dx:.4f};  max|E_n-(n+1/2)| for n<=60: "
      f"{np.max(np.abs(E[:61] - (np.arange(61) + 0.5))):.2e}")

    def U(t, E=E, V=Vv):
        return (V * np.exp(-1j * E * t)) @ V.T

    UT, U2T, UH, UQ = U(T), U(2 * T), U(T / 2), U(T / 4)
    H2 = dvr_H(0.5 * 4.0 * x**2)
    E2, V2 = eigh(H2)
    U2w = (V2 * np.exp(-1j * E2 * T)) @ V2.T
    Hf = dvr_H(0 * x)
    Ef, Vf = eigh(Hf)
    Ufree = (Vf * np.exp(-1j * Ef * T)) @ Vf.T

    states = make_states()
    p("  per state (DVR exact diagonalisation; [split-op FFT, 4000 steps/T] in brackets):")
    res = {}
    for name, s in states.items():
        pT, p2T, pH, pQ = UT @ s, U2T @ s, UH @ s, UQ @ s
        pT_so = split_operator(s, T, 4000)
        p2T_so = split_operator(s, 2 * T, 8000)
        ov = inner(s, pT)
        p(f"  [{name}]")
        p(f"    <psi0|psi(T)> = {ov.real:+.12f}{ov.imag:+.1e}i   ||psi(T)+psi0|| = {norm(pT + s):.1e} "
          f"[{norm(pT_so + s):.1e}]")
        p(f"    ||psi(2T)-psi0|| = {norm(p2T - s):.1e} [{norm(p2T_so - s):.1e}]   "
          f"max| |psi(T)|^2-|psi0|^2 | = {np.max(np.abs(np.abs(pT)**2 - np.abs(s)**2)):.1e}")
        p(f"    ||psi(T/2) - e^(-i pi/2) psi0(-x)|| = {norm(pH - np.exp(-0.5j * np.pi) * s[::-1]):.1e}"
          f"   ||psi(T/4) - e^(-i pi/4) F[psi0]|| = {norm(pQ - np.exp(-0.25j * np.pi) * fourier_unitary(s)):.1e}")
        a2 = U2w @ s
        af = Ufree @ s
        p(f"    two arms, traps w and 2w for time T: <arm_2w|arm_w> = {inner(a2, pT):.10f}"
          f"   (vs free arm: |<free|arm_w>| = {abs(inner(af, pT)):.3f}, state dependent)")
        res[name] = (s, pT, pH)
    # Wigner functions for one state
    xv = np.linspace(-6, 6, 121)
    name = "displaced squeezed Gaussian"
    s, pT, pH = res[name]
    W0, c0 = wigner(s, xv)
    WT, cT = wigner(pT, xv)
    WH, cH = wigner(pH, xv)
    pQ = UQ @ s
    WQ, _ = wigner(pQ, xv)
    p(f"  Wigner (qutip, Fock n<=120, captured norm {c0:.12f}) for [{name}] on 121x121 grid, |W| max {np.max(np.abs(W0)):.3f}:")
    p(f"    max|W(T) - W(0)| = {np.max(np.abs(WT - W0)):.1e};  max|W(T/2)(x,p) - W(0)(-x,-p)| = "
      f"{np.max(np.abs(WH - W0[::-1, ::-1])):.1e};  max|W(2T)... (= W(0) trivially)")
    # W[p_i, x_j]; W(T/4)(x,p) = W(0)(-p, x): new[p_i, x_j] = old[p = x_j, x = -p_i]
    WQpred = W0.T[::-1, :]
    p(f"    max|W(T/4)(x,p) - W(0)(-p,x)| = {np.max(np.abs(WQ - WQpred)):.1e}  (classical rotation by 90 deg)")
    p("    -> every observable returns after T; only the amplitude carries the -1 (and only relative to a reference).")
    return W0, WH, xv


def b2():
    p("=" * 78)
    p("B2 (i)  classical oscillator (E2 energy circle / LC circuit), q'' = -q")
    p("=" * 78)
    sol = solve_ivp(lambda t, y: [y[1], -y[0]], (0, 2 * T), [1.0, 0.3], rtol=1e-12, atol=1e-13,
                    dense_output=True)
    q0, p0 = 1.0, 0.3
    qh, ph = sol.sol(T / 2)
    qT, pT = sol.sol(T)
    p(f"  (q,p)(0) = ({q0}, {p0});  (q,p)(T/2) = ({qh:+.10f}, {ph:+.10f});  (q,p)(T) = ({qT:+.10f}, {pT:+.10f})")
    t = np.linspace(0, T, 2001)
    q, pp = sol.sol(t)
    f = q**2 / (q**2 + pp**2)                 # share of energy in the 'q' form (capacitor)
    qs, ps = sol.sol(t + T / 2)
    fs = qs**2 / (qs**2 + ps**2)
    qq, pq = sol.sol(t + T / 4)
    fq = qq**2 / (qq**2 + pq**2)
    p(f"  energy share f(t) = q^2/(q^2+p^2): max|f(t+T/2)-f(t)| = {np.max(np.abs(fs - f)):.1e};"
      f"  max|f(t+T/4)-(1-f(t))| = {np.max(np.abs(fq - (1 - f))):.1e}")
    tt = np.linspace(0, T, 1024, endpoint=False)
    qa, pa = sol.sol(tt)
    spec = np.abs(np.fft.rfft(qa**2 / (qa**2 + pa**2))) / 1024
    p(f"  Fourier content of f(t) at harmonics 0..4 of omega: {np.round(spec[:5], 6).tolist()}"
      "  -> only DC and 2 omega: the split repeats after T/2 (pi in phase angle)")
    p("  Quantum lift of these classical facts: U(T/2) = e^{-i pi/2} P (parity) implements (q,p)->(-q,-p);")
    p("  U(T) = -1 implements the identity map. Three levels: quadratic observables period T/2 (angle pi),")
    p("  linear observables / Wigner function period T (2 pi), amplitude psi period 2T (4 pi).")

    p("=" * 78)
    p("B2 (ii)  slightly anharmonic oscillator H = p^2/2 + x^2/2 + lambda x^4, U(T) at T = 2 pi")
    p("    eigenphase deviation d_n = wrap(-E_n T + pi): 0 for all n iff U(T) = -1")
    p("    first-order prediction (written before running): d_n = -2 pi lambda (3/4)(2n^2+2n+1)")
    p("=" * 78)
    states = make_states()
    s1 = states["random Fock superposition n<=15"]
    s2 = states["displaced squeezed Gaussian"]
    rows = {}
    for lam in (1e-3, 1e-2, 1e-1):
        H = dvr_H(0.5 * x**2 + lam * x**4)
        E, Vv = eigh(H)
        n = np.arange(11)
        d = np.angle(np.exp(-1j * E[:11] * T + 1j * np.pi))
        d1 = -2 * np.pi * lam * 0.75 * (2 * n**2 + 2 * n + 1)
        p(f"  lambda = {lam:g}:")
        p(f"    d_n (n=0..10)   = {np.round(d, 4).tolist()}")
        p(f"    1st-order pred  = {np.round(np.angle(np.exp(1j * d1)), 4).tolist()}")
        p(f"    spread max-min (n<=10) = {np.ptp(d):.4f} rad (unwrapped {np.ptp(-(E[:11] - (n + 0.5)) * T):.3f} rad)")
        Ut = (Vv * np.exp(-1j * E * T)) @ Vv.T
        f1, f2 = abs(inner(-s1, Ut @ s1)), abs(inner(-s2, Ut @ s2))
        # best return over T' in [0.5T, 1.5T]: max |<psi0|U(T')|psi0>|
        best = []
        for s in (s1, s2):
            c = Vv.T @ s * 1.0
            w = np.abs(c)**2
            w /= w.sum()
            ts = np.linspace(0.5 * T, 1.5 * T, 4001)
            fid = np.abs(np.exp(-1j * np.outer(ts, E)) @ w)
            j = np.argmax(fid)
            best.append((fid[j], ts[j] / T))
        p(f"    |<-psi0|U(T)psi0>|: random Fock {f1:.6f}, displaced squeezed {f2:.6f};  best return over "
          f"T' in [0.5,1.5]T: {best[0][0]:.6f} at {best[0][1]:.4f}T, {best[1][0]:.6f} at {best[1][1]:.4f}T")
        rows[lam] = -(E[:11] - (n + 0.5)) * T
    # harmonic with omega != 1 for contrast
    om = 1.01
    E = (np.arange(11) + 0.5) * om
    d = np.angle(np.exp(-1j * E * T + 1j * np.pi))
    p(f"  contrast, harmonic omega = 1.01 at T = 2pi: d_n linear in n ({np.round(d[:4], 4).tolist()}...),"
      " but at T' = 2pi/1.01 all d_n = 0 again: harmonic => exact return at its own period;")
    p("  anharmonic => no T' gives U(T') prop. to 1 (quadratic n-dependence survives).")
    return rows


def figure(W0, WH, xv, rows):
    import matplotlib.pyplot as plt
    style()
    fig, ax = plt.subplots(1, 1, figsize=(5.8, 3.9))
    n = np.arange(11)
    for (lam, dev), col in zip(rows.items(), SERIES):
        ax.plot(n, np.abs(dev) / np.pi, "o-", color=col, ms=4, label=f"λ = {lam:g}  (exact grid)")
        d1 = 2 * np.pi * lam * 0.75 * (2 * n**2 + 2 * n + 1)
        ax.plot(n, d1 / np.pi, ":", color=col, lw=1.2, label=f"λ = {lam:g}  first-order estimate")
    ax.set_yscale("log")
    ax.set_xlabel("level n")
    ax.set_ylabel("|eigenphase of U(T) − (−1)|, unwrapped   [units of π]")
    ax.set_title("U(T) = −𝟙 only for the exactly harmonic oscillator")
    ax.text(5.2, 1.5e-3, "λ = 0 (harmonic): every level exactly −1\n(grid: < 1e-12 rad), so U(T) = −𝟙",
            fontsize=7, color=INK2)
    ax.legend(loc="upper left", fontsize=6.8)
    save(fig, "k3/sa3/ho_anharmonic.png")


if __name__ == "__main__":
    (Path(__file__).resolve().parents[2].parent / "figures" / "k3" / "sa3").mkdir(parents=True, exist_ok=True)
    W0, WH, xv = b1()
    rows = b2()
    figure(W0, WH, xv, rows)
    (HERE / "ho_period_out.txt").write_text("\n".join(OUT) + "\n")
    print(f"  text -> {HERE / 'ho_period_out.txt'}")
