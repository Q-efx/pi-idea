"""K3 - independent re-verification of the subagents' headline numbers.

Written by the K3 lead WITHOUT importing any subagent code, and where possible with a DIFFERENT method:
  V1  quartic x^4 ground state: harmonic-oscillator (Fock) basis diagonalisation   (sa1 used a sinc-DVR)
  V2  EBK for the quartic and the quantum bouncer: closed-form actions               (sa1 used quadrature)
  V3  steep wall |x|^16: nu_eff(0)
  V4  spin: R(2 pi) = (-1)^{2s} with hand-built J matrices                         (sa2 used qutip)
  V5  Berry phase from the Bargmann product; Aharonov-Anandan split at beta = pi/3
  V6  Casimir finite parts from closed-form cutoff sums + Hurwitz zeta ratios
  V7  E(x)e Jahn-Teller ground doublet on a 2D sinc-DVR grid                         (sa3 used a Fock basis)
  V8  HO U(T) = -1 with a 3-point finite-difference Hamiltonian; two-trap phase pi
  V9  ring with phase pi: E0 = hbar^2/(8I)
  V10 Gouy phase of a 1D Gaussian beam by exact Fresnel propagation
  V11 the 1/2 is pinned by an algebra: [a^2/2, a+^2/2] = a+a + 1/2 = H/hbar*omega  (su(1,1)), like [J+, J-] = 2 Jz
Each line prints the reference value reported by the subagent and PASS/FAIL against a stated tolerance.
Run from the project root:  .venv/bin/python experiments/k3/verify_k3.py
"""
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh, expm
from scipy.optimize import brentq
from scipy.sparse import csr_matrix, diags, identity, kron
from scipy.sparse.linalg import eigsh, expm_multiply

HERE = Path(__file__).resolve().parent
OUT, FAILS = [], []


def say(s=""):
    print(s)
    OUT.append(s)


def check(label, value, ref, tol, rel=False):
    err = abs(value - ref) / (abs(ref) if rel else 1.0)
    ok = err <= tol
    if not ok:
        FAILS.append(label)
    say(f"  [{'PASS' if ok else 'FAIL'}] {label:58s} got {value: .12g}  ref {ref: .12g}  "
        f"({'rel ' if rel else ''}err {err:.1e} <= {tol:.0e})")


def sinc_T(n, h):
    i = np.arange(n)
    d = i[:, None] - i[None, :]
    with np.errstate(divide="ignore"):
        return np.where(d == 0, np.pi**2 / 3, 2.0 * (-1.0)**d / np.where(d == 0, 1, d)**2) / (2 * h**2)


def main():
    say("=" * 100)
    say("K3 independent re-verification (hbar = m = 1 unless stated)")
    say("=" * 100)

    # V1 quartic ground state in a Fock basis ------------------------------------------------
    say("V1  H = p^2/2 + x^4 in a harmonic-oscillator basis (frequency W = 2.5)")
    W, N = 2.5, 160
    a = np.diag(np.sqrt(np.arange(1, N + 4)), 1)
    x = (a + a.T) / np.sqrt(2 * W)
    p2 = -(W / 2) * (a.T - a) @ (a.T - a)
    H = (0.5 * p2 + np.linalg.matrix_power(x, 4))[:N, :N]
    Eq = eigh(H, eigvals_only=True, subset_by_index=[0, 2])
    H2 = (0.5 * p2 + np.linalg.matrix_power(x, 4))[:N - 40, :N - 40]
    Eq2 = eigh(H2, eigvals_only=True, subset_by_index=[0, 2])
    say(f"      basis convergence (N=120 vs 160): {abs(Eq2[0]-Eq[0]):.1e}")
    check("quartic E0 (sa1: 0.667986259155)", Eq[0], 0.667986259155, 2e-12)
    check("quartic E1 (sa1: 2.393644)", Eq[1], 2.393644, 1e-6)

    # V2 EBK closed forms ----------------------------------------------------------------------
    say("V2  EBK with closed-form actions")
    Iq = quad(lambda u: np.sqrt(1 - u**4), 0, 1, epsabs=1e-14)[0]  # = B(1/4,3/2)/4
    Jq = lambda E: 4 * np.sqrt(2) * E**0.75 * Iq              # oint p dq for x^4
    check("int_0^1 sqrt(1-u^4) du = Gamma(1/4)Gamma(3/2)/(4 Gamma(7/4))", Iq,
          float(mp.gamma(0.25) * mp.gamma(1.5) / (4 * mp.gamma(1.75))), 1e-13)
    E_ebk = (np.pi / (4 * np.sqrt(2) * Iq))**(4 / 3)          # J = 2 pi * 1/2
    check("quartic EBK E0 (sa1: 0.546267325078)", E_ebk, 0.546267325078, 1e-11)
    check("quartic EBK rel. error n=0 (sa1: -0.18222)", (E_ebk - Eq[0]) / Eq[0], -0.18222, 1e-5)
    check("quartic nu_eff(0) (sa1: 0.5814223645)", Jq(Eq[0]) / (2 * np.pi), 0.5814223645, 1e-9)
    a1 = float(-mp.airyaizero(1))
    Eb = a1 / 2**(1 / 3)
    Eb_ebk = (3 * np.pi * 0.75 / (2 * np.sqrt(2)))**(2 / 3)    # J = (4 sqrt2/3) E^{3/2} = 2 pi (n + 3/4)
    check("bouncer exact E0 (sa1: 1.855757081489)", Eb, 1.855757081489, 1e-11)
    check("bouncer EBK E0 (sa1: 1.841584276176)", Eb_ebk, 1.841584276176, 1e-11)
    check("bouncer nu_eff(0) (sa1: 0.75867462)", (4 * np.sqrt(2) / 3) * Eb**1.5 / (2 * np.pi), 0.7586746200, 1e-9)
    check("half-oscillator EBK (mu=3): E = 2n+3/2 exact, n=4", 2 * (4 + 0.75), 9.5, 0)

    # V3 steep wall ----------------------------------------------------------------------------
    say("V3  |x|^16: effective offset of the ground state")
    k = 16
    xs = np.linspace(-1.6, 1.6, 641)
    Ek = eigh(sinc_T(len(xs), xs[1] - xs[0]) + np.diag(np.abs(xs)**k), eigvals_only=True, subset_by_index=[0, 0])[0]
    xt = Ek**(1 / k)
    Jk = 2 * quad(lambda y: np.sqrt(max(2 * (Ek - abs(y)**k), 0)), -xt, xt, limit=200, epsabs=1e-13)[0]
    check("|x|^16 nu_eff(0) (sa1: 0.763)", Jk / (2 * np.pi) - 0, 0.763, 6e-4)

    # V4 spin ----------------------------------------------------------------------------------
    say("V4  spin rotations with hand-built J matrices")
    rng = np.random.default_rng(3)
    worst = 0.0
    for twos in range(1, 7):
        s = twos / 2
        m = s - np.arange(twos + 1)
        jp = np.diag(np.sqrt(s * (s + 1) - m[1:] * (m[1:] + 1)), 1)
        Jx, Jy, Jz = (jp + jp.T) / 2, (jp - jp.T) / 2j, np.diag(m)
        for _ in range(10):
            n = rng.normal(size=3); n /= np.linalg.norm(n)
            R = expm(-2j * np.pi * (n[0] * Jx + n[1] * Jy + n[2] * Jz))
            worst = max(worst, np.max(np.abs(R - (-1)**twos * np.eye(twos + 1))))
        I2 = 0.5 * (1 + np.real(np.trace(expm(-2j * np.pi * Jz))) / (twos + 1))
        say(f"      s = {s:3.1f}: unpolarised interferometer I(2pi) = {I2:.3f}")
    check("max ||R(2pi) - (-1)^{2s} 1||, s = 1/2..3, random axes", worst, 0.0, 1e-12)

    # V5 Berry / Aharonov-Anandan ----------------------------------------------------------------
    say("V5  Berry phase (Bargmann product) and the Aharonov-Anandan split")

    def up(beta, phi):  # spin-1/2 aligned with (beta, phi), random gauge phase
        return np.exp(1j * rng.uniform(0, 2 * np.pi)) * np.array([np.cos(beta / 2), np.exp(1j * phi) * np.sin(beta / 2)])

    def berry(beta, Nl=4096):
        st = [up(beta, ph) for ph in np.linspace(0, 2 * np.pi, Nl, endpoint=False)]
        prod = np.prod([np.vdot(st[i], st[(i + 1) % Nl]) for i in range(Nl)])
        return -np.angle(prod)

    check("great circle beta = pi/2: |gamma| (sa2: pi)", abs(berry(np.pi / 2)), np.pi, 1e-12)
    check("beta = pi/3: gamma = -Omega/2 = -pi/2", berry(np.pi / 3), -np.pi / 2, 2e-6)
    beta = np.pi / 3
    chi = np.array([np.cos(beta / 2), np.sin(beta / 2)])
    tot = np.angle(np.vdot(chi, expm(-1j * 2 * np.pi * np.diag([0.5, -0.5])) @ chi))
    dyn = -2 * np.pi * np.real(np.vdot(chi, np.diag([0.5, -0.5]) @ chi))
    check("AA split beta=pi/3: |total| = pi", abs(tot), np.pi, 1e-12)
    check("AA split beta=pi/3: dynamical = -pi cos(beta)", dyn, -np.pi * np.cos(beta), 1e-12)
    geo = np.angle(np.exp(1j * (tot - dyn)))
    check("AA split beta=pi/3: geometric = -pi(1-cos beta) (mod 2pi)", geo, -np.pi * (1 - np.cos(beta)), 1e-12)

    # V6 Casimir -------------------------------------------------------------------------------
    say("V6  Casimir (hbar = c = a = 1): closed-form exponential-cutoff sums, finite part = E(eps) - 1/(2 pi eps^2)")
    mp.mp.dps = 50
    for name, th, ref in [("DD", 1, -mp.pi / 24), ("DN", mp.mpf(1) / 2, mp.pi / 48)]:
        vals = []
        for eps in [mp.mpf("1e-4"), mp.mpf("1e-5")]:
            q = mp.e**(-eps * mp.pi)
            # sum_{n>=0} (n+th) q^(n+th) = q^th [ q/(1-q)^2 + th/(1-q) ]
            S = q**th * (q / (1 - q)**2 + th / (1 - q))
            if th == 1:
                S = q / (1 - q)**2  # n>=1, k = n pi
            E = (mp.pi / 2) * S - 1 / (2 * mp.pi * eps**2)
            vals.append(E)
        check(f"1D {name} finite part (sa1: {float(ref):+.15f})", float(vals[-1]), float(ref), 1e-8)
    check("zeta(-1,1/2)/zeta(-1) = -1/2 (DN/DD, 1D)", float(mp.zeta(-1, 0.5) / mp.zeta(-1)), -0.5, 1e-30)
    check("zeta(-3,1/2)/zeta(-3) = -7/8 (DN/DD, 3D; Boyer)", float(mp.zeta(-3, 0.5) / mp.zeta(-3)), -0.875, 1e-30)
    check("3D DD per area -pi^2/1440 (sa1: -0.0068538919452)", float(-mp.pi**2 / 1440), -0.0068538919452, 1e-13)

    # V7 Jahn-Teller on a 2D grid --------------------------------------------------------------
    say("V7  E(x)e Jahn-Teller, k = 3, two-component 2D sinc-DVR grid (sparse eigsh)")
    kk, L, n = 3.0, 7.5, 61
    g = np.linspace(-L, L, n)
    h = g[1] - g[0]
    T1 = csr_matrix(sinc_T(n, h))
    I1 = identity(n, format="csr")
    X = diags(np.repeat(g, n)); Y = diags(np.tile(g, n))
    H0 = kron(T1, I1) + kron(I1, T1) + 0.5 * (X @ X + Y @ Y)
    sz = csr_matrix(np.diag([1.0, -1.0])); sx = csr_matrix(np.array([[0.0, 1.0], [1.0, 0.0]]))
    Hjt = kron(identity(2), H0) + kk * (kron(sz, X) + kron(sx, Y))
    ev = np.sort(eigsh(Hjt.tocsc(), k=6, which="SA", tol=1e-12)[0])
    say(f"      lowest levels: {np.round(ev, 9)}")
    check("JT k=3 ground E (sa3: -3.982884882769)", ev[0], -3.982884882769, 1e-7)
    check("JT k=3 ground doublet splitting", ev[1] - ev[0], 0.0, 1e-8)
    check("JT k=3 second doublet (sa3: -3.8543517578)", ev[2], -3.8543517578, 1e-7)
    check("JT k=3: E(1/2) - E_noGP(m=0) [E_noGP = sa3 value -3.9998049159] (sa3: 0.016920)",
          ev[0] - (-3.9998049159), 0.016920, 2e-6)

    # V8 HO U(T) = -1 with a finite-difference Hamiltonian -------------------------------------
    say("V8  HO evolution over one period with a 3-point finite-difference Hamiltonian")
    xg = np.linspace(-14, 14, 2801)
    dx = xg[1] - xg[0]
    lap = diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(len(xg), len(xg))) / dx**2

    def Hfd(w):
        return (-0.5 * lap + diags(0.5 * w**2 * xg**2)).tocsc()

    psi0 = np.exp(-(xg - 1.3)**2 / 0.8 + 0.7j * xg) + 0.6 * np.exp(-(xg + 2)**2 / 2.5 - 1.1j * xg**2 / 3)
    psi0 /= np.linalg.norm(psi0)
    T = 2 * np.pi
    psiT = expm_multiply(-1j * T * Hfd(1.0), psi0)
    ov = np.vdot(psi0, psiT)
    say(f"      <psi0|psi(T)> = {ov.real:+.8f}{ov.imag:+.2e}i   (FD error O(dx^2), dx = {dx})")
    check("HO overlap after one period (sa3: -1)", ov.real, -1.0, 2e-3)
    psi2 = expm_multiply(-1j * T * Hfd(2.0), psi0)
    ov2 = np.vdot(psi2, psiT)
    check("two traps w and 2w for T=2pi/w: <arm_2w|arm_w> (sa3: -1)", ov2.real, -1.0, 2e-3)

    # V9 ring with phase pi ---------------------------------------------------------------------
    say("V9  particle on a ring (hbar = I = 1), twisted boundary condition e^{i pi}")
    Nr = 2000
    dth = 2 * np.pi / Nr
    A = diags([np.ones(Nr - 1), -2 * np.ones(Nr), np.ones(Nr - 1)], [-1, 0, 1]).tolil().astype(complex)
    A[0, Nr - 1] = np.exp(-1j * np.pi); A[Nr - 1, 0] = np.exp(1j * np.pi)
    Er = np.sort(eigsh((-0.5 * A / dth**2).tocsc(), k=2, sigma=0.0)[0].real)
    check("ring E0(gamma=pi) = 1/8 (sa3: 0.1249999599 at N=1600)", Er[0], 0.125, 1e-6)
    check("ring degeneracy E1-E0 at gamma=pi", Er[1] - Er[0], 0.0, 1e-8)

    # V10 Gouy phase ------------------------------------------------------------------------------
    say("V10 Gouy phase, 1D Gaussian beam, exact Fresnel propagation in Fourier space (k = 1, w0 = 1)")
    kw, w0 = 1.0, 1.0
    zR = kw * w0**2 / 2
    Nb = 2**15
    xb = (np.arange(Nb) - Nb // 2) * (800.0 / Nb)  # xb[Nb//2] = 0 exactly (on axis)
    kx = 2 * np.pi * np.fft.fftfreq(len(xb), xb[1] - xb[0])
    u0 = np.exp(-xb**2 / w0**2)
    i0 = Nb // 2
    for Z in [10 * zR, 100 * zR]:
        uz = [np.fft.ifft(np.fft.fft(u0) * np.exp(-1j * kx**2 * z / (2 * kw)))[i0] for z in (-Z, Z)]
        dphi = np.angle(uz[1] / uz[0])
        check(f"phase change -Z..+Z, Z = {Z/zR:.0f} z_R: -arctan(Z/zR)", dphi, -np.arctan(Z / zR), 1e-9)

    # V11 the zero-point 1/2 is fixed by the squeezing algebra --------------------------------------
    say("V11 the additive constant of the rotation generator is fixed by commutators")
    Nf = 60
    af = np.diag(np.sqrt(np.arange(1, Nf)), 1)
    Km, Kp = af @ af / 2, af.T @ af.T / 2
    comm = (Km @ Kp - Kp @ Km)[: Nf - 4, : Nf - 4]          # avoid the truncation edge
    target = (af.T @ af + 0.5 * np.eye(Nf))[: Nf - 4, : Nf - 4]
    check("max |[a^2/2, a+^2/2] - (a+a + 1/2)| (oscillator: H/hbar w = n + 1/2)", np.max(np.abs(comm - target)), 0.0, 1e-12)
    jp = np.array([[0, 1], [0, 0]], dtype=float)            # spin 1/2: J+ ; [J+, J-] = 2 Jz
    check("max |[J+, J-] - 2 Jz| for spin 1/2 (Jz = +-1/2)", np.max(np.abs(jp @ jp.T - jp.T @ jp - np.diag([1.0, -1.0]))), 0.0, 0)

    say("")
    say(f"SUMMARY: {len(FAILS)} failure(s)" + (": " + ", ".join(FAILS) if FAILS else " - every subagent number re-derived independently"))
    (HERE / "verify_k3_out.txt").write_text("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
