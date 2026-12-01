"""K7.sa4 algebra checks (exact, sympy / exact matrix arithmetic).

1. [H, Sigma.pi] = 0 for H = alpha.pi + beta m with pi_x, pi_y, pi_z NON-commuting (any static magnetic
   field, any gauge, 3D), proved by collecting the 4x4 matrix coefficient of every ordered word pi_i pi_j.
   An electrostatic potential V(x) or a Pauli term breaks it.
2. In 2D (no alpha_z pi_z), [H, beta Sigma_z] = 0 for any B_z(x, y); in 3D it fails.
3. Landau-level blocks for q = -1 (pi_+ = sqrt(2b) a^dag): the closed 2x2 blocks and their eigenvalues,
   E(n, down) = sqrt(1 + 2bn), E(n, up) = sqrt(1 + 2b(n+1)); with the Pauli term h beta Sigma_z they shift by -/+ h.
4. With the Pauli term in a uniform field: exp(i h t bSz) (Sigma.pi) exp(-i h t bSz)
   = cos(2ht) Sigma.pi + sin(2ht) X, with X = beta (Sigma x pi)_z (both conserved by H_D in 2D),
   so <Sigma.pi>(t) oscillates at exactly 2h = a b = a eB/m (BMT omega_a), for any state.
Run: .venv/bin/python experiments/k7/sa4_algebra.py   (< 5 s)
"""
import itertools

import numpy as np
import sympy as sp

S0 = sp.eye(2)
SX = sp.Matrix([[0, 1], [1, 0]])
SY = sp.Matrix([[0, -sp.I], [sp.I, 0]])
SZ = sp.Matrix([[1, 0], [0, -1]])
Z2 = sp.zeros(2)


def blk(a, b, c, d):
    return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))


BETA = blk(S0, Z2, Z2, -S0)
ALPHA = [blk(Z2, s, s, Z2) for s in (SX, SY, SZ)]
SIGMA = [blk(s, Z2, Z2, s) for s in (SX, SY, SZ)]
G5 = blk(Z2, S0, S0, Z2)
BSZ = BETA * SIGMA[2]


# ------------------------------------------------------------------ operator algebra over ordered words
class Op:
    """sum_w M_w (x) w, w = tuple of non-commuting symbols ('px','py','pz','V', ...); M_w 4x4 sympy matrices."""

    def __init__(self, terms=None):
        self.t = {}
        for w, M in (terms or {}).items():
            self.add(w, M)

    def add(self, w, M):
        self.t[w] = self.t.get(w, sp.zeros(4)) + M

    def __add__(self, o):
        r = Op(dict(self.t))
        for w, M in o.t.items():
            r.add(w, M)
        return r

    def __sub__(self, o):
        return self + o * (-1)

    def __mul__(self, o):
        if not isinstance(o, Op):
            return Op({w: M * o for w, M in self.t.items()})
        r = Op()
        for (w1, M1), (w2, M2) in itertools.product(self.t.items(), o.t.items()):
            r.add(w1 + w2, M1 * M2)
        return r

    def is_zero(self):
        return all(sp.simplify(M) == sp.zeros(4) for M in self.t.values())

    def nonzero_words(self):
        return [w for w, M in self.t.items() if sp.simplify(M) != sp.zeros(4)]


def comm(A, B):
    return A * B - B * A


def main():
    print("1. [H, Sigma.pi] with non-commuting pi_x, pi_y, pi_z (3D, any static A):")
    P = ["px", "py", "pz"]
    H3 = Op({(): BETA}) + Op({(P[i],): ALPHA[i] for i in range(3)})
    Sp3 = Op({(P[i],): SIGMA[i] for i in range(3)})
    c = comm(H3, Sp3)
    print("   all word coefficients vanish:", c.is_zero())
    print("   identity used: alpha_i = gamma5 Sigma_i, gamma5 and beta commute with Sigma_j:",
          all(ALPHA[i] == G5 * SIGMA[i] for i in range(3)), (G5 * SIGMA[0] - SIGMA[0] * G5).is_zero_matrix,
          (BETA * SIGMA[0] - SIGMA[0] * BETA).is_zero_matrix)
    # electrostatic potential V (a word 'V' that does not commute with pi): breaks it
    cV = comm(H3 + Op({("V",): sp.eye(4)}), Sp3)
    print("   with a potential V(x): surviving words", cV.nonzero_words(), "(i.e. Sigma.[V, pi] = i Sigma.grad V != 0)")
    # Pauli term -mu' beta Sigma.B with B_z only (word 'Bz'): breaks it
    cP = comm(H3 + Op({("Bz",): BSZ}), Sp3)
    print("   with a Pauli term beta Sigma_z B_z: surviving words", cP.nonzero_words())

    print("2. [H_2D, beta Sigma_z] (H_2D = alpha_x pi_x + alpha_y pi_y + beta):")
    H2 = Op({(): BETA}) + Op({(P[i],): ALPHA[i] for i in range(2)})
    print("   2D:", comm(H2, Op({(): BSZ})).is_zero(), "   3D (with alpha_z pi_z):", comm(H3, Op({(): BSZ})).is_zero())
    # beta (Sigma x pi)_z = i bSz (Sigma.pi) in 2D: check the identity and that it commutes with H_2D
    Sp2 = Op({(P[i],): SIGMA[i] for i in range(2)})
    X = Op({("py",): BETA * SIGMA[0], ("px",): -BETA * SIGMA[1]})       # beta (Sigma_x pi_y - Sigma_y pi_x)
    print("   beta(Sigma x pi)_z == i bSz Sigma.pi :", (X - Op({(): BSZ}) * Sp2 * sp.I).is_zero(),
          "  commutes with H_2D:", comm(H2, X).is_zero())

    print("3. Landau-level blocks (q = -1, pi_x = sqrt(b/2)(a + a^+), pi_y = i sqrt(b/2)(a - a^+)):")
    b, n, h = sp.symbols("b n h", positive=True)
    # sigma.pi = [[0, pi_x - i pi_y], [pi_x + i pi_y, 0]] = sqrt(2b) [[0, a], [a^+, 0]]
    # block A: (upper down phi_n, lower up phi_{n-1});  block B: (upper up phi_n, lower down phi_{n+1})
    HA = sp.Matrix([[1, sp.sqrt(2 * b * n)], [sp.sqrt(2 * b * n), -1]]) + sp.diag(-h, -h)   # bSz = -1 on both
    HB = sp.Matrix([[1, sp.sqrt(2 * b * (n + 1))], [sp.sqrt(2 * b * (n + 1)), -1]]) + sp.diag(h, h)  # bSz = +1
    print("   block A (n, down) eigenvalues:", [sp.simplify(e) for e in HA.eigenvals()])
    print("   block B (n, up)   eigenvalues:", [sp.simplify(e) for e in HB.eigenvals()])
    # verify the blocks by acting with the 4x4 operator on explicit Fock vectors (numerically, nmax = 12)
    nmax, bb = 12, 0.037
    lad = np.diag(np.sqrt(np.arange(1, nmax)), 1)
    pix = np.sqrt(bb / 2) * (lad + lad.T)
    piy = 1j * np.sqrt(bb / 2) * (lad - lad.T)
    f = lambda M: np.array(M.tolist(), dtype=complex)   # noqa: E731
    Hn = np.kron(f(BETA), np.eye(nmax)) + np.kron(f(ALPHA[0]), pix) + np.kron(f(ALPHA[1]), piy)
    err = 0.0
    for k in range(1, nmax - 2):
        vA = np.zeros(4 * nmax, complex)
        vA[1 * nmax + k] = 1                                  # upper down phi_k
        wA = np.zeros(4 * nmax, complex)
        wA[2 * nmax + k - 1] = 1                              # lower up phi_{k-1}
        vB = np.zeros(4 * nmax, complex)
        vB[0 * nmax + k] = 1                                  # upper up phi_k
        wB = np.zeros(4 * nmax, complex)
        wB[3 * nmax + k + 1] = 1                              # lower down phi_{k+1}
        err = max(err, np.abs(Hn @ vA - (vA + np.sqrt(2 * bb * k) * wA)).max(),
                  np.abs(Hn @ wA - (-wA + np.sqrt(2 * bb * k) * vA)).max(),
                  np.abs(Hn @ vB - (vB + np.sqrt(2 * bb * (k + 1)) * wB)).max(),
                  np.abs(Hn @ wB - (-wB + np.sqrt(2 * bb * (k + 1)) * vB)).max())
    print(f"   blocks closed under H (explicit Fock action, b = {bb}): max residual {err:.1e}")
    print("   => E(n, down) = sqrt(1+2bn) - h, E(n, up) = sqrt(1+2b(n+1)) + h; at h = 0, E(n, up) = E(n+1, down)")
    print("   spin step  E(n,up) - E(n,down) = sqrt(1+2b(n+1)) - sqrt(1+2bn) + 2h")
    print("   orbit step E(n+1,s) - E(n,s)  = sqrt(1+2b(n+1)) - sqrt(1+2bn)   (s = down)")
    En, En1 = sp.sqrt(1 + 2 * b * n), sp.sqrt(1 + 2 * b * (n + 1))
    print("   spin step - orbit step =", sp.simplify((En1 + h) - (En - h) - (En1 - En)), " (= a b with h = a b / 2)")
    print("   orbit step * (E_n + E_n+1)/2 =", sp.simplify((En1 - En) * (En + En1) / 2), " (i.e. omega = eB / E_mean exactly)")

    print("4. Pauli rotation of Sigma.pi (uniform B, 2D):")
    th = sp.symbols("theta", real=True)
    px, py = sp.symbols("pi_x pi_y")                           # one pi per term: ordering irrelevant here
    U = sp.diag(*[sp.exp(sp.I * th * d) for d in (1, -1, -1, 1)])   # exp(i theta bSz)
    Sdp = SIGMA[0] * px + SIGMA[1] * py
    Xm = BETA * (SIGMA[0] * py - SIGMA[1] * px)
    lhs = sp.simplify(U * Sdp * U.inv())
    for sgn in (+1, -1):
        rhs = sp.cos(2 * th) * Sdp + sgn * sp.sin(2 * th) * Xm
        ok = sp.simplify((lhs - rhs).rewrite(sp.exp)) == sp.zeros(4)
        print(f"   exp(i th bSz) Sigma.pi exp(-i th bSz) == cos(2th) Sigma.pi {'+' if sgn > 0 else '-'} sin(2th) beta(Sigma x pi)_z :", ok)
    print("   Heisenberg picture with the Pauli factor exp(-i h t bSz): theta = h t, h = a b/2 (q = -1), so")
    print("   <Sigma.pi>(t) = cos(a b t) <Sigma.pi>_0 + sin(a b t) <beta(Sigma x pi)_z>_0")
    print("   (both brackets are constants of H_D, see 1 and 2), i.e. omega_a = a b = a eB/m EXACTLY in 2D.")


if __name__ == "__main__":
    main()
