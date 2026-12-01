"""K7.sa4: exact Landau-level (LL) model of the 2D Dirac(-Pauli) electron in a uniform field (p_z = 0).

Conventions as in sa4_core.py: q = -1, B = b z-hat (b > 0), symmetric gauge, pi = p - qA,
[pi_x, pi_y] = i q b = -i b. Cyclotron ladder a = (pi_x - i pi_y)/sqrt(2b), [a, a^dag] = 1, so
    pi_x = sqrt(b/2)(a + a^dag),  pi_y = i sqrt(b/2)(a - a^dag),  pi_+ = pi_x + i pi_y = sqrt(2b) a^dag.
The guiding-centre mode commutes with H and with every observable used here (Sigma, beta, pi), so
only the cyclotron mode is kept: a centred Gaussian of width sigma at rest has the reduced cyclotron
state diag P(n) = (1 - t^2) t^(2n), t = (sigma^2 - l^2)/(sigma^2 + l^2), l = 1/sqrt(b); a Gaussian of
width l whose guiding centre is at the origin and whose kinetic momentum is p0 (real, along x) is the
coherent state alpha = p0/sqrt(2b).

Analytic spectrum (derived in the START entry, checked here and in sa4_algebra.py):
    E(n, down) = +-sqrt(1 + 2bn) - h,  E(n, up) = +-sqrt(1 + 2b(n+1)) + h,  h = -mu' b = a b / 2 (q = -1).
"""
import numpy as np

S0 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
BETA = np.block([[S0, Z2], [Z2, -S0]])
AX = np.block([[Z2, SX], [SX, Z2]])
AY = np.block([[Z2, SY], [SY, Z2]])
SIGX = np.block([[SX, Z2], [Z2, SX]])
SIGY = np.block([[SY, Z2], [Z2, SY]])
SIGZ = np.block([[SZ, Z2], [Z2, SZ]])
BSZ = BETA @ SIGZ


class LLModel:
    def __init__(self, b, a=0.0, nmax=80, q=-1.0):
        assert q == -1.0, "only the electron sign convention is implemented"
        self.b, self.a, self.nmax = b, a, nmax
        n = np.arange(nmax)
        lad = np.diag(np.sqrt(n[1:]), 1).astype(complex)        # a |n> = sqrt(n) |n-1>
        self.lad = lad
        I = np.eye(nmax)
        self.pix = np.sqrt(b / 2) * (lad + lad.conj().T)
        self.piy = 1j * np.sqrt(b / 2) * (lad - lad.conj().T)
        self.h = a * b / 2.0                                    # -mu' b with mu' = a q / 2, q = -1
        self.H = (np.kron(BETA, I) + np.kron(AX, self.pix) + np.kron(AY, self.piy)
                  + self.h * np.kron(BSZ, I))
        self.E, self.V = np.linalg.eigh(self.H)
        self.I = I
        # observables (4 nmax x 4 nmax)
        E01 = np.zeros((4, 4), complex)
        E01[0, 1] = 2.0
        E23 = np.zeros((4, 4), complex)
        E23[2, 3] = 2.0
        self.ops = dict(
            S_up=np.kron(E01, I), S_lo=np.kron(E23, I),
            pi=np.kron(np.eye(4), self.pix + 1j * self.piy),
            Sdotpi=np.kron(SIGX, self.pix) + np.kron(SIGY, self.piy),
            Sxpi=np.kron(BETA @ SIGX, self.piy) - np.kron(BETA @ SIGY, self.pix),
            pi_upL=np.kron(np.diag([1.0, 0, 0, 1.0]).astype(complex), self.pix + 1j * self.piy),
            pi_dnL=np.kron(np.diag([0, 1.0, 1.0, 0]).astype(complex), self.pix + 1j * self.piy),
            w_upL=np.kron(np.diag([1.0, 0, 0, 1.0]).astype(complex), I),
            Sz=np.kron(SIGZ, I), bSz=np.kron(BSZ, I), E=self.H,
        )

    # ------------------------------------------------------------------ states
    def upper_state(self, chi, orbital):
        """chi (2-spinor, upper) x orbital amplitude vector (length nmax)."""
        chi = np.asarray(chi, complex) / np.linalg.norm(chi)
        v = np.zeros(4 * self.nmax, complex)
        v[0:self.nmax] = chi[0] * orbital
        v[self.nmax:2 * self.nmax] = chi[1] * orbital
        return v

    def coherent(self, alpha):
        n = np.arange(self.nmax)
        from scipy.special import gammaln
        logc = -0.5 * abs(alpha) ** 2 + n * np.log(abs(alpha) + 1e-300) - 0.5 * gammaln(n + 1)
        c = np.exp(logc) * np.exp(1j * n * np.angle(alpha))
        if alpha == 0:
            c = np.zeros(self.nmax)
            c[0] = 1.0
        return c

    def thermal_weights(self, sigma):
        l2 = 1.0 / self.b
        t = (sigma**2 - l2) / (sigma**2 + l2)
        n = np.arange(self.nmax)
        return (1 - t * t) * t ** (2 * n)

    def Pplus(self):
        Vp = self.V[:, self.E > 0]
        return Vp @ Vp.conj().T

    def density_rest(self, sigma, chi):
        """Projected, normalised density matrix for a centred Gaussian at rest (mixed in the cyclotron mode)."""
        P = self.thermal_weights(sigma)
        rho = np.zeros((4 * self.nmax,) * 2, complex)
        for n, w in enumerate(P):
            if w < 1e-18:
                continue
            orb = np.zeros(self.nmax)
            orb[n] = 1.0
            v = self.upper_state(chi, orb)
            rho += w * np.outer(v, v.conj())
        Pp = self.Pplus()
        rho = Pp @ rho @ Pp
        return rho / np.trace(rho).real, float(P[-5:].sum())

    def density_coherent(self, p0, chi):
        """Projected pure state for the moving coherent packet (sigma = l_B, guiding centre at origin)."""
        alpha = p0 / np.sqrt(2 * self.b)
        orb = self.coherent(alpha)
        v = self.Pplus() @ self.upper_state(chi, orb)
        v /= np.linalg.norm(v)
        return np.outer(v, v.conj()), float(np.sum(np.abs(orb[-5:]) ** 2))

    # ------------------------------------------------------------------ dynamics
    def series(self, rho, t, keys=("S_up", "S_lo", "pi", "Sdotpi", "Sz", "bSz", "E")):
        """<O>(t) = tr(rho(t) O) for the requested observables, exactly (eigen-decomposition)."""
        V, E = self.V, self.E
        rt = V.conj().T @ rho @ V
        out = {}
        dE = E[:, None] - E[None, :]
        nz = np.abs(rt) > 1e-16
        ii, jj = np.nonzero(nz)
        r_ij = rt[ii, jj]
        w_ij = dE[ii, jj]
        for k in keys:
            Ot = V.conj().T @ self.ops[k] @ V
            amp = r_ij * Ot[jj, ii]
            # tr(rho(t) O) = sum_ij rt_ij exp(-i (E_i - E_j) t) Ot_ji
            out[k] = np.exp(-1j * np.outer(t, w_ij)) @ amp
        out["t"] = np.asarray(t)
        return out

    def frequencies(self, rho, key="S_up", top=8):
        """Frequencies (E_j - E_i, as exp(+i w t)) and amplitudes present in <O>(t), largest first."""
        V, E = self.V, self.E
        rt = V.conj().T @ rho @ V
        Ot = V.conj().T @ self.ops[key] @ V
        amp = rt * Ot.T
        w = -(E[:, None] - E[None, :])
        wr = np.round(w.ravel(), 12)
        ar = amp.ravel()
        uniq = {}
        for wi, ai in zip(wr, ar):
            if abs(ai) > 1e-14:
                uniq[wi] = uniq.get(wi, 0) + ai
        items = sorted(uniq.items(), key=lambda kv: -abs(kv[1]))[:top]
        return items


def analytic_levels(b, a=0.0, nmax=10):
    """Positive-energy levels (value, label) from the closed form."""
    h = a * b / 2
    lev = []
    for n in range(nmax):
        lev.append((np.sqrt(1 + 2 * b * n) - h, f"(n={n}, down)"))
        lev.append((np.sqrt(1 + 2 * b * (n + 1)) + h, f"(n={n}, up)"))
    return sorted(lev)


if __name__ == "__main__":
    # self-check: truncated LL Hamiltonian reproduces the closed-form levels
    for b, a in ((0.05, 0.0), (0.05, 0.1), (0.01, -0.5)):
        m = LLModel(b, a, nmax=60)
        # drop the truncation artefacts: eigenvectors living on the top Fock states
        top = np.zeros(m.nmax, bool)
        top[-3:] = True
        wtop = np.sum(np.abs(m.V.reshape(4, m.nmax, -1)[:, top, :]) ** 2, axis=(0, 1))
        good = (m.E > 0) & (wtop < 1e-6)
        print(f"   truncation artefacts removed: {int(np.sum((m.E > 0) & (wtop >= 1e-6)))}")
        Ep = np.sort(m.E[good])[:12]
        Ean = np.array([v for v, _ in analytic_levels(b, a, 10)])[:12]
        print(f"b={b} a={a}: max |E_LL - E_closed| (lowest 12) = {np.abs(Ep - Ean).max():.2e}")
        print("   lowest levels:", np.round(Ep[:6], 8))
