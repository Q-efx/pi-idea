"""K8.sa2 B2 library: exact classical field in a 1D cavity with one moving perfect mirror.

Field A(t,x) on 0 <= x <= L(t), A_tt = A_xx (c = 1), A(t,0) = A(t,L(t)) = 0, energy
E = (1/2) int (A_t^2 + A_x^2) dx (EM in 1D: A = vector potential, E = -A_t, B = A_x).

Exact solution by characteristics (Moore's function, Moore J. Math. Phys. 11, 2679 (1970) --
reference to verify):  A = F(R(t+x)) - F(R(t-x)),  F 2-periodic, with
    R(t + L(t)) = R(t - L(t)) + 2.
The wall is at rest at L0 for t <= 0, so R(u) = u/L0 for u <= L0.  For u > L0 we trace the
light ray back: solve t_r + L(t_r) = u, then u -> t_r - L(t_r), adding 2 to R per reflection
and a Doppler factor (1 - v)/(1 + v) to R' (from differentiating Moore's relation).
With g(u) = F'(R(u)) R'(u):
    A_t = g(t+x) - g(t-x),  A_x = g(t+x) + g(t-x),  E(t) = int_{t-L}^{t+L} g(u)^2 du.
Force of the field on the mirror (derived, see report):  F = (1/2)(1 - v^2) A_x(L)^2,
so dE/dt = -F v exactly.
"""
import numpy as np

# --- Gauss-Kronrod 7/15 nodes and weights (standard QUADPACK values) -------------------
_XGK = np.array([0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                 0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                 0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                 0.207784955007898467600689403773245, 0.000000000000000000000000000000000])
_WGK = np.array([0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                 0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                 0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                 0.204432940075298892414161999234649, 0.209482141084727828012999174891714])
_WG = np.array([0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                0.381830050505118944950369775488975, 0.417959183673469387755102040816327])
XK = np.concatenate([-_XGK[:-1], _XGK[::-1]])          # 15 nodes, ascending
WK = np.concatenate([_WGK[:-1], _WGK[::-1]])
# Gauss 7-point nodes are XGK[1], [3], [5], [7] (and negatives)
G_IDX = np.array([1, 3, 5, 7, 9, 11, 13])
WG = np.concatenate([_WG[:-1], _WG[::-1]])


def adaptive_quad(f, edges, rtol=1e-15, atol=0.0, maxit=80):
    """Vectorised adaptive Gauss-Kronrod (7/15) on panels given by sorted 'edges'.
    f takes an array of any shape and returns an array of the same shape."""
    a = np.asarray(edges[:-1], float)
    b = np.asarray(edges[1:], float)
    keep = b > a
    a, b = a[keep], b[keep]
    total_done = 0.0
    span = b.sum() - a.sum() if len(a) else 1.0
    span = max(span, 1e-300)
    est = None
    for _ in range(maxit):
        if len(a) == 0:
            break
        mid, half = 0.5 * (a + b), 0.5 * (b - a)
        x = mid[:, None] + half[:, None] * XK[None, :]
        fx = f(x)
        K = half * (fx @ WK)
        G = half * (fx[:, G_IDX] @ WG)
        err = np.abs(K - G)
        if est is None:
            est = abs(total_done + K.sum())
        else:
            est = max(est, abs(total_done + K.sum()))
        ok = err <= np.maximum(rtol * est * (b - a) / span * 50, atol) + 1e-300
        ok |= half < 1e-14 * max(1.0, np.abs(mid).max())
        total_done += K[ok].sum() if ok.any() else 0.0
        a, b = a[~ok], b[~ok]
        if len(a):
            m = 0.5 * (a + b)
            a, b = np.concatenate([a, m]), np.concatenate([m, b])
    else:
        raise RuntimeError("adaptive_quad did not converge")
    return total_done


def gl_nodes(edges, n=20):
    x0, w0 = np.polynomial.legendre.leggauss(n)
    a = np.asarray(edges[:-1], float)
    b = np.asarray(edges[1:], float)
    keep = b > a
    a, b = a[keep], b[keep]
    x = (0.5 * (b - a))[:, None] * x0[None, :] + (0.5 * (b + a))[:, None]
    w = (0.5 * (b - a))[:, None] * w0[None, :]
    return x.ravel(), w.ravel()


# --- wall motions -------------------------------------------------------------------------
def _psi(t):
    out = np.zeros_like(t)
    m = t > 0
    out[m] = np.exp(-1.0 / t[m])
    return out


STEPS = {
    # name: (s(tau), s'(tau), max s')
    "C0": (lambda s: s, lambda s: np.ones_like(s), 1.0),
    "C1": (lambda s: s * s * (3 - 2 * s), lambda s: 6 * s * (1 - s), 1.5),
    "C2": (lambda s: s ** 3 * (10 - 15 * s + 6 * s * s), lambda s: 30 * s * s * (1 - s) ** 2, 1.875),
    "Cinf": (lambda s: _psi(s) / (_psi(s) + _psi(1 - s)),
             lambda s: (_psi(s) / np.where(s > 0, s * s, 1) * _psi(1 - s)
                        + _psi(s) * _psi(1 - s) / np.where(s < 1, (1 - s) ** 2, 1))
             / (_psi(s) + _psi(1 - s)) ** 2, 2.0),
}



# --- numba kernel for Moore's function (same algorithm as Wall.R_numpy, scalar loop) -------
from math import exp, sin, cos, floor  # noqa: E402
from numba import njit  # noqa: E402


@njit(cache=True)
def _L_v(t, kind, L0, L1, T, eps, Om, step):
    if kind == 0:
        if t <= 0.0:
            return L0, 0.0
        if t >= T:
            return L1, 0.0
        tau = t / T
        dL = L1 - L0
        if step == 0:
            s, sp = tau, 1.0
        elif step == 1:
            s, sp = tau * tau * (3 - 2 * tau), 6 * tau * (1 - tau)
        elif step == 2:
            s = tau ** 3 * (10 - 15 * tau + 6 * tau * tau)
            sp = 30 * tau * tau * (1 - tau) ** 2
        else:
            a = exp(-1.0 / tau) if tau > 0 else 0.0
            b = exp(-1.0 / (1 - tau)) if tau < 1 else 0.0
            s = a / (a + b)
            sp = (a / (tau * tau) * b + a * b / ((1 - tau) * (1 - tau))) / ((a + b) * (a + b))
        return L0 + dL * s, dL * sp / T
    if t <= 0.0:
        return L0, 0.0
    return L0 * (1 + eps * sin(Om * t)), L0 * eps * Om * cos(Om * t)


@njit(cache=True)
def _R_kernel(us, outR, outRp, kind, L0, L1, T, eps, Om, step, Lmin, Lmax):
    for i in range(us.size):
        u = us[i]
        k = 0.0
        D = 1.0
        if kind == 0 and u >= T + L1:
            m = floor((u - T - L1) / (2 * L1)) + 1
            u -= 2 * L1 * m
            k += m
        while u > L0:
            lo = u - Lmax
            hi = u - Lmin
            Lg, vg = _L_v(u - L0, kind, L0, L1, T, eps, Om, step)
            t = u - Lg
            if t < lo:
                t = lo
            if t > hi:
                t = hi
            for _ in range(100):
                L, v = _L_v(t, kind, L0, L1, T, eps, Om, step)
                f = t + L - u
                if f > 0:
                    hi = t
                else:
                    lo = t
                tn = t - f / (1 + v)
                if not (tn > lo and tn < hi):
                    tn = 0.5 * (lo + hi)
                if abs(tn - t) <= 4e-16 * max(1.0, abs(t)):
                    t = tn
                    break
                t = tn
            L, v = _L_v(t, kind, L0, L1, T, eps, Om, step)
            D *= (1 - v) / (1 + v)
            u = t - L
            k += 1
        outR[i] = 2 * k + u / L0
        outRp[i] = D / L0


class Wall:
    """Mirror trajectory x = L(t); at rest at L0 for t <= 0."""

    def __init__(self, L0=1.0, kind="ramp", step="C2", L1=0.5, vmax=0.01, eps=0.0, Omega=None):
        self.L0 = float(L0)
        self.kind = kind
        if kind == "ramp":
            self.s, self.sp, spmax = STEPS[step]
            self.L1 = float(L1)
            self.dL = self.L1 - self.L0
            self.T = abs(self.dL) * spmax / vmax
            self.Lmin, self.Lmax = min(self.L0, self.L1), max(self.L0, self.L1)
            self.kinks = [0.0, self.T]
        elif kind == "sine":
            self.eps = eps
            self.Omega = Omega
            self.Lmin, self.Lmax = self.L0 * (1 - eps), self.L0 * (1 + eps)
            self.kinks = [0.0]
            self.T = np.inf
        else:
            raise ValueError(kind)
        self.use_numba = True
        if kind == "ramp":
            self._par = (0, self.L0, self.L1, self.T, 0.0, 0.0, ("C0", "C1", "C2", "Cinf").index(step),
                         self.Lmin, self.Lmax)
        else:
            self._par = (1, self.L0, self.L0, np.inf, eps, Omega, 0, min(self.Lmin, self.Lmax),
                         max(self.Lmin, self.Lmax))

    def L(self, t):
        t = np.asarray(t, float)
        if self.kind == "ramp":
            tau = np.clip(t / self.T, 0.0, 1.0)
            return self.L0 + self.dL * self.s(tau)
        return np.where(t > 0, self.L0 * (1 + self.eps * np.sin(self.Omega * np.maximum(t, 0))),
                        self.L0)

    def v(self, t):
        t = np.asarray(t, float)
        if self.kind == "ramp":
            inside = (t >= 0) & (t <= self.T)
            tau = np.clip(t / self.T, 0.0, 1.0)
            return np.where(inside, self.dL * self.sp(tau) / self.T, 0.0)
        return np.where(t >= 0, self.L0 * self.eps * self.Omega * np.cos(self.Omega * np.maximum(t, 0)),
                        0.0)

    def solve(self, u, sign):
        """Solve t + sign*L(t) = u for t (monotone since |v| < 1); vectorised hybrid Newton."""
        u = np.asarray(u, float)
        lo = u - sign * self.Lmax if sign > 0 else u + self.Lmin
        hi = u - sign * self.Lmin if sign > 0 else u + self.Lmax
        lo, hi = np.minimum(lo, hi), np.maximum(lo, hi)
        t = u - sign * self.L(u - sign * self.L0)
        t = np.clip(t, lo, hi)
        for _ in range(100):
            f = t + sign * self.L(t) - u
            pos = f > 0
            hi = np.where(pos, t, hi)
            lo = np.where(pos, lo, t)
            tn = t - f / (1 + sign * self.v(t))
            bad = ~((tn > lo) & (tn < hi))
            tn = np.where(bad, 0.5 * (lo + hi), tn)
            done = np.abs(tn - t) <= 4e-16 * np.maximum(1.0, np.abs(t))
            t = tn
            if done.all():
                break
        return t

    def R(self, u):
        """Moore's function R(u) and R'(u) (any array shape); numba kernel by default."""
        if self.use_numba:
            u = np.asarray(u, float)
            uf = np.ascontiguousarray(u.ravel())
            R = np.empty_like(uf)
            Rp = np.empty_like(uf)
            _R_kernel(uf, R, Rp, *self._par)
            return R.reshape(u.shape), Rp.reshape(u.shape)
        return self.R_numpy(u)

    def R_numpy(self, u):
        """Moore's function R(u) and R'(u) (any array shape), vectorised numpy version."""
        u = np.asarray(u, float)
        uu = u.ravel().copy()
        k = np.zeros(uu.shape)
        D = np.ones(uu.shape)
        if self.kind == "ramp":
            # reflections off the wall at rest at L1 (t_r >= T): u -> u - 2 L1, R += 2, D *= 1
            m = np.where(uu >= self.T + self.L1,
                         np.floor((uu - self.T - self.L1) / (2 * self.L1)) + 1, 0.0)
            uu -= 2 * self.L1 * m
            k += m
        idx = np.nonzero(uu > self.L0)[0]
        while idx.size:
            ua = uu[idx]
            tr = self.solve(ua, +1)
            v = self.v(tr)
            D[idx] *= (1 - v) / (1 + v)
            uu[idx] = tr - self.L(tr)
            k[idx] += 1
            idx = idx[uu[idx] > self.L0]
        return (2 * k + uu / self.L0).reshape(u.shape), (D / self.L0).reshape(u.shape)

    def singular_u(self, umax):
        """u values where R (or a derivative) is non-smooth: forward images of the wall's kinks."""
        out = []
        for tk in self.kinks:
            u = tk + float(self.L(tk))
            while u < umax:
                out.append(u)
                # forward map: t with t - L(t) = u, then u' = t + L(t)
                t = float(self.solve(np.array([u]), -1)[0])
                u = t + float(self.L(t))
        return np.array(sorted(out))


class Field:
    """Initial standing waves at rest-wall L0:  A(0,x) = sum_n a_n sin(n pi x/L0), A_t(0,x) = 0,
    i.e. F(s) = sum_n (a_n/2) sin(n pi s)."""

    def __init__(self, wall, amps):
        self.w = wall
        self.amps = dict(amps)

    def F(self, s):
        return sum(0.5 * a * np.sin(n * np.pi * s) for n, a in self.amps.items())

    def Fp(self, s):
        return sum(0.5 * a * n * np.pi * np.cos(n * np.pi * s) for n, a in self.amps.items())

    def g(self, u):
        R, Rp = self.w.R(u)
        return self.Fp(R) * Rp

    def A_and_g(self, u):
        R, Rp = self.w.R(u)
        return self.F(R), self.Fp(R) * Rp

    def energy(self, t, sing, rtol=1e-15, panel=0.25):
        L = float(self.w.L(t))
        lo, hi = t - L, t + L
        inner = sing[(sing > lo) & (sing < hi)]
        n_init = max(4, int(np.ceil(2 * L / panel)))
        edges = np.unique(np.concatenate([np.linspace(lo, hi, n_init + 1), inner]))
        return adaptive_quad(lambda u: self.g(u) ** 2, edges, rtol=rtol)

    def wall_slope(self, t):
        """A_x at the mirror, from both characteristics (no use of Moore's relation)."""
        t = np.asarray(t, float)
        L = self.w.L(t)
        return self.g(t + L) + self.g(t - L)

    def force(self, t, kind="exact"):
        t = np.asarray(t, float)
        v = self.w.v(t)
        L = self.w.L(t)
        gp, gm = self.g(t + L), self.g(t - L)
        Ax = gp + gm
        At = gp - gm
        if kind == "exact":
            return 0.5 * (1 - v * v) * Ax * Ax
        if kind == "static":       # rest-wall formula B^2/2 with the lab field
            return 0.5 * Ax * Ax
        if kind == "energy_density":  # u = (A_t^2 + A_x^2)/2 at the wall
            return 0.5 * (At * At + Ax * Ax)
        raise ValueError(kind)

    def singular_t(self, sing, tmax):
        """times where the force integrand is non-smooth: t +- L(t) hits a singular u."""
        ts = list(self.w.kinks)
        if len(sing):
            for sg in (+1, -1):
                tt = self.w.solve(sing, sg)
                ts.extend(tt[(tt > 0) & (tt < tmax)].tolist())
        return np.array(sorted(set(ts)))

    def modes(self, t, nmodes, sing, panels=16, nodes=20):
        """Projections on the instantaneous modes phi_n = sqrt(2/L) sin(n pi x/L(t)):
        q_n = int A phi_n, P_n = int A_t phi_n, E_n = (P_n^2 + w_n^2 q_n^2)/2, J_n = E_n/w_n."""
        L = float(self.w.L(t))
        xs = np.abs(sing - t)
        inner = xs[(xs > 0) & (xs < L)]
        edges = np.unique(np.concatenate([np.linspace(0, L, panels + 1), inner]))
        x, wq = gl_nodes(edges, nodes)
        Fp_, gp = self.A_and_g(t + x)
        Fm_, gm = self.A_and_g(t - x)
        A = Fp_ - Fm_
        At = gp - gm
        n = np.arange(1, nmodes + 1)
        phi = np.sqrt(2 / L) * np.sin(np.outer(n, x) * np.pi / L)
        q = phi @ (wq * A)
        P = phi @ (wq * At)
        w = n * np.pi / L
        En = 0.5 * (P * P + w * w * q * q)
        return En, En / w, q, P


    # ---------------- vectorised over many times (one chain trace for all nodes) -----------
    def energies(self, ts, sing, panel=0.1, nodes=20, chunk=40):
        """E(t) = int_{t-L}^{t+L} g^2 du for all t in ts (composite GL with breakpoints).
        panel: float or function of t (panel width)."""
        out = []
        pf = panel if callable(panel) else (lambda t: panel)
        for i0 in range(0, len(ts), chunk):
            us, ws, seg = [], [], []
            for j, t in enumerate(ts[i0:i0 + chunk]):
                L = float(self.w.L(t))
                lo, hi = t - L, t + L
                inner = sing[(sing > lo) & (sing < hi)]
                npan = max(2, int(np.ceil(2 * L / pf(t))))
                x, w = gl_nodes(np.unique(np.concatenate([np.linspace(lo, hi, npan + 1), inner])),
                                nodes)
                us.append(x); ws.append(w); seg.append(np.full(x.size, j))
            u = np.concatenate(us); w = np.concatenate(ws); seg = np.concatenate(seg)
            g = self.g(u)
            out.append(np.bincount(seg, weights=w * g * g))
        return np.concatenate(out)

    def wall_terms(self, t):
        t = np.asarray(t, float)
        L = self.w.L(t)
        gp, gm = self.g(t + L), self.g(t - L)
        return self.w.v(t), gp + gm, gp - gm

    def work(self, ts, sing, panel=0.05, nodes=20, chunk=200000):
        """cumulative W(t) = int_0^t F v dt' at the sample times ts (ts[0] = 0), for three
        force laws: exact (1/2)(1-v^2)A_x^2, static (1/2)A_x^2, energy density (A_t^2+A_x^2)/2."""
        st = self.singular_t(sing, ts[-1] + 1)
        if callable(panel):     # panel width as a function of t: march
            grid = [ts[0]]
            while grid[-1] < ts[-1]:
                grid.append(grid[-1] + panel(grid[-1]))
            grid = np.array(grid[:-1] + [ts[-1]])
        else:
            npan = max(1, int(np.ceil((ts[-1] - ts[0]) / panel)))
            grid = np.linspace(ts[0], ts[-1], npan + 1)
        edges = np.unique(np.concatenate([grid, st[(st > ts[0]) & (st < ts[-1])], ts]))
        x, w = gl_nodes(edges, nodes)
        acc = {k: np.empty(x.size) for k in ("exact", "static", "energy_density")}
        for i0 in range(0, x.size, chunk):
            v, Ax, At = self.wall_terms(x[i0:i0 + chunk])
            acc["exact"][i0:i0 + chunk] = 0.5 * (1 - v * v) * Ax * Ax * v
            acc["static"][i0:i0 + chunk] = 0.5 * Ax * Ax * v
            acc["energy_density"][i0:i0 + chunk] = 0.5 * (At * At + Ax * Ax) * v
        npanel = len(edges) - 1
        out = {}
        for k, f in acc.items():
            per = (w * f).reshape(npanel, nodes).sum(1)
            cum = np.concatenate([[0.0], np.cumsum(per)])
            out[k] = cum[np.searchsorted(edges, ts)]   # W(ts) - W(ts[0])
        return out

    def modes_many(self, ts, nmodes, sing, panels=16, nodes=20, chunk=20):
        """E_n and J_n = E_n/w_n on the instantaneous modes for all t in ts."""
        En_all, J_all = [], []
        n = np.arange(1, nmodes + 1)
        for i0 in range(0, len(ts), chunk):
            xs, ws, seg, Ls = [], [], [], []
            tt = ts[i0:i0 + chunk]
            for j, t in enumerate(tt):
                L = float(self.w.L(t))
                d = np.abs(sing - t)
                inner = d[(d > 0) & (d < L)]
                x, w = gl_nodes(np.unique(np.concatenate([np.linspace(0, L, panels + 1), inner])),
                                nodes)
                xs.append(x); ws.append(w); seg.append(np.full(x.size, j)); Ls.append(L)
            x = np.concatenate(xs); w = np.concatenate(ws); seg = np.concatenate(seg)
            Ls = np.array(Ls)
            tn = np.asarray(tt)[seg]
            Fp_, gp = self.A_and_g(tn + x)
            Fm_, gm = self.A_and_g(tn - x)
            A = Fp_ - Fm_
            At = gp - gm
            for j in range(len(tt)):
                m = seg == j
                phi = np.sqrt(2 / Ls[j]) * np.sin(np.outer(n, x[m]) * np.pi / Ls[j])
                q = phi @ (w[m] * A[m])
                P = phi @ (w[m] * At[m])
                wn = n * np.pi / Ls[j]
                En = 0.5 * (P * P + wn * wn * q * q)
                En_all.append(En)
                J_all.append(En / wn)
        return np.array(En_all), np.array(J_all)
