"""K6.sa2 / B4b -- why a site-1 start returns with exponent nu = 3/2 (K1 #17), and controls.

Run (from the project root), one part at a time, each <= ~2.5 min:
  OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python experiments/k6/sa2_b4_return.py flux
  OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python experiments/k6/sa2_b4_return.py direct
  OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python experiments/k6/sa2_b4_return.py more

Model: K1.sa2's fixed-end chain (experiments/k1/sa2_linear.py, imported), share vector
a_i = sqrt(E_i/H), return distance d = |a(t) - a(0)|, mean return interval tau(delta) ~ delta^-nu.
The motion is a straight-line flow phi(t) = phi0 + omega t on the mode-phase torus T^N.

Mechanism tested (scratchpad [K6.sa2] 15:40):
  site-1 start (x_1 = 1, p = 0) has s_3 = ... = s_N = 0.  Near the start only the momenta p_j
  (j >= 3) are linear in the phase mismatch (p = 0 is a time-reversal point, so x and the
  other shares move quadratically), and the flow is tangent to all those linear directions
  because pdot_j(0) = -(K x0)_j = 0 for j >= 3.  Return set ~ slab: thickness ~delta in N-2
  directions, ~sqrt(delta) in 2 directions (one of them the flow) -> the flow sees a cross
  section delta^(N-2) * delta^(1/2)  ->  nu = N - 3/2.
Methods:
  (A) direct event-safe time scan (own numba code, same distance and 'pass' counting as K1):
      tau_pass(delta) = T / (# entries that follow an excursion beyond 2 delta).
  (B) exact flux (Kac) formula for small delta: tau_pass = (2 pi)^N / (|omega| * sum over the
      isolated preimages phi* of the area of {y perpendicular to omega : the line phi* + y + s omega
      enters the delta-set}), computed on an adaptive grid aligned with the slab.
"""
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "k1"))
from sa2_linear import chain, initial_state, mode_coeffs, energy  # noqa: E402

WEAK = (1.0, 0.1)
STRONG = (0.0, 1.0)


# ----------------------------------------------------------------------------- shares on the torus
def setup(N, cp, init):
    ch = chain(N, *cp)
    x0, p0 = initial_state(ch, init) if isinstance(init, (str, tuple)) else init
    A, B = mode_coeffs(ch, x0, p0)
    H = energy(ch, x0, p0)
    R = np.sqrt(A**2 + (B / ch["w"]) ** 2)          # q_k = R_k cos(phi_k), phi_k(0) = phi0_k
    phi0 = np.arctan2(-B / ch["w"], A)              # q = A cos wt + B/w sin wt = R cos(wt + phi0)
    return ch, R, phi0, H


def shares(ch, R, H, phis):
    """a(phi) for phases phis (M, N): q_k = R_k cos phi_k, pi_k = -R_k w_k sin phi_k."""
    w, Phi = ch["w"], ch["Phi"]
    q = R * np.cos(phis)
    pq = -R * w * np.sin(phis)
    x = q @ Phi.T
    p = pq @ Phi.T
    N = x.shape[1]
    xpad = np.zeros((x.shape[0], N + 2))
    xpad[:, 1:-1] = x
    U = 0.5 * ch["kappa"] * np.diff(xpad, axis=1) ** 2
    E = 0.5 * p**2 + 0.5 * ch["om0"] ** 2 * x**2 + 0.5 * U[:, :-1] + 0.5 * U[:, 1:]
    E[:, 0] += 0.5 * U[:, 0]
    E[:, -1] += 0.5 * U[:, -1]
    return np.sqrt(np.clip(E / H, 0, None))


def dist(ch, R, H, a0, phis):
    return np.linalg.norm(shares(ch, R, H, np.atleast_2d(phis)) - a0, axis=1)


# ----------------------------------------------------------------------------- (A) direct scan
@njit(cache=True)
def scan(w, Phi, R, phi0, om0, kappa, H, a0, deltas, Tmax):
    N = w.shape[0]
    nd = deltas.shape[0]
    L = 0.0
    for k in range(N):
        L = max(L, w[k])
    armed = np.zeros(nd, dtype=np.bool_)
    npass = np.zeros(nd, dtype=np.int64)
    x = np.empty(N)
    p = np.empty(N)
    E = np.empty(N)
    t = 0.0
    while t < Tmax:
        for i in range(N):
            x[i] = 0.0
            p[i] = 0.0
        for k in range(N):
            c = R[k] * np.cos(w[k] * t + phi0[k])
            s = -R[k] * w[k] * np.sin(w[k] * t + phi0[k])
            for i in range(N):
                x[i] += Phi[i, k] * c
                p[i] += Phi[i, k] * s
        for i in range(N):
            E[i] = 0.5 * p[i] * p[i] + 0.5 * om0[i] * om0[i] * x[i] * x[i]
        for sidx in range(N + 1):
            xl = x[sidx - 1] if sidx >= 1 else 0.0
            xr = x[sidx] if sidx <= N - 1 else 0.0
            U = 0.5 * kappa * (xr - xl) ** 2
            if sidx >= 1 and sidx <= N - 1:
                E[sidx - 1] += 0.5 * U
                E[sidx] += 0.5 * U
            elif sidx == 0:
                E[0] += U
            else:
                E[N - 1] += U
        d2 = 0.0
        for i in range(N):
            v = E[i] / H
            ai = np.sqrt(v) if v > 0 else 0.0
            d2 += (ai - a0[i]) ** 2
        d = np.sqrt(d2)
        gap = 1e300
        dnear = deltas[0]
        for j in range(nd):
            if d > 2.0 * deltas[j]:
                armed[j] = True
            elif d < deltas[j] and armed[j]:
                npass[j] += 1
                armed[j] = False
            g = min(abs(d - deltas[j]), abs(d - 2.0 * deltas[j]))
            if g < gap:
                gap = g
                dnear = deltas[j]
        h = max(gap / L, 0.01 * dnear / L)    # |dd/dt| <= L (K1 report); visits < 1% of delta may be missed
        t += h
    return npass


def direct(N, cp, init, deltas, Tmax):
    ch, R, phi0, H = setup(N, cp, init)
    a0 = shares(ch, R, H, phi0[None])[0]
    npass = scan(ch["w"], ch["Phi"], R, phi0, ch["om0"], ch["kappa"], H, a0, deltas, Tmax)
    return np.where(npass > 0, Tmax / np.maximum(npass, 1), np.nan), npass


# ----------------------------------------------------------------------------- (B) flux method
def preimages(ch, R, H, a0, phi0, rng, nstart=400):
    """All phi* on T^N with a(phi*) = a0 (isolated points), by multistart minimisation of d^2."""
    N = len(R)
    f = lambda ph: dist(ch, R, H, a0, ph)[0] ** 2  # noqa: E731
    sols = []
    for _ in range(nstart):
        r = minimize(f, rng.uniform(0, 2 * np.pi, N), method="Nelder-Mead",
                     options=dict(xatol=1e-10, fatol=1e-20, maxiter=20000))
        if r.fun < 1e-14:
            ph = np.mod(r.x, 2 * np.pi)
            if not any(np.linalg.norm(np.angle(np.exp(1j * (ph - s)))) < 1e-3 for s in sols):
                sols.append(ph)
    return sols


def flux_area(ch, R, H, a0, phistar, omega, delta, n_perp=101, n_line=201):
    """Area of the set of transverse offsets y whose flow line enters {d < delta} near phi*.

    d^2 is smooth near phi* (zero shares enter as s_j = a_j^2), so its Hessian, restricted to the
    plane perpendicular to omega, gives the thin directions (extent delta/sqrt(lambda)); null
    directions are wide (set by quartic terms).  The grid is aligned with these eigenvectors and
    each half-width is enlarged until no hit touches the box edge and every hit line starts and
    ends outside 2 delta."""
    N = len(R)
    oh = omega / np.linalg.norm(omega)
    Q, _ = np.linalg.qr(np.column_stack([oh] + [np.eye(N)[i] for i in range(N)]))
    B0 = Q[:, 1:N]
    f = lambda y: dist(ch, R, H, a0, phistar + B0 @ y)[0] ** 2  # noqa: E731
    h = 1e-4
    Hs = np.zeros((N - 1, N - 1))
    for i in range(N - 1):
        for j in range(N - 1):
            ei, ej = np.eye(N - 1)[i] * h, np.eye(N - 1)[j] * h
            Hs[i, j] = (f(ei + ej) - f(ei - ej) - f(-ei + ej) + f(-ei - ej)) / (4 * h * h)
    lam, V = np.linalg.eigh(0.5 * (Hs + Hs.T))
    basis = B0 @ V
    lam_w = (dist(ch, R, H, a0, phistar + h * oh)[0] ** 2 + dist(ch, R, H, a0, phistar - h * oh)[0] ** 2) / (2 * h * h)
    thin = lam > 1e-6 * max(lam.max(), 1e-12)
    hw = np.where(thin, 1.5 * delta / np.sqrt(np.abs(lam) / 2 + 1e-300), 0.6 * np.sqrt(delta))
    hl = 1.5 * delta / np.sqrt(lam_w / 2) if lam_w > 1e-6 * max(lam.max(), 1e-12) else 0.6 * np.sqrt(delta)
    for _ in range(25):
        grids = [np.linspace(-hw[j], hw[j], n_perp) for j in range(N - 1)]
        mesh = np.meshgrid(*grids, indexing="ij")
        idx = np.stack([m.ravel() for m in np.meshgrid(*[np.arange(n_perp)] * (N - 1), indexing="ij")], axis=1)
        Y = np.stack([m.ravel() for m in mesh], axis=1) @ basis.T
        ss = np.linspace(-hl, hl, n_line)
        hit = np.zeros(len(Y), dtype=bool)
        endbad = False
        for chunk in np.array_split(np.arange(len(Y)), max(1, len(Y) * n_line // 1_500_000)):
            P = phistar + Y[chunk][:, None, :] + ss[None, :, None] * oh
            dd = dist(ch, R, H, a0, P.reshape(-1, N)).reshape(len(chunk), n_line)
            hh = dd.min(axis=1) < delta
            hit[chunk] = hh
            if np.any(hh & ((dd[:, 0] < 2 * delta) | (dd[:, -1] < 2 * delta))):
                endbad = True
        grow = False
        for j in range(N - 1):
            if np.any(hit & ((idx[:, j] == 0) | (idx[:, j] == n_perp - 1))):
                hw[j] *= 1.6
                grow = True
        if endbad:
            hl *= 1.6
            grow = True
        if not grow:
            break
    cell = np.prod([2 * hw[j] / (n_perp - 1) for j in range(N - 1)])
    return hit.sum() * cell, hw, hl, hit.sum()


def flux_tau(N, cp, init, deltas, rng, nstart=150, n_perp=101, n_line=201):
    ch, R, phi0, H = setup(N, cp, init)
    a0 = shares(ch, R, H, phi0[None])[0]
    stars = preimages(ch, R, H, a0, phi0, rng, nstart)
    omega = ch["w"]
    taus = []
    for dl in deltas:
        area = sum(flux_area(ch, R, H, a0, ps, omega, dl, n_perp, n_line)[0] for ps in stars)
        taus.append((2 * np.pi) ** N / (np.linalg.norm(omega) * area))
    return np.array(taus), stars


def slope(d, tau):
    return -np.polyfit(np.log(d), np.log(tau), 1)[0]


def part_local():
    print("[0] local structure at the N=3 site-1 start (strong coupling)")
    ch, R, phi0, H = setup(3, STRONG, "site1")
    A = R * np.cos(phi0)                               # = mode amplitudes A_k (B_k = 0)
    Kx0 = ch["K"] @ np.eye(3)[0]
    g = -A * ch["w"] * ch["Phi"][2, :]                 # gradient of p_3 w.r.t. the phases at the start
    print(f"    (K x0) = {Kx0}; omega . grad p_3 = {np.dot(ch['w'], g):.1e}  (= -(K x0)_3 = 0: flow lies in the slab)")
    a0 = shares(ch, R, H, phi0[None])[0]
    print(f"    a0 = {np.round(a0, 4)}   (a_3 = 0: the start is on an edge of the share octant)")
    gh = g / np.linalg.norm(g)
    oh = ch["w"] / np.linalg.norm(ch["w"])
    u = np.cross(oh, gh)
    u /= np.linalg.norm(u)
    for eps in (1e-2, 1e-3, 1e-4):
        dc, du, dw = (dist(ch, R, H, a0, phi0 + eps * v)[0] for v in (gh, u, oh))
        print(f"    mismatch {eps:.0e}: d along grad p3 = {dc:.3e}, along u = omega x grad p3: {du:.3e},"
              f" along the flow = {dw:.3e}")


def part_flux(rng):
    deltas_flux = np.array([1e-2, 3e-3, 1e-3, 3e-4, 1e-4])
    print("\n[1] flux method (exact for small delta), site-1 start, N = 3")
    for name, cp in (("strong", STRONG), ("weak", WEAK)):
        taus, stars = flux_tau(3, cp, "site1", deltas_flux, rng)
        loc = [slope(deltas_flux[i:i + 2], taus[i:i + 2]) for i in range(len(taus) - 1)]
        print(f"    {name:6s}: {len(stars)} isolated preimages {[np.round(x, 3) for x in stars]}")
        print(f"            tau = " + " ".join(f"{v:.3g}" for v in taus))
        print(f"            local nu between successive deltas: " + " ".join(f"{v:.3f}" for v in loc))
    print("\n[3] p_1 = 0.3 control by the flux method (prediction nu = 2)")
    init = (np.array([1.0, 0, 0]), np.array([0.3, 0, 0]))
    dl = np.array([1e-2, 3e-3, 1e-3, 3e-4])
    taus, stars = flux_tau(3, STRONG, init, dl, rng)
    print(f"    {len(stars)} preimages; local nu: "
          + " ".join(f"{slope(dl[i:i+2], taus[i:i+2]):.3f}" for i in range(len(dl) - 1)))


def part_direct(rng):
    print("\n[2] direct time scan (K1-style), N = 3: local nu over delta in [0.01, 0.025] and fits")
    deltas = np.array([0.1, 0.07, 0.05, 0.035, 0.025, 0.018, 0.013, 0.01, 0.007, 0.005])
    cases = [("strong site-1 (p=0)", STRONG, "site1", 4e6, 1.5),
             ("weak   site-1 (p=0)", WEAK, "site1", 4e6, 1.5),
             ("strong site-1, p_1=0.3", STRONG, (np.array([1.0, 0, 0]), np.array([0.3, 0, 0])), 1e7, 2.0),
             ("strong generic x, p=0", STRONG, (np.array([1.0, 0.6, -0.3]), np.zeros(3)), 4e6, 1.0)]
    direct_res = {}
    for name, cp, init, T, pred in cases:
        tp, npas = direct(3, cp, init, deltas, T)
        direct_res[name] = tp
        ok = npas >= 30
        j1, j2 = np.where(np.isclose(deltas, 0.025))[0][0], np.where(np.isclose(deltas, 0.01))[0][0]
        loc = np.log(tp[j2] / tp[j1]) / np.log(deltas[j1] / deltas[j2])
        nu_small = slope(deltas[ok & (deltas <= 0.025)], tp[ok & (deltas <= 0.025)])
        print(f"    {name:24s} predicted nu = {pred}: local [0.01,0.025] {loc:.2f};"
              f" fit delta<=0.025 {nu_small:.2f}; entries at smallest delta {npas[-1]}")
        print(f"        tau_pass: " + " ".join(f"{v:.3g}" for v in tp))
    # flux formula vs direct scan where both apply (the flux formula is a small-delta asymptotic)
    for name, key, cp in (("strong", "strong site-1 (p=0)", STRONG), ("weak", "weak   site-1 (p=0)", WEAK)):
        tf, _ = flux_tau(3, cp, "site1", np.array([0.01, 0.005]), rng)
        td = direct_res[key][[7, 9]]
        print(f"    {name}: direct/flux at delta = 0.01, 0.005: " + " ".join(f"{a / b:.3f}" for a, b in zip(td, tf)))


def part_more(rng):
    print("\n[4] N = 4 site-1 start, strong coupling, flux method (prediction nu = N - 3/2 = 2.5)")
    dl = np.array([1e-2, 3e-3, 1e-3])
    taus, stars = flux_tau(4, STRONG, "site1", dl, rng, nstart=150, n_perp=41, n_line=121)
    print(f"    {len(stars)} preimages; tau = " + " ".join(f"{v:.3g}" for v in taus)
          + "; local nu: " + " ".join(f"{slope(dl[i:i+2], taus[i:i+2]):.3f}" for i in range(len(dl) - 1)))
    print("\n[5] generic p = 0 start (all shares > 0): logarithmic correction?  (prediction posted first:")
    print("    1/(tau delta) = c1 + c2 ln(1/delta), c1 ~ 0.16, c2 ~ 1.1; local nu ~ 0.86 at 1e-3, 0.88 at 3e-4)")
    deltas = np.array([0.025, 0.018, 0.013, 0.01, 0.007, 0.005, 0.0035, 0.0025, 0.0018, 0.0013, 0.001,
                       0.0007, 0.0005, 0.0003])
    tp, npas = direct(3, STRONG, (np.array([1.0, 0.6, -0.3]), np.zeros(3)), deltas, 4e6)
    y = 1 / (tp * deltas)
    X = np.log(1 / deltas)
    c2, c1 = np.polyfit(X[:6], y[:6], 1)
    print(f"    fit on delta in [0.005, 0.025]: c1 = {c1:.3f}, c2 = {c2:.3f}")
    for j in range(len(deltas)):
        pred = c1 + c2 * X[j]
        print(f"    delta {deltas[j]:.4f}: tau {tp[j]:8.3g}  entries {npas[j]:7d}  1/(tau delta) = {y[j]:6.3f}"
              f"  (log law {pred:6.3f})")
    for (a_, b_) in ((0.0013, 0.0007), (0.0005, 0.0003)):
        i, j = np.where(np.isclose(deltas, a_))[0][0], np.where(np.isclose(deltas, b_))[0][0]
        print(f"    local nu over [{b_}, {a_}]: {np.log(tp[j] / tp[i]) / np.log(deltas[i] / deltas[j]):.3f}")


def main():
    t0 = time.time()
    rng = np.random.default_rng(42)
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("flux", "all"):
        part_local()
        part_flux(rng)
    if which in ("direct", "all"):
        part_direct(rng)
    if which in ("more", "all"):
        part_more(rng)
    print(f"\nruntime {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
