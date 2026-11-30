"""K8.sa4 D4: why a generic p = 0 start of K1's N = 3 chain returns with a local exponent nu ~ 0.75 at
moderate delta (K6 B4, experiments/k6/sa2_b4_return.py, sa2_report.md), and nu -> 1 only for delta < 1e-3.

Model and return statistic exactly as K6.sa2 (imported unchanged): strong-coupling fixed-end chain
(om0 = 0, kappa = 1), share vector a_i = sqrt(E_i/H), d = |a(t) - a(0)|, tau(delta) = T / (# entries into
{d < delta} that follow an excursion beyond 2 delta). The motion is the straight-line flow phi0 + omega t
on the mode-phase torus T^3.

Mechanism (predictions posted in research/SCRATCHPAD.md before the comparisons):
  * p = 0 at the start means ALL momenta vanish: phi0 is a point where every mode phase is 0 or pi, so a
    phase change moves only the momenta at first order, and E_i = p_i^2/2 + U_i(x) changes only at second
    order. The share map a: T^3 -> S^2 has ZERO derivative at phi0 (a critical point; the same at
    phi0 + (pi, pi, pi), which has the same shares). Near phi0, a - a0 = Q(y) + O(|y|^3), Q quadratic.
  * First guess (REFUTED by `geometry`): Q definite -> isolated fibre point. In fact Q has real zero lines:
    the fibre a^{-1}(a0) is a curve that passes through both critical points as a node (crossing branches).
  * Proposed instead: near a node, at distance r the tube {d < delta} has width ~ delta/r (the gradient grows
    ~ r), cut off at the core r ~ sqrt(delta); the node part of the entry flux ~ delta ln(r0/sqrt(delta)),
    the regular part ~ delta. The moderate-delta nu ~ 0.75 is the crossover while the core is not small
    compared with the node region. Tested by splitting the entries of the direct scan by their torus
    distance r to the nearest critical point (`split`), and by a p != 0 control without critical points.
Parts:
  geometry  : critical points, Hessian / quadratic map Q, (in)definiteness, global fibre search
  split     : direct scan (K6.sa2's rules) with entries classified by r  -> sa4_d4_split.csv   (`split k6|new|pnz`)
  report    : table + figure from sa4_d4_split.csv
  flux/blind/direct: isolated-point flux machinery written for the refuted first guess (kept; not used for
              the conclusions)
    .venv/bin/python experiments/k8/sa4_d4_return.py geometry | split <case> | report    (each < 5 min)
    (`split geometry` = `geometry` with its output also written to experiments/k8/sa4_d4_geometry.txt)
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "k6"))
import sa2_b4_return as B  # noqa: E402  (K6 code: setup, shares, dist, direct scan, preimages)

OUT = ROOT / "experiments" / "k8"
STRONG = B.STRONG
X_K6 = (np.array([1.0, 0.6, -0.3]), np.zeros(3))          # K6's generic p = 0 start
X_NEW = (np.array([0.4, -1.0, 0.7]), np.zeros(3))         # new generic p = 0 start (blind test)
X_P = (np.array([1.0, 0.6, -0.3]), np.array([0.3, -0.2, 0.5]))   # p != 0 control
DELTAS = np.array([0.025, 0.018, 0.013, 0.01, 0.007, 0.005, 0.0035, 0.0025, 0.0018, 0.0013, 0.001,
                   0.0007, 0.0005, 0.0003])
K6_TAU = {0.025: 9.61, 0.018: 12.0, 0.013: 15.2, 0.01: 18.7, 0.007: 25.1, 0.005: 33.4, 0.0035: 45.2,
          0.0025: 60.5, 0.0018: 81.2, 0.0013: 110.0, 0.001: 144.0, 0.0007: 202.0, 0.0005: 280.0,
          0.0003: 455.0}   # experiments/k6/sa2_b4_return_more.log, direct scan T = 4e6


def tangent_basis(a0):
    """Orthonormal basis (3 x 2) of the tangent plane of the unit sphere at a0."""
    Q, _ = np.linalg.qr(np.column_stack([a0, np.eye(3)]))
    return Q[:, 1:3]


def amap(ch, R, H, phis):
    return B.shares(ch, R, H, np.atleast_2d(phis))


def derivatives(ch, R, H, phistar, a0, h=1e-3):
    """Gradient (3x3) and the quadratic map Q (as 3 Hessians, projected on the tangent plane) at phistar."""
    T = tangent_basis(a0)
    f = lambda y: (amap(ch, R, H, phistar + y)[0] - a0) @ T  # noqa: E731
    G = np.array([(f(h * e) - f(-h * e)) / (2 * h) for e in np.eye(3)]).T     # (2, 3)
    Hs = np.zeros((2, 3, 3))
    for i in range(3):
        for j in range(3):
            ei, ej = np.eye(3)[i] * h, np.eye(3)[j] * h
            Hs[:, i, j] = (f(ei + ej) - f(ei - ej) - f(-ei + ej) + f(-ei - ej)) / (4 * h * h)
    return G, Hs, T


def qmap(Hs, y):
    """Q(y) = 1/2 y^T H_c y for c = 1, 2; y of shape (..., 3)."""
    return 0.5 * np.einsum("...i,cij,...j->...c", y, Hs, y)


def min_on_sphere(Hs, n=200000, seed=0):
    rng = np.random.default_rng(seed)
    y = rng.standard_normal((n, 3))
    y /= np.linalg.norm(y, axis=1, keepdims=True)
    v = np.linalg.norm(qmap(Hs, y), axis=1)
    k = np.argmin(v)
    r = minimize(lambda z: np.linalg.norm(qmap(Hs, z / np.linalg.norm(z))), y[k], method="Nelder-Mead",
                 options=dict(xatol=1e-12, fatol=1e-14, maxiter=4000))
    return r.fun, v.max()


def count_entries(dline, delta):
    """Entries into {d < delta} along a line (rows of dline), each after an excursion beyond 2 delta;
    the line is taken to start outside 2 delta (armed)."""
    out = np.zeros(dline.shape[0], dtype=np.int64)
    armed = np.ones(dline.shape[0], dtype=bool)
    for k in range(dline.shape[1]):
        d = dline[:, k]
        armed |= d > 2 * delta
        new = armed & (d < delta)
        out += new
        armed &= ~new
    return out


def transverse_basis(omega):
    oh = omega / np.linalg.norm(omega)
    Q, _ = np.linalg.qr(np.column_stack([oh, np.eye(3)]))
    return oh, Q[:, 1:3]


def flux_area_true(ch, R, H, a0, phistar, omega, delta, n=121, nl=241, half=4.0):
    """Hysteresis-counted projected area of {d < delta} near phistar on the TRUE map (line sampling on a
    square grid of transverse offsets of half-width `half` sqrt(delta), lines of half-length 2*half*sqrt(delta);
    grown until no counted line touches the boundary and all lines end beyond 2 delta)."""
    oh, Bt = transverse_basis(omega)
    s = np.sqrt(delta)
    hw, hl = half * s, 2 * half * s
    for _ in range(8):
        u = np.linspace(-hw, hw, n)
        U, V = np.meshgrid(u, u, indexing="ij")
        Y = np.column_stack([U.ravel(), V.ravel()]) @ Bt.T
        ss = np.linspace(-hl, hl, nl)
        cnt = np.zeros(len(Y), dtype=np.int64)
        endbad = False
        for ch_ in np.array_split(np.arange(len(Y)), max(1, len(Y) * nl // 1_000_000)):
            P = phistar + Y[ch_][:, None, :] + ss[None, :, None] * oh
            dd = np.linalg.norm(amap(ch, R, H, P.reshape(-1, 3)) - a0, axis=1).reshape(len(ch_), nl)
            c = count_entries(dd, delta)
            cnt[ch_] = c
            if np.any((c > 0) & ((dd[:, 0] < 2 * delta) | (dd[:, -1] < 2 * delta))):
                endbad = True
        ii = np.arange(len(Y))
        edge = (ii // n == 0) | (ii // n == n - 1) | (ii % n == 0) | (ii % n == n - 1)
        grow = False
        if np.any(cnt[edge] > 0):
            hw *= 1.5
            grow = True
        if endbad:
            hl *= 1.5
            grow = True
        if not grow:
            break
    cell = (2 * hw / (n - 1)) ** 2
    return cnt.sum() * cell, cnt.max()


def flux_area_quadratic(Hs, T, omega, n=241, nl=481, hw=3.0, hl=6.0):
    """Same count for the pure quadratic model |Q(y)| (delta = 1, scale-free): A1."""
    oh, Bt = transverse_basis(omega)
    for _ in range(8):
        u = np.linspace(-hw, hw, n)
        U, V = np.meshgrid(u, u, indexing="ij")
        Y = np.column_stack([U.ravel(), V.ravel()]) @ Bt.T
        ss = np.linspace(-hl, hl, nl)
        cnt = np.zeros(len(Y), dtype=np.int64)
        endbad = False
        for ch_ in np.array_split(np.arange(len(Y)), max(1, len(Y) * nl // 1_000_000)):
            P = Y[ch_][:, None, :] + ss[None, :, None] * oh
            dd = np.linalg.norm(qmap(Hs, P), axis=2)
            c = count_entries(dd, 1.0)
            cnt[ch_] = c
            if np.any((c > 0) & ((dd[:, 0] < 2) | (dd[:, -1] < 2))):
                endbad = True
        ii = np.arange(len(Y))
        edge = (ii // n == 0) | (ii // n == n - 1) | (ii % n == 0) | (ii % n == n - 1)
        grow = False
        if np.any(cnt[edge] > 0):
            hw *= 1.5
            grow = True
        if endbad:
            hl *= 1.5
            grow = True
        if not grow:
            break
    return cnt.sum() * (2 * hw / (n - 1)) ** 2, cnt.max()


def critical_points(ch, R, H, a0, phi0):
    pts = [np.mod(phi0, 2 * np.pi), np.mod(phi0 + np.pi, 2 * np.pi)]
    for p_ in pts:
        assert np.linalg.norm(amap(ch, R, H, p_)[0] - a0) < 1e-12
    return pts


def fibre_search(ch, R, H, a0, ngrid=96):
    """Global search of the fibre a^{-1}(a0): grid minimum of d per cell, then local minimisation of the
    deepest cells. Returns the distinct points with d < 1e-6 and the fraction of grid cells with d < 0.02."""
    g = np.linspace(0, 2 * np.pi, ngrid, endpoint=False)
    G1, G2, G3 = np.meshgrid(g, g, g, indexing="ij")
    P = np.column_stack([G1.ravel(), G2.ravel(), G3.ravel()])
    d = np.concatenate([np.linalg.norm(amap(ch, R, H, P[k:k + 200000]) - a0, axis=1)
                        for k in range(0, len(P), 200000)])
    order = np.argsort(d)[:60]
    sols = []
    f = lambda ph: np.linalg.norm(amap(ch, R, H, ph)[0] - a0)  # noqa: E731
    for k in order:
        r = minimize(f, P[k], method="Nelder-Mead", options=dict(xatol=1e-11, fatol=1e-13, maxiter=20000))
        if r.fun < 1e-6:
            ph = np.mod(r.x, 2 * np.pi)
            if not any(np.linalg.norm(np.angle(np.exp(1j * (ph - s_)))) < 2e-2 for s_ in sols):
                sols.append(ph)
    return sols, float(np.mean(d < 0.02)), float(np.sort(d)[0])


def geometry(init=X_K6, label="K6 generic p=0", quiet=False):
    ch, R, phi0, H = B.setup(3, STRONG, init)
    a0 = amap(ch, R, H, phi0)[0]
    omega = ch["w"]
    crit = critical_points(ch, R, H, a0, phi0) if np.allclose(init[1], 0) else []
    res = dict(label=label, a0=a0, omega=omega, ncrit=len(crit))
    A1 = 0.0
    for cp in crit:
        G, Hs, T = derivatives(ch, R, H, cp, a0)
        mn, mx = min_on_sphere(Hs)
        a1, cmax = flux_area_quadratic(Hs, T, omega)
        A1 += a1
        res.setdefault("gradnorm", []).append(float(np.abs(G).max()))
        res.setdefault("Qmin_over_max", []).append(mn / mx)
        res.setdefault("A1", []).append(a1)
        res.setdefault("maxcount", []).append(int(cmax))
    res["c0"] = np.linalg.norm(omega) * A1 / (2 * np.pi) ** 3 if crit else np.nan
    sols, frac, dmin = fibre_search(ch, R, H, a0)
    res["fibre_points"] = sols
    res["frac_d_lt_0.02"] = frac
    if not quiet:
        print(f"[{label}] a0 = {np.round(a0, 5)}, omega = {np.round(omega, 5)}")
        for i, cp in enumerate(crit):
            print(f"   critical point {np.round(cp, 4)}: max|grad a| = {res['gradnorm'][i]:.1e} (zero = critical), "
                  f"min|Q| / max|Q| on the unit sphere = {res['Qmin_over_max'][i]:.3f} "
                  f"({'definite: isolated point' if res['Qmin_over_max'][i] > 1e-3 else 'real zero lines'}), "
                  f"A1 = {res['A1'][i]:.4f} (max count per line {res['maxcount'][i]})")
        print(f"   c0 = |omega| sum A1 / (2 pi)^3 = {res['c0']:.4f}  ->  tau ~ 1/(c0 delta) as delta -> 0")
        print(f"   global fibre search (96^3 grid + Nelder-Mead): {len(sols)} distinct points with d < 1e-6: "
              f"{[np.round(s_, 3) for s_ in sols]}; fraction of grid with d < 0.02: {frac:.2e}")
    return res, ch, R, H, a0, crit


def flux_curve(init, deltas, label):
    res, ch, R, H, a0, crit = geometry(init, label, quiet=True)
    pts = crit if crit else res["fibre_points"]
    omega = ch["w"]
    taus = []
    for dl in deltas:
        area = sum(flux_area_true(ch, R, H, a0, p_, omega, dl)[0] for p_ in pts)
        taus.append((2 * np.pi) ** 3 / (np.linalg.norm(omega) * area))
    return np.array(taus), res


def part_geometry():
    t0 = time.time()
    geometry(X_K6, "K6 generic p=0 start x=(1, 0.6, -0.3)")
    geometry(X_NEW, "new generic p=0 start x=(0.4, -1, 0.7)")
    geometry(X_P, "p != 0 control")
    print(f"runtime {time.time() - t0:.0f} s")


def part_flux():
    t0 = time.time()
    taus, res = flux_curve(X_K6, DELTAS, "K6")
    lines = ["delta,tau_flux,tau_K6_direct,ratio,inv_tau_delta_flux,inv_tau_delta_direct"]
    print(f"K6 generic p=0 start: c0 (quadratic) = {res['c0']:.4f}")
    for dl, tf in zip(DELTAS, taus):
        td = K6_TAU[float(dl)]
        lines.append(f"{dl},{tf:.5g},{td},{td / tf:.4f},{1 / (tf * dl):.4f},{1 / (td * dl):.4f}")
        print(f"   delta {dl:.4f}: tau flux {tf:8.4g}  K6 direct {td:8.4g}  direct/flux {td / tf:.3f}   "
              f"1/(tau delta): flux {1 / (tf * dl):.3f}, direct {1 / (td * dl):.3f}")
    y = 1 / (taus * DELTAS)
    c1, c0 = np.polyfit(np.sqrt(DELTAS), y, 1)
    print(f"   fit of the flux values: 1/(tau delta) = {c0:.3f} + ({c1:.2f}) sqrt(delta)   (c0 from Q: {res['c0']:.3f})")
    (OUT / "sa4_d4_flux.csv").write_text("\n".join(lines) + "\n")
    print(f"runtime {time.time() - t0:.0f} s")


def part_blind():
    """Predictions (flux method + quadratic c0) for a new p = 0 start and a p != 0 control; written first."""
    t0 = time.time()
    rows = ["case,delta,tau_flux_pred,inv_tau_delta_pred,c0_quadratic"]
    for init, label in ((X_NEW, "new_p0"),):
        taus, res = flux_curve(init, DELTAS, label)
        for dl, tf in zip(DELTAS, taus):
            rows.append(f"{label},{dl},{tf:.5g},{1 / (tf * dl):.4f},{res['c0']:.4f}")
        loc = np.log(taus[3] / taus[0]) / np.log(DELTAS[0] / DELTAS[3])
        print(f"[{label}] c0 = {res['c0']:.4f}; predicted tau(0.025) = {taus[0]:.4g}, tau(0.0003) = {taus[-1]:.4g}; "
              f"local nu over [0.01, 0.025] = {loc:.3f}; 1/(tau delta): {np.round(1 / (taus * DELTAS), 3)}")
    (OUT / "sa4_d4_predictions.csv").write_text("\n".join(rows) + "\n")
    print(f"runtime {time.time() - t0:.0f} s")


def part_direct():
    t0 = time.time()
    rows = ["case,delta,tau_direct,entries"]
    for init, label, T in ((X_NEW, "new_p0", 2e6), (X_P, "pnonzero", 2e6)):
        tp, npas = B.direct(3, STRONG, init, DELTAS, T)
        for dl, t_, n_ in zip(DELTAS, tp, npas):
            rows.append(f"{label},{dl},{t_:.5g},{n_}")
        print(f"[{label}] direct scan T = {T:.0e}: tau = {np.round(tp, 3)}; entries at smallest delta {npas[-1]}")
    (OUT / "sa4_d4_direct.csv").write_text("\n".join(rows) + "\n")
    print(f"runtime {time.time() - t0:.0f} s")


# ----------------------------------------------------------------------------- decomposition scan
from numba import njit  # noqa: E402


@njit(cache=True)
def scan_split(w, Phi, R, phi0, om0, kappa, H, a0, deltas, Tmax, crit, rcs, hyst=2.0):
    """K6.sa2's event-safe scan (same distance, same 2-delta hysteresis, same step rule), plus: every entry
    is classified by the torus distance of the phase point phi0 + w t to the nearest critical point
    (rows of crit); counts[j, m] = entries for delta j with distance < rcs[m]; last column = all entries."""
    N = w.shape[0]
    nd = deltas.shape[0]
    nr = rcs.shape[0]
    L = 0.0
    for k in range(N):
        L = max(L, w[k])
    armed = np.zeros(nd, dtype=np.bool_)
    counts = np.zeros((nd, nr + 1), dtype=np.int64)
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
            if d > hyst * deltas[j]:
                armed[j] = True
            elif d < deltas[j] and armed[j]:
                armed[j] = False
                counts[j, nr] += 1
                dc = 1e300
                for c_ in range(crit.shape[0]):
                    dd = 0.0
                    for k in range(N):
                        u = (w[k] * t + phi0[k] - crit[c_, k]) % (2 * np.pi)
                        if u > np.pi:
                            u -= 2 * np.pi
                        dd += u * u
                    dc = min(dc, np.sqrt(dd))
                for m in range(nr):
                    if dc < rcs[m]:
                        counts[j, m] += 1
            g = min(abs(d - deltas[j]), abs(d - hyst * deltas[j]))
            if g < gap:
                gap = g
                dnear = deltas[j]
        h = max(gap / L, 0.01 * dnear / L)
        t += h
    return counts


RCS = np.array([0.1, 0.2, 0.4, 0.8])


def part_split(which):
    """Entry rates split by distance to the critical (all-momenta-zero) points of the fibre."""
    t0 = time.time()
    hyst = 2.0
    if which.endswith("h"):            # "k6h": same scan with re-arming at 1.2 delta instead of 2 delta
        which, hyst = which[:-1], 1.2
    init, label, T = {"k6": (X_K6, "K6 generic p=0", 2e6), "new": (X_NEW, "new generic p=0", 2e6),
                      "pnz": (X_P, "p != 0 control", 2e6)}[which]
    label += f" (re-arm at {hyst} delta)"
    ch, R, phi0, H = B.setup(3, STRONG, init)
    a0 = amap(ch, R, H, phi0)[0]
    crit = np.array([np.mod(phi0, 2 * np.pi), np.mod(phi0 + np.pi, 2 * np.pi)])
    cnt = scan_split(ch["w"], ch["Phi"], R, phi0, ch["om0"], ch["kappa"], H, a0, DELTAS, T, crit, RCS, hyst)
    rows = []
    print(f"[{label}] T = {T:.0e}; 1/(tau delta) = entries/(T delta): all | far (dist > r_c) | near (< r_c), r_c = 0.4")
    for j, dl in enumerate(DELTAS):
        allc = cnt[j, -1]
        near = cnt[j, 2]
        rows.append(f"{which}{'' if hyst == 2.0 else '_h' + str(hyst)},{dl},{allc}," + ",".join(str(cnt[j, m]) for m in range(len(RCS))))
        print(f"   delta {dl:.4f}: all {allc / (T * dl):7.3f} | far {(allc - near) / (T * dl):7.3f} | near {near / (T * dl):7.3f}"
              f"   (near fractions r_c = {RCS}: {np.round(cnt[j, :-1] / max(allc, 1), 3)})")
    hdr = "case,delta,entries_all," + ",".join(f"entries_r_lt_{r}" for r in RCS)
    path = OUT / "sa4_d4_split.csv"
    new = not path.exists()
    with open(path, "a") as f:
        if new:
            f.write(hdr + "\n")
        f.write("\n".join(rows) + "\n")
    print(f"runtime {time.time() - t0:.0f} s")


def part_report():
    """Table + figure from experiments/k8/sa4_d4_split.csv (no dynamics)."""
    sys.path.insert(0, str(ROOT / "experiments"))
    from common import style, save, SERIES, INK2  # noqa: F401
    import matplotlib.pyplot as plt
    d = np.genfromtxt(OUT / "sa4_d4_split.csv", delimiter=",", names=True, dtype=None, encoding=None)
    T = 2e6
    lines = []
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    k = 0
    for case, lab in (("k6", "K6 generic p = 0 start"), ("new", "new generic p = 0 start"), ("pnz", "p != 0 control"),
                      ("k6_h1.2", "K6 start, re-arm at 1.2 delta")):
        m = d["case"] == case
        if not m.any():
            continue
        dl = d["delta"][m]
        o = np.argsort(dl)[::-1]
        dl = dl[o]
        allc = d["entries_all"][m][o]
        near = d[d.dtype.names[5]][m][o]   # column "entries_r_lt_0.4"
        y_all, y_far, y_near = allc / (T * dl), (allc - near) / (T * dl), near / (T * dl)
        nu = lambda y, i, j: 1 - np.log(y[j] / y[i]) / np.log(dl[i] / dl[j])  # noqa: E731  (tau = 1/(y delta))
        lines.append(f"{lab}: 1/(tau delta) all / far (r > 0.4) / near (r < 0.4) from delta = {dl[0]} to {dl[-1]}:")
        for i in range(dl.size):
            lines.append(f"   delta {dl[i]:.4f}: {y_all[i]:7.3f} / {y_far[i]:7.3f} / {y_near[i]:7.3f}")
        i1, i2 = 0, int(np.argmin(np.abs(dl - 0.01)))
        lines.append(f"   local nu over [0.01, 0.025]: all {nu(y_all, i1, i2):.3f}, far {nu(y_far, i1, i2):.3f}"
                     + (f", near {nu(y_near, i1, i2):.3f}" if y_near[i1] > 0 and y_near[i2] > 0 else ""))
        j1, j2 = int(np.argmin(np.abs(dl - 0.0013))), int(np.argmin(np.abs(dl - 0.0007)))
        lines.append(f"   local nu over [0.0007, 0.0013]: all {nu(y_all, j1, j2):.3f}, far {nu(y_far, j1, j2):.3f}")
        if case == "k6_h1.2":
            ax.semilogx(dl, y_far, "x--", color=SERIES[0], label=f"{lab}: far (r > 0.4)")
            continue
        ax.semilogx(dl, y_all, "o-", color=SERIES[k], label=f"{lab}: all entries")
        if case != "pnz":
            ax.semilogx(dl, y_far, "s--", color=SERIES[k], mfc="white", label=f"{lab}: far from the all-momenta-zero points (r > 0.4)")
            ax.semilogx(dl, y_near, "^:", color=SERIES[k], label=f"{lab}: near them (r < 0.4)")
        k += 1
    ax.set_xlabel("return radius delta")
    ax.set_ylabel("entries per unit time / delta  = 1/(tau delta)")
    ax.set_title("N = 3 chain: where the delta-dependence of the return rate comes from")
    ax.legend(fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
    save(fig, "k8/sa4_d4_split.png")
    (OUT / "sa4_d4_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "geometry"
    if cmd == "split" and sys.argv[2] == "geometry":      # queue item "d4:geometry": geometry, also to a file
        import contextlib
        import io
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            part_geometry()
        (OUT / "sa4_d4_geometry.txt").write_text(buf.getvalue())
        print(buf.getvalue())
    elif cmd == "split":
        part_split(sys.argv[2])
    elif cmd == "report":
        part_report()
    else:
        {"geometry": part_geometry, "flux": part_flux, "blind": part_blind, "direct": part_direct}[cmd]()
