"""K7.sa2 -- A3.1: what does gravity do to an empty region? Spherical voids in an
Einstein-de Sitter (EdS) background, exact before shell crossing, N-shell code after.

Units: t0 = 1 at a = 1, a = t^(2/3); G rho_bar(t) = 1/(6 pi t^2). Lagrangian mass
coordinate q (comoving, = radius the shell would have in an unperturbed universe at a = 1),
so G M(<q) = (2/9) q^3. A perturbation is given by Delta_L(q) = the linearly extrapolated
mean density contrast inside q at a = 1 (growing mode, delta_lin = Delta_L * a).

Exact shell solution (no crossing): specific energy E = -(10/27) q^2 Delta_L;
  E > 0: r = A (cosh eta - 1), t = B (sinh eta - eta), A = GM/(2E), B = GM/(2E)^(3/2)
  E < 0: r = A (1 - cos th),   t = B (th - sin th)
N-shell code: each shell feels -G M(<r)/r^2 with M(<r) = mass of shells inside + half its own
(exact for spherical symmetry, including after shells cross); KDK leapfrog, dt = eps * t
(and <= eps_r r/|v|), shells re-sorted every force evaluation.

Run: cd /home/rene/GIT/idea-pi && OMP_NUM_THREADS=1 .venv/bin/python experiments/k7/sa2_voids.py
Outputs: experiments/k7/sa2_voids_results.json, experiments/k7/sa2_voids_log.txt,
         figures/k7/sa2_voids_evolution.png, figures/k7/sa2_voids_selfsimilar.png
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy import optimize, special

sys.path.insert(0, "experiments")
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

OUT = Path("experiments/k7")
LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


# ============================================================================ exact model
def sh_minus(eta):
    """sinh(eta) - eta, stable for small eta"""
    eta = np.asarray(eta, dtype=float)
    small = eta < 0.05
    e2 = eta * eta
    ser = eta * e2 / 6 * (1 + e2 / 20 * (1 + e2 / 42 * (1 + e2 / 72)))
    return np.where(small, ser, np.sinh(eta) - eta)


def th_minus(th):
    """th - sin(th), stable for small th"""
    th = np.asarray(th, dtype=float)
    small = th < 0.05
    t2 = th * th
    ser = th * t2 / 6 * (1 - t2 / 20 * (1 - t2 / 42 * (1 - t2 / 72)))
    return np.where(small, ser, th - np.sin(th))


def solve_eta(X):
    """eta >= 0 with sinh(eta)-eta = X (vectorised bisection, 200 iters)"""
    X = np.asarray(X, dtype=float)
    lo = np.zeros_like(X)
    hi = np.minimum(np.cbrt(6 * X), np.arcsinh(X + np.cbrt(6 * X))) * 1.0000001 + 1e-300
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        f = sh_minus(mid) - X
        hi = np.where(f > 0, mid, hi)
        lo = np.where(f > 0, lo, mid)
    return 0.5 * (lo + hi)


def solve_theta(X):
    """theta in [0, 2 pi] with theta - sin(theta) = X (X <= 2 pi)"""
    X = np.asarray(X, dtype=float)
    lo = np.zeros_like(X)
    hi = np.full_like(X, 2 * np.pi)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        f = th_minus(mid) - X
        hi = np.where(f > 0, mid, hi)
        lo = np.where(f > 0, lo, mid)
    return 0.5 * (lo + hi)


def exact_shell(q, DL, t):
    """exact r, v of shells (Lagrangian q, linear enclosed contrast DL at a=1) at time t.
    Valid until shell crossing (and, for E<0, until collapse)."""
    q = np.asarray(q, float)
    DL = np.asarray(DL, float) * np.ones_like(q)
    GM = 2 / 9 * q**3
    r = q * t ** (2 / 3)
    v = 2 / 3 * q * t ** (-1 / 3)
    E = -10 / 27 * q**2 * DL
    neg = DL < -1e-14
    pos = DL > 1e-14
    if np.any(neg):
        A = GM[neg] / (2 * E[neg])
        B = GM[neg] / (2 * E[neg]) ** 1.5
        eta = solve_eta(t / B)
        ch = 2 * np.sinh(eta / 2) ** 2
        r[neg] = A * ch
        v[neg] = A / B * np.sinh(eta) / ch
    if np.any(pos):
        A = GM[pos] / (-2 * E[pos])
        B = GM[pos] / (-2 * E[pos]) ** 1.5
        X = t / B
        if np.any(X > 2 * np.pi):
            raise ValueError("a shell has collapsed (t > 2 pi B)")
        th = solve_theta(X)
        oc = 2 * np.sin(th / 2) ** 2
        r[pos] = A * oc
        v[pos] = A / B * np.sin(th) / oc
    return r, v


def delta_nl_of_lin(dl):
    """nonlinear mean contrast inside a shell vs its linear one (EdS, growing mode)"""
    dl = np.asarray(dl, float)
    out = np.zeros_like(dl)
    neg = dl < 0
    pos = dl > 0
    if np.any(neg):
        X = (20 / 3 * (-dl[neg])) ** 1.5 / 6
        eta = solve_eta(X)
        out[neg] = 4.5 * sh_minus(eta) ** 2 / (2 * np.sinh(eta / 2) ** 2) ** 3 - 1
    if np.any(pos):
        X = (20 / 3 * dl[pos]) ** 1.5 / 6
        th = solve_theta(X)
        out[pos] = 4.5 * th_minus(th) ** 2 / (2 * np.sin(th / 2) ** 2) ** 3 - 1
    return out


def g_of_lin(dl):
    """g = -d ln(1+delta)/d ln|delta_lin| on the underdense branch, analytic:
    ln(1+delta) = ln(9/2) + 2 ln S - 3 ln C, ln|delta_lin| = const + (2/3) ln S, S = sinh(eta)-eta,
    C = cosh(eta)-1  =>  g = (9/2) S sinh(eta) / C^2 - 3   (0 for small eta, -> 3/2 from below)"""
    dl = np.asarray(dl, float)
    X = (20 / 3 * (-dl)) ** 1.5 / 6
    eta = solve_eta(X)
    C = 2 * np.sinh(eta / 2) ** 2
    return 4.5 * sh_minus(eta) * np.sinh(eta) / C**2 - 3


# ============================================================================ profiles
def prof_tophat(q, d0=-1.0):
    q = np.asarray(q, float)
    return np.where(q < 1, d0, d0 / np.maximum(q, 1e-300) ** 3)


def prof_gauss(q, d0=-3.0):
    """local delta = d0 exp(-q^2) (uncompensated)"""
    q = np.asarray(q, float)
    qs = np.maximum(q, 1e-4)
    enc = 3 / qs**3 * (np.sqrt(np.pi) / 4 * special.erf(qs) - qs / 2 * np.exp(-qs * qs))
    enc = np.where(q < 1e-2, 1 - 3 * q**2 / 5, enc)
    return d0 * enc


def prof_comp(q, d0=-3.0):
    """compensated: local delta = d0 (1 - 2q^2/3) exp(-q^2), enclosed = d0 exp(-q^2)"""
    return d0 * np.exp(-np.asarray(q, float) ** 2)


def prof_vic(q, dv=-4.0, dc=1.2, qc=4.0):
    """void-in-cloud: compensated void + a wide compensated overdensity"""
    q = np.asarray(q, float)
    return dv * np.exp(-q * q) + dc * np.exp(-(q / qc) ** 2)


def local_lin(prof, q, h=1e-5):
    """local linear contrast from the enclosed one: d = Delta + (q/3) dDelta/dq"""
    return prof(q) + q / 3 * (prof(q + h) - prof(q - h)) / (2 * h)


# ============================================================================ exact analysis
def exact_crossing_tophat():
    # crossing just outside the top-hat edge: s = 3 => g = 1
    f = lambda x: g_of_lin(np.array([-x]))[0] - 1.0
    x = optimize.brentq(f, 1.0, 5.0, xtol=1e-13)
    dl = -x
    dnl = delta_nl_of_lin(np.array([dl]))[0]
    X = (20 / 3 * x) ** 1.5 / 6
    eta = solve_eta(np.array([X]))[0]
    Hratio = 1 + g_of_lin(np.array([dl]))[0] / 3
    # Sheth & van de Weygaert 2004 eq. A29: sinh(sinh - eta)/(cosh-1)^2 = 8/9
    svdw = np.sinh(eta) * sh_minus(eta) / (2 * np.sinh(eta / 2) ** 2) ** 2
    return {"delta_lin": dl, "one_plus_delta": 1 + dnl, "delta_nl": dnl, "eta": eta,
            "comoving_growth": (1 + dnl) ** (-1 / 3), "H_in_over_H": Hratio, "svdw_A29_lhs": svdw}


def exact_crossing_profile(prof, qgrid, a_lo=0.05, a_hi=1e4):
    """first a at which r(q) stops being monotonic, using the exact map (scan + bisection)"""
    def monotone(a):
        t = a**1.5
        DL = prof(qgrid)
        if np.any(DL * a > 1.0):  # overdense part close to turnaround: not used here
            pass
        dnl = delta_nl_of_lin(DL * a)
        x = qgrid * (1 + dnl) ** (-1 / 3)
        return np.all(np.diff(x) > 0), x
    lo, hi = a_lo, a_hi
    if not monotone(lo)[0]:
        return None
    if monotone(hi)[0]:
        return None
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        if monotone(mid)[0]:
            lo = mid
        else:
            hi = mid
    ok, x = monotone(lo)
    k = np.argmin(np.diff(x) / np.diff(qgrid))
    return {"a_sc": hi, "q_sc": float(qgrid[k]), "delta_lin_enc_at_q": float(prof(qgrid[k:k + 1])[0] * hi),
            "delta_lin_centre": float(prof(np.array([1e-3]))[0] * hi)}


# ============================================================================ N-shell code
def make_shells(prof, N, qmax):
    qe = np.linspace(0, qmax, N + 1)
    gm = 2 / 9 * (qe[1:] ** 3 - qe[:-1] ** 3)
    q = np.cbrt(0.5 * (qe[1:] ** 3 + qe[:-1] ** 3))
    return q, gm, prof(q)


def accel(r, gm, soft):
    order = np.argsort(r, kind="stable")
    cs = np.cumsum(gm[order]) - 0.5 * gm[order]
    menc = np.empty_like(r)
    menc[order] = cs
    if soft > 0:
        return -menc * r / (r * r + soft * soft) ** 1.5, menc
    return -menc / (r * r), menc


def run_shells(name, prof, N, qmax, a_i, a_snaps, eps=5e-4, eps_r=0.02, soft_c=0.0,
               r_stop_c=None, max_steps=400000):
    q, gm, DL = make_shells(prof, N, qmax)
    t = a_i**1.5
    r, v = exact_shell(q, DL, t)
    acc, _ = accel(r, gm, soft_c * a_i)
    snaps = []
    a_snaps = sorted(a_snaps)
    k = 0
    steps = 0
    crossed_at = None
    stop_reason = "a_final reached"
    t0 = time.time()
    while k < len(a_snaps):
        t_next = a_snaps[k] ** 1.5
        dt = eps * t
        if eps_r > 0:
            dt = min(dt, eps_r * np.min(r / (np.abs(v) + 1e-30)))
        if t + dt >= t_next:
            dt = t_next - t
            hit = True
        else:
            hit = False
        v += 0.5 * dt * acc
        r += dt * v
        neg = r < 0
        if np.any(neg):          # radial orbit through the centre
            r[neg] = -r[neg]
            v[neg] = -v[neg]
        t += dt
        a = t ** (2 / 3)
        acc, menc = accel(r, gm, soft_c * a)
        v += 0.5 * dt * acc
        steps += 1
        if crossed_at is None and np.any(np.diff(r) < 0):
            crossed_at = a
        if hit:
            snaps.append({"a": a, "r": r.copy(), "v": v.copy(), "menc": menc.copy(), "t": t})
            k += 1
        infall = v < 0
        if r_stop_c is not None and np.any(infall) and np.min(r[infall]) < r_stop_c * a:
            # infall has reached the very centre: stop (radial-orbit singularity)
            snaps.append({"a": a, "r": r.copy(), "v": v.copy(), "menc": menc.copy(), "t": t})
            stop_reason = f"infall reached r < {r_stop_c} a at a = {a:.4f}"
            break
        if steps >= max_steps:
            stop_reason = "max_steps"
            break
    log(f"[{name}] N = {N}, qmax = {qmax}, steps = {steps}, wall {time.time()-t0:.1f} s, first crossing in "
        f"N-shell run at a = {crossed_at}, stop: {stop_reason}")
    return {"q": q, "gm": gm, "DL": DL, "snaps": snaps, "crossed_at": crossed_at, "stop": stop_reason}


def density_profile(snap, gm, a, xedges):
    """local 1+delta in comoving radial bins x = r/a"""
    x = snap["r"] / a
    m, _ = np.histogram(x, bins=xedges, weights=gm)
    vol = 2 / 9 * (xedges[1:] ** 3 - xedges[:-1] ** 3)   # background (2/9)x^3 per unit 'GM'
    return m / vol


def mean_inside(snap, gm, a, xm):
    x = snap["r"] / a
    return gm[x < xm].sum() / (2 / 9 * xm**3)


def analyse(run, name, xm=0.5):
    q, gm, DL = run["q"], run["gm"], run["DL"]
    out = []
    for s in run["snaps"]:
        a = s["a"]
        t = s["t"]
        r = s["r"]
        x = r / a
        one_inside = mean_inside(s, gm, a, xm)
        # innermost shell: its own mean interior contrast (valid while uncrossed)
        d_in = (a * q[0] / r[0]) ** 3 - 1
        # rim: densest bin outside x = 0.3
        xe = np.linspace(0, x.max() * 1.0001, 801)
        rho = density_profile(s, gm, a, xe)
        xc = 0.5 * (xe[1:] + xe[:-1])
        msk = xc > 0.3
        j = np.argmax(np.where(msk, rho, -1))
        x_rim = xc[j]
        # accelerations: total and peculiar (relative to the background Hubble flow)
        # outer caustic ("shock"): outermost position reached by a shell that has overtaken others
        cm = np.maximum.accumulate(r)
        over = np.zeros_like(r, dtype=bool)
        over[1:] = r[1:] < cm[:-1]
        x_sh = float(cm[np.nonzero(over)[0].max() - 1] / a) if over.any() else None
        g_tot = -s["menc"] / r**2
        g_bar = -(2 / 9) * r / t**2      # = -(4 pi/3) G rho_bar r
        g_pec = g_tot - g_bar
        inside = x < 0.95 * x_rim
        out.append({"a": a, "one_plus_delta_inside_xm": one_inside, "delta_innermost": d_in,
                    "delta_lin_innermost": DL[0] * a, "x_rim": x_rim, "x_shock": x_sh, "rho_rim_binned": rho[j],
                    "rim_bin_width": xe[1] - xe[0],
                    "gpec_min_inside_rim": float(g_pec[inside].min()) if inside.any() else None,
                    "gpec_frac_outward_inside_rim": float((g_pec[inside] > 0).mean()) if inside.any() else None,
                    "gtot_max": float(g_tot.max()),
                    "H_in_over_H": float((s["v"][0] / r[0]) / (2 / (3 * t)))})
    return out


# ============================================================================ main
def main():
    res = {}
    # ---------------------------------------------------------------- exact numbers
    cr = exact_crossing_tophat()
    log(f"top-hat shell crossing (exact, mine: g = -dln(1+d)/dln|d_lin| = 1): delta_lin = {cr['delta_lin']:.5f}, "
        f"1+delta = {cr['one_plus_delta']:.5f}, comoving growth = {cr['comoving_growth']:.5f}, "
        f"H_in/H = {cr['H_in_over_H']:.5f}, eta = {cr['eta']:.5f}; SvdW A29 lhs = {cr['svdw_A29_lhs']:.6f} (8/9 = {8/9:.6f})")
    res["tophat_crossing_exact"] = cr
    # empty limit of g and H_in/H
    gl = g_of_lin(np.array([-1e3, -1e5]))
    log(f"g at delta_lin = -1e3, -1e5: {gl}; H_in/H -> {1 + gl[-1]/3:.4f} (empty limit 3/2)")
    res["g_empty_limit"] = list(gl)
    # g is monotonic and < 3/2 => crossing needs a profile slope s = -dln|Delta|/dln q > 2
    dls = -np.logspace(-3, 5, 400)
    gs = g_of_lin(dls)
    res["g_monotonic"] = bool(np.all(np.diff(gs) > 0))
    res["g_max_sampled"] = float(gs.max())
    log(f"g(delta_lin) monotonic increasing on [-1e-3,-1e5]: {res['g_monotonic']}, max {gs.max():.5f} (< 3/2): "
        f"=> crossing requires s = -dln|Delta_L|/dln q > 2 somewhere")
    # rim (just outside the top-hat edge) local density before crossing: (1+delta)/(1-g)
    rim = {}
    for dl in [-0.5, -1.0, -2.0, -2.5, -2.7, -2.8]:
        g = g_of_lin(np.array([dl]))[0]
        d = delta_nl_of_lin(np.array([dl]))[0]
        rim[str(dl)] = {"delta_in": d, "g": g, "rim_one_plus_delta": (1 + d) / (1 - g)}
        log(f"  top-hat at delta_lin = {dl:5.2f}: interior 1+delta = {1+d:.4f}, H_in/H = {1+g/3:.4f}, "
            f"rim (just outside edge) 1+delta = {(1+d)/(1-g):.3f}")
    res["tophat_rim_exact"] = rim

    qgrid = np.linspace(1e-3, 8, 16001)
    profs = {"tophat": prof_tophat, "gauss": prof_gauss, "compensated": prof_comp}
    exact_sc = {}
    for nm, pf in profs.items():
        if nm == "tophat":
            continue
        sc = exact_crossing_profile(pf, qgrid)
        exact_sc[nm] = sc
        log(f"exact crossing, {nm}: {sc}")
    res["profile_crossing_exact"] = exact_sc

    # ---------------------------------------------------------------- N-shell runs
    a_i = 1e-3
    snaps_main = [0.1, 0.3, 0.6, 1.0, 1.5, 2.0, 2.5, 2.7, 2.8, 2.85, 3.0, 3.5, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0,
                  30.0, 50.0, 70.0, 100.0, 150.0, 200.0, 300.0]
    runs = {}
    runs["tophat"] = run_shells("tophat d0=-1", prof_tophat, 10000, 10.0, a_i, snaps_main)
    runs["gauss"] = run_shells("gauss d0=-3", prof_gauss, 12000, 12.0, a_i, snaps_main)
    runs["compensated"] = run_shells("compensated d0=-3", prof_comp, 6000, 6.0, a_i, snaps_main)
    snaps_vic = [0.1, 0.3, 0.5, 0.7, 0.9, 1.0, 1.2, 1.4, 1.6] + [round(1.7 + 0.02 * i, 2) for i in range(31)]
    runs["void_in_cloud"] = run_shells("void-in-cloud dv=-4 dc=+1.2 qc=4", prof_vic, 8000, 12.0, a_i, snaps_vic,
                                       soft_c=0.0, r_stop_c=0.02)

    # validation vs exact before crossing (top-hat, a = 2.5 < 2.806)
    s = [x for x in runs["tophat"]["snaps"] if abs(x["a"] - 2.5) < 1e-9][0]
    re_, _ = exact_shell(runs["tophat"]["q"], runs["tophat"]["DL"], s["t"])
    err = np.max(np.abs(s["r"] / re_ - 1))
    log(f"validation: top-hat N-shell vs exact at a = 2.5: max |r/r_exact - 1| = {err:.2e}")
    res["validation_max_rel_err_a2.5"] = float(err)
    s = [x for x in runs["compensated"]["snaps"] if abs(x["a"] - 0.3) < 1e-9][0]
    re_, _ = exact_shell(runs["compensated"]["q"], runs["compensated"]["DL"], s["t"])
    res["validation_comp_a0.3"] = float(np.max(np.abs(s["r"] / re_ - 1)))
    log(f"validation: compensated N-shell vs exact at a = 0.3: max |r/r_exact - 1| = {res['validation_comp_a0.3']:.2e}")

    ana = {}
    for nm, rn in runs.items():
        ana[nm] = analyse(rn, nm)
        log(f"--- {nm}: a, 1+delta(<x=0.5), delta(innermost), delta_lin(innermost), x_rim, rho_rim(binned), "
            f"min g_pec inside rim, frac outward, max g_tot, H_in/H")
        for o in ana[nm]:
            log(f"   a={o['a']:7.2f}  1+d(<0.5)={o['one_plus_delta_inside_xm']:.4f}  d_in={o['delta_innermost']:+.4f}  "
                f"d_lin={o['delta_lin_innermost']:+9.3f}  x_rim={o['x_rim']:.3f}  x_sh={o['x_shock']}  rho_rim={o['rho_rim_binned']:7.2f}  "
                f"gpec_min={o['gpec_min_inside_rim'] if o['gpec_min_inside_rim'] is None else format(o['gpec_min_inside_rim'], '+.2e')}  "
                f"out={o['gpec_frac_outward_inside_rim']}  gtot_max={o['gtot_max']:+.2e}  H_in/H={o['H_in_over_H']:.4f}")
    res["runs"] = {nm: {"crossed_at_Nshell": rn["crossed_at"], "stop": rn["stop"], "series": ana[nm]}
                   for nm, rn in runs.items()}

    # sign test: monotonic emptying for isolated voids; refill for void-in-cloud
    for nm in ["tophat", "gauss", "compensated", "void_in_cloud"]:
        y = np.array([o["one_plus_delta_inside_xm"] for o in ana[nm]])
        dmono = bool(np.all(np.diff(y) < 0))
        imin = int(np.argmin(y))
        res["runs"][nm]["inside_monotonic_decreasing"] = dmono
        res["runs"][nm]["inside_min"] = {"a": ana[nm][imin]["a"], "one_plus_delta": float(y[imin])}
        log(f"sign test {nm}: 1+delta(<0.5) monotonically decreasing over all snapshots: {dmono}; minimum "
            f"{y[imin]:.4f} at a = {ana[nm][imin]['a']}; last {y[-1]:.4f} at a = {ana[nm][-1]['a']:.3f}")

    # self-similarity: x ~ a^(1/3) expected for an uncompensated void (r ~ t^(8/9))
    def slopes(nm, key):
        A_ = np.array([o["a"] for o in ana[nm] if o[key] is not None])
        X_ = np.array([o[key] for o in ana[nm] if o[key] is not None])
        out = {}
        for lo, hi in [(5, 30), (30, 300), (100, 300)]:
            mm = (A_ >= lo) & (A_ <= hi)
            out[f"{lo}-{hi}"] = float(np.polyfit(np.log(A_[mm]), np.log(X_[mm]), 1)[0]) if mm.sum() >= 2 else None
        return A_, X_, out
    A, X, sl_rim = slopes("tophat", "x_rim")
    A_s, X_s, sl_sh = slopes("tophat", "x_shock")
    Ag, Xg, sl_g = slopes("gauss", "x_shock")
    Ac, Xc, sl_c = slopes("compensated", "x_shock")
    res["slopes"] = {"tophat_density_peak": sl_rim, "tophat_outer_caustic": sl_sh, "gauss_outer_caustic": sl_g,
                     "compensated_outer_caustic": sl_c}
    for k, v in res["slopes"].items():
        log(f"slope dln x/dln a ({k}): {v}   (self-similar uncompensated prediction 1/3; physical r ~ t^(8/9))")
    m = A_s >= 30
    slope = sl_sh["30-300"]
    res["compensated_caustic"] = {"a": list(Ac), "x_shock": list(Xc)}

    # ---------------------------------------------------------------- figures
    style()
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.4))
    # (a) top-hat density profiles
    ax = axs[0, 0]
    sel = [0.3, 1.0, 2.0, 2.7, 4.0, 10.0, 30.0]
    xe = np.linspace(0, 6, 151)
    xc = 0.5 * (xe[1:] + xe[:-1])
    for i, av in enumerate(sel):
        s = [x for x in runs["tophat"]["snaps"] if abs(x["a"] - av) < 1e-9][0]
        rho = density_profile(s, runs["tophat"]["gm"], av, xe)
        ax.plot(xc, rho, color=SERIES[i % len(SERIES)], lw=1.3, label=f"a = {av:g} (δ_lin = {-av:g})")
    ax.axhline(1, color=INK2, lw=0.8, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 30)
    ax.set_xlabel("comoving radius r/a  [initial void radius]")
    ax.set_ylabel("local density ρ/ρ̄")
    ax.set_title("Top-hat void: interior empties, rim piles up")
    ax.legend(fontsize=7, loc="lower right")
    # (b) compensated profiles
    ax = axs[0, 1]
    sel = [0.1, 0.3, 0.6, 1.0, 2.0, 5.0, 20.0]
    xe = np.linspace(0, 4, 101)
    xc = 0.5 * (xe[1:] + xe[:-1])
    for i, av in enumerate(sel):
        s = [x for x in runs["compensated"]["snaps"] if abs(x["a"] - av) < 1e-9][0]
        rho = density_profile(s, runs["compensated"]["gm"], av, xe)
        ax.plot(xc, rho, color=SERIES[i % len(SERIES)], lw=1.3, label=f"a = {av:g}")
    ax.axhline(1, color=INK2, lw=0.8, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 30)
    ax.set_xlabel("comoving radius r/a  [profile scale]")
    ax.set_ylabel("local density ρ/ρ̄")
    ax.set_title("Compensated void (δ_lin,centre = −3a)")
    ax.legend(fontsize=7, loc="lower right")
    # (c) delta_in vs delta_lin
    ax = axs[1, 0]
    dl = -np.logspace(-2, np.log10(300), 300)
    ax.plot(-dl, delta_nl_of_lin(dl), color=INK2, lw=1.2, label="exact spherical model")
    mk = {"tophat": "o", "gauss": "s", "compensated": "^"}
    for i, nm in enumerate(["tophat", "gauss", "compensated"]):
        xs = [-o["delta_lin_innermost"] for o in ana[nm]]
        ys = [o["delta_innermost"] for o in ana[nm]]
        ax.plot(xs, ys, mk[nm], color=SERIES[i], ms=4, mfc="none", label=f"N-shell, {nm} (innermost shell)")
    ax.plot([-cr["delta_lin"]], [cr["delta_nl"]], "*", color=SERIES[7], ms=11,
            label=f"top-hat shell crossing ({cr['delta_lin']:.2f}, {cr['delta_nl']:.3f})")
    ax.set_xscale("log")
    ax.set_xlabel("|δ_lin|  (linear theory, grows ∝ a)")
    ax.set_ylabel("nonlinear mean contrast inside, δ_in")
    ax.set_ylim(-1.02, 0.02)
    ax.set_title("Inside a void: δ_in vs δ_lin (never turns back up)")
    ax.legend(fontsize=7, loc="lower left")
    # (d) sign test incl. void-in-cloud
    ax = axs[1, 1]
    for i, nm in enumerate(["tophat", "gauss", "compensated", "void_in_cloud"]):
        A_ = [o["a"] for o in ana[nm]]
        Y_ = [o["one_plus_delta_inside_xm"] for o in ana[nm]]
        ax.plot(A_, Y_, "-" + "osd^"[i], color=SERIES[i], ms=3.5, lw=1.2, mfc="none",
                label=nm.replace("_", "-") + (" (cloud collapses onto it)" if nm == "void_in_cloud" else ""))
    ax.axhline(1, color=INK2, lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("scale factor a")
    ax.set_ylabel("mean density inside comoving r = 0.5, ρ/ρ̄")
    ax.set_title("Sign test: isolated voids only empty; a void inside a cloud is refilled")
    ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    save(fig, "k7/sa2_voids_evolution.png")

    # self-similarity figure
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axs[0]
    ax.plot(A_s, X_s, "o-", color=SERIES[0], ms=3, label="top-hat: outer caustic")
    mpk = A >= -cr["delta_lin"]
    ax.plot(A[mpk], X[mpk], ".", color=SERIES[0], ms=4, alpha=0.5, label="top-hat: density peak")
    ax.plot(Ag, Xg, "s-", color=SERIES[1], ms=3, label="gauss (uncompensated): outer caustic")
    ax.plot(Ac, Xc, "^-", color=SERIES[2], ms=3, label="compensated: outer caustic")
    aa = np.array([5, 300])
    ax.plot(aa, X_s[m][-1] * (aa / A_s[m][-1]) ** (1 / 3), "--", color=INK2, lw=1, label="∝ a^(1/3)  (r ∝ t^(8/9))")
    ax.axvline(-cr["delta_lin"], color=SERIES[7], lw=0.8, ls=":", label=f"top-hat shell crossing a = {-cr['delta_lin']:.3f}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("scale factor a")
    ax.set_ylabel("comoving radius of the rim, r/a")
    ax.set_title(f"Rim after shell crossing: top-hat slope {slope:.3f} (a ≥ 30)")
    ax.legend(fontsize=7)
    ax = axs[1]
    for i, av in enumerate([30.0, 100.0, 300.0]):
        s = [x for x in runs["tophat"]["snaps"] if abs(x["a"] - av) < 1e-9][0]
        o = [x for x in ana["tophat"] if abs(x["a"] - av) < 1e-9][0]
        xe = np.linspace(0, 2.0 * o["x_rim"], 161)
        rho = density_profile(s, runs["tophat"]["gm"], av, xe)
        ax.plot(0.5 * (xe[1:] + xe[:-1]) / o["x_rim"], rho, color=SERIES[i], lw=1.3, label=f"a = {av:g}")
    ax.axhline(1, color=INK2, lw=0.8, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 50)
    ax.set_xlim(0, 1.25)
    ax.set_xlabel("r / r_rim  (r_rim = density peak)")
    ax.set_ylabel("local density ρ/ρ̄")
    ax.set_title("Top-hat void, late times: same rim shape; interior ρ/ρ̄ ∝ a^(-3/2)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    save(fig, "k7/sa2_voids_selfsimilar.png")

    with open(OUT / "sa2_voids_results.json", "w") as f:
        json.dump(res, f, indent=1, default=float)
    with open(OUT / "sa2_voids_log.txt", "w") as f:
        f.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
