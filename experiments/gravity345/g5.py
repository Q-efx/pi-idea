"""G5. Predict held-out dominant-mode chirps without access to target phases.

Mikoczi, Vasuth & Gergely, astro-ph/0504538, Eqs. (7), (9a), through
relative 1.5PN. Use equal signed aligned spins. Re-expand the reciprocal
chirp (T2) or retain it unexpanded (T4). No merger, precession or noise.
The same leading face-on complex strain, normalized to unity at v0, is
used for all methods. Positive phase means h_plus + i*h_cross.
"""
import csv
from itertools import product
from functools import lru_cache

import numpy as np

SOLAR_TIME = 1.3271244e20 / 299792458.**3
ISCO = 2*np.pi*6**1.5                   # reference in total-mass units only
V0, V1 = .19, .245
TAU = np.linspace(0, 21000., 4097)      # scoring grid common to every method
METHODS = ("seconds", "mass", "isco", "orbital", "gw", "aligned", "eta_time", "frequency")
M_GRID = [20., 40., 80.]
Q_GRID = [1., 2.5, 5.]
CHI_GRID = [-.6, 0., .6]


def eta(q):
    return q/(1+q)**2


def weights(grid, z):
    if z in grid:
        return [(z, 1.)]
    assert grid[0] < z < grid[-1]
    hi = np.searchsorted(grid, z)
    a, b = grid[hi-1], grid[hi]
    u = (z-a)/(b-a)
    return [(a, 1-u), (b, u)]


def corners(target):
    mass, q, chi = target
    # Interpolate in symmetric mass ratio, not in the component ratio q.
    e_to_q = {eta(r):r for r in Q_GRID}
    for (m, wm), (e, we), (s, ws) in product(weights(M_GRID, mass),
            weights(sorted(e_to_q), eta(q)), weights(CHI_GRID, chi)):
        key = (m, e_to_q[e], s)
        assert key != target
        yield key, wm*we*ws


@lru_cache(None)
def source(model, q, spin):
    """High-resolution independent source samples in dimensionless units."""
    e = eta(q)
    v = np.linspace(V0, V1, 32769)
    beta = (113-76*e)*spin/12
    a, b = 743/336 + 11*e/4, beta-4*np.pi
    k = 5/(32*e)
    if model == "T2":
        def primitive(n):
            return (V0**(-n) - v**(-n))/n
        t = k*(primitive(8) + a*primitive(6) + b*primitive(5))
        phi = k*(primitive(5) + a*primitive(3) + b*primitive(2))
    else:
        assert model == "T4"
        dt = k*v**-9/(1-a*v**2-b*v**3)
        def integrate(y):
            return np.r_[0., np.cumsum((y[1:]+y[:-1])*.5*(v[1]-v[0]))]
        t, phi = integrate(dt), integrate(v**3*dt)
    assert np.all(np.diff(t)>0) and np.all(np.diff(phi)>0)
    return t, phi, (v/V0)**2, v


def sample(x, knots, values):
    assert x.min() >= knots[0]-1e-10 and x.max() <= knots[-1]+1e-8
    return np.interp(x, knots, values)


def predict(model, target, method, size):
    """Use only the training corners, known parameters and fixed grid limits.

    The strong alignment registers phases by eta*phi before interpolating
    eta*tau and A. The matched time control interpolates eta*phi and A
    at common eta*tau. A separate frequency control registers by the PN velocity
    and interpolates eta*tau and eta*phi (bilinear for analytic T2).
    """
    mt, qt, _ = target
    et = eta(qt)
    library = []
    for (m, q, chi), w in corners(target):
        t, phi, amp, v = source(model, q, chi)
        e = eta(q)
        coord = {"seconds":t*m*SOLAR_TIME, "mass":t, "isco":t/ISCO,
                 "orbital":phi/(2*np.pi), "gw":phi/np.pi,
                 "aligned":e*phi, "eta_time":e*t, "frequency":v}[method]
        scale = e/et if method in ("aligned","eta_time","frequency") else 1.
        library.append((coord, t, phi, amp, w, scale))
    assert abs(sum(a[4] for a in library)-1)<1e-12
    # All corners have coverage, including the seconds baseline.
    end = {"seconds":TAU[-1]*mt*SOLAR_TIME,"mass":TAU[-1],"eta_time":TAU[-1]*et,
           "isco":TAU[-1]/ISCO}.get(method, min(a[0][-1] for a in library))
    axis = np.linspace(library[0][0][0], end, size)
    phase, amplitude, tau = np.zeros((3,size))
    for coord, t, phi, amp, w, scale in library:
        phase += w*scale*sample(axis, coord, phi)
        amplitude += w*sample(axis, coord, amp)
        tau += w*scale*sample(axis, coord, t)
    # Seconds and scaled-time predictions already have a physical time.
    if method == "seconds":
        tau = axis/(mt*SOLAR_TIME)
    elif method == "eta_time":
        tau = axis/et
    elif method in ("mass", "isco"):
        tau = axis if method == "mass" else axis*ISCO
    # Phase-indexed approaches must predict time, then invert it. No oracle.
    assert np.all(np.diff(tau)>0)
    return 2*sample(TAU, tau, phase), sample(TAU, tau, amplitude)


def score(p, a, truth, amp):
    diff = p-truth
    waveform = a*np.exp(1j*diff)
    # Fractional complex RMS is the main metric. The second removes a
    # constant phase and overall amplitude analytically on the same samples.
    err = np.linalg.norm(waveform-amp)/np.linalg.norm(amp)
    overlap = abs(amp @ waveform)/(np.linalg.norm(a)*np.linalg.norm(amp))
    return dict(relative_rms=float(err), phase_rms_rad=float(np.sqrt(np.mean(diff**2))),
                end_phase_error_rad=float(diff[-1]), phase_optimized_mismatch=float(max(0.,1-overlap)))


def systems():
    for m, q, s in product([30.,60.], Q_GRID, CHI_GRID):
        yield "mass", (m,q,s)
    for q, s in product([1.5,3.5], CHI_GRID):
        yield "ratio", (40.,q,s)
    for q, s in product(Q_GRID, [-.3,.3]):
        yield "spin", (40.,q,s)
    for m,q,s in product([30.,60.], [1.25,1.5,2.,3.,3.5,4.5], [-.45,-.15,.15,.45]):
        yield "joint", (m,q,s)


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def run(out):
    rows, ex, summary = [], [], {}
    tests = list(systems())
    assert len(set(t for _,t in tests)) == len(tests)
    assert set(t for _,t in tests).isdisjoint(product(M_GRID,Q_GRID,CHI_GRID))
    print("G5 T2 and T4 1.5PN, v=0.19..0.245, 27 training systems,",
          len(tests), "held out, tau=0..21000, 4097 scores, 2049/8193 knots")
    for model in ("T2","T4"):
        for group, target in tests:
            m,q,s = target
            t, phi, amp, _ = source(model,q,s)
            truth, ref = 2*sample(TAU,t,phi), sample(TAU,t,amp)
            for size in (2049,8193):
                results = {}
                for method in METHODS:
                    p,a = predict(model,target,method,size)
                    results[method] = p,a
                    metrics = score(p,a,truth,ref)
                    assert np.all(np.isfinite(list(metrics.values())))
                    rows.append(dict(model=model, group=group, mass_msun=m, q=q,
                                chi=s, eta=eta(q), knots=size, method=method,
                                duration_s=TAU[-1]*SOLAR_TIME*m, isco_ref_s=ISCO*SOLAR_TIME*m,
                                gw_cycles=truth[-1]/(2*np.pi), **metrics))
                    if target == (60.,3.5,.45) and size==8193:
                        for i in range(0,len(TAU),4):
                            ex.append(dict(model=model,method=method,tau=TAU[i],
                                seconds=TAU[i]*m*SOLAR_TIME, true_gw_phase=truth[i],
                                predicted_gw_phase=p[i], true_plus=ref[i]*np.cos(truth[i]),
                                predicted_plus=a[i]*np.cos(p[i])))
                for x,y in (("mass","isco"),("orbital","gw")):
                    assert max(np.max(abs(a-b)) for a,b in zip(results[x],results[y])) < 2e-10
    write_csv(out/"g5_scores.csv",rows)
    write_csv(out/"g5_example.csv",ex)
    for model,group,n in product(("T2","T4"), ("mass","ratio","spin","joint"), (2049,8193)):
        block = [r for r in rows if (r["model"],r["group"],r["knots"])==(model,group,n)]
        vals = {method:[r["relative_rms"] for r in block if r["method"]==method]
                for method in METHODS}
        med = {name:float(np.median(v)) for name,v in vals.items()}
        print("G5 median relative RMS",model,group,n,med)
        if n==8193:
            if group=="mass":
                assert max(vals["mass"])<2e-6
            if group=="joint":
                for key in METHODS:
                    summary[model+"_"+key] = med[key]
                summary[model+"_cycle_wins_vs_aligned"] = int(np.sum(np.less(vals["gw"],vals["aligned"])))
                summary[model+"_cycle_wins_vs_mass"] = int(np.sum(np.less(vals["gw"],vals["mass"])))
                summary[model+"_aligned_wins_vs_eta_time"] = int(np.sum(np.less(vals["aligned"],vals["eta_time"])))
                summary[model+"_cycle_wins_vs_eta_time"] = int(np.sum(np.less(vals["gw"],vals["eta_time"])))
            else:
                summary[model+"_"+group+"_scaled"] = med["mass"]
    return summary
