"""G4: equal-cost quadrature checks for leading-order circular inspirals.

For x=GM/(rc^2), the Newtonian circular binding energy and leading quadrupole
flux are E=-eta M c^2 x/2 and F=32 c^5 eta^2 x^5/(5G). The frequency
parameter, flux-balance sign, Newtonian energy and leading flux conventions
are checked against Blanchet et al., arXiv:2304.11185, Eqs. (1)-(4):
https://arxiv.org/abs/2304.11185 . This module keeps only the leading terms;
the cited paper's higher-PN corrections are intentionally not included.

Call run(out) with an existing pathlib.Path directory. It writes convergence
and per-bin CSV files. Uses Python stdlib and numpy only.
"""
from __future__ import annotations

import csv
import math
import time
from pathlib import Path

import numpy as np

G = 6.67430e-11
C = 299792458.0
GM_SUN = 1.3271244e20


def _system(m1_solar: float, m2_solar: float, x0: float, x_cap: float):
    total_solar = m1_solar + m2_solar
    eta = m1_solar * m2_solar / total_solar**2
    scale = GM_SUN * total_solar
    mass = scale / G
    a = (64.0 / 5.0) * eta * C**3 / scale  # dx/dt = a*x^5
    phase_scale = 1.0 / (32.0 * eta)

    def time_x(x):
        return (x0**-4 - np.asarray(x)**-4) / (4.0 * a)

    def phase_x(x):
        return phase_scale * (x0**-2.5 - np.asarray(x)**-2.5)

    def x_phase(phi):
        return (x0**-2.5 - np.asarray(phi) / phase_scale)**-0.4

    def x_time(t):
        return (x0**-4 - 4.0 * a * np.asarray(t))**-0.25

    n_orbits = int(math.floor(float(phase_x(x_cap)) / (2.0 * math.pi)))
    if n_orbits < 1:
        raise AssertionError("x range must contain a complete orbit")
    phase_total = 2.0 * math.pi * n_orbits
    x1 = float(x_phase(phase_total))
    duration = float(time_x(x1))

    def power(x):
        return (32.0 / 5.0) * C**5 / G * eta**2 * np.asarray(x)**5

    def omega(x):
        return C**3 / scale * np.asarray(x)**1.5

    def energy(x):
        return -0.5 * eta * mass * C**2 * np.asarray(x)

    return {"m1": m1_solar, "m2": m2_solar, "eta": eta, "scale": scale,
            "mass": mass, "a": a, "x0": x0, "x1": x1, "n": n_orbits,
            "phase_total": phase_total, "duration": duration, "time_x": time_x,
            "phase_x": phase_x, "x_phase": x_phase, "x_time": x_time,
            "power": power, "omega": omega, "energy": energy}


def _intervals(sys, mode: str):
    """Return integration edges, corresponding time edges, and variable."""
    n, duration = sys["n"], sys["duration"]
    if mode == "equal_time_n":
        t_edges = duration * np.arange(n + 1, dtype=float) / n
        return t_edges, t_edges, "time"
    if mode == "equal_time_2n":
        t_edges = duration * np.arange(2 * n + 1, dtype=float) / (2 * n)
        return t_edges, t_edges, "time"
    if mode == "log_x":
        u_edges = np.linspace(math.log(sys["x0"]), math.log(sys["x1"]), 2*n+1)
        t_edges = sys["time_x"](np.exp(u_edges))
        t_edges[0], t_edges[-1] = 0., duration
        return u_edges, t_edges, "log_x"
    if mode in ("phase_pi", "time_pi"):
        phase_edges = np.arange(2 * n + 1, dtype=float) * math.pi
    elif mode in ("phase_2pi", "time_2pi"):
        phase_edges = np.arange(n + 1, dtype=float) * (2.0 * math.pi)
    else:
        raise ValueError(f"unknown integration mode: {mode}")
    t_edges = sys["time_x"](sys["x_phase"](phase_edges))
    t_edges[0], t_edges[-1] = 0.0, duration
    if mode.startswith("phase_"):
        return phase_edges, t_edges, "phase"
    return t_edges, t_edges, "time"


def _integrate_intervals(sys, edges, parameter: str, rule: str, budget: int):
    """Vectorized composite midpoint or GL2 quadrature, exact requested cost."""
    bins = len(edges) - 1
    nodes_per_panel = 2 if rule == "gauss2" else 1
    divisor = bins * nodes_per_panel
    if budget % divisor:
        raise AssertionError("evaluation budget is not divisible over bins")
    panels = budget // divisor
    if panels < 1:
        raise AssertionError("evaluation budget gives no panel per bin")
    if rule == "gauss2":
        qnodes = np.array([-1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0)])
        qweights = np.array([1.0, 1.0])
    else:
        qnodes, qweights = np.array([0.0]), np.array([2.0])

    left, right = np.asarray(edges[:-1]), np.asarray(edges[1:])
    width = (right - left) / panels
    lo = left[:, None] + width[:, None] * np.arange(panels)[None, :]
    z = lo[:, :, None] + width[:, None, None] * (1+qnodes[None, None, :])/2
    if parameter == "phase":
        x = sys["x_phase"](z)
        integrand = sys["power"](x) / sys["omega"](x)
    elif parameter == "time":
        x = sys["x_time"](z)
        integrand = sys["power"](x)
    elif parameter == "log_x":
        x = np.exp(z)
        # dt/d(log x) = x/(dx/dt) = 1/(a*x^4).
        integrand = sys["power"](x) / (sys["a"] * x**4)
    else:
        raise ValueError(f"unknown integration variable: {parameter}")
    result = np.sum(width[:, None, None] / 2.0
                    * integrand * qweights[None, None, :], axis=(1, 2))
    used = panels * bins * nodes_per_panel
    if used != budget:
        raise AssertionError("actual quadrature cost differs from budget")
    return result, used


def _relative_close(a, b, factor=128.0):
    a, b = np.asarray(a), np.asarray(b)
    scale = np.maximum(np.maximum(np.abs(a), np.abs(b)), np.finfo(float).tiny)
    return bool(np.all(np.abs(a - b) <= factor * np.finfo(float).eps * scale))


def evolution_check(sys, steps):
    """Independent numerical path. Evolve separation in GM/c^2 by RK4.

    Compare internal-node Gauss time integration of the dimensional
    luminosity with the numerical endpoint energy and analytic reference.
    No luminosity sample or energy difference advances the radius.
    """
    h = sys["duration"]*C**3/sys["scale"]/steps
    k = (64/5)*sys["eta"]
    def step(r, dt):
        a = -k/r**3
        b = -k/(r+dt*a/2)**3
        c = -k/(r+dt*b/2)**3
        d = -k/(r+dt*c)**3
        return r+dt*(a+2*b+2*c+d)/6
    radii = [1/sys["x0"]]
    for _ in range(steps):
        radii.append(step(radii[-1], h))
    r = np.array(radii[:-1])[:,None]
    nodes = h*(1+np.array([-1.,1.])/np.sqrt(3))/2
    R = step(r,nodes)*sys["scale"]/C**2
    om = np.sqrt(sys["scale"]/R**3)
    mu = sys["eta"]*sys["mass"]
    powers = (32/5)*G*mu**2*R**4*om**6/C**5
    radiated = np.sum(powers)*sys["duration"]/(2*steps)
    drop = mu*C**2*(1/radii[-1]-sys["x0"])/2
    ref = sys["energy"](sys["x0"])-sys["energy"](sys["x1"])
    return dict(m1=sys["m1"],m2=sys["m2"],steps=steps,energy_J=drop,flux_J=radiated,
                binding_error=abs(drop/ref-1),flux_error=abs(radiated/ref-1),
                balance_error=abs(radiated/drop-1),biased_flux_error=abs(1.01*radiated/drop-1))


def subdivisions(sys):
    """Keep N orbits, endpoints, rule and flux calls fixed. Vary phase
    boundaries independently of the quadrature coordinate. Timings include
    boundary construction and reduction, excluding all file I/O and checks.
    """
    n = sys["n"]
    target = sys["energy"](sys["x0"])-sys["energy"](sys["x1"])
    def evaluate(k, per_orbit, rule, variable):
        if variable == "uniform_time":
            edges = np.linspace(0.,sys["duration"],2*n+1)
            parameter = "time"
        elif variable == "log_x":
            edges = np.linspace(math.log(sys["x0"]),math.log(sys["x1"]),2*n+1)
            parameter = variable
        else:
            edges = np.linspace(0.,sys["phase_total"],n*k+1)
            parameter = variable
            if variable == "time":
                edges = sys["time_x"](sys["x_phase"](edges))
                edges[0],edges[-1] = 0.,sys["duration"]
        vals, used = _integrate_intervals(sys,edges,parameter,rule,n*per_orbit)
        return float(np.sum(vals)), used

    rows = []
    for per_orbit in (16,24,32):
        for rule in ("midpoint","gauss2"):
            # At 24 calls, eighths permit three midpoints but no integer
            # number of two-node Gauss panels. Filter each rule separately.
            nodes = 2 if rule=="gauss2" else 1
            ks = [k for k in (1,2,3,4,6,8) if per_orbit%(nodes*k)==0]
            tests = [(k,"time") for k in ks]+[(2,"phase"),(2,"uniform_time"),(2,"log_x")]
            ref = {}
            for k,mode in tests:
                total, used = evaluate(k,per_orbit,rule,mode)
                assert used == per_orbit*n and math.isfinite(total)
                ref[k,mode] = abs(total-target)/target
            timings = {case:[] for case in tests}
            for iteration in range(9):
                # Alternate traversal after one untimed warmup above.
                for k,mode in (tests if iteration%2==0 else tests[::-1]):
                    start = time.perf_counter_ns()
                    evaluate(k,per_orbit,rule,mode)
                    timings[k,mode].append((time.perf_counter_ns()-start)/1000)
            for k,mode in tests:
                error = ref[k,mode]
                times = timings[k,mode]
                rows.append(dict(m1=sys["m1"],m2=sys["m2"],rule=rule,
                    variable=mode,phase_bins_per_orbit=k if mode in ("time","phase") else "",
                    calls_per_orbit=per_orbit,calls=n*per_orbit,relative_error=error,
                    improvement_vs_full_pct=100*(1-error/ref[1,"time"]),
                    median_us=float(np.median(times)),min_us=min(times),max_us=max(times)))
            print("G4 subdivisions",sys["m1"],sys["m2"],rule,per_orbit,
                  "time errors", [ref[k,"time"] for k in ks], "phase",ref[2,"phase"])
    return rows


def run(out: Path) -> dict[str, float]:
    """Compute deterministic inspiral bin comparisons and write two CSVs."""
    out = Path(out)
    if not out.is_dir():
        raise ValueError("out must be an existing directory")
    systems = [(12.0, 12.0), (30.0, 10.0), (30.0, 3.0),
               (1.4, 1.4), (10.0, 1.4), (10.0, 1.0)]
    x0, x_cap = 0.03, 0.06
    modes = ("equal_time_n", "equal_time_2n", "phase_pi", "phase_2pi",
             "time_pi", "time_2pi", "log_x")
    rules = ("midpoint", "gauss2")
    convergence_rows, bin_rows = [], []
    max_balance_identity_error = 0.0
    max_boundary_roundtrip_error = 0.0
    max_pair_error = 0.
    ode = []
    fraction_rows = []

    for m1, m2 in systems:
        sys = _system(m1, m2, x0, x_cap)
        fraction_rows.extend(subdivisions(sys))
        n = sys["n"]
        assert x0 < sys["x1"] <= x_cap
        for steps in (64,128,256,512,1024):
            ode.append(evolution_check(sys,steps))
        assert ode[-1]["flux_error"] < ode[-5]["flux_error"]/1000
        assert abs(ode[-1]["biased_flux_error"]-.01)<1e-6
        exact_total = float(sys["energy"](x0) - sys["energy"](sys["x1"]))
        budgets = tuple(2 * n * k for k in (2, 4, 8, 16))
        prepared = {}
        for mode in modes:
            edges, t_edges, parameter = _intervals(sys, mode)
            if parameter == "phase":
                x_edges = sys["x_phase"](edges)
                roundtrip = sys["phase_x"](x_edges)
                max_boundary_roundtrip_error = max(
                    max_boundary_roundtrip_error,
                    float(np.max(np.abs(roundtrip - edges))) / sys["phase_total"])
            elif parameter == "time":
                x_edges = sys["x_time"](edges)
            else:
                x_edges = np.exp(edges)
            x_edges[0], x_edges[-1] = sys["x0"], sys["x1"]
            assert len(x_edges)==len(edges)==len(t_edges)
            assert t_edges[0]==0. and t_edges[-1]==sys["duration"]
            assert np.all(np.diff(t_edges)>0)
            np.testing.assert_allclose(sys["x_time"](t_edges),x_edges,rtol=1e-13,atol=0.)
            actual = -np.diff(sys["energy"](x_edges))
            if np.any(actual <= 0.0):
                raise AssertionError("inspiral bin energy must be positive")
            prepared[mode] = (edges, t_edges, parameter, x_edges, actual)

        # π and 2π intervals tile the same orbit. Their exact actual energies
        # and matched-cost phase quadratures must agree orbit by orbit.
        pi_actual = prepared["phase_pi"][4].reshape(n, 2).sum(axis=1)
        two_actual = prepared["phase_2pi"][4]
        if not _relative_close(pi_actual, two_actual):
            raise AssertionError("actual π-bin energy pairs differ from 2π bins")

        for budget in budgets:
            phase_estimates = {}
            for mode in modes:
                edges, t_edges, parameter, x_edges, actual = prepared[mode]
                estimates = {}
                for rule in rules:
                    estimate, used = _integrate_intervals(sys, edges, parameter, rule, budget)
                    assert estimate.shape == actual.shape == (len(t_edges)-1,)
                    if used != budget:
                        raise AssertionError("mode did not use the exact common evaluation budget")
                    estimates[rule] = estimate
                    total_rel = abs(float(np.sum(estimate)) - exact_total) / exact_total
                    max_bin_rel = float(np.max(np.abs(estimate - actual) / actual))
                    convergence_rows.append({
                        "m1_msun": m1, "m2_msun": m2, "eta": sys["eta"],
                        "x0": x0, "x1": sys["x1"], "n_orbits": n,
                        "mode": mode, "rule": rule,
                        "requested_evaluations": budget, "used_evaluations": used,
                        "bin_count": len(actual), "start_phase_rad": 0.0,
                        "end_phase_rad": sys["phase_total"],
                        "total_exact_J": exact_total,
                        "total_integrated_J": float(np.sum(estimate)),
                        "total_relative_error": total_rel,
                        "max_bin_relative_error": max_bin_rel,
                        "initial_half_bin_energy_J": float(prepared["phase_pi"][4][0]),
                        "final_half_bin_energy_J": float(prepared["phase_pi"][4][-1])})
                if mode in ("phase_pi", "phase_2pi"):
                    phase_estimates[mode] = estimates

                if budget == budgets[-1]:
                    # Save actual bin energies and both rules at final budget.
                    phase_edges = (edges if parameter == "phase" else
                                   sys["phase_x"](x_edges))
                    phase_edges[0],phase_edges[-1] = 0.,sys["phase_total"]
                    for j, actual_j in enumerate(actual):
                        bin_rows.append({
                            "m1_msun": m1, "m2_msun": m2, "eta": sys["eta"],
                            "n_orbits": n, "mode": mode, "bin_index": j,
                            "start_time_s": float(t_edges[j]),
                            "end_time_s": float(t_edges[j + 1]),
                            "start_phase_rad": float(phase_edges[j]),
                            "end_phase_rad": float(phase_edges[j + 1]),
                            "actual_binding_decrease_J": float(actual_j),
                            "midpoint_integral_J": float(estimates["midpoint"][j]),
                            "midpoint_relative_error": float((estimates["midpoint"][j] - actual_j) / actual_j),
                            "gauss2_integral_J": float(estimates["gauss2"][j]),
                            "gauss2_relative_error": float((estimates["gauss2"][j] - actual_j) / actual_j)})

            # Identical phase quadrature nodes result when each pair of π
            # bins is compared with one 2π bin at the same global cost.
            for rule in rules:
                pi_sum = phase_estimates["phase_pi"][rule].reshape(n, 2).sum(axis=1)
                two_est = phase_estimates["phase_2pi"][rule]
                max_pair_error = max(max_pair_error, float(np.max(np.abs(pi_sum/two_est-1))))
                if not _relative_close(pi_sum, two_est, factor=2048):
                    raise AssertionError("π and 2π phase estimates differ beyond roundoff")

        print("G4",m1,m2,"orbits",n,"duration_s",sys["duration"],"x_end",sys["x1"],
              "binding_drop_J",exact_total,"first_last_half_J",prepared["phase_pi"][4][[0,-1]].tolist(),
              "ODE",ode[-1])
        # Each mode tiles the full interval; verify all tilings independently.
        for _, _, _, _, actual in prepared.values():
            balance_error = abs(float(np.sum(actual)) - exact_total) / exact_total
            max_balance_identity_error = max(max_balance_identity_error, balance_error)
    assert max_balance_identity_error < 1e-12 and max_boundary_roundtrip_error < 1e-12
    with (out / "g4_evolution.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(ode[0]))
        writer.writeheader()
        writer.writerows(ode)

    with (out / "g4_convergence.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(convergence_rows[0]))
        writer.writeheader()
        writer.writerows(convergence_rows)
    with (out / "g4_bins.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(bin_rows[0]))
        writer.writeheader()
        writer.writerows(bin_rows)

    # Re-open both exports. Every stored bin belongs to exactly one complete
    # partition and its integral must add up to the corresponding final total.
    from collections import defaultdict
    groups = defaultdict(list)
    key = lambda r: (r["m1_msun"],r["m2_msun"],r["mode"])
    with (out / "g4_bins.csv").open(encoding="utf-8",newline="") as stream:
        for r in csv.DictReader(stream):
            groups[key(r)].append(r)
    assert len(groups) == len(systems)*len(modes)
    export_error = 0.
    with (out / "g4_convergence.csv").open(encoding="utf-8",newline="") as stream:
        for r in csv.DictReader(stream):
            if int(r["used_evaluations"])!=32*int(r["n_orbits"]):
                continue
            block = groups[key(r)]
            assert len(block)==int(r["bin_count"])==(int(r["n_orbits"])*
                (1 if r["mode"] in ("phase_2pi","time_2pi","equal_time_n") else 2))
            for col in ("time_s","phase_rad"):
                assert float(block[0]["start_"+col])==0.
                assert all(a["end_"+col]==b["start_"+col] for a,b in zip(block,block[1:]))
            assert block[-1]["end_phase_rad"]==r["end_phase_rad"]
            for col,target in (("actual_binding_decrease_J","total_exact_J"),
                               (r["rule"]+"_integral_J","total_integrated_J")):
                ratio = math.fsum(float(b[col]) for b in block)/float(r[target])
                export_error = max(export_error,abs(ratio-1))
                assert abs(ratio-1)<2e-13
    with (out / "g4_subdivisions.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(fraction_rows[0]))
        writer.writeheader()
        writer.writerows(fraction_rows)
    def by_k(k):
        return np.array([r["relative_error"] for r in fraction_rows
                         if r["variable"]=="time" and r["rule"]=="midpoint"
                         and r["phase_bins_per_orbit"]==k])
    full, half, quarter, eighth = [by_k(k) for k in (1,2,4,8)]
    assert len(full)==len(half)==len(quarter)==len(eighth)==3*len(systems)
    print("G4 midpoint strict full > half > quarter > eighth",
          int(np.sum((full>half)&(half>quarter)&(quarter>eighth))),"of",len(full),
          "half to eighth relative reduction (%)",100*(1-eighth/half))
    lowest = 2  # budgets are 2*n*(2, 4, 8, 16)
    summary = {
        "export_discrepancy": export_error,
        "pair_error": max_pair_error,
        "ode_flux_error": max(r["flux_error"] for r in ode if r["steps"]==1024),
        "ode_balance_error": max(r["balance_error"] for r in ode if r["steps"]==1024),
        "systems": float(len(systems)), "bin_rows": float(len(bin_rows)),
        "convergence_rows": float(len(convergence_rows)),
        "max_balance_identity_relative_error": float(max_balance_identity_error),
        "max_boundary_roundtrip_relative_error": float(max_boundary_roundtrip_error),
    }
    for mode in modes:
        for rule in rules:
            values = [r["total_relative_error"] for r in convergence_rows
                      if r["mode"] == mode and r["rule"] == rule
                      and r["requested_evaluations"] == 2 * int(r["n_orbits"]) * lowest]
            summary[f"median_lowest__{mode}__{rule}"] = float(np.median(values))
    return summary
