"""K6.sa4: registry of all B2 campaigns + one-chunk runner (checkpointed, <= ~4.5 min per process).

Usage (from the project root; prefix OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NUMBA_NUM_THREADS=1):
    .venv/bin/python experiments/k6/sa4_runs.py run <name> [budget_s]   # one chunk; exit 0 done, 3 more
    .venv/bin/python experiments/k6/sa4_runs.py status [pattern]        # progress of all campaigns
    .venv/bin/python experiments/k6/sa4_runs.py list
    experiments/k6/sa4_chain.sh <name> [<name> ...]                    # chains chunks until done
                                                                       # (SA4_GATE=2.5: wait for load < 2.5)

Naming: <model>_<family>_<scheme>_<dt>[_eps]
    model a = alpha-FPUT (alpha=1, beta=0); b = beta-FPUT (alpha=0, beta=1); N = 32, energy = eps*N.
    family anchor (mode 1, p=0, no noise; K1's anchor), m1n (mode 1 + 1e-8 random-phase noise,
    fput.py convention, seeds 0-7), lowk (modes 1-4 equal energy, random phases, seeds 0-7),
    ulp (mode 1 + 1e-28 noise), long (m1n pushed to 1e9 / 5e8).
    Scans: a_scan_<eps>, b_scan_<eps> (m1n) and bl_scan_<eps> (lowk), y6a dt=0.2, 8 seeds, early stop.
Full campaign as run for the report (about 6 core-hours; two chains at a time):
    sa4_chain.sh a_anchor_y4_0.2 a_anchor_y4_0.1 a_anchor_y4_0.05 a_anchor_y4_0.025 a_anchor_y6a_0.2 \\
        a_anchor_y6a_0.1 a_anchor_y6a_0.05 a_anchor_y4_0.2_nt a_m1n_y4_0.2 a_m1n_y4_0.05 a_m1n_y6a_0.1 \\
        b_m1n_y4_0.1 b_lowk_y4_0.1 b_m1n_y6a_0.2 a_lowk_y4_0.2 a_ulp_y4_0.2 a_long_y4_0.2 a_long_y6a_0.2 \\
        b_long_y4_0.2 $(sa4_runs.py list | grep scan)
Wall-time per campaign (single core, this machine) is roughly
    t_max * (1/dt) * M * {y4: 0.066, y6a: 0.144} us, times ~1.6 with the tangent map (lyap).
"""
import fnmatch
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sa4_core as C  # noqa: E402

SEEDS8 = list(range(8))


def _spec(name, model, family, scheme, dt, eps, t_max, seeds, lyap=True, noise=1e-8, kmax=4, rpd=40,
          early_stop=False):
    a, b = (1.0, 0.0) if model == "a" else (0.0, 1.0)
    return dict(name=name, N=32, alpha=a, beta=b, eps=eps, family=family, seeds=list(seeds),
                noise=noise, kmax=kmax, scheme=scheme, dt=dt, t_max=float(t_max), tau_b=1.0,
                lyap=lyap, rec_per_decade=rpd, early_stop=early_stop)


def specs():
    S = {}

    def add(*args, **kw):
        s = _spec(*args, **kw)
        S[s["name"]] = s

    # (1) integrator convergence on K1's anchor IC: alpha, eps = 1e-3, t = 1e8
    for sch, dts in (("y4", (0.2, 0.1, 0.05, 0.025)), ("y6a", (0.2, 0.1, 0.05))):
        for dt in dts:
            add(f"a_anchor_{sch}_{dt}", "a", "anchor", sch, dt, 1e-3, 1e8, [0])
    # round-off sensitivity: same IC, same scheme and dt, but the code path without the tangent map
    add("a_anchor_y4_0.2_nt", "a", "anchor", "y4", 0.2, 1e-3, 1e8, [0], lyap=False)
    # round-off-scale perturbations of the anchor: energy fraction 1e-28 (~1e-14 relative in q)
    add("a_ulp_y4_0.2", "a", "m1noise", "y4", 0.2, 1e-3, 1e8, [0, 1, 2, 3], lyap=False, noise=1e-28)
    # (2) near-anchor ensembles (mode 1 + 1e-8 noise), alpha eps = 1e-3, t = 1e8
    add("a_m1n_y4_0.2", "a", "m1noise", "y4", 0.2, 1e-3, 1e8, list(range(16)), lyap=False)
    add("a_m1n_y4_0.05", "a", "m1noise", "y4", 0.05, 1e-3, 1e8, SEEDS8)
    add("a_m1n_y6a_0.1", "a", "m1noise", "y6a", 0.1, 1e-3, 1e8, SEEDS8)
    # (3) random-phase low-mode ensembles
    # (y4 dt=0.2 is statistically indistinguishable from y4 0.05 / y6a 0.1 at alpha eps=1e-3 to 1e8,
    #  see sa4_summary.txt section (2); used for the cheaper extra ensembles below)
    add("a_lowk_y4_0.2", "a", "lowk", "y4", 0.2, 1e-3, 1e8, SEEDS8)
    add("a_long_y4_0.2", "a", "m1noise", "y4", 0.2, 1e-3, 1e9, SEEDS8, lyap=False)
    # beta mode-1 start pushed to 1e9 (after b_scan_0.012 showed late break-outs of frozen-looking seeds)
    add("b_long_y4_0.2", "b", "m1noise", "y4", 0.2, 1e-2, 1e9, SEEDS8, lyap=False)
    # accuracy control for the late (equalising) phase of a_long_y4_0.2: 100x smaller energy error
    add("a_long_y6a_0.2", "a", "m1noise", "y6a", 0.2, 1e-3, 5e8, SEEDS8[:4], lyap=False)
    add("b_m1n_y4_0.1", "b", "m1noise", "y4", 0.1, 1e-2, 1e8, SEEDS8)
    add("b_lowk_y4_0.1", "b", "lowk", "y4", 0.1, 1e-2, 1e8, SEEDS8)
    add("b_m1n_y6a_0.2", "b", "m1noise", "y6a", 0.2, 1e-2, 1e8, SEEDS8[:4])
    # (4) equipartition-time scans (mode 1 + 1e-8 noise, 8 seeds, y6a dt=0.2, with tangent map)
    for eps, tmax in A_SCAN.items():
        add(f"a_scan_{eps}", "a", "m1noise", "y6a", 0.2, eps, tmax, SEEDS8, early_stop=True)
    for eps, tmax in B_SCAN.items():
        add(f"b_scan_{eps}", "b", "m1noise", "y6a", 0.2, eps, tmax, SEEDS8, early_stop=True)
    # beta, random phases over modes 1-4 (Lvov-Onorato-like start), added after the beta eps=0.01 result
    for eps, tmax in BL_SCAN.items():
        add(f"bl_scan_{eps}", "b", "lowk", "y6a", 0.2, eps, tmax, SEEDS8, early_stop=True)
    return S


A_SCAN = {0.01: 1e6, 0.007: 3e6, 0.005: 1e7, 0.0035: 3e7, 0.0025: 1e8, 0.002: 1e8}
B_SCAN = {0.3: 1e5, 0.1: 3e5, 0.05: 1e6, 0.03: 3e6, 0.02: 1e7, 0.015: 3e7, 0.012: 1e8}
BL_SCAN = {0.05: 3e5, 0.03: 1e6, 0.02: 3e6, 0.015: 1e7, 0.01: 6e7, 0.007: 1e8}


def main(argv):
    S = specs()
    cmd = argv[1] if len(argv) > 1 else "status"
    if cmd == "run":
        budget = float(argv[3]) if len(argv) > 3 else 240.0
        return C.run_until_done(S[argv[2]], budget)
    if cmd == "list":
        for n in S:
            print(n)
        return 0
    if cmd == "status":
        pat = argv[2] if len(argv) > 2 else "*"
        for n, sp in S.items():
            if not fnmatch.fnmatch(n, pat):
                continue
            path = C.CKPT / f"{n}.npz"
            if not path.exists():
                print(f"{n:28s} not started")
                continue
            c = C.Campaign(sp)
            r = c.results()
            last = (f"xi_cum mean {r['xi_cum'][-1].mean():.3f}  lam mean {r['lam'][-1].mean():.2e}  "
                    f"relerr max {r['relerr'][-1].max():.1e}") if r["t"].size else ""
            print(f"{n:28s} t = {c.block * c.nsub * sp['dt']:.3g}/{sp['t_max']:.0e}  "
                  f"wall {c.wall_used:.0f}s  {last}")
        return 0
    raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    sys.exit(main(sys.argv))
