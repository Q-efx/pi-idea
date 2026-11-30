"""K8.sa4: registry of the FPUT campaigns for D1 (beta, mode-1 start, eps = 0.01, N scan) and
D2 (alpha, eps = 1e-3: 6th-order control of K6's 5e8-1e9 phase; N = 16 and 64).

Integrators, initial conditions and checkpointed campaigns are K6's, imported unchanged from
experiments/k6/sa4_core.py (orders verified there: y4 4.0, y6a 6.0); only the checkpoint folder is
redirected to experiments/k8/sa4_ckpt/ (git-ignored).

Usage (from the project root; prefix OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NUMBA_NUM_THREADS=1):
    .venv/bin/python experiments/k8/sa4_runs.py run <name> [budget_s]   # one chunk; exit 0 done, 3 more
    .venv/bin/python experiments/k8/sa4_runs.py status [pattern]
    .venv/bin/python experiments/k8/sa4_runs.py list
    experiments/k8/sa4_chain.sh <name> [<name> ...]                    # chains <= 240 s chunks

Naming: <model><N>_<family>_<scheme>_<dt>[_tag]
    model b = beta-FPUT (alpha = 0, beta = 1), eps = 0.01 (energy E = eps*N), K6's m1n start
          (mode 1 + 1e-8 random-phase noise in all other modes, seeds 0-7), early stop at 1.5x the time
          when all seeds have cumulative xi >= 0.9 (K6's scan rule);
    model a = alpha-FPUT (alpha = 1, beta = 0), eps = 1e-3, m1n start.
    a32_long_y6a_0.2_to1e9 continues K6's checkpoint a_long_y6a_0.2 (4 seeds, y6a dt 0.2, t = 5e8)
          to t = 1e9; it is created from the K6 checkpoint by experiments/k8/sa4_extend.py.
Cost (one core, this machine, per trajectory and time unit): y4 dt 0.1 ~ 0.53 / 1.3 / 1.6 us at
N = 16 / 40 / 64 (x1.5-1.8 with the tangent map); y6a dt 0.2 similar.
"""
import fnmatch
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "k6"))
import sa4_core as C  # noqa: E402

C.CKPT = ROOT / "experiments" / "k8" / "sa4_ckpt"   # redirect checkpoints (module global used by Campaign)
K6_CKPT = ROOT / "experiments" / "k6" / "sa4_ckpt"

SEEDS8 = list(range(8))
D1_NS = (16, 24, 28, 33, 34, 35, 36, 40, 44, 48, 56, 64)


def _spec(name, N, model, scheme, dt, eps, t_max, seeds, lyap=True, early_stop=True, tau_b=1.0,
          family="m1noise", noise=1e-8, rpd=40):
    a, b = (1.0, 0.0) if model == "a" else (0.0, 1.0)
    return dict(name=name, N=N, alpha=a, beta=b, eps=eps, family=family, seeds=list(seeds),
                noise=noise, kmax=4, scheme=scheme, dt=dt, t_max=float(t_max), tau_b=tau_b,
                lyap=lyap, rec_per_decade=rpd, early_stop=early_stop)


def specs():
    S = {}

    def add(**kw):
        s = _spec(**kw)
        S[s["name"]] = s

    # ---- D1: beta, eps = 0.01, mode-1 start, N scan (K6 has N = 32: b_m1n_y4_0.1, b_long_y4_0.2)
    for N in D1_NS:
        add(name=f"b{N}_m1n_y4_0.1", N=N, model="b", scheme="y4", dt=0.1, eps=0.01, t_max=1e8,
            seeds=SEEDS8)
    # the other frozen windows found by the fine N scan (sa4_qb.py scan nscan): 4 seeds to 1e8
    for N in (31, 37):
        add(name=f"b{N}_m1n_y4_0.1_s4", N=N, model="b", scheme="y4", dt=0.1, eps=0.01, t_max=1e8,
            seeds=SEEDS8[:4])
    # second integrator family in the break region (same seeds 0-3)
    for N in (36, 40):
        add(name=f"b{N}_m1n_y6a_0.2", N=N, model="b", scheme="y6a", dt=0.2, eps=0.01, t_max=1e8,
            seeds=SEEDS8[:4])
    # longer runs where the 1e8 runs stayed frozen (added after the 1e8 results; no tangent map)
    for N in (28, 36):
        add(name=f"b{N}_long_y4_0.2", N=N, model="b", scheme="y4", dt=0.2, eps=0.01, t_max=1e9,
            seeds=SEEDS8, lyap=False, early_stop=False)
    # ---- D2: alpha, eps = 1e-3
    add(name="a32_long_y6a_0.2_to1e9", N=32, model="a", scheme="y6a", dt=0.2, eps=1e-3, t_max=1e9,
        seeds=SEEDS8[:4], lyap=False, early_stop=False)
    add(name="a64_m1n_y6a_0.2", N=64, model="a", scheme="y6a", dt=0.2, eps=1e-3, t_max=1e9,
        seeds=SEEDS8[:4], lyap=False)        # no tangent map at N = 64 (cost); early stop as the scans
    add(name="a16_m1n_y6a_0.2", N=16, model="a", scheme="y6a", dt=0.2, eps=1e-3, t_max=5e8,
        seeds=SEEDS8[:4], early_stop=False)
    return S


def main(argv):
    S = specs()
    cmd = argv[1] if len(argv) > 1 else "status"
    if cmd == "run":
        budget = float(argv[3]) if len(argv) > 3 else 240.0
        name = argv[2]
        if name == "a32_long_y6a_0.2_to1e9" and not (C.CKPT / f"{name}.npz").exists():
            raise SystemExit("create it first: .venv/bin/python experiments/k8/sa4_extend.py")
        return C.run_until_done(S[name], budget)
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
            last = (f"xi_cum mean {r['xi_cum'][-1].mean():.3f} [{r['xi_cum'][-1].min():.3f},"
                    f"{r['xi_cum'][-1].max():.3f}]  lam mean {r['lam'][-1].mean():.2e}  "
                    f"relerr max {r['relerr'][-1].max():.1e}") if r["t"].size else ""
            print(f"{n:28s} t = {c.block * c.nsub * sp['dt']:.3g}/{c.n_total * c.nsub * sp['dt']:.0e}  "
                  f"wall {c.wall_used:.0f}s  {last}")
        return 0
    raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    sys.exit(main(sys.argv))
