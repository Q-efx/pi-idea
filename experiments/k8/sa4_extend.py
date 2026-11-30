"""K8.sa4 D2: continue K6's 6th-order accuracy-control campaign a_long_y6a_0.2 (alpha-FPUT, N = 32,
eps = 1e-3, mode-1 start + 1e-8 noise, seeds 0-3, Yoshida-6 'solution A', dt = 0.2; finished at
t = 5e8 in K6) to t = 1e9.

The K6 checkpoint (experiments/k6/sa4_ckpt/a_long_y6a_0.2.npz) is only READ. A copy with t_max = 1e9
is written to experiments/k8/sa4_ckpt/a32_long_y6a_0.2_to1e9.npz: state (q, p), running energy sums,
block counter and all records up to 5e8 are kept bit-for-bit; log-spaced record times between 5e8 and
1e9 are appended (NaN until reached). Continuing then is exactly what K6 would have done with a larger
t_max (a chunked run is bit-identical to an uninterrupted one, K6 sa4 report section 1).

    .venv/bin/python experiments/k8/sa4_extend.py            # < 1 s; refuses to overwrite
    experiments/k8/sa4_chain.sh a32_long_y6a_0.2_to1e9       # ~1500 s of integration
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "experiments" / "k6" / "sa4_ckpt" / "a_long_y6a_0.2.npz"
DST = ROOT / "experiments" / "k8" / "sa4_ckpt" / "a32_long_y6a_0.2_to1e9.npz"
T_NEW = 1e9


def main():
    if DST.exists():
        print(f"{DST} exists; not overwritten")
        return 0
    z = np.load(SRC)
    d = {k: np.array(z[k]) for k in z.files}
    spec = json.loads(str(z["spec"]))
    tau_b = float(spec.get("tau_b", 1.0))
    old_total = int(z["n_total"])
    assert int(z["block"]) == old_total, "K6 campaign not finished"
    new_total = int(round(T_NEW / tau_b))
    add = np.unique(np.round(np.logspace(np.log10(old_total), np.log10(new_total), 13)).astype(np.int64))
    add = add[add > old_total]
    rb = np.concatenate([d["rec_blocks"], add])
    R_add = add.size
    for k in ("rec_E", "rec_Ebar"):
        d[k] = np.concatenate([d[k], np.full((R_add,) + d[k].shape[1:], np.nan)])
    for k in ("rec_H", "rec_lam", "rec_rmin"):
        d[k] = np.concatenate([d[k], np.full((R_add,) + d[k].shape[1:], np.nan)])
    d["rec_blocks"] = rb
    d["n_total"] = np.array(new_total)
    spec["t_max"] = float(T_NEW)
    spec["name"] = DST.stem
    d["spec"] = np.array(json.dumps(spec))
    DST.parent.mkdir(parents=True, exist_ok=True)
    np.savez(DST, **d)
    print(f"wrote {DST}: K6 state at t = {old_total * tau_b:.3g} (seeds {spec['seeds']}, {spec['scheme']} "
          f"dt {spec['dt']}), {R_add} new record times up to {T_NEW:.0e}; K6 wall {float(z['wall_used']):.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
