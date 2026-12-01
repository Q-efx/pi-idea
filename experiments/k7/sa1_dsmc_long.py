"""K7.sa1 A1.3b - DSMC with collisions, longer times (c0 t up to 800 mean free paths):
does the front approach the hydrodynamic values (and the edge 3 c0)?

Same code as sa1_dsmc.py (imported), 400 simulated molecules per mean free path,
a 1000 lambda0 column (the fan head never reaches the wall).

Run:  .venv/bin/python experiments/k7/sa1_dsmc_long.py   (about 2 min)
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sa1_dsmc as D  # noqa: E402

L, PPL, XMAX = 1000.0, 400, 4200.0
SNAPS = [100.0, 200.0, 400.0, 800.0]


def main():
    print("=" * 78)
    print("K7.sa1 A1.3b  DSMC with collisions, c0 t up to 800 lambda0")
    print("=" * 78)
    R = D.run(True, L=L, PPL=PPL, XMAX=XMAX, snaps_c0t=SNAPS)
    qs = [1e-2, 1e-3, 1e-4]
    eu = [3 - (256 * q) ** 0.25 for q in qs]
    rows = []
    print(f"  {len(R['x'])} molecules, {R['ncoll']} collisions, cpu {R['cpu']:.0f} s; lost through x = {XMAX}: "
          f"{int((~R['alive']).sum())}")
    for s in R["snaps"]:
        f = [D.quantile_front(s["x"], s["t"], q, PPL) / (D.C0 * s["t"]) for q in qs]
        top = np.sort(s["x"])[::-1]
        rows.append(dict(c0t=D.C0 * s["t"], fronts=f, fastest=float(top[0] / (D.C0 * s["t"])),
                         tenth_fastest=float(top[9] / (D.C0 * s["t"]))))
        print(f"   c0 t = {D.C0*s['t']:5.0f}: " + "  ".join(f"q={q:g}: {v:.3f}" for q, v in zip(qs, f)) +
              f"   fastest {rows[-1]['fastest']:.3f}, 10th fastest {rows[-1]['tenth_fastest']:.3f} (x/(c0 t))")
    print("   Euler:        " + "  ".join(f"q={q:g}: {v:.3f}" for q, v in zip(qs, eu)) + "   edge 3.000")
    (HERE / "sa1_dsmc_long.json").write_text(json.dumps(dict(q=qs, euler=eu, rows=rows), indent=1))


if __name__ == "__main__":
    main()
