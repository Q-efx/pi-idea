"""One command runs all deterministic gravity tests and writes gravity345_data/."""
import csv
import hashlib
import json
import os
from pathlib import Path
import platform

try:
    import orx_run as monitor
except Exception:
    class Off:
        def __getattr__(self, _): return self
        def __call__(self, *args, **kwargs): return self
        def __enter__(self): return self
        def __exit__(self, *exc): return False
    monitor = Off()


def main():
    report = monitor.progress(phase="setup",total=1,unit="environment")
    import numpy as np
    import g3, g4, g5

    assert __debug__, "Do not disable assertions"
    np.seterr(divide="raise",invalid="raise",over="raise")
    out = Path("gravity345_data")
    out.mkdir(exist_ok=True)
    data = dict(python=platform.python_version(), numpy=np.__version__,
                commit=os.getenv("ORX_COMMIT"),run=os.getenv("ORX_RUN_ID"))
    print("G3-G5 deterministic double precision",data, "output",out.resolve())
    report.step(1)
    for name, module in (("rotors",g3),("energy",g4),("clocks",g5)):
        with report.phase(name,total=1,unit="suite") as p:
            summary = module.run(out)
            data[name] = summary
            print(name, json.dumps(summary, allow_nan=False, sort_keys=True))
            if name=="rotors":
                with (out/"g3_harmonics.csv").open(encoding="utf-8") as f:
                    for r in csv.DictReader(f):
                        if (r["direction"]=="plane" and float(r["mass_ratio"])==1
                            and float(r["internal_imbalance"])==0 and float(r["radius_over_range"])==.2
                            and int(r["degrees"])%5==0):
                            p.row("angle",degrees=int(r["degrees"]),f2=float(r["force_2f"]),
                                  f4=float(r["force_4f"]))
            p.step(1,**summary)
    data["sha256"] = {f.name:hashlib.sha256(f.read_bytes()).hexdigest()
                      for f in sorted(out.glob("g[345]_*.csv"))}
    (out/"summary.json").write_text(json.dumps(data,indent=2,allow_nan=False),encoding="utf-8")
    print("PASS all three suites",json.dumps(data["sha256"]))


if __name__=="__main__":
    main()
