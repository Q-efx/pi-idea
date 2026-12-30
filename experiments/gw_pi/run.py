"""Reproduce the simulated G1, G2, G6 suite on CPU."""
import json
import os
import sys

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
try:
    import orx_run as orx
except Exception:
    class _Off:
        def __getattr__(self, name): return self
        def __call__(self, *args, **kwargs): return self
        def __enter__(self): return self
        def __exit__(self, *exc): return False
    orx = _Off()


def main():
    progress = orx.progress(total=1, phase="setup", unit="environment", interval=0)
    import numpy as np
    import robust
    import detect
    print("G2 G6 robustness",sys.version,"NumPy",np.__version__)
    print("CONFIG",json.dumps(dict(N=detect.N, initial_cycles=detect.L, bank=detect.GRID.tolist(),
          calibration=detect.CAL,calibration_start=92001,test_per_seed=detect.TEST,
          seeds=robust.SEEDS,false_alarm=detect.FAR, snr2=30, bootstrap=300,
          ablations=['white','modulation','bursts','stress'], clip_time=2, clip_radius_sq=3)))
    progress.step(1)
    summary = {}
    with progress.phase('robustness',total=4,unit='conditions') as p:
        rows = robust.run(p)
        for r in rows:
            print("RECORD robust",json.dumps(r,allow_nan=False))
            p.row('robust',**r)
            if r['condition']=='stress' and r['method'] in ('matched','adjacent','random_pairs','single_clip','locked','joint','joint_clip'):
                summary['stress_'+r['method']] = r['rate']
        p.step(4,**summary)
    print("SUMMARY",json.dumps(summary,allow_nan=False))


if __name__ == '__main__':
    main()
