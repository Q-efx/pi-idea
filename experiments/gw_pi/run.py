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
    import detect
    import eccentric
    import symmetry
    print("G1 G2 G6", sys.version, "NumPy", np.__version__)
    print("CONFIG",json.dumps(dict(N=detect.N, initial_cycles=detect.L,
          bank=detect.GRID.tolist(), cal=detect.CAL, test_per_seed=detect.TEST,
          seeds=detect.SEEDS, false_alarm=detect.FAR, snr2=30, bootstrap=300,
          conditions=['white','phase modulation plus 30% localized glitches'])))
    progress.step(1)
    def report(name, rows):
        for r in rows:
            print("RECORD",name,json.dumps(r,allow_nan=False))
            progress.row(name,**r)
    summary = {}
    with progress.phase('symmetry',total=2,unit='models') as p:
        circular = symmetry.run()
        report('circular',circular)
        summary['odd_q3'] = next(r['odd_fraction'] for r in circular if r['q']==3 and r['inclination']==60)
        p.step(1,**summary)
        ecc = eccentric.run()
        report('kepler',ecc)
        summary['odd_e05'] = next(r['odd_harmonic_power_fraction'] for r in ecc if r['eccentricity']==.05)
        p.step(2,**summary)
    with progress.phase('leakage',total=1,unit='suite') as p:
        leak = symmetry.leakage()
        report('leakage',leak)
        summary['triple_leak'] = max(r['leak'] for r in leak if r['method']=='triple')
        p.step(1,**summary)
    with progress.phase('detection',total=1,unit='suite') as p:
        rows, intervals = detect.run()
        report('detection', rows)
        report('intervals', intervals)
        for r in rows:
            if r['injection']=='q3' and r['method'] in ('matched','triple','random_four','balanced_four'):
                summary[r['condition']+'_'+r['method']] = r['rate']
        p.step(1,**summary)
    print("SUMMARY",json.dumps(summary,allow_nan=False))


if __name__ == '__main__':
    main()
