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
    import detect as d
    ops = d.build_bank()
    seeds = [10301,10501,10701,10901]
    angles = [0,15,30,45,60,90,180,"uniform"]
    print("G2 phase stress",sys.version,"NumPy",np.__version__)
    print("CONFIG",json.dumps(dict(N=d.N,bank=d.GRID.tolist(),snr2=30,snr3=3,clip=False,
          calibration=d.CAL,calibration_start=110001,test_per_seed=d.TEST,
          seeds=seeds,false_alarm=d.FAR,bootstrap=300,angles=angles,condition='white')))
    progress.step(1)
    def scores(seed_list,amp,offset):
        x = np.vstack([d.batch(s,d.TEST,'white',amp,ops,robust.score,offset)[0] for s in seed_list])
        free = x[:,robust.METHODS.index('matched')]
        lock = x[:,robust.METHODS.index('locked')]
        # Locked template lies in the same 2D subspace. Halve the weight
        # of the other quadrature's squared projection, without tuning.
        assert (lock<=free+1e-10).all()
        return np.column_stack([free,lock,np.sqrt(.5*(free**2+lock**2))])
    with progress.phase('calibrate',total=1,unit='suite') as p:
        cal = scores(range(110001,110001+d.CAL//d.TEST),'0',0)
        cut = np.sort(cal,axis=0)[-int(d.CAL*d.FAR)-1]
        null = scores(seeds,'0',0)
        p.step(1)
    summary = {}
    with progress.phase('offsets',total=len(angles),unit='cases') as p:
        for i,angle in enumerate(angles):
            x = scores(seeds,'3',angle)
            lo,hi = d.bootstrap(cal,x,881)
            hits = (x>cut).sum(axis=0)
            for m,name in enumerate(('matched','locked','partial')):
                r = dict(angle=str(angle),method=name,threshold=float(cut[m]),trials=len(x),
                         hits=int(hits[m]),rate=float(hits[m]/len(x)),
                         false_alarm=float(np.mean(null[:,m]>cut[m])),
                         delta=float((hits[m]-hits[0])/len(x)),low=float(lo[m]),high=float(hi[m]))
                print("RECORD offsets",json.dumps(r,allow_nan=False))
                p.row('offsets',**r)
                if angle in (0,90,'uniform'):
                    summary[name+'_'+str(angle)] = r['rate']
            p.step(i+1,**summary)
    print("SUMMARY",json.dumps(summary,allow_nan=False))


if __name__ == '__main__':
    main()
