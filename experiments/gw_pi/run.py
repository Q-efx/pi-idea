"""Conditional odd-mode recovery in H1 and L1 strain, post-whitening injections."""
import os
import subprocess
import sys
import json
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
if __name__ == "__main__" and "--hdf" not in sys.argv:
    subprocess.run(["uv", "run", "--no-project", "--python", "3.12",
                    "--with", "numpy==2.5.4", "--with", "h5py",
                    "python", "-u", __file__, "--hdf"], check=True)
    sys.exit()

try:
    import orx_run as orx
except Exception:
    class Off:
        def __getattr__(self, name): return self
        def __call__(self, *args, **kwargs): return self
        def __enter__(self): return self
        def __exit__(self, *exc): return False
    orx = Off()

import h5py
import numpy as np
import detect as d
import robust

FS = 4096
SIZE = FS * 32
METHODS = ["full_locked", "full_joint", "full_joint_clip", "free_third"]
COLS = [robust.METHODS.index(m) for m in METHODS]


def prepare(site):
    path = Path(os.getenv("GW_DATA", "~/.local/share/openresearch/files/pi-idea/strain")).expanduser() / f"GW170817_{site}_4096Hz.hdf5"
    with h5py.File(path) as f:
        s = f["strain/Strain"]
        assert s.attrs["Xspacing"] == 1/FS and s.attrs["Xstart"] == 1187007040
        assert f["meta/Detector"][()].decode() == site
        good = (f["quality/simple/DQmask"][:] == 127).reshape(64,32).all(axis=1)
        inj = f["quality/injections/Injmask"][:]
        assert np.all(inj & 3 == 3)
        print("INPUT", path.name, s.shape, "DQ 127, injection masks", np.unique(inj))
        raw = s[:].reshape(64, SIZE)
    assert np.isfinite(raw).all()
    ids = np.random.default_rng(20261230).permutation(np.flatnonzero(good[:46]))
    assert len(ids)>=44
    ids = ids[:44]
    print("SPLIT 32s blocks PSD/test", ids[:12], ids[12:])
    # Median periodogram, estimated only on reserved blocks. Suppress drift.
    win = np.hanning(SIZE)
    power = abs(np.fft.rfft(raw[ids[:12]] * win))**2 / (win @ win)
    gain = np.sqrt(np.log(2) / np.median(power, axis=0))
    gain[:32*30] = 0
    taper = np.ones(SIZE)
    taper[:FS] = np.hanning(2*FS)[:FS]
    taper[-FS:] = taper[:FS][::-1]

    def whiten(i):
        y = np.fft.irfft(np.fft.rfft(raw[i]*taper)*gain)
        return y[FS:-FS].reshape(160,d.N)

    scale = np.median(abs(np.stack([whiten(i) for i in ids[:12]]))) / .67448975
    noise = np.stack([whiten(i) for i in ids[12:]]) / scale
    print("NOISE robust sigma, RMS, max", np.median(abs(noise))/.67448975,
          noise.std(), abs(noise).max())
    return noise



from itertools import product

GRID = np.array(list(product([1.5,2,3,5],[20,60,90],[12,20,30]))*4)
CASES = ["reference","aligned","third45","third90","third180","random3","random_both"]


def trials(noise, ops, seed):
    rng = np.random.default_rng(seed)
    n = len(GRID)
    params = rng.permutation(GRID)
    beta = rng.uniform(.45,.8,(n,1))
    phi,v = d.track(beta)
    phi += rng.uniform(0,2*np.pi,(n,1))
    random1,random3 = rng.uniform(0,2*np.pi,(2,n,1))

    def waves(q,inc,rho):
        eta = q/(1+q)**2
        speed = (5*beta/(512*np.pi*eta*d.L))**.2*v
        a1,a2,a3 = d.amplitudes(q,inc,speed)
        base = a2*np.cos(2*phi)
        scale = rho/np.linalg.norm(base,axis=1,keepdims=True)
        return noise[:n]+scale*base, scale*a1, scale*a3

    def score(y):
        return robust.score(y,rng,*ops)[0][:,COLS]

    ref,b1,b3 = waves(3.,60.,30.)
    main,a1,a3 = waves(*params.T[:,:,None])
    result = [score(ref),score(main),score(ref+b1*np.cos(phi)+b3*np.cos(3*phi))]
    for first,third in [(0,0),(0,np.pi/4),(0,np.pi/2),(0,np.pi),
                        (0,random3),(random1,random3)]:
        result.append(score(main+a1*np.cos(phi+first)+a3*np.cos(3*phi+third)))
    return params,np.stack(result)


def report(site, records, p):
    params = np.stack([r[0] for r in records])
    values = np.stack([r[1] for r in records])
    assert np.isfinite(values).all()
    # Null has dominant mode only. Two operating points: reference and
    # pooled mixed population. Never retune by phase, strength, q or angle.
    def measure(x):
        null = x[:,:2].transpose(1,0,2,3).reshape(2,-1,4)
        cut = np.partition(null,-47,axis=1)[:,-47]
        # Broadcast each case's four thresholds across blocks and trials.
        by_case = cut[[0] + [1]*(len(CASES)-1)]
        hits = x[:,2:] > by_case[None,:,None,:]
        assert hits.shape == x[:,2:].shape
        return (null>cut[:,None]).sum(1),hits

    fp,hits = measure(values)
    assert (fp==46).all()
    print("FALSE",site,fp.tolist(),"per 4608 nulls")
    rng = np.random.default_rng(815)
    boot = []
    for _ in range(500):
        _,h = measure(values[rng.integers(32,size=32)])
        rates = h.mean((0,2))
        boot.append(rates[:,1,None]-rates[:,[0,3]])
    intervals = np.quantile(boot,[.025,.975],axis=0)
    summary = {}
    for j,name in enumerate(CASES):
        h = hits[:,j]
        rates = h.mean((0,1))
        row = dict(sample=site+"_"+name,locked=rates[0],joint=rates[1],
                   clipped=rates[2],free=rates[3],gain=rates[1]-rates[0],
                   low=intervals[0,j,0],high=intervals[1,j,0])
        print("RESULT",json.dumps(row),"joint minus free CI",intervals[:,j,1].tolist())
        p.row("population",**row)
        summary[site+"_"+name] = rates[1]
        if j==0:
            continue
        for axis,label in enumerate(["q","inclination","rho2"]):
            for level in np.unique(GRID[:,axis]):
                selected = h[params[:,:,axis]==level]
                print("MARGINAL",site,name,label,level,len(selected),selected.mean(0).tolist())
        for point in GRID[:36]:
            selected = h[(params==point).all(2)]
            assert len(selected)==128
            print("CELL",site,name,point.tolist(),len(selected),selected.sum(0).tolist())
    return summary


if __name__ == "__main__":
    print("CONFIG post-whitening blind fixed joint q3 i60, methods",METHODS,
          "q x inc x rho2",GRID[:36].tolist(),"cases",CASES,
          "third offsets in degrees, random phases uniform 0..2pi, paired 500 block bootstrap")
    p = orx.progress(total=2,phase="setup",unit="recordings")
    sites = {}
    for i,site in enumerate(["H1","L1"]):
        sites[site] = prepare(site)
        p.step(i+1)
    ops = d.build_bank()
    summary = {}
    with p.phase("recovery",total=64,unit="blocks") as r:
        for i,(site,noise) in enumerate(sites.items()):
            records = []
            for b,block in enumerate(noise):
                records.append(trials(block,ops,57000+100*i+b))
                r.step(32*i+b+1)
            summary.update(report(site,records,r))
        r.step(64,**summary)
    print("SUMMARY",json.dumps(summary))
