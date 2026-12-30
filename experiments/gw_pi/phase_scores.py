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
                    "--with", "numpy==2.5.4", "--with", "h5py==3.16.0",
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
    path = Path(os.getenv("GW_DATA", "~/.local/share/openresearch/files/pi-idea/strain")).expanduser() / f"GW150914_{site}_4096Hz.hdf5"
    with h5py.File(path) as f:
        s = f["strain/Strain"]
        assert s.attrs["Xspacing"] == 1/FS and s.attrs["Xstart"] <= 1126259462 < s.attrs["Xstart"]+len(s)/FS
        assert f["meta/Detector"][()].decode() == site
        good = (f["quality/simple/DQmask"][:] == 127).reshape(-1,32).all(axis=1)
        inj = f["quality/injections/Injmask"][:]
        good &= ((inj & 3)==3).reshape(-1,32).all(1)
        good &= abs(s.attrs["Xstart"]+32*np.arange(len(good))+16-1126259462)>96
        print("INPUT", path.name, s.shape, "DQ 127, injection masks", np.unique(inj))
        raw = s[:].reshape(-1, SIZE)
    good &= np.isfinite(raw).all(1)
    ids = np.random.default_rng(20261230).permutation(np.flatnonzero(good))
    assert len(ids)>=76
    ids = ids[:76]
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
        return features(y,ops)

    ref,b1,b3 = waves(3.,60.,30.)
    main,a1,a3 = waves(*params.T[:,:,None])
    result = [score(ref),score(main),score(ref+b1*np.cos(phi)+b3*np.cos(3*phi))]
    for first,third in [(0,0),(0,np.pi/4),(0,np.pi/2),(0,np.pi),
                        (0,random3),(random1,random3)]:
        result.append(score(main+a1*np.cos(phi+first)+a3*np.cos(3*phi+third)))
    return params,np.stack(result)



import csv
import time
from collections import defaultdict

DEST = Path.home()/".local/share/openresearch/files/pi-idea/phase-final"
TIMES = defaultdict(float)
R = 5.25/11.25
A = 3.0
K = 4.0


def operators():
    bank = d.build_bank()[0]
    ops = []
    for j,beta in enumerate(d.GRID):
        q = bank[2*j:2*j+2]
        t,v = d.track(beta)
        fit = np.linalg.pinv((v**2*np.array([-np.cos(2*t),np.sin(2*t)])).T)
        # Sign of first mode absorbed here. Positive sine coefficient in
        # complex output corresponds to a positive injected phase shift.
        b = v**3*np.array([-np.cos(t),np.sin(t),np.cos(3*t),-np.sin(3*t)])
        b -= (b@q.T)@q
        g = b@b.T
        lam,u = np.linalg.eigh(g)
        white = (u/np.sqrt(lam))@u.T@b
        np.testing.assert_allclose(white@white.T,np.eye(4),atol=1e-10)
        ops.append((fit,b,g,white,np.linalg.qr(b[2:].T)[0]))
    return bank,ops


def features(y,ops):
    bank,models = ops
    jbest = ((y@bank.T).reshape(len(y),-1,2)**2).sum(2).argmax(1)
    out = np.empty((len(y),8))
    for j in np.unique(jbest):
        ix = np.flatnonzero(jbest==j)
        x = y[ix]
        fit,b,g,white,third = models[j]
        a,c = (x@fit.T).T
        t = .5*np.arctan2(c,a)
        raw = x@b.T
        z = (x@white.T).reshape(-1,2,2)
        z = (z[:,:,0]+1j*z[:,:,1])*np.exp(-1j*t[:,None]*[1,3])
        def locked(r):
            h = np.column_stack([r*np.cos(t),r*np.sin(t),np.cos(3*t),np.sin(3*t)])
            return abs((raw*h).sum(1))/np.sqrt(((h@g)*h).sum(1))
        out[ix] = np.column_stack([locked(0),locked(R),np.linalg.norm(x@third,axis=1),
                                   z.real,z.imag,np.linalg.norm(x@fit.T,axis=1)])
    return out


def statistics(x):
    locked,joint,free,a,b,c,e,_ = x.T
    z,w = a+1j*c,b+1j*e
    one,three = abs(z),abs(w)
    scores = dict(locked=locked,joint=joint,free=free)
    last = time.perf_counter()
    def add(name,value):
        nonlocal last
        scores[name] = value
        now = time.perf_counter()
        TIMES[name] += now-last
        last = now

    energy = one**2+three**2
    add("energy",energy)
    add("weighted_energy",R**2*one**2+three**2)
    add("free_ratio",R*one+three)
    # Sign mixture accounts for the two possible orbital phases.
    def lc(t):
        return np.logaddexp(t,-t)-np.log(2)
    def li(t):
        out = np.log(np.i0(np.minimum(t,600)))
        big = t>600
        if not np.any(big): return out
        y = t[big]
        out[big] = y-.5*np.log(2*np.pi*y)+np.log1p(1/(8*y)+9/(128*y**2))
        return out
    first = A*R*a
    uniform = li(A*R*one)+li(A*three)
    add("uniform",uniform)
    anchor = lc(first)+li(A*three)
    add("anchor",anchor)
    coherent = lc(first+A*b)
    concentrated = np.logaddexp(first+li(abs(K+A*w)),-first+li(abs(K-A*w)))-np.log(2)-li(K)
    add("circular",concentrated)
    mixture = np.logaddexp(coherent,np.logaddexp(anchor,uniform)-np.log(2))-np.log(2)
    add("mixture",mixture)
    # Simple alternative averaged over the six prespecified laws. All
    # components share the same signal norm, so its penalty cancels.
    fixed = [A*b,A*(b+e)/np.sqrt(2),A*e,-A*b]
    population = np.logaddexp.reduce([lc(first+t) for t in fixed]+[anchor,uniform])-np.log(6)
    add("population",population)
    add("third_prior",np.logaddexp.reduce([lc(t) for t in fixed]+[li(A*three)]*2)-np.log(6))
    # General first-phase uncertainty with an independent third.
    add("partial_anchor",np.logaddexp(anchor+np.log(5),uniform)-np.log(6))
    # Confidence from relative evidence under tight vs independent priors.
    prob = np.exp(coherent-np.logaddexp(coherent,uniform))
    add("soft",prob*coherent+(1-prob)*uniform)
    add("switch",np.maximum(coherent,uniform))
    # Under orbital rotation h_m -> exp(i*m*alpha) h_m.
    # In the dominant frame the bispectrum reduces to z*conj(w).
    bis = (z*w.conj()).real
    add("bispectrum",bis)
    add("closure",(z**3*w.conj()).real)
    add("bounded",three**2+2*R*bis/np.sqrt(1+one**2/4))
    for n in (4,8,16,32,64):
        theta = 2*np.pi*np.arange(n)/n
        t = first[:,None]+A*(b[:,None]*np.cos(theta)+e[:,None]*np.sin(theta))
        add(f"max{n}",np.max(abs(t),axis=1))
        weights = np.exp(K*np.cos(theta))
        add(f"mean{n}",(t**2)@(weights/weights.sum()))
        shift = abs(t).max(axis=1)
        like = np.exp(lc(t)-shift[:,None])
        add(f"bank{n}",shift+np.log(like.mean(1)))
        add(f"vm{n}",shift+np.log(like@(weights/weights.sum())))
    return scores


def check():
    rng = np.random.default_rng(42)
    x = rng.normal(size=(500,8))
    s = statistics(x)
    for exact,bank in [("anchor","bank64"),("circular","vm64")]:
        err = abs(s[exact]-s[bank]).max()
        print("INTEGRATION",exact,err)
        assert err<1e-10
    x[:,3:7] *= -1
    for name,value in statistics(x).items():
        np.testing.assert_allclose(value,s[name],atol=1e-10)
    TIMES.clear()

B = 500
CAL = 24
LEVELS = [.01,.05]
LABELS = CASES+["mixed"]


def measure(values,ref,held,level):
    # Each bootstrap draw resamples whole 32 s blocks, with identical
    # multiplicities across all scores, phases and null/injection pairs.
    n = len(values)
    start = CAL if held else 0
    test = values[start:]
    train = values[:CAL] if held else values
    rng = np.random.default_rng(815)
    def draws(m):
        return np.vstack([np.ones(m,int),rng.multinomial(m,np.full(m,1/m),size=B)])
    wt = draws(len(test))
    wc = draws(len(train)) if held else wt
    null = train[:,int(not ref)]
    target = null.size-round(level*null.size)
    order = null.ravel().argsort()
    # Find weighted empirical null quantiles for all replicates.
    ranks = np.cumsum(wc[:,order//null.shape[1]],axis=1,dtype=np.int32)
    cuts = null.ravel()[order[(ranks<target).sum(1)]]
    idx = [0,2] if ref else [1,3,4,5,6,7,8]
    rates = np.zeros((B+1,len(idx)))
    for i,block in enumerate(test):
        for j,k in enumerate(idx):
            rates[:,j] += wt[:,i]*np.searchsorted(np.sort(block[k]),cuts,side="right")
    rates = 1-rates/(len(test)*null.shape[1])
    if not held:
        assert abs(rates[0,0]-(null.size-target)/null.size)<1e-10
    return cuts[0],rates


def evaluate(site,records,files,p):
    params = np.stack([r[0] for r in records])
    x = np.stack([r[1] for r in records])
    np.savez_compressed(DEST/f"{site}.npz",params=params,x=x)
    scores = statistics(x.reshape(-1,8))
    scores = {k:v.reshape(x.shape[:-1]) for k,v in scores.items()}
    for name,v in scores.items():
        assert np.isfinite(v).all(),name
        for level in [.002,.005,.01,.02,.05,.1,.2,.4,.6,.8]:
            null = v[:,1].ravel()
            cut = np.sort(null)[-round(level*len(null))-1]
            rates = (v[:,3:]>cut).mean((0,2))
            files["roc"].writerow([site,name,(null>cut).mean(),*rates,rates.mean()])
    for held in [False,True]:
        mode = "held" if held else "equal"
        for level in LEVELS:
            res = {}
            for name,v in scores.items():
                c0,r0 = measure(v,True,held,level)
                c,r = measure(v,False,held,level)
                hit = np.column_stack([r0[:,1],r[:,1:],r[:,1:].mean(1)])
                res[name] = hit
                sub = slice(CAL if held else 0,None)
                passed = v[sub,3:]>c
                for point in GRID[:36]:
                    mask = (params[sub]==point).all(2)
                    counts = passed.transpose(0,2,1)[mask].sum(0)
                    files["cells"].writerow([site,mode,level,name,*point,mask.sum(),*counts])
                if level==.01 and name in ("population","weighted_energy","third_prior","anchor","free"):
                    print("FPR",site,mode,name,r[0,0],np.quantile(r[1:,0],[.025,.975]))
                for j,label in enumerate(LABELS):
                    fp = (r if j else r0)[:,0]
                    files["rates"].writerow([site,mode,level,name,label,c if j else c0,
                        fp[0],*np.quantile(fp[1:],[.025,.975]),hit[0,j],
                        *np.quantile(hit[1:,j],[.025,.975])])
            for baseline in ["free","energy","joint","weighted_energy","uniform","anchor","mixture","free_ratio","population","third_prior","partial_anchor"]:
                for name,h in res.items():
                    delta = h-res[baseline]
                    limits = np.quantile(delta[1:],[.025,.975],axis=0)
                    for j,label in enumerate(LABELS):
                        files["contrasts"].writerow([site,mode,level,name,baseline,label,delta[0,j],*limits[:,j]])
            if level==.01:
                for name,h in res.items():
                    print("RATE",site,mode,name,h[0].round(5).tolist())
                for base in ["third_prior","weighted_energy","anchor","uniform","free","partial_anchor"]:
                    diff = res["population"][:,-1]-res[base][:,-1]
                    print("PAIRED",site,mode,"population minus",base,diff[0],np.quantile(diff[1:],[.025,.975]))
                if not held:
                    for name in ["joint","free","energy","uniform","mixture","population","anchor","weighted_energy","third_prior","partial_anchor"]:
                        p.row("population",sample=site+"_"+name,mixed=hval(res,name),
                              aligned=res[name][0,1],random=res[name][0,6])
                    headline = hval(res,"population")
            p.step(evaluate.step+1)
            evaluate.step += 1
    return headline


def hval(res,name):
    return float(res[name][0,-1])


evaluate.step = 0
if __name__ == "__main__":
    import platform
    from contextlib import ExitStack
    start = time.perf_counter()
    print("CONFIG validation",platform.platform(),np.__version__,h5py.__version__,
          "A,R,K",A,R,K,"cases",LABELS,"equal mixture excluding reference",
          "bootstrap",B,"cal blocks",CAL,"seed 67000+100*site+block")
    DEST.mkdir(parents=True,exist_ok=True)
    p = orx.progress(total=2,phase="setup",unit="recordings")
    check()
    ops = operators()
    data = {}
    for i,site in enumerate(["H1","L1"]):
        data[site] = prepare(site)
        p.step(i+1)
    records = {}
    with p.phase("recovery",total=128,unit="blocks") as r:
        for i,(site,noise) in enumerate(data.items()):
            records[site] = []
            for b,block in enumerate(noise):
                records[site].append(trials(block,ops,67000+100*i+b))
                r.step(64*i+b+1)
    print("SETUP AND FEATURES seconds",time.perf_counter()-start)
    summary = {}
    with p.phase("analysis",total=8,unit="comparisons") as r, ExitStack() as stack:
        files = {}
        for name,cols in dict(rates="site mode level method case cut fpr fpr_lo fpr_hi rate lo hi",
                contrasts="site mode level method baseline case delta lo hi",
                cells="site mode level method q inc snr trials "+" ".join(CASES[1:]),
                roc="site method fpr "+" ".join(LABELS[1:])).items():
            files[name] = csv.writer(stack.enter_context(open(DEST/(name+".csv"),"w",newline="")))
            files[name].writerow(cols.split())
        for site in records:
            summary[site+"_mixed"] = evaluate(site,records[site],files,r)
        r.step(8,**summary)
    with open(DEST/"timing.csv","w",newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["method","incremental_seconds"])
        writer.writerows(TIMES.items())
    print("INCREMENTAL SCORE SECONDS",dict(TIMES))
    if os.name=="nt":
        import ctypes
        mem = (ctypes.c_size_t*9)()
        ok = ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(-1),
                                                      ctypes.byref(mem),ctypes.sizeof(mem))
        print("Peak working set bytes",mem[1] if ok else "unavailable")
    print("SUMMARY",summary,"seconds",time.perf_counter()-start)
