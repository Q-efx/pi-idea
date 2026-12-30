"""One-second conditional physical validation. All detector parameters are fitted."""
import os,sys,subprocess
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
if "--hdf" not in sys.argv:
    subprocess.run(["uv","run","--no-project","--python","3.12","--with","numpy==2.5.4",
                    "--with","h5py==3.16.0","--with","psutil==7.1.3","python","-u",__file__,"--hdf"],check=True)
    sys.exit()
import phase_scores as base
import numpy as np
import h5py,psutil,time,csv
from pathlib import Path
import orx_run as orx

FS = 4096
ART = Path.home()/".local/share/openresearch/files/pi-idea"
DEST = ART/"phase-matched"
DEST.mkdir(parents=True,exist_ok=True)
base.CAL = 12
N = 64
METHODS = ["physical","free33","energy","coherent","anchor","uniform","average","switch","third_only"]
CASES = ["unperturbed","jitter","random3","random_both","mixed"]


def strain(site):
    with h5py.File(ART/f"strain/GW170104_{site}_4096Hz.hdf5") as f:
        s = f["strain/Strain"]
        raw = s[:].reshape(-1,32,FS)
        good = (f["quality/simple/DQmask"][:]==127)&((f["quality/injections/Injmask"][:]&3)==3)
        ok = good.reshape(-1,32).all(1)&np.isfinite(raw).all((1,2))
        ok &= abs(s.attrs["Xstart"]+32*np.arange(len(ok))+16-1167559936)>96
    ids = np.random.default_rng(20261230).permutation(np.flatnonzero(ok))
    # Exactly the same PSD block allocation as the previous experiment.
    # Skip the first 32 scoring blocks. None of those enter this test.
    selected = ids[44:44+N]
    assert len(selected)==N
    print("SPLIT",site,"PSD",ids[:12],"calibration",selected[:28],"test",selected[28:])
    window = np.ones(FS)
    window[:256] = np.hanning(512)[:256]
    window[-256:] = window[:256][::-1]
    ref = raw[ids[:12]].reshape(-1,FS)
    power = abs(np.fft.rfft(window*ref))**2/(window@window)
    gain = np.sqrt(np.log(2)/np.median(power,axis=0))
    gain[:30] = 0
    gain[1025:] = 0
    def whiten(x):
        return np.fft.irfft(np.fft.rfft(x*window)*gain)
    return raw[selected,1:-1],whiten


def operators(templates):
    bank = []
    for wave in templates:
        d = wave[:2]
        q = np.linalg.qr(d.T)[0]
        odd = wave[2:]-(wave[2:]@q)@q.T
        lam,u = np.linalg.eigh(odd@odd.T)
        assert lam.min()>0
        white = (u/np.sqrt(lam))@u.T@odd
        bank.append((d,q,np.linalg.pinv(d.T),odd,white,np.linalg.qr(odd[2:].T)[0]))
    return bank


def lmean(x,axis=-1):
    m = x.max(axis=axis,keepdims=True)
    return m.squeeze(axis)+np.log(np.exp(x-m).mean(axis=axis))


def score(y,bank,n=256,k=64):
    # Shared 22 distance fit. Integrate over orbital phase and template.
    theta = 2*np.pi*np.arange(n)/n
    alpha = 2*np.pi*np.arange(k)/k
    def vec(t):
        return np.column_stack([np.cos(t),np.sin(t)])
    first,dom,third,grid = map(vec,[theta,2*theta,3*theta,alpha])
    numer,denom,fit_scores,fit_rank = [],[],[],[]
    for d,q,fit,odd,white,sub in bank:
        a,b = (y@fit.T).T
        amp = np.hypot(a,b)[:,None]
        t = .5*np.arctan2(b,a)
        raw = y@odd.T
        gram = odd@odd.T
        def term(x,G,h):
            return amp*(x@h.T)-.5*amp**2*((h@G)*h).sum(1)
        log22 = term(y@d.T,d@d.T,dom)
        locked = term(raw,gram,np.column_stack([first,third]))
        one = term(raw[:,:2],gram[:2,:2],first)
        three = term(raw[:,2:],gram[2:,2:],grid)
        cross = first@gram[:2,2:]@grid.T
        independent3 = one+lmean(three[:,None,:]-amp[:,:,None]**2*cross)
        prior = lmean(log22)
        denom.append(prior)
        numer.append(np.column_stack([lmean(log22+locked),lmean(log22+independent3),
                                      prior+lmean(independent3),prior+lmean(three)]))
        fit_rank.append(((y@q)**2).sum(1))
        h = np.column_stack([vec(t),vec(3*t)])
        fit_scores.append(np.column_stack([abs((raw*h).sum(1))/np.sqrt(((h@gram)*h).sum(1)),
                                           np.linalg.norm(y@sub,axis=1),((y@white.T)**2).sum(1)]))
    locked,anchor,uniform,third_only = (lmean(np.stack(numer),0)-lmean(np.stack(denom),0)[:,None]).T
    pool = np.column_stack([locked,anchor,uniform])
    best = np.argmax(fit_rank,axis=0)
    old = np.stack(fit_scores)[best,np.arange(len(y))]
    return np.column_stack([old,pool,lmean(pool),pool.max(1),third_only])


def evaluate(site,lib,seed,p,offset):
    noise,whiten = strain(site)
    fd = np.einsum("i,abif->abf",lib[site],lib["waves"])
    basis = np.roll(np.fft.irfft(fd)*FS,int(.68*FS),axis=-1)
    bank = operators(whiten(basis[:4]))
    rng = np.random.default_rng(seed)
    values,meta = [],[]
    for blockid,block in enumerate(noise):
        phase = rng.uniform(0,2*np.pi,len(block))
        snr = rng.permutation(np.repeat([8,12,16],10))
        idx = rng.integers(len(basis),size=len(block))
        wave = basis[idx]
        def component(m,k,delta=0):
            arg = (m*phase+delta)[:,None]
            return np.cos(arg)*wave[:,k]+np.sin(arg)*wave[:,k+1]
        dom = component(2,0)
        scale = snr[:,None]/np.linalg.norm(whiten(dom),axis=1,keepdims=True)
        null = block+scale*dom
        jitter = rng.normal(0,.8,len(block))
        r1,r3 = rng.uniform(-np.pi,np.pi,(2,len(block)))
        meta.append(np.column_stack([phase,snr,idx,jitter,r1,r3]))
        trials = [null]
        for x,y in [(0,0),(0,jitter),(0,r3),(r1,r3)]:
            trials.append(null+scale*(component(1,2,x)+component(3,4,y)))
        data = whiten(np.vstack(trials))
        v = score(data,bank)
        if blockid==0:
            refined = score(data[::13],bank,512,128)
            print("GRID first block subsample max absolute differences",site,abs(v[::13]-refined).max(0))
        values.append(v.reshape(len(trials),len(block),-1))
        p.step(offset+blockid+1)
    v = np.stack(values)
    assert np.isfinite(v).all()
    np.savez(DEST/f"{site}.npz",values=v,meta=meta,params=lib["params"],methods=METHODS)
    return v


def measure(v,level,held):
    cal,test = (v[:28],v[28:]) if held else (v,v)
    rng = np.random.default_rng(815)
    def draw(n):
        return np.vstack([np.arange(n),rng.integers(n,size=(1000,n))])
    ix = draw(len(cal))
    iy = draw(len(test)) if held else ix
    null = cal[:,0][ix].reshape(len(ix),-1)
    k = round(level*null.shape[1])
    cuts = np.partition(null,-k-1,axis=1)[:,-k-1]
    rates = (test[iy]>cuts[:,None,None,None]).mean((1,3))
    return cuts[0],rates[:,0],np.column_stack([rates[:,1:],rates[:,1:].mean(1)])


def report(site,v,files,r):
    meta = np.load(DEST/f"{site}.npz")["meta"]
    for j,name in enumerate(METHODS):
        x = v[...,j]
        for level in (.005,.01,.02,.05,.1,.2,.4,.6,.8):
            cut = np.sort(x[:,0].ravel())[-round(x[:,0].size*level)-1]
            hits = (x>cut).transpose(1,0,2)
            files["roc"].writerow([site,name,*hits.mean((1,2))])
            if level==.01:
                for rho in [8,12,16]:
                    mask = meta[:,:,1]==rho
                    files["snr"].writerow([site,name,rho,mask.sum(),*hits[:,mask].mean(1)])
    for held in (False,True):
        for level in (.01,.05):
            results = [measure(v[...,j],level,held) for j in range(len(METHODS))]
            mode = "held" if held else "equal"
            for name,(cut,fp,h) in zip(METHODS,results):
                for j,label in enumerate(CASES):
                    files["rates"].writerow([site,mode,level,name,label,cut,fp[0],*np.quantile(fp[1:],[.025,.975]),
                                     h[0,j],*np.quantile(h[1:,j],[.025,.975])])
                if level==.01:
                    print("POWER",site,mode,name,"fp",fp[0],"power",h[0])
                    if not held:
                        r.row("power",sample=site+"_"+name,aligned=h[0,0],random=h[0,3],mixed=h[0,4])
                delta = results[6][2]-h
                for j,label in enumerate(CASES):
                    ci = np.quantile(delta[1:,j],[.025,.975])
                    files["contrasts"].writerow([site,mode,level,"average",name,label,delta[0,j],*ci])
                    if level==.01 and label=="mixed":
                        print("DIFF",site,mode,"average minus",name,delta[0,j],ci)
            if not held and level==.01:
                headline = results[6][2][0,4]
    return headline


def writers(stack,dest,columns):
    files = {}
    for name,cols in columns.items():
        files[name] = csv.writer(stack.enter_context(open(dest/(name+".csv"),"w",newline="")))
        files[name].writerow(cols.split())
    return files


if __name__=="__main__":
    from contextlib import ExitStack
    start = time.perf_counter()
    print("CONFIG GW170104 IMRPhenomXHM 120Msun 22/21/33 H1 L1 8/12/16 equal phase stress",CASES,
          "seed 921/922 1000 bootstrap. Separate toy replication 32 blocks seeds 77000+100*i+b")
    p = orx.progress(total=1,phase="waveforms",unit="banks")
    work = Path(__file__).parent
    subprocess.run(["wsl.exe","-d","Ubuntu","--","python3","physical.py"],cwd=work,check=True)
    lib = np.load(work/"physical.npz")
    p.step(1)
    summary = {}
    rates = "site mode level method case cut fpr fpr_lo fpr_hi rate lo hi"
    contrasts = "site mode level method baseline case delta lo hi"
    with p.phase("replication",total=8,unit="comparisons") as r, ExitStack() as stack:
        base.DEST.mkdir(parents=True,exist_ok=True)
        base.check()
        ops = base.operators()
        files = writers(stack,base.DEST,dict(rates=rates,contrasts=contrasts,
            cells="site mode level method q inc snr trials "+" ".join(base.CASES[1:]),
            roc="site method fpr "+" ".join(base.LABELS[1:])))
        for i,site in enumerate(["H1","L1"]):
            records = [base.trials(block,ops,77000+100*i+b) for b,block in enumerate(base.prepare(site))]
            summary[site+"_toy"] = base.evaluate(site,records,files,r)
    with p.phase("physical",total=2*N,unit="blocks") as r, ExitStack() as stack:
        cols = "fpr "+" ".join(CASES[:-1])
        files = writers(stack,DEST,dict(rates=rates,contrasts=contrasts,
            roc="site method "+cols,snr="site method rho windows "+cols))
        for i,site in enumerate(["H1","L1"]):
            values = evaluate(site,lib,921+i,r,N*i)
            summary[site+"_average"] = report(site,values,files,r)
        r.step(2*N,**summary)
    print("SUMMARY",summary,"seconds",time.perf_counter()-start,
          "peak bytes",psutil.Process().memory_info().peak_wset)
