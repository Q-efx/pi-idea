"""One-second conditional physical validation. All detector parameters are fitted."""
import os,sys,subprocess
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
if "--hdf" not in sys.argv:
    subprocess.run(["uv","run","--no-project","--python","3.12","--with","numpy==2.5.4",
                    "--with","h5py==3.16.0","--with","psutil==7.1.3","python","-u",__file__,"--hdf"],check=True)
    sys.exit()

import numpy as np
import h5py,psutil,time,csv
from pathlib import Path
import orx_run as orx

FS = 4096
ART = Path.home()/".local/share/openresearch/files/pi-idea"
DEST = ART/"phase-calibration"
DEST.mkdir(parents=True,exist_ok=True)

N = 108
CAL = 72
METHODS = ["physical","free33","energy","fixed_average","coherent","anchor","uniform","average","third_only"]
CASES = ["unperturbed","jitter","random3","random_both","mixed"]


def strain(site):
    with h5py.File(ART/f"strain/GW170814_{site}_4096Hz.hdf5") as f:
        s = f["strain/Strain"]
        raw = s[:].reshape(-1,32,FS)
        good = (f["quality/simple/DQmask"][:]==127)&((f["quality/injections/Injmask"][:]&3)==3)
        ok = good.reshape(-1,32).all(1)&np.isfinite(raw).all((1,2))
        ok &= abs(s.attrs["Xstart"]+32*np.arange(len(ok))+16-1186741861)>96
    ids = np.random.default_rng(20261230).permutation(np.flatnonzero(ok))
    # Independent PSD blocks.

    selected = ids[12:12+N]
    assert len(selected)==N
    print("SPLIT",site,"PSD",ids[:12],"calibration",selected[:CAL],"test",selected[CAL:])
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
    fixed = lmean(np.stack(numer[:4]),0)-lmean(np.stack(denom[:4]),0)[:,None]
    best = np.argmax(fit_rank[:4],axis=0)
    measured = np.sqrt(np.max(fit_rank[:4],axis=0))
    old = np.stack(fit_scores)[best,np.arange(len(y))]
    return np.column_stack([old,lmean(fixed[:,:3]),pool,lmean(pool),third_only,measured])


def evaluate(site,lib,seed,p,offset):
    noise,whiten = strain(site)
    fd = np.einsum("i,abif->abf",lib[site],lib["waves"])
    basis = np.roll(np.fft.irfft(fd)*FS,int(.68*FS),axis=-1)
    bank = operators(whiten(np.concatenate([basis[:4],basis[12:]])))
    rng = np.random.default_rng(seed)
    values,meta = [],[]
    for blockid,block in enumerate(noise):
        phase = rng.uniform(0,2*np.pi,len(block))
        snr = rng.permutation(np.repeat([8,12,16],10))
        idx = rng.integers(12,size=len(block))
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
    np.savez(DEST/f"{site}.npz",values=v,meta=meta,params=lib["params"],methods=METHODS+["measured"])
    return v


def measure(x,binid,held,level):
    # Quantiles are fitted on nulls only. Membership is measured separately
    # for real and injected data. Resample blocks, never individual phases.
    rng = np.random.default_rng(815)
    def draw(n):
        return np.vstack([np.ones(n,int),rng.multinomial(n,np.full(n,1/n),size=1000)])
    nc = CAL if held else N
    begin = CAL if held else 0
    wc = draw(nc)
    wt = draw(N-begin) if held else wc
    counts = np.zeros((len(wt),5))
    decisions = np.zeros_like(x[begin:],bool)
    cuts = []
    remaining = None
    ids = np.unique(binid)
    for group in ids:
        mask = binid[:nc,0]==group
        vals = x[:nc,0][mask]
        order = np.argsort(vals)
        cum = np.cumsum(wc[:,np.nonzero(mask)[0][order]],axis=1,dtype=np.int32)
        total = cum[:,-1]
        k = np.rint(total*level).astype(int) if remaining is None else remaining
        remaining = round(nc*30*level)-k
        assert np.all((k>=0)&(k<total))
        cuts_j = vals[order[(cum<(total-k)[:,None]).sum(1)]]
        cuts.append(cuts_j[0])
        decisions |= (binid[begin:]==group)&(x[begin:]>cuts_j[0])
        for i,block in enumerate(x[begin:]):
            for j,row in enumerate(block):
                data = np.sort(row[binid[i+begin,j]==group])
                counts[:,j] += wt[:,i]*(len(data)-np.searchsorted(data,cuts_j,side="right"))
    rates = counts/((N-begin)*30)
    np.testing.assert_allclose(rates[0],decisions.mean((0,2)))
    if not held:
        assert decisions[:,0].sum()==round(nc*30*level)
    return cuts,rates[:,0],np.column_stack([rates[:,1:],rates[:,1:].mean(1)]),decisions


def report(site,v,files,r):
    metadata = np.load(DEST/f"{site}.npz")["meta"]
    for conditional in [False,True]:
        bins = v[...,-1]>=12 if conditional else np.zeros(v.shape[:-1],bool)
        policy = "conditional" if conditional else "pooled"
        # Record empirical ROC curves without bootstrap for ancillary points.
        for j,name in enumerate(METHODS):
            for target in [.005,.01,.02,.05,.1,.2,.4,.6,.8]:
                hits = np.zeros_like(bins)
                left = round(target*N*30)
                for pos,group in enumerate(np.unique(bins)):
                    vals = v[:,0,:,j][bins[:,0]==group]
                    k = left if pos else round(target*len(vals))
                    left -= k
                    cut = np.sort(vals)[-1-k]
                    hits |= (bins==group)&(v[...,j]>cut)
                assert hits[:,0].sum()==round(target*N*30)
                files["roc"].writerow([site,policy,name,*hits.mean((0,2))])
        for held in [False,True]:
            for level in (.01,.05):
                mode = "held" if held else "equal"
                res = [measure(v[...,j],bins,held,level) for j in range(len(METHODS))]
                for name,(cuts,fp,h,decisions) in zip(METHODS,res):
                    fields = [site,policy,mode,level,name]
                    for j,label in enumerate(CASES):
                        files["rates"].writerow([*fields,label,cuts[0],cuts[-1],fp[0],*np.quantile(fp[1:],[.025,.975]),
                                                 h[0,j],*np.quantile(h[1:,j],[.025,.975])])
                        for b in (1,7):
                            diff = h[:,j]-res[b][2][:,j]
                            files["contrasts"].writerow([*fields,METHODS[b],label,diff[0],*np.quantile(diff[1:],[.025,.975])])
                    meta = metadata[CAL if held else 0:]
                    for key,mask in [(str(s),meta[:,:,1]==s) for s in (8,12,16)]+[
                            ("on_grid",meta[:,:,2]<4),("off_grid",meta[:,:,2]>=4)]:
                        files["strata"].writerow([*fields,key,mask.sum(),*decisions.transpose(0,2,1)[mask].mean(0)])
                    if level==.01:
                        print("FINAL",site,policy,mode,name,"fp",fp[0],"power",h[0])
                        if conditional and not held:
                            r.row("power",sample=site+"_"+name,aligned=h[0,0],random=h[0,3],mixed=h[0,4])
                if level==.01:
                    delta = res[7][2][:,-1]-res[1][2][:,-1]
                    print("PRIMARY",site,policy,mode,"average minus free33",delta[0],np.quantile(delta[1:],[.025,.975]))
                    if conditional and not held: headline = delta[0]
    return headline


if __name__=="__main__":
    from contextlib import ExitStack
    start = time.perf_counter()
    print("CONFIG GW170814 equal inclination prior 30/60/85, measured rho split 12, 72 cal 36 test",
          "primary conditional empirical 1% mixed average minus free33",CASES,
          "site seeds 1121/1122 1000 block draws 815")
    p = orx.progress(total=1,phase="waveforms",unit="banks")
    work = Path(__file__).parent
    subprocess.run(["wsl.exe","-d","Ubuntu","--","python3","physical.py"],cwd=work,check=True)
    lib = np.load(work/"physical.npz")
    p.step(1)
    summary = {}
    with p.phase("physical",total=2*N,unit="blocks") as r, ExitStack() as stack:
        files = {}
        for name,cols in dict(rates="case cut_low cut_high fpr fpr_lo fpr_hi rate lo hi",
                contrasts="baseline case delta lo hi",strata="stratum windows fpr unperturbed jitter random3 random_both").items():
            files[name] = csv.writer(stack.enter_context(open(DEST/(name+".csv"),"w",newline="")))
            files[name].writerow(("site policy mode level method "+cols).split())
        files["roc"] = csv.writer(stack.enter_context(open(DEST/"roc.csv","w",newline="")))
        files["roc"].writerow("site policy method fpr unperturbed jitter random3 random_both".split())
        for i,site in enumerate(["H1","L1"]):
            before = time.perf_counter()
            values = evaluate(site,lib,1121+i,r,N*i)
            print("FEATURES_AND_SCORING",site,time.perf_counter()-before)
            summary[site+"_gain"] = report(site,values,files,r)
        r.step(2*N,**summary)
    print("SUMMARY",summary,"seconds",time.perf_counter()-start,
          "peak bytes",psutil.Process().memory_info().peak_wset)
