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
DEST = ART/"phase-physical"
DEST.mkdir(parents=True,exist_ok=True)
base.CAL = 20
N = 46
METHODS = ["physical","free33","energy","uniform","anchor","population","mixture","model_average"]
CASES = ["matched","mismatch","equal_mix"]


def strain(site):
    with h5py.File(ART/f"strain/GW150914_{site}_4096Hz.hdf5") as f:
        s = f["strain/Strain"]
        raw = s[:].reshape(-1,32,FS)
        good = (f["quality/simple/DQmask"][:]==127)&((f["quality/injections/Injmask"][:]&3)==3)
        ok = good.reshape(-1,32).all(1)&np.isfinite(raw).all((1,2))
        ok &= abs(s.attrs["Xstart"]+32*np.arange(len(ok))+16-1126259462)>96
    ids = np.random.default_rng(20261230).permutation(np.flatnonzero(ok))
    # Exactly the same PSD block allocation as the previous experiment.
    # Skip its 64 scoring blocks. None of those enter this test.
    selected = ids[76:76+N]
    assert len(selected)==N
    print("SPLIT",site,"PSD",ids[:12],"calibration",selected[:20],"test",selected[20:])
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
        bank.append((q,np.linalg.pinv(d.T),odd,white,np.linalg.qr(odd[2:].T)[0]))
    return bank


def score(y,bank):
    # No injection labels. Fit one of four 22 templates, its phase and scale.
    best = np.argmax([np.sum((y@item[0])**2,axis=1) for item in bank],axis=0)
    out = np.empty((len(y),len(METHODS)))
    for j,(_,fit,odd,white,third) in enumerate(bank):
        ix = np.flatnonzero(best==j)
        if not len(ix): continue
        x = y[ix]
        a,b = (x@fit.T).T
        t = .5*np.arctan2(b,a)
        h = np.column_stack([np.cos(t),np.sin(t),np.cos(3*t),np.sin(3*t)])@odd
        norm = np.linalg.norm(h,axis=1)
        matched = abs((h*x).sum(1))/norm
        free = np.linalg.norm(x@third,axis=1)
        z = (x@white.T).reshape(-1,2,2)
        z = (z[:,:,0]+1j*z[:,:,1])*np.exp(-1j*t[:,None]*[1,3])
        # Scores imported unchanged, with the 21 rather than toy first basis.
        features = np.column_stack([matched,matched,free,z.real,z.imag,a])
        scores = base.statistics(features)
        locked = np.logaddexp(3*matched,-3*matched)-np.log(2)
        flexible = scores["uniform"]-.5*(base.A*base.R)**2
        scores.update(physical=matched,free33=free,
                      model_average=np.logaddexp(locked,flexible)-np.log(2))
        out[ix] = np.column_stack([scores[k] for k in METHODS])
    return out


def evaluate(site,lib,seed):
    noise,whiten = strain(site)
    # LAL frequency series use continuous Fourier normalization.
    fd = np.einsum("i,abif->abf",lib[site],lib["waves"])
    basis = np.roll(np.fft.irfft(fd)*FS,int(.68*FS),axis=-1)
    bank = operators(whiten(basis[:4]))
    rng = np.random.default_rng(seed)
    values,meta = [],[]
    for block in noise:
        phase = rng.uniform(0,2*np.pi,len(block))
        snr = rng.choice([12,20,30],len(block))
        i = rng.integers(4,size=len(block))
        j = 4+2*i+rng.integers(2,size=len(block))
        meta.append(np.column_stack([phase,snr,i,j]))
        pair = []
        for idx in [i,j]:
            wave = basis[idx]
            def component(m,k):
                return np.cos(m*phase[:,None])*wave[:,k]+np.sin(m*phase[:,None])*wave[:,k+1]
            dom = component(2,0)
            weak = component(1,2)+component(3,4)
            scale = snr[:,None]/np.linalg.norm(whiten(dom),axis=1,keepdims=True)
            pair.extend([block+scale*dom,block+scale*(dom+weak)])
        values.append(score(whiten(np.vstack(pair)),bank).reshape(4,len(block),-1))
    v = np.stack(values)
    assert np.isfinite(v).all()
    np.savez(DEST/f"{site}.npz",values=v,meta=meta,params=lib["params"],methods=METHODS)
    return v

def measure(v,level,held):
    cal,test = (v[:20],v[20:]) if held else (v,v)
    rng = np.random.default_rng(815)
    def draw(n):
        return np.vstack([np.arange(n),rng.integers(n,size=(1000,n))])
    ix = draw(len(cal))
    iy = draw(len(test)) if held else ix
    null = cal[ix][:,:,[0,2]].reshape(len(ix),-1)
    k = round(level*null.shape[1])
    cuts = np.partition(null,-k-1,axis=1)[:,-k-1]
    hits = test[iy]>cuts[:,None,None,None]
    rates = hits.mean((1,3))
    return cuts[0],rates[:,[0,2]].mean(1),np.column_stack([rates[:,1],rates[:,3],rates[:,[1,3]].mean(1)])


def report(site,v,writer,r):
    for held in (False,True):
        for level in (.01,.05):
            results = [measure(v[...,j],level,held) for j in range(len(METHODS))]
            mode = "held" if held else "equal"
            for name,(cut,fp,h) in zip(METHODS,results):
                delta = h-results[0][2]
                for j,label in enumerate(CASES):
                    writer.writerow([site,mode,level,name,label,cut,fp[0],*np.quantile(fp[1:],[.025,.975]),
                                     h[0,j],*np.quantile(h[1:,j],[.025,.975]),
                                     delta[0,j],*np.quantile(delta[1:,j],[.025,.975])])
                if level==.01:
                    print("PHYSICAL",site,mode,name,"fp",fp[0],"power",h[0],"vs physical",delta[0,2],
                          np.quantile(delta[1:,2],[.025,.975]))
                    if not held:
                        r.row("power",sample=site+"_"+name,matched=h[0,0],mismatch=h[0,1],mixed=h[0,2])
            if not held and level==.01:
                headline = results[0][2][0,2]
    return headline


if __name__=="__main__":
    start = time.perf_counter()
    print("CONFIG physical 120Msun q2/4 spin +0.3/-0.2 both, i60 vs q+0.15 i30/85",
          "seeds 721/722, paired 1000 block bootstrap, equal mix, level .01 .05; peak excludes Linux generator")
    p = orx.progress(total=1,phase="waveforms",unit="banks")
    work = Path(__file__).parent
    subprocess.run(["wsl.exe","-d","Ubuntu","--","python3","physical.py"],cwd=work,check=True)
    lib = np.load(work/"physical.npz")
    p.step(1)
    summary = {}
    with p.phase("physical",total=2,unit="sites") as r, open(DEST/"rates.csv","w",newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow("site mode level method case cut fpr fpr_lo fpr_hi rate lo hi delta lo_delta hi_delta".split())
        for i,site in enumerate(["H1","L1"]):
            values = evaluate(site,lib,721+i)
            summary[site+"_physical"] = report(site,values,writer,r)
            r.step(i+1,**summary)
    print("SUMMARY",summary,"seconds",time.perf_counter()-start,
          "peak bytes",psutil.Process().memory_info().peak_wset)
