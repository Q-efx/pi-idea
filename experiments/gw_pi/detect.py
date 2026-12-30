"""G2/G6: conditional odd-mode detection in a known inspiral time window.

Real h+, unit-variance white time noise, dimensionless duration 1, known
initial orbital frequency 16. A bank fits the unknown chirp parameter
and both quadratures of the dominant component on each record. Thresholds
are calibrated through that complete pipeline, including mask draws.
"""
import numpy as np
from symmetry import amplitudes


N, L, HALF = 768, 16, 32
T = (np.arange(N)+.5)/N
GRID = np.linspace(.40, .85, 61)
CAL, TEST, SEEDS = 10000, 2000, (913, 1217, 1663, 2029)
FAR = .01
METHODS = ('matched','phase_sum','pair','triple','walsh_one','random_one',
           'random_four','balanced_four','median_blocks')


def track(beta):
    a = 1-beta*T
    phase = 2*np.pi*L*8/(5*beta)*(1-a**(5/8))
    return phase, a**(-1/8)


def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)


def build_bank():
    """Linear operators from time samples to per-half-turn coherent integrals."""
    bank, readers = [], []
    bins = 32
    for b in GRID:
        p,v = track(b)
        q2 = np.linalg.qr((v**2*np.array([np.cos(2*p),np.sin(2*p)])).T)[0]
        bank.append(q2.T)
        start = (p[0]+p[-1]-HALF*np.pi)/2
        end = start+HALF*np.pi
        # Strong time-domain control over the same central 16 orbits.
        use = (p>=start)&(p<end)
        q3 = (use*v**3*np.array([np.cos(3*p),np.sin(3*p)])).T
        q3 -= q2@(q2.T@q3)
        q3 = np.linalg.qr(q3)[0]
        assert abs(q3.T@q2).max()<1e-12
        # Equal phase bins, no true injection parameters used. Pair and
        # triple differences become positive tapers after m=3 demodulation.
        angles = start+(np.arange(HALF*bins)+.5)*np.pi/bins
        loc = np.interp(angles,p,np.arange(N))
        idx = loc.astype(int)
        coeff = np.exp(-3j*angles)
        op = np.zeros((HALF,N),complex)
        row = np.arange(len(idx))//bins
        np.add.at(op,(row,idx),coeff*(1-(loc-idx)))
        np.add.at(op,(row,idx+1),coeff*(loc-idx))
        # Normalize the half-orbit records by one common scale. All noise
        # statistics including interpolation correlations are calibrated.
        op /= np.linalg.norm(op)/np.sqrt(HALF)
        readers.append(np.vstack([q3.T,op.real,op.imag]))
    return np.vstack(bank), readers


def weights():
    # Each candidate acts on eight adjacent half turns before demodulation.
    # Retain exactly four signs of each polarity. The 16 constrained masks
    # misalign one even/odd pair, giving half the ideal alternating response.
    alt = (-1.)**np.arange(8)
    walsh = np.array([[(-1)**((i&j).bit_count()) for i in range(8)] for j in range(1,8)])
    w = np.repeat(alt[None,:],16,axis=0)
    for i in range(16):
        w[i,[2*(i//4), 2*(i%4)+1]] *= -1
    assert np.all(w.sum(axis=1)==0) and np.all(w@alt==4)
    assert (walsh@alt!=0).sum()==1
    # Absorb the odd harmonic sign already present in the complex demodulator.
    w *= alt
    np.testing.assert_allclose(w.mean(axis=0),.5)
    np.testing.assert_allclose(w[[0,5,10,15]].mean(axis=0),.5)
    return walsh*alt, w


WALSH, MASK = weights()
PAIR = unit(np.convolve(np.ones(HALF-1),[1.,1.]))
TRIPLE = unit(np.convolve(np.ones(HALF-2),[1.,2.,1.]))


def score(y, rng, bank, readers):
    n = len(y)
    fitted = np.sum((y@bank.T).reshape(n,-1,2)**2,axis=2).argmax(axis=1)
    out = np.empty((n,2+2*HALF))
    for j in np.unique(fitted):
        idx = np.flatnonzero(fitted==j)
        out[idx] = y[idx]@readers[j].T
    z = out[:,2:2+HALF]+1j*out[:,2+HALF:]
    # Use one mask per record, repeated across four disjoint blocks.
    blocks = z.reshape(n,4,8)
    folded = blocks.sum(axis=1)
    w = WALSH[rng.integers(7,size=n)]
    draws = MASK[rng.integers(16,size=(n,4))]
    det = MASK[[0,5,10,15]].mean(axis=0)
    avg = draws.mean(axis=1)
    raw = z.sum(axis=1)/np.sqrt(HALF)
    balanced = folded@unit(det)/2
    np.testing.assert_allclose(raw,balanced,atol=1e-11)
    channel = lambda signs: (folded*unit(signs)).sum(axis=1)/2
    vals = [np.linalg.norm(out[:,:2],axis=1), raw, z@PAIR, z@TRIPLE,
            channel(w),channel(draws[:,0]),channel(avg),balanced,
            np.median(abs(blocks.sum(axis=2)),axis=1)]
    return np.abs(np.column_stack(vals)), GRID[fitted], np.abs(folded@unit(MASK).T/2)


def batch(seed, n, condition, injection, ops, scorer=score, offset=0):
    # Identical noise, populations, and draws across methods. Null and
    # injected trials can be paired within a split. Calibration never reused.
    rng = np.random.default_rng(seed)
    beta = rng.uniform(.45,.80,size=(n,1))
    phi,v = track(beta)
    phi += rng.uniform(0,2*np.pi,size=(n,1))
    rho2 = 30.
    noise = rng.normal(size=(n,N))
    if condition in ('stress','modulation','bursts'):
        shift = rng.uniform(-.35,.35,size=(n,1))*np.sin(2*np.pi*T)
        if condition != 'bursts':
            phi += shift
        d = T-rng.uniform(.1,.9,size=(n,1))
        glitch = np.cos(2*np.pi*rng.uniform(40,78,size=(n,1))*d)*np.exp(-.5*(d/.012)**2)
        packet = (rng.random((n,1))<.30)*rng.uniform(6,14,(n,1))*unit(glitch)
        if condition != 'modulation':
            noise += packet
    # Initial speed v0 follows Newtonian t_c for q=3.
    v0 = (5*beta/(512*np.pi*(3/16)*L))**.2
    a1,a2,a3 = amplitudes(3,60,v0*v)
    h2 = a2*np.cos(2*phi)
    scale = rho2/np.linalg.norm(h2,axis=1,keepdims=True)
    phase_error = (rng.uniform(0,2*np.pi,(n,1)) if offset=='uniform'
                   else np.deg2rad(offset))
    h3 = scale*a3*np.cos(3*phi+phase_error)
    h1 = scale*a1*np.cos(phi)
    if injection=='q3':
        add = h1+h3
    elif injection=='first_only':
        add = h1
        h3 *= 0.
    else:
        amp = float(injection)
        h3 = amp*unit(h3)
        add = h3
    scores, estimate, draws = scorer(noise+scale*h2+add,rng,*ops)
    err = np.abs(estimate-beta[:,0])
    return scores,err,np.linalg.norm(h3,axis=1),draws


def bootstrap(cal, test, seed):
    """Paired differences to matched. Resample calibration AND test records."""
    rng = np.random.default_rng(seed)
    k = CAL-int(CAL*FAR)-1
    stats = []
    for _ in range(300):
        x = cal[rng.integers(len(cal),size=len(cal))]
        cut = np.partition(x,k,axis=0)[k]
        rate = (test[rng.integers(len(test),size=len(test))]>cut).mean(axis=0)
        stats.append(rate-rate[0])
    return np.quantile(stats,[.025,.975],axis=0)


def run():
    ops = build_bank()
    rows, intervals = [], []
    for j, cond in enumerate(('white','stress')):
        call = lambda seed,inj: batch([seed, j],TEST,cond,inj,ops)
        calibration = np.vstack([call(70001+i,'0')[0] for i in range(CAL//TEST)])
        threshold = np.sort(calibration,axis=0)[-int(CAL*FAR)-1]
        assert np.all((calibration>threshold).sum(axis=0)==int(CAL*FAR))
        for inj in ('0','2','3','4','q3','first_only'):
            parts = [call(s,inj) for s in SEEDS]
            hits = np.stack([r[0]>threshold for r in parts])
            err = np.concatenate([r[1] for r in parts])
            rho = np.concatenate([r[2] for r in parts])
            assert np.array_equal(hits[:,:,1],hits[:,:,7])
            if inj=='q3':
                lo,hi = bootstrap(calibration, np.vstack([r[0] for r in parts]), 642+j)
                draw_rates = (np.vstack([r[3] for r in parts])>threshold[5]).mean(axis=0)
                print('FIXED_DRAWS',cond,draw_rates.tolist())
                intervals.extend(dict(condition=cond,method=method,low=float(lo[i]),high=float(hi[i]))
                                 for i,method in enumerate(METHODS))
            for m,method in enumerate(METHODS):
                byseed = hits[:,:,m].mean(axis=1)
                diff = hits[:,:,m].astype(float)-hits[:,:,0]
                rate = float(byseed.mean())
                rows.append(dict(condition=cond,injection=inj,method=method,
                    threshold=float(threshold[m]),trials=int(diff.size),hits=int(hits[:,:,m].sum()),
                    rate=rate,seed_min=float(min(byseed)),seed_max=float(max(byseed)),
                    delta=float(diff.mean()),paired_se=float(diff.std(ddof=1)/np.sqrt(diff.size)),
                    beta_mae=float(err.mean()),mean_snr3=float(rho.mean())))
    return rows, intervals
