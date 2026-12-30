"""G2/G6 follow-up. Preserve coherent phase while limiting brief outliers.

Single prespecified clip radii. All pairings reduce to the same coherent
sum before clipping. Use both parity-blind and opposite-parity controls.
"""
import numpy as np
import detect as d

SEEDS = (9107, 9199, 9311, 9451)
METHODS = ('matched','time_clip','plain','single_clip','adjacent','same_parity',
           'random_pairs','balanced_pairs','all_pairs','all_unrestricted',
           'locked','locked_clip','joint','joint_clip','full_locked','full_locked_clip','full_joint','full_joint_clip','free_third')


def clip(z):
    # Circular Gaussian phasor with E|z|^2=1 exceeds this in ~5% of draws.
    return z/np.maximum(1.,np.abs(z)/np.sqrt(3.))


def score(y,rng,bank,readers):
    n = len(y)
    fit = np.sum((y@bank.T).reshape(n,-1,2)**2,axis=2).argmax(axis=1)
    out = np.empty((n,2+2*d.HALF))
    timed = np.empty((n,2))
    locked = np.empty((n,9))
    for j in np.unique(fit):
        idx = np.flatnonzero(fit==j)
        q = bank[2*j:2*j+2]
        residual = y[idx]-(y[idx]@q.T)@q
        out[idx] = residual@readers[j].T
        timed[idx] = np.clip(residual,-2.,2.)@readers[j][:2].T
        # h2 = -A*cos(2*phase+2*offset). Infer offset modulo pi from
        # the data alone. Absolute projection removes the common odd sign.
        p,v = d.track(d.GRID[j])
        h2 = v**2*np.array([-np.cos(2*p),np.sin(2*p)])
        a,b = np.linalg.pinv(h2.T)@y[idx].T
        offset = .5*np.arctan2(b,a)
        theta = p+offset[:,None]
        gate = np.abs(p-(p[0]+p[-1])/2) < d.HALF*np.pi/2
        # Full-window third harmonic with both phase quadratures.
        basis = v**3*np.array([np.cos(3*p),np.sin(3*p)])
        orth = np.linalg.qr((basis-(basis@q.T)@q).T)[0]
        locked[idx,8] = np.linalg.norm(residual@orth,axis=1)
        third = np.cos(3*theta)
        for col,wave in [(0,third),(2,third-5.25/11.25*np.cos(theta))]:
            temp = wave*(gate*v**3)
            # Same fitted phase and projection, using the whole injection.
            full = wave*v**3
            full = d.unit(full-(full@q.T)@q)
            locked[idx,col+4] = (full*residual).sum(axis=1)
            locked[idx,col+5] = (full*np.clip(residual,-2.,2.)).sum(axis=1)
            temp = d.unit(temp-(temp@q.T)@q)
            locked[idx,col] = (temp*residual).sum(axis=1)
            locked[idx,col+1] = (temp*np.clip(residual,-2.,2.)).sum(axis=1)
    z = out[:,2:2+d.HALF]+1j*out[:,2+d.HALF:]
    plain = z.mean(axis=1)
    even,odd = z[:,::2], z[:,1::2]
    cross = (even[:,:,None]+odd[:,None,:])/np.sqrt(2)
    np.testing.assert_allclose(cross.mean(axis=(1,2))/np.sqrt(2),plain,atol=1e-12)
    bounded = clip(cross)
    i = np.arange(16)
    adjacent = bounded[:,i,i].mean(axis=1)
    same = clip((z[:,0::4]+z[:,2::4])/np.sqrt(2)).mean(axis=1)/2
    same += clip((z[:,1::4]+z[:,3::4])/np.sqrt(2)).mean(axis=1)/2
    # Four complete matchings, each using every half-orbit exactly once.
    perm = rng.random((n,4,16)).argsort(axis=-1)
    rand = bounded[np.arange(n)[:,None,None],i,perm].mean(axis=(1,2))
    cyclic = bounded[:,i,(i+np.array([0,4,8,12])[:,None])%16].mean(axis=(1,2))
    a,b = np.triu_indices(32,k=1)
    unrestricted = clip((z[:,a]+z[:,b])/np.sqrt(2)).mean(axis=1)
    vals = [np.linalg.norm(out[:,:2],axis=1),np.linalg.norm(timed,axis=1),plain,
            clip(z).mean(axis=1),adjacent,same,rand,cyclic,bounded.mean(axis=(1,2)),unrestricted]
    return np.abs(np.column_stack(vals+[locked])),d.GRID[fit],None


def run(progress):
    ops = d.build_bank()
    rows = []
    for j,cond in enumerate(('white','modulation','bursts','stress')):
        # Same pseudo-random records in all four ablations. The imposed
        # phase distortion and the burst are switched on independently.
        def records(seeds,inj):
            return np.vstack([d.batch(s,d.TEST,cond,inj,ops,score)[0] for s in seeds])
        cal = records(range(92001,92001+d.CAL//d.TEST),'0')
        null, test = records(SEEDS,'0'), records(SEEDS,'q3')
        first = records(SEEDS,'first_only')
        third = records(SEEDS,'3')
        cut = np.sort(cal,axis=0)[-int(d.CAL*d.FAR)-1]
        if not j:
            white = cut.copy()
        lo,hi = d.bootstrap(cal,test,391+j)
        lo3,hi3 = d.bootstrap(cal,third,491+j)
        # Paired contrasts against clipping each demodulated half orbit.
        order = [3]+[m for m in range(len(METHODS)) if m!=3]
        lo2,hi2 = d.bootstrap(cal[:,order],test[:,order],391+j)
        for i,name in enumerate(METHODS):
            r = test[:,i]>cut[i]
            f = null[:,i]>cut[i]
            n = order.index(i)
            rows.append(dict(condition=cond,method=name,threshold=float(cut[i]),
                trials=len(r),hits=int(r.sum()),false=int(f.sum()),rate=float(r.mean()),
                false_alarm=float(f.mean()),white_false=float(np.mean(null[:,i]>white[i])),
                first_only=float(np.mean(first[:,i]>cut[i])),third_only=float(np.mean(third[:,i]>cut[i])),
                third_low=float(lo3[i]),third_high=float(hi3[i]),
                delta=float(r.mean()-np.mean(test[:,0]>cut[0])),low=float(lo[i]),high=float(hi[i]),
                vs_single=float(r.mean()-np.mean(test[:,3]>cut[3])),
                single_low=float(lo2[n]),single_high=float(hi2[n])))
        progress.step(j+1)
    return rows
