"""Randomize after preparation. Every payoff averages over timing noise.

The risk is the probability of projecting back onto the actual prepared
state. The objective only asks to reject that state, not to prepare a
specific pure target. The design game contains all 70 high/low assignments.
"""
import numpy as np
from masks import SIGMA, kernel, masks


def minimax(f):
    """Solve max 1'x subject to F x <= 1, x>=0. Normalize primal and dual.

    Small positive matrix games only. Independently certify the answer
    with the two mixed-strategy inequalities on the original payoff table.
    """
    m, n = f.shape
    tab = np.zeros((m+1, n+m+1))
    tab[:m, :n] = f/f.max()
    tab[:m, n:-1] = np.eye(m)
    tab[:m, -1] = 1.
    tab[m, :n] = -1.
    basis = np.arange(n, n+m)
    for _ in range(5000):
        enter = np.flatnonzero(tab[m, :-1] < -1e-10)
        if not len(enter):
            break
        j = enter[0]
        rows = np.flatnonzero(tab[:m, j] > 1e-10)
        ratios = tab[rows, -1]/tab[rows, j]
        tied = rows[ratios <= ratios.min()+1e-12]
        i = tied[basis[tied].argmin()]
        pivot = tab[i]/tab[i, j]
        tab -= tab[:, j, None]*pivot
        tab[i] = pivot
        basis[i] = j
    primal = np.zeros(n+m)
    primal[basis] = tab[:m, -1]
    x = np.maximum(primal[:n], 0.)
    y = np.maximum(tab[m, n:-1], 0.)
    x, y = x/x.sum(), y/y.sum()
    gap = (f@x).max() - (y@f).min()
    assert -1e-13 <= gap <= 1e-9, gap
    return x, y, float(gap)


def sphere_worst(matrix, a):
    """Bound and attain the largest p'Mp for arbitrary relative RMS a.

    p = flat + U z, U spans the zero-sum subspace. At a <= 0.3 every
    direction stays positive. Completing the square gives an upper bound
    c + lambda*r^2 + b'(lambda I-B)^-1 b for lambda > max eig(B).
    """
    u = np.linalg.qr(np.eye(8)[:, 1:] - np.eye(8)[:, [0]])[0]
    flat = np.ones(8)/8
    c = flat@matrix@flat
    if not a:
        return float(c)
    r = a/np.sqrt(8)
    d, q = np.linalg.eigh(u.T@matrix@u)
    b = q.T@u.T@matrix@flat
    lo, hi = d[-1]+1e-12, d[-1]+2.
    for _ in range(65):
        mid = (lo+hi)/2
        if np.linalg.norm(b/(mid-d)) > r:
            lo = mid
        else:
            hi = mid
    z = b/(hi-d)
    upper = c+hi*r*r+b@z
    # Also covers a flat linear term on the leading eigenspace.
    z[-1] = np.copysign(np.sqrt(max(0., r*r-z[:-1]@z[:-1])), b[-1])
    p = flat + u@q@z
    assert min(p)>0 and abs(np.linalg.norm(p-flat)-r)<1e-9
    attained = p@matrix@p
    assert abs(upper-attained)<1e-9
    return float(attained)


def run():
    s = masks(8)
    s = s[s.sum(axis=1)==0]
    errors = np.vstack((s, -s))
    walsh = np.array([[(-1)**((i&j).bit_count()) for i in range(8)] for j in range(1,8)])
    chosen = (abs(s@walsh.T)==8).any(axis=1)
    assert chosen.sum()==7
    parity = abs(s@walsh[-1])==8
    x = (np.arange(1,9)**2-1)/63 - .5
    iid = np.exp(-SIGMA**2/2)
    rows = []
    for model, k in [('shared',kernel(x,SIGMA)), ('independent',iid+(1-iid)*np.eye(8))]:
        for a in (0., .01, .025, .05, .1, .2, .3):
            p = (1+a*errors)/8
            v = p[:,None,:]*s
            f = ((v@k)*v).sum(axis=-1)
            fixed = np.eye(35)[f.max(axis=0).argmin()]
            mix, dual, gap = minimax(f)
            uniform = np.full(35,1/35)
            closed = (8*(p*p).sum(axis=1)-((p@k)*p).sum(axis=1))/7
            np.testing.assert_allclose(f@uniform,closed,atol=1e-14)
            np.testing.assert_allclose(f@(chosen/7),closed,atol=1e-14)
            if a == .1 and model == 'shared':
                print("MIX", [( ''.join('+' if i>0 else '-' for i in mask), float(w))
                              for mask,w in zip(s,mix) if w>1e-10])
                print("DUAL",dual.tolist())
            order = f.argsort(axis=1)
            for name,w in [('parity',parity.astype(float)),('fixed',fixed),('seven',chosen/7),
                           ('uniform',uniform),('minimax',mix)]:
                # Risk conditional on drawn mask, after averaging phase noise.
                idx = (w[order].cumsum(axis=1)>=.95-1e-12).argmax(axis=1)
                tail = f[np.arange(len(p)),order[np.arange(len(p)),idx]]
                matrix = k * (s.T@(w[:,None]*s))
                worst = float(max(f@w))
                continuous = sphere_worst(matrix,a)
                revealed = float(f.max(axis=0)@w)
                assert min(revealed,continuous) >= worst-1e-10
                assert worst >= max(f@mix)-1e-9
                rows.append(dict(model=model,rms=a,method=name,worst=worst,
                                 average=float((f@w).mean()),revealed=revealed,
                                 continuous=continuous,tail95=float(tail.max()),
                                 support=int(sum(w>1e-10)),certificate_gap=gap))
    return rows
