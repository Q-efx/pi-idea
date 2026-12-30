"""Stress test fixed masks. All groups have the same relative RMS weight error.

The prepared state is the reference for the return test. Its populations are
unknown to each fixed mask. The oracle is told them before choosing signs.
"""
import numpy as np

from masks import kernel, masks, SIGMA


def run():
    levels = np.arange(1, 9)
    e = levels**2
    x = (e-1)/63 - .5
    all_signs = masks(len(x))
    signs = all_signs[all_signs.sum(axis=1) == 0]
    parity = np.array([1,-1,-1,1,-1,1,1,-1])
    assert len(signs) == 35 and (parity@e == 0) and (parity@(e**2) != 0)
    zero_slope = signs[signs@e == 0]
    print("MOMENT", zero_slope.tolist(), "signed n^4 sum", int(parity@(e**2)))
    def index(pattern):
        return int(np.flatnonzero(abs(signs@pattern)==8).item())
    target = index(parity)
    block = index([1]*4+[-1]*4)
    alt = index([1,-1]*4)
    # Exact ensemble of all permutations of four high and four low populations.
    errors = np.vstack((signs, -signs))
    slope = (x - x.mean()) / x.std()
    scenarios = dict(tilt=np.stack([slope, -slope]), shuffled=errors,
                     aligned=np.stack([parity, -parity]))
    # Equal end-to-end phase difference variance under the two noise models.
    iid = np.exp(-SIGMA**2/2)
    kernels = dict(shared=kernel(x, SIGMA), independent=iid+(1-iid)*np.eye(8))
    rows = []
    for model, k in kernels.items():
        for scenario, u in scenarios.items():
            for a in (0., .01, .025, .05, .1, .2, .3):
                p = (1 + a*u)/8
                assert np.min(p) > 0
                np.testing.assert_allclose(p.sum(axis=1), 1.)
                np.testing.assert_allclose(np.mean((8*p-1)**2, axis=1), a*a, atol=1e-14)
                v = p[:, None, :]*signs
                f = ((v@k)*v).sum(axis=-1)
                assert np.all((0 <= f) & (f <= 1))
                mean = f.mean(axis=0)
                if scenario == 'shuffled':
                    # E[u_i u_j]=-1/7 off-diagonal since sum u_i=0.
                    flat = ((signs@k)*signs).sum(axis=1)/64
                    exact = (1-a*a/7)*flat + a*a/7
                    np.testing.assert_allclose(mean, exact, atol=1e-14, rtol=1e-12)
                if model == 'independent' and scenario == 'shuffled':
                    assert np.ptp(mean) < 1e-13
                best_sign = signs[mean.argmin()]
                rows.append(dict(model=model, scenario=scenario, rms=a, samples=len(p),
                                 parity=float(mean[target]), alternating=float(mean[alt]),
                                 block=float(mean[block]), median_mask=float(np.median(mean)),
                                 best_fixed=float(min(mean)), oracle_balanced=float(f.min(axis=1).mean()),
                                 best_sign=''.join('+' if i>0 else '-' for i in best_sign),
                                 rank=int(1+np.sum(mean < mean[target]-1e-13)),
                                 ties=int(np.sum(abs(mean-mean[target]) <= 1e-13))))
    return rows
