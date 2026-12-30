"""Binary phase control for a particle in a box. No gate times are modeled.

At nominal readout a diagonal mask has signs s_i. Residual timing error
adds phase -x_i z where x_i is energy centered at mid-band, divided by
bandwidth, and z is the phase error across the band, in radians.
F = |sum_i p_i s_i exp(-i x_i z)|^2 is the initial-state return probability.
"""
import numpy as np
from numpy.polynomial import Chebyshev

SIGMA = 0.4
SEEDS = (103, 211, 307, 401, 503)
COUNT = 200


def masks(n):
    """All signs modulo overall inversion. Only for small-instance references."""
    return 1. - 2. * ((np.arange(2**(n-1))[:, None] >> np.arange(n)) & 1)


def kernel(x, sigma):
    """Exact Gaussian average of each pair's relative phase."""
    return np.exp(-0.5 * (sigma * (x[:, None] - x))**2)


def loss(v, k):
    return np.maximum(0., np.sum((v @ k) * v, axis=-1))


def balance(p, x):
    """Greedy weight balancing, then one- or two-sign local improvements.

    Factor the Gaussian kernel as d_i d_j exp(sigma^2 x_i x_j).
    Keeping the first two Taylor terms in the last factor reduces the
    design problem to balancing two signed sums. No enumeration here.
    """
    s = np.ones(len(p))
    diff = 0.
    for i in np.argsort(-p, kind="stable"):
        s[i] = -1. if diff > 0 else 1.
        diff += s[i] * p[i]
    greedy = s.copy()
    u = SIGMA*x
    vectors = (p*np.exp(-0.5*u*u))[:, None] * np.column_stack((np.ones(len(p)), u))
    # Include a zero vector so that flipping one sign is admissible.
    a, b = np.triu_indices(len(p)+1, k=1)
    for _ in range(2*len(p)):
        v = np.vstack((vectors*s[:, None], np.zeros(2)))
        r = v.sum(axis=0)
        cost = np.sum((r - 2*(v[a]+v[b]))**2, axis=1)
        j = cost.argmin()
        if cost[j] >= r@r - 1e-16:
            break
        s[a[j]] *= -1
        if b[j] < len(p):
            s[b[j]] *= -1
    return greedy, s


def passive_e4(p):
    # n^2 gaps 3, 5, 8. cos(k*tau) = T_k(cos(tau)), tau = E1*t/hbar.
    f = Chebyshev([p@p])
    for i in range(3):
        for j in range(i):
            gap = (i+1)**2 - (j+1)**2
            f += 2*p[i]*p[j]*Chebyshev.basis(gap)
    critical = [r.real for r in f.deriv().roots() if abs(r.imag) < 1e-10 and abs(r.real) <= 1]
    return float(f(np.array([-1., 1., *critical])).min())


def run():
    rows = []
    p = np.square([.72, .55, .42])
    p /= p.sum()
    floor = (2*p.max()-1)**2
    passive = passive_e4(p)
    assert 0 < floor < passive < 1
    print("E4", dict(weights=p.tolist(), passive_min=passive, phase_floor=float(floor)))
    print("Mask design sigma", SIGMA, "seeds", SEEDS, "Dirichlet(1) per seed", COUNT)
    for case, weights in [('E4', p[None, :]), ('flat8', np.ones((1, 8))/8)] + [
        (f'random{seed}', np.random.default_rng(seed).dirichlet(np.ones(8), COUNT))
        for seed in SEEDS
    ]:
        n = weights.shape[1]
        x = (np.arange(1, n+1)**2 - 1)/(n*n-1) - .5
        signs = masks(n)
        k = kernel(x, SIGMA)
        greedy, local = np.stack([balance(w, x) for w in weights], axis=1)
        all_v = weights[:, None, :] * signs
        f0 = np.sum(all_v, axis=2)**2
        best = lambda costs: signs[np.argmin(costs, axis=1)]
        designs = dict(greedy=greedy, nominal=best(f0), two_sums=local,
                       oracle=best(loss(all_v, k)))
        if case == 'flat8':
            designs['block'] = np.array([[1]*4+[-1]*4])
            designs['parity'] = np.array([[(-1)**i.bit_count() for i in range(n)]])
        # Independent check using direct complex amplitudes at quadrature nodes.
        z, q = np.polynomial.hermite.hermgauss(24)
        waves = np.exp(-1j*np.sqrt(2)*SIGMA*np.outer(x, z))
        for method, s in designs.items():
            v = weights*s
            nominal = v.sum(axis=1)**2
            design = loss(v, k)
            direct = np.abs(v@waves)**2 @ (q/np.sqrt(np.pi))
            np.testing.assert_allclose(direct, design, atol=1e-14, rtol=1e-12)
            assert np.all(design >= loss(designs['oracle']*weights, k) - 1e-13)
            if case == 'E4':
                np.testing.assert_allclose(nominal, floor, atol=1e-13)
            # Mismatch: iid phase errors per level, with the same RMS
            # endpoint difference as the design model.
            iid = np.exp(-.5*SIGMA**2)
            rows.append(dict(case=case, method=method, count=len(weights),
                             signs=''.join('+' if i>0 else '-' for i in s[0]) if len(s)==1 else 'varies',
                             ideal=float(nominal.mean()), jitter=float(design.mean()),
                             heavy=float(loss(v, kernel(x, 1.)).mean()),
                             independent=float((iid*nominal+(1-iid)*(weights**2).sum(axis=1)).mean()),
                             p95=float(np.quantile(design, .95)),
                             optimal=int(np.sum(design <= loss(designs['oracle']*weights, k)+1e-13))))
    return rows
