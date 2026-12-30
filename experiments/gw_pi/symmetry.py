"""G1: frozen-orbit h+ and the leakage from a changing inspiral envelope.

Nonspinning oscillatory terms from 0802.1249 Eqs. 8.9a,b. For a separate
equal-mass contrast, add only the aligned 1PN spin term of 0810.5336
Eq. 6.6a. No DC memory, higher PN, detector response or spin evolution.
"""
import numpy as np


def amplitudes(q, degrees, v, chi_a=0.):
    """Coefficients of cos(phi), cos(2phi), cos(3phi), common scale omitted."""
    i = np.deg2rad(degrees)
    c, s = np.cos(i), np.sin(i)
    delta = (q-1)/(q+1)
    assert not chi_a or q == 1
    return (v**2*s*(-v*delta*(5+c*c)/8 + v*v*chi_a),
            -v**2*(1+c*c), v**3*s*delta*9*(1+c*c)/8)


def run():
    phi = np.arange(1024)*2*np.pi/1024
    basis = np.cos(np.arange(1,4)[:,None]*phi)
    rows = []
    for q, ia, spin in ([(q, ia, 0.) for q in (1,1.5,2,3,5,10) for ia in (0,30,60,90)]
                        + [(1,60,spin) for spin in (.2,.5,.8)]):
        a = np.array(amplitudes(q, ia, .25, spin))
        h = a@basis
        odd = (h-np.roll(h, len(h)//2))/2
        fraction = float((odd@odd)/(h@h))
        np.testing.assert_allclose(fraction, (a[0]**2+a[2]**2)/(a@a), atol=1e-14)
        rows.append(dict(q=q, inclination=ia, spin_contrast=spin, speed=.25,
                         h3_over_h2=float(abs(a[2]/a[1])), odd_fraction=fraction))
    return rows


def leakage():
    """G2 noiseless local reconstruction. Exact phase used except fixed_lag.

    Newtonian inspiral, u=t/T, beta=T/t_c, L initial orbital frequency times T.
    Compare methods on the very same central samples, away from both ends.
    """
    rows = []
    u = np.linspace(.05,.95,8192)
    for beta in (.45,.65,.8):
        L = 16
        phi = lambda t: 2*np.pi*L*8/(5*beta)*(1-(1-beta*t)**(5/8))
        inverse = lambda f: (1-(1-f*5*beta/(2*np.pi*L*8))**(8/5))/beta
        v = lambda t: .22*(1-beta*t)**(-1/8)
        h2 = lambda t: v(t)**2*np.cos(2*phi(t))
        h3 = lambda t: v(t)**3*np.cos(3*phi(t))
        prev, nxt = inverse(phi(u)-np.pi), inverse(phi(u)+np.pi)
        assert prev.min()>0 and nxt.max()<1
        np.testing.assert_allclose(phi(nxt)-phi(u),np.pi,atol=1e-12)
        for name, f in [('fixed_lag',lambda h:(h(u)-h(u+.5/L))/2),
                        ('pair',lambda h:(h(u)-h(nxt))/2),
                        ('triple',lambda h:(2*h(u)-h(prev)-h(nxt))/4),
                        ('envelope_pair',lambda h:(h(u)-h(nxt)*(v(u)/v(nxt))**2)/2)]:
            rows.append(dict(beta=beta,method=name,
                             leak=float(np.linalg.norm(f(h2))/np.linalg.norm(h2(u))),
                             distortion=float(np.linalg.norm(f(h3)-h3(u))/np.linalg.norm(h3(u)))))
    return rows
