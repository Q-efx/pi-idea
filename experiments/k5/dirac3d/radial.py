"""Semi-analytic radial form of the packet psi(k) = phi(k) u(k, up), phi = exp(-k^2 sigma^2).

In position space (derivation in NOTES.md)
    psi(x) = ( f(r) chi_up ,  i (sigma . rhat) g(r) chi_up ),
    f(r) = c int k^2 n(k) phi(k) j0(kr) dk,     g(r) = c int k^3 n(k) phi(k)/(E+1) j1(kr) dk,
    c = (2 pi)^(-3/2) 4 pi,  n = sqrt((E+1)/(2E)).
H psi has the same form with an extra factor E in the k-integrands (f_E, g_E).
Pointwise, with s = sin(theta) (theta measured from the spin axis z):
    rho = f^2 + g^2   (spherically symmetric!)          eps = f f_E + g g_E
    j        = 2 f g s  phi_hat                         (purely azimuthal)
    j_conv   = -g^2/r s phi_hat
    j_spin   = 1/2 [ -(f^2+g^2)' - 2 g^2/r ] s phi_hat
    j_pol    = [ 2 f g + 2 g^2/r + (f^2+g^2)'/2 ] s phi_hat
    P_can    = g^2/r s phi_hat
    P_spin   = 1/4 [ -(f^2-g^2)' + 2 g^2/r ] s phi_hat
    P (Belinfante) = [ 3/2 g^2/r - (f^2-g^2)'/4 ] s phi_hat
so the charge/energy velocity-field ratio (j/rho)/(P/eps) depends on r only.
Units hbar = m = c = e = 1.
"""
import numpy as np
from scipy.special import spherical_jn


def radial_fields(sigma, nk=2400, nr=2400, rmax=None, mass=1.0):
    """mass = 1 (electron, the default) or mass = 0 (massless limit, lengths then in units of sigma)."""
    kmax = 7.0 / sigma                                 # phi(kmax) = e^-49
    rmax = rmax or (max(10.0 * sigma, 30.0) if mass > 0 else 40.0 * sigma)
    xk, wk = np.polynomial.legendre.leggauss(nk)
    k = 0.5 * kmax * (xk + 1)
    wk = 0.5 * kmax * wk
    xr, wr = np.polynomial.legendre.leggauss(nr)
    r = 0.5 * rmax * (xr + 1)
    wr = 0.5 * rmax * wr
    E = np.sqrt(mass**2 + k**2)
    n = np.sqrt((E + mass) / (2 * E))
    phi = np.exp(-k**2 * sigma**2)
    c = 4 * np.pi / (2 * np.pi) ** 1.5
    A = c * wk * k**2 * n * phi                        # upper
    B = c * wk * k**3 * n * phi / (E + mass)           # lower
    kr = np.outer(r, k)
    j0 = spherical_jn(0, kr)
    j1 = spherical_jn(1, kr)
    j0p = spherical_jn(0, kr, derivative=True)
    j1p = spherical_jn(1, kr, derivative=True)
    f, g = j0 @ A, j1 @ B
    fE, gE = j0 @ (A * E), j1 @ (B * E)
    fp, gp = j0p @ (A * k), j1p @ (B * k)              # radial derivatives
    del kr, j0, j1, j0p, j1p
    norm = 4 * np.pi * np.sum(wr * r**2 * (f**2 + g**2))
    s = 1 / np.sqrt(norm)
    f, g, fE, gE, fp, gp = (s * v for v in (f, g, fE, gE, fp, gp))
    return dict(r=r, wr=wr, f=f, g=g, fE=fE, gE=gE, fp=fp, gp=gp, norm_raw=norm, sigma=sigma)


def radial_observables(F):
    r, wr, f, g, fE, gE, fp, gp = (F[k] for k in ("r", "wr", "f", "g", "fE", "gE", "fp", "gp"))
    rho = f**2 + g**2
    rhop = 2 * (f * fp + g * gp)
    dp = 2 * (f * fp - g * gp)                          # (f^2 - g^2)'
    eps = f * fE + g * gE
    jt = 2 * f * g                                      # j_phi / sin(theta)
    jconv = -g**2 / r
    jspin = 0.5 * (-rhop - 2 * g**2 / r)
    jpol = jt - jconv - jspin
    Pt = 1.5 * g**2 / r - 0.25 * dp                     # P_phi / sin(theta)
    Pcan = g**2 / r
    I = lambda h: 4 * np.pi * np.sum(wr * r**2 * h)    # noqa: E731  int h(r) d^3x
    ang = 2.0 / 3.0                                     # <sin^2 theta> over the sphere
    out = dict(
        norm=I(rho), H=I(eps), w_low=I(g**2),
        mu=0.5 * ang * I(r * jt), mu_conv=0.5 * ang * I(r * jconv),
        mu_spin=0.5 * ang * I(r * jspin), mu_pol=0.5 * ang * I(r * jpol),
        Jz=ang * I(r * Pt), Lz=ang * I(r * Pcan),
        r=I(r * rho), r_perp=np.pi / 4 * I(r * rho),
        Sz=I(f**2) - I(g**2) / 3.0, bSz=I(f**2) + I(g**2) / 3.0,
    )
    prof = dict(r=r, rho=rho, eps=eps, jt=jt, Pt=Pt, jconv=jconv, jspin=jspin, jpol=jpol,
                Omega_q=jt / (rho * r), Omega_E=Pt / (eps * r), ratio=(jt / rho) / (Pt / eps))
    return out, prof
