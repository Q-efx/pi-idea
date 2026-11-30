"""K2.sa2 shared routines: Epstein zeta functions (Ewald/theta and Chowla-Selberg),
zeta-regularised zero-point energies of rectangular PEC boxes, and the 1D massive
Casimir term used for the piston.  Units: hbar = c = 1 unless stated.

Notation
  Lambda = {(a m1, b m2, c m3)}  (direct lattice of box sides, m in Z^d)
  Z_Lambda(s) = sum'_{m} |(a m1, ...)|^{-s}       (Epstein zeta, prime = m != 0)
  K-lattice of a box: k = pi (n1/a, n2/b, n3/c), n in Z^d.
  Zeta-regularised sum'_{n in Z^d} |k_n|  =  Z_K(-1)
      = -Gamma((d+1)/2) * (a b c ...) * Z_Lambda(d+1) / (2 pi^((d+1)/2))
  (functional equation of the Epstein zeta function; ESTABLISHED, e.g. Elizalde,
   "Ten physical applications of spectral zeta functions" -- to verify edition).
"""
import mpmath as mp

mp.mp.dps = 30


def theta3(u):
    """theta(u) = sum_{n in Z} exp(-pi n^2 u), u > 0, using Jacobi's u -> 1/u when u < 1."""
    u = mp.mpf(u)
    if u < 1:
        return theta3(1 / u) / mp.sqrt(u)
    q = mp.e**(-mp.pi * u)
    s, n = mp.mpf(1), 1
    while True:
        t = 2 * q**(n * n)
        s += t
        if t < mp.mpf(10)**(-mp.mp.dps - 5):
            return s
        n += 1


def epstein_ewald(sides, s):
    """Z_Lambda(s) for Lambda = {(a m1, b m2, ...)} by the Ewald/theta split at t = 1.

    pi^{-s/2} Gamma(s/2) Z(s) = int_1^inf t^{s/2-1} (Theta(t)-1) dt
        + (1/v) int_1^inf t^{(d-s)/2-1} (Theta*(t)-1) dt + 2/(v (s-d)) - 2/s,
    Theta(t) = prod_i theta(a_i^2 t),  Theta*(t) = prod_i theta(t / a_i^2),  v = prod a_i.
    """
    sides = [mp.mpf(x) for x in sides]
    d = len(sides)
    v = mp.fprod(sides)
    s = mp.mpf(s)

    def Th(t):
        return mp.fprod(theta3(a * a * t) for a in sides) - 1

    def Ths(t):
        return mp.fprod(theta3(t / (a * a)) for a in sides) - 1

    amin = min(sides)
    amax = max(sides)
    # breakpoints so that quad resolves the slow exp(-pi a_min^2 t) / exp(-pi t/a_max^2) tails
    bp1 = [1] + [mp.mpf(k) / (amin * amin) for k in (1, 4, 16, 64) if k / (amin * amin) > 1] + [mp.inf]
    bp2 = [1] + [mp.mpf(k) * amax * amax for k in (1, 4, 16, 64) if k * amax * amax > 1] + [mp.inf]
    I1 = mp.quad(lambda t: t**(s / 2 - 1) * Th(t), sorted(set(bp1), key=lambda x: float(x)))
    I2 = mp.quad(lambda t: t**((d - s) / 2 - 1) * Ths(t), sorted(set(bp2), key=lambda x: float(x)))
    lam = I1 + I2 / v + 2 / (v * (s - d)) - 2 / s
    return lam * mp.pi**(s / 2) / mp.gamma(s / 2)


def epstein_cube_chowla_selberg(nmax=12):
    """Z_3(4) = sum'_{n in Z^3} |n|^{-4} by the Chowla-Selberg (Bessel-K) formula.

    With E_d(s) = sum' (n.n)^{-s}  (here s = 2):
    E_3(s) = 2 zeta(2s) + sqrt(pi) Gamma(s-1/2)/Gamma(s) E_2(s-1/2)
             + 4 pi^s/Gamma(s) sum'_{u in Z^2} sum_{p>=1} (p/|u|)^{s-1/2} K_{s-1/2}(2 pi p |u|),
    E_2(s) = 4 zeta(s) beta(s)  (beta = Dirichlet beta; ESTABLISHED, Hardy/Zucker -- to verify).
    """
    s = mp.mpf(2)
    beta = lambda z: mp.dirichlet(z, [0, 1, 0, -1])
    E2 = 4 * mp.zeta(s - mp.mpf(1) / 2) * beta(s - mp.mpf(1) / 2)
    tot = 2 * mp.zeta(2 * s) + mp.sqrt(mp.pi) * mp.gamma(s - mp.mpf(1) / 2) / mp.gamma(s) * E2
    bes = mp.mpf(0)
    for u1 in range(-nmax, nmax + 1):
        for u2 in range(-nmax, nmax + 1):
            if u1 == 0 and u2 == 0:
                continue
            r = mp.sqrt(u1 * u1 + u2 * u2)
            if r > nmax:
                continue
            p = 1
            while True:
                z = 2 * mp.pi * p * r
                if z > 120:
                    break
                bes += (p / r)**(s - mp.mpf(1) / 2) * mp.besselk(s - mp.mpf(1) / 2, z)
                p += 1
    tot += 4 * mp.pi**s / mp.gamma(s) * bes
    return tot


def zeta_sum_k(sides):
    """Zeta-regularised sum'_{n in Z^d} |k_n|, k_n = pi (n_i / a_i)."""
    d = len(sides)
    v = mp.fprod([mp.mpf(x) for x in sides])
    Z = epstein_ewald(sides, d + 1)
    return -mp.gamma(mp.mpf(d + 1) / 2) * v * Z / (2 * mp.pi**(mp.mpf(d + 1) / 2))


def E_em_box(a, b, c):
    """Zeta-regularised (= cutoff finite part) EM zero-point energy inside a PEC box [hbar c].

    Mode weights w(n) (n_i >= 0): 2 if all n_i > 0, 1 if exactly one n_i = 0, else 0
    =>  sum_{n>=0} w g = (1/4) sum_{Z^3} g - (1/4) sum_{axes} sum_{n in Z, n!=0} g.
    """
    F3 = zeta_sum_k([a, b, c])
    F1 = sum(zeta_sum_k([x]) for x in (a, b, c))
    return (F3 - F1) / 8


def E_dirichlet_box(a, b, c):
    """Zeta-regularised zero-point energy of a scalar field, Dirichlet walls, box a x b x c [hbar c].

    sum_{n_i >= 1} = (1/8)[sum_{Z^3} - sum_{3 planes} + sum_{3 axes}]  (inclusion-exclusion).
    """
    F3 = zeta_sum_k([a, b, c])
    F2 = zeta_sum_k([a, b]) + zeta_sum_k([b, c]) + zeta_sum_k([a, c])
    F1 = zeta_sum_k([a]) + zeta_sum_k([b]) + zeta_sum_k([c])
    return (F3 - F2 + F1) / 16


def E_em_box_lukosz(a, b, c):
    """Same as E_em_box written out: -(abc/16 pi^2) Z_Lambda(4) + (pi/48)(1/a+1/b+1/c)."""
    a, b, c = (mp.mpf(x) for x in (a, b, c))
    return -(a * b * c) / (16 * mp.pi**2) * epstein_ewald([a, b, c], 4) + mp.pi / 48 * (1 / a + 1 / b + 1 / c)
