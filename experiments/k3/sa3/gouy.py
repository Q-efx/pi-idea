"""K3.sa3 Task A: the Gouy phase = the Maslov pi you can see.

Paraxial optics is a free Schroedinger equation. With E = u(x, z) e^{i(kz - wt)}:
    2ik du/dz = -lap_perp u + k^2 g^2 x^2 u        (GRIN term only in part A2)
  <=>  i du/dz = -(1/2k) lap_perp u + (k g^2/2) x^2 u
Schroedinger (hbar = 1 inside the braces):  i dpsi/dt = -(hbar/2m) lap psi + (m w^2/2 hbar) x^2 psi
Map:  t <-> z,  hbar/m <-> 1/k,  w <-> g.
Dimensions: k [1/m], g [1/m], z [m]; g z and k x^2/z are pure numbers.

Phase reference throughout: the plane wave e^{ikz} of the SAME k (on-axis index in A2).
Since E = u e^{ikz}, the phase of the beam relative to that plane wave is arg u.

A1  free space, 1 and 2 transverse dims: Gaussian, Hermite-Gauss HG_m (1D), HG_mn (2D),
    and two non-Gaussian profiles (two-hump 1D, super-Gaussian 2D), all specified at the
    focus z = 0 with flat phase, back-propagated to z = -Z, then marched to z = +Z.
    Independent check for large Z: Fresnel-integral quadrature of the on-axis field.
A2  graded index (parabolic) medium: eigenmodes, a mismatched beam (Gouy staircase),
    arbitrary beams: u(Z_p) = (-1)^d u(0) and u(Z_p/2) = e^{-i pi d/2} u(-x).

Units: w0 = 1 (or the GRIN mode waist), k = 2 => z_R = k w0^2/2 = 1. The paraxial equation
is scale invariant (x/w0, z/z_R), so the results are universal.
"""
import os
import sys
from pathlib import Path

import numpy as np
from numpy.fft import fft, ifft, fft2, ifft2, fftfreq
from scipy import integrate
from scipy.special import eval_hermite

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import style, save, SERIES, INK2  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


K = 2.0          # wavenumber; with w0 = 1 -> z_R = 1
W0 = 1.0
ZR = K * W0**2 / 2


# ---------------------------------------------------------------- propagators
def march_1d(u0, x, zs, probe=None):
    """Free paraxial propagation (split-step with V = 0: each Fourier step is exact) from
    zs[0] through all zs. Returns [probe(u, z) for z in zs] (or the last field if no probe)."""
    kx = 2 * np.pi * fftfreq(x.size, x[1] - x[0])
    u = u0.copy()
    out = [probe(u, zs[0])] if probe else None
    for z0, z1 in zip(zs[:-1], zs[1:]):
        u = ifft(fft(u) * np.exp(-1j * kx**2 * (z1 - z0) / (2 * K)))
        if probe:
            out.append(probe(u, z1))
    return out if probe else u


def free_2d(u, kx2, dz):
    return ifft2(fft2(u) * np.exp(-1j * kx2 * dz / (2 * K)))


def unwrap_from_zero(z, phi):
    """unwrap and shift so that phi(z=0) = 0 (z must contain 0)."""
    ph = np.unwrap(phi)
    i0 = int(np.argmin(np.abs(z)))
    return ph - ph[i0]


def hg1(m, x, w=1.0):
    """1D Hermite-Gauss profile at the focus (flat phase)."""
    return eval_hermite(m, np.sqrt(2) * x / w) * np.exp(-x**2 / w**2)


def zgrid(Z, n, extra=()):
    s = np.linspace(-np.arcsinh(Z), np.arcsinh(Z), n)
    z = np.sinh(s)
    z = np.concatenate([z, [0.0], list(extra), [-e for e in extra]])
    return np.unique(np.round(z, 12))


# ======================================================================= A1, 1D
def a1_1d():
    p("=" * 78)
    p("A1  free-space Gouy phase, 1 transverse dimension (line focus)")
    p("    reference: plane wave e^{ikz} of the same k; reported: arg u(z) - arg u(0)")
    p("=" * 78)
    N, L = 2**15, 2048.0
    x = np.linspace(-L, L, N, endpoint=False)
    Z = 200.0
    zs = zgrid(Z, 401, extra=(25.0, 50.0, 100.0, 200.0))
    res = {}

    # Gaussian: on-axis phase
    u0 = np.exp(-x**2 / W0**2).astype(complex)
    i0 = N // 2
    back = march_1d(u0, x, [0.0, zs[0]])
    ax_ = march_1d(back, x, zs, probe=lambda u, z: u[i0])
    ph = unwrap_from_zero(zs, np.angle(ax_))
    pred = -0.5 * np.arctan(zs / ZR)
    err = np.max(np.abs(ph - pred))
    tot = ph[-1] - ph[0]
    p(f"  Gaussian 1D: max|num - (-1/2 arctan(z/zR))| over z in [-{Z:.0f},{Z:.0f}] zR = {err:.2e} rad")
    p(f"     total phase change  z=-{Z:.0f}zR -> +{Z:.0f}zR : {tot / np.pi:+.6f} pi "
      f"(formula {-np.arctan(Z) / np.pi:+.6f} pi; Z->inf limit -0.5 pi)")
    res["g1"] = (zs, ph)

    # Hermite-Gauss HG_m via projection onto the no-Gouy reference mode
    p("  Hermite-Gauss HG_m (1D): phase of <f_m(z)|u(z)>, f_m = H_m(sqrt2 x/w) e^{-x^2/w^2 + ikx^2/2R}")
    p("    (f_m = same mode WITHOUT any Gouy factor; R(z) = z + zR^2/z, w = w0 sqrt(1+z^2/zR^2))")
    hgres = {}
    for m in range(5):
        u0 = hg1(m, x).astype(complex)
        back = march_1d(u0, x, [0.0, zs[0]])

        def proj(u, z, m=m):
            w = W0 * np.sqrt(1 + (z / ZR)**2)
            curv = 0.0 if z == 0 else K * x**2 / (2 * (z + ZR**2 / z))
            f = hg1(m, x, w) * np.exp(1j * curv)
            return np.angle(np.sum(np.conj(f) * u))
        phm = unwrap_from_zero(zs, np.array(march_1d(back, x, zs, probe=proj)))
        predm = -(m + 0.5) * np.arctan(zs / ZR)
        errm = np.max(np.abs(phm - predm))
        totm = phm[-1] - phm[0]
        p(f"    m={m}: max err vs -(m+1/2)arctan = {errm:.2e} rad;  total(+-{Z:.0f}zR) = {totm / np.pi:+.6f} pi;"
          f"  /(m+1/2) = {totm / np.pi / (m + 0.5):+.6f} pi  (formula {-2 * np.arctan(Z) / np.pi:+.6f})")
        hgres[m] = (zs, phm)
    res["hg"] = hgres
    p("    => offset 1/2 per transverse dimension: HG_m picks up -(m+1/2)pi through a line focus.")
    p("       Relative phase between HG_m and HG_0 is -m pi: (-1)^m = parity x -> -x (image inversion).")

    # non-Gaussian profile: two humps (flat phase at focus)
    a = 1.5
    prof = lambda xx: np.exp(-(xx - a)**2) + np.exp(-(xx + a)**2)  # noqa: E731
    u0 = prof(x).astype(complex)
    back = march_1d(u0, x, [0.0, zs[0]])
    axv = np.array(march_1d(back, x, zs, probe=lambda u, z: u[i0]))
    ph2 = unwrap_from_zero(zs, np.angle(axv))
    amin = np.min(np.abs(axv) / np.abs(axv[np.argmin(np.abs(zs))]) * np.sqrt(1 + zs**2))
    p(f"  two-hump profile e^-(x-1.5)^2 + e^-(x+1.5)^2 (1D, flat phase at focus):")
    p(f"    min of |u(0,z)|*sqrt(1+z^2)/|u(0,0)| = {amin:.3f} (no on-axis zero -> phase well defined)")
    for Zc in (25.0, 50.0, 100.0, 200.0):
        ip, im_ = np.argmin(np.abs(zs - Zc)), np.argmin(np.abs(zs + Zc))
        p(f"    total(+-{Zc:5.0f} zR) = {(ph2[ip] - ph2[im_]) / np.pi:+.6f} pi")
    res["hump"] = (zs, ph2)

    # independent check at very large Z: Fresnel quadrature of the on-axis field
    # u(0,z) = (k/(2 pi i z))^{1/2} int f(x') e^{ik x'^2/(2z)} dx'; branch: principal for z>0,
    # z<0 -> (k/(2pi|z|))^{1/2} e^{+i pi/4} (time-reversed kernel; continuity through focus
    # is what the FFT march above checks without any branch choice).
    def onaxis_fresnel(f, z):
        re = integrate.quad(lambda s: f(s) * np.cos(K * s**2 / (2 * z)), -40, 40, limit=400, points=[-a, 0, a])[0]
        im = integrate.quad(lambda s: f(s) * np.sin(K * s**2 / (2 * z)), -40, 40, limit=400, points=[-a, 0, a])[0]
        pref = np.sqrt(K / (2 * np.pi * abs(z))) * np.exp(-1j * np.pi / 4 * np.sign(z))
        return pref * (re + 1j * im)
    p("  Fresnel-quadrature cross-check (two-hump), phase relative to the same at z = -Z:")
    zc = 100.0
    fr = onaxis_fresnel(prof, zc) / onaxis_fresnel(prof, -zc)
    ip, im_ = np.argmin(np.abs(zs - zc)), np.argmin(np.abs(zs + zc))
    p(f"    Z=100: Fresnel {np.angle(fr) / np.pi:+.6f} pi   vs FFT march {(ph2[ip] - ph2[im_]) / np.pi:+.6f} pi")
    for Zc in (1e3, 1e4, 1e5):
        fr = onaxis_fresnel(prof, Zc) / onaxis_fresnel(prof, -Zc)
        p(f"    Z={Zc:8.0f}: total = {np.angle(fr) / np.pi:+.7f} pi  (expected -0.5 pi, deviation ~ 1/Z)")
    return res


# ============================================ A1c: Gouy rate vs transverse momentum spread
def a1_momentum():
    p("=" * 78)
    p("A1c Gouy rate vs transverse momentum spread (cf. Feng & Winful 2001: Gouy shift from the spread")
    p("    of transverse momenta caused by confinement; their exact definition not read -> 'to verify')")
    p("    here: <kx^2>_env = <kx^2> of v = u e^{-ikx^2/2R(z)} (wavefront curvature removed; spectral)")
    p("=" * 78)
    N, L = 2**14, 400.0
    x = np.linspace(-L, L, N, endpoint=False)
    dx = x[1] - x[0]
    kx = 2 * np.pi * fftfreq(N, dx)
    for m in (0, 2):
        u0 = hg1(m, x).astype(complex)
        p(f"  HG_{m}:   z/zR   Gouy rate (m+1/2)/(zR(1+z^2/zR^2))   <kx^2>_env/(2k)   ratio   <kx^2>_full/(2k)")
        for z in (-10.0, -2.0, 0.0, 1.0, 5.0):
            u = ifft(fft(u0) * np.exp(-1j * kx**2 * z / (2 * K)))
            v = u if z == 0 else u * np.exp(-1j * K * x**2 / (2 * (z + ZR**2 / z)))
            vk, uk = np.abs(fft(v))**2, np.abs(fft(u))**2
            kenv = np.sum(kx**2 * vk) / np.sum(vk)
            kfull = np.sum(kx**2 * uk) / np.sum(uk)
            rate = (m + 0.5) / (ZR * (1 + (z / ZR)**2))
            p(f"         {z:6.1f}   {rate:.6f}                          {kenv / (2 * K):.6f}          "
              f"{rate / (kenv / (2 * K)):.4f}   {kfull / (2 * K):.6f}")
    p("  -> Gouy rate = 2 x <kx^2>_env/(2k) = <kx^2>_env/k at every z (virial-like factor 2: in the")
    p("     lens-transformed frame the beam is an oscillator eigenstate, E = <T> + <V> = 2<T>);")
    p("     the full-field <kx^2> (with curvature) is conserved and does not track the Gouy rate.")


# ======================================================================= A1, 2D
def a1_2d():
    p("=" * 78)
    p("A1  free-space Gouy phase, 2 transverse dimensions (point focus)")
    p("=" * 78)
    N, L = 512, 64.0
    x = np.linspace(-L, L, N, endpoint=False)
    X, Y = np.meshgrid(x, x, indexing="ij")
    kx = 2 * np.pi * fftfreq(N, x[1] - x[0])
    KX, KY = np.meshgrid(kx, kx, indexing="ij")
    kx2 = KX**2 + KY**2
    Z = 12.0
    zs = zgrid(Z, 81, extra=(3.0, 6.0, 12.0))
    i0 = N // 2
    res = {}

    def run(u0, probe):
        u = free_2d(u0, kx2, zs[0])
        out = [probe(u, zs[0])]
        for z0, z1 in zip(zs[:-1], zs[1:]):
            u = free_2d(u, kx2, z1 - z0)
            out.append(probe(u, z1))
        return np.array(out)

    # Gaussian
    axv = run(np.exp(-(X**2 + Y**2) / W0**2).astype(complex), lambda u, z: u[i0, i0])
    ph = unwrap_from_zero(zs, np.angle(axv))
    pred = -1.0 * np.arctan(zs / ZR)
    p(f"  Gaussian 2D: max|num - (-arctan(z/zR))| = {np.max(np.abs(ph - pred)):.2e} rad; "
      f"total(+-{Z:.0f}zR) = {(ph[-1] - ph[0]) / np.pi:+.6f} pi (formula {-2 * np.arctan(Z) / np.pi:+.6f}; limit -1)")
    res["g2"] = (zs, ph)

    # HG_{1,2} via projection: predicted -(m+n+1) arctan
    m, n = 1, 2

    def proj(u, z):
        w = W0 * np.sqrt(1 + (z / ZR)**2)
        curv = 0.0 if z == 0 else K * (X**2 + Y**2) / (2 * (z + ZR**2 / z))
        f = hg1(m, X, w) * hg1(n, Y, w) * np.exp(1j * curv)
        return np.angle(np.sum(np.conj(f) * u))
    phm = unwrap_from_zero(zs, run((hg1(m, X) * hg1(n, Y)).astype(complex), proj))
    predm = -(m + n + 1) * np.arctan(zs / ZR)
    p(f"  HG_(1,2) 2D: max err vs -(m+n+1)arctan = {np.max(np.abs(phm - predm)):.2e} rad; "
      f"total = {(phm[-1] - phm[0]) / np.pi:+.6f} pi = (m+n+1) x {(phm[-1] - phm[0]) / np.pi / 4:+.6f} pi")

    # super-Gaussian (non-separable, radially symmetric)
    a = 1.5
    axv = run(np.exp(-((X**2 + Y**2) / a**2)**2).astype(complex), lambda u, z: u[i0, i0])
    ph3 = unwrap_from_zero(zs, np.angle(axv))
    amp = np.abs(axv)
    p(f"  super-Gaussian exp(-(r/1.5)^4), 2D: min |u(0,z)|(1+z^2)/|u(0,0)| = "
      f"{np.min(amp * (1 + zs**2) / amp[np.argmin(np.abs(zs))]):.3f}")
    for Zc in (3.0, 6.0, 12.0):
        ip, im_ = np.argmin(np.abs(zs - Zc)), np.argmin(np.abs(zs + Zc))
        p(f"    FFT march total(+-{Zc:4.0f} zR) = {(ph3[ip] - ph3[im_]) / np.pi:+.6f} pi")
    res["sg"] = (zs, ph3)

    # radial Fresnel quadrature: u(0,z) = (k/(i z)) int_0^inf f(r) e^{ikr^2/2z} r dr
    f_s = lambda s: np.exp(-(2 * s / a**2)**2)  # f(r) with s = r^2/2  # noqa: E731
    def onaxis(z):
        re = integrate.quad(lambda s: f_s(s) * np.cos(K * s / z), 0, 20, limit=400)[0]
        im = integrate.quad(lambda s: f_s(s) * np.sin(K * s / z), 0, 20, limit=400)[0]
        return K / (1j * z) * (re + 1j * im)
    for Zc in (12.0, 1e3, 1e5):
        r = onaxis(Zc) / onaxis(-Zc)
        p(f"    radial Fresnel total(+-{Zc:8.0f} zR) = {np.angle(r) / np.pi:+.7f} pi (limit -1: d/2 = 1)")
    p("  => through a point focus every beam profile gains -pi relative to the plane wave (Gouy 1890).")
    return res


# ======================================================================= A2 GRIN
def a2_grin():
    p("=" * 78)
    p("A2  graded-index medium n^2 = n0^2 (1 - g^2 x^2): periodic refocusing")
    p("    i du/dz = -(1/2k) u'' + (k g^2/2) x^2 u  ==  HO with t<->z, hbar/m<->1/k, w<->g")
    p("    mode waist w_g = sqrt(2/(k g)), ray period Z_p = 2 pi/g; reference: e^{ikz}, k = k0 n0 (on axis)")
    p("=" * 78)
    g = 1.0
    wg = np.sqrt(2 / (K * g))
    Zp = 2 * np.pi / g
    N, L = 1024, 20.0
    x = np.linspace(-L, L, N, endpoint=False)
    dx = x[1] - x[0]
    kx = 2 * np.pi * fftfreq(N, dx)
    V = K * g**2 / 2 * x**2
    i0 = N // 2
    res = {}

    def march(u0, nsteps, zend, record_every=1, probe=None):
        dz = zend / nsteps
        eV = np.exp(-1j * V * dz / 2)
        eT = np.exp(-1j * kx**2 * dz / (2 * K))
        u = u0.copy()
        rec_z, rec = [0.0], [probe(u) if probe else None]
        for i in range(1, nsteps + 1):
            u = eV * ifft(eT * fft(eV * u))
            if probe and i % record_every == 0:
                rec_z.append(i * dz)
                rec.append(probe(u))
        return u, np.array(rec_z), np.array(rec)

    nst = 4000
    p(f"  grid N={N}, x in [-{L},{L}), Strang split-step, {nst} steps per period (also {nst // 2} for error)")
    # eigenmodes: unwrapped phase of <u0|u(z)>
    modes = {}
    for m in range(5):
        u0 = hg1(m, x, wg).astype(complex)
        u0 /= np.sqrt(np.sum(np.abs(u0)**2) * dx)
        probe = lambda u, u0=u0: np.sum(np.conj(u0) * u) * dx  # noqa: E731
        u1, zz, ov = march(u0, nst, Zp, record_every=10, probe=probe)
        phi = np.unwrap(np.angle(ov))
        u1b, _, _ = march(u0, nst // 2, Zp)
        tot = phi[-1]
        totb = np.angle(np.sum(np.conj(u0) * u1b) * dx)
        p(f"    HG_{m}: unwrapped phase over one period = {tot / np.pi:+.8f} pi "
          f"(predicted -(m+1/2)*2 = {-(2 * m + 1):+d} pi); |<u0|u(Zp)>| = {abs(ov[-1]):.10f}; "
          f"step-halving change {abs(np.angle(ov[-1]) - totb):.1e}")
        modes[m] = (zz, phi)
    res["modes"] = modes

    # mismatched wide beam: on-axis phase staircase
    win = 3.0 * wg
    s = (wg / win)**2
    u0 = np.exp(-x**2 / win**2).astype(complex)
    u1, zz, ax = march(u0, nst, Zp, record_every=5, probe=lambda u: u[i0])
    phi = np.unwrap(np.angle(ax))
    phi -= phi[0]
    t = g * zz
    pred = -0.5 * np.unwrap(np.angle(np.cos(t) + 1j * s * np.sin(t)))
    p(f"  mismatched beam w_in = 3 w_g (s = (w_g/w_in)^2 = {s:.4f}): on-axis phase vs e^(ikz)")
    p(f"    max |num - (-1/2) arg(cos gz + i s sin gz)| = {np.max(np.abs(phi - pred)):.2e} rad")
    for zf in (0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0):
        j = np.argmin(np.abs(zz - zf * Zp))
        p(f"    z = {zf:5.3f} Z_p : phase = {phi[j] / np.pi:+.4f} pi")
    p("    -> two foci per period (z = Z_p/4, 3Z_p/4), each a step of about -pi/2: total -pi per period (1D)")
    res["stair"] = (zz, phi, pred)

    # arbitrary beams: u(Zp) = -u(0), u(Zp/2) = e^{-i pi/2} u(-x)
    rng = np.random.default_rng(3)
    c = rng.normal(size=9) + 1j * rng.normal(size=9)
    ua = sum(cc * hg1(m, x, wg) / np.sqrt(np.sqrt(np.pi / 2) * wg * 2.0**m * float(np.prod(range(1, m + 1))))
             for m, cc in enumerate(c))
    ub = np.exp(-(x - 2.0)**2 / (0.5 * wg)**2 + 1j * 1.3 * x)   # displaced, tilted, squeezed
    uc = np.exp(-(x / 2.5)**4) * (1 + 0.5 * np.sin(3 * x)) * np.exp(0.4j * x**2 / 4)  # non-Gaussian
    p("  arbitrary input beams (normalised), relative to e^(ikz):")
    for name, u0 in (("random HG_0..8 superposition", ua), ("displaced+tilted+squeezed Gaussian", ub),
                     ("non-Gaussian super-Gaussian x ripple x chirp", uc)):
        u0 = u0.astype(complex) / np.sqrt(np.sum(np.abs(u0)**2) * dx)
        nrm = lambda v: np.sqrt(np.sum(np.abs(v)**2) * dx)  # noqa: E731
        uh, _, _ = march(u0, nst // 2, Zp / 2)
        uf, _, _ = march(u0, nst, Zp)
        u0m = u0[::-1]
        u0m = np.roll(u0m, 1)  # x -> -x on the grid x_j = -L + j dx
        p(f"    {name}:")
        p(f"      ||u(Zp) + u(0)|| = {nrm(uf + u0):.2e}   ||u(Zp) - u(0)|| = {nrm(uf - u0):.3f}   "
          f"<u(0)|u(Zp)> = {np.sum(np.conj(u0) * uf) * dx:.8f}")
        p(f"      ||u(Zp/2) - e^(-i pi/2) u(-x,0)|| = {nrm(uh - np.exp(-1j * np.pi / 2) * u0m):.2e}  (image inversion)")

    # 2D GRIN: sign is (+1) = (-1)^2
    N2, L2 = 128, 10.0
    x2 = np.linspace(-L2, L2, N2, endpoint=False)
    dx2 = x2[1] - x2[0]
    X, Y = np.meshgrid(x2, x2, indexing="ij")
    k2 = 2 * np.pi * fftfreq(N2, dx2)
    KX, KY = np.meshgrid(k2, k2, indexing="ij")
    V2 = K * g**2 / 2 * (X**2 + Y**2)
    n2 = 1000
    dz = Zp / n2
    eV = np.exp(-1j * V2 * dz / 2)
    eT = np.exp(-1j * (KX**2 + KY**2) * dz / (2 * K))
    u0 = (np.exp(-((X - 1.2)**2 + (Y + 0.7)**2 * 3) / 1.0 + 1j * (0.8 * X - 0.5 * Y) + 0.3j * X * Y)
          + 0.6 * np.exp(-((X + 1.0)**2 + Y**2) / 0.6))
    u0 = u0 / np.sqrt(np.sum(np.abs(u0)**2) * dx2**2)
    u = u0.copy()
    uh = None
    for i in range(1, n2 + 1):
        u = eV * ifft2(eT * fft2(eV * u))
        if i == n2 // 2:
            uh = u.copy()
    nrm2 = lambda v: np.sqrt(np.sum(np.abs(v)**2) * dx2**2)  # noqa: E731
    u0inv = np.roll(np.roll(u0[::-1, ::-1], 1, axis=0), 1, axis=1)
    p("  2D GRIN, non-separable arbitrary beam (128^2 grid, 1000 steps):")
    p(f"    ||u(Zp) - u(0)|| = {nrm2(u - u0):.2e}   ||u(Zp) + u(0)|| = {nrm2(u + u0):.3f}   "
      f"<u0|u(Zp)> = {np.sum(np.conj(u0) * u) * dx2**2:.6f}")
    p(f"    ||u(Zp/2) - e^(-i pi) u(-x,-y,0)|| = {nrm2(uh - np.exp(-1j * np.pi) * u0inv):.2e}")
    p("    -> per transverse dimension -pi per period; in 2D the two -1's cancel: U(Z_p) = +1.")
    return res


def figure(r1, r2, r3):
    style()
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    zs, ph = r1["g1"]
    ax.plot(zs, -0.5 * np.arctan(zs) / np.pi, color=SERIES[0], lw=1.2, label="−½·arctan(z/z_R)  (1D)")
    ax.plot(zs[::8], ph[::8] / np.pi, "o", ms=3.5, color=SERIES[0], label="numerics: 1D Gaussian")
    zs2, ph2 = r2["g2"]
    ax.plot(zs2, -np.arctan(zs2) / np.pi, color=SERIES[1], lw=1.2, label="−arctan(z/z_R)  (2D)")
    ax.plot(zs2[::3], ph2[::3] / np.pi, "s", ms=3.5, color=SERIES[1], label="numerics: 2D Gaussian")
    zh, phh = r1["hg"][2]
    ax.plot(zh, -2.5 * np.arctan(zh) / np.pi, color=SERIES[2], lw=1.2, label="−(2+½)·arctan  (1D HG₂)")
    ax.plot(zh[::8], phh[::8] / np.pi, "^", ms=3.5, color=SERIES[2], label="numerics: 1D HG₂")
    zt, pht = r1["hump"]
    ax.plot(zt, pht / np.pi, "--", color=SERIES[3], lw=1.4, label="numerics: 1D two-hump (non-Gaussian)")
    zsg, phsg = r2["sg"]
    ax.plot(zsg, phsg / np.pi, ":", color=SERIES[4], lw=1.8, label="numerics: 2D super-Gaussian")
    ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlim(-200, 200)
    ax.set_xticks([-100, -10, -1, 0, 1, 10, 100])
    ax.set_xticklabels(["−100", "−10", "−1", "0", "1", "10", "100"])
    ax.set_xlabel("z / z_R  (symlog; focus at 0)")
    ax.set_ylabel(r"phase of $u$ relative to plane wave $e^{ikz}$  [units of π]")
    ax.set_title("Free focus: −π/2 per transverse dimension")
    ax.legend(loc="lower left", fontsize=6.8)

    ax = axes[1]
    zz, phi, pred = r3["stair"]
    Zp = 2 * np.pi
    for m, col in zip((0, 1, 2), (SERIES[0], SERIES[1], SERIES[2])):
        z, ph = r3["modes"][m]
        ax.plot(z / Zp, ph / np.pi, color=col, lw=1.4, label=f"eigenmode HG$_{m}$: −({m}+½)·gz")
    ax.plot(zz / Zp, pred / np.pi, color=SERIES[3], lw=3.5, alpha=0.35, label="mismatched beam, analytic")
    ax.plot(zz / Zp, phi / np.pi, "--", color=SERIES[3], lw=1.3, label="mismatched beam (w_in = 3w_g), on axis")
    for zf in (0.25, 0.75):
        ax.axvline(zf, color=INK2, lw=0.7, ls=":")
    ax.text(0.25, 0.12, " focus", color=INK2, fontsize=7)
    ax.text(0.75, 0.12, " focus", color=INK2, fontsize=7)
    ax.set_xlabel("z / Z_p   (Z_p = 2π/g = one ray period)")
    ax.set_ylabel(r"phase relative to $e^{ikz}$  [units of π]")
    ax.set_title("Graded-index medium (1D): −(m+½)·2π per ray period")
    ax.legend(loc="lower left", fontsize=6.8)
    save(fig, "k3/sa3/gouy.png")


if __name__ == "__main__":
    (Path(__file__).resolve().parents[2].parent / "figures" / "k3" / "sa3").mkdir(parents=True, exist_ok=True)
    r1 = a1_1d()
    a1_momentum()
    r2 = a1_2d()
    r3 = a2_grin()
    figure(r1, r2, r3)
    (HERE / "gouy_out.txt").write_text("\n".join(OUT) + "\n")
    print(f"  text -> {HERE / 'gouy_out.txt'}")
