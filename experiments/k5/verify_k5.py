"""K5 - independent re-verification of the key subagent numbers (written by the K5 lead).

Each block re-derives a number with a DIFFERENT method from the subagent that first reported it:
  A  1D Zitterbewegung: Gauss-Hermite quadrature over momentum (sa1 used FFT grids)
  B  3D trembling geometry at rest: exact 4x4 Heisenberg operators (sa1 used Fierz + 64^3 grid)
  C  3D Dirac packet: own FFT grid code for mu_z, J_z and the bound (sa3 used its own grid + radial code)
  D  self-bound relativistic ring: sympy with the boosted 1+1 stress tensor (sa2 used a 4-tensor quadrature)
  E  self-fields of a light-speed charged ring: closed forms + the identity L_field = 2 U_B R / c
  F  Kerr-Newman numbers in SI
  G  Hestenes-type kinematics and the light-ring identity E_circ*T = 2*pi*L
Natural units hbar = m = c = e = 1 inside A-C (lambda_bar_C = 1, R_pi = 1/2, mu_B = 1/2).
Run:  OMP_NUM_THREADS=1 .venv/bin/python experiments/k5/verify_k5.py      (about 1 minute)
"""
import numpy as np
import sympy as sp
from scipy import constants as K

pc = K.physical_constants
hbar, c, e, me, G = K.hbar, K.c, K.e, K.m_e, K.G
mu_B = pc["Bohr magneton"][0]
alpha = K.alpha
lam = hbar / (me * c)           # reduced Compton wavelength
R_pi = lam / 2


def header(t):
    print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


# ----------------------------------------------------------------------------------------------
header("A  1D Zitterbewegung by momentum quadrature (theta = pi/2: equal +-mc^2 mix, p0 = 0)")
# Bloch vector s = (1,0,0) precesses about n_p = (p,0,1)/E_p at rate 2E_p.  d<x>/dt = <sigma_x>(t).
# <x>(t) - x0 = < n_x(n.s) t + (s_x - n_x n.s) sin(2Et)/(2E) >_p ,  n_x(n.s) = p^2/E^2, s_x - ... = 1/E^2
def zb1d(sigma, t):
    """<x>(t)-x0 split into drift velocity and oscillating part, by trapezoid quadrature over p."""
    sp_ = 1.0 / (2.0 * sigma)                              # momentum std of a Gaussian with position std sigma
    p = np.linspace(-9 * sp_, 9 * sp_, 6001)
    wgt = np.exp(-p**2 / (2 * sp_**2))
    wgt /= np.trapezoid(wgt, p)
    E = np.sqrt(1 + p**2)
    drift = np.trapezoid(wgt * p**2 / E**2, p)
    osc = np.trapezoid((wgt / E**2)[:, None] * np.sin(2 * E[:, None] * t[None, :]) / (2 * E[:, None]), p, axis=0)
    return drift, osc


t1 = np.linspace(0, np.pi, 4001)                           # first ZB period
print(f"  {'sigma':>7s} {'first-period A/R_pi':>20s} {'sa1 reported':>13s} {'wide formula 1-3/(8s^2)':>24s}")
for s, rep in [(0.05, 0.056), (0.05 * 1000**(2/18), 0.119), (0.5, 0.488), (0.5 * 1000**(2/18), 0.772),
              (5 * 1000**(-2/18), 0.936), (5.0, 0.985), (5 * 1000**(2/18), 0.997)]:   # sa1 logspace points
    d, osc = zb1d(s, t1)
    A = 0.5 * np.ptp(osc) / 0.5                            # half peak-to-peak (same definition as sa1)
    wide = f"{1 - 3 / (8 * s**2):24.4f}" if s >= 2 else f"{'(not applicable)':>24s}"
    print(f"  {s:7.4f} {A:20.4f} {rep:13.3f} {wide}")
# frequency: spectrum of the oscillating velocity for a wide packet
tl = np.linspace(0, 400, 2**13)
d, osc = zb1d(10.0, tl)
v = np.gradient(osc, tl)
f = np.fft.rfftfreq(len(tl), tl[1] - tl[0]) * 2 * np.pi
P = np.abs(np.fft.rfft(v * np.hanning(len(v))))
print(f"  sigma = 10: spectral peak omega = {f[np.argmax(P)]:.4f}  (2mc^2/hbar = 2;  resolution {f[1]:.4f})")
print(f"  SI: R_pi = {R_pi:.5e} m, omega_ZB = {2*me*c**2/hbar:.5e} rad/s, period = {np.pi*hbar/(me*c**2):.5e} s")

# ----------------------------------------------------------------------------------------------
header("B  3D trembling at rest: exact Heisenberg operators, H = beta (wide-packet limit)")
s0 = np.eye(2)
sx, sy, sz = np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0 + 0j, -1])
Z = np.zeros((2, 2))
beta = np.block([[s0, Z], [Z, -s0]])
alph = [np.block([[Z, s], [s, Z]]) for s in (sx, sy, sz)]
Sig = [np.block([[s, Z], [Z, s]]) for s in (sx, sy, sz)]
up, dn, px = np.array([1, 0j]), np.array([0, 1j * 0 + 1]), np.array([1, 1]) / np.sqrt(2)
tt = np.linspace(0, np.pi, 801)
for name, u, w, a2 in [("u=up,  w=up,   equal", up, up, 0.5), ("u=up,  w=down, equal", up, dn, 0.5),
                       ("u=up,  w=down, |a|^2=0.8", up, dn, 0.8), ("u=up,  w=+x,   equal", up, px, 0.5)]:
    psi = np.concatenate([np.sqrt(a2) * u, np.sqrt(1 - a2) * w])
    vel = []
    for t in tt:   # alpha_k(t) = e^{i beta t} alpha_k e^{-i beta t}
        U = np.diag(np.exp(1j * np.diag(beta).real * t))
        vel.append([np.vdot(psi, U @ a @ U.conj().T @ psi).real for a in alph])
    vel = np.array(vel)
    X = np.cumsum(vel, axis=0) * (tt[1] - tt[0])
    Xc = X - X.mean(axis=0)
    sv = np.linalg.svd(Xc, compute_uv=False)
    semi = sv[:2] * np.sqrt(2 / len(tt))                    # semi-axes of the orbit (sinusoid rms * sqrt2)
    Sv = [np.vdot(psi, S @ psi).real for S in Sig]
    bS = [np.vdot(psi, beta @ S @ psi).real for S in Sig]
    print(f"  {name:26s} semi-axes/R_pi = {semi[0]/0.5:.3f}, {semi[1]/0.5:.3f}   <Sigma> = {np.round(Sv,3)}"
          f"   <beta Sigma> = {np.round(bS,3)}   -> mu_z/mu_B (wide) = <beta Sigma_z> = {bS[2]:.3f}")

# B2 (added after the Fable review): orbit normal at UNEQUAL weights, and the odd ("trembling") position operator
psi = np.concatenate([np.cos(0.3) * up, np.sin(0.3) * px])
vel = []
for t in tt:
    U = np.diag(np.exp(1j * np.diag(beta).real * t))
    vel.append([np.vdot(psi, U @ a @ U.conj().T @ psi).real for a in alph])
X = np.cumsum(np.array(vel), axis=0) * (tt[1] - tt[0])
normal = np.linalg.svd(X - X.mean(axis=0))[2][2]
bS = np.array([np.vdot(psi, beta @ S @ psi).real for S in Sig])
print(f"  u=up, w=+x, weights cos0.3/sin0.3: orbit normal = {np.round(normal * np.sign(normal[2]), 3)}"
      f" (= s_u - s_w direction), <beta Sigma>/|..| = {np.round(bS / np.linalg.norm(bS), 3)}"
      "  -> normal || <beta Sigma> only at equal weights")
for i, a in enumerate(alph):
    dx = 0.5j * a @ beta              # odd part of x at rest: i hbar alpha beta / (2mc)
    d2 = (dx @ dx).real
    assert np.allclose(d2, d2[0, 0] * np.eye(4))     # (delta x_i)^2 is a multiple of the identity
    print(f"  odd position, axis {'xyz'[i]}: (delta x)^2 = {d2[0, 0]:.4f} lambda_bar_C^2 = R_pi^2")
print("  sum over 3 axes = 3 R_pi^2 = (3/4) lambda_bar_C^2 = the Darwin-term smearing <dr^2> (isotropic, not a planar ring)")

# ----------------------------------------------------------------------------------------------
header("C  3D positive-energy spin-up Dirac packet at rest: own grid code")


def packet(sigma, N, Lbox):
    x = (np.arange(N) - N // 2) * (Lbox / N)
    k = 2 * np.pi * np.fft.fftfreq(N, Lbox / N)
    KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij")
    E = np.sqrt(1 + KX**2 + KY**2 + KZ**2)
    phi = np.exp(-(KX**2 + KY**2 + KZ**2) * sigma**2)       # |phi|^2 ~ exp(-k^2/(2 s_k^2)), s_k = 1/(2 sigma)
    nrm = np.sqrt((E + 1) / (2 * E))
    comp = [nrm, 0 * E, nrm * KZ / (E + 1), nrm * (KX + 1j * KY) / (E + 1)]   # u(k, up)
    psik = [phi * cc for cc in comp]
    psi = [np.fft.fftshift(np.fft.ifftn(pk)) for pk in psik]
    X, Y, Zg = np.meshgrid(x, x, x, indexing="ij")
    dV = (Lbox / N) ** 3
    rho = sum(np.abs(p) ** 2 for p in psi)
    norm = rho.sum() * dV
    psi = [p / np.sqrt(norm) for p in psi]
    psik = [pk / np.sqrt(norm) for pk in psik]
    rho = rho / norm
    upper, lower = np.array(psi[:2]), np.array(psi[2:])

    def jk(s):   # psi^dagger alpha_k psi = 2 Re(upper^dagger s lower)
        return 2 * np.real(np.conj(upper[0]) * (s[0, 0] * lower[0] + s[0, 1] * lower[1])
                           + np.conj(upper[1]) * (s[1, 0] * lower[0] + s[1, 1] * lower[1]))
    jx, jy = jk(sx), jk(sy)
    mu = 0.5 * np.sum(X * jy - Y * jx) * dV
    # J_z = L_z + Sigma_z/2 ; derivatives spectrally
    Lz = 0.0
    for comp_k in psik:
        dx_ = np.fft.fftshift(np.fft.ifftn(1j * KX * comp_k))
        dy_ = np.fft.fftshift(np.fft.ifftn(1j * KY * comp_k))
        p_ = np.fft.fftshift(np.fft.ifftn(comp_k))
        Lz += np.sum(np.conj(p_) * (-1j) * (X * dy_ - Y * dx_)).real * dV
    Sz = (np.sum(np.abs(psi[0])**2 - np.abs(psi[1])**2 + np.abs(psi[2])**2 - np.abs(psi[3])**2) * dV)
    rperp = np.sum(np.sqrt(X**2 + Y**2) * rho) * dV
    return mu, Lz + Sz / 2, rperp


kk = np.linspace(0, 40, 200001)
for sigma, N, Lbox, rep in [(1.0, 64, 14.0, 0.7328), (3.0, 64, 40.0, 0.9502), (10.0, 48, 120.0, 0.99505)]:
    mu, Jz, rperp = packet(sigma, N, Lbox)
    sk = 1 / (2 * sigma)
    w = kk**2 * np.exp(-kk**2 / (2 * sk**2))
    Ek = np.sqrt(1 + kk**2)
    formula = np.sum(w * (2 * Ek + 1) / Ek**2) / np.sum(w) / 3
    print(f"  sigma = {sigma:4.1f}: mu_z/mu_B grid = {mu/0.5:.4f}, sa3 formula (1/3)<(2E+1)/E^2> = {formula:.4f},"
          f" sa3 reported {rep};  J_z = {Jz:.5f};  mu/(1/2 <r_perp>) = {mu/(0.5*rperp):.3f} (<= 1)")

# ----------------------------------------------------------------------------------------------
header("D  ring of charged matter held only by its own hoop tension (sympy)")
b, eps0_, tau0, R, q = sp.symbols("beta epsilon_0 tau_0 R q", positive=True)
gam2 = 1 / (1 - b**2)
T00 = gam2 * (eps0_ - b**2 * tau0)
T0x = gam2 * b * (eps0_ - tau0)
Txx = gam2 * (b**2 * eps0_ - tau0)
tau_sol = sp.solve(sp.Eq(Txx, 0), tau0)[0]          # free ring: no net tangential momentum flux in steady state
E_ = 2 * sp.pi * R * T00.subs(tau0, tau_sol)
L_ = 2 * sp.pi * R * R * T0x.subs(tau0, tau_sol)
mu_ = q * b * R / 2
g_ = sp.simplify(2 * E_ * mu_ / (q * L_))
print(f"  tau_0 = {sp.simplify(tau_sol)},  E = {sp.simplify(E_)},  L = {sp.simplify(L_)},  g = {g_}")
print("  energy flux per energy density (energy speed) =", sp.simplify(T0x.subs(tau0, tau_sol) / T00.subs(tau0, tau_sol)),
      " vs charge speed beta")
print("  beta -> 1:  T00 -> 2 eps0, T0x -> eps0, Txx = 0  ==  static string (eps = tau = eps0) + null dust (eps0) at c")

# ----------------------------------------------------------------------------------------------
header("E  self-fields of a charged ring (radius R_pi, charge e, speed c, wire radius a_w)")
for aw_name, aw in [("classical electron radius", pc["classical electron radius"][0]), ("Planck length", 1.616255e-35)]:
    Lg = np.log(8 * R_pi / aw)
    UE = alpha / np.pi * Lg
    UB = alpha / np.pi * (Lg - 2)
    Lf = 2 * UB                                         # L_field/(hbar/2) = 2 U_B R/c / (hbar/2) = 2 U_B/(m c^2)
    print(f"  a_w = {aw_name:26s}: U_E/mc^2 = {UE:.4f}, U_B/mc^2 = {UB:.4f}, L_field/(hbar/2) = {Lf:.4f}")
print("  identity used: field momentum = integral(rho A) (Coulomb gauge) -> L_field = q R A_phi(R) = 2 U_B R / v")

# ----------------------------------------------------------------------------------------------
header("F  Kerr-Newman with electron parameters (SI)")
a_KN = (hbar / 2) / (me * c)
rg = G * me / c**2
rQ = np.sqrt(G * e**2 / (4 * np.pi * K.epsilon_0 * c**4))
print(f"  a = J/(Mc) = {a_KN:.6e} m   (R_pi = {R_pi:.6e} m)")
print(f"  mu = Q a c = {e*a_KN*c:.6e} J/T = {e*a_KN*c/mu_B:.6f} mu_B  -> g = 2 Mc mu/(Q J c) = {2*me*e*a_KN*c/(e*hbar/2):.6f}")
print(f"  GM/c^2 = {rg:.3e} m, charge length = {rQ:.3e} m, a/(GM/c^2) = {a_KN/rg:.3e}  -> naked (a^2 + rQ^2 > rg^2)")

# ----------------------------------------------------------------------------------------------
header("G  Hestenes-type kinematics and the light-ring identity")
r, w_zb = hbar / (2 * me * c), 2 * me * c**2 / hbar
print(f"  r = hbar/2mc, omega = 2mc^2/hbar: speed = {r*w_zb/c:.6f} c, L = E r/c = {me*c*r/hbar:.4f} hbar,"
      f" mu = e omega r^2/2 = {e*w_zb*r**2/2/mu_B:.4f} mu_B  (g = 1)")
w_dB = me * c**2 / hbar
r2 = c / w_dB
print(f"  de Broglie omega = mc^2/hbar at speed c: r = {r2/lam:.3f} lambda_bar_C, L = {me*c*r2/hbar:.3f} hbar,"
      f" mu = {e*w_dB*r2**2/2/mu_B:.3f} mu_B")
g_e = abs(pc["electron g factor"][0])
f_circ = 1 / g_e
r_sol = g_e * hbar / (2 * me * c)
print(f"  light ring, charge riding on the circulating part, g = {g_e:.8f}: circulating fraction f = 1/g = {f_circ:.6f},")
print(f"    radius = g hbar/(2mc) = {r_sol/lam:.6f} lambda_bar_C, phase per trip of the circulating energy"
      f" = 2 pi L/hbar = {2*np.pi*0.5/np.pi:.3f} pi, of the total energy = g pi = {g_e:.5f} pi")
