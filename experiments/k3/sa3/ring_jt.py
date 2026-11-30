"""K3.sa3 Task C: a pi around a loop can CREATE a ground-state energy.

C1  particle on a ring (hbar = I = 1), twisted boundary condition psi(theta + 2pi) = e^{i gamma} psi(theta)
    (equivalently an Aharonov-Bohm flux Phi/Phi0 = gamma/2pi, or a Berry phase gamma):
        E_n = (hbar^2/2I) (n + gamma/2pi)^2.        [hbar^2/I] = J^2 s^2/(kg m^2) = J.
    Finite differences, twisted-BC form AND uniform Peierls-phase (vector potential) form.
C2  E (x) e Jahn-Teller model, hbar = m = omega = 1:
        H = (p_x^2 + p_y^2)/2 + (x^2 + y^2)/2 + k (x sigma_z + y sigma_x)
    basis: |n_x, n_y> (n_x + n_y <= Nmax, rotation-invariant truncation) (x) 2 electronic states;
    sparse shift-invert eigsh. Conserved j = L_z + sigma_y/2 with L_z = x p_y - y p_x.
    Compare with the single-surface adiabatic radial model (lower sheet V = rho^2/2 - k rho,
    centrifugal m^2/(2 rho^2) incl. the diagonal Born-Oppenheimer term) for m half-integer
    (geometric phase pi included) vs m integer (no geometric phase): the counterfactual.
"""
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh_tridiagonal
from scipy.sparse.linalg import eigsh

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import style, save, SERIES, INK2  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


# ======================================================================= C1 ring
def ring_levels(gamma, N=400, nlev=3, form="twist"):
    dth = 2 * np.pi / N
    t = 0.5 / dth**2
    H = np.zeros((N, N), complex)
    idx = np.arange(N)
    if form == "twist":
        H[idx, idx] = 2 * t
        H[idx[:-1], idx[1:]] = -t
        H[idx[1:], idx[:-1]] = -t
        # psi_N = e^{i gamma} psi_0  -> row N-1 couples to psi_0 with e^{i gamma}
        H[N - 1, 0] = -t * np.exp(1j * gamma)
        H[0, N - 1] = -t * np.exp(-1j * gamma)
    else:  # periodic wavefunction, uniform vector potential: Peierls phase gamma/N per bond
        ph = np.exp(1j * gamma / N)
        H[idx, idx] = 2 * t
        H[idx, (idx + 1) % N] = -t * ph
        H[(idx + 1) % N, idx] = -t * np.conj(ph)
    return np.linalg.eigvalsh(H)[:nlev]


def c1():
    p("=" * 78)
    p("C1  particle on a ring, twisted BC psi(theta+2pi) = e^{i gamma} psi(theta), hbar = I = 1")
    p("    exact: E_n = (n + gamma/2pi)^2 / 2 ; ground E0(pi) = 1/8 = hbar^2/(8I), doubly degenerate")
    p("    reference: gamma = 0 (untwisted ring, E0 = 0)")
    p("=" * 78)
    N = 400
    gs = np.linspace(0, 2 * np.pi, 73)
    lev = np.array([ring_levels(g, N) for g in gs])
    levP = np.array([ring_levels(g, N, form="peierls") for g in gs])
    n = np.arange(-3, 4)
    exact = np.sort(0.5 * (n[None, :] + gs[:, None] / (2 * np.pi))**2, axis=1)[:, :3]
    p(f"  N = {N} sites; max|E_FD - E_exact| (lowest 3 levels, all gamma) = {np.max(np.abs(lev - exact)):.2e}"
      f"  (FD error O(1/N^2))")
    p(f"  twisted-BC vs Peierls (vector potential) form: max level difference = {np.max(np.abs(lev - levP)):.1e}"
      "  (gauge equivalent)")
    for g in (0, np.pi / 2, np.pi, 3 * np.pi / 2):
        e = ring_levels(g, N)
        p(f"  gamma = {g / np.pi:4.2f} pi : E0 = {e[0]:.8f}, E1 = {e[1]:.8f}, E1-E0 = {e[1] - e[0]:.2e}"
          f"   (exact E0 = {0.5 * min((m + g / (2 * np.pi))**2 for m in range(-2, 3)):.8f})")
    e = ring_levels(np.pi, 1600)
    p(f"  gamma = pi, N = 1600: E0 = {e[0]:.10f} (1/8 = 0.125), degeneracy E1-E0 = {e[1] - e[0]:.1e}")
    p("  -> the twist pi alone lifts the ground state from 0 to hbar^2/(8I): a phase-created zero-point energy")
    return gs, lev


# ================================================================== C2 Jahn-Teller
def jt_operators(Nmax):
    """Cartesian Fock basis n_x, n_y <= Nmax, restricted to n_x + n_y <= Nmax, (x) 2 electronic."""
    d = Nmax + 1
    a = sp.diags(np.sqrt(np.arange(1, d)), 1, format="csr")
    I = sp.identity(d, format="csr")
    ax, ay = sp.kron(a, I, format="csr"), sp.kron(I, a, format="csr")
    X = (ax + ax.T) / np.sqrt(2)
    Y = (ay + ay.T) / np.sqrt(2)
    nx, ny = np.meshgrid(np.arange(d), np.arange(d), indexing="ij")
    ntot = (nx + ny).ravel()
    Lz = 1j * (ax @ ay.T - ax.T @ ay)                        # = x p_y - y p_x
    keep = np.where(ntot <= Nmax)[0]
    P = sp.identity(d * d, format="csr")[keep]
    Xr, Yr, Lzr = (P @ M @ P.T for M in (X, Y, Lz))
    H0 = sp.diags((ntot[keep] + 1).astype(float))           # (p^2 + x^2)/2 summed = n_x + n_y + 1, exact
    sz = sp.csr_matrix(np.array([[1.0, 0], [0, -1.0]]))
    sx = sp.csr_matrix(np.array([[0, 1.0], [1.0, 0]]))
    syc = sp.csr_matrix(np.array([[0, -1j], [1j, 0]]))
    I2 = sp.identity(2, format="csr")
    return dict(H0=sp.kron(H0, I2, format="csr"), W=(sp.kron(Xr, sz) + sp.kron(Yr, sx)).tocsr(),
                J=(sp.kron(Lzr, I2) + 0.5 * sp.kron(sp.identity(len(keep)), syc)).tocsr(),
                Jalt=(sp.kron(Lzr, I2) - 0.5 * sp.kron(sp.identity(len(keep)), syc)).tocsr(),
                dim=2 * len(keep))


def jt_levels(k, Nmax, nev=40):
    ops = jt_operators(Nmax)
    H = (ops["H0"] + k * ops["W"]).tocsr()
    J = ops["J"]
    comm = H @ J - J @ H
    comm_alt = H @ ops["Jalt"] - ops["Jalt"] @ H
    E, V = eigsh(H, k=nev, sigma=-k**2 / 2 - 1.0, which="LM", tol=1e-13)
    o = np.argsort(E)
    E, V = E[o], V[:, o]
    # cluster degenerate levels and diagonalise J inside each cluster
    out = []
    i = 0
    while i < len(E):
        jdx = [i]
        while jdx[-1] + 1 < len(E) and abs(E[jdx[-1] + 1] - E[i]) < 1e-8:
            jdx.append(jdx[-1] + 1)
        Vc = V[:, jdx]
        Jc = Vc.conj().T @ (J @ Vc)
        jv = np.linalg.eigvalsh((Jc + Jc.conj().T) / 2)
        for jj in jv:
            out.append((E[i], jj, len(jdx), np.ptp(E[jdx])))
        i = jdx[-1] + 1
    return out, abs(comm).max(), abs(comm_alt).max(), ops["dim"]


def radial_adiabatic(k, m, nlev=2, Nr=4000):
    """lower adiabatic sheet, u = sqrt(rho) R:  -u''/2 + [m^2/(2 rho^2) + rho^2/2 - k rho] u = E u.
    (m^2 = (m^2 - 1/4) [2D measure] + 1/4 [diagonal Born-Oppenheimer term |d_phi chi|^2 = 1/4])"""
    rmax = k + 10.0
    r = np.linspace(rmax / Nr, rmax, Nr)
    h = r[1] - r[0]
    V = m**2 / (2 * r**2) + 0.5 * r**2 - k * r
    d = 1.0 / h**2 + V
    e = -0.5 / h**2 * np.ones(Nr - 1)
    return eigh_tridiagonal(d, e, select="i", select_range=(0, nlev - 1))[0]


def c2():
    p("=" * 78)
    p("C2  E(x)e Jahn-Teller: H = (p^2+x^2+y^2... )/2 + k (x sz + y sx), hbar = m = omega = 1")
    p("    adiabatic picture: lower sheet rho^2/2 - k rho, trough radius rho0 = k, depth -k^2/2")
    p("    prediction: E(j) ~ -k^2/2 + 1/2 + j^2/(2 k^2), j half-integer (pi Berry phase)")
    p("=" * 78)
    results = {}
    summary = []
    for k, Nmax in ((2.0, 60), (3.0, 60), (4.0, 60), (6.0, 90), (8.0, 120)):
        lv, cm, cm_alt, dim = jt_levels(k, Nmax)
        lvm, *_ = jt_levels(k, Nmax - 20, nev=6)
        lvp, *_ = jt_levels(k, Nmax + 20, nev=6)
        p(f"  k = {k:g}  (basis n_x+n_y <= {Nmax}, dim {dim}):")
        p(f"    max|[H, L_z + sy/2]| = {cm:.1e}    max|[H, L_z - sy/2]| = {cm_alt:.2f}  (sign convention check)")
        p(f"    convergence of E0: Nmax={Nmax - 20} {lvm[0][0]:.12f}, {Nmax} {lv[0][0]:.12f}, "
          f"{Nmax + 20} {lvp[0][0]:.12f}")
        base = -k**2 / 2 + 0.5
        # lowest-radial band: first occurrence of each |j|
        band = {}
        for E, jj, deg, spl in lv:
            aj = round(abs(jj) * 2) / 2
            if aj not in band:
                band[aj] = (E, jj, deg, spl)
        p("     |j|   deg  j values(raw)   E_exact          E_adiab(GP,|j|)   j^2/(2k^2) formula   E-E_formula")
        rows = []
        for aj in sorted(band)[:7]:
            E, jj, deg, spl = band[aj]
            jraw = sorted({float(round(x[1], 10)) for x in lv if abs(x[0] - E) < 1e-8})
            Ead = radial_adiabatic(k, aj, 1)[0]
            Ef = base + aj**2 / (2 * k**2)
            p(f"    {aj:4.1f}   {deg}   {str(jraw):16s} {E:.10f}   {Ead:.10f}     {Ef:.10f}        {E - Ef:+.2e}")
            rows.append((aj, E, Ead, Ef))
        # ratio test
        Eh = {aj: E for aj, E, _, _ in rows}
        r = (Eh[2.5] - Eh[0.5]) / (Eh[1.5] - Eh[0.5])
        # counterfactual: no geometric phase, m integer
        Eint = {m: radial_adiabatic(k, m, 1)[0] for m in range(0, 7)}
        ri = (Eint[2] - Eint[0]) / (Eint[1] - Eint[0])
        p(f"    band ratio (E_5/2 - E_1/2)/(E_3/2 - E_1/2) = {r:.5f}   (ideal rotor: 3 for half-integer j);"
          f"  integer-m model (E_2-E_0)/(E_1-E_0) = {ri:.5f} (ideal 4)")
        p(f"    counterfactual (adiabatic, NO geometric phase, integer m): E(m=0) = {Eint[0]:.10f} (non-degenerate),"
          f" E(1) = {Eint[1]:.10f}, E(2) = {Eint[2]:.10f}")
        rz = Eh[0.5] - Eint[0]
        p(f"    rotational zero-point energy  E_exact(j=1/2) - E_noGP(m=0) = {rz:.6f};  1/(8k^2) = {1 / (8 * k**2):.6f};"
          f"  ratio {rz * 8 * k**2:.4f}")
        p(f"    E_exact(1/2) - (-k^2/2 + 1/2) = {Eh[0.5] - base:.6f}  (vs 1/(8k^2) = {1 / (8 * k**2):.6f})")
        dGP = max(abs(E - Ead) for aj, E, Ead, _ in rows if aj <= 2.5)
        p(f"    exact vs adiabatic+GP (|j|<=5/2): max |dE| = {dGP:.2e};  vs adiabatic integer-m ground: "
          f"{abs(Eh[0.5] - Eint[0]):.2e}")
        pred = 1 + 3 / (2 * k**2) + 7 / (2 * k**4)
        summary.append((k, rz * 8 * k**2, pred, r, ri, dGP, abs(Eh[0.5] - Eint[0])))
        results[k] = dict(rows=rows, Eint=Eint, base=base, lv=lv)
    p("  summary:   k   ZPE_rot*8k^2   pred 1+3/2k^2+7/2k^4   band ratio (->3)   int-model ratio (->4)"
      "   |exact-GP model|   |exact-noGP ground|")
    for k, z, pr, r, ri, dgp, dno in summary:
        p(f"           {k:3g}   {z:.5f}        {pr:.5f}                {r:.5f}            {ri:.5f}"
          f"             {dgp:.1e}           {dno:.1e}")
    return results


def figure(gs, lev, res):
    import matplotlib.pyplot as plt
    style()
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    ax = axes[0]
    gg = np.linspace(0, 2 * np.pi, 400)
    n = np.arange(-3, 4)
    ex = np.sort(0.5 * (n[None, :] + gg[:, None] / (2 * np.pi))**2, axis=1)
    ax.plot(gg / np.pi, ex[:, 0], color=SERIES[0], label="ground: ½(γ/2π)², exact")
    ax.plot(gg / np.pi, ex[:, 1], color=SERIES[1], label="first excited, exact")
    ax.plot(gs[::2] / np.pi, lev[::2, 0], "o", ms=3.5, color=SERIES[0], label="finite differences (N = 400)")
    ax.plot(gs[::2] / np.pi, lev[::2, 1], "s", ms=3.0, color=SERIES[1], label="finite differences, 1st excited")
    ax.annotate("γ = π: E₀ = ħ²/8I,\ndoubly degenerate", xy=(1, 0.125), xytext=(0.72, 0.3),
                fontsize=8, color=INK2, arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
    ax.set_xlabel("twist / flux / Berry phase γ   [units of π]")
    ax.set_ylabel("energy   [ħ²/I]")
    ax.set_ylim(-0.02, 0.55)
    ax.set_title("Ring with phase γ around the loop")
    ax.legend(loc="upper left", fontsize=7)

    ax = axes[1]
    jj = np.linspace(-3, 3, 400)
    ax.plot(jj, 4 * jj**2, color=INK2, lw=1.0, label="rotor law 4j²  (= j²/2ρ₀² in these units)")
    marks = {2.0: "^", 3.0: "s", 4.0: "o", 8.0: "D"}
    for (k, r), col in zip(((kk, res[kk]) for kk in (2.0, 3.0, 4.0, 8.0)), SERIES):
        js, ys = [], []
        for aj, E, Ead, Ef in r["rows"]:
            for sg in (+1, -1):
                js.append(sg * aj)
                ys.append((E - r["base"]) * 8 * k**2)
        ax.plot(js, ys, marks[k], color=col, ms=5.5, ls="none",
                label=f"exact vibronic levels, k = ρ₀ = {k:g}")
    r = res[4.0]
    mi = np.arange(-2, 3)
    yi = [(r["Eint"][abs(m)] - r["base"]) * 8 * 16 for m in mi]
    ax.plot(mi, yi, "o", mfc="none", color=SERIES[4], ms=8, mew=1.5,
            label="counterfactual: no π phase (integer j), k = 4", zorder=5)
    ax.annotate("ground doublet j = ±½:\nrotational zero-point energy\n= 1/(8ρ₀²) (value 1 here)",
                xy=(0.5, 1.0), xytext=(-0.75, 12.5), fontsize=7.5, color=INK2,
                arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
    ax.annotate("without the π: single\nground state at j = 0", xy=(0, 0), xytext=(-2.75, 5.5), fontsize=7.5,
                color=INK2, arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
    ax.set_xlim(-2.9, 2.9)
    ax.set_ylim(-1.5, 30)
    ax.set_xlabel("pseudo-angular momentum j = L_z + ½σ_y")
    ax.set_ylabel("(E − (−k²/2 + ½)) / (1/8k²)")
    ax.set_title("E⊗e Jahn–Teller: π Berry phase → half-integer j")
    ax.legend(loc="upper center", fontsize=6.6)
    save(fig, "k3/sa3/ring_jt.png")


if __name__ == "__main__":
    (Path(__file__).resolve().parents[2].parent / "figures" / "k3" / "sa3").mkdir(parents=True, exist_ok=True)
    gs, lev = c1()
    res = c2()
    figure(gs, lev, res)
    (HERE / "ring_jt_out.txt").write_text("\n".join(OUT) + "\n")
    print(f"  text -> {HERE / 'ring_jt_out.txt'}")
