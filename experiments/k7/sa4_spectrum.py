"""K7.sa4 P1: the Dirac Landau levels read off the dynamics (autocorrelation), per ladder of the conserved beta Sigma_z.

A broad positive-energy packet at rest (b = 0.05, sigma = 2 l_B, spin along x; LL content P(n) = (1 - t^2) t^(2n),
t = 0.6) is propagated with the exact Chebyshev propagator. The partial autocorrelations
    C_up(t) = <psi0_(0,3) | psi(t)_(0,3)>   (beta Sigma_z = +1: 'up' ladder),  C_dn(t) = <psi0_(1,2) | psi(t)_(1,2)>
are sums of exp(-i E t) over the levels present; a matrix pencil extracts the energies, which are compared with
E(n, down) = sqrt(1 + 2bn) and E(n, up) = sqrt(1 + 2b(n+1)) (q = -1). Sampling T_c/80 = 1.57 < pi/E_max: no aliasing.
Usage: .venv/bin/python experiments/k7/sa4_spectrum.py   (about 40 s)
"""
import time

import numpy as np

from sa4_core import Field, grid_for, lb, matrix_pencil, positive_packet, save_json


def main():
    b = 0.05
    Tc = 2 * np.pi / b
    sigma = 2 * lb(b)
    g = grid_for(b, sigma)
    fld = Field(g, b)
    psi0, info = positive_packet(fld, sigma, chi=(1, 1))
    print(f"  {g}, neg weight {info['neg_weight']:.1e}", flush=True)
    dt_obs = Tc / 80
    n_obs = 8 * 80
    t0 = time.time()
    ts, Cup, Cdn = [0.0], [], []

    def part(p, comps):
        return complex(sum(np.sum(np.conj(psi0[c]) * p[c]) for c in comps) * g.dA)

    psi = psi0.copy()
    Cup.append(part(psi, (0, 3)))
    Cdn.append(part(psi, (1, 2)))
    for i in range(1, n_obs + 1):
        psi = fld.cheb_evolve(psi, dt_obs)
        ts.append(i * dt_obs)
        Cup.append(part(psi, (0, 3)))
        Cdn.append(part(psi, (1, 2)))
    t = np.array(ts)
    print(f"  propagated 8 T_c in {time.time() - t0:.1f} s", flush=True)
    out = dict(b=b, sigma=sigma, N=g.N, L=g.L, ladders={})
    for nm, C, shift in (("up", np.array(Cup), 1), ("dn", np.array(Cdn), 0)):
        w, c, d, _ = matrix_pencil(t, C, n_max=10, rcond=1e-13)
        keep = np.abs(c) > 1e-9
        E_meas = np.sort(-w[keep])                      # C ~ exp(-i E t)
        n = np.arange(len(E_meas))
        E_ex = np.sqrt(1 + 2 * b * (n + shift))
        out["ladders"][nm] = dict(E_measured=E_meas.tolist(), E_exact=E_ex.tolist(),
                                  weights=np.abs(c[keep])[np.argsort(-w[keep])].tolist(),
                                  max_abs_dev=float(np.abs(E_meas - E_ex)[:6].max()))
        print(f"  ladder {nm}: measured E = {np.round(E_meas[:7], 10)}")
        print(f"             exact    E = {np.round(E_ex[:7], 10)}   max |dev| (first 6) = "
              f"{np.abs(E_meas - E_ex)[:6].max():.1e}")
    print("  degeneracy E(n, up) = E(n+1, down): up[0..4] - dn[1..5] =",
          np.round(np.array(out["ladders"]["up"]["E_measured"][:5]) - np.array(out["ladders"]["dn"]["E_measured"][1:6]), 12))
    out["runtime"] = time.time() - t0
    save_json(out, "sa4_spectrum.json")


if __name__ == "__main__":
    main()
