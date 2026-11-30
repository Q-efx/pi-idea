"""K6.sa3 - B1: quantum equalisation in a random-field XXZ chain (and a GOE reference).

H = J sum_i (Sx_i Sx_{i+1} + Sy_i Sy_{i+1} + Delta Sz_i Sz_{i+1}) + sum_i h_i Sz_i,  h_i ~ U[-W, W],
open ends, J = Delta = 1, sector Sz_total = 0, dimension D = C(N, N/2) (70, 252, 924, 3432).
Full exact diagonalisation (dense). Starts: the Neel state and 'mid' configurations (product basis states
whose energy <s|H|s> is closest to the infinite-temperature energy Tr H / D).

Measured per (N, W, realisation, start):
  <r> (level-spacing ratio, middle half of the spectrum);
  snapshot shares p_s(t) = |<s|psi(t)>|^2 and the equality meter e^S / D (S = Shannon entropy) vs t;
  diagonal-ensemble (time-averaged) shares m_s = sum_n |c_n|^2 |<s|n>|^2 and e^{S_m}/D;
  pooled late-time samples of D p_s and p_s/m_s (Porter-Thomas test);
  eigenvector shares (middle eigenvectors), raw and divided by the local mean;
  local observables Sz_i and bond energies: diagonal ensemble vs canonical (beta from <H>) vs microcanonical.
GOE reference: real symmetric Gaussian matrix of the same D, start = basis vector.
Predictions: research/SCRATCHPAD.md [K6.sa3] 14:59 (Q5, Q6), posted before this ran.
Run from the project root:  .venv/bin/python experiments/k6/sa3_chain.py        (~3-4 min)
Writes experiments/k6/sa3_chain_results.npz (read by sa3_chain_plots.py).
"""
import sys
import time
from math import comb
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "experiments/k6/sa3_chain_results.npz"
J, DELTA = 1.0, 1.0
NS = [8, 10, 12, 14]
WS = [0.5, 1.0, 8.0]
NREAL = {8: 60, 10: 30, 12: 10, 14: 4}
TIMES = np.concatenate([[0.0], np.geomspace(0.02, 2000, 70)])
LATE = np.linspace(200, 2000, 24)  # times for pooled snapshot statistics
GAMMA = np.euler_gamma


def basis(N):
    st = np.array([s for s in range(1 << N) if bin(s).count("1") == N // 2], dtype=np.int64)
    idx = -np.ones(1 << N, dtype=np.int64)
    idx[st] = np.arange(st.size)
    spins = ((st[:, None] >> np.arange(N)) & 1).astype(float) - 0.5
    return st, idx, spins


def hamiltonian(N, h, st, idx, spins):
    D = st.size
    H = np.zeros((D, D))
    diag = J * DELTA * np.sum(spins[:, :-1] * spins[:, 1:], axis=1) + spins @ h
    H[np.arange(D), np.arange(D)] = diag
    bonds = []
    for i in range(N - 1):
        m = spins[:, i] != spins[:, i + 1]
        rows = np.where(m)[0]
        cols = idx[st[rows] ^ ((1 << i) | (1 << (i + 1)))]
        H[rows, cols] = J / 2
        bonds.append((rows, cols))
    return H, diag, bonds


def r_mean(E):
    E = np.sort(E)
    D = E.size
    e = E[D // 4: 3 * D // 4]
    s = np.diff(e)
    s1, s2 = s[:-1], s[1:]
    ok = np.maximum(s1, s2) > 0
    return np.mean(np.minimum(s1, s2)[ok] / np.maximum(s1, s2)[ok])


def eigen_obs(V, spins, bonds):
    """<n|Sz_i|n> (N x D) and <n|bond_i|n> ((N-1) x D)."""
    V2 = V ** 2
    sz = spins.T @ V2
    be = []
    for i, (rows, cols) in enumerate(bonds):
        diag_i = J * DELTA * spins[:, i] * spins[:, i + 1]
        be.append(diag_i @ V2 + (J / 2) * np.einsum("ij,ij->j", V[rows], V[cols]))
    return sz, np.array(be)


def canonical(E, Onn, E0):
    Em = E - E.mean()

    def u(b):
        w = np.exp(-b * (Em - Em.min() if b > 0 else Em - Em.max()))
        return (w @ E) / w.sum() - E0
    lo, hi = -50.0, 50.0
    if u(lo) * u(hi) > 0:
        return np.nan, np.full(Onn.shape[0], np.nan)
    b = brentq(u, lo, hi, xtol=1e-12)
    w = np.exp(-b * (Em - Em.min() if b > 0 else Em - Em.max()))
    return b, (Onn @ w) / w.sum()


def micro(E, Onn, E0, K):
    k = np.argsort(np.abs(E - E0))[:K]
    return Onn[:, k].mean(axis=1)


def analyse_start(E, V, c, D, hist=False):
    """time series of e^S/D, diagonal shares, pooled samples."""
    m = (V ** 2) @ (c ** 2)
    Sm = -np.sum(m[m > 0] * np.log(m[m > 0]))
    meter_t = np.empty(TIMES.size)
    for k, t in enumerate(TIMES):
        p = np.abs(V @ (c * np.exp(-1j * E * t))) ** 2
        p = p[p > 0]
        meter_t[k] = np.exp(-np.sum(p * np.log(p))) / D
    late_meter = []
    pool_raw, pool_scaled = [], []
    for t in LATE:
        p = np.abs(V @ (c * np.exp(-1j * E * t))) ** 2
        q = p[p > 0]
        late_meter.append(np.exp(-np.sum(q * np.log(q))) / D)
        if hist:
            pool_raw.append(D * p)
            pool_scaled.append(p / m)
    out = dict(meter_t=meter_t, diag_meter=np.exp(Sm) / D, late_meter=np.array(late_meter),
               Deff=1 / np.sum(c ** 4), m=m)
    if hist:
        out["pool_raw"] = np.concatenate(pool_raw)
        out["pool_scaled"] = np.concatenate(pool_scaled)
    return out


def main():
    t_all = time.time()
    rng = np.random.default_rng(14)
    res = {}
    for N in NS:
        st, idx, spins = basis(N)
        D = st.size
        neel = sum(1 << i for i in range(0, N, 2))
        s_neel = idx[neel]
        for W in WS:
            t0 = time.time()
            R = []
            rec = {k: [] for k in ["meter_t_neel", "meter_t_mid", "diag_neel", "diag_mid", "late_neel",
                                   "late_mid", "deff_neel", "deff_mid", "eig_meter", "eig_meter_scaled",
                                   "dev_can_sz", "dev_mc_sz", "dev_can_b", "dev_mc_b", "beta_neel",
                                   "imb_neel_DE", "dev_can_sz_neel", "dev_mc_sz_neel", "dev_can_b_neel",
                                   "dev_mc_b_neel", "return_neel", "return_mid"]}
            hist_store = {}
            for r in range(NREAL[N]):
                h = rng.uniform(-W, W, N)
                H, diag, bonds = hamiltonian(N, h, st, idx, spins)
                E, V = np.linalg.eigh(H)
                R.append(r_mean(E))
                sz_nn, be_nn = eigen_obs(V, spins, bonds)
                Onn = np.vstack([sz_nn, be_nn])
                Kmc = max(8, int(round(0.02 * D)))
                # mid starts: 3 configurations with <s|H|s> closest to Tr H / D (not Neel)
                order = np.argsort(np.abs(diag - diag.mean()))
                cands = [s for s in order[:12] if s != s_neel]
                mids = rng.choice(cands, size=3, replace=False)
                # eigenvector shares (middle 10% of eigenvectors, at most 200)
                lo, hi = int(0.45 * D), int(0.55 * D)
                sel = np.arange(lo, max(hi, lo + 4))[:200]
                V2 = V ** 2
                em, ems = [], []
                for nidx in sel:
                    q = V2[:, nidx]
                    em.append(np.exp(-np.sum(q[q > 0] * np.log(q[q > 0]))) / D)
                    a, b = max(0, nidx - 20), min(D, nidx + 21)
                    loc = V2[:, a:b].mean(axis=1)
                    loc = loc / loc.sum()
                    ems.append(np.exp(-np.sum(loc * np.log(loc))) / D)
                rec["eig_meter"].append(np.mean(em))
                rec["eig_meter_scaled"].append(np.mean(ems))
                if r == 0:
                    nidx = sel[len(sel) // 2]
                    a, b = max(0, nidx - 20), min(D, nidx + 21)
                    loc = V2[:, a:b].mean(axis=1)
                    hist_store["eig_raw"] = np.concatenate([D * V2[:, k] for k in sel[:20]])
                    hist_store["eig_scaled"] = np.concatenate(
                        [V2[:, k] / V2[:, max(0, k - 20):min(D, k + 21)].mean(axis=1) for k in sel[:20]])
                # Neel start
                c = V[s_neel]
                o = analyse_start(E, V, c, D, hist=(r == 0))
                rec["meter_t_neel"].append(o["meter_t"])
                rec["diag_neel"].append(o["diag_meter"])
                rec["late_neel"].append(o["late_meter"].mean())
                rec["deff_neel"].append(o["Deff"])
                rec["return_neel"].append(o["m"][s_neel] * D)
                if r == 0:
                    hist_store["neel_raw"] = o["pool_raw"]
                    hist_store["neel_scaled"] = o["pool_scaled"]
                E0 = c ** 2 @ E
                de = Onn @ (c ** 2)
                b, can = canonical(E, Onn, E0)
                mc = micro(E, Onn, E0, Kmc)
                rec["beta_neel"].append(b)
                sgn = np.array([(-1) ** i for i in range(N)])
                rec["imb_neel_DE"].append(2 * np.mean(sgn * de[:N]))
                rec["dev_can_sz_neel"].append(np.mean(np.abs(de[:N] - can[:N])))
                rec["dev_mc_sz_neel"].append(np.mean(np.abs(de[:N] - mc[:N])))
                rec["dev_can_b_neel"].append(np.mean(np.abs(de[N:] - can[N:])))
                rec["dev_mc_b_neel"].append(np.mean(np.abs(de[N:] - mc[N:])))
                # mid starts
                mt, dg, lt, dfs, dcs, dms, dcb, dmb, rt = [], [], [], [], [], [], [], [], []
                for j, s0 in enumerate(mids):
                    c = V[s0]
                    o = analyse_start(E, V, c, D, hist=(r == 0 and j == 0))
                    mt.append(o["meter_t"])
                    dg.append(o["diag_meter"])
                    lt.append(o["late_meter"].mean())
                    dfs.append(o["Deff"])
                    rt.append(o["m"][s0] * D)
                    if r == 0 and j == 0:
                        hist_store["mid_raw"] = o["pool_raw"]
                        hist_store["mid_scaled"] = o["pool_scaled"]
                    E0 = c ** 2 @ E
                    de = Onn @ (c ** 2)
                    b, can = canonical(E, Onn, E0)
                    mc = micro(E, Onn, E0, Kmc)
                    dcs.append(np.mean(np.abs(de[:N] - can[:N])))
                    dms.append(np.mean(np.abs(de[:N] - mc[:N])))
                    dcb.append(np.mean(np.abs(de[N:] - can[N:])))
                    dmb.append(np.mean(np.abs(de[N:] - mc[N:])))
                rec["meter_t_mid"].append(np.mean(mt, axis=0))
                rec["diag_mid"].append(np.mean(dg))
                rec["late_mid"].append(np.mean(lt))
                rec["deff_mid"].append(np.mean(dfs))
                rec["return_mid"].append(np.mean(rt))
                rec["dev_can_sz"].append(np.mean(dcs))
                rec["dev_mc_sz"].append(np.mean(dms))
                rec["dev_can_b"].append(np.mean(dcb))
                rec["dev_mc_b"].append(np.mean(dmb))
            key = f"N{N}_W{W:g}"
            res[key + "_r"] = np.array(R)
            for k, v in rec.items():
                res[key + "_" + k] = np.array(v)
            for k, v in hist_store.items():
                res[key + "_hist_" + k] = v
            fac_mid = np.mean(rec["late_mid"]) / (np.exp(GAMMA - 1) * np.mean(rec["diag_mid"]))
            print(f"N={N:2d} D={D:4d} W={W:4.1f} ({NREAL[N]} real., {time.time()-t0:5.1f} s): <r>={np.mean(R):.4f}"
                  f"  meter snap mid={np.mean(rec['late_mid']):.4f} diag mid={np.mean(rec['diag_mid']):.4f}"
                  f" (snap/(e^(g-1) diag) = {fac_mid:.4f})  snap Neel={np.mean(rec['late_neel']):.4f}"
                  f" diag Neel={np.mean(rec['diag_neel']):.4f}  eig={np.mean(rec['eig_meter']):.4f}"
                  f"  imbalance_DE={np.mean(rec['imb_neel_DE']):.3f} beta_Neel={np.nanmean(rec['beta_neel']):.3f}",
                  flush=True)
        # GOE reference
        t0 = time.time()
        g = {k: [] for k in ["r", "late", "diag", "eig", "meter_t", "deff", "ret"]}
        for r in range(max(2, NREAL[N] // 2)):
            A = rng.normal(size=(D, D))
            H = (A + A.T) / np.sqrt(2 * D)  # semicircle radius 2, spectral std ~ 1
            E, V = np.linalg.eigh(H)
            g["r"].append(r_mean(E))
            c = V[0]
            o = analyse_start(E, V, c, D, hist=(r == 0))
            g["late"].append(o["late_meter"].mean())
            g["diag"].append(o["diag_meter"])
            g["meter_t"].append(o["meter_t"])
            g["deff"].append(o["Deff"])
            g["ret"].append(o["m"][0] * D)
            V2 = V[:, int(0.45 * D):int(0.55 * D) + 1] ** 2
            g["eig"].append(np.mean([np.exp(-np.sum(q[q > 0] * np.log(q[q > 0]))) / D for q in V2.T]))
            if r == 0:
                res[f"GOE{D}_hist_raw"] = o["pool_raw"]
                res[f"GOE{D}_hist_eig"] = D * V2[:, :20].T.ravel()
        for k, v in g.items():
            res[f"GOE{D}_{k}"] = np.array(v)
        print(f"   GOE D={D:4d} ({time.time()-t0:4.1f} s): <r>={np.mean(g['r']):.4f}  meter snap={np.mean(g['late']):.4f}"
              f"  diag={np.mean(g['diag']):.4f}  snap/(e^(g-1) diag)={np.mean(g['late'])/(np.exp(GAMMA-1)*np.mean(g['diag'])):.4f}"
              f"  eig={np.mean(g['eig']):.4f}  D*m_start={np.mean(g['ret']):.3f}  Deff/D={np.mean(g['deff'])/D:.3f}",
              flush=True)
    res["TIMES"] = TIMES
    np.savez_compressed(OUT, **res)
    print(f"saved {OUT}  total {time.time()-t_all:.0f} s")


if __name__ == "__main__":
    main()
