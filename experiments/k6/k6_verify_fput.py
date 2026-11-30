"""K6 lead: independent re-check of sa4's FPUT verdicts with code written from scratch.

Nothing is imported from experiments/k1/fput.py or experiments/k6/sa4_*.py. Different choices on purpose:
  - kick-drift-kick (KDK) leapfrog inside the Yoshida-4 triple jump (fput.py / sa4 use drift-kick-drift),
  - force written bond by bond, own mode transform, own initial-state construction and RNG stream,
  - mode energies sampled every 10.3 time units (not every unit).

Model (as K1/sa4): fixed-end FPUT, N = 32, H = sum p^2/2 + sum_bonds [r^2/2 + a r^3/3 + b r^4/4], energy E = eps*N.
Checks:
  alpha: a=1, eps=1e-3, start = mode 1 + 1e-8 of the energy spread over the other modes (random phases),
         KDK-Yoshida-4 at dt = 0.1, three seeds (lead's own seeds 101, 102, 103), to t = 5e8, in two chunks.
  beta : b=1, eps=0.01, pure mode-1 start, dt = 0.1, to t = 1e7 (one chunk): frozen shares in modes 1/3/5/7.

Run from the project root (single-threaded; each call <= ~4.5 min):
    OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python experiments/k6/k6_verify_fput.py alpha <seed> <t_end>
    OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python experiments/k6/k6_verify_fput.py beta
    OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python experiments/k6/k6_verify_fput.py report
Example campaign: `alpha 101 2.5e8` then `alpha 101 5e8` (continues from the checkpoint), same for 102, 103.
Checkpoints: experiments/k6/k6_verify_ckpt/*.npz
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit

HERE = Path(__file__).resolve().parent
CK = HERE / "k6_verify_ckpt"
CK.mkdir(exist_ok=True)
N = 32
DT = 0.1
SAMPLE_STEPS = 103          # sample every 10.3 time units
MARKS = [1e5, 1e6, 1e7, 3e7, 1e8, 2.5e8, 5e8]   # each window [m/2, m] lies inside one mark interval

j = np.arange(1, N + 1)
S = np.sqrt(2.0 / (N + 1)) * np.sin(np.outer(j, j) * np.pi / (N + 1))   # symmetric, S @ S = 1
W = 2.0 * np.sin(j * np.pi / (2.0 * (N + 1)))
CBRT2 = 2.0 ** (1.0 / 3.0)
Y1 = 1.0 / (2.0 - CBRT2)
Y0 = -CBRT2 / (2.0 - CBRT2)


@njit(cache=False)
def forces(q, a, b, out):
    n = q.size
    # bond 0: r = q[0] - 0 ; bond n: r = 0 - q[n-1]
    left = q[0]
    dl = left + a * left * left + b * left * left * left
    for i in range(n):
        right = (q[i + 1] if i + 1 < n else 0.0) - q[i]
        dr = right + a * right * right + b * right * right * right
        out[i] = dr - dl          # -V'(r_left) + V'(r_right)
        dl = dr


@njit(cache=False)
def energy(q, p, a, b):
    n = q.size
    e = 0.0
    prev = 0.0
    for i in range(n + 1):
        cur = q[i] if i < n else 0.0
        r = cur - prev
        e += r * r / 2 + a * r * r * r / 3 + b * r * r * r * r / 4
        prev = cur
    for i in range(n):
        e += p[i] * p[i] / 2
    return e


@njit(cache=False)
def run(q, p, a, b, dt, nsamp, steps_per, Smat, w, acc_all, acc_win, win_from_sample):
    """KDK Yoshida-4. Accumulates mode energies into acc_all (every sample) and acc_win (samples >= win_from_sample)."""
    n = q.size
    f = np.empty(n)
    c = (Y1 * dt, Y0 * dt, Y1 * dt)
    forces(q, a, b, f)
    for s in range(nsamp):
        for _ in range(steps_per):
            for k in range(3):
                h = c[k]
                for i in range(n):
                    p[i] += 0.5 * h * f[i]
                for i in range(n):
                    q[i] += h * p[i]
                forces(q, a, b, f)
                for i in range(n):
                    p[i] += 0.5 * h * f[i]
        # mode energies
        for kk in range(n):
            Q = 0.0
            P = 0.0
            for i in range(n):
                Q += Smat[kk, i] * q[i]
                P += Smat[kk, i] * p[i]
            ek = 0.5 * (P * P + w[kk] * w[kk] * Q * Q)
            acc_all[kk] += ek
            if s >= win_from_sample:
                acc_win[kk] += ek


def init_state(a, b, eps, seed, noise):
    rng = np.random.default_rng(seed)
    E = eps * N
    e = np.zeros(N)
    e[0] = 1.0 - noise
    if noise > 0:
        e[1:] = noise / (N - 1)
    ph = rng.uniform(0, 2 * np.pi, N)
    ph[0] = 0.0                                  # mode 1 starts as a pure displacement
    amp = np.sqrt(2 * e) / W                     # E_k = w^2 A^2 / 2 at unit total
    Q = amp * np.cos(ph)
    P = -W * amp * np.sin(ph)
    q0, p0 = S @ Q, S @ P
    lo, hi = 0.0, 10.0 * np.sqrt(E)              # scale so the FULL nonlinear H equals E
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if energy(mid * q0, mid * p0, a, b) < E:
            lo = mid
        else:
            hi = mid
    s = 0.5 * (lo + hi)
    return s * q0, s * p0, E


def xi(shares):
    shares = shares / shares.sum()
    m = shares > 0
    return float(np.exp(-(shares[m] * np.log(shares[m])).sum()) / N)


def campaign(name, a, b, eps, seed, noise, t_end):
    path = CK / f"{name}.npz"
    if path.exists():
        d = dict(np.load(path))                 # own checkpoint; plain arrays + a JSON string, no pickle
        q, p, t = d["q"], d["p"], float(d["t"])
        acc, E0 = d["acc"], float(d["E0"])
        marks = json.loads(str(d["marks"]))
    else:
        q, p, E0 = init_state(a, b, eps, seed, noise)
        t, acc, marks = 0.0, np.zeros(N), []
    Δ = SAMPLE_STEPS * DT
    t0 = time.time()
    maxerr = float(d["maxerr"]) if path.exists() else 0.0
    for m in MARKS:
        if m <= t + 1e-6 or m > t_end * (1 + 1e-9):
            continue
        # integrate from t to m, also accumulating the window [m/2, m] in a separate pass-through accumulator:
        nsamp = int(round((m - t) / Δ))
        win_from = max(0, int(round((m / 2 - t) / Δ)))
        acc_win = np.zeros(N)
        # window sums before t (if m/2 < t) are not available from earlier chunks; flag it
        win_ok = (m / 2) >= t - Δ          # chunk boundaries sit on the sample grid, within one sample of m/2
        acc_chunk = np.zeros(N)
        run(q, p, a, b, DT, nsamp, SAMPLE_STEPS, S, W, acc_chunk, acc_win, win_from)
        acc = acc + acc_chunk
        t = t + nsamp * Δ
        err = abs(energy(q, p, a, b) - E0) / E0
        maxerr = max(maxerr, err)
        cum = acc / acc.sum()
        rec = dict(t=t, xi_cum=xi(cum), hi=float(cum[8:].sum()), err=err,
                   xi_win=xi(acc_win) if win_ok else float('nan'),
                   hi_win=float(acc_win[8:].sum() / acc_win.sum()) if win_ok else float('nan'),
                   low4=[float(x) for x in cum[[0, 2, 4, 6]]], acc=[float(x) for x in acc])
        marks.append(rec)
        print(f"  {name}: t={t:.3g}  xi_cum={rec['xi_cum']:.3f}  xi_win[t/2,t]={rec['xi_win']:.3f}  "
              f"modes9-32 cum={rec['hi']:.3f} win={rec['hi_win']:.3f}  relerr={err:.1e}  ({time.time()-t0:.0f} s)",
              flush=True)
        np.savez(path, q=q, p=p, t=t, acc=acc, E0=E0, maxerr=maxerr, marks=json.dumps(marks))
    return marks


def report():
    for f in sorted(CK.glob("*.npz")):
        d = np.load(f)
        print(f"{f.stem}: t={float(d['t']):.3g}, max relerr {float(d['maxerr']):.1e}")
        for r in json.loads(str(d["marks"])):
            extra = f"  shares modes 1/3/5/7 = {np.round(r['low4'], 4)}" if f.stem.startswith("beta") else ""
            print(f"    t={r['t']:.3g}  xi_cum={r['xi_cum']:.3f}  xi_win={r['xi_win']:.3f}  "
                  f"modes9-32 cum={r['hi']:.3f} win={r['hi_win']:.3f}{extra}")


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "alpha":
        seed, t_end = int(sys.argv[2]), float(sys.argv[3])
        campaign(f"alpha_s{seed}", 1.0, 0.0, 1e-3, seed, 1e-8, t_end)
    elif what == "beta":
        campaign("beta_mode1", 0.0, 1.0, 1e-2, 0, 0.0, 1e7)
    else:
        report()
