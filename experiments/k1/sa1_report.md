# K1.sa1 report: H1 (π-rhythm of the energy split) and H4 (virial shares)

Scripts (run from the project root, deterministic, about 15 s total, under 0.5 GB):
- `experiments/k1/sa1_integrators.py`: Yoshida triple-jump S2/S4/S6 in numba (Yoshida 1990, Phys. Lett. A 150, 262). The measured order is 2.00/4.00/6.00, and S6 matches the exact Jacobi pendulum orbit to 1e-13.
- `experiments/k1/sa1_h1_split.py`, `experiments/k1/sa1_h1_scan.py` (H1), and `experiments/k1/sa1_h4_virial.py` (H4).

Energy errors (max relative):
- Every smooth potential: ≤ 1.6e-12.
- Piecewise-harmonic well: 2e-8, because the kink in V'' costs S6 its order. The exact solution is used for its Fourier analysis.
- V = |x|: an exact event-driven flow is used (1e-13). Fixed-step S6 would give 1e-3, because the force jumps at x = 0.

## H1: split s(t) = K/E, odd-harmonic weight A_odd (`sa1_h1_split.py`, `sa1_h1_scan.py`)
1. **VERIFIED: symmetric wells repeat the split every T/2.** Tested: harmonic, pendulum θ0 = 0.1/2.5/3.1, quartic.
   - A_odd ≤ 7e-22 and D(T/2) = max|s(t+T/2) − s(t)| ≤ 6e-11.
   - Simulated period vs exact: T_sim/T − 1 ≤ 1.2e-11. Trajectory vs the exact Jacobi/cn solution: ≤ 4e-10.
   - "π in phase" here means half a turn of the angle variable.
2. **VERIFIED: asymmetric wells repeat the split only every T.**

   | potential (E = 0.5) | A_odd | D(T/2) | D(T) |
   |---|---|---|---|
   | Morse | 0.729 | 0.90 | ≤ 1e-13 |
   | Toda | 0.194 | 0.48 | ≤ 1e-13 |
   | piecewise k₁=1, k₂=4 | 0.252 | 0.56 | ≤ 1e-13 |

3. **ESTABLISHED (elementary) + VERIFIED: every libration is time-reversal symmetric, K(T/2+u) = K(T/2−u).** The residual is ≤ 4e-11 in all cases, including the asymmetric ones.
   - So s = 0 every T/2 in every well. The two half-periods are time-mirrors of each other.
   - Mirror symmetry of V upgrades this to K(t+T/2) = K(t).
4. **Criterion, derived here: K(t+T/2) = K(t) ⇔ x_R′(V) = |x_L′(V)| for all V < E**, i.e. V is mirror-symmetric about its minimum over the range the orbit explores. The period T(E) depends only on the width x_R − x_L (Landau–Lifshitz, *Mechanics*, determining a potential from its period; §12, section number to verify).
   - Decisive test, "shear pairs" with identical T(E) at every energy:
     - piecewise k₁=1, k₂=4 vs harmonic k = 16/9 (T = 3π/2): A_odd 0.252 vs 1e-28.
     - Morse vs tanh²x (T = 2π/√(2(1−E))): A_odd 0.359/0.838 at E = 0.2/0.8, vs ≤ 1e-27.
   - Status: NEW-OBSERVATION, low confidence that it is new. It is likely folklore; I found no statement of it.
5. **REFUTED: "E ∝ amplitude² causes the T/2 rhythm".**
   - The piecewise well is isochronous with E ∝ A² on each side, yet A_odd = 0.252426 at every E (integrator check at E = 1e-3, 1 and 1e3).
   - The quartic has E ∝ A⁴, yet its split period is T/2.
   - The cause is mirror symmetry.
6. **Bonus, VERIFIED: the rotating pendulum (E = 2.5) has a symmetric V, yet its split period is the full rotation (A_odd = 0.963).** The mirror maps this orbit onto the counter-rotating orbit, not onto itself. The precise condition is a symmetry that maps the orbit to itself shifted by half a period.
7. **Prediction (Lindstedt, posted before the run) VERIFIED: A_odd ≈ 16α²E/ω₀⁶**, with the leading odd harmonic coming from the cubic term αx³.
   - Morse: 2E. Measured ratio A_odd/pred = 1.000000 − 0.500E.
   - Toda: (4/9)E. Measured ratio = 1.000000 − 0.274E.
   - Local slope 0.9999 at E = 1e-4.

## H4: virial shares (`sa1_h4_virial.py`)
1. **VERIFIED: power-law wells U = |x|ⁿ give ⟨K⟩/E = n/(n+2).** Averaging window 40.3 periods:

   | n | ⟨K⟩/E measured | n/(n+2) |
   |---|---|---|
   | 1 | 0.333929 | 1/3 |
   | 2 | 0.500580 | 1/2 |
   | 4 | 0.667079 | 2/3 |
   | 6 | 0.750310 | 3/4 |

   - The deviations (3–6e-4) are exactly the boundary term [x·p]₀ᵂ/((n+2)EW), to ≤ 2e-13.
   - Error bar from 2·max|xp|/((n+2)EW): about 2e-3. Over exactly 40 periods the deviation is ≤ 1e-13.
   - ⟨U⟩/E = 2/(n+2) holds likewise.
   - Source: the virial theorem (Landau–Lifshitz *Mechanics* §10 and Goldstein ch. 3; section numbers to verify).
2. **VERIFIED: Kepler (2D, window 20.3 periods) gives ⟨K⟩/E = −1 and ⟨U⟩/E = 2.**
   - Measured ⟨K⟩/E: −1.000000000 (e = 0), −0.99228 (e = 0.5), −0.98750 (e = 0.9).
   - Error bars: 2e-14, 1.6e-2, 2.8e-2. Deviation minus boundary term: ≤ 7e-13.
3. **Pendulum, derived from ⟨K⟩ = J/(2T): ⟨K⟩/E = [E(k)/K(k) − (1−k²)]/k², with k = sin(θ0/2).**
   - Simulation matches to ≤ 6e-14 for θ0 = 0.1 … 3.14.
   - The share is 1/2 − k²/16 at small amplitude and goes to 0 at the separatrix (0.117 at θ0 = 3.14).
   - Morse, derived: ⟨K⟩/E = u/(1+u) with u = √(1−E). Simulation matches to ≤ 1e-14.
   - Status: VERIFIED.
   - Caveat: these shares vary continuously over (0, 1/2]. At *some* amplitude they hit every rational and every "π-number" in that range, so a match at a hand-picked amplitude means nothing.
4. **Is any share π-related?**
   - Power laws and Kepler: no. The shares are rationals set by n (prediction held).
   - One honest exception: the self-complementary point θ0 = 90° (k² = 1/2). There, Legendre's relation (DLMF 19.7.1, to verify) gives ⟨K⟩/E = π/(2K(1/√2)²) = π/ϖ² = AGM(1,√2)²/π = 0.456946581044463625. This agrees to 20 digits; the simulation gives 0.45694658104.
   - This was derived, not searched. The π comes from Legendre's relation tying the elliptic periods together, paired with ϖ² (ϖ is the lemniscate constant). It is not a "π share" in the user's sense.
5. **Time-at-share, derived from dt ∝ dx/v: for |x|ⁿ, s ~ Beta(1/2, 1/n), whose mean n/(n+2) reproduces the virial share.** Morse has CDF F(s) = (2/π)·arctan√(s/((1−s)(1−E))).
   - KS distance vs theory: 7.6e-6 (the 2¹⁸-sample floor) for harmonic (arcsine), quartic, |x| and Morse at E = 0.8.
   - KS distance vs arcsine: 0.23 (quartic), 0.21 (|x|), 0.25 (Morse).
   - The normaliser is B(1/2, 1/n) = n∫₀¹dt/√(1−tⁿ): 2 (n = 1), **π (n = 2)**, 2ϖ = 5.2441 (n = 4), 7.2860 (n = 6).
   - So the π in 1/(π√(s(1−s))) is the length of the half circle: s = sin²φ with φ uniform on [0, π). Equivalently, it is the oscillator's half-period π/ω.
   - Other wells carry their own constant (ϖ for the quartic, the plain number 2 for |x|). Morse keeps π because it is secretly harmonic: e^x is linear in cos ωt.

## Caveats
- The criterion assumes a single well with monotone branches.
- KS for the quartic must be computed on U/E, not on 1 − K/E. A 1e-13 roundoff in s otherwise misplaces about 2e-4 of probability in the (1−s)^(−3/4) tail.

## Figures (all checked by eye)
- `figures/k1/sa1_h1_split.png`: s(t) and s(t+T/2) over two periods, 8 wells.
- `figures/k1/sa1_h1_aodd_scan.png`: A_odd vs E, log-log, with the predictions.
- `figures/k1/sa1_h4_shares.png`: shares vs n with the n/(n+2) curve, plus Kepler.
- `figures/k1/sa1_h4_pendulum_morse.png`: ⟨K⟩/E vs E/E_sep.
- `figures/k1/sa1_h4_time_at_share.png`: time-at-share histograms vs theory and arcsine.
