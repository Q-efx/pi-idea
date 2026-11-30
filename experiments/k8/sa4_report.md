# K8.sa4 report: Part D, equalisation (D1–D4)

Subagent K8.sa4, 2026-11-30, 19:12–22:05 (CET). Brief: `research/kickoff/K8_leftovers.md` §5, §8 and §10, plus the lead's sa4 brief. Rules: `research/00_PROGRAM.md` §3: status labels; predict before comparing; never invent references.

Every prediction was posted to `research/SCRATCHPAD.md` (`[K8.sa4]` entries from 19:22 on) before the comparison it concerns. Failed predictions are collected in §6. One error of mine was found and corrected before this report: a factor 2 between energy and amplitude growth rates (§1.4).

Scripts run from the project root with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`.

## Plain-language summary

- **D1: the chain that "never shares" is a matter of luck in the chain length.**
  - Start a β-FPUT chain in its slowest wave at βε = 0.01. It stays frozen, with no sharing and no chaos on every run we could afford, only for certain lengths. Among N = 16 … 48 these are N = 16, 31, 32 and 37.
  - Every other length tested breaks out within about 10⁵ time units and then shares its energy equally after 10⁶–10⁸.
  - So it is not "short chains freeze, long chains share". K1 (N = 16, 32, 64) and K6 (N = 32) happened to look at lengths where it freezes, except 64.
  - What decides it is mostly whether a special exactly periodic motion, the "q-breather", is stable. This held in 21 of 23 lengths.
  - Flach et al.'s rule of thumb "unstable once R > 1" marks where trouble starts. But stable windows reopen at larger R, depending on N.
- **D2: the α-chain result of K6 is confirmed with the precise integrator.**
  - The slow equal sharing at ε = 10⁻³ between 5·10⁸ and 10⁹ looks the same with an integrator 150× more accurate.
  - A longer chain (N = 64) shares about 8× sooner (≈ 5·10⁷).
  - A shorter one (N = 16) does not share at all on every time we could afford (5·10⁸): it moves regularly, like K1's "frozen" β chain.
- **D3: a quantum chain's time average does not go to 100%; it settles near 97%.**
  - With a faster method we reached 16, 18 and 20 spins. The time-averaged equality meter climbs 0.93 → 0.95 → 0.96 → 0.97 (N = 14, 16, 18, 20) toward ≈ 0.97, the value a simple energy-shell model predicts for every size.
  - The cause: configurations whose energy lies far from the starting energy are visited less, and that does not wash out as the chain grows.
  - The "snapshot = 0.655 × time average" rule (K6) holds to 0.4%, provided the snapshots are taken late enough.
  - This "97%" is not the user's "98%" in disguise: it depends on the disorder strength (0.993 at W = 0.5) and is not a universal number.
- **D4: K1's odd return exponent 0.75 belongs to starts where everything is momentarily at rest.**
  - It vanishes when the start has momentum, and it is not an artefact of the counting rule.
  - Part of its geometric cause is still open.

## 1. D1: β-FPUT, mode-1 start, βε = 0.01. Where does the frozen state break?

### 1.1 Question, set-up, predictions
- **Model and start.** As K1/K6:
  - fixed ends, H = Σp²/2 + Σ(r²/2 + βr⁴/4), β = 1, energy E = εN, ε = 0.01;
  - all energy in mode 1 (as displacement), plus an energy fraction 1e-8 spread over all other modes with random phases (K6's "m1n" family, seeds 0–7).
- **Code.** K6's `experiments/k6/sa4_core.py` is imported unchanged (Yoshida-4 at dt 0.1, the exact tangent map for λ, checkpointed campaigns). Only the checkpoint folder is redirected (`experiments/k8/sa4_runs.py`). A second integrator (Yoshida-6 "solution A" at dt 0.2) is run at N = 36.
- **Measures.**
  - T_A: cumulative ξ ≥ 0.9 (K1's convention).
  - T_B: ξ of the window average over [t/2, t] ≥ 0.9.
  - **Parity break**: the first time the even modes hold more than 1e-3 of the energy. For β-FPUT the odd modes form an invariant subspace; the frozen packet (modes 1/3/5/7) lives in it, and the noise puts only ~5e-9 into the even modes.
  - Even-mode **energy** growth rate: a fit of ln(even fraction) over its exponential phase.
  - λ from the tangent map.
- **R** = 6βE(N+1)/π² (FIK's parameter). At βε = 0.01, R = 1.65 / 3.65 / 6.42 / 7.23 / 8.10 / 9.97 / 14.3 / 25.3 for N = 16 / 24 / 32 / 34 / 36 / 40 / 48 / 64.
- **My predictions (19:22, before any run).**
  - P1: N = 16 and 24 frozen to 1e8.
  - P2: the break lies between N = 32 and 40, at R_c = 8 ± 1.5, with N = 36 metastable.
  - P3: T_A at N = 40 / 48 / 64 in [1.5e6, 1.5e7] / [3e5, 3e6] / [6e4, 6e5].
  - P4: T_A in mode-1 periods collapses onto K6's N = 32 ε-scan when plotted against R ("R alone decides").
  - P5: the q₀ = 1 q-breather is stable at N = 16 and 32, so the R ≈ 1 criterion does not apply to q₀ = 1.
  - P6: the break-out goes through the even modes.

### 1.2 Ensembles: 8 seeds per N (`sa4_summary.txt` §D1; figure `sa4_d1_times_vs_N.png`)

| N | R | frozen? | parity break (gmean) | T_B gmean [min, max] | T_A gmean [min, max] | λ at end | cumulative ξ at end |
|---|---|---|---|---|---|---|---|
| 16 | 1.65 | **frozen**, 8/8 to 1e8 | none (even modes ≤ 9e-8) | – | – | 1.1e-7 ∝ 1/t (5.5e-6 at 1e6, 8.4e-7 at 1e7) | 0.072 (modes 1/3 = 0.97/0.03) |
| 24 | 3.65 | broken, 8/8 | 3.4e4 | 8.5e7 [6.0e7, ≥ 1e8] (7/8 by 1e8) | > 1e8 (0/8) | 1.1e-4 | 0.64 at 1e8 |
| 31 | 6.03 | **frozen**, 4/4 to 1e8 | none (≤ 5e-7) | – | – | 9.1e-8 ∝ 1/t | 0.076 (0.672/0.256/0.055/0.013) |
| 32 (K6) | 6.42 | frozen, 8/8 to **1e9** | none (even modes ≤ 3.8e-7) | – | – | 9.7e-8 ∝ 1/t | 0.076 |
| 33 | 6.82 | broken, 8/8 | 2.3e4 | 8.5e6 [5.3e6, 2.0e7] | 1.8e7 [1.1e7, 3.3e7] | 1.9e-4 | 0.97 |
| 34 | 7.23 | broken, 8/8 | 3.8e4 | 1.1e7 [7.1e6, 1.8e7] | 2.4e7 [1.7e7, 3.2e7] | 1.9e-4 | 0.96 |
| 36 | 8.10 | broken, 8/8 | 3.5e4 | 7.7e6 [4.0e6, 1.5e7] | 1.4e7 [8.4e6, 2.4e7] | 2.2e-4 | 0.97 |
| 37 | 8.55 | **frozen**, 4/4 to 1e8 | none (≤ 2.2e-7) | – | – | 9.0e-8 ∝ 1/t | 0.076 (0.602/0.273/0.087/0.026) |
| 40 | 9.97 | broken, 8/8 | 3.6e4 | 6.8e6 [3.5e6, 2.2e7] | 1.6e7 [8.9e6, 2.8e7] | 2.1e-4 | 0.96 |
| 48 | 14.3 | broken, 8/8 | 2.2e4 | 3.3e6 [2.0e6, 7.5e6] | 6.9e6 [4.2e6, 1.3e7] | 2.3e-4 | 0.97 |
| 64 | 25.3 | broken, 8/8 | 2.7e4 | 1.7e6 [1.0e6, 2.7e6] | 3.5e6 [2.1e6, 4.7e6] | 2.6e-4 | 0.95 |

- **Second integrator.** At N = 36, Yoshida-6 dt 0.2 (seeds 0–3) gives the same picture: parity break at 3.8–4.7e4, T_A 0.7–1.5e7, λ = 2.0–2.2e-4.
- **Energy errors** stay ≤ 8e-5 (relative).
- **Above the break the times are not set by R.**
  - The break-out itself (parity break) happens at 2–4e4 for every broken N.
  - Equal sharing then takes T_B ≈ 2–11e6 for N ≥ 33. That is the same order as K6's random-phase start at N = 32, ε = 0.01 (T_B ≈ 1.0e7, T_A 2.1e7).
  - So once the frozen packet is gone, the energy density ε sets the pace, not R.
  - Figure `sa4_d1_vs_R.png`: at equal R, the N scan is 3–20× slower (in mode-1 periods) than K6's N = 32 ε-scan. **P4 refuted.**
- **N = 24 is a two-stage case.**
  - The parity breaks at 3.4e4 into a new metastable packet (modes 1–4; even modes ~0.3 of the energy, modes > 8 only 0.001 up to t = 1e6).
  - It then leaks from ~1e7 and reaches window equal sharing at 6–10e7.

### 1.3 Fine N scan: which N are frozen? (`experiments/k8/sa4_qb.py scan nscan` → `sa4_d1_nscan.csv`; figure `sa4_d1_nscan.png`)
- **Set-up.** 4 seeds per N, N = 16…48, t ≤ 6e5. In the broken cases the parity break came at 2e4–1.2e5.
- **Frozen** (even modes < 1e-6 in 4/4 seeds to 6e5): **N = 16, 31, 32, 37**.
- **Broken** (even modes rise to 0.2–0.97 of the energy, at seed-independent rates): **every other N in 17…48**.
- **So there is no single "break" N.**
  - The frozen state at βε = 0.01 exists only in isolated windows of N.
  - K1's N = 16 / 32 / 64 and K6's N = 32 happened to sample two of them.
- **P1 failed for N = 24** (frozen only at 16). **P2 is half right.** The step from 32 to 33 is a break, at R between 6.4 and 6.8, inside my R_c = 8 ± 1.5. But the break is not unique, and N = 36 is not metastable but broken at 3.5e4.

### 1.4 q-breathers: what FIK say, and what q₀ = 1 does (`experiments/k8/sa4_qb.py`)
- **Literature (read: arXiv abstract plus ar5iv HTML via a fetch summary).** Flach, Ivanchenko & Kanakov, arXiv:nlin/0508039 (published version linked as PRE 73, 036618 (2006)):
  - R = 6βE(N+1)/π² (their Eq. 31);
  - a primary parametric instability at R = 1 + O(1/N²) into the pair q′ = q₀ ± 1, numerics for q₀ = 3 (E = 1.58, N = 32–128);
  - delocalisation at λ = 3βE(N+1)/(8π²q₀²) = 1, i.e. R = 16q₀²;
  - no separate statement for q₀ = 1.

  Flach, Ivanchenko, Kanakov & Mishagin, arXiv:0711.3551 (journal: to verify), as summarised: "q-breathers become unstable if 6βE(N+1)/π² > 1", again without a q₀ = 1 analysis. My reading before computing: for q₀ = 1 the pair is (0, 2), and mode 0 does not exist with fixed ends.
- **Method (own code).**
  - Newton shooting for the time-reversal-symmetric periodic orbit (turning point at t = 0, q(T/4) = 0) at fixed energy.
  - Continuation from the harmonic limit in steps of ΔR = 0.25, with a damped Newton (the odd modes are nearly commensurate, ω_k ≈ kω₁, so the shooting matrix is ill-conditioned).
  - Monodromy matrix over one period from the variational equations (DOP853, rtol 1e-12; |det M − 1| ≤ 2e-10).
  - Floquet multipliers split exactly into the odd class (in-subspace) and the even class (transverse).
- **Validation on FIK's own case** (q₀ = 3, N = 32; `sa4_qb_validate.csv`).
  - The transverse instability into modes 2/4 sets in between R = 1.02 and 1.05 (FIK: 1 + O(1/N²)).
  - |μ| − 1 = 0.0018 / 0.0067 / 0.0095 at R = 1.1 / 2 / 3, vs FIK's asymptotic formula 0.0023 / 0.0071 / 0.0101.
  - Agreement 5–20%, better at larger R.
- **q₀ = 1 along R** (`sa4_qb_scan_N*.csv`; figure `sa4_qb_floquet.png`).
  - At every N tested (16, 24, 32, 34, 36) the q₀ = 1 breather loses stability at **R ≈ 1.4–1.75**. The direction is mode 2 (= q₀ + 1, with smaller weights on 4, 6), through a real multiplier (+1 type), not FIK's pair mechanism. **So P5's "the R ≈ 1 criterion does not apply to q₀ = 1" is refuted**: an R ≈ 1.5 instability exists.
  - What happens next depends on N:
    - N = 16, 24: unstable for all R ≥ 1.75 (mode 2, then 4).
    - N = 32: the instability closes again at R ≈ 5.3. The breather is stable for R ∈ [5.5, 10], then unstable from R ≈ 11 (higher even modes; in-class from R = 16 = FIK's delocalisation).
    - N = 34: unstable for R ∈ [1.5, 10] and ≥ 12.
    - N = 36: the branch cannot be continued beyond R ≈ 6.5 (Newton fails).
  - K6's puzzle "R = 6.4 yet stable" is thereby explained: N = 32 happens to sit in a stability window of the q₀ = 1 breather.
- **At βε = 0.01 exactly, N = 16…40** (`sa4_qb_eps0.01*.csv`).
  - Stable: N = 31, 32, 33, 37.
  - Weak in-class instability: N = 39 (|μ_in| = 1.0023).
  - Unstable via mode 2: N = 16–29 (|μ| = 1.003–1.015). Via mode 4: N = 30, 34, 35 (1.013–1.022). Via mode 20: N = 40 (1.065).
  - Not continuable: N = 36, 38, 48.
- **Breather stability vs the trajectories (P13, posted 20:23).** "Frozen ⇔ q-breather linearly stable" holds in **21 of 23** N where the breather was found. The exceptions:
  - **N = 16**: the breather is weakly unstable (|μ| = 1.0044), yet the mode-1 trajectories stay frozen.
  - **N = 33**: the breather is stable, yet the trajectories break.
- **Direct test with trajectories started on the breather** (`sa4_qb.py scan traj` → `sa4_qb_traj.csv`; P12, posted 20:07).
  - Started exactly on the breather (+1e-8 noise), the even-mode energy grows at 2.59e-4 / 3.67e-4 / 2.23e-4 / 6.25e-4 at N = 16 / 24 / 28 / 34.
  - The Floquet prediction for the energy, 2 ln|μ|/T, is 2.62e-4 / 3.67e-4 / 2.22e-4 / 6.22e-4: **agreement within 1%**.
  - Where the breather is stable (N = 32 at ε = 0.01 and 0.015), the breather start shows no growth to 3e5.
  - This verifies the Floquet code against direct integration. At N = 16 the growth saturates at 2.5% even-mode energy: a bounded exchange with mode 2, not a break-out.
- **The mode-1 start is not the breather.**
  - At N = 16 the mode-1 start does not grow at all, although the breather does: the instability tongue is narrow (|μ| − 1 = 0.0044), and the mode-1 orbit is evidently detuned from it.
  - At N = 32, ε = 0.015 (R = 9.6) the breather is stable, but the mode-1 start breaks (energy rate 2.67e-4 in 8/8 seeds).
  - Where the mode-1 start sits close to the breather (N = 17–25, breather mode-1 share ≥ 0.83), its rate matches 2 ln|μ|/T to 0.92–1.19. Farther away the ratio drifts: 1.3–1.6 at N = 26–29, 0.5–0.75 at N = 30, 34, 35, 0.22 at N = 40.
- **My error, corrected.** At 20:07 I posted "N = 34: observed 3.18e-4 vs Floquet 3.11e-4, 2% agreement". That compared an energy rate with the amplitude rate ln|μ|/T; the correct comparison is 2 ln|μ|/T = 6.22e-4, ratio 0.51. Withdrawn in the scratchpad at 20:23. P12's "within 15% of ln|μ|/T" for breather starts is therefore off by exactly the factor 2 as posted; on the correct energy basis it holds to 1%.

### 1.5 Verdict D1
- **Where does the frozen state break?** Not at one N.
  - At βε = 0.01 the slowest-wave start stays frozen (on reachable times) only in narrow windows of N: 16, 31, 32 and 37 among 16…48. Every other N breaks within ~1e5 through the even modes, then equalises (T_B ≈ 2e6–1e8).
  - The windows mostly coincide with the windows where the q₀ = 1 q-breather is linearly stable (21/23). The breather's instabilities, and their growth rates for starts near it, are quantitatively those of the trajectories.
- **The FIK criterion.** R ≈ 1 does mark the first instability also for q₀ = 1 (at R ≈ 1.5, into mode 2). But it does not predict freezing: stability windows reopen at larger R, depending on N.
- **"Never" is not concluded anywhere.**
  - Frozen to: N = 32, 1e9 (K6, 8 seeds); N = 16, 1e8 (8 seeds); N = 31 and 37, 1e8 (4 seeds each). All with λ ∝ 1/t.
  - K6 showed that frozen-looking N = 32 states at ε = 0.012 can break out after 3e7–1e8, so these are finite-time statements.

## 2. D3: the quantum chain at N = 16–20 (`experiments/k8/sa4_krylov.py`, `sa4_chain_analyze.py`)

### 2.1 Set-up
- **Model.** Identical to K6's `sa3_chain.py`: random-field XXZ, J = Δ = 1, h_i ~ U[−W, W] with W = 1, open ends, Sᶻ = 0 sector.
  - Three "mid" product configurations per realisation, drawn from the 12 closest to Tr H/D (excluding Néel), as K6.
  - The meter is e^S/D over the D configuration shares.
- **Time evolution.**
  - Chebyshev expansion of e^{−iHΔt}: Bessel coefficients truncated below 1e-15; spectral bounds from Lanczos (`eigsh`) plus a 2% margin; sparse H; the three starts evolved as one block.
  - **Accuracy vs full diagonalisation at N = 14** (`sa4_krylov.py check` → `sa4_chain_check.csv`): max state error 7e-16 / 1e-14 / 1.1e-13 / 2.6e-13 at t = 1 / 200 / 2000 / 4475. The meter differs by ≤ 7e-13. The norm stays at 1 ± 1e-12 at N = 16–18.
- **Time average without eigenvectors.**
  - m̂ = mean of the shares over K = 160 snapshots at t = 500, 525, …, 4475.
  - The finite-sample estimator is checked at N = 8–14 (40 realisations each) against the exact diagonal ensemble from ED, with the identical sampling.
  - The "Gamma(K)" bias correction (exp(ψ(K+1) − ln K), the K-sample version of K6's claim-32 algebra) over-corrects: +0.001 … +0.004. The raw estimator is within −0.0012 … +0.0013 of the exact value at N = 8–14, so the raw one is used.
  - Its bias at N ≥ 16 is not directly measurable. I take ±0.004 as a systematic allowance (3× the largest |bias| at N ≤ 14).
  - The two half-windows agree to within 0.002 on average (+0.0009 at N = 16, −0.0016 at N = 18; P11).
- **Envelope model (no dynamics, no fit).** Each configuration's local density of states is taken as a Gaussian with the exact first two moments (mean ⟨s|H|s⟩, variance Σ_t H_ts²), together with the ETH envelope ⟨|⟨s|n⟩|²⟩ = ρ_s(E_n)/(Dρ(E_n)).
  - This gives m_s = (1/D) ∫ρ₀ρ_s/ρ dE per realisation, at any N, cheaply.
  - As N → ∞ (all variances ∝ N) it gives an N-independent meter (1+x)^{−1/2} e^{x/(2(1+x))}, x = r²/(2r+1), r = var(ε_s)/σ² = (1/16 + W²/12)/(1/8).
  - Values: **0.974 at W = 1**, 0.993 at W = 0.5.
- **Literature (abstract-level).** That the DOS of nearest-neighbour chains, and the energy distribution of almost every product state, become Gaussian: Keating, Linden & Wells, arXiv:1403.1121 (DOS of spin chains Gaussian); Hartmann, Mahler & Hess, Lett. Math. Phys. 68, 103 (2004), arXiv:math-ph/0312045 (energy distribution of product states → Gaussian). Both were read at abstract/search-excerpt level. The envelope formula is my own derivation from these ingredients (not found stated; not searched in depth).

### 2.2 Results (`sa4_chain_summary.txt`; figures `sa4_d3_meter.png`, `sa4_d3_factorisation.png`)

| N | D | realisations × 3 starts | time-averaged meter | envelope model | meter / model | factorisation ratio, snapshots in [500, 4475] | same, K6's snapshot times [200, 2000] |
|---|---|---|---|---|---|---|---|
| 8 | 70 | 40 | 0.732 ± 0.016 (ED) | 0.968 | 0.755 | 1.072 | 1.076 |
| 10 | 252 | 40 | 0.802 ± 0.017 (ED) | 0.975 | 0.822 | 1.035 | 1.040 |
| 12 | 924 | 40 | 0.889 ± 0.010 (ED) | 0.975 | 0.912 | 1.014 | 1.017 |
| 14 | 3432 | 40 | 0.926 ± 0.006 (ED) | 0.973 | 0.952 | 1.009 | 1.006 |
| 16 | 12870 | 24 | **0.950 ± 0.006** (Chebyshev) | 0.970 | 0.980 | 1.004 | 0.993 |
| 18 | 48620 | 12 | **0.959 ± 0.005** (Chebyshev) | 0.972 | 0.986 | 1.004 | 0.979 |
| 20 | 184756 | 4 | **0.969 ± 0.002** (Chebyshev) | 0.975 | 0.994 | 1.003 | 0.995 |
| ∞ | | | | **0.974** | | | |

- **Errors** are standard errors over realisations; the realisation-to-realisation s.d. is 0.02–0.10.
- **K6's values** (0.737 / 0.781 / 0.888 / 0.895 with 60 / 30 / 10 / 4 realisations) agree within their noise. K6's N = 14 value was low by chance (4 realisations; s.d. 0.04).
- **Does the time-averaged meter tend to 1?** The data say "towards ≈ 0.97".
  - The meter rises 0.926 → 0.950 → 0.959 → 0.969 (N = 14 → 20).
  - Its gap to the envelope model shrinks by a factor 0.42, 0.70 and 0.46 per ΔN = 2, down to 0.6% at N = 20 (model 0.975 for the same realisations).
  - The envelope model is flat at 0.97–0.98 for every N and gives 0.974 as N → ∞.
  - The mechanism is the energy shell. The time average weights configurations whose diagonal energy ⟨s|H|s⟩ lies within the start's energy shell. Configurations far off the shell get less, by an O(1) factor that does not shrink with N, because the spread of diagonal energies and the shell width both grow as √N. The entropy deficit is O(1), i.e. the meter stays O(1) below 1, although the entropy per site reaches its maximum.
  - Status: **NEW-OBSERVATION** (model plus data). A slow drift above 0.974 cannot be excluded at N ≤ 20.
  - The same model predicts **0.993 at W = 0.5**, consistent with K6's 0.988 at N = 14.
  - The N = 20 point has only 4 realisations. At this size the realisation spread is small (s.d. 0.005).
- **Factorisation (K6 claim 32).**
  - Measured late enough (snapshots in [500, 4475]), the ratio snapshot/(e^{γ−1} × time average) falls as 1.072 → 1.035 → 1.014 → 1.009 → 1.004 → 1.004 for N = 8 → 18: 1.003 at N = 20: the claim holds to 0.3–0.4% at N = 16–20. P10 (1.0015 / 1.0006, with the K-sample estimator in the denominator) gave 1.0012 / 1.0007.
  - With K6's own snapshot times (200–2000) the ratio drops below 1 at N = 16, 18 and 20 (0.993, 0.979 ± 0.007, 0.995). The larger chains are still relaxing at t ≤ 2000; the snapshot meter at those times is 0.618 / 0.615 vs 0.625 / 0.630 later. A deviation of the snapshot window, not of the factorisation.

## 3. D2: α-FPUT, ε = 1e-3. The 6th-order control to 1e9, and the N-dependence

### 3.1 The 5e8–1e9 phase with Yoshida-6 (`sa4_extend.py`, campaign `a32_long_y6a_0.2_to1e9`)
- **Method.** K6's accuracy-control checkpoint `a_long_y6a_0.2` (seeds 0–3, Yoshida-6 "solution A", dt 0.2, finished at t = 5e8) was copied with t_max = 1e9: state, running sums and records are kept bit for bit, and new record times are appended. It was then continued with K6's unchanged code (K6 showed that chunked runs are bit-identical to uninterrupted ones). Cost: 1634 s of integration.

| t | Yoshida-6 dt 0.2, 4 seeds: cumulative ξ [min, max] / window ξ / modes 9–32 / snapshot ξ / max rel. energy error | K6 Yoshida-4 dt 0.2, 8 seeds: same |
|---|---|---|
| 5e8 | 0.829 [0.780, 0.869] / 0.943 / 0.675 / 0.692 / 6.2e-6 | 0.821 [0.730, 0.896] / 0.929 / 0.659 / 0.638 / 9.6e-4 |
| 7e8 | 0.881 [0.854, 0.914] / 0.942 / 0.700 / 0.630 / 6.2e-6 | 0.884 [0.821, 0.929] / 0.950 / 0.706 / 0.681 / 1.0e-3 |
| 1e9 | **0.924 [0.899, 0.953] / 0.956 / 0.715 / 0.706 / 6.6e-6** | 0.927 [0.884, 0.957] / 0.972 / 0.718 / 0.694 / 1.0e-3 |

- **Equalisation times (Yoshida-6).**
  - T_B = 2.5 / 4.0 / 3.5 / 3.75 ×1e8, geometric mean 3.4e8. K6's Yoshida-4: 3.9e8, range 2.1–6.3e8, 8 seeds.
  - T_A (cumulative ξ ≥ 0.9) is reached in 3/4 seeds by 1e9: 6.3 / 7.5 / 9.4 ×1e8. K6's Yoshida-4: 6/8 seeds, 5.3–9.4e8.
- **Modified-Hamiltonian criterion** (K1 #24, K6 claim 38).
  - The Yoshida-6 energy error stays at ≤ 6.6e-6 of H up to 1e9.
  - That is 1.4% of K6's non-Toda remainder Σα²r⁴/6 on the orbit (4.8e-4 H), or 1.8% of my harmonic-orbit estimate (3.6e-4 H).
  - The Yoshida-4 dt 0.2 run reached 1.0e-3 (≈ 2× the remainder).
- **Verdict.** The late phase is the same with a 150× more accurate integrator: every quantity agrees within the seed scatter. K6 claim 38's "5e8–1e9 rests on dt 0.2 only" is now accuracy-controlled to 1e9 (4 seeds). **P7 held** on all five numbers.

### 3.2 N-dependence at ε = 1e-3 (Yoshida-6 dt 0.2, 4 seeds; campaigns `a64_m1n_y6a_0.2`, `a16_m1n_y6a_0.2`)
| N | T_B per seed (gmean) | T_A per seed (gmean) | cumulative ξ at end | λ | max rel. energy error | T_B in slowest-wave periods |
|---|---|---|---|---|---|---|
| 16 | not reached by 5e8 in 4/4 | not reached | **0.244 in all 4 seeds, constant from 1e6 to 5e8** (time-averaged shares of modes 1–4: 0.43/0.29/0.18/0.08) | ∝ 1/t: 6.3e-6 (1e6), 8.1e-7 (1e7), 1.0e-7 (1e8), 2.5e-8 (5e8) | 6e-8 | > 1.5e7 |
| 32 | 2.5–4.0e8 (3.4e8; K6 Yoshida-4, 8 seeds: 3.9e8) | 6.3–9.4e8 in 3/4 | 0.924 at 1e9 | 1.65e-5 (K6) | 6.6e-6 | 5.2e6 |
| 64 | **3.5 / 4.5 / 4.7 / 5.3 ×1e7 (4.5e7)** | 7.1 / 7.5 / 7.9 / 10.6 ×1e7 (8.2e7) | 0.96 at 1.7e8 | (not computed at N = 64) | 7.0e-6 | 3.5e5 |

- **Reading.**
  - At fixed energy density ε = 1e-3, the longer chain equalises ~8× faster in time units (~15× faster per slowest-wave period).
  - The shorter chain (N = 16) is frozen and regular on all reachable times: identical ξ in every seed, λ ∝ 1/t, 3.3% of the energy above mode 4.
  - This is the strong size dependence described by Christodoulidi & Flach (2025, abstract as read in K6): the equilibration time grows dramatically below a critical size, with a critical energy density ∝ 1/N². In terms of α²εN², the three cases have 0.26 (frozen), 1.0 (slow) and 4.1 (fast).
- **P8 held.**
  - T_B(64) = 4.5e7, inside [1.3e7, 1.3e8].
  - N = 16 is not equalised by 5e8, and λ is ≥ 100× below N = 32's value (2.5e-8 and falling, vs 1.65e-5).
  - The lead's "T_eq(64) within 2× of T_eq(32)" is not what the data show (×8).
- **Modified Hamiltonian.** The non-Toda remainder relative to H is 3.5e-4 / 3.6e-4 / 3.7e-4 (N = 16 / 32 / 64, harmonic mode-1 orbit). The Yoshida-6 dt 0.2 energy errors are 6e-8 / 6.6e-6 / 7.0e-6 of H, i.e. ≤ 2% of the remainder in every case.

## 4. D4: the ν ≈ 0.75 return exponent for generic p = 0 starts (`experiments/k8/sa4_d4_return.py`)

### 4.1 Set-up and the first (refuted) idea
- **Model.** K6's set-up, imported unchanged from `experiments/k6/sa2_b4_return.py`:
  - K1's N = 3 strong-coupling chain;
  - share vector a_i = √(E_i/H), distance d = |a(t) − a(0)|;
  - an entry into {d < δ} counts only after an excursion beyond 2δ;
  - the motion is a straight-line flow on the phase torus T³.
- **Geometry** (`geometry`, 110 s).
  - With p = 0 every momentum vanishes at the start (all mode phases 0 or π). A phase change then moves only the momenta at first order, and E_i = p_i²/2 + U_i(x) changes only at second order.
  - So the share map a: T³ → S² has **zero derivative** at the start, and again at φ0 + (π, π, π), which has the same shares. Numerically max|∂a/∂φ| = 0 at both points.
  - My first guess was that the quadratic map Q (the Hessian) is definite, making the fibre an isolated point and giving 1/(τδ) = c₀ + c₁√δ.
  - **Refuted** by the computation (min|Q|/max|Q| on the unit sphere = 0, i.e. real zero lines). The fibre a⁻¹(a0) is a curve through both critical points, with crossing branches there (a node); a 96³-grid search plus refinement finds 27 distinct fibre points spread over the torus.
- **Proposal (posted 19:42).**
  - Near a node, at distance r, the tube {d < δ} has width ~ δ/r, cut off at a core r ~ √δ.
  - The node part of the entry flux is then ∝ δ ln(1/δ); the regular fibre gives ∝ δ.
  - Predictions: (a) the far entries (r > 0.4) have constant 1/(τδ); (b) the near entries carry the whole δ-dependence; (c) a p ≠ 0 control (no critical point) has ν = 1.00 ± 0.07; (d) a new generic p = 0 start has local ν < 0.9 at moderate δ.

### 4.2 Results (`split`, T = 2e6, δ = 0.025 … 3e-4; `sa4_d4_split.csv`, `sa4_d4_summary.txt`; figure `sa4_d4_split.png`)

| case | 1/(τδ), all entries: δ = 0.025 → 0.01 → 1e-3 → 3e-4 | far part (r > 0.4) | near part (r < 0.4) | local ν over [0.01, 0.025] |
|---|---|---|---|---|
| K6 start x = (1, 0.6, −0.3), p = 0 | 4.16 → 5.35 → 6.95 → 7.28 | 4.06 → 5.02 → 5.30 → 5.15 | 0.10 → 0.33 → 1.65 → 2.13 | 0.72 |
| new start x = (0.4, −1, 0.7), p = 0 | 5.1 → 12.9 → 24.5 → 29.7 | 5.1 → 12.8 → 20.5 → 20.6 | 0 → 0.14 → 4.0 → 9.1 | ≈ 0.0 |
| control: x as K6, p = (0.3, −0.2, 0.5) | 1.93 → 2.00 → 1.98 → 1.98 | (no critical point) | – | 0.96 |

- The K6-start values reproduce K6's direct scan (4.163 / 5.347 / 6.945 / 7.328).
- (a) **FAILED.** The far part is not constant. It carries most of the moderate-δ deficit (−24% at δ = 0.025 for the K6 start, −75% for the new start) and saturates only for δ ≲ 0.005 (K6 start) or ≲ 1e-3 (new start).
- (b) **Half.** The near (node) part does grow like ln(1/δ) and keeps the local exponent slightly below 1 at small δ (0.95–0.98, K6's observation). But it is not what makes ν ≈ 0.75.
- (c) **Held.** No critical point means no crossover (variation 3.5%).
- (d) **Held**, even more strongly than predicted (ν ≈ 0).
- **Hysteresis test (e).**
  - Prediction (posted first): with re-arming at 1.2δ instead of 2δ, nearby crossings would no longer be merged, and the far part at δ = 0.025 would rise by ≥ 15%.
  - Result: the entry counts are **identical** at all 14 δ. No trajectory re-enters {d < δ} after rising only to between 1.2δ and 2δ.
  - **(e) REFUTED.** The deficit belongs to single crossings: the tube's cross-section grows more slowly than δ once δ ≳ 0.005 (K6 start) or ≳ 1e-3 (new start).

### 4.3 Verdict D4 (partly explained; the remaining mechanism deferred)
- **What is now established.**
  - The ν ≈ 0.75 at moderate δ belongs to **p = 0 (time-reversal) starts**. It is absent for a p ≠ 0 start at the same positions (ν = 0.96, flat to 3.5%), and much stronger for another p = 0 start (ν ≈ 0).
  - It is **not** an artefact of the 2δ hysteresis.
  - It is **not** localised at the all-momenta-zero points of the fibre. There, the share map has zero derivative and the fibre has a node; that node only adds a slow ln(1/δ) growth, which keeps the small-δ exponent at 0.95–0.98.
  - Most entries at moderate δ come from the rest of the fibre. Their rate per δ saturates only for δ ≲ 0.005 (K6 start) or 1e-3 (new start).
  - Asymptotically 1/(τδ) → c_far + c_node·ln(1/δ), i.e. ν → 1 with a logarithmic correction.
- **What is not established.** Why single tube crossings of a p = 0 fibre grow sublinearly in δ up to δ ≈ 0.005. Untested hypothesis: the fibre of a p = 0 start runs close to the fold set of the share map, where the transverse gradient is small and second-order terms dominate the tube shape already at moderate δ.
- **Deferred** (lowest priority, time). A falsifiable next step: measure the transverse gradient |∂a/∂φ ⊥ fibre| along the fibre, and check that entries in the deficit regime come from where it is small.
- sa2's (K6) log-correction model failed because the far-part deficit, not the node, dominates at moderate δ.

## 5. Claims ledger

| # | claim | status | evidence |
|---|---|---|---|
| **D1** | | | |
| 1 | β-FPUT, mode-1 start (+1e-8 noise), βε = 0.01: frozen (odd packet 1/3/5/7, even modes ≤ 1e-6, λ ∝ 1/t) at N = 16 (8 seeds to 1e8), 31, 37 (4 seeds to 1e8), 32 (K6, 8 seeds to 1e9); also frozen to 6e5 in the 4-seed fine scan at exactly these N among 16…48 | VERIFIED (finite time; "never" not concluded) | `sa4_summary.txt` §D1; `sa4_d1_nscan.csv`; `sa4_d1_nscan.png` |
| 2 | At every other N in 17…48 the frozen state breaks through the even modes (parity break, even modes > 1e-3 at 2e4–1.2e5, seed-independent growth rates) and then equalises: T_B gmean 8.5e7 (N = 24), 8.5e6 (33), 1.1e7 (34), 7.7e6 (36), 6.8e6 (40), 3.3e6 (48), 1.7e6 (64); λ = 1.1–2.6e-4 | VERIFIED (8 seeds per N; second integrator at N = 36 agrees) | `sa4_d1_times_vs_N.png`, `sa4_d1_even_modes.png` |
| 3 | There is no single break N: the frozen state exists in isolated windows of N (non-monotonic) | NEW-OBSERVATION (high confidence for t ≤ 1e8; not checked in the literature) | claims 1–2 |
| 4 | Above the break, equalisation times are not a function of R: at equal R the ε = 0.01 N-scan is 3–20× slower (in mode-1 periods) than K6's N = 32 ε-scan; the times are of the order of the chaotic-branch time at that ε (K6 random-phase start, N = 32: T_B ≈ 1e7) | VERIFIED; "R alone decides" REFUTED (my P4) | `sa4_d1_vs_R.png` |
| 5 | Own q-breather Newton/Floquet code reproduces FIK's q₀ = 3 case: transverse instability into modes 2/4 between R = 1.02 and 1.05, |μ| − 1 within 5–20% of their asymptotic formula | VERIFIED | `sa4_qb_validate.csv` |
| 6 | The q₀ = 1 q-breather loses stability at R ≈ 1.4–1.75 (N = 16–40) into mode 2 (q₀ + 1, real multiplier); FIK's pair mechanism (q₀ ± 1) has no partner for q₀ = 1, yet an R ≈ 1.5 threshold exists | NEW-OBSERVATION (FIK's papers, as read, contain no q₀ = 1 analysis; numerical, moderate-to-high confidence) | `sa4_qb_scan_N*.csv`, `sa4_qb_floquet.png` |
| 7 | The q₀ = 1 breather restabilises in N-dependent windows (N = 32: R ∈ [5.5, 10]; N = 40: stable for R ∈ (11, 16)); at βε = 0.01 it is stable at N = 31, 32, 33, 37, unstable at 16–30, 34, 35, 39 (in-class), 40, and not continuable at 36, 38, 48. K6's "R = 6.4 yet stable" is the N = 32 window | NEW-OBSERVATION + VERIFIED (numerics) | `sa4_qb_eps0.01*.csv` |
| 8 | Trajectories started on the breather grow even-mode energy at exactly 2 ln|μ|/T (N = 16, 24, 28, 34: within 1%) and do not grow where it is stable | VERIFIED | `sa4_qb_traj.csv` |
| 9 | "Mode-1 start frozen ⇔ q₀ = 1 breather linearly stable" holds in 21 of 23 N; exceptions: N = 16 (breather weakly unstable, |μ| = 1.0044, trajectories frozen and detuned) and N = 33 (breather stable, trajectories break) | VERIFIED (numbers) / interpretation NEW-OBSERVATION | `sa4_summary.txt` (fine N scan table) |
| 10 | Mode-1-start growth rates match 2 ln|μ|/T to 0.92–1.19 where the start is close to the breather (N = 17–25), 1.3–1.6 (26–29), 0.5–0.75 (30, 34, 35), 0.22 (40); at N = 32, ε = 0.015 the breather is stable but the mode-1 start breaks (rate 2.67e-4 in 8/8) | VERIFIED | `sa4_summary.txt`, `sa4_qb_traj.csv` |
| **D2** | | | |
| 11 | α-FPUT, ε = 1e-3, N = 32: the 5e8–1e9 phase with Yoshida-6 dt 0.2 (4 seeds, energy error ≤ 6.6e-6 = 1.4% of the non-Toda remainder) gives cumulative ξ(1e9) = 0.924 [0.899, 0.953], window ξ 0.956, modes 9–32 0.715, snapshot ξ 0.706, T_A in 3/4 seeds (6.3–9.4e8): the same as K6's Yoshida-4 dt 0.2 run (0.927 / 0.972 / 0.718 / 0.694, 6/8) | VERIFIED (K6 claim 38 now accuracy-controlled to 1e9) | §3.1 |
| 12 | N-dependence at ε = 1e-3 (Yoshida-6, 4 seeds): N = 64 equalises at T_B = 3.5–5.3e7 (gmean 4.5e7, ~8× sooner than N = 32's 3.4–3.9e8); N = 16 is frozen and regular to 5e8 (ξ = 0.244 constant in all seeds, λ ∝ 1/t) | VERIFIED (finite time for N = 16); consistent with a critical size (Christodoulidi & Flach 2025, abstract) | §3.2, `sa4_d2_alpha.png` |
| **D3** | | | |
| 13 | Chebyshev propagation agrees with full diagonalisation at N = 14 to 2.6e-13 (state) at t = 4475 | VERIFIED | `sa4_chain_check.csv` |
| 14 | Time-averaged meter (W = 1, mid starts): 0.732 / 0.802 / 0.889 / 0.926 (ED, N = 8–14, 40 realisations each), 0.950 ± 0.006 (N = 16), 0.959 ± 0.005 (N = 18), 0.969 ± 0.002 (N = 20, 4 realisations) | VERIFIED (raw sampled estimator calibrated to ±0.0013 at N ≤ 14) | `sa4_chain_summary.txt`, `sa4_d3_meter.png` |
| 15 | Gaussian-LDOS envelope model: time-averaged meter → (1+x)^{−1/2}e^{x/(2(1+x))}, x = r²/(2r+1), r = var(⟨s|H|s⟩)/⟨σ_s²⟩: 0.974 (W = 1), 0.993 (W = 0.5), i.e. NOT 1; finite-N model 0.968–0.978; the data approach it (ratio 0.952 → 0.980 → 0.986 → 0.994 at N = 14 → 20) | NEW-OBSERVATION (own derivation from ETH plus Gaussian LDOS, both standard ingredients; the formula not found stated, not searched in depth) | §2 |
| 16 | K6 claim 32 (snapshot = e^{γ−1} × time average) holds at N = 16, 18, 20 to 0.3–0.4% (ratio 1.004 / 1.004 / 1.003) when snapshots are taken in [500, 4475]; with K6's snapshot times (200–2000) the ratio is 0.993 / 0.979 / 0.995 because the larger chains are still relaxing | VERIFIED | `sa4_d3_factorisation.png` |
| 17 | The sampled time-average estimator with the Gamma(K) bias correction over-corrects by +0.001…+0.004 (N = 8–14); the raw estimator is within ±0.0013 | VERIFIED | `sa4_chain_summary.txt` |
| **D4** | | | |
| 18 | For a p = 0 start of K1's N = 3 chain, the share map has zero derivative at the start (all momenta zero) and at φ0 + (π, π, π); its quadratic part is indefinite, and the fibre is a curve with a node there | VERIFIED (numerics) / elementary DERIVED for the zero derivative | `sa4_d4_return.py geometry` → `sa4_d4_geometry.txt` |
| 19 | The moderate-δ exponent ν ≈ 0.73 (K6) is a property of p = 0 starts: p ≠ 0 control ν = 0.96 (flat 1/(τδ) to 3.5%), new p = 0 start ν ≈ 0.0; it is not a hysteresis artefact (identical counts with re-arm 1.2δ) and not localised at the critical points (far entries carry the deficit) | VERIFIED; my mechanisms "definite Q", "node-only" and "merging" REFUTED | `sa4_d4_split.csv`, `sa4_d4_split.png` |
| 20 | Small-δ behaviour: 1/(τδ) → c_far + c_node ln(1/δ) (the node part grows logarithmically) | VERIFIED over δ = 3e-4 … 5e-3 (two starts) | same |

## 6. Predictions vs outcomes (all posted before the comparison; times CET)

| # | prediction (time posted) | outcome |
|---|---|---|
| P1 (19:22) | N = 16 and 24 frozen to 1e8 | N = 16 ✓ (8/8 to 1e8); **N = 24 FAILED** (breaks at 3.4e4, equalises by ~8e7) |
| P2 (19:22) | break between N = 32 and 40 at R_c = 8 ± 1.5; N = 36 metastable | location of the first break above 32 ✓ (between 32 and 33, R ∈ (6.4, 6.8)); **"metastable at 36" FAILED** (fast break); and there is no single break (windows) |
| P3 (19:22) | T_A(40) ∈ [1.5e6, 1.5e7], T_A(48) ∈ [3e5, 3e6], T_A(64) ∈ [6e4, 6e5] | **FAILED** at all three (1.6e7, 6.9e6, 3.5e6) |
| P4 (19:22) | times collapse with R (vs K6's ε-scan) within ×3 | **FAILED** (3–20× off) |
| P5 (19:22) | q₀ = 1 breather stable at N = 16 and 32; R ≈ 1 criterion does not apply to q₀ = 1; loss of stability in R ∈ [6.4, 16] within 30% of the trajectory break | **FAILED** (unstable already at R ≈ 1.5, incl. N = 16); "stable at N = 32, R = 6.4" ✓; the loss at N = 32 (R ≈ 10.5) vs the break of K6's N = 32 ε-scan (R ≈ 7.7–9.6): within 30% ✓, but the windows make this coincidence of little value |
| P6 (19:22) | break-out through the even modes | ✓ (all broken N) |
| P7 (19:22) | D2 control to 1e9: window ξ 0.97 ± 0.02, cumulative ξ 0.93 ± 0.03, modes 9–32 0.72 ± 0.04, T_A ≥ 3/4, energy error ≤ 1e-5 | ✓ all (0.956, 0.924, 0.715, 3/4, 6.6e-6) |
| P8 (19:22) | T_B(N = 64) ∈ [1.3e7, 1.3e8] (central 5e7); N = 16: T_B > 5e8 in ≥ 3/4, λ ≥ 10× smaller than N = 32 | ✓ (4.5e7; N = 16 frozen to 5e8 in 4/4, λ 2.5e-8) |
| P9 (19:58) | time-averaged meter 0.947 ± 0.012 (N = 16), 0.960 ± 0.013 (18), 0.970 ± 0.015 (20); tends to ≈ 0.974, not 1 | ✓ 0.950, 0.959, 0.969; the asymptote is model-supported, not proven |
| P10 (19:58) | factorisation ratio 1.0015 / 1.0006 (N = 16 / 18) | ✓ 1.0012 / 1.0007 (same estimator); with K6's early snapshot window it fails (0.993 / 0.979), see claim 16 |
| P11 (19:58) | half-window estimates agree within 0.003 | ✓ (+0.0009, −0.0016) |
| P12 (20:07) | breather starts grow at ln|μ|/T within 15%; mode-1 start at N = 32, ε = 0.015 grows; N = 16/24/28 unequalised (ξ < 0.2) at 1e8 | as posted **FAILED by exactly ×2** (I compared energy with amplitude; on the correct basis 2 ln|μ|/T it holds to 1%); N = 32 ε = 0.015 ✓; **"N = 24 unequalised" FAILED** (ξ = 0.64, T_B reached in 7/8) |
| P13 (20:23) | frozen ⇔ breather stable for every N; rate ratio in [0.5, 2.5] | 21/23 ✓, **N = 16 and N = 33 FAILED**; rate ratios in range except N = 40 (0.22, against the corrected basis) |
| D4 (a)–(d) (19:42) | far part constant; near part carries the δ-dependence; p ≠ 0 control ν = 1.00 ± 0.07; new p = 0 start ν < 0.9 | **(a) FAILED**, **(b) half**, (c) ✓, (d) ✓ |
| D4 (e) (21:01) | re-arm at 1.2δ raises the far part at δ = 0.025 by ≥ 15% | **FAILED** (identical counts) |
| own error | 20:07 "N = 34 rate matches the Floquet rate to 2%" | **withdrawn** at 20:23 (energy vs amplitude, ratio 0.51) |

The lead's predictions (read only after mine were posted) are tested in the lead's results file; for the record, my data give: break not between N = 40 and 56 but non-monotonic (frozen windows at 16, 31, 32, 37); D3 meter 0.950 / 0.959, above the lead's 0.91 ± 0.02 / 0.93 ± 0.02.

## 7. Literature (verification level stated; nothing from memory alone)

| reference | what it says (as read) | how read |
|---|---|---|
| S. Flach, M. V. Ivanchenko, O. I. Kanakov, "q-Breathers in Fermi-Pasta-Ulam chains: existence, localization and stability", arXiv:nlin/0508039; the arXiv page links DOI 10.1103/PhysRevE.73.036618 | fixed ends; R = 6βE(N+1)/π² (Eq. 31); primary parametric instability at R = 1 + O(1/N²) into q₀ ± 1 (even modes for odd q₀); numerics for q₀ = 3, E = 1.58, N = 32/64/128 (Fig. 8); |μ| = 1 + π³/(4(N+1)²)√(R−1); delocalisation E = (8/3)π²q₀²/(β(N+1)); stability threshold coincides with the weak-chaos criterion of De Luca et al.; no separate q₀ = 1 statement | arXiv abstract page; Sec. 5.3/App. B via an ar5iv fetch summary |
| S. Flach, M. V. Ivanchenko, O. I. Kanakov, PRL 95, 064102 (2005), arXiv:nlin/0504036 | introduces q-breathers; linear stability up to a size-dependent threshold | search-result abstract only |
| S. Flach, M. V. Ivanchenko, O. I. Kanakov, K. G. Mishagin, "Periodic orbits, localization in normal mode space, and the Fermi-Pasta-Ulam problem", arXiv:0711.3551 (journal: to verify) | "q-breathers become unstable if 6βE(N+1)/π² > 1" (general); delocalisation at λ = 3βE(N+1)/(8π²q₀²) = 1; β examples use q₀ = 4, 8, 24, no q₀ = 1 stability analysis | ar5iv fetch summary |
| J. P. Keating, N. Linden, H. J. Wells, "Spectra and eigenstates of spin chain Hamiltonians", arXiv:1403.1121 | density of states of nearest-neighbour chains is Gaussian (also non-translation-invariant) | search-result abstract |
| M. Hartmann, G. Mahler, O. Hess, "Gaussian quantum fluctuations in interacting many particle systems", Lett. Math. Phys. 68, 103–112 (2004), arXiv:math-ph/0312045 | the energy distribution of almost every product state becomes Gaussian for nearest-neighbour chains | search-result abstract |
| H. Christodoulidi, S. Flach, arXiv:2511.08149 (as read by K6.sa4) | α-FPUT equilibration time grows dramatically below a critical size; critical energy density ∝ 1/N² | K6's abstract-level reading, reused for P8 |
| Y. V. Lvov, M. Onorato, PRL 120, 144301 (2018) (as read by K6.sa4) | β-FPUT T_eq ∝ ε⁻⁴ (random phases) | K6's reading; used only for "chaotic-branch time" context |

## 8. Deviations from the brief, and deferrals (with reasons)
- **D1 "intermediate N".** Done far beyond N = 16/32/64: 8-seed ensembles at N = 16, 24, 33, 34, 36, 40, 48, 64; 4-seed long runs at N = 31, 37; and a 4-seed fine scan of every N = 16…48 to t = 6e5. The fine scan is short; claims of freezing at N = 31/37 beyond 6e5 rest on the 4-seed runs to 1e8.
- **Two integrators "where it matters".** Only at N = 36 (break region; agrees). The frozen cases N = 16/31/37 were not repeated with Yoshida-6 (time). K6 had shown that N = 32 frozen is integrator-independent.
- **q-breather continuation.**
  - The branch could not be continued to βε = 0.01 at N = 36, 38, 48 (Newton fails near R ≈ 6.5–7 or at low R): these are reported as "not continuable", not as unstable.
  - R scans for N = 48, 64 not done: dropped for time. At N = 48 the continuation to βε = 0.01 already fails at low R.
  - The first version of `scan eps0.01` (geometric energy steps) crashed at N = 28; it was replaced by ΔR = 0.25 continuation.
  - That version was then stopped at the 5-min limit after N = 40. Its partial results were kept, and the missing N re-run in smaller pieces.
- **D3.**
  - N = 20 was added beyond the brief: 4 realisations, one start per process, 135 s each.
  - Only W = 1 was run (the W = 0.5 asymptote 0.993 is a model number; K6's 0.988 at N = 14 is consistent).
  - The time-average estimator at N ≥ 16 cannot be checked against an exact value; its calibration is at N ≤ 14.
- **D4.** The geometric origin of the far-part deficit is deferred (§4.3), with a concrete next test.
- **Process-time rule.**
  - Three processes exceeded the 5-min guideline slightly:
    - the two ED processes `krylov:ed 14 …` (20 realisations each), 338 s each;
    - one D1 campaign chunk (b36, run while 4 processes shared the machine; K6's slab sizing is tuned for N = 32), 340 s.
  - All other processes were ≤ 280 s (campaign chunks ≤ 254 s).
  - Never more than 2 K8.sa4 heavy processes ran at a time (lock-file counted; see `sa4_queue.sh`). The second slot was used only while the 1-min load minus my own processes was < 1.5 and no K7 entry existed in the scratchpad.
- **A process-control slip.** Early on, a `pkill -f` pattern killed my own shell (no data affected). An early queue launcher died silently. Both were replaced by the lock-based `sa4_queue.sh`.

## 9. Files, re-run commands, runtimes, core-hours

All commands are run from the project root with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python …`. Checkpoints live in `experiments/k8/sa4_ckpt/` (git-ignored); every result table needed for the report is kept as `.txt` / `.csv`.

**Summary modes** (rebuild all tables and figures from checkpoints and CSVs, no long integration):

| command | what | runtime |
|---|---|---|
| `experiments/k8/sa4_analyze.py` | D1 + D2 tables (`sa4_summary.txt`), figures `sa4_d1_times_vs_N.png`, `sa4_d1_vs_R.png`, `sa4_d1_even_modes.png`, `sa4_d1_nscan.png`, `sa4_qb_floquet.png`, `sa4_d2_alpha.png`; reads K6 checkpoints read-only | ~3 s |
| `experiments/k8/sa4_chain_analyze.py` | D3 tables (`sa4_chain_summary.txt`), `sa4_d3_meter.png`, `sa4_d3_factorisation.png` | ~3 s |
| `experiments/k8/sa4_d4_return.py report` | D4 table (`sa4_d4_summary.txt`), `sa4_d4_split.png` | ~1 s |

**Long campaigns and runs** (all ≤ 5 min per process except the three listed in §8; chained by `experiments/k8/sa4_queue.sh <items-file>`, two queues share one item file and never run more than 2 heavy processes):

| item(s) | script / command | what | CPU |
|---|---|---|---|
| `b{16,24,33,34,36,40,48,64}_m1n_y4_0.1`, `b{31,37}_m1n_y4_0.1_s4`, `b36_m1n_y6a_0.2` | `sa4_runs.py run <name>` (K6's `sa4_core.py`) | D1 ensembles | 135–735 s each |
| `a32_long_y6a_0.2_to1e9` | `sa4_extend.py` (once, < 1 s) then `sa4_runs.py run` | D2 control 5e8 → 1e9 | 1634 s |
| `a64_m1n_y6a_0.2`, `a16_m1n_y6a_0.2` | `sa4_runs.py run` | D2 N-dependence | 1024 s, 1674 s |
| (direct) | `sa4_qb.py validate` | FIK q₀ = 3 check | ~10 s |
| `qb:<N>` | `sa4_qb.py scan <N>` | q₀ = 1 breather Floquet along R, N = 16, 24, 32, 34, 36, 40 | 15–60 s each |
| `qb:epsN17-31`, `qb:epsN33-36`, `qb:epsN37-39`, `qb:eps0.01` | `sa4_qb.py scan eps…` | breather at βε = 0.01 for each N | 30–290 s |
| `qb:nscan` | `sa4_qb.py scan nscan` | fine N scan, 4 seeds, t ≤ 6e5 | ~60 s |
| `qb:traj` | `sa4_qb.py scan traj` | breather-start vs mode-1-start trajectories | ~90 s |
| (direct) | `sa4_krylov.py check` | Chebyshev vs ED at N = 14 | ~10 s |
| `krylov:ed N 1.0 r0 r1` | `sa4_krylov.py ed …` | ED calibration, N = 8–14, 40 realisations each | 1–338 s |
| `krylov:model N 1.0 r0 r1` | `sa4_krylov.py model …` | envelope model N = 16, 18, 20 | 10–120 s |
| `krylov:kry N 1.0 r0 r1 [j]` | `sa4_krylov.py kry …` | Chebyshev runs N = 16 (3 × 8 realisations), 18 (4 × 3), 20 (4 realisations × 3 starts, one start per process) | 170–270 s each |
| `d4:k6`, `d4:pnz`, `d4:new`, `d4:k6h`, `d4:geometry` | `sa4_d4_return.py split <case>` | D4 entry split, hysteresis test, geometry | 23–212 s |

**Core-hours used:** ≈ 4.35 (single-core CPU time of all logged K8.sa4 processes, from checkpoint `wall_used` and process logs; budget 8). K6's earlier 1526 s on the reused D2 checkpoint are not counted.

**Drivers:**
- `sa4_queue.sh`: the lock-based two-slot work queue used for almost everything.
- `sa4_chain.sh`: the simple chain driver used during the first 30 min.
- `sa4_ckpt/items.txt`: the item list as run (git-ignored).

**Data files:**
- `sa4_summary.txt`
- `sa4_chain_summary.txt`
- `sa4_d4_summary.txt`
- `sa4_d4_geometry.txt`
- `sa4_qb_validate.csv`
- `sa4_qb_scan_N{16,24,32,34,36,40…}.csv`
- `sa4_qb_eps0.01*.csv` (+ `_failed.csv`)
- `sa4_qb_traj.csv`
- `sa4_d1_nscan.csv`
- `sa4_chain_check.csv`
- `sa4_chain_ed.csv`
- `sa4_chain_kry.csv`
- `sa4_chain_model.csv`
- `sa4_d4_split.csv`

## 10. Figures (all looked at)
- `figures/k8/sa4_d1_nscan.png`: **headline D1.** Frozen or not, N by N, coloured by breather stability.
- `figures/k8/sa4_d1_times_vs_N.png`: T_A, T_B and parity break vs N (8-seed ensembles; frozen runs as lower bounds).
- `figures/k8/sa4_d1_vs_R.png`: times in mode-1 periods vs R, N scan vs K6's N = 32 ε-scan (R does not decide).
- `figures/k8/sa4_d1_even_modes.png`: even-mode energy vs t (parity breaking).
- `figures/k8/sa4_qb_floquet.png`: max |μ| − 1 of the q₀ = 1 breather vs R for several N, with βε = 0.01 marked.
- `figures/k8/sa4_d2_alpha.png`: window ξ vs t: N = 32 (K6 Yoshida-4; Yoshida-6 to 1e9), N = 16 and N = 64 (Yoshida-6).
- `figures/k8/sa4_d3_meter.png`: time-averaged meter vs N with the envelope model and its N → ∞ value.
- `figures/k8/sa4_d3_factorisation.png`: snapshot/(e^{γ−1} × time average) vs N for two snapshot windows.
- `figures/k8/sa4_d4_split.png`: 1/(τδ) vs δ, split into far and near entries, three starts, plus the hysteresis variant.
