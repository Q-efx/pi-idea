# K6.sa4 report: B2, FPUT "never or not yet?"

Subagent K6.sa4, 2026-11-30. Brief: `research/kickoff/K6_ticks_and_leftovers.md` §4 B2 and §8. Rules: `research/00_PROGRAM.md` §3.
All numbers come from code written here (`experiments/k6/sa4_*.py`). K1's `fput.py` was imported only to cross-check initial conditions and trajectories, and was run once unchanged (`k1_check_long.py 0.2`) to test its determinism.
All predictions were posted to `research/SCRATCHPAD.md` (`[K6.sa4]` entries) before the corresponding comparison. The tables are reproduced by `sa4_analyze.py`, which writes `experiments/k6/sa4_summary.txt`.

## Plain-language summary

- **The question.** We put all the energy of a 32-bead chain into its slowest wave, at very low energy. Does the energy ever spread evenly over all 32 waves ("never"), or does it just take very long ("not yet")?
- **First, a correction to round 1.** K1 thought part of the slow spreading at ε = 1e-3 might be an artefact of the computer's step size. It is not.
  - The chain is chaotic: tiny differences double about every 40,000 time units.
  - So a single run is like a single throw of dice. K1's three numbers were three throws.
  - With 8–16 runs per setting, three different integrators give the same average to within 0.6 standard errors.
- **α chain (cubic springs), ε = 1e-3: "not yet", and we watched it happen.**
  - The energy sits nearly frozen for about 3e7 time units, then leaks into the short waves.
  - In all 8 runs it is evenly shared, on time average, by 2–6e8 time units. That is about 6 million swings of the slowest wave.
  - Scans at higher energy predicted the same order (with a power law about 2× too optimistic).
- **β chain (quartic springs), ε = 0.01: it depends on how you start.**
  - Start from the slowest wave: the energy stays locked in 4 odd waves (modes 1, 3, 5, 7), unchanged from t = 1e5 to 1e9 in all 8 runs. No chaos is detectable.
  - At a slightly higher energy (0.012), such locked states broke loose after 3e7–1e8 in 2 of 8 runs. So "frozen" is not proof of "never".
  - Start with the same energy spread over the 4 slowest waves with random phases: the chain is chaotic and shares the energy evenly by about 2e7.
- **For the π idea.** Equal sharing is reached only on average. Snapshots stay at the Boltzmann value ξ ≈ 0.67, as K1 found. How long it takes depends steeply on energy (≈ ε^−3…−4.5) and, for β, on the starting state. Nothing singles out π or 98%.

## 1. Set-up and method

- **Model.** As in K1:
  - fixed-end FPUT chain, N = 32, H = Σp²/2 + Σ_bonds [r²/2 + αr³/3 + βr⁴/4];
  - energy E = ε·N; time unit √(m/κ); slowest-mode period T₁ = 66.0;
  - α-FPUT: α = 1, β = 0;
  - β-FPUT: α = 0, β = 1.
- **Equality meter.** ξ = e^S/N of the harmonic mode-energy shares.
  - *Cumulative ξ*: shares of the mode energies averaged from t = 0. This is K1's measure, here sampled every time unit (K1 sampled 400 times per decade).
  - *Window ξ*: shares averaged over [t/2, t] (or [1e7, 1e8]).
  - *Snapshot ξ*: shares of the instantaneous energies. The equalised snapshot value is 0.668 for N = 32 (K1 #21).
- **Initial-condition families.**
  - *anchor*: all energy in mode 1, displacement only. This is K1's exact initial condition (identical to `fput.py`).
  - *m1n*: mode 1 plus an energy fraction 1e-8 spread over the other 31 modes with random phases, from `default_rng(seed)`. This is `fput.py`'s `noise` convention.
  - *ulp*: the same with fraction 1e-28 (about 1e-14 relative in q).
  - *lowk*: energy split equally over modes 1–4 with random phases.
- **Integrators (own code, `sa4_core.py`).** Symmetric compositions of the drift-kick-drift leapfrog:
  - **y4**: Yoshida/Suzuki triple jump, the same scheme as `fput.py`;
  - **y6a**: Yoshida's 6th-order "solution A", 7 stages;
  - **y6tj**: triple jump of y4;
  - lf2 for reference.
  - **Orders measured** (`sa4_core.py selftest`): 2.00 / 4.0 / 6.0 / 6.1. The y6a coefficients were typed from memory; the measured order validates them.
  - Cross-check with `fput.py`: the y4 trajectory at dt 0.05 agrees to 3e-14 at t = 1e3.
  - Speed on one core at N = 32: 0.066 µs per y4 step and 0.144 µs per y6a step (×1.6 with the tangent map).
- **Lyapunov exponent.** Exact tangent map of the numerical map, renormalised every time unit.
  - Finite-difference check: 3.047334 vs 3.047335.
  - Benettin two-trajectory check (`sa4_lyap_check.py`, d₀ = 1e-8, rescaled every 10 time units):
    - α, ε = 1e-3, t = 1e7: 1.389e-5 vs 1.391e-5;
    - β, ε = 0.01: 7.0e-7 vs 8.7e-7, both still falling.
- **Campaigns.**
  - Checkpointed in `experiments/k6/sa4_ckpt/*.npz`, ≤ 240 s per process.
  - A chunked run is bit-identical to an uninterrupted one.
  - The 1e9 α run reproduces the 1e8 ensemble's seeds 0–7 exactly (difference 0.0), so the code is deterministic.
  - Scan campaigns stop at 1.5× the time when all 8 seeds have cumulative ξ ≥ 0.9.
- **Equalisation times** (per seed):
  - **T_A**: cumulative ξ ≥ 0.9 (K1's convention; lags behind the actual sharing);
  - **T_B**: window [t/2, t] ξ ≥ 0.9.
  - Ensemble values are geometric means.

## 2. Integrator convergence on K1's anchor (α, ε = 1e-3, t = 1e8) — single trajectories

Campaigns `a_anchor_*`; figure `figures/k6/sa4_anchor_convergence.png`.

| integrator | dt | max rel. energy error (to 1e8) | cum. ξ(1e6) | cum. ξ(1e7) | cum. ξ(1e8) | rise 1e7→1e8 | λ(1e8) |
|---|---|---|---|---|---|---|---|
| y4 | 0.2 | 6.3e-5 | 0.267 | 0.279 | 0.294 | +0.015 | 1.31e-5 |
| y4 | 0.1 | 2.1e-5 | 0.273 | 0.288 | 0.431 | +0.143 | 1.67e-5 |
| y4 | 0.05 | 9.7e-7 | 0.270 | 0.300 | 0.394 | +0.094 | 1.73e-5 |
| y4 | 0.025 | 6.6e-8 | 0.266 | 0.279 | 0.430 | +0.151 | 1.74e-5 |
| y6a | 0.2 | 6.0e-7 | 0.262 | 0.277 | 0.310 | +0.033 | 1.18e-5 |
| y6a | 0.1 | 3.5e-8 | 0.267 | 0.292 | 0.459 | +0.167 | 1.71e-5 |
| y6a | 0.05 | 1.2e-10 | 0.264 | 0.272 | 0.297 | +0.025 | 1.05e-5 |
| K1 `fput.py` y4 | 0.2 / 0.1 / 0.05 | 5.6e-4 / 2.0e-5 / 9.6e-7 | – | 0.282 / 0.294 / 0.297 | 0.550 / 0.426 / 0.358 | +0.27 / +0.13 / +0.06 | – |

- **Up to t ≈ 1e5 all curves coincide; afterwards they fan out with no ordering in accuracy.** The two most accurate runs (y6a dt 0.05 and 0.1) give the smallest (0.297) and the largest (0.459) ξ(1e8).
- **Determinism vs sensitivity.**
  - K1's `fput.py`, re-run here, reproduces its 0.550 exactly: it is deterministic.
  - My implementation of the same algorithm (agreeing to 3e-14 at t = 1e3; it differs only in floating-point operation order) ends at 0.294.
  - The 4-seed ULP test (perturbation about 1e-14 relative, y4 dt 0.2) gives ξ(1e8) = 0.373 / 0.508 / 0.340 / 0.360. That is the same spread as the 1e-8-noise ensemble: round-off alone produces K1-sized differences.
- **Predictability horizon.** The first time at which the snapshot shares differ from the y6a dt 0.05 run by more than 0.1 in L1 norm:
  - y4: 3.5e4 / 8.9e4 / 2.0e5 / 5.6e5 (dt 0.2 / 0.1 / 0.05 / 0.025);
  - y6a: 2.1e5 / 5.6e5 (dt 0.2 / 0.1).
  - A 16-fold smaller error buys only a factor of about 2.5 in horizon (exponential divergence, λ ≈ 1.5e-5).
  - **Single-trajectory values at 1e8 are random draws; comparing them across dt cannot reveal an integrator effect.**

**Size of the modified Hamiltonian** (`sa4_modham.py` → `sa4_modham.txt`; `figures/k6/sa4_dispersion.png`).
- **Energy error on the anchor orbit for t ≤ 2e4** (the size of H̃ − H on the orbit):
  - y4: 2.6e-5 / 1.6e-6 / 1.0e-7 / 6.3e-9 at dt 0.2 / 0.1 / 0.05 / 0.025 (fitted order 4.00);
  - y6a: 6.9e-8 / 1.1e-9 / 1.7e-11 / 2.3e-13 (order 6.05).
- **Physical scales on the same orbit, relative to H:**
  - cubic energy: 7.4e-3;
  - non-integrable remainder relative to the Toda lattice, Σα²r⁴/6: 4.8e-4. FPUT = Toda − α²r⁴/6 + …, and this remainder drives the slow equipartition (Benettin et al.).
- **Integrator error relative to that remainder:** 5% (y4 dt 0.2), 0.3% (dt 0.1), 0.02% (dt 0.05), 1.4e-4 (y6a dt 0.2).
  - The energy error grows as the short waves fill: to 6.3e-5 (my y4 dt 0.2 anchor at 1e8), 5.6e-4 (K1's dt 0.2 run, which happened to equalise more) and 1.0e-3 (y4 dt 0.2 at 1e9, equalised).
  - So y4 dt 0.2 is marginal by this criterion. The ensembles (§3) show it is statistically harmless to 1e8, and the y6a control (§8) covers the late phase.
- **Dispersion distortion** |ω̃_k/ω_k − 1| at k = 32:
  - y4: 1.7e-3 / 1.1e-4 / 6.6e-6 / 4.1e-7 (dt 0.2 / 0.1 / 0.05 / 0.025);
  - y6a: 1.5e-5 / 2.4e-7 (dt 0.2 / 0.1);
  - long waves are much smaller (the y6a floor of about 1e-12 at small k is arccos round-off).

## 3. α, ε = 1e-3: ensembles decide (`figures/k6/sa4_ensemble_alpha.png`, `sa4_leak_alpha.png`)

All runs to t = 1e8.

| ensemble | family | seeds | cum. ξ(1e7) | cum. ξ(1e8) mean ± s.e. (s.d.) | rise 1e7→1e8 | window ξ [1e7, 1e8] | snapshot ξ in [1e7, 1e8] | λ(1e8) mean [min, max] | max rel. energy error |
|---|---|---|---|---|---|---|---|---|---|
| y4 dt 0.2 | m1n | 16 | 0.277 | 0.405 ± 0.018 (0.072) | +0.129 ± 0.018 | 0.419 | 0.261 | – | 5.6e-4 |
| y4 dt 0.05 | m1n | 8 | 0.294 | 0.424 ± 0.025 (0.072) | +0.130 ± 0.025 | 0.437 | 0.276 | 1.63e-5 [1.2, 1.9]e-5 | 1.9e-6 |
| y6a dt 0.1 | m1n | 8 | 0.281 | 0.411 ± 0.021 (0.059) | +0.130 ± 0.020 | 0.425 | 0.265 | 1.66e-5 [1.5, 1.9]e-5 | 4.9e-8 |
| y4 dt 0.2 | lowk (modes 1–4, random phases) | 8 | 0.353 | 0.644 ± 0.034 (0.096) | +0.292 ± 0.018 | 0.672 | 0.427 | 1.79e-5 [1.7, 1.9]e-5 | 7.7e-4 |

- **The integrators agree in distribution.**
  - The pairwise differences of the m1n means are −0.019 ± 0.031, −0.006 ± 0.028 and +0.013 ± 0.033 (≤ 0.6 s.e.).
  - The mean rises are +0.129 / +0.130 / +0.130.
  - K1's 0.550 / 0.426 / 0.358 all lie inside the seed distribution (0.30–0.53; 0.550 is +2 s.d.).
  - **K1's dt trend was the scatter of single chaotic trajectories; K1's dt = 0.2 rise was not an integrator artefact.**
- **The rise is physical.** The energy in modes 9–32 (window [t/2, t]) goes 0.038 (1e5) → about 0.05 (1e6) → 0.055–0.077 (1e7) → 0.24 (1e8), identically in all three m1n ensembles. Equal sharing would be 0.75.
- **Chaos.**
  - λ(t) is flat at 1.2–1.7e-5 from 1e6 to 1e8 (converged); identical for y4 dt 0.05 and y6a dt 0.1, and for the anchor (1.71–1.73e-5); confirmed by the two-trajectory method.
  - Seeds that equalise more have larger λ: anchor runs range from 1.05e-5 (flattest) to 1.74e-5 (strongest riser).
- **The random-phase start (lowk) is about 2.5× faster** but has the same λ: the start changes the pace, not the outcome.

## 4. β, ε = 0.01: the starting state decides (`figures/k6/sa4_ensemble_beta.png`, `sa4_leak_beta.png`)

| ensemble (8 seeds, t = 1e8) | cum. ξ(1e6) | cum. ξ(1e7) | cum. ξ(1e8) | snapshot ξ in [1e7, 1e8] | modes 9–32 | λ(1e8) | max rel. energy error |
|---|---|---|---|---|---|---|---|
| m1n, y4 dt 0.1 | 0.076 | 0.076 | 0.076 ± 0.000 | 0.071 | 0.005 (constant 1e5…1e8) | 9.7e-8 [8.4e-8, 1.0e-7] | 4.1e-7 |
| m1n, y6a dt 0.2 (4 seeds) | 0.076 | 0.076 | 0.076 ± 0.000 | 0.071 | 0.005 | 9.7e-8 [9.5e-8, 1.0e-7] | 1.3e-8 |
| lowk, y4 dt 0.1 | 0.342 | 0.774 | 0.982 ± 0.003 | 0.665 | 0.61 (1e7), 0.73 (1e8) | 1.81e-4 [1.8e-4, 1.9e-4] | 8.0e-5 |

- **Mode-1 start: frozen and regular to 1e8.**
  - Time-averaged shares are 0.658 / 0.262 / 0.061 / 0.015 in modes 1 / 3 / 5 / 7 (K1's frozen numbers), unchanged from 1e5.
  - The even modes stay at the noise level (total 3e-8): the odd-parity subspace, invariant for β, is transversally stable here.
  - λ(t) falls as 1/t: 2.7e-5 → 5.1e-6 → 7.1e-7 → 9.7e-8 at 1e5…1e8, about 0.5·ln t/t. That is regular (torus) motion as far as measurable, the same for both integrators.
- **Same energy, random phases over modes 1–4: equalised.**
  - T_B = 0.7–1.8e7, T_A = 1.8–3.8e7 (all 8 seeds).
  - The snapshot ξ sits at the Boltzmann/Dirichlet value; λ = 1.8e-4, 2000× the mode-1 value.
- **Reading.** At β, ε = 0.01, N = 32 the phase space has a regular region, reached from the mode-1 start, and a chaotic one, reached from the random-phase start.
- **Literature.**
  - Benettin, Livi & Ponno, J. Stat. Phys. 135, 873 (2009), on scaling laws vs initial conditions: abstract only, details to verify.
  - q-breathers (Flach, Ivanchenko & Kanakov, arXiv:nlin/0508039; fixed ends) as summarised: stability parameter R = 6βE(N+1)/π², instability at R ≈ 1 toward the modes q₀ ± 1, with the analysis done for q₀ = 3.
  - Our frozen state has R = 6.4 yet is stable against the even modes. Whether the formula applies to q₀ = 1 is to verify; not claimed.

## 5. Equipartition-time scans and extrapolation (`figures/k6/sa4_teq_a.png`, `sa4_teq_b.png`, `sa4_teq_bl.png`)

Scans use 8 seeds per ε, y6a dt 0.2 (energy errors ≤ 1.1e-5, except 3.3e-4 at β ε = 0.3) and the tangent map. Values are geometric means [min, max].

**α, mode-1 start (m1n).**

| ε | T_A | T_B | λ |
|---|---|---|---|
| 0.01 | 1.8e5 [1.3e5, 2.2e5] | 1.1e5 | 6.6e-4 |
| 0.007 | 4.8e5 [2.2e5, 8.5e5] | 2.5e5 | 3.6e-4 |
| 0.005 | 1.16e6 [5.3e5, 2.8e6] | 7.1e5 | 2.0e-4 |
| 0.0035 | 4.4e6 [3.2e6, 9.0e6] | 2.5e6 | 1.1e-4 |
| 0.0025 | 1.38e7 [8.9e6, 2.0e7] | 7.6e6 | 6.7e-5 |
| 0.002 | 3.25e7 [2.2e7, 5.6e7] | 1.9e7 | 4.4e-5 |
| **0.001 (direct, §8)** | **≥ 7.5e8** (6/8 seeds by 1e9: 5.3–9.4e8) | **3.9e8 [2.1e8, 6.3e8]** | 1.65e-5 |

- The scan matches K1's single values (1.2e5 at 0.01, 1.1e6 at 0.005).
- **Fits over 0.002–0.01.**
  - T_A ∝ ε^−3.25 and T_B ∝ ε^−3.21; local slopes steepen, −2.2 → −4.0.
  - Extrapolated to 1e-3: T_A ≈ 2.7e8 (3.8e8 from the three lowest ε) and T_B ≈ 1.5e8 (2.1e8).
  - The direct 1e9 run gives T_B = 3.9e8 and T_A ≥ 7.5e8. **The power-law extrapolation was optimistic by a factor of 2–3**; the local slope from 0.002 to 0.001 is −4.4 (T_B) and ≤ −4.5 (T_A).
  - That steepening is in line with a stretched-exponential law at fixed N (Benettin & Ponno 2011, abstract).
  - The low-ε slope of about −4.4 is close to the (α²e)^−4 that I derive from Onorato et al.'s ε^−8 (periodic N = 32; conversion to verify).
- **λ ∝ ε^1.67** over the scan, extrapolating to λ(1e-3) = 1.4e-5 against 1.65e-5 measured: ε = 1e-3 lies on the same chaotic branch.

**β, mode-1 start (m1n).**

| ε | T_A | T_B | λ |
|---|---|---|---|
| 0.3 | 5.4e3 | 2.2e3 | 3.9e-2 |
| 0.1 | 8.0e3 | 4.3e3 | 1.1e-2 |
| 0.05 | 3.9e4 | 2.0e4 | 4.1e-3 |
| 0.03 | 2.4e5 | 9.0e4 | 1.6e-3 |
| 0.02 | 1.1e6 | 4.6e5 | 7.5e-4 |
| 0.015 | 5.0e6 [3.2e6, 6.7e6] | 2.1e6 | 4.1e-4 |
| 0.012 | not reached by 1e8 in 8/8 seeds (cumulative ξ 0.098) | – | 7.6e-6 [3.8e-7, 5.3e-5] |
| 0.01 (direct) | not reached; frozen (§4, §8) | – | 9.7e-8 |

- **Local slopes** run −0.35, −2.3, −3.6, −3.7, −5.3, then worse than −13 from 0.015 to 0.012.
- **REFUTED: a power-law extrapolation.** Through the three lowest equalised points it predicts T_A(0.01) ≈ 2.6e7, which the 12 frozen ε = 0.01 seeds (two integrators, to 1e8) refute.
- **Metastability at ε = 0.012.**
  - All 8 seeds look exactly like the frozen 0.01 state until 3e7: cumulative ξ 0.083, modes 9–32 hold 0.009, λ ∝ 1/t.
  - Then seed 5 breaks out (λ → 5.3e-5, modes 9–32 → 0.28 by 1e8) and seed 3 starts to (λ 4.8e-6, 0.018).
  - The break-out time rises from ≤ 7e6 (0.015, all seeds) to > 1e8 (0.012, 6/8 seeds).
- **Chaotic branch.** λ of the equalised points ∝ ε^1.52 extrapolates to about 3e-4 at 0.01. The random-phase start there has 1.8e-4 (on the branch); the mode-1 start has 1e-7 and falling (off it).

**β, random phases over modes 1–4 (lowk; the kind of start used by Lvov & Onorato).**

| ε | T_A | T_B | λ |
|---|---|---|---|
| 0.05 | 3.0e4 | 1.9e4 | 4.2e-3 |
| 0.03 | 1.6e5 | 8.3e4 | 1.6e-3 |
| 0.02 | 8.0e5 | 4.3e5 | 7.2e-4 |
| 0.015 | 2.7e6 | 1.3e6 | 4.2e-4 |
| 0.01 | 2.1e7 [1.2e7, 4.2e7] | 1.0e7 | 1.8e-4 |
| 0.007 | ≥ 1e8 (7/8 seeds not reached; cumulative ξ 0.79) | ≈ 8e7 (4/8 not reached) | 7.3e-5 |

- **T_A ∝ ε^−4.05 and T_B ∝ ε^−3.9** over 0.01–0.05 (local slopes −3.3 … −5.1). This is consistent with Lvov & Onorato's ε⁻⁴ (periodic N = 32; ε mapping to verify).
- **Cross-checks at ε = 0.01, same seeds:**
  - y6a dt 0.2 gives T_A 2.1e7 and y4 dt 0.1 gives 2.5e7;
  - an Onorato-like criterion (ensemble-averaged snapshot spectrum, ξ ≥ 0.9) gives 1.0e7, close to T_B.
- **λ ∝ ε^1.96**, the ε² of the β literature (qualitative).

## 6. Lyapunov exponents (`figures/k6/sa4_lyapunov.png`, `sa4_lambda_eps.png`)

| case | λ at t = 1e8 | λ(t) | check |
|---|---|---|---|
| α ε = 1e-3, mode 1 | 1.63–1.66e-5 (ensembles), 1.05–1.74e-5 (anchors) | flat from 1e6 to 1e8: **chaotic** | y4 dt 0.05 = y6a dt 0.1 to 2%; two-trajectory ratio 0.998 |
| α ε = 1e-3, random phases | 1.79e-5 | flat | – |
| β ε = 0.01, mode 1 | 9.7e-8 | ∝ 1/t from 1e5 to 1e8: **regular as far as measurable** | y4 dt 0.1 = y6a dt 0.2 (9.71e-8 vs 9.72e-8) |
| β ε = 0.01, random phases | 1.81e-4 | flat: chaotic | – |

- **λ(ε) on the equalising branches:** α ε^1.67; β mode-1 ε^1.52; β random phases ε^1.96.
  - Extrapolations to the target energy match the direct chaotic runs (α: 1.4e-5 vs 1.65e-5; β random phases: 1.8e-4 vs 1.8e-4).
  - Benettin–Pasquali–Ponno (large N, fixed ends, random data) report χ ∝ ε^{3/2} (α+β) and ε² (β). Our exponents are of the same order; different set-ups, so the comparison is qualitative only.
- **Chaos is not speed.** At α ε = 1e-3, 1/λ ≈ 6e4 while T_B ≈ 4e8, about 6000 Lyapunov times. Positive λ says "it will mix", not "it mixes fast". This agrees with Christodoulidi & Flach (2025, abstract): 1/λ is systematically shorter than the equilibration time.

## 7. Literature (verification status per item; nothing from memory alone)

| reference | what it says (as read) | how read | relevance and set-up differences |
|---|---|---|---|
| M. Onorato, L. Vozella, D. Proment, Y. V. Lvov, "Route to thermalization in the α-Fermi–Pasta–Ulam system", PNAS 112(14), 4208–4213 (2015); arXiv:1402.1603 | α-FPUT; six-wave resonances drive thermalisation; t_eq ∝ ε⁻⁸, no threshold. Eq. 9: ε = (α/m)(γ/m)^{1/4}√(Σ_k ω_k\|a_k(0)\|²), a_k = (P_k − iω_kQ_k)/√(2ω_k), Q_k = (1/N)Σ_j q_j e^{−i2πkj/N}. **Periodic**, N = 32; 6th-order Yoshida; about 1000 random-phase realisations (modes ±1 or ±1…±5); t_eq when the entropy of the ensemble-averaged spectrum reaches 1e-3; ε = 0.0566–0.11 | arXiv abstract plus ar5iv HTML via a fetch summary | **My derivation (to verify against the PNAS text):** Parseval gives Σω\|a\|² = H₂/N = e, so ε = α√e and t_eq ∝ (α²e)⁻⁴. Their ε range is e ≈ 3e-3…1.2e-2, our scan range. Fixed N = 32 ≡ the antisymmetric sector of a periodic chain of 66. |
| Y. V. Lvov, M. Onorato, "Double scaling in the relaxation time in the β-FPUT model", PRL 120, 144301 (2018); arXiv:1802.07686 | ε = βH₂(0)/N; T_eq ∝ ε⁻⁴ (weak; six-wave), ∝ ε⁻¹ for ε ≳ 0.1 (Chirikov overlap); N = 32 periodic; modes ±1…±5 random phases, 2000 realisations | abstract plus ar5iv HTML via a fetch summary | Their ε ≈ our βε. We find ε^−4.05 for the random-phase start. |
| G. Benettin, A. Ponno, J. Stat. Phys. 144, 793–812 (2011), doi:10.1007/s10955-011-0277-9 | Low-frequency initial excitations; "at any fixed N the equilibrium time is found to be a stretched exponential in 1/ε"; crossover to a power law as N → ∞ | abstract only (search snippet; publisher page not accessible) | Explains why our fixed-N power-law extrapolation was optimistic. Exponents and boundary conditions: to verify. |
| G. Benettin, H. Christodoulidi, A. Ponno, J. Stat. Phys. 152, 195–212 (2013) | FPU as a perturbed Toda lattice; two time scales; τ ∝ ε^−a with a = 5/2 for their set-up | search-result summaries only | Motivates the non-Toda remainder as the physical scale (§2). Set-up and exponent: to verify. |
| G. Benettin, S. Pasquali, A. Ponno, arXiv:1801.05199 (journal: to verify) | Fixed ends, N = 64…16384, random data: χ ∝ ε^{3/2} (α+β), ε² (β); Toda χ = 0; equilibrium-time exponents 9/4 (α+β, β) | ar5iv HTML via a fetch summary | λ(ε) comparison only (large N, random data). |
| H. Christodoulidi, S. Flach, "Measuring FPUT thermalization with Toda integrals", arXiv:2511.08149 (2025; abstract: accepted in *Chaos*) | α-FPUT; equilibration time size-independent for long chains but growing dramatically below a critical size; critical energy density ∝ 1/N² (possible KAM regime); 1/λ shorter than the equilibration time | arXiv abstract | For N = 32, 1/N² ≈ 1e-3 (prefactor unknown) is our α ε. |
| S. Flach, M. V. Ivanchenko, O. I. Kanakov, arXiv:nlin/0508039 (PRE 73, 036618 per a Springer reference list; to verify); PRL 95, 064102 (2005) | q-breathers; fixed ends; instability threshold R = 6βE(N+1)/π² ≈ 1 toward the modes q₀ ± 1 (β analysis for q₀ = 3); unstable q-breathers stay localised; threshold ≈ the weak-chaos threshold | ar5iv HTML via a fetch summary | Possibly relevant to the frozen β mode-1 state. Applicability to q₀ = 1 is open. |
| G. Benettin, R. Livi, A. Ponno, J. Stat. Phys. 135, 873–893 (2009) | initial conditions matter for FPU scaling laws | abstract (repository listing) | Context for §4. |
| Casetti, Livi, Pettini (PRL 1995), λ ∝ ε² for β | not found | – | not used |

## 8. Long runs to t = 1e9 (`figures/k6/sa4_long_alpha.png`, `sa4_long_beta.png`, `sa4_verdict.png`)

**α, ε = 1e-3, m1n, 8 seeds, y4 dt 0.2** (`a_long_y4_0.2`; seeds 0–7 reproduce `a_m1n_y4_0.2` exactly at 1e8).

| t | cum. ξ mean [min, max] | window ξ [t/2, t] | modes 9–32 | snapshot ξ | rel. energy error |
|---|---|---|---|---|---|
| 1e7 | 0.275 [0.269, 0.281] | 0.279 | 0.054 | 0.205 | 4.8e-5 |
| 1e8 | 0.386 [0.304, 0.454] | 0.464 | 0.217 | 0.435 | 4.3e-4 |
| 2e8 | 0.581 [0.407, 0.696] | 0.736 | 0.447 | 0.589 | 7.0e-4 |
| 3e8 | 0.708 [0.554, 0.835] | 0.866 | 0.574 | 0.675 | 9.4e-4 |
| 5e8 | 0.821 [0.730, 0.896] | 0.929 | 0.659 | 0.638 | 9.6e-4 |
| 1e9 | 0.927 [0.884, 0.957] | 0.972 | 0.718 | 0.694 | 1.0e-3 |

- **T_B** is reached in 8/8 seeds: 2.1, 3.0, 3.2, 4.0, 4.5, 4.7, 4.7, 6.3 (×1e8); geometric mean 3.9e8, median 4.2e8, i.e. about 6e6 periods of the slowest wave.
- **T_A** is reached in 6/8 seeds by 1e9 (5.3–9.4e8).
- The snapshot ξ climbs to the equalised Boltzmann value (≈ 0.67) and stays there, the energy in modes 9–32 approaches 24/32 = 0.75, and the cumulative ξ heads to 1 (no 98% plateau, as K1 #23).
- **Accuracy control** (`a_long_y6a_0.2`: 4 seeds, y6a dt 0.2, to 5e8; max relative energy error 6.2e-6, 160× below y4 dt 0.2's 1.0e-3):

  | t | y6a: cum. ξ / window ξ / modes 9–32 / snapshot ξ | y4 (8 seeds): same |
  |---|---|---|
  | 1e8 | 0.418 / 0.500 / 0.243 / 0.344 | 0.386 / 0.464 / 0.217 / 0.435 |
  | 2e8 | 0.582 / 0.725 / 0.437 / 0.613 | 0.581 / 0.736 / 0.447 / 0.589 |
  | 3e8 | 0.709 / 0.878 / 0.574 / 0.678 | 0.708 / 0.866 / 0.574 / 0.675 |
  | 5e8 | 0.829 / 0.943 / 0.675 / 0.692 | 0.821 / 0.929 / 0.659 / 0.638 |

  T_B (y6a) = 2.5 / 3.5 / 3.7 / 4.0 ×1e8, geometric mean 3.4e8 (y4: 3.9e8, range 2.1–6.3e8). **The late equalisation is the same with a 160× more accurate integrator**, so it is physics, not the y4 dt 0.2 energy error.

**β, ε = 0.01, m1n, 8 seeds, y4 dt 0.2** (`b_long_y4_0.2`; at 1e8 it agrees with the dt 0.1 runs to 5e-5 in ξ).
- At every checkpoint (1e7, 3e7, 1e8, 2e8, 3e8, 4e8, 5e8, 1e9) every seed has cumulative ξ = 0.076 and window ξ = 0.076, with 0.0051 of the energy in modes 9–32.
- The time-averaged shares at 1e9 are 0.658 / 0.262 / 0.061 / 0.015 (modes 1 / 3 / 5 / 7), and the even modes total 3.5e-8 (noise level).
- Max relative energy error 8.2e-6.
- **No break-out in 8 × 1e9 time units** (about 1.5e7 slowest-wave periods per seed).

## 9. Verdicts

- **α-FPUT, ε = 1e-3, N = 32, mode-1 start: "not yet", and now observed: it equalises within reach.**
  - Chaotic (λ = 1.65e-5, converged, dt-independent).
  - Near-frozen until about 3e7, then the energy leaks into the short waves.
  - Window-averaged equal sharing is reached at T_B = 2–6e8 (8/8 seeds); cumulative ξ = 0.93 at 1e9.
  - Extrapolation from ε = 0.002–0.01 gave the right order (1.5–2e8 for T_B) but was optimistic by about 2×.
  - With random phases over modes 1–4 it is about 2.5× faster.
- **β-FPUT, ε = 0.01, N = 32.**
  - **Mode-1 start:** undecided; frozen and regular on all reachable times (12 seeds to 1e8 with two integrators, 8 seeds to 1e9; λ ∝ 1/t). A power law from higher ε would have predicted equalisation by about 3e7 (REFUTED). The ε = 0.012 break-outs show that such frozen states can be metastable, so "never" cannot be concluded from finite runs.
  - **Random-phase start (modes 1–4), same energy:** equalises within reach (T_A ≈ 2e7, T_B ≈ 1e7).
- **K1's dt = 0.2 rise was NOT an integrator artefact.** K1 #24's three values are draws from the chaotic single-trajectory distribution. The y4 dt 0.2 error is not negligible by the modified-Hamiltonian criterion, but statistically harmless to 1e8.

## 10. Claims ledger

| # | claim | status | evidence |
|---|---|---|---|
| 1 | My y4 / y6a / y6tj have orders 4.0 / 6.0 / 6.1; y6a's coefficients (typed from memory) are correct | VERIFIED | `sa4_core.py selftest` |
| 2 | K1's `fput.py` is deterministic; the same algorithm with round-off-level differences gives ξ(1e8) = 0.294 instead of 0.550 | VERIFIED | `k1repro_fput_0.2.log`; §2 |
| 3 | α ε = 1e-3, N = 32 is chaotic: λ = 1.65e-5, converged 1e6–1e8, the same for y4 dt 0.05 and y6a dt 0.1, confirmed by two methods | VERIFIED | §3, §6, `sa4_lyap_check.txt` |
| 4 | K1 #24's dt-dependence was chaotic scatter, not an integrator artefact: three ensembles agree in mean ξ(1e8) (≤ 0.6 s.e.) and rise (+0.129…0.130) | VERIFIED (refutes the integrator hypothesis, K6 lead P8 and my S2) | §3 |
| 5 | y4 dt 0.2's modified Hamiltonian is 5% of the non-Toda remainder early and up to ~100% of it late in strongly equalised runs; dt ≤ 0.1 is ≤ 0.3% | VERIFIED (numbers); "marginal" is my judgement | §2, `sa4_modham.txt` |
| 6 | α ε = 1e-3 (mode 1) equalises: T_B = 2.1–6.3e8 (8/8 seeds), cumulative ξ(1e9) = 0.93; the snapshot ξ reaches the Boltzmann value | VERIFIED (y4 dt 0.2, 8 seeds; y6a dt 0.2 control, 4 seeds: T_B 2.5–4.0e8, same curves within seed scatter) | §8 |
| 7 | α mode-1 T_eq(ε) is not one power law at N = 32: local slopes steepen from −2.2 to −4.4 as ε falls from 0.01 to 0.001; a fit over 0.002–0.01 underestimates T_eq(1e-3) by 2–3× | VERIFIED | §5 |
| 8 | β ε = 0.01 mode-1 start: no detectable chaos (λ ∝ 1/t), shares frozen in the odd modes, to t = 1e9 (8/8 seeds) | VERIFIED (finite time); "never" not decidable | §4, §8 |
| 9 | β ε = 0.01 random-phase (modes 1–4) start equalises (T_A ≈ 2e7), with λ 2000× larger: the outcome depends on the starting state, not the energy alone | VERIFIED | §4 |
| 10 | β mode-1 T_eq is threshold-like below ε ≈ 0.015; a power-law extrapolation to 0.01 fails | VERIFIED / power law REFUTED | §5 |
| 11 | At β ε = 0.012 frozen-looking mode-1 states are metastable: 2/8 seeds break out between 3e7 and 1e8 after looking regular (λ ∝ 1/t) | NEW-OBSERVATION here (moderate confidence that it is not new in the literature: long-lived metastable FPU states are a known theme; specific references to verify) | §5 |
| 12 | β random-phase T_eq ∝ ε^−4.05 (ε 0.01–0.05), consistent with Lvov–Onorato's ε⁻⁴ | VERIFIED here; literature agreement modulo boundary conditions and the ε mapping (to verify) | §5 |
| 13 | λ ∝ ε^1.5…2 on the chaotic branches; the extrapolations hit the direct runs | VERIFIED | §6 |
| 14 | 1/λ ≪ T_eq (6e4 vs 4e8 at α 1e-3): chaos is necessary but says nothing about the time to equalise | VERIFIED | §6 |
| 15 | Onorato's ε⁻⁸ corresponds to (α²e)⁻⁴ in energy density | NEW (my derivation from their definitions as relayed); to verify against the paper | §7 |

## 11. Open issues

1. The 1e9 α run used y4 dt 0.2 (energy error up to 1e-3 once equalised). The y6a control covers 4 seeds to 5e8 with identical statistics, but nothing beyond 5e8 was checked with the more accurate integrator.
2. β mode-1 at ε = 0.01: "never" cannot be shown numerically. Arnold diffusion / Nekhoroshev-type escape at astronomically long times is not excluded. The ε = 0.012 break-outs show the danger.
3. Mapping of the literature's ε and boundary conditions (periodic vs fixed) is only derived or relayed, not checked against the full papers. The Benettin–Ponno stretched-exponential exponent was not read.
4. Only N = 32 was studied. K1 found strong N-dependence (β ε = 0.01 equalises at N = 64).
5. The Flach et al. q-breather threshold (R = 6.4 here) vs the observed transverse stability of the β mode-1 state is unresolved.

## 12. Files and run commands (from the project root, prefix `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`)

- `experiments/k6/sa4_core.py`: integrators, tangent map, initial conditions, checkpointed `Campaign`. `… sa4_core.py selftest` (~15 s), `… bench` (~20 s).
- `experiments/k6/sa4_runs.py`: registry of all campaigns with costs. `run <name> [budget]`, `status`, `list`.
- `experiments/k6/sa4_chain.sh <names…>`: runs campaigns to completion in ≤ 240 s processes (optional `SA4_GATE=2.5` load gate). `sa4_drive.sh` is an alias of it.
- `experiments/k6/sa4_analyze.py`: summary mode, rebuilds `sa4_summary.txt` and all figures from the checkpoints (~5 s).
- `experiments/k6/sa4_modham.py` → `sa4_modham.txt`, `figures/k6/sa4_dispersion.png` (~40 s).
- `experiments/k6/sa4_lyap_check.py` → `sa4_lyap_check.txt` (~70 s).
- **Campaign CPU (single core):** 21,600 s ≈ 6.0 core-hours in 38 campaigns. Per-campaign times are in the checkpoints (`wall_used`); `sa4_runs.py status` lists them. The largest are `a_long_y4_0.2` 3,250 s, `b_long_y4_0.2` 3,280 s, `a_m1n_y6a_0.1` 1,960 s, `a_long_y6a_0.2` 1,530 s and `a_m1n_y4_0.05` 1,810 s.
- **Figures** (all looked at): `figures/k6/sa4_verdict.png` (headline), `sa4_anchor_convergence.png`, `sa4_ensemble_alpha.png`, `sa4_leak_alpha.png`, `sa4_ensemble_beta.png`, `sa4_leak_beta.png`, `sa4_lyapunov.png`, `sa4_lambda_eps.png`, `sa4_teq_a.png`, `sa4_teq_b.png`, `sa4_teq_bl.png`, `sa4_long_alpha.png`, `sa4_long_beta.png`, `sa4_dispersion.png`.

## 13. Predictions vs outcomes (posted before each comparison; failed ones included)

| # | prediction (time posted) | outcome |
|---|---|---|
| S1 (14:59) | my y4 dt 0.05 ≠ K1's 0.358 exactly but within ±0.06 | ✓ 0.394 |
| S2 (14:59) | dt 0.2 ensemble ≥ 0.45 and > 2 s.e. above converged, i.e. K1's dt 0.2 rise is an integrator artefact | **FAILED**: 0.405 vs 0.411 / 0.424 |
| S3 (14:59) | converged ξ(1e8) = 0.40 ± 0.08; s.d. 0.03–0.10; rise +0.03…+0.15 | ✓ 0.41–0.42; 0.06–0.07; +0.13 |
| S4-α (14:59) | λ ≈ 3e-6 (1e-6…1e-5), dt-converged | **FAILED on size** (1.65e-5); dt-convergence ✓ |
| S4-β (14:59) | λ(1e8) < 1e-6, falling ∝ ln t/t | ✓ for the mode-1 start (9.7e-8); not for the random-phase start (not considered) |
| S5-α (14:59) | a = 3 ± 1; T_eq(1e-3) ≈ 1e8.5–1e9.5 | ✓ a = 3.25; T_B = 3.9e8, T_A ≈ 7.5e8 |
| S5-β (14:59) | steepening; no reliable power law to 0.01; frozen on reachable times | ✓ (mode-1 start); the random-phase start follows ε^−4 instead |
| S6 (14:59) | y4 dispersion error ≥ 1e-4 for the upper half of modes at dt 0.2; ≤ 1e-6 at dt 0.05 | half: ✓ at dt 0.2; **FAILED** at 0.05 (6.6e-6) |
| refined (15:07) | ensembles agree within 2 s.e.; means 0.33–0.42; λ 1–2e-5 dt-independent | ✓ (0.424 just above 0.42) |
| long α (15:58) | T_B in ≥ 6/8 by 1e9, median ≈ 3e8; cumulative ξ(1e9) 0.75–0.90 with A mostly not reached | T_B ✓ (8/8, median 4.2e8); **FAILED** on cumulative ξ (0.93) and on A (6/8 reached): it equalised faster than I expected |
| scans (15:58) | α exponent 3 ± 1; β slopes steepen; T(β 0.012) > 1e8 for most seeds | ✓ |
| bl (16:09) | exponent 4 ± 1.5; T_A(0.01) ≈ 1e7; λ ∝ ε² | ✓ 4.05; 2.1e7 (factor 2); ε^1.96 |
| β long (16:36) | no break-out by 1e9 in ≥ 7/8 seeds | ✓ 8/8 frozen (modes 9–32 hold 0.0051 throughout) |
| lead P8 | converged ξ(1e8) ≤ 0.36, rise ≤ +0.06, K1's rise mostly integrator; λ 1e-6…1e-4; β frozen | **FAILED** on ξ, the rise and the attribution; ✓ on the λ range and on β frozen (mode-1 start only) |
