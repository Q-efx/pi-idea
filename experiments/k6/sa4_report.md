# K6.sa4 report: B2, FPUT "never or not yet"

Subagent K6.sa4, 2026-11-30. Brief: `research/kickoff/K6_ticks_and_leftovers.md` §4 B2 and §8. Rules: `research/00_PROGRAM.md` §3.
All numbers come from code written here (`experiments/k6/sa4_*.py`). K1's `fput.py` was imported only to cross-check, and was run once unchanged (`k1_check_long.py 0.2`) to test its determinism.

## Plain-language summary

[filled at the end]

## 1. Set-up and method

- **Model.** As in K1:
  - fixed-end FPUT chain, N = 32, H = Σp²/2 + Σ_bonds [r²/2 + αr³/3 + βr⁴/4];
  - energy E = ε·N;
  - α-FPUT: α = 1, β = 0, ε = 1e-3;
  - β-FPUT: α = 0, β = 1, ε = 0.01.
- **Equality meter.** ξ = e^S/N of the harmonic mode-energy shares.
  - "Cumulative ξ": ξ of the mode energies averaged from t = 0 (K1's measure). Here the average is sampled every 1 time unit, K1 sampled 400 times per decade.
  - "Window ξ": ξ of the energies averaged over [t/2, t] or [1e7, 1e8].
  - "Snapshot ξ": ξ of the instantaneous energies.
- **Initial-condition families.**
  - *anchor*: all energy in mode 1, displacement only. This is K1's exact initial condition, identical to `fput.py` to 0.0.
  - *m1n*: mode 1 plus an energy fraction 1e-8 spread over the other 31 modes with random phases. This is `fput.py`'s `noise` convention; seeds 0–7, or 0–15.
  - *ulp*: the same with fraction 1e-28, i.e. about 1e-14 relative in q (round-off scale).
  - *lowk*: energy split equally over modes 1–4 with random phases. This is the kind of random-phase ensemble used in the literature; seeds 0–7.
- **Integrators (own code, `sa4_core.py`).** Symmetric compositions of the drift-kick-drift leapfrog:
  - **y4**: Yoshida/Suzuki triple jump, the same scheme as `fput.py`;
  - **y6a**: Yoshida-1990 6th-order "solution A", 7 stages;
  - **y6tj**: triple jump of y4, 9 stages;
  - lf2 for reference.
  - Orders were *measured* (`sa4_core.py selftest`): 2.00 / 4.0 / 6.0 / 6.1. The y6a coefficients were typed from memory, and the measured order 6.0 validates them.
  - Cross-checks against `fput.py`:
    - initial conditions are identical;
    - the y4 trajectory at dt = 0.05 agrees to 3e-14 at t = 1e3.
  - Speed: 0.066 µs per y4 step and 0.144 µs per y6a step at N = 32 on one core; the tangent map costs about ×1.6.
- **Lyapunov exponent.** Exact tangent map of the numerical map, renormalised every time unit.
  - Checked against finite differences: growth factor 3.047334 vs 3.047335.
  - Checked against Benettin's two-trajectory method (d₀ = 1e-8, rescaled every 10 time units, `sa4_lyap_check.py`):
    - α, ε = 1e-3, t = 1e7: 1.391e-5 vs 1.389e-5;
    - β, ε = 0.01: 8.7e-7 vs 7.0e-7, both unconverged there.
- **Campaigns.**
  - Checkpointed in `experiments/k6/sa4_ckpt/*.npz`, at most 240 s per process.
  - A resume test is bit-identical to an uninterrupted run.
  - Scan campaigns stop early at 1.5× the time at which all 8 seeds reach cumulative ξ ≥ 0.9.

## 2. Integrator convergence on K1's anchor (α, ε = 1e-3, mode-1 start, t = 1e8)

`sa4_runs.py` campaigns `a_anchor_*` (with tangent map); table from `sa4_summary.txt`; figure `figures/k6/sa4_anchor_convergence.png`.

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

- **Up to t ≈ 1e5 all curves coincide.** Afterwards they fan out. The fan does not order with accuracy:
  - the two most accurate runs (y6a dt 0.05 and 0.1; energy errors 1e-10 and 3e-8) give the *smallest* (0.297) and the *largest* (0.459) ξ(1e8);
  - the rise from 1e7 to 1e8 is not monotonic in dt for either integrator.
- **Determinism vs sensitivity.**
  - Re-running K1's own `fput.py` (`k1_check_long.py 0.2`) reproduces 0.266 / 0.282 / 0.339 / 0.419 / 0.550 exactly: K1's code is deterministic.
  - My implementation of the *same* algorithm at the same dt agrees with it to 3e-14 at t = 1e3 (it differs only in floating-point operation order, e.g. fused multiply-adds), yet ends at 0.294.
  - With or without my tangent-map code path the result is identical (0.294). The difference from `fput.py` is therefore pure round-off, amplified by chaos.
- **Predictability horizon.** The first time at which the snapshot shares differ from the most accurate run (y6a dt 0.05) by more than 0.1 in L1 norm:
  - y4: 3.5e4 / 8.9e4 / 2.0e5 / 5.6e5 at dt 0.2 / 0.1 / 0.05 / 0.025;
  - y6a: 2.1e5 / 5.6e5 at dt 0.2 / 0.1.
  - Each 16-fold reduction of the integration error buys only a factor of about 2.5 in horizon, as expected for exponential divergence (λ ≈ 1.5e-5, Lyapunov time ≈ 7e4).
  - A single trajectory's ξ(1e8) is therefore a random draw. Comparing single trajectories at different dt cannot detect an integrator effect.

### Size of the modified Hamiltonian vs the physical nonlinearity (`sa4_modham.py`, `sa4_modham.txt`)
- **Energy error on the anchor orbit, t ≤ 2e4** (= max|H̃ − H| on the orbit up to constants):
  - y4: 2.6e-5 / 1.6e-6 / 1.0e-7 / 6.3e-9 at dt 0.2 / 0.1 / 0.05 / 0.025 (fitted order 4.00);
  - y6a: 6.9e-8 / 1.1e-9 / 1.7e-11 / 2.3e-13 (order 6.05).
- **Physical nonlinear scales on the same orbit:**
  - cubic energy ⟨|Σαr³/3|⟩/H = 7.4e-3;
  - the non-integrable remainder relative to the Toda lattice, ⟨Σα²r⁴/6⟩/H = 4.8e-4. FPUT = Toda − α²r⁴/6 + …, and this remainder is what drives equipartition at low ε (Benettin–Christodoulidi–Ponno).
- **Ratio of integrator error to the non-Toda remainder:** 5% (y4, dt 0.2), 0.3% (dt 0.1), 0.02% (dt 0.05), 1.4e-4 (y6a dt 0.2).
  - At late times the energy error grows as energy reaches the short waves: up to 6.3e-5 for my y4 dt 0.2 runs and 5.6e-4 in the dt = 0.2 run of K1's `fput.py`. The latter is the same order as the non-Toda remainder, so y4 dt = 0.2 is *marginal* by this criterion.
- **Dispersion distortion (exact, harmonic part).** |ω̃_k/ω_k − 1| for the shortest wave (k = 32):
  - y4: 1.7e-3 / 1.1e-4 / 6.6e-6 / 4.1e-7 at dt 0.2 / 0.1 / 0.05 / 0.025;
  - y6a: 1.5e-5 / 2.4e-7 at dt 0.2 / 0.1;
  - long waves are far smaller. Figure: `figures/k6/sa4_dispersion.png` (the ~1e-12 floor at small k for y6a is arccos round-off).

## 7. Literature (verification status stated per item; nothing here is from memory alone)

| reference | what it says (as read) | how read | relevance / set-up differences |
|---|---|---|---|
| M. Onorato, L. Vozella, D. Proment, Y. V. Lvov, "Route to thermalization in the α-Fermi–Pasta–Ulam system", PNAS 112(14), 4208–4213 (2015); arXiv:1402.1603 | α-FPUT; six-wave resonant interactions drive thermalisation, t_eq ∝ ε⁻⁸, no threshold. Their Eq. 9: ε = (α/m)(γ/m)^{1/4}·√(Σ_k ω_k\|a_k(0)\|²) with a_k = (P_k − iω_k Q_k)/√(2ω_k) and Q_k = (1/N)Σ_j q_j e^{−i2πkj/N}. **Periodic** boundaries; simulations at N = 32; 6th-order Yoshida integrator; about 1000 random-phase realisations (modes ±1 or ±1…±5); t_eq = time at which an entropy s(t) of ensemble-averaged spectra reaches 0.001; ε = 0.0566–0.11 | abstract (arXiv, search) plus the ar5iv HTML text via a fetch summary | **My derivation (to verify against the PNAS text):** by Parseval, Σ_k ω_k\|a_k\|² = H₂/N = e (harmonic energy per particle), so ε = α√e and t_eq ∝ (α²e)⁻⁴. Their ε range is e ≈ 3.2e-3…1.2e-2 at α = 1, i.e. the range of our α scan. Differences from ours: periodic vs fixed ends (fixed N = 32 ≡ antisymmetric sector of a periodic chain of 66), ensemble-averaged spectra vs our per-trajectory time averages, and a different threshold. |
| Y. V. Lvov, M. Onorato, "Double scaling in the relaxation time in the β-FPUT model", PRL 120, 144301 (2018); arXiv:1802.07686 | ε = β·H₂(0)/N (β times the harmonic energy density). T_eq ∝ ε⁻⁴ at weak nonlinearity (six-wave resonances); T_eq ∝ ε⁻¹ for ε ≳ 0.1; Chirikov overlap at the transition; N = 32 **periodic**; modes ±1…±5 random phases, 2000 realisations | abstract plus ar5iv HTML via a fetch summary | Their ε equals our β ε (up to H₂ vs H). Same set-up differences as above. |
| G. Benettin, A. Ponno, "Time-scales to equipartition in the Fermi–Pasta–Ulam problem: finite-size effects and thermodynamic limit", J. Stat. Phys. 144, 793–812 (2011), doi:10.1007/s10955-011-0277-9 | Low-frequency initial excitations. "At any fixed N the equilibrium time is found to be a stretched exponential in 1/ε"; for N → ∞ at fixed ε, a crossover to a power law | abstract only (search snippet; the publisher page was not accessible) | Our N = 32 is a fixed-N study, so a power-law extrapolation may *under*estimate T_eq. Exponents and boundary conditions: to verify. |
| G. Benettin, H. Christodoulidi, A. Ponno, "The Fermi–Pasta–Ulam problem and its underlying integrable dynamics", J. Stat. Phys. 152, 195–212 (2013) | FPU viewed as a perturbed **Toda** lattice; two time scales at small ε; equilibrium time τ ~ ε^{−a}, a = 5/2 reported for their set-up | search-result summaries only | Motivates the non-Toda remainder used in §2 as the physical scale. Exponent and set-up (α+β model, large N): to verify. |
| G. Benettin, S. Pasquali, A. Ponno, "The Fermi–Pasta–Ulam problem and its underlying integrable dynamics: an approach through Lyapunov exponents", arXiv:1801.05199 (journal: to verify) | **Fixed ends**, N = 64…16384, random near-microcanonical initial data: χ ∝ ε^a with a → 3/2 for the α+β model (fit 1.57) and a ≈ 2 for β (fit 2.05). Toda χ = 0. Equilibrium-time exponents quoted as 9/4 (α+β, β), 3 (βT), 4 (γT) | ar5iv HTML via a fetch summary | Large-N, random initial conditions, so not directly our N = 32 mode-1 start. Used only for the λ(ε) comparison. |
| H. Christodoulidi, S. Flach, "Measuring FPUT thermalization with Toda integrals", arXiv:2511.08149 (2025; abstract says accepted in *Chaos*) | α-FPUT; Toda-integral equilibration time is size-independent for long chains but grows dramatically below a critical size; critical energy density ∝ 1/N² (possible KAM regime); 1/λ is systematically shorter than the equilibration time | arXiv abstract page | For N = 32, 1/N² ≈ 1e-3 (prefactor unknown) is the order of our ε. This supports the extreme slowness at ε = 1e-3. |
| Casetti, Livi, Pettini, PRL (1995), λ ∝ ε² for β-FPUT | not found by my search | – | not used |

## 3. α, ε = 1e-3: ensembles decide (`a_m1n_*`; `figures/k6/sa4_ensemble_alpha.png`, `sa4_leak_alpha.png`, `sa4_lyapunov.png`)

Mode 1 plus 1e-8 random-phase noise, t = 1e8.

| ensemble | seeds | cum. ξ(1e7) | cum. ξ(1e8) mean ± s.e. (s.d.) | rise 1e7→1e8 | window ξ [1e7, 1e8] | snapshot ξ in [1e7, 1e8] | λ(1e8) mean [min, max] | max rel. energy error |
|---|---|---|---|---|---|---|---|---|
| y4 dt 0.2 | 16 | 0.277 | 0.405 ± 0.018 (0.072) | +0.129 ± 0.018 | 0.419 | 0.261 | – | 5.6e-4 |
| y4 dt 0.05 | 8 | 0.294 | 0.424 ± 0.025 (0.072) | +0.130 ± 0.025 | 0.437 | 0.276 | 1.63e-5 [1.2, 1.9]e-5 | 1.9e-6 |
| y6a dt 0.1 | 8 | 0.281 | 0.411 ± 0.021 (0.059) | +0.130 ± 0.020 | 0.425 | 0.265 | 1.66e-5 [1.5, 1.9]e-5 | 4.9e-8 |

- **Integrators agree in distribution.**
  - Pairwise differences of the ensemble means are −0.019 ± 0.031, −0.006 ± 0.028 and +0.013 ± 0.033 (all ≤ 0.6 s.e.).
  - The mean rise from 1e7 to 1e8 is +0.129 / +0.130 / +0.130 in all three.
  - K1's three single values (0.550 / 0.426 / 0.358) all lie inside this distribution (seed range 0.30–0.53; 0.550 is +2 s.d.).
  - **K1's dt-dependence was the scatter of single chaotic trajectories, not an integrator effect, and K1's dt = 0.2 rise was not an artefact.** VERIFIED.
- **The rise is physical and slow.**
  - The window-averaged energy in modes 9–32 rises from 0.038 (1e5) to 0.047–0.057 (1e6), 0.055–0.077 (1e7) and 0.24 (1e8), the same in all three ensembles. Equal sharing would be 24/32 = 0.75.
  - The snapshot ξ in [1e7, 1e8] is 0.26–0.28, far below the equalised snapshot value 0.668 (Dirichlet, K1 #21).
- **Chaos.**
  - λ(t) is flat at 1.2–1.7e-5 from t = 1e6 to 1e8 (`sa4_lyapunov.png`), so it is converged.
  - It is the same for y4 dt 0.05 and y6a dt 0.1 (1.63e-5 vs 1.66e-5), and the same for the anchor initial condition (1.71–1.73e-5).
  - It agrees with the two-trajectory method (1.389e-5 vs 1.391e-5 at t = 1e7, seed 0).
  - Lyapunov time ≈ 6e4 ≈ 900 periods of the slowest mode.
- **Seeds and λ.** Seeds that equalise more have larger λ (anchor runs: λ = 1.05e-5 for the flattest, 1.74e-5 for the strongest riser). The chaos is not uniform: it grows as energy reaches the short waves.

## 4. β, ε = 0.01: the starting state decides (`b_m1n_y4_0.1`, `b_lowk_y4_0.1`; `figures/k6/sa4_ensemble_beta.png`, `sa4_leak_beta.png`, `sa4_lyapunov.png`)

| ensemble (8 seeds, y4 dt 0.1, t = 1e8) | cum. ξ(1e6) | cum. ξ(1e7) | cum. ξ(1e8) mean ± s.e. | snapshot ξ in [1e7, 1e8] | energy in modes 9–32 | λ(1e8) | max rel. energy error |
|---|---|---|---|---|---|---|---|
| mode 1 + 1e-8 noise | 0.076 | 0.076 | 0.076 ± 0.000 | 0.071 | 0.005 at 1e5, 1e6, 1e7 and 1e8 | 9.7e-8 [8.4e-8, 1.0e-7], falling ∝ 1/t | 4.1e-7 |
| modes 1–4, equal energy, random phases | 0.342 | 0.774 | 0.982 ± 0.003 | 0.665 (Dirichlet 0.668) | 0.61 at 1e7 | 1.81e-4 [1.8e-4, 1.9e-4] | 8.0e-5 |

- **Mode-1 start: no sign of equalisation over 1e8.**
  - The time-averaged shares are 0.658 / 0.262 / 0.061 / 0.015 in modes 1 / 3 / 5 / 7, unchanged from 1e5 to 1e8. These are K1's frozen numbers.
  - The even modes stay at the noise level (total 3e-8). The odd-parity subspace, which is invariant for the β chain, is transversally stable here.
  - The finite-time λ falls as 1/t: 2.7e-5 (1e5), 5.1e-6 (1e6), 7.1e-7 (1e7), 9.7e-8 (1e8), about 0.5·ln t/t. This is the signature of regular, quasi-periodic motion on a torus; no chaos is detectable.
  - Two-trajectory check at 1e7: 7.0e-7 vs 8.7e-7 (tangent map), both still falling.
- **Same energy, random phases over modes 1–4: equalised.**
  - Criterion B (window ξ ≥ 0.9) is reached at 0.7–1.8e7 in all 8 seeds; criterion A (cumulative ξ ≥ 0.9) at 1.8–3.8e7.
  - The snapshot ξ settles at the Boltzmann/Dirichlet value.
  - λ = 1.8e-4, 2000× larger than for the mode-1 start.
- **Reading.** At β, ε = 0.01, N = 32 the phase space holds both a regular region (reached from the mode-1 start, ξ frozen at 0.076) and a chaotic one (reached from a random-phase low-mode start, equalised in ~1e7). "Never or not yet" is therefore not a property of the energy alone but of where the chain starts.
- **Literature (abstract-level).** Benettin, Livi & Ponno, J. Stat. Phys. 135, 873 (2009), "The Fermi–Pasta–Ulam problem: scaling laws vs. initial conditions", report that initial conditions matter for FPU scaling. Details: to verify.
- **q-breathers (to verify).** Flach, Ivanchenko & Kanakov (arXiv nlin/0508039; fixed ends) give a q-breather stability parameter R = 6βE(N+1)/π² with parametric instability at R ≈ 1 toward the modes q₀ ± 1. Their β analysis as summarised used q₀ = 3. Our state has R = 6.4 yet is stable against the even modes, so whether the formula applies to q₀ = 1, where only one neighbour (q = 2) exists, is "to verify". Not claimed.

## 5. Equipartition-time scans and extrapolation (`a_scan_*`, `b_scan_*`, `bl_scan_*`; `figures/k6/sa4_teq_a.png`, `sa4_teq_b.png`, `sa4_teq_bl.png`, `sa4_lambda_eps.png`)

**Set-up.**
- 8 seeds per ε; y6a dt = 0.2 (energy errors ≤ 3e-4 at β ε = 0.3, ≤ 1.1e-5 elsewhere); tangent map on.
- Two criteria, each evaluated per seed:
  - **T_A**: cumulative ξ ≥ 0.9 (K1's convention; lags behind the actual sharing);
  - **T_B**: ξ of the energies averaged over the window [t/2, t] ≥ 0.9.
- Tables give the geometric mean over seeds [min, max]. λ is the finite-time value at the end of each run.

**α, mode-1 start (mode 1 + 1e-8 noise).**

| ε | T_A | T_B | λ |
|---|---|---|---|
| 0.01 | 1.8e5 [1.3e5, 2.2e5] | 1.1e5 | 6.6e-4 |
| 0.007 | 4.8e5 [2.2e5, 8.5e5] | 2.5e5 | 3.6e-4 |
| 0.005 | 1.16e6 [5.3e5, 2.8e6] | 7.1e5 | 2.0e-4 |
| 0.0035 | 4.4e6 [3.2e6, 9.0e6] | 2.5e6 | 1.1e-4 |
| 0.0025 | 1.38e7 [8.9e6, 2.0e7] | 7.6e6 | 6.7e-5 |
| 0.002 | 3.25e7 [2.2e7, 5.6e7] | 1.9e7 | 4.4e-5 |

- Consistent with K1's single values: t_eq = 1.2e5 at 0.01 and 1.1e6 at 0.005.
- **Fits.**
  - T_A ∝ ε^−3.25 over all six points; the local slopes steepen, −2.7 → −3.8.
  - Extrapolated: T_A(1e-3) ≈ 2.7e8; 3.8e8 using the three lowest ε (ε^−3.57).
  - T_B(1e-3) ≈ 1.5e8 (2.1e8 from the three lowest ε).
  - λ ∝ ε^1.67, extrapolating to λ(1e-3) = 1.4e-5 against **1.65e-5 measured directly**. The ε = 1e-3 chain sits on the same chaotic branch as the scan.
- **Comparison with the literature (to verify).**
  - Onorato et al. 2015 predict t_eq ∝ (α²e)^−4 in energy density (my conversion of their ε^−8; periodic N = 32, ensemble-averaged spectra, entropy threshold 1e-3). Our fixed-end, time-averaged, mode-1 exponent of 3.2–3.6 is somewhat shallower but steepening toward low ε.
  - Benettin et al. report τ ∝ ε^−a with a = 9/4 to 5/2 for large N and random data (snippet-level). A stretched-exponential law at fixed N (Benettin & Ponno 2011) would make the extrapolation *optimistic*.

**β, mode-1 start.**

| ε | T_A | T_B | λ |
|---|---|---|---|
| 0.3 | 5.4e3 | 2.2e3 | 3.9e-2 |
| 0.1 | 8.0e3 | 4.3e3 | 1.1e-2 |
| 0.05 | 3.9e4 | 2.0e4 | 4.1e-3 |
| 0.03 | 2.4e5 | 9.0e4 | 1.6e-3 |
| 0.02 | 1.1e6 | 4.6e5 | 7.5e-4 |
| 0.015 | 5.0e6 [3.2e6, 6.7e6] | 2.1e6 | 4.1e-4 |
| 0.012 | **not reached by 1e8 in 8/8 seeds** (cumulative ξ 0.098) | – | 7.6e-6 [3.8e-7, 5.3e-5] |

- **Local slopes** run −0.35, −2.3, −3.6, −3.7, −5.3, then the 0.015 → 0.012 step exceeds −13.
- **A power law through the three lowest equalised points predicts T_A(0.01) ≈ 2.6e7**, which the direct ε = 0.01 runs refute: 12 seeds, two integrators, frozen to 1e8. REFUTED: a power-law extrapolation for the β mode-1 start.
- **Metastability at ε = 0.012.**
  - All 8 seeds look identical to the frozen ε = 0.01 state until t = 3e7: cumulative ξ 0.083, energy in modes 9–32 0.009, λ(t) falling as 1/t.
  - Between 3e7 and 1e8, seed 5 breaks out (λ → 5.3e-5, modes 9–32 hold 0.28) and seed 3 begins to (λ 4.8e-6, 0.018).
  - Frozen-looking mode-1 states can therefore be long-lived and metastable. The break-out time rises from ≤ 7e6 (ε = 0.015, all seeds) to > 1e8 (ε = 0.012, 6 of 8 seeds).
- **Chaotic branch.** λ for the equalised β points follows roughly ε^1.5 (fit over 0.015–0.3), which extrapolates to λ(0.01) ≈ 3e-4. The random-phase start at ε = 0.01 has λ = 1.8e-4, on that branch; the mode-1 start, at about 1e-7 and falling, is not.

## 6. Lyapunov exponents (`figures/k6/sa4_lyapunov.png`, `sa4_lambda_eps.png`; `sa4_lyap_check.txt`)

| case | λ at t = 1e8 | behaviour of λ(t) | dt / integrator check |
|---|---|---|---|
| α ε = 1e-3, mode 1 (+ noise / anchor) | 1.63–1.66e-5 (ensembles); 1.05–1.74e-5 (single anchors) | flat from 1e6 to 1e8 → converged, **chaotic** | y4 dt 0.05 = y6a dt 0.1 (1.63e-5 vs 1.66e-5); two-trajectory method agrees (ratio 0.998) |
| β ε = 0.01, mode 1 + noise | 9.7e-8 | falls ∝ 1/t (2.7e-5 → 5.1e-6 → 7.1e-7 → 9.7e-8 at 1e5…1e8) → **regular** as far as measurable | y4 dt 0.1 (8 seeds) = y6a dt 0.2 (4 seeds): 9.71e-8 vs 9.72e-8 |
| β ε = 0.01, modes 1–4 random phases | 1.81e-4 | flat → chaotic | – |

**λ(ε) on the equalising branches.**
- α mode-1 start: ∝ ε^1.67 (ε = 0.002–0.01).
- β mode-1 start: ∝ ε^1.52 (ε = 0.015–0.3).
- β random phases: ∝ ε^1.91 (ε = 0.015–0.03 and up).
- **Each extrapolation to the target energy matches the direct chaotic runs:**
  - α: 1.4e-5 predicted, 1.65e-5 measured;
  - β random phases: 1.9e-4 predicted, 1.8e-4 measured.
- **Literature** (Benettin–Pasquali–Ponno, arXiv:1801.05199; large N, fixed ends, random data): χ ∝ ε^{3/2} for α+β and ∝ ε² for β. Our N = 32 exponents (1.5–1.9) are of the same order. These are different set-ups, so the comparison is only qualitative.
- **Chaos and equalisation time.** 1/λ is far shorter than T_eq: at α ε = 1e-3, 1/λ ≈ 6e4 while T_B ≈ 1–2e8. Positive λ means "it will mix eventually", not "it mixes fast". This agrees with the remark in Christodoulidi & Flach (2025, abstract) that 1/λ is systematically shorter than the equilibration time.

**β, random phases over modes 1–4** (the kind of start used by Lvov & Onorato).

| ε | T_A | T_B | λ |
|---|---|---|---|
| 0.05 | 3.0e4 | 1.9e4 | 4.2e-3 |
| 0.03 | 1.6e5 | 8.3e4 | 1.6e-3 |
| 0.02 | 8.0e5 | 4.3e5 | 7.2e-4 |
| 0.015 | 2.7e6 | 1.3e6 | 4.2e-4 |
| 0.01 | 2.1e7 [1.2e7, 4.2e7] | 1.0e7 | 1.8e-4 |
| 0.007 | ≥ 1e8 (7/8 seeds not reached; cumulative ξ 0.79) | ≈ 8e7 (4/8 not reached) | 7.3e-5 |

- **Fit:** T_A ∝ ε^−4.05 over ε = 0.01–0.05 (local slopes −3.3, −4.0, −4.2, −5.1); T_B ∝ ε^−3.9. This is consistent with Lvov & Onorato's T_eq ∝ ε⁻⁴ at weak nonlinearity (periodic N = 32; mapping of ε to verify). The ε = 0.007 point lies above the fit, so the curve steepens at the low end.
- **Integrator cross-check at ε = 0.01, same seeds:** y6a dt 0.2 gives T_A 2.1e7, y4 dt 0.1 (`b_lowk_y4_0.1`) gives 2.5e7.
- **A third criterion,** the ensemble-averaged snapshot spectrum with ξ ≥ 0.9 (close to Onorato's procedure), gives 1.0e7 at ε = 0.01, consistent with T_B.
- **λ ∝ ε^1.96** (ε = 0.01–0.05), the ε² of the β literature (Benettin–Pasquali–Ponno, large N; qualitative).

## 9. Predictions vs outcomes (all predictions were posted to `research/SCRATCHPAD.md` before the comparison)

| # | prediction (time posted) | outcome |
|---|---|---|
| S1 (14:59) | my y4 dt 0.05 does not reproduce K1's 0.358 exactly, but lands within ±0.06 | ✓ 0.394 |
| S2 (14:59) | the dt = 0.2 ensemble mean is ≥ 0.45 and > 2 s.e. above the converged ensembles, i.e. K1's dt = 0.2 rise is an integrator artefact | **FAILED**: 0.405 ± 0.018 vs 0.411 / 0.424 (≤ 0.6 s.e. apart) |
| S3 (14:59) | converged mean ξ(1e8) = 0.40 ± 0.08; seed s.d. 0.03–0.10; rise +0.03…+0.15 | ✓ 0.411 / 0.424; s.d. 0.06–0.07; rise +0.130 |
| S4-α (14:59) | λ ≈ 3e-6 (1e-6…1e-5), dt-converged within 30% | **FAILED on size**: 1.65e-5. dt-convergence ✓ (2%) |
| S4-β (14:59) | λ(1e8) < 1e-6, still falling ∝ ln t/t | ✓ 9.7e-8, ∝ 1/t (mode-1 start). It does not hold for the random-phase start (1.8e-4), which I had not considered |
| S5-α (14:59) | T_eq ∝ ε^−a with a = 3 ± 1; T_eq(1e-3) ≈ 1e8.5–1e9.5 → "not yet" | ✓ a = 3.25 (T_A) / 3.21 (T_B); measured directly T_B ≈ 2–6e8 |
| S5-β (14:59) | local slopes keep steepening; no reliable power law to 0.01; "frozen on reachable times" | ✓ for the mode-1 start; the random-phase start instead follows ε^−4 and equalises at 0.01 |
| S6 (14:59) | y4 dispersion error ≥ 1e-4 for the upper half of the modes at dt 0.2; ≤ 1e-6 at dt 0.05 | half ✓: 3.9e-4 at k = 16 for dt 0.2; **FAILED** at dt 0.05 (up to 6.6e-6) |
| refined (15:07) | the three ensembles agree within 2 s.e.; means 0.33–0.42; s.d. ≥ 0.05; rise ≥ +0.03; λ 1–2e-5, dt-independent within 20% | ✓ (the y4 dt 0.05 mean 0.424 is just above 0.42) |
| long α (15:58) | window ξ ≥ 0.9 in ≥ 6/8 seeds by 1e9; median T_B ≈ 3e8 (1.5e8–1e9); cumulative ξ(1e9) 0.75–0.90 | ✓ 8/8; T_B 2.1–6.3e8 (median ≈ 4.6e8); cumulative ξ(1e9): see §8 |
| scans (15:58) | α exponent 3 ± 1 ✓; β local slopes steepen below 0.03 ✓; T_eq(β 0.012) > 1e8 for most seeds ✓ (8/8) | ✓ |
| bl (16:09) | exponent 4 ± 1.5; T_A(0.01) ≈ 1e7; T(0.005) > 1e8; λ ∝ ε² | ✓ 4.05; T_A(0.01) = 2.1e7 (factor 2); λ ∝ ε^1.96. The 0.005 point was not run; 0.007 gives > 1e8 |
| β long (16:36) | no break-out by 1e9 in ≥ 7/8 seeds | see §8 |
| **lead P8** (K6 START) | converged ξ(1e8) ≤ 0.36 and rise ≤ +0.06; "K1's dt = 0.2 rise was mostly integrator"; λ 1e-6…1e-4; "not yet, far beyond 1e8"; β frozen | **FAILED** on ξ (0.41), on the rise (+0.13) and on the integrator attribution. ✓ on the λ range and on "β frozen" for the mode-1 start. "Far beyond 1e8" is half right: T_B ≈ 4e8 |
