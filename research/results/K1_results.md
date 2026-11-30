# K1 — Return or equalise? The energy circle in many dimensions — results

Status: **done.** All six hypotheses (H1–H6) were tested. One sub-question cannot be settled with finite runs and is deferred with the evidence below: whether low-energy FPUT chains ever equalise ("never" vs "not yet", #24).

## Plain-language summary (≤ 12 lines, for the user)

1. **The sphere.** With N energy forms, the energy split is a point on a sphere. It **comes back quickly and visibly** when the system has (about) as many hidden conserved quantities as forms: linear springs, or low-energy chains. It **spreads out** when only the total energy is conserved: chaotic, nonlinear chains. π does not decide which.
2. **Linear oscillators return for ever and never settle.** Averaged over time, their split over the oscillators is nearly equal, but not exactly: the start and mirror oscillators keep 1.5× their share for ever, and our meter reads 98–99%, depending on chain length. Measured over their natural waves (modes), nothing moves at all. With strong disorder, about 80% of the energy stays where it started.
3. **The textbook version of the 1955 FPUT chain also comes back.** After 153 swings, 98.1% of the energy is back in its first wave. That 98% depends on the parameters (93–99%) and is unrelated to the 98% of item 2. With more energy, the same kind of chain equalises.
4. **"Equalised" is not "equal at every instant".** A snapshot is a Boltzmann spread, which always scores about 2/3 on our meter. Only the time average reaches 100%, and it does not stop at 98%.
5. **Gravity runs the other way.** A star cluster that loses energy shrinks, heats up and clumps.
6. **Circle or arrow? Both.** Any isolated system confined to a finite region returns arbitrarily close to (almost) any start (Poincaré). But the wait grows exponentially with its size: for 1 m³ of air it is about 10^(10²⁶) years, or seconds, which makes no difference at that size. The arrow is what a circle looks like when it is astronomically large. Whether the expanding universe is such a circle is not known.
7. **Where π lives.** The split repeats every half swing (π) only for mirror-symmetric motion; "energy ∝ amplitude²" is not the reason (refuted). For a pure spring, π sets the time spent at each split (the half circle of the phase). Every form's phase is a circle that keeps turning while time runs on. The shares, the part that can equalise, carry no π.

## Claims ledger

- **Where things are:** scripts in `experiments/k1/`, figures in `figures/k1/`.
- **"Lead check":** re-computed independently by the K1 lead, either in `k1_verify.py` (from-scratch code, 38/38 PASS) or in `k1_check_long.py`.
- **Units:** m = 1 and spring constant = 1 unless stated.

| # | claim | status | evidence (script / number / figure) |
|---|---|---|---|
| 1 | The kinetic/potential split s = K/E repeats every T/2 (π in phase) for mirror-symmetric wells: harmonic, pendulum (θ₀ = 0.1, 2.5, 3.1), quartic. | VERIFIED | `sa1_h1_split.py`: odd-harmonic weight A_odd ≤ 7e-22; lead check 2e-24 / 4e-23. `sa1_h1_split.png` |
| 2 | Asymmetric wells repeat the split only every T. At E = 0.5: Morse A_odd 0.729, Toda 0.194, piecewise-harmonic (k = 1 left, k = 4 right) 0.252. | VERIFIED | `sa1_h1_split.py`; lead check 0.7286 / 0.1944 / 0.252426 |
| 3 | "Energy ∝ amplitude² causes the π rhythm." | **REFUTED** | The piecewise well has E ∝ A² and an amplitude-independent period, yet A_odd = 0.252426 at every E (1e-3 … 1e3). The quartic (E ∝ A⁴) still has period T/2. The cause is mirror symmetry. |
| 4 | Every 1D libration is time-reversal symmetric about its turning points: K(T/2+u) = K(T/2−u). So the kinetic share hits 0 twice per period in *any* well. Mirror symmetry upgrades this to K(t+T/2) = K(t). | ESTABLISHED (elementary consequence of time-reversal invariance; textbook section to verify) + VERIFIED | residual ≤ 4e-11 (`sa1_h1_split.py`) |
| 5 | Wells with *identical* period function T(E) can differ in the split rhythm. Piecewise well vs harmonic with k = 16/9: A_odd 0.252 vs 1e-28. Morse vs tanh²x: 0.36 / 0.84 vs ≤ 1e-27. So the rhythm is a symmetry property, not a period property. | NEW-OBSERVATION (low confidence it is new; likely folklore) | `sa1_h1_split.py` |
| 6 | Small-amplitude law: A_odd ≈ 16α²E/(m³ω₀⁶), where α is the coefficient of the cubic term αx³ of V (energy/length³), so the expression is dimensionless. Morse gives 2E, Toda (4/9)E. | VERIFIED (predicted before the run) | measured/predicted = 1.000000 − 0.50E (Morse), − 0.27E (Toda). `sa1_h1_aodd_scan.png` |
| 7 | A rotating pendulum repeats its split once per revolution (T = revolution period, A_odd = 0.963), although V is symmetric. The mirror maps the orbit onto the counter-rotating one, not onto itself. | VERIFIED | `sa1_h1_split.py` |
| 8 | Virial shares: U ∝ \|x\|ⁿ gives ⟨K⟩/E = n/(n+2) and ⟨U⟩/E = 2/(n+2). Kepler gives ⟨K⟩/E = −1 and ⟨U⟩/E = 2. | ESTABLISHED (virial theorem; Goldstein *Classical Mechanics* ch. 3, Landau–Lifshitz *Mechanics* §10; section numbers to verify) + VERIFIED | n = 1/2/4/6: 0.333929 / 0.500580 / 0.667079 / 0.750310 over 40.3 periods; the deviation equals the finite-window boundary term to 2e-13. Lead quadrature exact to 1e-9. `sa1_h4_shares.png` |
| 9 | No natural share is π-related. Power laws give rationals. Pendulum and Morse give continuous functions of E: [E(k)/K(k) − (1−k²)]/k² and u/(1+u) with u = √(1−E). | VERIFIED (prediction held) | match ≤ 6e-14 (`sa1_h4_virial.py`). `sa1_h4_pendulum_morse.png` |
| 10 | One π-containing share was derived (not searched for): the pendulum at θ₀ = 90° has ⟨K⟩/E = AGM(1,√2)²/π = π/ϖ² = 0.456946581 (Legendre's relation). It is not a "π share" in the user's sense, because the π is balanced by the lemniscate constant ϖ. | VERIFIED | 20 digits (sa1); lead check 1e-11 |
| 11 | π appears in the time spent at each split. For the pure spring (harmonic oscillator), s = K/E is arcsine-distributed with density 1/(π√(s(1−s))): a uniform phase on a half circle. Other wells follow Beta(½, 1/n), with normaliser 2 for \|x\| and 2ϖ = 5.244 for x⁴. | ESTABLISHED (arcsine law) + VERIFIED | KS distance 7.6e-6 against theory, 0.21–0.25 against the arcsine law for the other wells. `sa1_h4_time_at_share.png` |
| 12 | In a linear chain the normal-mode shares never change. | ESTABLISHED (normal modes) + VERIFIED | drift ≤ 1.0e-15·H over t ≤ 1e5, 16 cases (`sa2_h2.py`); lead check ≤ 2e-16 |
| 13 | Time-averaged *site* shares are fixed by the mode content: nearly but not exactly equal. For pinned oscillators (ω₀ = 1) with weak coupling, started at site 1: 1.5/(N+1) at the start and mirror sites, 1/(N+1) elsewhere. ξ = e^S/N of the average = 0.9837 / 0.9828 / 0.9939 (N = 3 / 8 / 32), → 1 as N grows. N = 2 averages exactly 50/50. Strong coupling (ω₀ = 0, κ = 1) is slightly more equal (0.9937 / 0.9876 / 0.9953). | VERIFIED (lead prediction P3, posted first) | `sa2_h2.py`; lead MC time average at κ = 0.1: 0.9859 / 0.9833 / 0.9943 (sa2: 0.9857 / 0.9837 / 0.9942). `sa2_time_average.png`, `sa2_kappa_sweep.png` |
| 14 | A *snapshot* of a linear chain is as spread out as a thermal state: its site-share ξ is within 0.006 of the chain's own Gibbs ensemble. What gives it away is that the mode shares are frozen (ξ_modes = 0.756, constant), not the snapshot. | VERIFIED | `sa2_h2.py`, `sa2_xi_distribution.png` |
| 15 | With strong disorder, a linear chain does not equalise even on average. Set-up: N = 32, on-site frequencies uniform in [0.5, 1.5] (±50%), κ = 0.05, energy started at site 16. The start site keeps 0.83 of the energy for ever (mean of 20 seeds, range 0.35–0.98; showcase seed 0.973). ξ of the time average ≈ 0.05. | ESTABLISHED (Anderson localisation; P. W. Anderson, Phys. Rev. 109, 1492 (1958)) + VERIFIED | `sa2_disorder.py`, `sa2_disorder.png` |
| 16 | The N = 3 share path fills a bounded 2D region of the sphere (55% / 41% of the octant for weak / strong coupling). It is neither a closed curve nor the whole octant. Over one beat it looks like a loop: closest return \|a−a₀\| = 0.09 at t = 100. | VERIFIED | `sa2_sphere.py`, `k1_sphere.py`. `sa2_sphere_N3.png` |
| 17 | Linear recurrence: the time to return within δ scales as δ^−(N−1) for the full state and δ^−(N−2) for the shares (generic start). The Kac-flux prefactor holds to 2%. A site-1 start gives exponent ≈ 3/2 at N = 3. | VERIFIED (exponents, prefactor); the 3/2 is NEW-OBSERVATION (moderate confidence; explained only after the fact) | `sa2_recurrence.py`, `sa2_recurrence.png` |
| 18 | Textbook version of the 1955 FPUT run: α = ¼, N = 32, mode-1 amplitude 1. Parameters come from the Dauxois–Peyrard–Ruffo appendix code; the original report LA-1940 was not read. 98.10% of the energy is back in mode 1 at T_R = 153.4 T₁. Toda's scaling T_R ≈ 0.38·N^{3/2}/√(aα)·T₁ holds over 9 runs, but with prefactor ≈ 0.42–0.47 instead of 0.38. (Here α is the FPUT coefficient per unit length and a the amplitude, so aα is dimensionless.) | VERIFIED; scaling ESTABLISHED (Dauxois, Peyrard, Ruffo, arXiv:nlin/0501053, eq. 5) | `sa3_recurrence.py`; lead check (own leapfrog) 98.09% at 153.38 T₁. `sa3_recurrence.png` |
| 19 | "The FPUT return is ~98%." | **REFUTED as universal** | 92.9–99.0% over N = 16/32/64 and a = 0.5/1/2 (`sa3_recurrence.py`) |
| 20 | Above an energy-density threshold the chain equalises (time-averaged ξ → 1). Larger N equalises at lower ε: for β at ε = 0.01, ξ = 0.07 / 0.08 / 0.99 for N = 16 / 32 / 64. t_eq follows no single power law in this range (local slope −0.2 to −4.5). One trajectory per point, no ensembles. α-map entries with ξ between 0.2 and 0.9 are not dt-converged (see #24). | VERIFIED (within t_max ≤ 1e7; the N trend is safe for β) | `sa3_equip_scan.py alpha\|beta`, `sa3_map_alpha.png`, `sa3_map_beta.png` |
| 21 | In the equalised state the mode shares are uniform on the simplex (Boltzmann/Dirichlet). The snapshot ξ saturates at 0.681 / 0.668 / 0.660 (N = 16 / 32 / 64), tending to e^{γ−1} = 0.655 as N → ∞; PR/N → 0.53 at N = 32. This is neither 100% nor 98%. | ESTABLISHED: η̄ = e^{γ−1} ≃ 0.655, read in Cretegny, Dauxois, Ruffo, Torcini, arXiv:cond-mat/9709204v2, App. B, eq. 32 (there η = (2/N)e^S over N/2 modes). Journal reference as listed on arXiv: Physica D 121 (1998) 106 (page to verify). Also VERIFIED here: lead prediction P4 was posted before the dynamics and derived independently before the paper was found. | `sa3_thermal.py`: 0.6806 / 0.6681 / 0.6600 ± 0.002; lead check 0.6663 ± 0.0011 vs Dirichlet 0.6683. `sa3_dirichlet.png` |
| 22 | At strong nonlinearity the snapshot ξ drops *below* the Boltzmann value (β, ε = 1: 0.6470 ± 0.0008). The cause is that the kinetic and potential halves of each mode energy have unequal means. A "two-gamma" model predicts 0.6481. | NEW-OBSERVATION (sa3; moderate confidence it is not stated in this form) | `sa3_thermal.py` |
| 23 | No plateau below 100%: for averaging windows W longer than the memory time, 1 − ξ(window-averaged shares) ∝ 1/W. "98%" is just one particular window length (W ≈ 1.6e3 at β, ε = 1). | VERIFIED | slope −1.00 (β, ε = 1), −0.84 (β, 0.1), −0.44 (α, 0.01; long memory). `sa3_window.png` |
| 24 | At low ε, finite runs cannot tell "never" from "not yet". β, ε = 0.01: shares frozen from 1e5 to 5e7. α, ε = 1e-3: time-averaged ξ at 1e8 is 0.550 / 0.426 / 0.358 at dt = 0.2 / 0.1 / 0.05, and the rise from 1e7 to 1e8 shrinks with dt (+0.27 / +0.13 / +0.06). sa3's "slowly equalising, not yet" is **downgraded to undecided**: part of the rise is probably an integrator effect. | VERIFIED (undecidable here); lead prediction "dt-converged" FAILED | `sa3_long.py`, `k1_check_long.py` |
| 25 | A self-gravitating cluster virialises after a cold collapse (2K/\|W\| = 1.001 ± 0.043). Its core shrinks (r₁₀ 0.44 → 0.06), its halo expands, and 16% of the mass is ejected. | VERIFIED | `sa4_h5_collapse.py`, \|ΔE/E\| = 3.6e-5. `sa4_collapse.png` |
| 26 | Negative heat capacity: removing energy slowly makes the cluster hotter. dK/dE = −0.92 over the whole run and −0.98 over the first half; the same particles without gravity give +1.000. The shortfall from −1 is consistent with softening (−0.914 expected from the measured U/W, −0.918 measured; seed scatter ≈ 0.03). | ESTABLISHED (Lynden-Bell & Wood, MNRAS 138, 495 (1968); Antonov 1962) + VERIFIED (lead prediction P5) | `sa4_h5_heatcap.py`; lead check (own N-body, other seed): −0.88 / −0.91, 2K/\|W\| = 1.005 ± 0.039. `sa4_heat_capacity.png` |
| 27 | Gravity clumps where a gas spreads out. From the same start, the cell-entropy evenness is 96.7% for the gas and 68.7% with gravity; count variance/mean is 1.02 vs 27.5. | VERIFIED | `sa4_h5_clump.py`, `sa4_clumping.png` |
| 28 | Even a perfectly random gas reads 96.9%, not 100%, on the cell-entropy scale. This is the finite-sample bias 1 − (M−1)/(2N ln M). | VERIFIED; bias formula ESTABLISHED (Miller–Madow; reference to verify) | `sa4_h5_clump.py` |
| 29 | "After evaporation the whole bound remainder heats up." | **REFUTED as stated** | Only the core heats (×1.6–2.0). The remainder's K per unit mass goes 0.22 → 0.21 and 0.25 → 0.17, because the core stalls at the softening scale. `sa4_h5_evaporation.py` |
| 30 | Kac's lemma: mean return time = τ/μ(A), for a measure-preserving map with an invariant probability measure. | ESTABLISHED (M. Kac, Bull. Amer. Math. Soc. 53, 1002 (1947)) + VERIFIED | Ehrenfest urn, R = 20: 1.046e6 vs 2²⁰ = 1.049e6 (`sa4_h6_kacring.py`) |
| 31 | The Kac ring equalises (with a 2.13/√N wobble), yet returns *exactly* after N steps (even marker count) or 2N steps. It is a literal circle that looks like an arrow in between. | ESTABLISHED (Kac 1956; Gottwald & Oliver, SIAM Rev. 51, 613 (2009)) + VERIFIED | `sa4_h6_kacring.py`; lead check 2000 / 4000. `sa4_kac_ring.png` |
| 32 | Return-time estimates. Linear chain within δ = 0.01: ~10¹⁵ time units for N = 8, ~10⁶⁴ for N = 32. Chaotic FPUT, N = 32: ~10⁵² T₁ to get back to ≥ 98% in mode 1, ~10¹⁰⁶ T₁ for the full state. For comparison, the age of the universe is ~10²⁹ T₁ for an atomic chain. | SPECULATIVE (order of magnitude; the formulas are verified only at N ≤ 4 and N = 8) | `sa2_recurrence.py`, `sa3_kac.py` |
| 33 | 1 m³ of air (20 °C, 1 atm): log₁₀ τ_rec ≈ S/(k_B ln 10) = 2.6·10²⁶, or 3.1–3.9·10²⁶ with a classical return tolerance, in any time unit. A cube that exchanges energy with its surroundings has a probability log₁₀ P ≈ −2·10²¹ to −5·10²¹ of a spontaneous 2% energy "un-equalisation". An isolated cube's total energy cannot fluctuate at all. | method ESTABLISHED (Kac) + arithmetic re-checked; SPECULATIVE as physics (assumes ergodicity, perfect isolation and classical counting; Boltzmann's own estimate is unverified) | `sa4_h6_air.py` (S = 8236 J/K from CODATA standard entropies); lead check 8236 J/K, 2.59e26 |
| 34 | For N *harmonic* modes, the energy shell is the share simplex × N phase circles (action–angle variables). The uniform measure on the shell gives shares uniform on the simplex (P(e₁ > ½) = 2^−(N−1)) and uniform phases. One cycle encloses a phase-space area E·T = 2π·(action). For the nonlinear FPUT chain the harmonic mode energies do not sum to H (ΣE_k/H ≈ 0.95 / 0.90 / 0.84 at β, ε = 0.1 / 0.3 / 1), so the picture is only approximate there; #22 is the visible consequence. | ESTABLISHED (action–angle variables; Archimedes-type projection theorem, citation to verify) + VERIFIED (Monte Carlo) | `k1_verify.py` part E; ΣE_k/H by the lead with `fput.py` |
| 35 | A reading for the π idea: the equilibrium measure is flat (Lebesgue) in the shares e_k, with no π in its normalisation. The π's sit in the phase circles, which keep turning in every regime. | NEW-OBSERVATION as a framing (low novelty; a re-reading of #34) | — |
| 36 | "There is a natural equalisation value of 98%." | **REFUTED** | Every 98% found is set by a measure or by parameters: the linear time average 98.3–99.4% (#13), the FPUT return 92.9–99.0% (#19), a window length (#23), a finite-N bias of 96.9% (#28), and E3c's 2% wobble ⇔ 2,500 particles. The only universal sub-100% numbers are the Boltzmann-spread values (#21), and they depend on the yardstick: 0.655 for e^S/N, 0.5 for PR/N. |

## Experiments

### H1 — the π-rhythm of the split (sa1; `sa1_h1_split.py`, `sa1_h1_scan.py`)
- **Question.** For a single oscillator, does the kinetic/potential split repeat every half period (π) or every full period (2π)? And why?
- **Method.**
  - A Yoshida 6th-order symplectic integrator (energy error ≤ 1.6e-12), or exact solutions for the kinked wells.
  - Fourier analysis of s(t) = K/E in harmonics of 2π/T. A_odd is the weight in the odd harmonics; A_odd = 0 ⇔ the split period is T/2.
  - "Shear pairs": two wells with the same period function T(E), one symmetric and one asymmetric.
- **Result.**
  - In mirror-symmetric wells A_odd is at machine zero; in asymmetric wells A_odd = O(1).
  - The isochronous piecewise-harmonic well settles the question. It obeys "energy ∝ amplitude²" exactly and still repeats only every T, so the cause is mirror symmetry (#1–#7).
  - The small-amplitude law (#6) was predicted before the scan and holds to 6 digits.
  - So the π rhythm is approximately right at small amplitude for any smooth well, because every smooth minimum looks harmonic up close.
- **Figures.** `figures/k1/sa1_h1_split.png`, `figures/k1/sa1_h1_aodd_scan.png`.

### H4 — fixed shares from the virial theorem (sa1; `sa1_h4_virial.py`)
- **Question.** Are the long-run shares fixed numbers, and is any of them π?
- **Result.**
  - Power-law wells give the rationals n/(n+2); Kepler gives K = −E and U = 2E.
  - Wells that are not power laws give smooth functions of the energy, which pass through every number in a range. A "π match" at some amplitude would therefore mean nothing.
  - π does appear in *how long* the pure spring spends at each split (the arcsine law). Its π is the half circle of the phase. Other wells have other normalisers.
- **Figures.** `figures/k1/sa1_h4_shares.png`, `figures/k1/sa1_h4_pendulum_morse.png`, `figures/k1/sa1_h4_time_at_share.png`.

### H2 — do linear systems return but never equalise? (sa2; `sa2_h2.py`, `sa2_disorder.py`, `sa2_sphere.py`)
- **Question.** For N = 2, 3, 8 and 32 linearly coupled oscillators, does the share vector equalise?
- **Method.**
  - Exact eigen-solution (no integrator), cross-checked against Verlet (2nd-order convergence, ratio 4.00).
  - Site energy = own kinetic energy + on-site energy + half of each internal spring + all of a wall spring. The site energies then sum exactly to H.
- **Result.** H2 is VERIFIED, with a nuance.
  - Mode shares are frozen (#12). Site shares slosh quasi-periodically and come back (Poincaré, #17).
  - The site time average is fixed by the mode content and is not equal (#13). For a uniform chain it is close to equal, though: 98–99.5%, → 100% for long chains.
  - "Never equalises" is strictly true in the mode basis, and in the oscillator basis for disordered chains (#15).
  - A single snapshot cannot tell a linear chain from a thermal one (#14).
  - Weak-coupling closed form (from a cosine-sum identity): ⟨s_i⟩ = Σ_k φ_k(1)²φ_k(i)².
- **Figures.** `figures/k1/sa2_modes_frozen.png`, `figures/k1/sa2_time_average.png`, `figures/k1/sa2_xi_distribution.png`, `figures/k1/sa2_disorder.png`, `figures/k1/sa2_sphere_N3.png`, `figures/k1/sa2_kappa_sweep.png`, `figures/k1/sa2_xi_running.png`.

### H3 — nonlinearity decides (FPUT) (sa3; `fput.py`, `sa3_*.py`)
- **Question.** Does a nonlinear chain return or equalise? Is there a fixed "98%"?
- **Method.**
  - Fixed-end α- and β-FPUT chains, N = 16–64, Yoshida-4 integrator (energy error ≤ 5.6e-4).
  - dt-halving at four points up to t = 1e7, all passed. The lead's extension to 1e8 failed it at α, ε = 1e-3 (#24).
  - The energy starts in mode 1. The equality meter is ξ = e^S/N of the harmonic mode shares, both instantaneous and time-averaged.
- **Result.**
  - At low energy the chain recurs (#18); the lead reproduced this independently.
  - Above a threshold, which falls with N, it reaches equipartition (#20).
  - The equalised snapshot is a Boltzmann spread with ξ ≈ 2/3 (#21). This is known (Cretegny et al.) and was predicted here before the runs.
  - The time average approaches 100% like 1/W, with no stop at 98% (#23). Strong nonlinearity pushes the snapshot value lower (#22).
  - The low-energy regime cannot be decided with finite runs (#24). The apparent slow equalisation at α, ε = 1e-3 shrinks with dt.
- **Figures.** `figures/k1/sa3_recurrence.png`, `figures/k1/sa3_superrecurrence.png`, `figures/k1/sa3_xi_time_alpha.png`, `figures/k1/sa3_xi_time_beta.png`, `figures/k1/sa3_map_alpha.png`, `figures/k1/sa3_map_beta.png`, `figures/k1/sa3_dirichlet.png`, `figures/k1/sa3_window.png`, `figures/k1/sa3_parity_beta.png`, `figures/k1/sa3_kac.png`.

### H5 — gravity does not equalise (sa4; `sa4_nbody.py`, `sa4_h5_*.py`)
- **Question.** Does a self-gravitating system spread out like a gas?
- **Method.**
  - 3D softened N-body simulation with N = 128–256 and a KDK leapfrog. Energy error ≤ 3.6e-5 for the conservative runs; energy ledgers for the drag runs.
  - Control: the same particles with gravity switched off, in a reflecting box.
- **Result.**
  - The cluster clumps into a hot core and an expanding halo (#25, #27).
  - It heats up while losing energy, with dK/dE ≈ −1 (#26). The lead reproduced this with independent code (−0.88 / −0.91).
  - The plain reason: for gravity the even spread is *not* the state of maximum entropy. Falling inward releases heat, so clumping *increases* entropy.
  - For an unbounded gravitating system no maximum-entropy state exists at all, so the process has no end point (ESTABLISHED: Antonov 1962; Lynden-Bell & Wood 1968).
- **Figures.** `figures/k1/sa4_collapse.png`, `figures/k1/sa4_heat_capacity.png`, `figures/k1/sa4_clumping.png`, `figures/k1/sa4_evaporation.png`.

### H6 — recurrence times (sa2, sa3, sa4; `sa2_recurrence.py`, `sa3_kac.py`, `sa4_h6_*.py`)
- **Method.** Kac's lemma (verified on the Ehrenfest urn), the Kac ring, measured return-time exponents for linear chains, and the Dirichlet measure for chaotic FPUT.
- **Assumption.** All estimates assume a bounded, isolated, ergodic system.

| system | how it returns | return time (δ = 1%) | vs age of universe (13.8 Gyr; Planck 2018, A&A 641, A6) |
|---|---|---|---|
| 3 coupled oscillators | quasi-periodic; τ ∝ δ^−(N−1) (full state) | ~10⁵ time units (1/ω₀), measured; ≈ hours at 1 Hz | far shorter |
| 8 coupled oscillators, ω₀ = 2π·1 Hz | quasi-periodic, as above | ~10¹⁵ time units ≈ 10⁷ yr (extrapolated) | shorter |
| 32 coupled oscillators, ω₀ = 2π·1 Hz | quasi-periodic, as above | ~10⁶⁴ time units (extrapolated) | ~10⁴⁶ ages |
| FPUT N = 32, low energy | near-integrable recurrence (not Poincaré) | 153 T₁ | far shorter |
| FPUT N = 32, chaotic | Kac, with μ = δ^(N−1) on the simplex | ~10⁵² T₁ (shares, 2% tolerance); ~10¹⁰⁶ T₁ (full state) | ~10²³ ages (atomic chain) |
| Kac ring, N = 2000 | exact (integrable) | 2000 or 4000 steps | — |
| 1 m³ of air | Kac, with μ ≈ e^(−S/k) | ~10^(3·10²⁶) in any unit | incomparably longer |

- **Figures.** `figures/k1/sa2_recurrence.png`, `figures/k1/sa4_kac_ring.png`, `figures/k1/sa3_kac.png`.

### The headline figure (lead; `k1_sphere.py`)
![return vs equalise](../../figures/k1/k1_sphere_return_vs_equalise.png)

**Top row.** Each panel shows the share vector a = (√s₁, √s₂, √s₃) on the sphere, seen down its diagonal. A corner means "all energy in one form"; ✕ marks the perfectly equal split.
- **(a) Three linear oscillators**, shares taken over the *oscillators*. The path loops out and back and never settles.
- **(b) Low-energy FPUT chain (N = 32)**, shares taken over its *waves* (modes). The modes are grouped as [1], [2,3] and [4…32], and the true energy fractions are plotted, with no rescaling. The energy swings out, at different times reaching 88% in modes 2–3 and 48% in modes 4–32, and returns: 98.1% after 153 swings.
- **(c) High-energy FPUT chain.** The path wanders to the equal split and jitters around it. The equal split is not the centre here: equal energy in all 32 modes puts 29/32 of it into the big group.

**Bottom row: the equality meter ξ in %.**
- (a) The time average over the oscillators stops at 98.6%. Measured over the chain's own three modes, the split is frozen at 94% from the start.
- (b) The low-energy FPUT chain stays near 15%.
- (c) For the high-energy FPUT chain the time average reaches 99.8% at t = 10⁵, while the snapshot stays at 66% (Boltzmann value 66.8%).
- Panel (a) uses a different basis from (b, c). So the "98.6% vs 15%" contrast is partly a choice of basis, which is the point of #13/#14.

### Lead verification (`k1_verify.py`, `k1_check_long.py`)
- **Re-runs.** All 24 subagent scripts were re-run from the project root: exit code 0, each ≤ 2 min.
- **Independent checks.** `k1_verify.py` re-derives the headline numbers with code written from scratch: 38/38 PASS. It uses scipy quadrature/DOP853, its own eigen-solver, its own FPUT leapfrog, a numba N-body code, the Kac ring, and the air entropy from CODATA entropies.
- **My own first checks that failed** (both my errors):
  - The FPUT sampling window was too short; the low modes need ≥ 10⁶ time units.
  - The N-body softening was too large for its N.
- **The subagent claim that did not survive:** the slow α-FPUT equalisation at ε = 10⁻³ (#24).

## What failed / refuted
- **H1, "energy ∝ amplitude²" as the cause of the π rhythm: refuted.** The isochronous, asymmetric piecewise well is the counter-example. The rhythm comes from mirror symmetry.
- **A universal "98%": refuted** in every form tested:
  - the FPUT return ranges over 92.9–99.0%;
  - time averages have no plateau (the gap shrinks ∝ 1/W);
  - the linear-chain 98.3% depends on N and on the basis;
  - the gas 96.9% is a finite-sample bias.
- **H5 sub-claim refuted.** "The whole bound remainder heats after evaporation" is false: only the core heats, and this is a softening artefact.
- **Not converged, and my prediction failed.** The slow equalisation of α-FPUT at ε = 10⁻³ depends on dt.
  - ξ(10⁸) = 0.550 / 0.426 / 0.358 at dt = 0.2 / 0.1 / 0.05. I had predicted convergence within 0.05 of 0.43.
  - The rise between 10⁷ and 10⁸ shrinks as dt shrinks. Part of it is probably the integrator's modified Hamiltonian competing with a nonlinearity of only ~10⁻³.
  - sa3's "not yet (slowly equalising)" for this case is downgraded to undecided. The kickoff's pitfall, "integrator artefacts can fake equalisation", was real here.
- **Subagent predictions that failed** (posted before the runs and reported honestly):
  - sa2: snapshot ξ "within 0.02 of Dirichlet" fails at N = 64 (0.021). The right reference is the chain's own Gibbs ensemble.
  - sa2: the share-return exponent for a site-1 start (measured ≈ 3/2).
  - sa2: disorder "> 0.9 at the start" holds only for some seeds.
  - sa4: ejected mass predicted at 5–15%, measured at 16–19%.
- **Literature numbers not reproduced exactly:**
  - Zabusky's recurrence prefactor 0.31 (as quoted by DPR) is 29% low for the historic run, and Toda's 0.38 is about 13% low.
  - The super-recurrence here is not "much more accurate" (98.54% vs 98.10%).

### Senior review (Fable model): what changed
A reviewer attacked the draft. These points were accepted and fixed:

- **Mixed bases in the headline figure.** It used oscillators in (a) and modes in (b, c). This is now stated on the figure, and panel (a) carries a mode-basis line (frozen at 94%).
- **Hidden energy flow.** The first version rescaled each mode group by its mode count, which hid a 48% excursion into modes 4–32. The figure now shows the true energy fractions and marks the real equal-split point.
- **Poincaré overstated.** "Every closed system returns" now reads "finite phase-space volume, almost every start". Escaping stars (H5) and an expanding universe are not covered, so "the universe is a circle" is marked as unknown.
- **"Linear systems never equalise."** Now: "nearly but not exactly equal in the oscillator basis; frozen in the mode basis". The pinned, weak-coupling model is stated.
- **"A little disorder."** Now "±50% disorder", with the 20-seed mean (0.83) instead of the best seed.
- **"Every conclusion dt-checked."** Corrected; the α-map entries between 0.2 and 0.9 are flagged.
- **Gravity wording.** "Clumping maximises entropy" is now "increases entropy; there is no maximum". The softening match is now described as "consistent with" softening (a consistency check, not a prediction).
- **Smaller fixes:**
  - #33 relabelled (method established, physics speculative, exponent 2.6–3.9·10²⁶).
  - #34 restricted to harmonic modes, with the measured ΣE_k/H for FPUT.
  - "Seconds" changed to "hours" for three oscillators.
  - "The 1955 chain" changed to "the textbook version"; "the same chain" to "the same kind of chain".
  - An explicit "these two 98s are unrelated" added.
  - The units of α stated for #6 and #18.

One point was not accepted as stated:
- The reviewer suspected the Cretegny et al. reference (#21) had not been verified, and recalled the start page as 109.
- The lead had read the paper's arXiv HTML during this session: App. B, eq. 32 gives η̄ = e^{γ−1} ≃ 0.655, and the arXiv journal-ref says "Physica D, 121 (1998) 106".
- The citation now names the arXiv version that was read and marks the journal page "to verify".

## Connections to other tracks (and to the π idea)
- **K3 (π as a phase).** K3 adopted #1–#5. The E2 half-period π is a *mirror-symmetry* π, distinct from the Maslov π. K3's "double dissociation" shows each can occur without the other:
  - Morse: Maslov ½, but A_odd > 0.
  - Quartic: A_odd = 0, but a Maslov offset ≠ ½.
- **K2 (the cube).** "The cube equalises" holds for gas-like contents, but as a *distribution*, not as equal shares (#21, #27, #28).
  - E3c's 1/√n wobble fits sa4's estimate: a 2% wobble happens about once per age of the universe in a cube of ~3·10⁵ molecules.
  - Gravity is the counter-example: there, clumping raises entropy.
- **K4 (a 100% change).** There are two different clocks:
  - the time for a complete change, set by a quantum speed limit (K4);
  - the time to *come back*, a Kac/Poincaré recurrence (H6), which grows exponentially with the number of parts.
  - So a "100% change" is fast, but a "100% return" is astronomically slow for large systems.
  - K4 notes (scratchpad, K4 finish) that E2's π-period of the energy split equals a Bloch-angle π, i.e. a relative-phase π (Fubini–Study angle π/2).
  - K1's caveat: that identification is exact for the harmonic (mirror-symmetric) case. For an asymmetric classical well, the split needs the full period (#2, #3).
- **The π idea, honestly.**
  - π sets the rhythm of the split only under mirror symmetry (#1–#3).
  - π normalises the time spent at each split for the pure spring (#11).
  - Every energy form carries a phase circle, and one cycle encloses the phase-space area E·T = 2π·(action) (#34; E2/E4).
  - Whether a system returns or equalises is decided by its conserved quantities, not by π. The equilibrium measure on the shares contains no π (#35).
  - The user's picture of "a circle with no start and no end, while time runs on" fits the **phases** exactly: they keep turning in every regime. The "equalising" lives in the shares.

### Circle or arrow, and where does the 98% come from? (the kickoff question)
- **Circle.** The microscopic laws are reversible. Every isolated system confined to a finite region (a finite phase-space volume) returns arbitrarily close to almost any starting state (Poincaré). The Kac ring shows this literally: it returns exactly after 2N steps.
- **Arrow.** The return time grows exponentially with the number of parts. To within 1% it takes hours for three 1 Hz oscillators, and (by extrapolation) far longer than the age of the universe for 32. For 1 m³ of air it is about 10^(10²⁶) in any unit. In between, the system sits in the overwhelmingly large set of "equalised" states.
- **So a closed box of gas is a circle too big to complete,** and we only ever see its arrow.
  - Whether the universe as a whole is such a circle is not known (SPECULATIVE). It expands, and gravitating systems can lose stars for ever (H5), so Poincaré's theorem does not apply as such.
  - Gravity's arrow points toward clumps, not toward an even spread.
- **98%.** It is not a law.
  - A *time-averaged* split heads to 100% if the system is chaotic. Otherwise it stops at a value that depends on the system's memory: 98–99.5% for uniform linear chains, about 5% with strong disorder.
  - A *snapshot* is never equal. It carries a Boltzmann spread (≈ 2/3 on the e^S/N meter), or a 1/√n wobble in a cube's energy.
  - "98%" is either a choice of yardstick, or the 2% wobble of a cube of about 2,500 particles (E3c).

## Open questions & suggested next experiments
1. **Never or not yet?** Settle the low-ε FPUT cases (α, ε = 10⁻³; β, ε = 0.01).
   - Use ensembles of initial phases, dt-converged long runs (dt ≤ 0.025 or a higher-order integrator) and Lyapunov exponents.
   - Current evidence: β stays frozen to 5·10⁷; α's apparent rise shrinks with dt (0.55 → 0.36 at 10⁸).
2. **Quantum version.** In an isolated quantum chain, are the snapshot shares Porter–Thomas distributed (the quantum Boltzmann spread)? How do quantum recurrence times compare with classical ones? This links to K3 and K4.
3. Derive exactly the strong-coupling time-average shares (sa2 found 23/16 and 17/16 in units of 1/(N+1)) and the 3/2 return exponent for a site-1 start.
4. Gravity without softening (with regularised binaries), to see binary heating halt core collapse. An expanding background would connect to K2's dark-energy cube.
5. Is the shear-pair criterion for the π rhythm (#5) stated in the literature? It is likely folklore; to verify.

## Files
- **Lead scripts.** Run from the project root with `OMP_NUM_THREADS=1 .venv/bin/python experiments/k1/<name>`:
  - `k1_sphere.py`: headline figure (~10 s)
  - `k1_verify.py`: independent checks, 38/38 PASS (~35 s)
  - `k1_check_long.py [dt ...]`: dt check (45 s at dt 0.2, 90 s at 0.1, 190 s at 0.05)
- **Subagent scripts:**
  - sa1: `sa1_integrators.py`, `sa1_h1_split.py`, `sa1_h1_scan.py`, `sa1_h4_virial.py`
  - sa2: `sa2_linear.py`, `sa2_h2.py`, `sa2_crosscheck.py`, `sa2_disorder.py`, `sa2_sphere.py`, `sa2_recurrence.py`
  - sa3: `fput.py`, `sa3_recurrence.py`, `sa3_equip_scan.py alpha|beta`, `sa3_thermal.py`, `sa3_dtcheck.py`, `sa3_long.py alpha|beta`, `sa3_kac.py`
  - sa4: `sa4_nbody.py`, `sa4_h5_collapse.py`, `sa4_h5_heatcap.py`, `sa4_h5_clump.py`, `sa4_h5_evaporation.py`, `sa4_h6_kacring.py`, `sa4_h6_air.py`
- **Subagent reports:** `experiments/k1/sa{1,2,3,4}_report.md`, with full detail and references.
- **Figures** (`figures/k1/`): `k1_sphere_return_vs_equalise.png` plus 28 subagent figures (`sa1_*`, `sa2_*`, `sa3_*`, `sa4_*`), all checked by eye.
