# K4 — π as a 100% change (quantum speed limits) — results

Status: done (all six hypotheses addressed; senior review applied, see "Review record" at the end)

## Plain-language summary (≤ 12 lines, for the user)

1. **Yes, in one precise sense.** A proven, measured law says: to make a state *completely* different (100%, "orthogonal"), (energy uncertainty) × (time) must be at least **h/4**, and so must (energy above the lowest level the state contains) × (time). No energy is used up; it is a speed limit. With ħ = h/2π, h/4 = **πħ/2**: that is where π enters.
2. **What the π is.** The *relative* phase of two energy parts must turn half a circle (π); on the qubit sphere the 100%-different state sits exactly opposite (angle π). An x% change has angle θ with x = sin²(θ/2), so the scale is not linear (50% is θ = π/2).
3. **It is a minimum.** Only an exact 50/50 mix of two energy levels runs at the limit. Most states are slower, many only come arbitrarily close to 100%, and in a two-level system any noise removes the 100% point.
4. **Your LC circuit (E2)** draws the same cos² curve: the energy has moved 100% from capacitor to coil when its +50 Hz and −50 Hz parts are half a turn apart, exactly at the limit. There the limit is frequency × time (ħ drops out), so it is a law of waves and circles in general.
5. **Correction: π measures change, not energy.** A system with all its energy in one level changes 0%, forever. What counts is the energy *spread*, or the energy *above the lowest level present*.
6. **The 1 m³ cube.** From its heat, the air could perform at most ~10³⁹ elementary complete changes per second; the famous 10⁵⁰ per kg needs the matter annihilated. Were the whole cube one quantum state with ordinary thermal uncertainty, it would be renewed ~10²⁶ times per second. In equilibrium the molecules keep colliding (~10³⁵/s), but the statistical description does not change at all.
7. **The π ring.** "Half a phase turn per trip" is spin ħ/2. A spin-½ object turned once around, next to an unturned copy, is 100% different after exactly one turn, right at the limit; neutron experiments measured this sign flip in 1975 (they did not test a ring model). A lone ring in one energy state changes nothing.

## Claims ledger

Statuses follow `00_PROGRAM.md` §3. "sa1/sa2/sa3" are this session's subagents; every number below was re-run (all 12 subagent scripts re-ran cleanly from the project root) and the key ones recomputed independently in `experiments/k4/k4_verify.py` ("ALL CHECKS OK").

| # | claim | status | evidence |
|---|---|---|---|
| 1 | Mandelstam–Tamm (MT): t⊥ ≥ πħ/(2ΔE). Margolus–Levitin (ML): t⊥ ≥ πħ/(2⟨E−E₀⟩), with E₀ the lowest energy the state occupies (the sharpest valid choice; any lower reference, e.g. the ground energy of H, gives a valid but looser bound). Both hold for every state tested. Neither "consumes" energy: they are speed limits. | ESTABLISHED (Mandelstam & Tamm, J. Phys. USSR 9, 249 (1945); Margolus & Levitin, Physica D 120, 188 (1998)); VERIFIED | 0 violations in 8,400 random + 1,600 tuned pure states (sa1). Adversarial search min ratio 1 − 3e-13. Independent re-check: 900 GUE states, every time step, min ratios 1.000000 / 1.000002 (`k4_verify.py`) |
| 2 | Generalised MT for any fidelity F: ΔE·t/ħ ≥ arccos√F (the Fubini–Study angle). Generalised ML: ⟨E−E₀⟩·t/ħ ≥ α(F) (tight two-level function). | ESTABLISHED (cos² form already in Mandelstam–Tamm; Fleming 1973 and Bhattacharyya, J. Phys. A (1983), details to verify; geometric form Anandan & Aharonov, PRL 65, 1697 (1990); tight ML version Hörnedal & Sönnerborn, Phys. Rev. Research 5, 043234 (2023)); VERIFIED | sa1, sa2; α(F) recomputed by my own two-level minimisation, agrees to < 1e-4 at 8 points |
| 3 | For orthogonality, only equal-weight (50/50) superpositions of two energy levels saturate MT, and they saturate ML too when E₀ is the lowest *occupied* level. Measuring E₀ from a lower, unoccupied level only loosens ML, by 1 + 2ε/gap. Partial changes saturate ML at other weights p*(F). | ESTABLISHED (ML 1998; Levitin & Toffoli, PRL 103, 160502 (2009)); VERIFIED | sa1 §2.3 proof + ε-table (ratios 1.2, 2, 3, 11 exactly as predicted) |
| 4 | Generic states in d ≥ 3 never become exactly orthogonal; the bounds must be read at a target fidelity. If no weight exceeds ½ they come arbitrarily close given enough time; if one weight p > ½, the fidelity never drops below (2p−1)². | ESTABLISHED (math); VERIFIED | 161/8,400 windows dipped below F = 1e-8, none reached 0 (sa1) |
| 5 | For small changes every state is close to the MT limit (median τ/MT = 1.004 at 10% change); ML is loose there (median 7.5). | VERIFIED | sa1 table §1 |
| 6 | Uniform N-level "clock" states: τ⊥/ML = 2(N−1)/N → 2, but MT binds: τ⊥/MT → 2/√3 = 1.1547. | VERIFIED (analytic + numeric; very likely known) | sa1 §2.1; `k4_verify.py` |
| 7 | Mixed states: Uhlmann (Bures-angle) MT, its quantum-Fisher-information version and an ML version obtained by purification all hold; full-rank states never reach 100% change. | ESTABLISHED (Uhlmann, Phys. Lett. A 161, 329 (1992)); VERIFIED (3,000 samples, min ratios 1.012 / 1.008 / 1.079 at F = 0.1) | sa1 §3, `figures/k4/sa1_mixed.png` |
| 8 | A *mixture* changes 100% at the pure-state price only if every component is itself a 50/50 two-level pair with the same gap. | NEW-OBSERVATION (elementary; high confidence) | sa1 §3.2; also the unpolarised-neutron case in claim 25b |
| 9 | Open two-level system (Rabi drive): any dephasing removes the 100% point. Weak noise leaves a first-dip fidelity ≈ (1 − e^{−πγ_φ/2Ω})/2, with γ_φ the coherence decay rate (Lindblad operator √(γ_φ/2)σ_z); for γ_φ ≥ 2Ω there is no dip at all. (In d ≥ 3 a mixed state *can* be exactly orthogonal, see claim 8.) | VERIFIED (qutip) | sa1 §4, `figures/k4/sa1_open.png` |
| 10 | The Deffner–Lutz operator-norm bound is exactly saturated by amplitude damping. A bath can make a *partial* change faster than the unitary drive alone (F = 0.1 at 0.80/Ω vs 2.50/Ω at γ = 3Ω). This violates nothing: the bath brings its own rate, and the open-system bounds include it. | ESTABLISHED (Deffner & Lutz, PRL 111, 010402 (2013)); VERIFIED | sa1 §4; `k4_verify.py` (ratio 1.00000000) |
| 11 | The tight bounds (MT, ML) carry π. The sin²-type Deffner–Lutz bound has none: for orthogonality it gives ΔE·t ≥ ħ, loose by a factor 2/π. | VERIFIED (elementary) | sa1 §6.3 (DL-op at the unitary π-pulse = 2/π, verified to 5 digits) |
| 12 | E2's LC circuit is mathematically equivalent to a two-level system restricted to one great circle (a real "rebit"): (X, Y)/√E obeys iκ v̇ = Hv with H = −κωσ_y, splitting 2κω, for *any* constant κ (ħ cancels). Full transfer at T/4 = 5 ms saturates MT and ML exactly. The classical limit is therefore (frequency) × (time) ≥ π/2. The circuit's 0.535 J plays no role; joules × seconds ≥ h/4 for the circuit is the coherent-state statement of claim 13. | VERIFIED (a textbook equivalence; no novelty implied) | sa2 H2.1, `figures/k4/sa2_lc_qubit.png` (ratio 1.000000) |
| 13 | The same circuit as a quantum coherent state (n̄ = 1.6×10³¹) is practically orthogonal (F = 1%) after 1.7×10⁻¹⁸ s; MT time 1.24×10⁻¹⁸ s. "100% different" depends on *what* is compared: 10⁻¹⁸ s (quantum state) vs 5 ms (energy split). | VERIFIED | sa2 H2.2; `k4_verify.py` |
| 14 | Classical signals obey the same laws (they are Fourier facts). Real-signal orthogonality R(τ) = 0 obeys τ ≥ π/(2ω_rms) (tight for a sine) and τ ≥ 1.380/⟨ω⟩₊ (tight for DC + one tone). The naive π/(2⟨ω⟩₊) is **not** a theorem (a DC-biased sine breaks it, ratio 0.879). This is expected rather than a failure of ML: R = Re C = 0 is a weaker condition than |C| = 0. All 13 waveforms are synthetic, modelled on real signals; no recorded waveform was used. | VERIFIED (13 waveforms, LP, 127k random spectra) | sa2 H2.3, `figures/k4/sa2_signals_bounds.png`, `figures/k4/sa2_real_ml_constant.png` |
| 15 | c_R = 1/sin x* = 1.380050 with tan(x*/2) = x*. The same constant appears three times: real-signal orthogonality, twice the small-change slope of the tight ML bound (α ≈ 0.690·x), and as 1/0.7246, the best tightness of the Deffner–Lutz bound on a unitary qubit. All three are one optimisation: the maximum of sin²u/u (0.7246, at tan u = 2u). The real-signal bound follows in one line from cos x ≥ 1 − x/c_R. | VERIFIED; elementary calculus, very likely known (not found named in the literature). No headline weight. | sa2; sa1 §4 table (0.7246); `k4_verify.py` (LP 1.380050) |
| 16 | Percent ↔ angle ↔ energy × time dictionary: x = sin²(θ/2); ΔE·t ≥ ħθ/2; ⟨E−E₀⟩·t ≥ ħα(1−x). Table below. | ESTABLISHED (bounds) + VERIFIED (every row hit at the predicted time to 1e-14 with qutip) | sa2 H3, `experiments/k4/sa2_dictionary.csv`, `figures/k4/sa2_dictionary.png` |
| 17 | "π = 100%" holds precisely as: **a 100% change is a half-turn (π) of a relative phase, and requires (energy spread, or mean energy above the lowest occupied level) × time ≥ h/4 = πħ/2.** No energy is consumed. | NEW-OBSERVATION as a formulation of the user's idea; the physics is ESTABLISHED | this file |
| 18 | "π = 100% *of the energy*" | REFUTED | an energy eigenstate holds 100% of the energy and changes 0% (sa2; H6 case a) |
| 19 | "x% of π = x% change" (a linear scale) | REFUTED | x = sin²(θ/2); 25% is θ = π/3, 75% is 2π/3 |
| 20 | Lloyd's ultimate laptop: 2mc²/(πħ) = 5.43×10⁵⁰ operations/s for 1 kg. Bremermann's mc²/h is exactly ¼ of it. | ESTABLISHED (Lloyd, Nature 406, 1047 (2000); Bremermann 1962); VERIFIED | sa3; `k4_verify.py` |
| 21 | Which E counts. E₀ is the lowest energy with non-negligible weight in the state, within its conserved-charge sector; any lower reference gives a valid but looser bound, and Lloyd's mc² figure is such a bound. Rest energy of conserved matter is then a global phase, so the realistic ceiling for 1 m³ of air comes from its heat: 252 kJ → 1.5×10³⁹ /s. Against frozen air the energy is ≈ 0.53 MJ → 3×10³⁹ /s, using latent heats to verify. Compare 6.5×10⁵⁰ /s from mc². | ESTABLISHED for the zero of energy at the lowest allowed level (ML 1998 §2, as quoted by sa3); the 11–12-decade bookkeeping is this session's (NEW-OBSERVATION, bookkeeping only, high confidence); numbers VERIFIED | sa3 §2; `figures/k4/sa3_cube_rates.png` |
| 22 | The *statistical description* of a cube in thermal equilibrium (ρ ∝ e^{−βH}) never changes: rate 0. The molecules themselves keep colliding (8.8×10³⁴ /s in 1 m³ of air). | ESTABLISHED; VERIFIED (‖ρ(t) − ρ‖ = 1e-15) | sa3 |
| 23 | A warm *pure* state is limited by its energy spread, not its energy. In an N-oscillator model the time to 1% overlap is √(ln 100)·ħ/ΔE, and the gap to the ML time grows as √N. Extrapolated: *if* 1 m³ of air were one pure state with canonical spread ΔE = 3.2×10⁻⁸ J, it would reach 1% overlap with its earlier self ~1.4×10²⁶ times per second, 10¹³ below the thermal ML ceiling. It is never exactly orthogonal, and a sharper-energy cube is slower. | VERIFIED (toy model up to N = 10⁵); SPECULATIVE (extrapolation to a real cube of air) | sa3, `figures/k4/sa3_thermal_pure_state.png` |
| 24 | Bekenstein bound for the cube (R = √3/2 m): 2.7×10⁴³ bits (air), 2.2×10⁴⁶ (water); the holographic bound 1.3×10⁷⁰; the real entropy of the air 8.6×10²⁶ bits. | ESTABLISHED formulas (Bekenstein, PRD 23, 287 (1981)); VERIFIED numbers | sa3 §3; `k4_verify.py` |
| 25 | **π ring (H6).** T_trip = πħ/E is 2× the ML single step only if the full level E is counted.<br>• (a) The ring as one energy eigenstate never changes.<br>• (b) As 50/50 with the vacuum, it is orthogonal after exactly one trip. This is a *formal reading only*: a spin-½ ring is a fermion, and superposing "one fermion" with "none" is forbidden by fermion-parity (univalence) superselection.<br>• (c) As a Zitterbewegung ±mc² pair, it is orthogonal after half a trip. This is single-particle Dirac theory; a free electron in QFT has no ±mc² superposition, and Zitterbewegung interference has been realised only in simulators.<br>Both (b) and (c) saturate MT and ML. | VERIFIED (all readings, numerically) | `experiments/k4/h6_ring.py`, `figures/k4/h6_ring.png` |
| 25b | In rotation-angle language, a spin-½ object turned once around against an unturned reference is 100% changed after exactly 2π. This saturates ΔJ·φ ≥ πħ/2, which is plain MT with generator P_arm ⊗ J_z on a 50/50 two-eigenvalue state. It also holds for unpolarised neutrons, via the Bures/QFI version. In the real experiments the turn is Larmor precession, so it is literally ordinary energy–time MT with the Zeeman energy in one arm. "π per trip ⇔ spin ħ/2" is an identity inside K5's ring model, not a test of it. | ESTABLISHED physics, restated (an elementary corollary); numbers VERIFIED. The experiments measured the sign flip, not a ring or a speed limit | `h6_ring.py` (d); Rauch et al., Phys. Lett. A 54, 425 (1975); Werner, Colella, Overhauser, Eagen, PRL 35, 1053 (1975) (volume/page to verify) |
| 26 | The π-ring trip time h/(2E) has the same form as ML's minimum step in a *long* sequence of orthogonal states. This holds by definition of the ring (E·T = πħ). The lone ring passes through no sequence of orthogonal states, and a clock that runs at that rate needs levels up to 2E. | Identity of form, no mechanism: SPECULATIVE as physics. The long-sequence bound itself is ESTABLISHED (ML 1998) and VERIFIED here (uniform clock tick·E/πħ = (N−1)/N → 1) | `h6_ring.py` (e) |
| 27 | A 1D Dirac Gaussian packet *at rest* with equal ± energy weight, spinor (1,1)/√2, becomes **exactly** orthogonal slightly *before* half the Zitterbewegung period: t⊥/T_trip = 0.376, 0.452, 0.486, 0.498 for σ = 0.5, 1, 2, 5 ħ/mc, with t⊥/t_MT → 1. This is symmetry-protected (|g(p)|² even plus this spinor give a real overlap), single-particle and 1D; it is not generic. With spinor (1,0) at σ = 2, F stays ≥ 0.942 during the first trip. It then drifts down slowly as the momentum components dephase: 0.916 within 2 trips, 0.79 within 4. The reviewer's 0.92 is the 2-trip window; I re-checked this. | VERIFIED; refutes my prediction (and K5.sa1 PRED 8) that its overlap only dips to ≈ π/(16σ²). K5.sa1 confirmed this independently: t*/(T_trip/2) = 0.99875 at σ = 10 and 0.903 at σ = 1, equal to mine (0.49938, 0.4515 of T_trip) | `h6_ring.py` (c'); `experiments/k5/zb/crosslink.py` |
| 28 | The speed limits have been measured directly, including the crossover between MT and ML in a multilevel atom system. | ESTABLISHED (Ness, Lam, Alt, Meschede, Sagi, Alberti, Sci. Adv. 7, eabj9119 (2021)) | web search (abstract) |

## Experiments

### K4.1 Speed limits on pure states: the "π line" (H1)
- **Question.** Do MT and ML hold for random states and Hamiltonians, and which states saturate them?
- **Method.**
  - Haar-random states with GUE, Poisson and equally spaced spectra, d = 2…64: 8,400 states in total.
  - Exact evolution in the eigenbasis; first time τ to reach a target fidelity F* (0.9 … 0.001), compared with the generalised bounds at that F*.
  - 1,600 states tuned to hit exact orthogonality: clocks, and tuned 3–8-level states.
  - An adversarial Nelder–Mead search over weights and levels.
  - An independent re-check by the session lead (`k4_verify.py`), testing both bounds at every time step.
  - (`sa1_pure_random.py`, `sa1_orthogonal.py`, `sa1_adversarial.py`, `sa1_qsl.py`)
- **Result.**
  - No violation anywhere.
  - Ratio 1 (saturation) occurs only for d = 2 states with the predicted weights: ½ for MT; for ML, p*(F) = 0.165 / 0.360 / 0.457 / 0.5 at F = 0.5 / 0.1 / 0.01 / 0. Every adversarial run collapses onto such a state.
  - Median τ/MT = 1.004 / 1.029 / 1.096 / 1.84 at F* = 0.9 / 0.5 / 0.1 / 0.01. Median τ/ML = 7.5 / 3.2 / 2.3 / 3.1.
  - For large d, GUE matches the semicircle prediction (τ/ML 2.45 vs 2.46 at F* = 0.01).
- **Figures.**
  - `figures/k4/sa1_pi_line.png` (the headline). Left: the "π line". x = accumulated ΔE·t/ħ, y = Fubini–Study angle L = arccos√F. No trajectory crosses y = x. The 50/50 two-level state runs *on* the line up to L = π/2 (orthogonal = Bloch angle π), then reflects. Right: the same in the ML plane, where the boundary is a curve.
  - `figures/k4/sa1_tau_vs_bound.png`: measured τ vs bound, log–log. All 8,400 points lie on or above y = x.

### K4.2 Mixed and open systems (H5)
- **Question.** Does a 100% change still have a π limit (a minimum energy × time) for mixed and damped systems?
- **Method.** (`sa1_mixed.py`, `sa1_open.py`, qutip 5.3.1)
  - 3,000 random mixed states, using the Uhlmann fidelity.
  - A qubit with amplitude damping, and a Rabi-driven qubit with dephasing and/or decay.
  - Bounds tested: Uhlmann 1992 (Bures angle ≤ ∫ΔH dt/ħ), its quantum-Fisher-information version (Braunstein & Caves, PRL 72, 3439 (1994)), an ML version obtained by purification (derived by sa1), Deffner–Lutz 2013 (Eq. 16, operator and trace norm), and del Campo et al., PRL 110, 050403 (2013) (Eq. 8). Taddei et al. 2013 was *not* tested, because it needs an environment model.
- **Result.**
  - Every bound held.
  - Mixedness puts a ceiling on the change: a unitary cannot push F below (Σ√(λ↓λ↑))². A noisy qubit (1−q)|+⟩⟨+| + q·𝟙/2 reaches at most the Bures angle arcsin(1−q).
  - With dephasing γ_φ, the 100% point disappears. The flip still happens on time (Ωt_dip = 3.1455 at γ_φ = 0.1Ω), but it stops short. Reaching F = 0.1 takes 1.116× the unitary time at γ_φ = 0.1Ω, and is impossible at γ_φ ≥ 0.2Ω.
  - Amplitude damping reaches 100% only as t → ∞, and saturates Deffner–Lutz exactly.
  - **So the π limit survives as a lower bound, but for a qubit any noise turns "100%" into "never".**
- **Figures.** `figures/k4/sa1_mixed.png`, `figures/k4/sa1_open.png`.

### K4.3 The LC circuit as a qubit, and as a quantum state (H2)
- **Method.** (`sa2_lc_qubit.py`)
  - Rescale E2's circuit (L = 1 H, C = 10.13 µF, 50 Hz, E = 0.535 J) to v = (X, Y)/√E.
  - Write its equations of motion as iκ·dv/dt = Hv.
  - Then treat the same circuit as a quantum coherent state.
- **Result.**
  - **The map.** H = −κωσ_y for any constant κ (units J·s), with levels ∓κω. The two "levels" are simply the +ω and −ω parts of a real oscillation, each with weight ½.
    - ΔE plays the role of κω, and ħ plays κ. Only their ratio 2ω is physical: the 100 Hz flicker of E2.
    - E_C/E matches the qubit's survival probability cos²(ωt) to 3e-8.
    - Full transfer at T/4 saturates MT and ML (ratio 1.000000).
  - **Which π.**
    - The phase-space angle at full transfer is π/2, and so is the Fubini–Study angle.
    - The Bloch angle, the relative phase of the ±ω parts and E2's split angle 2ωt are all π.
  - **As a coherent state** (n̄ = 1.615×10³¹): F = 1% after 1.70×10⁻¹⁸ s and F = 10⁻⁶ after 2.94×10⁻¹⁸ s, against an MT time of 1.24×10⁻¹⁸ s. At T/4, F = 10^(−1.4×10³¹).
- **Figure.** `figures/k4/sa2_lc_qubit.png`. Left: the circuit and the qubit draw the same cos² curve. Middle: which angle is π/2 and which is π. Right: "100% different" happens at 10⁻¹⁸ s for the quantum state but at 5 ms for the energy split.

### K4.4 A classical speed limit for signals (H2)
- **Question.** How long until a waveform is orthogonal to its time-shifted self, given its spectrum?
- **Method.** (`sa2_signals.py`, `sa2_real_ml_constant.py`)
  - 13 synthetic waveforms: mains with harmonics, a plucked string, Gaussian pulses, a chirp, noise, a square wave, AM, a two-tone DSB-SC signal, and others.
  - The autocorrelation C(τ) is the characteristic function of the power spectrum, exactly as the quantum survival amplitude is the characteristic function of the energy distribution.
  - The constant for real orthogonality was obtained analytically and checked by a linear program, 127k random spectra and Nelder–Mead.
- **Result.**
  - All proven bounds held for all 13 signals.
  - MT with ω_rms is tight for a sine (whose ±50 Hz parts *are* the 50/50 pair).
  - |C| = 0 (complex orthogonality) is reached only by the DSB-SC signal, the classical copy of the 50/50 qubit.
  - For real orthogonality with the mean frequency, the constant is 1.380, not π/2. The optimum is 40.8% DC plus 59.2% at one line, x* = 2.3311 rad.
- **Figures.** `figures/k4/sa2_signals_bounds.png`, `figures/k4/sa2_signals_examples.png`, `figures/k4/sa2_real_ml_constant.png`.

### K4.5 The percent ↔ angle ↔ energy × time dictionary (H3)
- **Method.** (`sa2_dictionary.py`)
  - The minimum ΔE·t comes from generalised MT, ħ·arccos√(1−x).
  - The minimum ⟨E−E₀⟩·t comes from the tight two-level ML function. It agrees with Hörnedal & Sönnerborn 2023, Eq. 5, to 6e-15.
  - 20k random states and optimised states up to d = 8 never beat either bound.
  - Each row was checked by evolving the optimal state in qutip; it hits x at the predicted time to 1e-14.
  - Independently re-derived in `k4_verify.py`.
- **Result.** The table below (full version in `experiments/k4/sa2_dictionary.csv`). Times are for 1 eV of energy spread (MT) or 1 eV of mean energy above ground (ML).

| change x | Bloch angle θ | min ΔE·t | min ⟨E−E₀⟩·t | MT time at 1 eV | ML time at 1 eV |
|---|---|---|---|---|---|
| 1% | 0.064π (11.5°) | 0.100 ħ | 0.0069 ħ | 6.6×10⁻¹⁷ s | 4.6×10⁻¹⁸ s |
| 10% | 0.205π (36.9°) | 0.322 ħ | 0.071 ħ | 2.1×10⁻¹⁶ s | 4.7×10⁻¹⁷ s |
| 25% | π/3 (60°) | 0.524 ħ | 0.187 ħ | 3.4×10⁻¹⁶ s | 1.2×10⁻¹⁶ s |
| 50% | π/2 (90°) | 0.785 ħ = h/8 | 0.416 ħ | 5.2×10⁻¹⁶ s | 2.7×10⁻¹⁶ s |
| 75% | 2π/3 (120°) | 1.047 ħ | 0.728 ħ | 6.9×10⁻¹⁶ s | 4.8×10⁻¹⁶ s |
| 90% | 0.795π (143°) | 1.249 ħ | 1.020 ħ | 8.2×10⁻¹⁶ s | 6.7×10⁻¹⁶ s |
| 99% | 0.936π (168°) | 1.471 ħ | 1.389 ħ | 9.7×10⁻¹⁶ s | 9.1×10⁻¹⁶ s |
| **100%** | **π (180°)** | **πħ/2 = h/4** | **πħ/2 = h/4** | **1.03×10⁻¹⁵ s** | **1.03×10⁻¹⁵ s** |

- **Is this the honest version of "π = 100%"?** Yes, with three qualifications.
  1. π is an *angle* here, the half-turn of a relative phase. Written with h instead of ħ, the law reads ΔE·t ≥ h/4 and no π is visible.
  2. The energy is the spread, or the mean above the lowest occupied level, never the total; and it is not used up, since the law is a speed limit.
  3. Which π you see depends on the picture. It is π on the Bloch sphere and for the relative phase. It is π/2 in Hilbert space and in E2's own phase-space circle.
- **Figure.** `figures/k4/sa2_dictionary.png`. Left: the price of an x% change. Right: percent against angle, showing that the scale is not linear.

### K4.6 The cube's ultimate limits (H4)
- **Method.** (`sa3_cube_limits.py`, `sa3_thermal_pure_state.py`)
  - Rates 2E/(πħ) = 4E/h for 1 m³ of air, 1 m³ of water and 1 kg, each for every candidate E: rest, nuclear, chemical, thermal, and the thermal spread.
  - Bekenstein, holographic and actual-entropy information bounds.
  - An N-oscillator thermal-like pure state to find out which bound binds.
- **Result.**
  - **Rates** (1/s):

    | energy choice | 1 m³ air | 1 m³ water | 1 kg |
    |---|---|---|---|
    | rest mc² (Lloyd) | 6.5×10⁵⁰ | 5.4×10⁵³ | 5.43×10⁵⁰ |
    | thermal ⟨E−E₀⟩ | 1.5×10³⁹ | 4.2×10⁴² | 4.3×10³⁹ |
    | thermal spread ΔE (MT) | 1.9×10²⁶ | 1.3×10²⁸ | 4.2×10²⁶ |
    | equilibrium state | 0 | 0 | 0 |

  - **Which E is right.**
    - For conserved matter, mc² only turns a global phase.
    - So 10⁵⁰ is a true but unreachable ceiling, unless the matter is annihilated. Lloyd says this explicitly.
    - The realistic ceiling for air is set by its heat.
  - **The whole cube vs its parts.**
    - *If* the cube were one pure state with canonical spread ΔE ~ E/√N, it would reach 1% overlap with its earlier self ~10²⁶ times per second. This is an extrapolation from the N-oscillator model (SPECULATIVE for real air). A sharper-energy cube would be slower.
    - The equilibrium ρ itself does not change at all. That is a statement about our statistical description; the molecules keep colliding.
    - Local events are more frequent: 8.8×10³⁴ collisions per second.
    - The per-molecule wave-packet heuristic gives N·k_BT/ħ ≈ 10³⁹. This depends on how one splits the stationary ρ into packets, so it is SPECULATIVE.
- **Figures.** `figures/k4/sa3_cube_rates.png`, `figures/k4/sa3_thermal_pure_state.png`.

### K4.7 The π ring against the speed limits (H6)
- **Method.** (`h6_ring.py`, by the session lead)
  - SI numbers for E = m_e c².
  - Five readings of "100% change" for the ring, each with exact first-zero finding:
    - (a) the ring as one energy eigenstate;
    - (b) a 50/50 superposition with the vacuum;
    - (c) the Zitterbewegung ±mc² pair, and (c′) the same as a 1D Dirac Gaussian packet;
    - (d) the rotation angle as the clock: an interferometer arm turned by φ, generator J_z;
    - (e) a uniform N-level ring clock.
- **Result.**
  - T_trip = 4.04665×10⁻²¹ s = πħ/(m_e c²). This is exactly 2.000000 × πħ/(2E), and exactly ML's long-sequence step h/(2E).

    | reading | t⊥ / T_trip | t⊥ / MT | t⊥ / ML |
    |---|---|---|---|
    | (a) energy eigenstate | never (F ≡ 1) | — | — |
    | (b) 50/50 {vacuum, ring} | 1.000000000 | 1.000000000 | 1.000000000 |
    | (c) 50/50 {−mc², +mc²} | 0.500000000 | 1.000000000 | 1.000000000 |
    | (c′) Dirac packet, σ = 2 ħ/mc | 0.485483 | 1.00085 | undefined (spectrum unbounded below) |
    | (e) clock, N → ∞ | tick·E/πħ = (N−1)/N → 1 | 2/√3 | → 2 |

  - **Rotation angle (d).** The rotational speed limit is ΔJ·φ⊥ ≥ πħ/2.
    - Spin ½ along the axis, in one arm: ΔJ = ħ/4. It is orthogonal at exactly φ = 2.000000π, and both bounds are saturated.
    - Unpolarised spin ½ (the 1975 setup): the Uhlmann fidelity at 2π is 4×10⁻³³. The QFI/Bures version is saturated at every angle (ratio 1.000000).
    - Integer spin 1: orthogonal at half a turn, and back to the start after a full turn.
  - **Interpretation.**
    - The "factor 2" between the trip and the ML time is bookkeeping: it depends on whether E is the full level or the mean of a 50/50 pair.
    - The content that survives: "π per trip" ⇔ angular momentum ħ/2 for a light-speed ring (K5.sa2's identity E·T = 2πL). This is an identity inside the ring model.
    - Spin ½ turned once around next to an unturned copy is a complete change at the rotational speed limit. That is ordinary MT applied to the generator P_arm ⊗ J_z, and in the experiments to the Zeeman energy in one arm. It is a restatement, not a new law.
  - **Caveats.**
    - (b) is a formal reading only: a spin-½ ring is a fermion, and fermion-parity (univalence) superselection forbids superposing "one ring" with "none". A photon ring could do it, but it is not spin ½.
    - (c) and (c′) are single-particle Dirac theory; in QFT a free electron has no ±mc² superposition.
    - The overlap in (c′) is real only by symmetry (packet at rest, spinor (1,1)/√2). Other spinors do not reach 0.
    - (e) shares only the *form* h/(2E) with the ring. The lone ring passes through no sequence of orthogonal states.
- **Figure.** `figures/k4/h6_ring.png`. Left: fidelity vs t/T_trip for readings (a), (b), (c) and (c′). Right: fidelity vs rotation for spin ½ (along the axis and perpendicular) and spin 1.

### K4.8 Independent re-verification
- `k4_verify.py`, written by the session lead without the subagents' code, recomputes:
  - the dictionary;
  - the clock ratios;
  - the 1.380 constant (analytic and LP);
  - the coherent-state times;
  - Lloyd, Bremermann, Bekenstein, holographic and air-entropy numbers;
  - the Deffner–Lutz saturation;
  - a fresh random-state test of both generalised bounds at every time step.
- All checks agree, within 2e-3 relative unless stated.
- Two bugs in my own first version were rounding artefacts, both fixed and documented in the script:
  - 1 − cos with n̄ = 10³¹;
  - F at t = 10⁻⁶ with an unnormalised p.

## What failed / refuted
- **"A 100% change takes exactly πħ/2 of energy × time"**: REFUTED as a universal statement. It is a lower bound, reached only by 50/50 two-level states. Generic states in d ≥ 3, full-rank mixed states and noisy qubits never reach 100% at all.
- **"π = 100% of the energy"**: REFUTED. An energy eigenstate has 100% of the energy and 0% change.
- **Linear percent ↔ angle**: REFUTED, x = sin²(θ/2).
- **"π/2 is universal"**: REFUTED.
  - Real-signal orthogonality with the mean frequency has the constant 1.380. This is expected, because R = 0 is a weaker condition than |C| = 0; it is not a failure of ML.
  - The naive π/(2⟨ω⟩₊) is violated (DC-biased sine, ratio 0.879; 59% of random spectra).
  - Deffner–Lutz-type bounds carry no π.
- **The π ring "changes as fast as physics allows" on its own**: REFUTED. A lone eigenstate never changes. The factor 2 vs ML is a matter of which E is counted.
- **Predictions that missed:**
  - Mine and K5.sa1's: the Dirac packet's overlap is exactly real and crosses zero, so it *does* become orthogonal. It is not stuck at ≈ π/(16σ²).
  - sa1's: the pooled median τ/MT at F* = 0.01 is 1.84, not 1.1–1.2.
- **Bugs caught on the way:**
  - My H6 first draft found zeros with a too-narrow refinement window, giving 0.4998 instead of 0.5 for the clock. Fixed.
  - `k4_verify.py` had the two rounding issues above.
  - sa2 notes one scratchpad entry with a wrong timestamp (13:35 written ≈ 13:22); it is corrected in a later entry.
- **Senior review:** see "Review record" below.

## Connections to other tracks (and to the π idea)
- **K1 (return or equalise).**
  - E2's "energy split repeats every π" is the same π as the Bloch angle and the relative phase here.
  - A two-component system returns 100% → 0% → 100%. Many-component and noisy systems never come back to exactly 100% change, which matches K1's "return vs spread" question.
- **K2 (cube and vacuum).**
  - Zero-point energy and dark energy sit in E₀. They are the same in every state of the cube, so they give **no** capacity for change. Plugging the 5.3×10⁻¹⁰ J of dark energy per m³ into 2E/(πħ) would give a meaningless 3×10²⁴ /s.
  - The 2π in the Bekenstein bound is the 2π of the Unruh/Hawking temperature, a full turn in imaginary time, not the π of a complete change (sa3; literature derivation via the modular Hamiltonian, Casini 2008, to verify).
- **K3 (π as a phase).**
  - Which π is which: the Fubini–Study angle is π/2, the Bloch angle is π, and E2's phase-space angle at full transfer is π/2.
  - Spin ½'s "2π turn gives −1" is, in speed-limit language, a saturated rotational quantum speed limit (claim 25b). This is a restatement of known physics, not a new law.
- **K5 (π ring).**
  - H6 result posted to K5 in the scratchpad.
  - The π-ring trip is one Zitterbewegung period. The ± pair is orthogonal at half a trip, at the speed limit.
  - "π per trip" ⇔ L = ħ/2.
  - A 1D Dirac packet becomes exactly orthogonal slightly *before* half a trip.
- **To the π idea.** The user's three meanings of π (energy, 100% and endless time) separate cleanly:
  - **100%** is the half-turn π of a relative phase. This one is real and exact.
  - **Energy** is the *rate* at which that phase turns: E/ħ, or rather ΔE/ħ.
  - **Endless time** is the phase winding on forever. "100% different" is a point it passes, not a place it stays.

## Open questions & suggested next experiments
1. Does the real-signal constant 1.380 (tan(x/2) = x) appear under a name in the signal-processing or characteristic-function literature? Not found; to verify.
2. **A bench demonstration for the user.** A function generator with a DC offset of 0.587 plus a 50 Hz sine should reach zero autocorrelation at 1.380/⟨ω⟩₊. That is *earlier* than the naive π/(2⟨ω⟩₊), and exactly at the real-signal limit. An oscilloscope and a laptop are enough.
3. Construct Levitin–Toffoli's own family that approaches max(MT, ML) when ⟨E−E₀⟩ ≠ ΔE (sa1 used its own families).
4. Non-Markovian baths and time-dependent driving: can the 100% point be restored, or reached faster than the unitary price? Untested here.
5. ML for the Dirac case needs a QFT vacuum (the one-particle spectrum is unbounded below). How should the ML bound read for Zitterbewegung in QFT? Coordinate with K5.
6. The rotational speed limit for spin: check the literature for an explicit statement of "the 4π experiment saturates ΔJ·φ ≥ πħ/2" (to verify), and extend it to spin-j and to Berry-phase (geometric) versions with K3.

## Files
**Session lead:**
- `experiments/k4/h6_ring.py`: H6, the π ring vs MT/ML in time and in rotation angle, about 45 s.
- `figures/k4/h6_ring.png`.
- `experiments/k4/k4_verify.py`: independent re-check of all key subagent numbers, about 2 s.

**sa1 (H1, H5):**
- `experiments/k4/sa1_qsl.py` (library)
- `experiments/k4/sa1_pure_random.py` (27 s)
- `experiments/k4/sa1_orthogonal.py` (2 s)
- `experiments/k4/sa1_adversarial.py` (61 s)
- `experiments/k4/sa1_mixed.py` (30 s)
- `experiments/k4/sa1_open.py` (13 s)
- `experiments/k4/sa1_notes.md`, with the two-level proof in §2.3
- Figures: `figures/k4/sa1_pi_line.png` (headline), `figures/k4/sa1_tau_vs_bound.png`, `figures/k4/sa1_mixed.png`, `figures/k4/sa1_open.png`

**sa2 (H2, H3):**
- `experiments/k4/sa2_lc_qubit.py` (1 s)
- `experiments/k4/sa2_real_ml_constant.py` (178 s)
- `experiments/k4/sa2_signals.py` (5 s)
- `experiments/k4/sa2_dictionary.py` (48 s)
- `experiments/k4/sa2_dictionary.csv`
- `experiments/k4/sa2_notes.md`
- Figures: `figures/k4/sa2_lc_qubit.png`, `figures/k4/sa2_real_ml_constant.png`, `figures/k4/sa2_signals_bounds.png`, `figures/k4/sa2_signals_examples.png`, `figures/k4/sa2_dictionary.png`

**sa3 (H4):**
- `experiments/k4/sa3_cube_limits.py` (1 s)
- `experiments/k4/sa3_thermal_pure_state.py` (6 s)
- `experiments/k4/sa3_notes.md`
- Figures: `figures/k4/sa3_cube_rates.png`, `figures/k4/sa3_thermal_pure_state.png`

All scripts run from the project root with `OMP_NUM_THREADS=1 .venv/bin/python experiments/k4/<name>.py`.

## Review record
**Reviewer.** A senior reviewer (Agent, model "fable") read the draft, the notes and the scripts, and recomputed about 20 load-bearing numbers independently: the α(F) values, p*(F), c_R and its LP optimum, the DC-biased-sine ratio, max sin²u/u, the Dirac-packet times, the air thermal, spread and rest rates, Lloyd, Bremermann, Bekenstein, holographic, T_trip, the dephasing dip and the coherent-state times. **All agreed with the draft.** No critical errors were found.

**What changed after the review:**
1. **ML's E₀.** The draft said ML saturation "needs the ground state". It now says E₀ is the lowest *occupied* level; a lower reference only loosens the bound. This is consistent with the cube logic (claims 1, 3, 21; summary 1, 5).
2. **"Costs" became "requires".** The summary and claim 17 now say that no energy is used up.
3. **Cube.** The 10²⁶ is now marked as a hypothetical pure state, with the extrapolation SPECULATIVE. "Rate 0" now refers to the statistical description; the molecules collide ~10³⁵/s (claims 22, 23; summary 6).
4. **LC circuit.** It is now "equivalent to a two-level system on one great circle", a textbook equivalence. The classical limit is frequency × time, not the circuit's joules (claim 12; summary 4).
5. **Superselection caveat for H6(b) corrected.** The relevant rule is fermion-parity superselection, not charge, so the reading is formal only. Added that (c) is single-particle Dirac theory.
6. **Rotational speed limit.** Downgraded from NEW-OBSERVATION to "ESTABLISHED physics, restated" (it is MT with P_arm ⊗ J_z, and Larmor precession in the experiment). Summary 7 now says the 1975 experiments measured the sign flip, not a ring or a speed limit.
7. **Claim 26** (π-ring trip = ML long-sequence step): now "identity of form, no mechanism", per the numerology rule.
8. **Claim 15** (1.380): now "elementary, very likely known", with no headline weight. Claim 14 notes that Re C = 0 is a weaker condition, so a smaller constant is expected.
9. **Smaller fixes:**
   - Claim 11: ML is not a geodesic bound but has π; the DL bound is π-free because it is loose.
   - Claim 9: the noise statement is restricted to two-level systems, and the γ_φ convention is stated.
   - Claim 4: added the (2p−1)² floor.
   - Claim 27: marked symmetry-protected. I re-checked the reviewer's counter-example (min F depends on the time window: 0.942 in the first trip).
   - Claim 2: earlier attributions added (to verify).
   - Claim 10: the bath brings its own rate.
   - H2's "real waveforms" are synthetic, now said explicitly.
