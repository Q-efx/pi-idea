# K3 — π as a phase: when does going once around give exactly π? — results
Status: **done.** All five hypotheses are addressed.
- All 12 scripts re-run cleanly from the project root.
- 34/34 independent re-checks pass.
- A senior (Fable) review was integrated; see "Review record" at the end.

## Plain-language summary (≤ 12 lines, for the user)
1. **Your π is a real "once-around" phase, and it does sit in the vacuum, as exact bookkeeping.**
   - A vibrating thing, such as a pendulum or one light wave in your 1 m³ cube, has a quantum wave that lags a quarter turn at each of its two turning points. That is π per swing.
   - For a perfectly even vibration (every light mode is one), this π gives exactly ½ħω per mode: half a quantum in every "empty" mode.
   - It *restates* the zero-point energy; it does not explain it. The root is the uncertainty principle.
2. **"The" π is several different things that share one piece of arithmetic.** Something squared has half the period of the thing itself, so half a turn of one is a full turn of the other.
   - Your LC circuit: the energy split repeats after half a swing.
   - An electron turned once around comes back as minus itself.
   - The oscillator's wave flips sign after one swing.
   - None of these is the same as another. They can occur without each other, and they are protected by different things.
3. π shows up so often because e^{iπ} = −1: "back, but upside down". The oscillator's version is built from two quarter turns.
4. On a ring, a π twist makes "standing still" impossible, so the ring keeps an energy ħ²/8I. The oscillator's ½ħω follows the same arithmetic.
5. The ½ħω alone cannot be weighed; only differences show (Casimir force, the Gouy phase of a focused laser, two traps). Between idealised mirrors, one extra π per round trip turns the Casimir pull into a push.

## Claims ledger
| # | claim | status | evidence (script / number / figure) |
|---|---|---|---|
| 1 | EBK rule ∮p dq = 2πħ(n+μ/4): a smooth turning point adds a quarter turn π/2 (μ += 1), a hard wall a half turn π (μ += 2) | ESTABLISHED (WKB connection formulas; e.g. Griffiths, *Intro to QM*, WKB chapter; eq. numbers to verify) | — |
| 2 | Offsets are exact for HO (½), Morse (½), half-oscillator (¾), box (1) | VERIFIED | `sa1/ebk_spectra.py`: max \|ν_eff−μ/4\| ≤ 9e-14 (Morse 3e-14); fig `sa1/fig1_ebk_offsets.png` |
| 3 | For generic smooth wells the offset μ/4 is reached only asymptotically (ν_eff measures EBK *accuracy*; the index μ is exact). Quartic: ν_eff(0) = 0.5814; E₀ low by 18.2 % (n=0), 1.26 % (n=1), 0.56 % (n=2). Bouncer: 0.76 %. Singular 1/x² cores never reach it: isotonic x²/2 + 1/x² has ν_eff = 0.542893 for every n | VERIFIED | `sa1/ebk_spectra.py`; Fock basis + closed forms in `verify_k3.py`; isotonic in `h4_dissociation.py` (exact formula, quadrature 1e-10) |
| 4 | The approach is c/(n+μ/4), with c = 1/(12π) (quartic) and 5/(72π²) (bouncer) | VERIFIED (sa1 predicted c from 2nd-order WKB before the fit; ratio 1.0000) | `sa1/ebk_spectra_out.txt` §5 |
| 5 | Steep walls \|x\|^k interpolate between "smooth" (½) and "hard" (1): ν_eff(0) = 0.581, 0.673, 0.763, 0.839, 0.897 for k = 4…64, and 0.993 for k = 2048. The crossover sits at n ≈ 0.17k | VERIFIED (k = 16 re-done: 0.76277) | `sa1/steep_walls.py`; fig `sa1/fig2_steep_wall_crossover.png` |
| 6 | Exponential-wall reflection phase γ(q) = π + 4q ln 2q − 4q − 2 arg Γ(1+2iq): π at q → 0 and π/2 at q → ∞ (Stirling, checked by me); all \|x\|^k levels collapse onto it | VERIFIED (ODE 1e-12). Probably known for this solvable wall (cf. Friedrich & Trost, PRL 76, 4869 (1996); Henkel et al., Laser Phys. 4, 1042 (1994), arXiv:quant-ph/0301080; abstracts only), so not claimed as new | `sa1/steep_walls.py` |
| 7 | **H5:** each field mode is a harmonic oscillator in *field-amplitude* space, so EBK is exact: E₀ = ħω·(Maslov phase per cycle = π)/(2π) = ½ħω, and the ground state encloses phase-space area πħ. This restates the zero-point energy; the cause is [x,p] = iħ | ESTABLISHED (field quantisation) + VERIFIED (E₀/ħω = 0.5000000000000) | `sa1/ebk_spectra.py`; scratchpad @K2 |
| 8 | Vacuum-energy *differences* see an extra π per round trip. 1D scalar finite parts: DD −π/24a, DN +π/48a, ring periodic −π/6L, antiperiodic +π/12L. 3D plates: DN/DD = −7/8. The a-dependent divergences are identical within each pair. The EM version (PEC facing an ideal infinitely permeable plate) is repulsive | VERIFIED (scalar; exp. + Gaussian cutoffs; closed-form sums in `verify_k3.py` agree to 6e-12) + ESTABLISHED (Boyer, PRA 9, 2078 (1974), via Milton et al., IJMPA 27, 1260014 (2012); primary not read) | `sa1/casimir_phase.py`; fig `sa1/fig3_casimir_phase.png` |
| 9 | General round-trip phase φ: E/\|E_DD\| = −6B₂(φ/2π) (1D) and 30B₄(φ/2π) (3D); sign flips at φ = 0.4226π and 0.4807π. A frequency-independent φ ∉ {0, π} is physical for a twisted ring, not for local walls (Robin phases depend on k) | VERIFIED (literature form to verify) | `sa1/casimir_phase.py` |
| 10 | **H2:** spin-½ interferometer I(φ) = ½(1+cos φ/2): dark at 2π, back at 4π, the same for every spin direction. Unpolarised spin 1 and 2 have period 2π. Reference arm: no field | VERIFIED (7e-16; qutip `sesolve` Larmor run 1e-11) | `sa2/spin_interferometer.py`; fig `sa2/h2_4pi_interference.png` |
| 11 | R(2π) = (−1)^{2s}·𝟙 for every axis, so the phase per full turn is exactly π iff s is half-integer | ESTABLISHED (e.g. Sakurai, *Modern QM*) + VERIFIED (s ≤ 3: 3e-15; independently 3.5e-15) | `sa2/spin_interferometer.py`, `verify_k3.py` V4 |
| 12 | The 2π sign was measured with neutrons | ESTABLISHED: Rauch et al., Phys. Lett. A 54, 425 (1975); Werner et al., PRL 35, 1053 (1975) (records checked, full texts not read) | — |
| 13 | **H3:** Berry phase γ = −mΩ. Spin ½ on a great circle gives π; spin 1 with m = 1 gives 2π ≡ 0 | ESTABLISHED (Berry, Proc. R. Soc. A 392, 45 (1984)) + VERIFIED (Bargmann product 5e-7; a time-dependent run against a static reference spin, so the dynamical phases match, converges ∝ ν/ω₀) | `sa2/berry_phase.py`; figs `sa2/h3_berry_*.png` |
| 14 | Spin ½ turned by 2π at angle β from the axis: total phase π for every β = geometric −π(1−cos β) + dynamical −π cos β. Only the sum is topological | VERIFIED (4e-12; re-done in V5); framework ESTABLISHED (Aharonov & Anandan, PRL 58, 1593 (1987)) | fig `sa2/h3_aharonov_anandan_split.png` |
| 15 | On a great circle ⟨J_z⟩ = 0, so the rotation is parallel transport, and the great-circle Berry π *is* R_z(2π) = −1 seen in the co-rotating frame | VERIFIED (sa2 rotating-frame decomposition π + π cos β); probably textbook, no source checked | scratchpad [K3.sa2] 13:15 |
| 16 | Aharonov–Bohm: I = cos²(πΦ/Φ₀) for any path shape, dark at Φ₀/2. A ring's ground state is lifted by 2t(1−cos π/N) and doubly degenerate at Φ₀/2. Φ₀/2 is the only nonzero time-reversal-symmetric flux | ESTABLISHED (Aharonov & Bohm, Phys. Rev. 115, 485 (1959)) + VERIFIED (5e-9; lift exact to 1e-10) | `sa2/aharonov_bohm.py`; fig `sa2/h3_aharonov_bohm.png` |
| 17 | Conical intersection, real 2×2 H: the eigenvector turns by half the loop angle and returns as −1; γ = π·(winding mod 2) in 200/200 random loops. A time-reversal-breaking Δσ_y makes γ continuous, = ½Ω(Δ/R) | ESTABLISHED (Longuet-Higgins et al., Proc. R. Soc. A 244, 1 (1958); Herzberg & Longuet-Higgins 1963) + VERIFIED | `sa2/conical_intersection.py`; fig `sa2/h3_conical_intersection.png` |
| 18 | Gouy phase: a focus gives −π/2 per transverse dimension relative to a plane wave of the same k, for every profile tested (Gaussian 1e-14; non-Gaussian −0.49998π, −0.99999π). A paraxial beam in a graded-index (GRIN) medium *is* a harmonic oscillator, so this is the oscillator ½ made visible | ESTABLISHED (Gouy 1890, via secondary source; Feng & Winful, Opt. Lett. 26, 485 (2001); Simon & Mukunda, PRL 70, 880 (1993), geometric-phase reading) + VERIFIED (exact Fresnel re-check 1e-15) | `sa3/gouy.py`; fig `sa3/gouy.png` |
| 19 | Oscillator: U(T) = −𝟙 for every state (1e-13), and U(T/2) = e^{−iπ/2}·parity. Alone this is a global phase. It becomes a state-independent relative π between two arms held for T = 2π/ω in traps ω and 2ω, if both trap minima sit at the same potential (an offset δV adds δV·T/ħ). This is a thought experiment | VERIFIED (DVR + split-operator; independently by finite differences: −0.99999955; two traps −0.99998). Elementary; not seen stated (low novelty) | `sa3/ho_period.py`, `verify_k3.py` V8 |
| 20 | The oscillator's −1 is per degree of freedom: a 2D GRIN medium gives U(T) = +1, (−1)^d. It survives only for an equally spaced spectrum: at λx⁴ = 10⁻³ the return fidelity is 0.82–0.96. Maslov phases come in quarter turns (ℤ₄): the half-oscillator gives U(T) = +i·𝟙 | VERIFIED | `sa3/gouy.py`, `sa3/ho_period.py`, `h4_dissociation.py`; fig `sa3/ho_anharmonic.png` |
| 21 | A π twist around a ring forbids rest: E₀ = ħ²/8I (0 without the twist), doubly degenerate. In E⊗e Jahn–Teller the π Berry phase forces j ∈ ℤ+½, a ground doublet j = ±½, and a rotational zero-point energy ≈ (1/8k²)(1 + 3/2k² + …) | VERIFIED (ring 1/8 to 3e-8; JT k = 3 re-done on a 2D grid: E₀ = −3.98288488266 vs −3.982884882769, doublet split 8e-15) + ESTABLISHED theory (Ham, PRL 58, 725 (1987)). Experimental Na₃ status is **disputed**: half-integer in Delacrétaz et al., PRL 56, 2598 (1986); integer in "Integer quantization of the pseudorotational motion…", PRL 74, 58 (1995) (authors to verify) | `sa3/ring_jt.py`; fig `sa3/ring_jt.png` |
| 22 | **H4:** E2's π (the energy split repeats every half period *in time*) and the Maslov π (index μ = 2, loop phase π) are different phenomena; each occurs without the other. Morse and the asymmetric piecewise well have μ = 2 but no half-period split (A_odd = 0.15–0.997 and 0.256). A harmonic well with hard walls at ±1 has the split (A_odd ≤ 4e-16) but μ = 4 (loop phase 2π, ν_eff → 1.0000) | VERIFIED (double dissociation; consistent with K1.sa1: the split period comes from mirror symmetry) | `h4_dissociation.py`; fig `h4_dissociation.png` (b, c) |
| 23 | **H4:** as an *angle* statement, E2's π-period is a tautology for every 1D well (signed energy-circle angle θ: K/E = cos²θ identically, Morse 9e-12). Only the *time* statement needs mirror symmetry; for Morse, θ passes 0 at 0.125 T instead of 0.25 T | VERIFIED | `h4_dissociation_out.txt` |
| 24 | **H4:** in the harmonic case E2's π, the oscillator's wave sign and the Gouy π are adjacent rungs of one tower of 2:1 covers, SO(2,1) ← Sp(2,ℝ) ← Mp(2), with periods π (quadratic observables), 2π (coordinate, Wigner function) and 4π (wave). The classical half-period map (q,p) → (−q,−p) is the −𝟙 of Sp(2,ℝ); its quantum lift is e^{−iπ/2}·parity | VERIFIED (sa3 tower; U(T/2) to 1e-13) + ESTABLISHED (Mp(2) is a double cover of Sp(2,ℝ); π₁(Sp(2,ℝ)) = ℤ, so the double cover is selected by [x,p] = iħ, not by topology; Folland, *Harmonic Analysis in Phase Space* (1989), chapter to verify) | fig `h4_dissociation.png` (a) |
| 25 | **H4:** spin-½ 2π sign, great-circle Berry π and conical-intersection π are one *mathematical structure* (spin-½ representation / Möbius line bundle) with three physical realisations and different protection: representation theory (spin), tuning to a great circle (Berry), time reversal (the CI pseudo-field of a real H always lies on a great circle) | VERIFIED (claims 14, 15, 17) / ESTABLISHED algebra | — |
| 26 | **H4:** the two families (claim 24: Mp; claim 25: SU(2)) are analogous, not identical. In both, the 2π-rotation generator is itself a commutator, so its additive constant is fixed ([J₊,J₋] = 2J_z; [a²/2, a†²/2] = a†a + ½ = H/ħω). Which ladder appears is the representation: spin s (discrete, compact SU(2)); Bargmann index k (continuous for covers of Sp(2,ℝ)), with k = ¼, ¾ forced by [x,p] = iħ. The isotonic well realises the same algebra with E₀ = 1 + ½√(1+8g), any value. The spin sign is exact and global; the oscillator sign is per degree of freedom and needs equal spacing | ESTABLISHED (oscillator realisation of su(1,1), k = ¼, ¾: e.g. arXiv:quant-ph/0207178, quant-ph/9608022, search snippets only; Perelomov, *Generalized Coherent States*, to verify) + VERIFIED algebra (`verify_k3.py` V11, 3.5e-13) | — |
| 27 | **H4:** AB π and generic Berry π are *tuned* values of continuous phases; only time reversal singles out π (0 or π) | VERIFIED (claims 13, 16, 17) | — |
| 28 | Organising remark: e^{2πiG} = e^{iγ}𝟙 ⇔ spec G ⊂ ℤ + γ/2π, so a π twist on a ring (n ∈ ℤ) removes the zero from the ladder. This is a sufficient, not necessary, route to a nonzero ground energy: the Dirichlet box has loop phase 2π ≡ 0 yet E₀ ≠ 0, because the oscillator/box ladder starts at n = 0 and needs the un-reduced μ | trivial (spectral mapping); stated to prevent over-reading | — |
| 29 | π recurs because e^{iπ} = −1: a two-valued (ℤ₂) structure shows up as π (spin, CI, E2, AB at Φ₀/2). The Maslov family is ℤ₄-valued; its π is two quarter turns | interpretation, with the ℤ₄ caveat VERIFIED (claim 20) | — |

## Experiments

### 1. EBK offsets against turning-point type (H1) — sa1
- **Question.** Does the Maslov rule reproduce exact spectra?
- **Method.** Exact eigenvalues from sinc-/sine-DVR (≈12 digits, validated against analytic spectra), and Airy zeros for the bouncer. J(E) by quadrature. Diagnostic ν_eff(n) = J(E_n)/2πħ − n, compared with μ/4.
- **Result.**
  - Exact (1e-13) for the HO, Morse, half-oscillator and box.
  - 1/n convergence for the quartic and the bouncer, with coefficients predicted from 2nd-order WKB.
  - The worst case is the quartic ground state, 18 % low.
- **Figure.** `figures/k3/sa1/fig1_ebk_offsets.png` (offsets sorted by turning-point type).

### 2. How sharp must a wall be to count as π? (H1 caveat) — sa1
- For |x|^k the low states see a "hard" wall (ν_eff → 1) and the high states a "smooth" one (→ ½); the switch is at n ≈ 0.17k.
- All levels collapse onto the exact reflection phase of one exponential wall.
- "π/2 per turning point" therefore holds for walls that are smooth on the scale of a wavelength.
- **Figure.** `figures/k3/sa1/fig2_steep_wall_crossover.png`.

### 3. The cube's vacuum: one Maslov π per mode, and what an extra π does (H5) — sa1
- Each EM mode is a harmonic oscillator in field-amplitude space (its "turning points" are extreme field values, not the cube's walls). Its EBK condition is exact: E₀ = ħω·π/2π = ½ħω.
  - Dimensions: ħω in J, ∮p dq in J·s; π and μ/4 are pure numbers.
- The *walls* enter through reflection phases (Dirichlet π, Neumann 0), which decide which k exist.
  - One extra π per round trip (DN) turns attraction into repulsion: ×(−½) in 1D and ×(−7/8) in 3D (Boyer 1974, ideal permeable plate).
- Only the round-trip total mod 2π matters, so DD and NN agree.
- **Figure.** `figures/k3/sa1/fig3_casimir_phase.png`.

### 4. Spin ½ needs 4π (H2) — sa2
- **Setup.** Mach–Zehnder: arm 1 precesses by φ, arm 2 (no field) is the reference.
- **Result.** Spin ½ goes dark at 2π and recovers at 4π for any direction. Integer spins have period 2π. R(2π) = (−1)^{2s}.
- **Figure.** `figures/k3/sa2/h2_4pi_interference.png`.

### 5. Berry, Aharonov–Anandan, Aharonov–Bohm, conical intersection (H3) — sa2
- **Berry.** −½Ω and −mΩ from the gauge-invariant Bargmann product. The time-dependent run is measured against a static reference spin with the same dynamical phase.
- **2π-rotation split.** Geometric + dynamical = π for every β.
- **AB.** Dark output and a lifted, degenerate ring ground state at Φ₀/2.
- **Conical intersection.** The real eigenvector returns as −1. Breaking time reversal unlocks γ from π.
- **Figures.** `figures/k3/sa2/h3_*.png`.

### 6. The oscillator's π you can see: Gouy phase, U(T) = −1, two traps — sa3
- **Gouy.** −π/2 per transverse dimension relative to a plane wave, for any profile. In GRIN, mode m gains −(2m+1)π per ray period, and the "+1" is the oscillator ½.
- **Global sign.** U(T) = −𝟙 is global. It is measurable only against a reference with different confinement: a second trap, or a plane wave in optics.
- **Limits.** The sign is per dimension and needs equal spacing.
- **Figures.** `figures/k3/sa3/gouy.png`, `figures/k3/sa3/ho_anharmonic.png`.

### 7. A π twist around a ring forbids rest — sa3
- **Ring.** E₀(γ) = (ħ²/2I)(γ/2π)² for |γ| ≤ π.
- **E⊗e Jahn–Teller.** The nuclear motion *is* such a ring with γ = π, forced by the electronic sign change.
  - Half-integer j and a ground doublet; the exact levels match "ring + π" to 2.7e-6 at k = 8.
  - The robust signature is the degeneracy. The 3-vs-4 band-ratio test needs k ≳ 3.
- **Figure.** `figures/k3/sa3/ring_jt.png`.

### 8. H4 double dissociation: is E2's π the Maslov π? — K3 lead (v2, after review)
- **Question.** Do the half-period energy split (E2) and the Maslov π (μ = 2) always come together?
- **Method** (ħ = m = 1):
  - classical: A_odd = max_t |s(t+T/2) − s(t)|, s = K/E (DOP853, or exact solutions for the piecewise and walled wells);
  - quantum: Maslov index from the high-n limit ν_eff → μ/4 (own sinc-DVR / sine-basis Galerkin).
- **Predictions** were posted before both runs (scratchpad [K3] 13:35 for v1, 13:51 for v2). The v1 arm "quartic = inexact ½" was withdrawn: it tested EBK accuracy, not the index. It is replaced by the walled HO.

  | potential | half-period split (A_odd) | Maslov index μ (ν_eff at n ≈ 29) | loop phase |
  |---|---|---|---|
  | harmonic | yes (≤ 2e-11) | 2 (0.50000) | π |
  | Morse D = 50 | **no** (0.153 … 0.997, ∝ √E) | 2 (0.50000, exact) | π |
  | quartic x⁴ | yes (≤ 1e-10) | 2 (0.50090) | π |
  | piecewise ω_L = 1, ω_R = 4/3 | **no** (0.2564 at every E) | 2 (0.49999) | π |
  | harmonic + walls at ±1 | **yes** (≤ 4e-16) | **4** (0.9999985) | 2π ≡ no π |

- **Also checked.**
  - Quantum E2: ⟨K⟩(t) has period T/2 for every state only in the HO. The parity rule (even Δn) holds in all symmetric wells, but the quartic's gaps are unequal, and Morse has odd-Δn lines (16 vs ≤ 1e-12).
  - Half-oscillator: U(T) = +i·𝟙.
  - Isotonic: ν_eff = 0.542893 for every n.
- **Panel (a)** shows the harmonic tower. The 4π curve is an observable: the on-axis phase of a GRIN fundamental mode against a plane-wave reference beam. It is identical to the spin-½ interferometer curve.
- **Figure.** `figures/k3/h4_dissociation.png`.

### 9. Independent re-verification — K3 lead
- `experiments/k3/verify_k3.py` has 34 checks, all PASS, with own code and mostly different methods: Fock-basis quartic, closed-form EBK actions, hand-built spin matrices, Bargmann product, closed-form cutoff sums, a 2D-grid Jahn–Teller, finite-difference evolution, exact Fresnel Gouy, commutators.
- The one initial FAIL was my own bug (the Gouy field sampled off-axis at x = 0.012); it is fixed.

### H4 synthesis: the honest map of the π's
| π | what goes around | kind of phase | forced or tuned | structure |
|---|---|---|---|---|
| E2 energy split | classical orbit | not a quantum phase: the classical amplitude flips, (q,p) → −(q,p) | as an angle: automatic; in time: needs mirror symmetry | Sp → PSp rung of the squaring tower; same real 2:1 map as the CI eigenvector, with no ħ |
| Maslov ½ / zero-point | phase-space orbit | Maslov (quarter turn per caustic, ℤ₄) | index forced by counting; the offset is exact only for special wells | Mp → Sp rung (metaplectic) |
| U(T) = −1, Gouy | phase-space rotation / a focus | dynamical, measured against a differently confined reference | forced per degree of freedom, given equal spacing | Mp → Sp rung |
| spin ½, 2π rotation | real-space rotation | topological (geometric + dynamical) | forced (SU(2) representation) | SU(2) → SO(3) |
| Berry, great circle | field direction | geometric | tuned (a great circle); then equal to the spin sign | SU(2), parallel-transport case |
| conical intersection | nuclear coordinates | geometric (sign of a real eigenvector) | forced by time reversal | Möbius / real line bundle (spin-½ algebra in the real plane) |
| AB at Φ₀/2 | path around flux | gauge | tuned (time reversal allows 0 or π) | U(1), linear; no half-angle |
| twisted ring | ring coordinate | boundary condition | tuned, or inherited (JT) | carrier of the consequence (no rest) |

- **Same phenomenon** (shown numerically, not asserted): within the Mp row group (Maslov ½, U(T) = −1, Gouy).
- **One structure, different protection:** spin, great-circle Berry and CI.
- **Analogous:** Mp vs SU(2). Both have a commutator-fixed generator with half-integer weights, but different groups, scope and robustness.
- **Same algebra, different physics, and independent in general:** E2 vs Maslov (claim 22). In the pure HO they are adjacent rungs of one tower.
- **Tuned look-alike:** AB.
- **What they share:** the number π, through e^{iπ} = −1 (ℤ₂) or two quarter turns (ℤ₄), and the arithmetic of a shifted ladder. There is no common physical cause.

## What failed / refuted
- **My start hypothesis "E2's π is the squaring map read backwards": REFUTED as an explanation of the half-period in time.** K1.sa1 showed the cause is mirror symmetry, and the walled-HO / Morse / piecewise runs agree. As a statement about the energy-circle *angle* it is true for every well, but tautologically, so it explains nothing about the 100 Hz flicker.
- **My first double-dissociation criterion (Maslov π present iff ν_eff = ½ exactly): REFUTED by the review.** It confused EBK accuracy with the Maslov index. The isotonic well (ν_eff = 0.543 constant) and the quartic (μ = 2 but ν_eff(0) = 0.58) show it. Fixed in v2.
- **"π/2 per smooth turning point, hence ½ħω, is exact": REFUTED in general.** It is exact only for special wells (HO, Morse; walls for box and half-oscillator). It is 18 % off for the quartic ground state, steep walls interpolate, and singular cores never converge.
- **"The oscillator's −1 is a spin-like topological sign": REFUTED as stated.** It is per degree of freedom (2D gives +1), requires equal spacing, is ℤ₄ in general (half-oscillator +i), and is a global phase unless referenced.
- **"The spin's 2π sign is a Berry phase": REFUTED as stated.** The geometric part varies with β; only geometric + dynamical is fixed.
- **"The oscillator's ½ is pinned by a commutator, like spin ½" (my draft claim 25): REFUTED in that form.** The commutator fixes only the additive constant; the ½ comes from the representation forced by [x,p] = iħ (isotonic counterexample).
- **"A π around a loop is what lifts every ground state" (draft claim 26): REFUTED as a general mechanism.** The box lifts its ground state with loop phase 2π ≡ 0. The statement holds strictly for rings.
- **"All the π's are one π": REFUTED** (map above).
- **Not resolved.** sa3 found the curvature-free Gouy rate equals ⟨k⊥²⟩/k, twice the naive ⟨k⊥²⟩/2k. Comparing with Feng & Winful needs the full paper (to verify).

## Connections to other tracks (and to the π idea)
- **K1.** The E2 π-rhythm is mirror symmetry (K1.sa1). K3 adds that it is independent of the Maslov π (walled HO vs Morse), and that as an angle statement it is automatic.
- **K2.** The per-mode statement (claim 7) and the Casimir sign flip were posted to @K2, which uses "one Maslov π per mode" for its ½ħω. K2 reports a regularised cube-interior Σ½ħω of +0.0917 ħc/L, a sum over exactly these ½ħω's. K2 also finds that only differences such as a piston force are physical (the piston is attractive). The π per mode is the bookkeeping; the force comes from differences.
- **K4.** A 50/50 superposition becomes orthogonal when its *relative* phase reaches π (|0⟩+|1⟩ → |0⟩−|1⟩). That is K4's "100 % change", again π as the phase of −1.
- **K5.** The E5 "π ring" (half a phase turn per trip) is the twisted ring of experiment 7 with γ = π: its ħ/2 is the ring's minimum angular momentum, and its ground state is a ±ħ/2 doublet. The twist does not touch the magnetic moment (g = 1 stays). In the ring the π is put in by hand; in a real spin it is forced by SU(2).
- **The π idea.** The best fit for "π = a complete cycle / 100 %" is "π is what a half-turn of a square root looks like when the squared quantity has gone fully round". The deepest single statement: **π is the phase of a sign flip** (for oscillators, two quarter-turn flips), and those flips are where waves refuse to come back unchanged after one full turn.

## Open questions & suggested next experiments
1. N degrees of freedom: Mp(2N) gives sign (−1)^N; compare with Spin(N). Source to check: Littlejohn, Phys. Rep. 138 (1986) (to verify).
2. A *measured* zero-point difference: H₂ vs D₂ dissociation energies / isotope shifts as ½ħΔω (data to verify). This is the everyday visibility of the Maslov π.
3. Gouy factor 2: get Feng & Winful's full definition.
4. Na₃: re-analyse the disputed half- vs integer-j assignments (1986 vs 1995 PRLs) with the ring + π model of experiment 7.
5. With K5: put a π holonomy on a ring of *spinor* fields and check whether g changes. A guess, to be tested.

## Review record (senior reviewer, model fable; 15 objections; what changed)
- **Accepted and fixed:**
  - the double-dissociation arm (quartic replaced by the walled HO; criterion changed to the Maslov index; isotonic added);
  - E2 angle vs time (new claim 23);
  - the cover tower (claim 24);
  - "pinned by a commutator" reworded and relabelled ESTABLISHED (claim 26);
  - "π lifts the ground state" downgraded to a trivial remark with the box counterexample (claim 28), spin example dropped;
  - ℤ₄ caveat (claims 20, 29);
  - causality wording (claim 7, summary);
  - global-phase caveat for the 4π curve (now the GRIN-vs-plane-wave observable);
  - two-trap δV caveat (claim 19);
  - family-A wording (claim 25);
  - Casimir wording (claims 8, 9);
  - "any departure from equal spacing" (claim 20);
  - singular-core caveat (claim 3);
  - Na₃ dispute (claim 21; the 1995 PRL record was found by web search, authors to verify);
  - Henkel citation completed;
  - a quantum E2 check added.
- **Not reproduced:** the reviewer's "θ(T/2) = 0.608π" for Morse. At T/2 the particle is always at the other turning point, so θ = π in any well. The non-uniformity shows instead in θ passing 0 at 0.125 T. Claim 23 uses my number.
- **Both NEW-OBSERVATION labels of the draft were withdrawn.**

## Files
- Scripts (run all: `.venv/bin/python experiments/k3/run_k3.py`, ~1.5 min, single-threaded):
  - `experiments/k3/sa1/{ebk_spectra,steep_walls,casimir_phase}.py`
  - `experiments/k3/sa2/{spin_interferometer,berry_phase,aharonov_bohm,conical_intersection}.py`
  - `experiments/k3/sa3/{gouy,ho_period,ring_jt}.py` and `experiments/k3/sa3/notes.md`
  - `experiments/k3/h4_dissociation.py`, `experiments/k3/verify_k3.py`, `experiments/k3/run_k3.py`
  - each script writes `<name>_out.txt` next to itself
- Figures:
  - `figures/k3/sa1/fig1_ebk_offsets.png` (**required**: offsets vs turning-point type)
  - `figures/k3/sa1/fig2_steep_wall_crossover.png`, `figures/k3/sa1/fig3_casimir_phase.png`
  - `figures/k3/sa2/h2_4pi_interference.png` (**required**: 4π interference), `figures/k3/sa2/h3_{berry_vs_solid_angle,berry_adiabatic_convergence,aharonov_anandan_split,aharonov_bohm,conical_intersection}.png`
  - `figures/k3/sa3/{gouy,ho_anharmonic,ring_jt}.png`
  - `figures/k3/h4_dissociation.png`
