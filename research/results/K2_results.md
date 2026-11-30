# K2 — The cube and the vacuum: what fills 1 m³, and where does π enter? — results
Status: done. All six hypotheses were addressed.
- H3b has a stated limit: the cube's Casimir number is verified, but its meaning as a force is not.
- A senior (Fable) review was applied; the changes are listed under "What failed / refuted".

## Plain-language summary (≤ 12 lines, for the user)
- **The cube can never be empty.** Pumps remove the air (the best lab vacuum still leaves ~10⁹ molecules); shields and cooling remove the magnetic field and the warm light.
- **Some things cannot be removed.** Dark matter (≈ 6·10⁻⁵ J per m³ here on average, if it is weakly interacting particles) and neutrinos from the Sun (10⁻⁷ J) and the Big Bang stream through every wall. Dark energy (5·10⁻¹⁰ J, if it is a cosmological constant) belongs to space itself. The quantum "zero-point jitter" of light also stays; walls reshape it but cannot remove it. Its total is not a quotable number; only the forces it causes are measurable.
- **For a closed cube, even the zero-point "difference" is not a clean number.** The textbook value for a 1 m cube, +2.9·10⁻²⁷ J, is correct mathematics but does not push the walls apart. Give the cube a movable wall (a piston) and the wall is always pulled *in* (2.4·10⁻²⁸ N at 1 m).
- **"Always 100%" is true as a ledger.** Inside + what crossed the walls + what turned into heat balances to 10⁻¹⁴. We checked it with a light pulse crossing a lossy cube, the field version of your fuel-and-heat cube.
- **In the expanding universe the books balance cube by cube**, but there is no fixed grand total. A cube growing with space loses light energy and gains dark energy; the difference is exactly the work done by pressure.
- **A 1 m cube "remembers" it is a cube only when very cold.** Below 24 mK it holds less than 99% of the textbook (T⁴) amount of light; below 17 mK, less than 98%. Your "maybe 98%" exists, at about −273.13 °C.
- **Your π, traced.** Every π in the cube comes from a circle: the sphere of directions when counting waves; the rule that a wave fits only if it is back in step after a round trip (a full turn); and temperature, which mathematically is a circle in "imaginary time". No π stands for "100%". The 100% is the ledger; π is the shape of the bookkeeping.

## Claims ledger
Units: ħ = c = 1 inside formulas unless SI is shown; L is the cube side. Notation: Z₃(2) ≡ Σ'_{n∈Z³}|n|⁻⁴ (sa2's code calls it "Z3(4)").

| # | claim | status | evidence (script / number / figure) |
|---|---|---|---|
| 1 | PEC cube modes: ω = cπ\|n\|/L, n = (l,m,n) ≥ 0; 2 polarisations if all > 0, 1 if exactly one = 0, none otherwise | ESTABLISHED (rectangular-cavity theory, e.g. Jackson ch. 8 — section to verify) + VERIFIED | `sa1_modes/modes_thermal.py`: a Yee curl-curl eigenproblem (6³–16³) matches the rule to 1e-13, 26/26 lowest groups. Same check in sa2 (8³). Fig. `sa1_yee_staircase.png` |
| 2 | Exact count: N(x) = ¼·#{n∈Z³: \|n\|≤x} − (3/2)⌊x⌋ − ¼, x = kL/π | VERIFIED. Follows by inclusion–exclusion from #1; probably known (to verify), so no novelty claimed | sa1: every shell to N = 4·10⁶. Lead brute force: 400 radii, 0 mismatches (`verify_k2.py` §9) |
| 3 | Corrected Weyl law N(k) = Vk³/(3π²) + 0·(surface) − (a+b+c)k/(2π) + ½ | VERIFIED (all four coefficients). Edge term ESTABLISHED: Balian & Bloch's EM paper (Ann. Phys., ~1971; volume and year to verify) and Lukosz 1973, both seen only as cited in arXiv:quant-ph/0508136 (Jáuregui, Villarreal, Hacyan) and arXiv:1412.4450 (Arnaut); the citation chain itself is to verify. Corner +½ derived here; probably in Baltes & Hilf, *Spectra of Finite Systems* (1976), to verify | heat-trace fit: coefficients to ≤ 2e-13. Smoothed N(x): edge −1.50000000, constant +0.500000. Figs. `sa1_weyl_residual.png`, `sa1_heat_trace.png` |
| 4 | Lowest mode: (1,1,0) ×3, f = 211.99 MHz, ħω/k_B = 10.17 mK | VERIFIED | sa1 + lead (`verify_output.txt` §5) |
| 5 | U(T) = aT⁴V − (πL/4)(k_BT)²/(ħc) + ½k_BT − E_Cas + O(e^{−4π²τ}), with τ = k_BTL/(πħc) | VERIFIED: equals the exact Bose–Einstein sums to float precision for T ≥ 5 mK. The exponent of the small remainder is a fit only (SPECULATIVE) | sa1 §C. Lead: T⁰ term at τ = 3, 6, 12 |
| 6 | The finite cube holds < 99% of aT⁴V below **T₁% = 24.27 mK**; < 98% below 16.93 mK; < 90% below 7.11 mK. Individual modes matter only below ≈ 1.7 mK | VERIFIED. My pencil prediction from the edge term alone was 25 mK | sa1, plus lead root-finding on its own exact sum. Fig. `sa1_thermal_ratio.png` |
| 7 | 1 m³ at 20 °C: U = 5.587 µJ, 5.111·10¹⁴ photons, C_V = 7.624·10⁻⁸ J/K. At 2.725 K: 4.172·10⁻¹⁴ J, 4.105·10⁸ photons, 6.124·10⁻¹⁴ J/K. Finite-size shifts (≤ 10⁻⁵) are below the thermal fluctuations | VERIFIED | sa1 §D; lead §5. K4.sa3 got the same numbers independently |
| 8 | The T⁰ term of the cube's high-T thermal energy equals −E_Cas (E_Cas = the interior finite part of #10), up to O(e^{−4π²τ}). The ½k_BT comes from the heat-trace constant +½ (the "regularised number of modes", ζ(0)); there are no static modes. Equivalently, U + E_zp has no T⁰ term, so at high T the Casimir term is cancelled. This depends on the box heat kernel having no t^{1/2} coefficient; for curved or smooth cavities a T⁰·ln T term appears and "E_Cas" becomes scheme-dependent | VERIFIED. The single-oscillator form (kT − ħω/2 + …) is old (Einstein–Stern 1913, to verify). For the PEC box it is probably in quant-ph/0508136 (to verify); no novelty claimed | sa1: −0.09165743 ħc/L, spread 2e-9. Lead: 3e-10, plus the sympy series (§6). Reviewer: 2e-14 at τ = 1. Fig. `sa1_casimir_from_thermal.png` |
| 9 | Plates: the finite part is −π²ħc/(720d³) per area for e^{−λω}, Gaussian and e^{−(λω)⁴} cutoffs. The only divergence is the volume term; the EM surface term cancels between TE and TM | ESTABLISHED (Casimir 1948) + VERIFIED | `sa2_casimir/casimir_plates.py`: deviation ∝ λ², 2e-9 at λ/d = 3e-3. Lead: closed form to 9e-9. Fig. `sa2_plates_convergence.png` |
| 10 | **Interior EM Casimir finite part of a PEC cube: E = ħc/L·[π/16 − Z₃(2)/(16π²)] = +0.0916574270 ħc/L**, with Z₃(2) = 16.5323159597617; +2.90·10⁻²⁷ J for L = 1 m | VERIFIED by two independent routes, each coded twice (by sa2 and by the lead): analytic continuation (Ewald / Chowla–Selberg) and brute-force cutoff sums with two shapes. Also by the thermal T⁰ term (#8), and the reviewer reproduced it by direct continuation. Literature value 0.0916 (Lukosz 1971; Ambjørn & Wolfram 1983), seen only in the review arXiv:quant-ph/0106045 (Bordag, Mohideen, Mostepanenko); originals to verify | sa2: brute-force exp cutoff 0.0916574285 ± 3.6e-7; Gaussian 0.091657436 ± 8.8e-6. Lead's brute force: 0.0916574272. Figs. `sa2_cube_finite_part.png`, `sa2_cube_convergence.png` |
| 11 | Where the sign comes from: E = π/16 − Z₃(2)/(16π²) = 0.19635 − 0.10469. The positive part is the 1D term, i.e. the removal of the axis modes (two zero indices) that a PEC box forbids; the 3D lattice part alone is negative. For comparison, Dirichlet + Neumann scalar cubes sum to −0.3010 ħc/L | VERIFIED (arithmetic of #10). Reviewer cross-check | `verify_k2.py` §1 |
| 12 | Cutoff structure (exp cutoff): E(λ) = 3L³/(π²λ⁴) − 3L/(4πλ²) + E_fin + O(λ²). The edge term is negative, −1/(16πλ²) per unit edge length. No surface term, no odd powers, no log, so the finite part does not depend on the cutoff shape | VERIFIED (free fits give λ⁻³, λ⁻¹ and log coefficients ≈ 0). Reason ESTABLISHED: the box heat kernel ¼(π/t)^{3/2} − ¾(π/t)^{1/2} + ½ has no t^{1/2} term | sa2 fits; sa1 heat trace |
| 13 | Scalar Dirichlet cube: −0.0157321825 ħc/L | VERIFIED | sa2 brute force (1e-9) + lead closed form via 4ζ(3/2)β(3/2) |
| 14a | "E_fin > 0, so the zero-point energy exerts a measurable outward force 0.0917 ħc/L² on the cube's walls" | **REFUTED as an inference** | E_fin is what remains after discarding an L-dependent edge term. That term's own −dE/dL = +3/(4πλ²) is larger than 0.0917/L² for every cutoff λ ≪ L, so −dE_fin/dL is not the force. For a sense of scale (SPECULATIVE, illustration only): with λ = c/ω_p ≈ 22 nm, the edge term would be 1.6·10⁻¹¹ J against 2.9·10⁻²⁷ J |
| 14b | "An isolated conducting cube is pushed apart by its zero-point energy" | NOT SUPPORTED. For ideal conductors the question is ill-defined: the edge divergence remains even with the exterior included. For real metals it depends on the material. See open question 2 | sa2 §(b); HJKS 2005 (below) |
| 14c | **Casimir piston** (1 m × 1 m PEC tube; movable PEC plate at distance x from one end; far end at ∞): volume and edge divergences cancel exactly. The force is attractive (toward the nearer end wall) at all 120 positions x/a = 0.08…3.2. F(1 m) = −2.41·10⁻²⁸ N; F/F_plates = 0.660 at x = a/2 and 0.185 at x = a | VERIFIED (3 routes in sa2; lead's own Ewald code to ≤ 3e-7; reviewer's own Bessel sum). ESTABLISHED: Hertzberg, Jaffe, Kardar & Scardicchio, PRL 95, 250402 (2005), arXiv:quant-ph/0509071, for EM and scalar pistons: "always attractive". Note: a piston is a different deformation from a uniform dilation of a lone cube | `casimir_piston.py`; `verify_k2.py` §4. Figs. `sa2_piston_force.png`, `sa2_piston_ratio.png` |
| 15 | Piston, small x: F = −π²A/(240x⁴) + π/(48x²) − σ + O(e^{−2πa/x}), with A = a², no 1/x³ (perimeter) term for EM, and σ = (ħc/a²)·Z₂(2)/(16π²) = G·ħc/(24a²) = 0.038165 ħc/a² (Z₂(2) = Σ'_{Z²}\|n\|⁻⁴ = 4ζ(2)G, G = Catalan's constant). The lone box's finite part lacks the far chamber's −σ, so its "force" tends to +σ and turns positive for x > 0.7845a | ESTABLISHED + VERIFIED. Matches HJKS eq. (6) term by term, as rendered on ar5iv (to check against the PDF): −3ζ(4)A/(8π²x⁴), +ζ(2)/(8πx²) (their "edge effect"), −J_C/(32π²A) with J_C = 2Z₂(1,1;4) ≈ 12.053, and their remark that the lone box is "repulsive" for x/a > 0.785. Not new. The form G/24 (no π) is a trivial rewriting | sa2 table; lead §4 (σ to 1.6e-15) |
| 16 | Casimir plates ↔ blackbody: at k_BT* = ħc/(2d), the Casimir pressure −π²ħc/(240d⁴) equals −u_bb(T*), and the Casimir energy density −π²ħc/(720d⁴) equals −p_bb(T*). Hence the ratio −⅓ is just p = u/3 for light. Both come from ζ(4) = π⁴/90 | ESTABLISHED (Brown & Maclay, Phys. Rev. 184, 1272 (1969), stress tensor between plates; details to verify) + VERIFIED (arithmetic) | `verify_k2.py` §7 |
| 17 | One mode's full energy (ħω/2)coth(ħω/2k_BT) is a sum over the harmonics of the imaginary-time circle of circumference ħ/k_BT. The identity is Euler's partial-fraction expansion of coth; physically it is the Matsubara sum. As T → 0 only ħω/2 survives | ESTABLISHED (Euler; Matsubara 1955 — to verify) + VERIFIED | `verify_k2.py` §10 (1e-13) |
| 18 | Field ledger (2D Yee FDTD, 1 m square "cube", SI units): with energy, flux and Joule heat defined consistently with the leapfrog staggering, (field inside) + (heat) + (net outflow) stays constant to 1e-14 (lossless and lossy cube) and 5e-14 (whole closed box, 400 ns) | VERIFIED. The discrete identity was derived by summation by parts; no literature source found (to verify) | `sa3_fdtd/fdtd_ledger.py`. Fig. `sa3_ledger.png` |
| 19 | Inconsistent ("naive") discretisations of the same ledger are off by 0.5–4%. The naive Joule term drifts like E2's Euler error (+1.24%, predicted sin²(ωΔt/2) = 1.20%) | VERIFIED | sa3. Fig. `sa3_residuals.png` |
| 20 | Lossy cube (σ = 2 mS/m, λ₀ = 0.2 m): the first pass turns 51.94% of the pulse into heat (slab estimate 52.9% × 97.5% beam overlap ≈ 51.6%). Closed "microwave oven" box: heat reaches 99.8% at 400 ns | VERIFIED (sa3 + lead hand check 1 − e^{−ση₀L} = 52.9%) | sa3 §3–4. Fig. `sa3_oven_courant.png` |
| 21 | Above the Courant limit the product-form ledger stays "conserved" but stops being positive, and the fields blow up 10⁴× | VERIFIED | sa3 §6 |
| 22 | Comoving cube that is 1 m³ today (flat ΛCDM, H₀ = 67.4, Ω_m = 0.315, N_eff = 3.046, massless ν): radiation 7.06·10⁻¹⁴ J (∝ 1/a), matter 2.42·10⁻¹⁰ J (constant), Λ 5.25·10⁻¹⁰ J (∝ a³, if a cosmological constant). Total = ρ_crit c² = 7.669·10⁻¹⁰ J | VERIFIED | `sa4_cosmo/cosmo_cube.py`; lead quadrature. Fig. `sa4_cube_energy.png` |
| 23 | Age 13.7907 Gyr. Radiation = matter at z = 3419; matter = Λ at z = 0.2955 (10.29 Gyr); acceleration from z = 0.632 | VERIFIED. Matches Planck 2018 VI (A&A 641, A6): 13.797 ± 0.023 Gyr; z_eq = 3402 ± 26 is 0.6σ off, plausibly their massive ν — ESTABLISHED | sa4 §1, 1b. Lead §8 |
| 24 | Per component, ΔE + ∫p dV = 0 along the solution (work by quadrature): residuals 6.9e-13 (radiation), 4.0e-13 (matter), 2.1e-15 (Λ). Radiation's loss is its pressure work (redshift). Λ's gain is −p dV with p = −ρc² | VERIFIED | sa4 §3. Fig. `sa4_ledger.png` |
| 25 | In FLRW, the ν = 0 component of ∇_μT^{μν} = 0 is identically d(ρc²V) = −p dV. ∂_t is not a Killing vector (L_{∂t}g ≠ 0), so there is no conserved global energy, while the local law holds. a∂_t is a conformal Killing vector, which gives E_rad·a = const | VERIFIED (sympy). General statement ESTABLISHED (e.g. Carroll, *Spacetime and Geometry*; MTW §20.4 — to verify) | sa4 §5 |
| 26 | A fixed (non-expanding) 1 m³ keeps only the Λ entry constant (5.25·10⁻¹⁰ J). Every cube is always at 100% of the *critical density*, but that is a ratio; the joules per m³ fall as H(t)² | VERIFIED; NEW-OBSERVATION (a modest reframing of the user's "100%") | sa4 §4 |
| 27 | **Anatomy of an empty cube on Earth** (H6 table). What no pump, wall or fridge removes is ≈ 6.4·10⁻⁵ J/m³, almost all of it local dark matter. Caveats: the smooth-halo average density inferred on ≳ 100 pc scales, and only if dark matter is weakly interacting particles. Then solar ν ≈ 1.1·10⁻⁷ J (±5%), dark energy 5.3·10⁻¹⁰ J, relic ν ≥ 1·10⁻¹² J. Even an extreme-high vacuum (10⁻¹³ mbar) keeps ≈ 10 J of residual-gas rest energy, far above this floor | VERIFIED (arithmetic). Inputs ESTABLISHED (sources under H6). The ranking is a NEW-OBSERVATION: simple, high confidence given the inputs | `vacuum_anatomy.py`. Fig. `h6_vacuum_anatomy.png` |
| 28 | The Newtonian gravitational field energy at Earth's surface, −g²/(8πG) = −5.7·10¹⁰ J/m³, is the biggest number in the *evacuated* cube. It is not a local energy in GR: a freely falling cube sees no uniform field (tidal fields remain) | ESTABLISHED (Newtonian formula; equivalence principle; non-localisability, MTW §20.4 — to verify) | `vacuum_anatomy.py` |
| 29 | The absolute zero-point energy is not fixed by the theory: it depends on the cutoff. Without gravity it is unobservable (only differences act). With gravity it should gravitate, and its observed smallness is unexplained. Illustration only: EM field, non-covariant exp cutoff at the Planck length gives 1.4·10¹¹³ J/m³, ~10¹²² × the dark energy | ESTABLISHED (the cosmological-constant problem; Weinberg, Rev. Mod. Phys. 61, 1 (1989)). The number is an illustration | `vacuum_anatomy_output.txt` |
| 30 | Every π found in this track's formulas comes from a circle or sphere: the solid angle (Weyl volume term, 4πG); the standing-wave round trip (kL = nπ); or ζ(2n) ∝ π^{2n} (Fourier analysis on a circle, physically the thermal circle). No π represents "100%". The cube's Casimir number is not a π-formula: it contains Z₃(2), for which we know no closed form (to verify) | VERIFIED for every formula in this track (bookkeeping). "No other source" is a NEW-OBSERVATION, high confidence for these formulas, not a theorem | "Where π enters" below |

## Experiments

### H1 — Counting the cube's modes (sa1; lead spot checks)
**Question.** Where does π enter when you count the standing light waves in a 1 m PEC cube?

**Method.**
- Derive the mode rules from the field forms and confirm them with an independent Yee-lattice eigenproblem.
- Count the modes exactly with shell counts up to l²+m²+n² = 4·10⁶.
- Fit the heat trace Σ e^{−tx²} and a Gaussian-smoothed staircase.

**Result.** N(k) = Vk³/(3π²) − 3Lk/(2π) + ½, exact apart from lattice-point fluctuations. Those reach ±570 modes at x ≈ 350, so the edge term is visible only after smoothing. The exact identity of claim 2 says the cube's EM modes are ¼ of the full integer lattice, minus the "axis" modes that a PEC box forbids.

**Where π enters.**
- (i) The octant of the sphere: ¼·(4π/3) = π/3 per x³, both polarisations included.
- (ii) The standing-wave condition kL = nπ, which puts 1/π on every power of k.

The edge term carries only (ii), and the corner ½ has no π. Physically, kL = nπ means a mode is a wave that is back in phase after one round trip: 2kL = 2πn, with the two wall reflections each adding π. A mode is a wave that completes whole turns.

**Figures.** `sa1_yee_staircase.png`, `sa1_weyl_residual.png`, `sa1_heat_trace.png`.

### H2 — Thermal light in the cube (sa1; lead independent root-finding)
**Question.** How much light is in the cube at temperature T, and when does its finite size show?

**Method.** Exact Bose–Einstein sums over the exact modes. The expansion of claim 5 was validated against them and is used where direct summation is impossible (≈ 10¹⁶ modes at 20 °C).

**Result.**
- U/(aT⁴V) = 0.99 at 24.27 mK, 0.98 at 16.93 mK, 0.90 at 7.11 mK and 0.50 at 2.56 mK.
- The lowest mode is at 212 MHz, ħω/k_B = 10.2 mK.
- At every temperature people live at, a 1 m cube is "Stefan–Boltzmann exact" to ≤ 10⁻⁶ (claim 7).
- Claim 8: classically each mode carries k_BT; quantum mechanically it carries k_BT − ħω/2 + …. Summed over the cube's modes, the missing ½ħω is the regularised zero-point sum E_Cas. So the cube's high-temperature energy has a constant term −E_Cas, and the total (thermal + zero-point) has none.

**Figures.** `sa1_thermal_ratio.png`, `sa1_casimir_from_thermal.png`.

### H3 — Zero-point energy and Casimir (sa2; lead: independent Ewald, brute force, piston; Fable review)
**(a) Plates.** The finite part is −π²ħc/(720d³) for three cutoff shapes. Only the volume term diverges.

**(b) Cube.**
- **Method.** The regularised EM sum splits exactly into ¼[Σ'_{Z³} − Σ_axes Σ'_{Z}] (same identity as claim 2).
  - The 1D sums give ζ(−1) = −1/12, hence π/16.
  - The 3D sum becomes −Z₃(2)/(16π²) by the Epstein functional equation.
- **Result.** E_fin = +0.0916574270 ħc/L by analytic continuation and by brute-force cutoff sums (two shapes), each coded independently by sa2 and the lead, and again from the thermal side (claim 8).
- **The number is right; its meaning is limited** (claims 14a–b).
  - The positive sign comes from removing the axis modes (claim 11).
  - The finite part sits next to a cutoff-dependent edge term that changes with L and is larger by many orders. So the number alone says nothing about a force on the walls.
  - The error bar on the number is ≤ 10⁻⁸ relative.

**(c) Piston.** This is the clean physical question. Divide a 1 m × 1 m tube with a movable plate:
- all divergences cancel;
- the force is attractive everywhere, going smoothly from the plate law (x ≪ a) to an exponentially small pull (x ≫ a, decay ≈ e^{−2πx/a});
- the closed form matches HJKS 2005 eq. (6) term by term (claim 15);
- the "repulsive cube" survives only as the lone box's missing outer-chamber term −σ.

**(d) SI, L = 1 m.**

| quantity | value |
|---|---|
| E_cube (regularised) | +2.90·10⁻²⁷ J |
| plates, A = 1 m², d = 1 m | E = −4.33·10⁻²⁸ J; pressure −1.30·10⁻²⁷ Pa (attractive) |
| piston at x = 1 m | F = −2.41·10⁻²⁸ N |

**Figures.** `sa2_plates_convergence.png`, `sa2_cube_finite_part.png`, `sa2_cube_convergence.png`, `sa2_piston_force.png`, `sa2_piston_ratio.png`.

### H4 — The ledger with fields (sa3)
**Question.** Does the E3 ledger ("contents + what crossed the walls = 100%") hold for electromagnetic fields?

**Method.**
- 2D TMz Yee scheme, Δ = 1 cm, PEC box 5 m × 3 m, a 1 m × 1 m square "cube".
- A Gaussian beam packet with λ₀ = 0.2 m and 6.9·10⁻⁷ J/m.
- σ = 2 mS/m inside the square, semi-implicit update.

**Result.**
- Field + heat + net outflow balances to 10⁻¹⁴, at every resolution tried.
- 52% of the pulse becomes heat in one pass.
- In the closed box everything ends as heat (99.8% at 400 ns) while field + heat stays at 100.000000000004%.
- The ledger is exact only if the discrete energy, flux and heat are defined the way the scheme itself moves energy. Defined naively, energy appears from nothing at the percent level, the field version of E2's lesson.

**Figures.** `sa3_ledger.png`, `sa3_residuals.png`, `sa3_oven_courant.png`.

### H5 — The cube in an expanding universe (sa4; lead quadrature)
**Question.** What happens to the energy in a cube that grows with space?

**Method.** Integrate the Friedmann equation (DOP853, rtol 1e-12). Track a comoving cube; compute the pressure work by quadrature; derive the conservation law with sympy.

**Result.** Claims 22–26. The precise version of "100% per cube" is ∇_μT^{μν} = 0: each cube's energy changes only by the work p dV of its own pressure.
- Radiation in a growing cube does positive work and loses energy (redshift).
- Λ has p = −ρc², so the growing cube *gains* Λ-energy at exactly the rate the negative pressure supplies.

There is no global total. Time-translation symmetry ("the same physics at every moment") is what makes energy conserved (Noether), and the expansion breaks it.

**Figures.** `sa4_cube_energy.png`, `sa4_ledger.png`.

### H6 — Anatomy of an "empty" 1 m³ cube on Earth (lead)
Script: `experiments/k2/vacuum_anatomy.py`; figure: `figures/k2/h6_vacuum_anatomy.png`.

| item | energy in 1 m³ | how to remove it | input / source |
|---|---|---|---|
| air, rest energy mc² (1.20 kg) | 1.1·10¹⁷ J | pump | ideal gas, 20 °C, 1 atm |
| gravity: Newtonian field energy −g²/(8πG) | −5.7·10¹⁰ J | not a local energy in GR (vanishes in free fall, up to tidal terms) | g = 9.81 m/s² |
| air, thermal energy | 2.5·10⁵ J | pump. Reopening the pumped cube, the atmosphere pushes air back in and does 72.4 kJ of work (101 kN on each face): the "pull" of a vacuum is the outside air pushing | E3 |
| residual gas in an extreme-high vacuum (10⁻¹³ mbar, N₂), rest energy | ≈ 10 J (2.5·10⁹ molecules) | better pumps | illustrative pressure |
| Earth's magnetic field (50 µT) | 1.0·10⁻³ J | mu-metal / superconducting shield | 25–70 µT (web search; e.g. GFZ / ESA pages) |
| dark matter, 0.4 GeV/cm³ (smooth-halo average, if weakly interacting particles; streams at ~230 km/s) | 6.4·10⁻⁵ J (range 0.3–0.6 GeV/cm³) | **cannot**: passes through walls | Read, J. Phys. G 41, 063101 (2014); de Salas & Widmark, arXiv:2012.11477 (2020; journal reference to verify): local analyses 0.4–0.6, global 0.3–0.5 GeV/cm³ |
| thermal light, walls at 20 °C | 5.6·10⁻⁶ J | cool the walls (otherwise it refills in ~3 ns) | H2 |
| solar neutrinos | ≈ 1.1·10⁻⁷ J (±5%) | **cannot** | ≈ 2.2–2.3% of the Sun's fusion energy leaves as ν (pp chain: 0.59 of 26.73 MeV) → ≈ 31 W/m² at Earth |
| fair-weather electric field (100 V/m) | 4.4·10⁻⁸ J | Faraday cage | 100–150 V/m typical (atmospheric-electricity sources, web search) |
| dark energy (if a cosmological constant) | 5.3·10⁻¹⁰ J | **cannot, even in principle**: the same in every m³ at every time | H5 |
| relic (cosmic) neutrinos, 336 cm⁻³ (inferred from cosmology, not yet directly detected) | ≥ 1.1·10⁻¹² J if Σm_ν ≥ 0.06 eV (massless estimate 2.9·10⁻¹⁴ J) | **cannot** | 112 cm⁻³ per flavour (standard cosmology) |
| microwave background | 4.2·10⁻¹⁴ J | any wall | H2 / H5 |
| cosmic-ray muons at sea level | ~7·10⁻¹⁶ J (order of magnitude) | go deep underground | ~1 cm⁻² min⁻¹, ~4 GeV (PDG-level figures, to verify) |
| thermal light, walls at 10 mK | 7.2·10⁻²⁴ J | colder walls; never zero (third law) | exact mode sum |
| Casimir finite part of the cube | +2.9·10⁻²⁷ J | not a content: a regularisation-defined number (claims 10, 14). The zero-point field itself cannot be removed; walls reshape it | H3 |
| absolute zero-point energy | not fixed by the theory | without gravity a reference level; with gravity unexplained (claim 29) | — |

**What stays, and what is a choice of reference?**
- **Stays in practice:** dark matter (if particles) and neutrinos.
- **Stays in principle:** dark energy (if Λ) and the zero-point fluctuations of the fields.
- **Reference choices:** the absolute zero-point level (away from gravity) and the Newtonian "field energy" of gravity.
- **What is measurable:** zero-point *differences*, i.e. forces such as the piston's (and, in atoms, the Lamb shift).

### Where π enters (synthesis of H1–H5)
| place | formula | which circle |
|---|---|---|
| mode counting, volume term | Vk³/(3π²) = ¼·(4π/3)·(kL/π)³ | sphere of directions (one π) and the standing-wave round trip (π⁻³) |
| mode counting, edge term | −3Lk/(2π) | round trip only |
| Stefan–Boltzmann | a = π²k⁴/(15ħ³c³), via ζ(4) = π⁴/90 | ζ(4): Fourier series on a circle = the imaginary-time (thermal) circle (claim 17) |
| Casimir plates | −π²ħc/(720d³) | the same ζ(4); plates at d ↔ a thermal circle of circumference 2d (claim 16) |
| Casimir cube | π/16 − Z₃(2)/(16π²) | ζ(−1) (round trip) plus a lattice sum with no known π closed form |
| zero-point energy per mode | ½ħω, phase-space area πħ | each mode's phase circle (one Maslov π per cycle; K3) |
| cosmology | H² = (8πG/3)ρ | 4π solid angle of Gauss's law (disappears if G is "rationalised") |

## What failed / refuted
- **REFUTED (as an inference): "the cube's positive zero-point energy pushes its walls apart".** The finite part +0.0917 ħc/L is a correct number but not a force (claim 14a). Whether an isolated ideal cube is pushed apart is ill-defined (14b). The one clean, cutoff-independent force, on a piston, is attractive everywhere (14c).
- **REFUTED (sa3's prediction).** sa3 predicted the naive (unstaggered) flux bias at ≲ 10⁻³; it is 2.8–4.1·10⁻². The post-hoc explanation tan(ωΔt/2)·tan(kΔ/2) per face tracks the Δ² scaling within 2–16%.
- **Small prediction misses.**
  - Lead: T₁% predicted at 25 mK from the edge term alone; exact 24.27 mK. The corner and Casimir terms close the gap.
  - sa4: radiation's correction to the age predicted at 8 Myr; actual 5.55 Myr.
  - sa2: the piston's small-x form was predicted without the constant −σ.
- **Not established.** The exponent of sa1's exponentially small thermal remainder (−40.2 vs the expected −4π² = −39.5) is a fit: SPECULATIVE.
- **Not done.**
  - No 3D FDTD run.
  - No real-metal (plasma-model) or finite-temperature Casimir piston.
  - No exterior modes for the lone cube.
  - No massive neutrinos in the cosmology run.
  - The HJKS equations were compared via the ar5iv HTML rendering, not the PDF.
- **Lead's own slips, fixed and recorded.**
  - Two first-draft verification checks were mis-specified (the sign of σ; the O(λ²) plate correction left unremoved). Both were corrected before any number was quoted; 20/20 checks now pass.
  - A root-finding bracket blew up a brute-force lattice; it was re-run with a sane bracket.
- **The "π = 100%" reading.** No π in the cube represents a fraction or the totality of energy. π enters only as the geometry of circles and spheres (claim 30). The user's "100%" is the ledger, which needs no π.
- **Senior review (Fable, after the first draft).** It found no critical errors, and every key number was confirmed by independent code. Changes made:
  - (1) The cube's Casimir part is no longer called a "real difference" or an irremovable "content" (summary, H6 row and figure category).
  - (2) The old REFUTED claim was split into 14a (REFUTED as an inference), 14b (not supported / ill-defined) and 14c (piston, attractive). The edge term's sign is now stated.
  - (3) The 22 nm metal illustration is labelled SPECULATIVE; "λ < 1.6L" became "λ ≪ L".
  - (4) The HJKS agreement was checked against the paper (ar5iv) and found term by term. Claim 15 moved from NEW-OBSERVATION to ESTABLISHED + VERIFIED.
  - (5) Claim 8 gained its caveats (heat-kernel condition, interior finite part, "up to e^{−4π²τ}", reworded mechanism).
  - (6) The claim 3 citation chain is marked "to verify"; the corner ½ is "probably known".
  - (7) Claim 29 was reworded: the absolute level matters once gravity is included.
  - (8) A vague "same mechanism as K3's sign flip" link was replaced by the explicit sign decomposition of claim 11.
  - (9) Dark-matter caveats added, plus a residual-gas row (≈ 10 J at 10⁻¹³ mbar).
  - (10)–(15) Smaller wording fixes: σ written dimensionally, the plates ↔ blackbody statement given with the pressure and its sign, the Euler partial-fraction origin of claim 17, relic ν "not yet detected", solar ν ±5%, "if Λ" in the summary, and the "two independent routes" wording.

## Connections to other tracks (and to the π idea)
- **K3 (π as a phase).** K3.sa1: every cavity mode is an oscillator whose EBK condition carries one Maslov π per cycle, which gives ½ħω per mode; the ground state encloses area πħ. K2 adds the cube-level consequence:
  - Σ½ħω diverges, but its regularised finite part for a 1 m cube is +0.0917 ħc/L;
  - thermal light shows it as the T⁰ term (claim 8);
  - the cube's sign comes from which modes the walls allow (claim 11). That K3's reflection-phase sign flips (Dirichlet ↔ Neumann) are "the same physics" is only an analogy here (SPECULATIVE).
- **K4 (π as a 100% change).** K4 notes that zero-point and dark energy are E₀ offsets with zero "change capacity". This matches H6: these are the entries that can never be removed and also cannot be *used*, because only differences act.
- **K1 (return or equalise).** The closed FDTD box (claim 20) is a small equalisation experiment: a coherent pulse ends 99.8% as heat in 400 ns, while the ledger stays at 100% to 10⁻¹³. The forms spread; the total does not change.
- **K5 (π ring).** The same vacuum whose differences give the piston force also gives, through its fluctuations, the electron's anomalous moment α/(2π) + … (ESTABLISHED QED; not computed here).
- **The π idea.** The user's three intuitions map as follows:
  - "always 100% per cube" is local conservation, which holds exactly (H4, H5);
  - "something refills the vacuum" is true and is the H6 table, with dark energy literally "the same in every cube at every time";
  - "a circle with no start or end" appears exactly three times: each mode's phase circle (½ħω ↔ area πħ), the round-trip condition kL = nπ, and the thermal circle of circumference ħ/k_BT in imaginary time (claim 17). Real time stays non-cyclic, as the user said.

## Open questions & suggested next experiments
1. **Real walls.** Redo the piston with a plasma-model metal (finite ω_p) at 20 °C. Expected: still attractive, with the thermal term dominating at x ≳ ħc/(k_BT) ≈ 8 µm (to test).
2. **A lone cube with outside modes.** Interior plus exterior of a thin-walled cube via scattering or worldline methods. Is there any sign-definite, cutoff-free statement for a single closed box made of a real material? (Hard; read the literature first.)
3. **3D FDTD ledger** on a 1 m cube with a conducting interior, and a ledger with a *moving* wall (radiation-pressure work as a fourth ledger column).
4. **Where in the cube the energy sits.** The local ⟨T^{μν}(x)⟩ inside the cube: finite in the interior, divergent near faces, edges and corners.
5. **Cosmology with massive neutrinos** (they move from the radiation to the matter column), and a bound, non-expanding cube in the ledger.

## Files
- **Lead (written and run here):**
  - `experiments/k2/verify_k2.py`: independent re-verification, 20 checks → `experiments/k2/verify_output.txt`
  - `experiments/k2/vacuum_anatomy.py` → `experiments/k2/vacuum_anatomy_output.txt`, `figures/k2/h6_vacuum_anatomy.png`
- **sa1 (H1, H2):** `experiments/k2/sa1_modes/modes_thermal.py` (→ `output.txt`); figures `figures/k2/sa1_yee_staircase.png`, `sa1_weyl_residual.png`, `sa1_heat_trace.png`, `sa1_thermal_ratio.png`, `sa1_casimir_from_thermal.png`
- **sa2 (H3):**
  - `experiments/k2/sa2_casimir/casimir_lib.py`, `casimir_plates.py`, `casimir_cube.py`, `casimir_piston.py` (→ `output_casimir_*.txt`)
  - figures `figures/k2/sa2_plates_convergence.png`, `sa2_cube_finite_part.png`, `sa2_cube_convergence.png`, `sa2_piston_force.png`, `sa2_piston_ratio.png`
- **sa3 (H4):** `experiments/k2/sa3_fdtd/fdtd_ledger.py` (→ `output.txt`); figures `figures/k2/sa3_ledger.png`, `sa3_residuals.png`, `sa3_oven_courant.png`
- **sa4 (H5):** `experiments/k2/sa4_cosmo/cosmo_cube.py` (→ `output.txt`); figures `figures/k2/sa4_cube_energy.png`, `sa4_ledger.png`
- **Re-run, from the project root,** with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`:

  | script | run time | reproduced (outputs diffed) |
  |---|---|---|
  | `.venv/bin/python experiments/k2/verify_k2.py` | 1 s | — |
  | `.venv/bin/python experiments/k2/vacuum_anatomy.py` | 2 s | — |
  | `sa4_cosmo/cosmo_cube.py` | 3 s | yes, identical |
  | `sa3_fdtd/fdtd_ledger.py` | 27 s | yes, identical except timing lines |
  | `sa1_modes/modes_thermal.py` | 26 s | yes, identical except timing lines |
  | `sa2_casimir/casimir_plates.py` | 5 s | yes, identical |
  | `sa2_casimir/casimir_cube.py` | 63 s | yes, identical |
  | `sa2_casimir/casimir_piston.py` | 153 s | yes, identical |
