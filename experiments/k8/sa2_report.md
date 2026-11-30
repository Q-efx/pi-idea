# K8.sa2: Part B "inside the cube" (B1 local vacuum energy, B2 moving wall, B3 cosmic ledger)

**Status:** B1 and B2 done; B3 done in a compact form (massive neutrinos plus a fixed "bound" cube).
- Everything was predicted first. The scratchpad entries `[K8.sa2]` are timed 19:21 (B1, B2), 20:22 (B3) and 20:23 (B3 extra).
- Units: inside formulas ħ = c = 1 and Heaviside–Lorentz units, so the energy density is ½(E² + B²). Densities are given in ħc/L⁴, with L the cube side.
- Notation: u_E = ½ε₀⟨E²⟩, u_B = ⟨B²⟩/2μ₀ and T⁰⁰ = u_E + u_B, all renormalised (free space = 0).

## Plain-language summary (for the user)

**Is the cube's vacuum energy the same everywhere? No.**
- Measured against empty, unbounded space, the zero-point energy inside a perfectly conducting 1 m cube is *less than zero* at every point, and different at every point.
- At the centre it is −8.5·10⁻²⁷ J/m³. Near the middle of a face it is about 1.8 times that. Towards the edges it falls without limit, as 1/(distance)⁴.
- Only 1% of the cube's volume is within 10% of the centre value.
- The electric and magnetic parts are separately much larger than their sum and of opposite sign (electric positive, magnetic negative). Near a flat wall they almost cancel; near an edge they do not.
- The infinities at the walls belong to the idealisation "perfect conductor". A real metal stops following the 1/d⁴ law at distances of tens of nanometres, so do not read them as real infinite energies.

**Where does K2's positive number +0.0917 ħc/L come from, if the density is negative everywhere?**
- Add up the local density with a thin layer δ at the walls left out. You get a huge negative part that depends on δ and sits at the 12 edges, plus exactly K2's +0.0917 (checked to one part in a million, for two different cut shapes).
- The positive sign of the "cube's Casimir energy" is therefore not stored anywhere in particular. It is what remains after the edge part is thrown away.
- "100% per cube" is about the *total* in the ledger, not about how the energy is spread inside.

**A moving wall:**
- When a mirror moves, field energy + work done on the mirror = constant, to 10⁻¹³–10⁻¹⁴. This needs the correct pressure on a *moving* mirror, ½(1 − v²/c²)B². The textbook resting-mirror formula gives errors of order v²/c².
- If the wall moves slowly, each wave keeps its "energy × period" (E/ω): squeeze the box to half and every wave's energy doubles while its period halves.
  - Stopping smoothly leaves that number unchanged to 10⁻¹⁰ or better.
  - Stopping abruptly changes it by roughly v/c.
- If the wall is shaken at twice the lowest wave frequency, the field energy grows exponentially. All of it comes from whatever shakes the wall, and the ledger still closes.
  - The extra energy goes mainly into making the existing waves bluer (shorter ticks), not into making more of them: the classical "number of quanta" stays within a factor of a few while the energy grows ×134.
- In K6's language: a tick (one turn of a wave) gets shorter as the box shrinks, but the number of ticks' worth each wave carries, E·T/h, is what stays fixed.

**Massive neutrinos (B3):**
- They do not really "move between columns". Their rest-mass energy in a comoving cube is constant from the start; what changes is their motion energy, which redshifts away.
- With Planck's convention (neutrinos counted in Ω_m today), the matter–radiation equality moves from K2's z = 3419 to 3404, onto Planck's 3402 ± 26.

## B1: local zero-point energy in a perfectly conducting cube

**Method** (`sa2_cube_lib.py`, `sa2_cube_local.py`)
- Free equal-time correlator: ⟨E_iE_j⟩ = ⟨B_iB_j⟩ = G_ij(r) = (2r_ir_j − δ_ij r²)/(π²r⁶).
- Image rule per wall reflection R: E → −R E(Rx), B → +R B(Rx).
- The reflection group of the box is g x = σ∘x + 2L n, with σ ∈ {±1}³ and n ∈ Z³. Hence
  ⟨E²⟩ = Σ_{g≠e} det σ Tr[G(x − gx)σ] and ⟨B²⟩ = Σ_{g≠e} Tr[G(x − gx)σ].
- **So T⁰⁰ contains only the det σ = +1 classes:** pure translations and the three "edge" (double-reflection) classes. Face (single) and corner (triple) images cancel between E and B.
- Lattice sums use an Ewald split of h = 1/(2π²r²), FT 1/k:
  - real-space kernel e^{−α²r²}/r²;
  - reciprocal kernel ½(k²δ_ij − k_ik_j)erfc(k/2α)/k on k = πm/L;
  - self-term α⁴/(2π²) removed.

**Checks** (all in `sa2_cube_local_output.txt`)

| check | result |
|---|---|
| C1 α-independence (α = 0.6, 0.9, 1.4) | ≤ 4e-15 relative |
| C2 plain truncated image sums at the centre | M = 60: deviations 4e-8, 5e-8 |
| C3 **independent cavity mode sum**: e^{−λω} cutoff, free part 3/(π²λ⁴) removed, λ → 0 (no images at all) | ⟨E²⟩ and ⟨B²⟩ at 3 points agree to ≤ 3.5e-8 (centre 2e-9) |
| C4 plates (box A×A×1) | T⁰⁰ uniform in z to all digits; → −π²/720 with 1/A³ corrections (A = 32: 6.7e-4); u_E(z) matches −π²/1440 + (3/32π²)Σ(z−n)⁻⁴ to 3e-6 |
| C5–C7 near-wall laws | coefficients to ≥ 8 digits (`figures/k8/sa2_cube_asymptotics.png`) |

**Results** (units ħc/L⁴; SI values for L = 1 m, ħc = 3.1615e-26 J·m)

| place | u_E = ½ε₀⟨E²⟩ | u_B = ⟨B²⟩/2μ₀ | T⁰⁰ |
|---|---|---|---|
| centre | +0.724584 | −0.994208 | **−0.269625** (−8.52e-27 J/m³) |
| face centre (z → 0) | +3/(32π²z⁴) + 0.3068 | −3/(32π²z⁴) − 0.7951 | **−0.48830** (finite) |
| edge, distance ρ (along the bisector) | 23/(32π²ρ⁴) | −25/(32π²ρ⁴) | **−1/(16π²ρ⁴)** |
| corner, distance R along the diagonal | 293/(128π²R⁴) | −347/(128π²R⁴) | **−27/(64π²R⁴)** (= three edges) |

- Centre decomposition: T⁰⁰ = −0.104692 (translations, = −Z₃(2)/16π² exactly) − 0.164932 (three edge classes).
- Faces and corner contribute −1.86896 and +0.15017 to the class traces; they enter E² and B² with opposite signs.
- The centre density is 19.7× the plate value −π²/720 for plates one L apart.
- Sign map (13 824-point grid over one octant): T⁰⁰ < 0 everywhere, least negative at the centre.
  - u_E > 0 and u_B < 0 at every grid point.
  - Fraction of the volume within 10% of the centre value: 0.009; within a factor 2: 0.178.
- Edge coefficient: −1/16 per π²ρ⁴ equals the Deutsch–Candelas perfectly conducting wedge coefficient f(α)/720 with f = (π²/α² + 11)(π²/α² − 1) at α = π/2 (f = 45).
  - The formula was read as quoted in Fulling et al. (below).
  - The flat wall (α = π) gives 0, consistent with T⁰⁰ being finite at a face.
- Illustration (SPECULATIVE, perfect-conductor law only): at 1 mm from an edge T⁰⁰ ≈ −2.0e-16 J/m³; at 1 µm, −2.0e-4 J/m³. Real metals cut this off near the plasma length (tens of nm; K2 used c/ω_p ≈ 22 nm).

**Relation to K2's global +0.0916574 ħc/L** (`sa2_cube_integral.py`)

- *Derivation (posted as prediction P8 before computing).* Integrate an edge class over its cross-section. Unfolding the image sum turns this into an integral over the whole plane (factor ¼ × length along the edge).
  - **n∥ = 0** (the edge's own images): integrand −1/(π²u⁴). The integral is scale-free, so this is a pure divergence with no finite part.
  - **n∥ ≠ 0** (images displaced along the edge): ∫d²u = 1/(πa²) with a = 2L|n∥|. Summed: π/(12L²); × L/4 × 3 classes = **+π/16**.
  - The translations give the uniform **−Z₃(2)/16π²**. Together this is K2's E = π/16 − Z₃(2)/16π².
  - For the slab cut [δ, L−δ]³:
    E(δ) = −3(π−2)/(32π²)·L/δ² + 3(π−2)/(16π²)·1/δ + E_K2 + O(δ).
    The 1/δ term is the shortening of each edge by 2δ at the corners.
- *Numerics.* Graded tensor Gauss–Legendre on the edge-class function; node count changes the result by ≤ 1e-15 relative. A direct 3D quadrature of the full T⁰⁰ agrees with the class decomposition to 6e-16.
  - 14 values of δ from 0.1 to 0.0011, two cut shapes (uniform slab; anisotropic δ, δ, 2δ).
  - Free 6-term fit: A = −0.0108438299 (predicted −0.0108438299); C = 0.091665 (uniform) and 0.091682 (anisotropic).
  - After subtracting the exactly known edge self-image part, the remainder goes to zero linearly in δ (slope −0.304 and −0.405). Polynomial fits of the remainder give offsets 4e-8 (uniform) and 2e-7 (anisotropic), i.e. **finite part = +0.0916574 to ~1e-6 relative, for both cut shapes**. Figure `sa2_cube_integral.png`.
- *Imaginary-time splitting instead of a spatial cut.* This is exactly K2's e^{−λω} cutoff, since the mode sum and the time-split image sum are Poisson duals. The same decomposition then gives K2's entire series analytically:
  - free image → volume term 3L³/(π²λ⁴);
  - edge self-images → ∫d²u[−1/(π²(u²+λ²)²)] = −1/(πλ²) per class → −3L/(4πλ²);
  - face and corner classes cancel between E and B at every λ → no surface or corner term (K2 claim 12, now with a structural reason);
  - finite part as above.
- **What differs between the local and the global pictures:** only the divergent bookkeeping.

  | | spatial layer δ | frequency cutoff λ (K2) |
  |---|---|---|
  | volume term | none (renormalised pointwise) | 3L³/π²λ⁴ |
  | edge term | −3(π−2)L/(32π²δ²) | −3L/(4πλ²) |
  | other divergence | +3(π−2)/(16π²δ), cut-shape-dependent | no 1/λ term |
  | finite part | **identical** | **identical** |

**Plain answer.** Not the same everywhere: negative everywhere, two to infinitely many times the centre value away from the centre, and divergent only at edges (corners are just three edges meeting). The global finite part is not "the energy of the cube" in any local sense. It is a remainder after discarding a much larger, cutoff-dependent negative edge energy; for a real metal that edge energy is finite but dominant (K2 claim 14a).

## B2: a ledger with a moving wall, and what stays fixed

**Set-up.** 1D cavity, A_tt = A_xx (c = 1), A(t,0) = A(t,L(t)) = 0, E = ½∫(A_t² + A_x²)dx. The wall rests at L₀ = 1 for t ≤ 0.

**Exact method** (`sa2_moving_lib.py`)
- A = F(R(t+x)) − F(R(t−x)) with F 2-periodic and Moore's relation R(t+L) = R(t−L) + 2.
- R is computed by tracing each light ray back to the static past: solve t_r + L(t_r) = u, set u → t_r − L(t_r), add 2 to R per reflection.
- R′ is the product of Doppler factors (1 − v)/(1 + v) (from differentiating Moore's relation).
- With g = F′(R)R′: E(t) = ∫_{t−L}^{t+L} g² du and A_x(L) = g(t+L) + g(t−L).
- Implemented in numpy and in a numba kernel; the two agree to 9e-12 in R at u ≈ 120 (the double-precision floor after ~60 reflections).
- Checks: the Moore relation holds to 3e-14; R′ matches finite differences to 1e-9.
- **Independent formulation** (`sa2_moving_wall_modes.py`): instantaneous-mode Hamilton equations derived from the Lagrangian,
  H = ½Σ(p² + ω²q²) − (L̇/L) p·Gq, with G_kn = (−1)^{k+n}2kn/(k² − n²) antisymmetric.
  - The truncated system converges to the exact solution as 1/N: at N = 128, E agrees to 1.5e-5 and E₁/ω₁ to 2.8e-6, halving per doubling of N.
  - The slowness is physics: A_t = −vA_x ≠ 0 at the moving wall, so A_t is not in the span of the instantaneous Dirichlet modes.

**Force on a moving mirror (derived).**
- From dE/dt = [A_xA_t]_wall + v·u(L) with A_t = −vA_x at the wall:
  **F = ½(1 − v²/c²)(∂ₓA)²** (equivalently T^xx − vT^{0x}).
- In terms of the incoming wave this is F = 2g_in²(1−v)/(1+v), which is exactly the pressure in the mirror's rest frame (checked to 1e-13).

**Ledger closure** (`sa2_moving_wall.py`)

| run | E + W − E₀ (relative) |
|---|---|
| C² compression L → L/2, v ≤ 0.05c | **1.1e-13** |
| sudden (C⁰) start/stop | **1.2e-14** |
| same C² run, static formula ½(∂ₓA)² | 1.5e-3 (= O(v²)) |
| same C² run, energy density u(wall) | 3.0e-3 (= O(v²)) |
| parametric run, t ≤ 120 | 2.0e-11 of E₀ = 1.9e-12 of max E |

The parametric residual is limited by the precision of R after ~60 reflections, and the quadrature refinement there is 5e-13.

**Adiabatic invariant** (`sa2_adiabatic_scan.py`, initial mode 1, L: 1 → ½)
- E·L is constant.
- E₁/ω₁ wobbles while the wall moves with amplitude **0.159·v/c**, the same for all four ramp shapes (slope 1.01–1.03). The coefficient is close to 1/2π (empirical, not derived). The wobble disappears when the wall stops.
- The permanent change after the stop, measured at two later times that agree:

  | ramp | permanent change of E₁/ω₁ |
  |---|---|
  | C⁰ (sudden) | ∝ v^1.13 |
  | C¹ | ∝ v^2.15 |
  | C² | ∝ v^2.89 |
  | C^∞ (exp(−1/τ) blend) | faster than any power: 1.7e-5, 1.1e-6, 1.3e-10 at v = 0.1, 0.05, 0.02c, then the 1e-12 rounding floor of runs with T up to 1000 L₀/c |

- Energy leaking out of mode 1 after a C^∞ ramp: ≤ 1e-12.
- In Part 1 (three modes excited, C², v = 0.05): each E_n doubled (×1.99989, ×2.00024, ×2.00075). The per-mode E/ω wobbled by up to 2.5%, 4%, 15% during the motion and ended within 6e-5, 1.2e-4, 3.8e-4.

**Parametric pumping** (L = 1 ± ε sin Ωt, Ω = 2ω₁ = 2π, ε = 0.005, v_max = 0.0314c, initial mode 1)
- **Late growth:** ln E rises at 1.9995 εω₁ on t = 120–200 (E ×134 at t = 200). Prediction: ln[(1+v)/(1−v)]/(2L₀/c) = 2.0007 εω₁, i.e. one Doppler factor per round trip. The maximum R′ grows at exactly 2.0007 εω₁.
- **Early behaviour depends on the pump phase:**
  - "+ε" (wall first moves outward, in phase with mode 1's pressure): E first *falls*. The initial slope is −0.0147 vs −εω₁ = −0.0157; the minimum is 0.866 at t ≈ 17.
  - "−ε": E rises at once (+0.0167) and ends ×32.6 at t = 120.
- **Pulses:** the energy collects into two pulses moving between the walls, of width ∝ 1/R′_max (≈ 2e-3 at t = 200). Modes n ≤ 41 hold only 53% of E at t = 120.
- **Total action** Σ_n E_n/ω_n (classical number of quanta × ħ; sine transform with 8191 modes; Parseval holds to 1e-6):
  - "+ε": drops to ×0.410 and stays (×0.406 and ×0.405 at t = 160 and 200) while E grows ×134;
  - "−ε": grows roughly linearly (×1.57, 2.27, 3.02, 3.78 at t = 30, 60, 90, 120) while E grows ×33.
  - So the exponential energy gain is mainly Doppler blue-shifting of existing quanta. This is a classical field; photon creation from vacuum is not modelled.
- **Even modes:** ≤ 3e-3 of E between round trips, and exactly zero (4e-20) at t = 2kL₀/c. Observed, not explained.

**Link to K6 (tick = h/E).**
- For slow motion the invariant is E_n·T_n = 2π E_n/ω_n, i.e. the number of quanta N = E/(ħω), not E and not T.
- Halving the box halves every period (a tick of mode n is T_n = 2L/(nc)) and doubles every quantum's energy ħω_n, so each quantum's tick h/(ħω_n) halves with it. The count of ticks' worth, N, does not change.
- Abrupt or resonant motion changes N. Resonant shaking mostly makes each quantum's tick shorter (higher frequency) rather than creating many more quanta.

## B3: cosmic ledger with massive neutrinos, and a fixed (bound) cube (`sa2_cosmo_nu.py`)

**Inputs** (as K2; listed under "to verify" where not established)
- K2's H₀, Ω_m, T_CMB, N_eff.
- Neutrino masses 0, 0.0086 and 0.0501 eV (minimal normal ordering from Δm² values).
- Fermi–Dirac relics with kT_ν0 = 1.683e-4 eV (T_ν0 = (4/11)^{1/3}(N_eff/3)^{1/4}T_CMB = 1.953 K); 113.3 ν + ν̄ per cm³ per species.
- Ω_ν,massive = 1.390e-3, vs Σm/(93.14 eV·h²) = 1.387e-3.

**Results**

| item | value |
|---|---|
| w = p/ρc² of the massive states | 1/3 → 0; w = 1/6 at z = 15.1 (0.0086 eV) and z = 92.9 (0.0501 eV) |
| rest-mass share today | 0.9975 and 0.99993 |
| comoving cube (1 m³ today), all ν today | 1.076e-12 J, 99.06% rest mass |
| comoving cube, cold matter / photons / Λ today | 2.405e-10 J / 4.17e-14 J / 5.25e-10 J |

- The ν rest-mass energy in a comoving cube is **constant** (≤ 7e-16 relative). The "move from the radiation to the matter column" is the motion energy redshifting away through p dV work; the rest-mass part was there all along.
- **Ledgers:**
  - comoving: ΔE + ∫p dV = 0 to ≤ 1.7e-15 per species, from a = 1e-6 to 10;
  - fixed (bound) 1 m³: ΔE + ∫3H(ρc² + p)V dt = 0 to ≤ 6e-16 for cold matter (if unbound), photons, neutrinos and Λ. The outflow is the enthalpy carried out through the walls by the Hubble flow. For Λ, ρ + p = 0, so nothing flows and the content stays 5.25e-10 J.
  - These are the same continuity identity in two bookkeepings; a truly bound object keeps its matter, so that entry has no outflow.
- **Age and equality:**
  - This code reproduces K2 (13.7907 Gyr, z_eq = 3419.3).
  - (A) Ω_cb = 0.315 plus ν on top: age 13.7747 Gyr (−16.0 Myr), z_eq = 3419.1.
  - (B) Ω_m,total = 0.315 including massive ν today: age 13.7918 Gyr (+1.1 Myr), **z_eq = 3404.0**. This matches Planck's 3402 ± 26 and supports K2's guess "plausibly their massive ν" (K2 claim 23), *if* Planck's Ω_m includes the massive ν (to verify).

## Claims ledger

| # | claim | status | evidence |
|---|---|---|---|
| 1 | Cavity correlators = image sums with E-sign det σ, B-sign +1; T⁰⁰ gets only translations + edge classes; face and corner images cancel between E and B | derived + **VERIFIED** (independent mode sum ≤ 3.5e-8). Global analogue ESTABLISHED: face/vertex terms of the EM mode density cancel between TE and TM (arXiv:quant-ph/0508136, read on ar5iv) | `sa2_cube_local.py` C3 |
| 2 | Centre: u_E = +0.724584, u_B = −0.994208, T⁰⁰ = −0.269625 ħc/L⁴ (−8.52e-27 J/m³ at 1 m) | **VERIFIED** (Ewald 4e-15, brute force 5e-8, mode sum 2e-9). Novelty not claimed (a local box stress tensor may exist in Hacyan et al.; to verify) | output |
| 3 | T⁰⁰ < 0 everywhere inside, least negative at the centre; face-centre limit −0.48830; only 0.9% of the volume within 10% of the centre value | **VERIFIED** (13 824-point grid; limit to 1e-7) | output, `sa2_cube_energy_map.png` |
| 4 | u_E > 0, u_B < 0 everywhere inside; each larger than \|T⁰⁰\| | **VERIFIED** (grid) | output |
| 5 | Face: ε₀⟨E²⟩/2 → +3ħc/(32π²z⁴), ⟨B²⟩/2μ₀ → −3ħc/(32π²z⁴), T⁰⁰ finite | **VERIFIED**; leading law ESTABLISHED (single perfect mirror; textbook source to verify) | `sa2_cube_asymptotics.png` |
| 6 | Edge: T⁰⁰ → −ħc/(16π²ρ⁴) | **VERIFIED** + ESTABLISHED: Deutsch & Candelas, PRD 20, 3063 (1979), f(π/2)/720 = 1/16, as quoted in Fulling et al. arXiv:1212.6249 (sign fixed by our mode-sum check) | output C6 |
| 7 | Corner: no extra T⁰⁰ divergence; along the diagonal T⁰⁰ → −27ħc/(64π²R⁴), u_E → 293/(128π²R⁴), u_B → −347/(128π²R⁴) | **VERIFIED**; NEW-OBSERVATION (elementary, probably known) | output C7 |
| 8 | Plate limit: uniform −π²ħc/(720d⁴) | ESTABLISHED (Brown & Maclay 1969, as in K2) + **VERIFIED** (1/A³ convergence) | output C4 |
| 9 | ∫ over [δ, L−δ]³: E = −3(π−2)L/(32π²δ²) + 3(π−2)/(16π²δ) + 0.0916574 ħc/L + O(δ); finite part = K2's to ~1e-6 for two cut shapes | **VERIFIED**; NEW-OBSERVATION (medium confidence it is unstated; to verify) | `sa2_cube_integral.py`, `sa2_cube_integral.png` |
| 10 | K2's finite part decomposes as −Z₃(2)/16π² (uniform translation images) + π/16 (edge images displaced along their edge) | derived + **VERIFIED** (claim 9). Refines K2 claim 11 ("1D/axis modes") into a local statement | report text |
| 11 | With imaginary-time splitting the same decomposition reproduces K2's full series 3L³/π²λ⁴ − 3L/4πλ² + E_fin, with no surface or corner term for a structural reason | **VERIFIED** analytically; coefficients equal K2's numerically verified ones (K2 claim 12) | report text |
| 12 | The positive global finite part coexists with a negative density everywhere: its sign is set by discarding the negative edge self-image energy | follows from 3 + 9 (interpretation) | — |
| 13 | Exact moving-mirror solution by characteristics / Moore's function with Doppler-product R′ | ESTABLISHED (Moore, J. Math. Phys. 11, 2679 (1970)) + **VERIFIED** (3e-14; mode-ODE cross-check → 1/N) | `sa2_moving_lib.py`, `sa2_moving_wall_modes.py` |
| 14 | Force on a moving perfect mirror F = ½(1−v²/c²)(∂ₓA)² = rest-frame pressure | derived + **VERIFIED** (ledger 1e-13/1e-14; rest-frame identity 1e-13); substance ESTABLISHED (momentum flux T^xx − vT^{0x}; textbook source to verify) | output Part 1 |
| 15 | Naive pressures (½(∂ₓA)², u at the wall) break the ledger at O(v²/c²) | **VERIFIED** (1.5e-3, 3.0e-3 at v = 0.05c) | `sa2_moving_wall_ledger.png` |
| 16 | E/ω per mode: reversible wobble 0.159·v/c while moving; permanent change ∝ v¹, v², v³ for C⁰, C¹, C² ramps; faster than any power for C^∞ | **VERIFIED**; scaling ESTABLISHED in kind (adiabatic invariance; e.g. Landau & Lifshitz, Mechanics §51, to verify); the 1/2π-like coefficient is a NEW-OBSERVATION (empirical, not derived) | `sa2_adiabatic_scan.py`, `sa2_adiabatic_scaling.png` |
| 17 | Parametric Ω = 2ω₁: late growth rate = ln[(1+v)/(1−v)] per round trip (1.9995 vs 2.0007 εω₁); early slope ±εω₁ set by the pump phase; energy in narrowing pulses | **VERIFIED**; ESTABLISHED in kind (Dodonov review arXiv:quant-ph/0106081, read on ar5iv: exponential growth, an initial decrease possible when Ė(0) < 0, sharp peaks narrowing while moving between the walls) | output Part 3 |
| 18 | The classical total action Σ E_n/ω_n stays within ×0.4–×4 while E grows ×33–×134: the gain is blue-shift, not multiplication of quanta | **VERIFIED**; NEW-OBSERVATION (classical; not compared with the quantum vacuum photon number, which grows ∝ τ² in Dodonov's review) | output Part 3 |
| 19 | Even modes vanish exactly at t = 2kL₀/c in the parametric run (≤ 3e-3 of E in between) | **VERIFIED** (observed); unexplained | output Part 3 |
| 20 | Tick link: for slow motion E·T (number of quanta) is fixed while the tick 2π/ω scales with L | ESTABLISHED (Ehrenfest adiabatic hypothesis) + **VERIFIED** here (claim 16) | — |
| 21 | Massive ν: w = 1/6 at z = 15 and 93; rest-mass share today ≥ 0.9975; comoving rest-mass energy constant; all ν in 1 m³ today 1.08e-12 J | **VERIFIED** (masses and T_ν convention to verify) | `sa2_cosmo_nu.py`, `sa2_cosmic_ledger.png` |
| 22 | Comoving and fixed-cube ledgers close to ≤ 2e-15 with massive ν; Λ constant in a fixed cube | **VERIFIED**; ESTABLISHED (continuity equation) | output |
| 23 | Counting massive ν inside Ω_m = 0.315 moves z_eq 3419 → 3404 (Planck 3402 ± 26) | **VERIFIED** (arithmetic); supports K2 claim 23's guess, conditional on Planck's convention (to verify) | output |

## Predictions vs outcomes

**Mine** (scratchpad 19:21, 20:22, 20:23)

| # | prediction | outcome |
|---|---|---|
| P1 | centre T⁰⁰ = −0.27 ± 0.05 | −0.2696. **HELD** |
| P2 | centre u_E ≈ +0.6, u_B ≈ −0.9 | +0.725, −0.994. Signs **HELD**, sizes 20% / 10% off |
| P3 | T⁰⁰ < 0 everywhere; face centre ≈ −0.5 | −0.4883. **HELD** |
| P4 | face ±3/(32π²z⁴) | **HELD** |
| P5 | edge −1/(16π²ρ⁴) = Deutsch–Candelas | **HELD** |
| P6 | corner: no new divergence; −27/(64π²R⁴) | **HELD** |
| P7 | plates −π²/720 | **HELD** |
| P8 | finite remainder = +0.0916574 exactly, with A = −3(π−2)/32π² and B = 3(π−2)/16π² | **HELD** (A to 1e-10, C to ~1e-6) |
| Q1 | ledger ≤ 1e-13; naive pressures fail at O(v²) | **HELD** |
| Q2 | wobble ∝ v; permanent ∝ v¹, v², v³, exponentially small for C^∞ | **HELD** (C^∞: faster than any power; the ψ-blend is not analytic) |
| Q3 | ledger closes; late rate ln[(1+v)/(1−v)]/(2L₀) | **HELD** |
| Q3 | initial rate ≈ +εω₁ | **FAILED in sign** for my chosen phase (−εω₁): the sign is set by the pump phase, which I had not considered |
| Q3 | "only odd modes excited" | **FAILED** (even modes ≤ 3e-3 between round trips) |
| R1 | w = 1/6 at z ≈ 80 ± 30 | 92.9. **HELD** |
| R2 | ledger ≤ 1e-11 | ≤ 1.7e-15. **HELD** |
| R3 | E_ν ≈ 1.1e-12 J, > 98% rest mass | 1.076e-12 J, 99.06%. **HELD** |
| R4 | age −10…−30 Myr (convention A) | −16.0 Myr. **HELD** |
| R5 | fixed cube closes, Λ constant | **HELD** |
| R6 | (B) z_eq ≈ 3404 ± 5; (A) ≈ 3419 | 3404.0 and 3419.1. **HELD** |

**The lead's predictions** (scratchpad [K8] START) that my results test, independently:

| prediction | outcome |
|---|---|
| P-B1 "centre −(0.02…0.10) ħc/L⁴" | actual −0.270, outside the range (sign right) |
| P-B1 edge −1/(16π²ρ⁴) | held |
| P-B1 "finite remainder ≠ +0.0917 and NEGATIVE" | **refuted**: the remainder equals +0.0916574 for two cut shapes |
| P-B2 ledger ≤ 1e-10 | held (1e-13 to 1e-14) |
| P-B2 sudden start ~v/c, smooth C² ≤ (v/c)² | held (C² ∝ v³) |
| P-B2 exponential growth with sharpening packets | held |

## What failed or went wrong (process)

- **First moving-wall run killed at 10 min.** Per-time evaluation of Moore chains up to depth ~700 in numpy was too slow, and the piped output was buffered, so I saw nothing. Fixed by vectorising over all times, skipping the trivial static reflections analytically, adding a numba kernel (checked against numpy) and splitting the script.
- **Parametric numerics, first version.** I had estimated the pulse width as ~2/E; it is ~1/R′_max (4× narrower at t = 200). The ledger was then off by 12% and the quadrature by 2%. Fixed by running the ledger to t = 120 with panels that shrink like the pulses (refinement now 5e-13), computing late energies on a fine uniform grid (6e4 vs 3e4 points: 1e-10), and confirming the width directly.
- **T⁰⁰ as (E² + B²)/2 lost precision at z = 1e-4** (cancellation of 1e15-sized terms). T⁰⁰ is now summed from the det σ = +1 classes only.
- **"Even modes vanish".** The first sine-transform samples sat at whole round trips, where even modes happen to vanish exactly. Independent GL projections at other times show ~1e-4–3e-3 of E in even modes; the claim was corrected.
- **Slope fit polluted by the rounding floor.** In the adiabatic scan the C^∞ slope was meaningless (0.86); points are now accepted only if two after-stop measurements agree to 5%.
- **The longest adiabatic runs** (T up to 1000 L₀/c, ~700 reflections) have a rounding floor ~1e-12 in E/ω.

## Literature (verification level)

**Bibliographic data confirmed by search; content as stated:**
- G. T. Moore, J. Math. Phys. 11, 2679 (1970), doi 10.1063/1.1665432: bibliographic data and abstract seen; full text not read.
- C. M. Wilson et al., Nature 479, 376 (2011), doi 10.1038/nature10561, arXiv:1105.4714: dynamical Casimir effect observed in a superconducting circuit (SQUID-modulated line); abstract-level only.
- D. Deutsch & P. Candelas, Phys. Rev. D 20, 3063 (1979): bibliographic data via Inspire. The wedge formula T^ν_μ = f(α)/(720π²r⁴) diag(1,1,−3,1) with f = (π²/α²+11)(π²/α²−1) is read as quoted in S. A. Fulling et al., arXiv:1212.6249 (ar5iv); the original was not read. The sign convention depends on the metric; ours is fixed by our own mode sum.
- V. V. Dodonov, review arXiv:quant-ph/0106081 (read on ar5iv): in the resonant 1D cavity the energy grows exponentially, can first decrease if Ė(0) < 0, and concentrates in sharp peaks that narrow while moving between the boundaries; the vacuum photon number at p = 2 grows ∝ τ². Dodonov & Klimov, PRA 53, 2664 (1996): abstract seen.
- R. Jáuregui, C. Villarreal, S. Hacyan, arXiv:quant-ph/0508136 (ar5iv): face and vertex contributions cancel between TE and TM. Its reference list gives W. Lukosz, Physica 56, 109 (1971) and S. Hacyan, R. Jáuregui, C. Villarreal, PRA 47, 4204 (1993) (image-charge interpretation). Whether Hacyan et al. computed the local box stress tensor: **to verify**.

**To verify:**
- Brown & Maclay, Phys. Rev. 184, 1272 (1969) (cited as in K2).
- C. K. Law, PRA 49, 433 (1994) (effective Hamiltonian; my derivation is independent).
- Landau & Lifshitz, Mechanics, adiabatic invariants (§49–51).
- Neutrino Δm² values; Ω_ν h² = Σm/93.14 eV.
- The T_ν convention versus CLASS.
- Whether Planck's Ω_m includes the massive ν.

## Deferrals

- **2D/3D moving walls.** Deferred: the 1D exact route already answers the questions (closure, invariants, resonance), and a 3D moving-boundary scheme with a machine-precision ledger is a separate project. Expected differences: a non-equidistant spectrum (no cascade at Ω = 2ω₁), and polarisation-dependent mirror pressure.
- **Moving-boundary FDTD.** Not built. The Moore route is exact, and the instantaneous-mode ODEs serve as the independent check.
- **Quantum (vacuum) dynamical Casimir photon numbers.** Not computed; classical fields only.
- **Real-metal cut-off of the edge divergence.** K7's territory (Lifshitz), not done.
- **B3: no clustering of massive ν** in bound structures, and no GR treatment of a bound region beyond the Newtonian small-cube limit (HL/c ~ 1e-26).

## Re-run (from the project root)

Prefix every command with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`. All runs are deterministic.

| command | run time | output |
|---|---|---|
| `.venv/bin/python experiments/k8/sa2_cube_local.py` | 27–38 s | `sa2_cube_local_output.txt`, `sa2_cube_linecuts.csv`, `sa2_cube_slice.csv` |
| `.venv/bin/python experiments/k8/sa2_cube_integral.py` | 136 s | `sa2_cube_integral_output.txt`, `sa2_cube_integral.csv` |
| `.venv/bin/python experiments/k8/sa2_moving_wall.py` | 117 s | `sa2_moving_wall_output.txt`, `sa2_moving_wall_slow.csv`, `sa2_moving_wall_parametric.csv` |
| `.venv/bin/python experiments/k8/sa2_adiabatic_scan.py` | 31 s | `sa2_adiabatic_scan_output.txt`, `sa2_adiabatic_scan.csv` |
| `.venv/bin/python experiments/k8/sa2_moving_wall_modes.py` | 5 s | `sa2_moving_wall_modes_output.txt` |
| `.venv/bin/python experiments/k8/sa2_cosmo_nu.py` | 15 s | `sa2_cosmo_nu_output.txt`, `sa2_cosmo_nu.csv` |

The libraries are `sa2_cube_lib.py` and `sa2_moving_lib.py` (numba kernel cached in `__pycache__`, git-ignored).

## Figures (all looked at)

- `figures/k8/sa2_cube_energy_map.png` (required). Slice z = L/2 of u_E, u_B (symlog) and −T⁰⁰ (log); line cuts towards a face centre, an edge midpoint and a corner.
- `figures/k8/sa2_cube_asymptotics.png`: π²d⁴ × density against the predicted coefficients.
- `figures/k8/sa2_cube_integral.png`: E(δ) and the remainder → K2's +0.0916574.
- `figures/k8/sa2_moving_wall_ledger.png` (required). Top: slow C² compression (E, W, E + W; E_n; E_n/ω_n; ledger residual for three pressure laws). Bottom: resonant shaking (E, W, E + W with the opposite phase; mode energies; E_n/ω_n and total action; residual).
- `figures/k8/sa2_adiabatic_scaling.png`: permanent change and wobble of E₁/ω₁ against v/c for four ramp shapes.
- `figures/k8/sa2_cosmic_ledger.png`: w_ν and rest-mass share; comoving-cube energies; ledger residuals.
