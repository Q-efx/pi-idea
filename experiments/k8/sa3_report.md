# K8.sa3: Part C, speed limits in open and driven systems (C1, C2, C3)

Subagent sa3 of session K8, 2026-11-30, about 19:12 to 20:10 CET. Units: ħ = 1 in all code, so E·t is a phase in radians.

I follow the honesty rules of `research/00_PROGRAM.md` §3. Predictions were posted to the scratchpad before any code ran: `[K8.sa3] 19:18 START` and `[K8.sa3] 19:51 MILESTONE` (HEOM prediction). I read the lead's K8 START entry only after posting mine.

## Plain-language summary

1. **A clever drive cannot beat the π law, if you count the right thing.** The law is "(energy spread) × (time) ≥ h/4", applied moment by moment. In 4,120 random drives and an optimiser that tried hard, no time-dependent drive made a 50%, 90%, 99% or 99.9% change with less accumulated energy spread than the bound allows. For a 100% change the bound is πħ/2. The same holds if you cap the field strength, i.e. the gap between the highest and lowest energy level: the best you can do is a constant field, exactly K4's static price.
2. **The other law, counted with mean energy, does fail under driving.** You can keep the mean energy above the lowest level tiny and still flip the state arbitrarily fast. A strong field leans just ahead of the state and drags it round. That field has a huge energy spread, so law 1 still holds exactly. This construction is published (Hörnedal & Sönnerborn 2023); I reproduced it.
3. **Memory can bring back the exact 100% point that noise destroys.** Take a qubit in a "cavity-like" bath with a memory. If it starts excited and is coupled strongly enough compared with how fast the bath forgets (g > λ/2, with λ the bath's half-width), it becomes exactly 100% different from its start at isolated moments: its energy has gone completely into the bath. A memoryless bath never does this.
   - This works only for that one start, at exact resonance, and with the idealised (rotating-wave) coupling.
   - With the full coupling a residue of about ¾(g/ω₀)² remains; a second, independent solver (HEOM) confirms this.
4. **It never beats the speed limit of the whole (qubit + bath).** The first 100% moment comes later than the price πħ/(2g) set by the total energy spread, by a factor (1 + (2/π)·arcsin x)/√(1−x²) with x = λ/2g. The more memory, the closer to the price.
5. **The famous "non-Markovian speed-up" (Deffner & Lutz 2013) is a statement about a bound on the qubit alone.** That bound becomes loose once energy flows back from the bath. The qubit does not become faster than physics allows.
6. **Levitin & Toffoli's family.** When the two energy measures differ, the combined bound max(MT, ML) can be approached as closely as you like, but never reached. I rebuilt their families exactly and confirmed this. Two of their printed expansions need small corrections (details below).
7. **Turning a spin.** A spin-j "cat" (all-up plus all-down) becomes 100% different after a turn of only π/(2j); for j = 50 that is 1.8°. An ordinary (coherent) spin needs a half turn (180°) whatever its size. The price is a spread of angular momentum: (angle) × (angular-momentum spread) ≥ h/4.
   - This is the same law as for energy and time.
   - It is the same quantity that sets the Heisenberg limit of precision measurement: the cat is a GHZ state of 2j spin-½.

## C1-drive: time-dependent Hamiltonians (`sa3_drive.py`)

**What is held fixed matters.** I tested four versions, and they behave differently:

| held fixed | bound tested | result |
|---|---|---|
| instantaneous energy spread σ_E(t) (in the instantaneous state and H(t)) | Anandan–Aharonov form of MT: ∫σ_E dt ≥ arccos√F | never violated; saturated by every geodesic drive |
| eigenvalue spread E_max(t) − E_min(t) ≤ Ω ("field strength") | t⊥ ≥ π/Ω (from σ_E ≤ Ω/2) | never beaten; the best drive is the constant one |
| Carlini et al.'s tr(H̃²)/2 = ω² | t⊥ ≥ π/(2ω) (σ_E ≤ ω) | never beaten |
| mean energy above the instantaneous ground ⟨H(t)⟩ − E₀(t) | naive driven ML: ∫(⟨H⟩ − E₀)dt ≥ α(F) | **fails**: arbitrarily small with a tilted co-rotating field |

**A. Random drives, piecewise constant.**
- *Set-up.* Exact evolution inside each segment, where σ_E and ⟨H⟩ − E₀ are constant. d = 2, 3, 4, 6; M = 1, 4, 16, 64 segments of GUE Hamiltonians; 250 drives per (d, M), 4,000 in total.
- *MT, at the first passage of F\**. 0 violations. The minimum ratio ∫σ dt / arccos√F\* is:

  | F\* | min ratio | median |
  |---|---|---|
  | 0.5 | 1.0000002 | 1.10 |
  | 0.1 | 1.0000009 | 1.95 |
  | 0.01 | 1.000004 | 3.99 |
  | 0.001 | 1.000013 | 6.22 |

- *MT, every time step* (all 4,000 drives). min(∫σ dt − L) = −1.9e-15, where L is the Fubini–Study angle computed as atan2(‖ψ − Aψ₀‖, |A|). A first version used arccos√F and gave −6e-8; that is arccos rounding near F = 1, now removed.
- *Naive driven ML.* Violated by only 0.08%, 0.33%, 0.13% and 0.07% of the drives at F\* = 0.5, 0.1, 0.01, 0.001; the minimum ratio is 0.62.

**A′. Random smooth drives.** H₀ + Σ sin(ν_k t + φ_k)V_k, 120 drives (DOP853 at rtol 1e-11). MT: 0 violations at every time; minimum ratio 1.0003 at F\* = 0.5. Naive driven ML: 5 violations over all four F\* together.

**B. Adversarial search.** Nelder–Mead over 4-segment drives with entries bounded by 40; d = 2, 3; targets F\* = 0.5 and 0.01.
- Minimising the MT ratio gives 0.999999999999999 (machine rounding); it never goes below 1.
- Minimising the naive-ML ratio reaches 0.345 to 0.51, limited only by the bound on the entries.

**C. Brachistochrone.** Minimise F(T) over drives that obey a constraint.
- *Qubit,* field n̂_k·σ·Ω/2 with any direction per segment (M = 1 or 8):
  - at T = 0.9π/Ω, min F = 2.447174e-2 = cos²(0.45π), exactly the static optimum;
  - at T = 0.5π/Ω, min F = 0.5;
  - orthogonality is reached at T = π/Ω (F ≈ 1e-24 to 1e-37).
- *d = 3, 4,* with the eigenvalue-spread constraint and with Carlini's trace constraint (BFGS, 4 starts): min F(0.9 t⊥)/cos²(0.45π) = 1.0000000 … 1.0000002 in all four cases, never below 1; at T = t⊥ the optimiser reaches F ≤ 2e-10.
- *First-version note.* A Nelder–Mead first version stopped above this optimum (2.48e-2 to 4.6e-2): it under-performed, it did not beat the bound.
- *Reading.* The time-optimal drive under a bounded spread is the static 50/50 rotation. Carlini et al. (read on ar5iv) state that for the isotropic constraint the optimal H is constant, T = arccos|⟨ψ_f|ψ_i⟩|/ω, on a Fubini–Study geodesic.

**D. Tilted co-rotating field** (Hörnedal & Sönnerborn's construction).
- *Set-up.* H(t) = (w/2)(1 − b(t)·σ), with b at angle θ from the Bloch vector, co-rotating with it. ⟨H − E₀⟩ = 1 is held fixed. The lab-frame Schrödinger equation is integrated (DOP853).
- *Results* for θ = π/2 … π/64:
  - The state reaches exactly the antipode (F ≈ 1e-25 to 1e-29) at t⊥ = (π/2)·tan(θ/2), equal to the prediction to 6 digits.
  - ∫σ_E dt/(π/2) = 1.000000 at every θ, while the instantaneous excited weight is sin²(θ/2) = 0.5 … 0.0006.
  - ∫⟨H − E₀⟩dt/(π/2) = tan(θ/2) (0.0245 at π/64).
  - t⊥·w/π = 1/sinθ (20.4 at π/64): the field-strength price is respected.
- *Reading.* MT can be saturated by a driven state that is far from 50/50 in the instantaneous eigenbasis. K4's "only 50/50 saturates" (claim 3) is a statement about static H. The naive driven ML has no positive lower bound: it can be made arbitrarily small.

**E. Control: commuting drives.** [H(t), H(t′)] = 0, 600 drives. The naive ML holds (minimum ratio 1.005, 0 violations), as it must. Proof: ⟨H(t)⟩ is fixed by ψ₀, U = e^{−i∫H}, and λ_min is superadditive, so static ML applied to the averaged Hamiltonian H̄ bounds it.

Figure `figures/k8/sa3_drive.png` (looked at):
- left: cumulative distributions of the MT and naive-ML ratios over the 4,000 drives;
- right: the tilted field, comparing the three "prices" against θ.

## C1-memory: qubit + Lorentzian reservoir (`sa3_memory.py`, `sa3_heom.py`)

**Model.** Damped Jaynes–Cummings (RWA) at T = 0, with a Lorentzian of half-width λ and total coupling g² = ∫J. Breuer–Petruccione's and Deffner–Lutz's γ₀ equals 2g²/λ, so their border γ₀ = λ/2 ⇔ g = λ/2.

**Three independent computations of P_e(t) = |G(t)|²** (start |e⟩, resonance):
1. analytic roots of s² + (λ + iΔ)s + g² = 0;
2. pseudomode (one damped mode, Lindblad √(2λ)a, qutip mesolve): agrees with (1) to ≤ 9e-10;
3. **the total closed system**, qubit + 3,000 discrete modes in the one-excitation sector, exact eigh.
   - Quadrature ω_k = λ·tan u_k gives equal couplings and Σg_k² = g² exactly (σ_tot = 1.0000000000).
   - Agrees with (1) to ≤ 2.6e-6.
   - c_e(t) is real here (spectrum symmetric about the qubit frequency; |Im c_e| ≤ 4e-13).

**Exact 100% points (start |e⟩).**
- They exist iff g > λ/2. The first one is at t₁ = (π/2 + arcsin x)/(g√(1−x²)), with x = λ/2g.
  - Confirmed by root finding to 1e-10.
  - Confirmed by the discrete bath to 1e-6 for x ≤ 0.9; there P_e at its zero is ~1e-27, an exact sign change.
- Measured against the total-system MT price π/(2g):

  | x = λ/2g | 0 | 0.1 | 0.25 | 0.5 | 0.75 | 0.9 | 0.95 | 0.99 | ≥ 1 |
  |---|---|---|---|---|---|---|---|---|---|
  | t₁/(π/2g) | 1.000000 | 1.069128 | 1.198932 | 1.539601 | 2.328100 | 3.929587 | 5.757679 | 13.54 | never |

- On the Markovian side (x = 1, 1.2, 2) P_e decreases monotonically to 1e-49 … 1e-14 at t = 60/g and never reaches 0.
- *Honest caveat on the discrete bath.* A finite bath has a real c_e(t) and therefore does produce sign changes, even on the Markovian side:
  - at x = 0.95 its zero (9.0400 vs 9.0441) is shifted, because |G| there (~2e-4) is only 50× the discretisation error (4e-6);
  - for x = 0.99, 1, 1.2 and 2 the sign changes (t = 14.2, 15.2, 22.7, 42.5) occur where the true |G| is 8e-7 … 1e-37, at or below the error (7e-6 … 2e-5).

  These are finite-bath artefacts, flagged "not reliable" in the output. Even the genuine continuum zeros for x → 1 sit where P_e is already ~1e-8 (x = 0.95) or 1e-18 (x = 0.99).

**What does NOT become exactly orthogonal.**
- *Any other start* cos a|e⟩ + sin a|g⟩ (a > 0): the minimum F_red is 2.5e-3, 3.8e-2, 6.0e-3, 0.55 for a = 0.05, 0.2, π/4, 1.2.
  - Reason: F_red = 0 needs a pure reduced state orthogonal to ψ₀. ρ is rank 2 except at zeros of G, and there it equals |g⟩.
  - For |+⟩ the residual at the qubit's own flip time π/ω₀ is (1 − |G|)/2 = 6.0e-3. Markovian damping with the same γ₀ gives 0.162. Memory reduces the residual (Zeno-like quadratic start) but does not remove it.
- *Detuning Δ.* The first-dip minimum equals the closed-JC value Δ²/(Δ² + 4g²) to 4 digits (2.5e-5 … 0.2) and stays there with damping.
- *Counter-rotating terms* (Rabi coupling g σ_x(a + a†), pseudomode, lab frame, ω₀ = ω_c = 1):

  | g/ω₀ | 0.01 | 0.03 | 0.1 | 0.3 |
  |---|---|---|---|---|
  | min P_e / (g/ω₀)², closed (λ = 0) | 0.750 | 0.738 | 0.757 | 0.659 |
  | same, damped (λ = 0.2g) | 0.731 | 0.723 | 0.756 | 0.682 |

  The RWA versions reach ≤ 1e-7 on the same grid.
- *HEOM* (`sa3_heom.py`, an independent solver):
  - Bath correlation C(t) = g²e^{−(λ+iω_c)t}, the pseudomode's own correlation function. It reproduces pseudomode + mesolve to 2e-8 (depth ≥ 8) for g = 0.1, λ = 0.02 (min P_e = 7.5575e-3) and to 1.5e-8 at depth 12 for g = 0.3, λ = 0.06 (6.1358e-2).
  - A physical spin-boson bath (underdamped Brownian J(ω), positive frequencies, T = 0.1 and 0.05 ħω₀/k_B, same g_eff ≈ 0.1 and width) gives min P_e = 7.1–7.4e-3. That is ≈ 0.72(g/ω₀)², again never 0; Matsubara truncation moves it by ~1%.
- **So the exact 100% point restored by memory is protected by three idealisations at once:** excitation-number conservation (RWA), exact resonance, and the |e⟩ start.

**Which bounds hold, and what "speed-up" means.**
- *Total system* (discrete model; λ = 0.2, 1, 1.8, 4):
  - its own MT holds at every time: min(σ_tot t − L) = 0, with L computed without cancellation; the minimum ratio for F < 0.9 is 1.011 … 1.272;
  - its ML is vacuous: ⟨E − E_min⟩ = 382 … 7,639 g, because E_min is the bottom of the band (−∞ for a true Lorentzian).
- *Reduced qubit vs total.* The qubit's instantaneous Bures speed never exceeds σ_tot (max 0.99992 σ_tot), as QFI monotonicity under the partial trace requires. Hence qubit orthogonal ⇒ total orthogonal ⇒ t ≥ πħ/(2σ_tot).
- *Deffner–Lutz on the reduced qubit.* DL PRL 111, 010402 (2013), Eqs. 16 and 20: τ_QSL/τ = sin²L/∫‖ρ̇‖.
  - The operator-norm ratio is 1 (to 2e-13) for every τ ≤ t₁. After t₁ it drops (0.670 at τ ≈ 1.7 t₁, for g = 2, λ = 1).
  - In DL's own setting (λ = 50, τ = 1, γ₀ varied) the ratio is mathematically < 1 as soon as t₁ < τ, i.e. γ₀ > 25.365. It is invisible there, because the first revival is ~e^{−λt/2}:

    | γ₀ | 30 | 40 | 60 | 100 | 200 | 400 |
    |---|---|---|---|---|---|---|
    | op-norm ratio | 0.999998 | 0.9994 | 0.990 | 0.948 | 0.830 | 0.670 |

  - The HS and trace versions sit at 1/√2 and 1/2 of it in the Markovian regime, matching DL's Eq. 27.
- *Reading of the "speed-up".* DL's ratio < 1 means the bound has become loose because ‖ρ̇‖ also counts the back-flow. It is not a change faster than any limit.
- *Which comparison is fair:*
  - **at fixed total coupling g** (fixed total energy spread), more memory is faster: t(F = 0.01) = 1.47, 1.73, 2.13, 2.80, 3.64, 8.87 for λ = 0, 0.5, 1, 1.5, 1.9, 4, and never (within t ≤ 40) at λ = 20;
  - **at fixed Markov rate γ₀ = 1** (DL's axis), memory slows the first 50% (0.69 Markov → 1.38 at λ = 1 → 3.74 at λ = 0.1). It speeds the 99% change by up to 18% (4.61 → 3.75 at λ = 1, coarse λ scan), and gives the exact zero at t₁ = 3π/2 for λ = 1.
- *The trivial "qubit-alone" apparent violation.* Using the qubit's own H_S = ω₀σ₊σ₋, the start |e⟩ has σ_E = 0, so "MT with the qubit's own Hamiltonian" would forbid any change. That is a misapplication, not physics.

Figures (looked at):
- `figures/k8/sa3_memory.png`: P_e(t) for λ/g = 0, 0.5, 1.6, 2, 4, with discrete-bath markers; t₁/(π/2g) vs x, with the MT price line and the Markovian region shaded.
- `figures/k8/sa3_memory_dl.png`: the DL ratios vs γ₀ (λ = 50, τ = 1); the op ratio vs τ/t₁.

## C2: Levitin–Toffoli's tight family (`sa3_lt.py`)

**What LT claim** (arXiv:0905.3417, read on ar5iv; PRL 103, 160502 (2009)):
- α = ΔE/E, with E the mean energy above the ground level, which their families keep occupied ("one cannot set p₀ = 0").
- For α ≠ 1, no state attains max(πħ/2E, πħ/2ΔE). It is approached arbitrarily closely by one-parameter families, so the bound is tight as an infimum.
- My prediction ("approached, not attained", P7) agrees.

**Families, each member solved exactly** (no asymptotics). |A(t⊥)| ≤ 7e-16, and no earlier zero: min|A| on [0, 0.999 t⊥] ≥ 9.5e-4.
- *α > 1:* levels {0, E₁, (2k+1)E₁}, p₀ = ½, orthogonal at t = π/E₁. The ratio t⊥/max(MT, ML):

  | α \ k | 10 | 30 | 100 | 300 |
  |---|---|---|---|---|
  | 1.25 | 1.0145 | 1.0047 | 1.00141 | 1.00047 |
  | 2 | 1.0894 | 1.0263 | 1.00761 | 1.00251 |
  | 4 | not reachable | 1.172 | 1.0406 | 1.0128 |
  | 10 | not reachable | not reachable | 1.859 | 1.0998 |

  "Not reachable" means ΔE/E of that k peaks below α.
  - The exact relation is ratio = 1 + 2β/k with β → (α² − 1)/8, i.e. **1 + (α² − 1)/(4k) + O(1/k²)** (α = 2, k = 300: 1.002513 vs 1.0025).
  - LT's printed 1 + (α − 1)/(2k) (with β = (α − 1)/4) is its first-order version in α − 1. It comes from writing Δx linear in β. It underestimates the gap, e.g. 1.0017 vs 1.0025 at α = 2.
- *α < 1:* levels {0, E₁, E₂} with p₀ → 0. The ratio is 1 + c(α)·p₀. Measured c = 0.0376, 0.8634, 8.138, 48.9 at α = 0.8, 0.5, 0.25, 0.1.
  - These equal (1/2)(1/α² − 1 − (4/π)·sin((π/2)(1/α − 1))) = 0.03763, 0.86338, 8.13662, 48.863. That is LT's Δx expansion (their eq. 30).
  - Their eq. 31 as rendered on ar5iv writes sin 2π(1/α − 1), which would give −0.355, 1.5, 7.5, 49.5: a typo or rendering error (to verify against the PRL).
- *Brute force* (SLSQP, d = 3 and 4, every weight ≥ 1e-3, levels ≤ 40/t, 12 starts):
  - it never goes below 1;
  - for α < 1 it lands exactly on LT's family at p₀ = 1e-3 (1.008242, 1.000869, 1.000038);
  - for α > 1 it is limited by the level cap (1.026 at α = 1.25 in d = 3; 1.077 and 1.198 in d = 4).
- *Convention.* If the ground level of H is left **empty** and E is still measured from it, the MT side (α < 1) is attained exactly: {0 empty, a, a + π} with weights (0, ½, ½) gives ratio 1.000000000000. LT's "never attained" needs E₀ to be the lowest *occupied* level, as in K4 (claim 1). The ML side (α > 1) is only approached in either convention.

Figure `figures/k8/sa3_lt.png` (looked at): the ratio vs α for the k = 3, 30, 300 families and the p₀ = 0.03, 0.003, 0.0003 families, the brute-force points, and the 50/50 star at α = 1.

## C3: the rotational speed limit for spin j (`sa3_spin.py`)

A turn by φ about z is evolution with generator J_z and "time" φ, so MT reads ΔJ_z·φ⊥ ≥ πħ/2.

| j | cat φ⊥ (= π/2j) | cat 99% angle | coherent φ⊥ | coherent 99% | coherent ΔJ·φ⊥/(πħ/2) = √(2j) | Dicke φ⊥ | Dicke ratio |
|---|---|---|---|---|---|---|---|
| ½ | π | 2.941 | π | 2.941 | 1.000 | π | 1.000 |
| 1 | π/2 | 1.4706 | π | 2.498 | 1.414 | 1.5708 | 1.000 |
| 5 | 0.31416 (18°) | 0.29413 | π | 1.306 | 3.162 | 0.43664 | 1.077 |
| 10 | 0.15708 (9°) | 0.14706 | π | 0.9414 (53.9°) | 4.472 | 0.22894 | 1.081 |
| 50 | 0.031416 (1.8°) | 0.029413 (1.69°) | π (180°) | 0.4275 (24.5°) | 10.000 | 0.047620 (2.73°) | 1.0825 |

- **Cat** (|j,j⟩ + |j,−j⟩)/√2: ΔJ_z·φ⊥/(πħ/2) = 1.000000 for every j ≤ 50. It is the fastest possible state for a turn about a fixed axis: MT saturation needs 50/50 on two eigenvalues, and their separation is at most 2j. Its 99% angle is arccos(0.1)/j = 1.4706/j (j·φ₉₉ = 1.470629).
- **Coherent state** perpendicular to the axis: A(φ) = cos^{2j}(φ/2) exactly (checked to < 1e-12). It is orthogonal only at φ = π, a zero of order 2j. Its 99% angle approaches √(2 ln 100 / j) (√j·φ₉₉ = 3.0232 at j = 50 vs 3.0349). That is still 1.454× the MT bound at F = 0.01.
- **Dicke state** |j,0⟩ along x: A = P_j(cos φ), so it is exactly orthogonal at the first Legendre zero ≈ j₀₁/(j + ½) (2.40479 vs 2.40483 at j = 50). Its MT ratio is → j₀₁√2/π = 1.0825: Heisenberg scaling, 8% above the cat. (Elementary; very likely known.)
- **One-arm interferometer** (K4 claim 25b generalised): |j,j⟩ in one arm, the other unturned, generator P₁⊗J_z with spread j/2. It goes dark at φ = π/j (2π for j = ½, the neutron; π for j = 1), always exactly at MT.
- **Metrology.** For pure states F_Q = 4ΔJ_z² (Braunstein & Caves 1994). With N = 2j spin-½, the cat has F_Q = N² (the Heisenberg limit, a GHZ state) and the coherent product state F_Q = N (the standard quantum limit).
  - MT in QFI form: φ⊥ ≥ π/√F_Q. Measured φ⊥√F_Q/π = 1.000000 (cat), √(2j) (coherent), → 1.0825 (Dicke).
  - "How small a turn makes a 100% change" and "how finely a turn can be measured" (Δφ ≥ 1/√(νF_Q)) are fixed by the same ΔJ.
  - Giovannetti, Lloyd & Maccone (PRA 67, 052109 (2003), abstract level) state that entanglement is needed to reach the speed limit when the energy is shared among subsystems. That is the cat-vs-coherent contrast here.
- **Geometry (link to K3).**
  - The cat's turn is a Fubini–Study geodesic up to orthogonality (distance/length = 1.000000). The coherent state's efficiency at φ = π is 1/√(2j) (0.1 at j = 50).
  - The cat returns to itself (up to sign) after φ = π/j. The total phase is π, the dynamical phase −⟨J_z⟩φ = 0, so the Aharonov–Anandan geometric phase is π (Bargmann product −π for j = ½ … 50). The cat is an effective spin-½ on a great circle that turns j times faster: K3 claims 13–15 (great-circle Berry π = the −1 of a full turn) at turn angle π/j instead of 2π.
  - The coherent state on the equator has geometric phase 2πj mod 2π: π for half-integer j and 0 for integer j, which is K3 claim 11's (−1)^{2s}.
- **The cost, in the user's words.** A turn of angle φ can make a 100% change only if the object's angular-momentum spread is ΔJ ≥ (h/4)/φ. Nothing is used up.
  - A cat of 100 spin-½ does it at 1.8°; an ordinary spin of any size needs 180°.
  - The price is the spread itself, and having it in N spins requires entanglement.
  - Known caveat, not computed here: GHZ coherence decays N times faster under independent dephasing (Huelga et al., PRL 79, 3865 (1997), to verify), so with noise the cat's advantage shrinks. In a two-level picture noise removes the exact 100% point (K4 claim 9).
- **Literature on "the 4π experiment saturates ΔJ·φ ≥ πħ/2".** Three web searches found no statement of it (they found rotation-angle QSLs for noisy dynamics and Bloch-angle QSLs, but nothing about the neutron 2π/4π sign). K4 #25b therefore stays an elementary restatement, not a cited result.

Figure `figures/k8/sa3_spin.png` (looked at): F vs angle for j = 5 (cat, Dicke, coherent) with π/(2j) marked; the angle needed for a 100% or 99% change vs j on log–log axes.

## Claims ledger

| # | claim | status | evidence |
|---|---|---|---|
| C1.1 | Time-dependent MT ∫σ_E(t)dt ≥ ħ·arccos√F holds for every drive tested; saturated iff the path is a Fubini–Study geodesic | ESTABLISHED (Anandan & Aharonov, PRL 65, 1697 (1990), abstract + secondary sources) + VERIFIED | 4,000 exact + 120 smooth random drives, 0 violations, min ratio 1.0000002 (F* = 0.5); adversarial 1 − 1e-15; every-time margin ≥ −2e-15 |
| C1.2 | With the eigenvalue spread (field strength) Ω held fixed, no drive beats t⊥ = πħ/Ω; with Carlini's tr H̃² fixed, none beats πħ/(2ω); the optimum is the constant 50/50 rotation | ESTABLISHED (Carlini et al., PRL 96, 060503 (2006), read on ar5iv; Popoviciu σ ≤ Ω/2) + VERIFIED | qubit and d = 3, 4: min F(0.9 t⊥)/cos²(0.45π) = 1.0000000 … 1.0000002, never < 1 |
| C1.3 | Under driving, MT can be saturated by states far from 50/50 in the instantaneous eigenbasis (weight 0.0006); K4 claim 3's "only 50/50" is a static-H statement | ESTABLISHED in substance (geodesic criterion; explicit in Hörnedal & Sönnerborn 2023) + VERIFIED | tilted field, ∫σ dt/(π/2) = 1.000000 for θ = π/2 … π/64 |
| C1.4 | The naive driven ML ∫(⟨H(t)⟩ − E₀(t))dt ≥ πħ/2 is false: arbitrarily small (tan(θ/2)) at fixed ⟨H − E₀⟩, at the cost of a field strength ∝ 1/(1 − cosθ) | ESTABLISHED (Hörnedal & Sönnerborn, PRA 108, 052421 (2023), construction read on ar5iv; Okuyama, Takahashi & Ohzeki comment arXiv:1802.00995, abstract) + VERIFIED | tan(θ/2) to 6 digits; adversarial 0.345; random drives 0.1–0.3% violations |
| C1.5 | For commuting drives the time-averaged ML holds | ESTABLISHED (arXiv:1312.6268, search snippet only) + VERIFIED + one-line proof | 600 drives, min 1.005 |
| C1.6 | Memory restores exact 100% points: damped JC, start |e⟩, resonance, g > λ/2; t₁ = (π/2 + arcsin x)/(g√(1−x²)) | ESTABLISHED (the G(t) solution: Breuer & Petruccione, textbook, section to verify; DL Eq. 25–26) + VERIFIED (3 methods) | root 1e-10; pseudomode 9e-10; 3,000-mode bath 1e-6 |
| C1.7 | The first 100% point never beats the total-system price: t₁/(πħ/2g) = (1 + (2/π)arcsin x)/√(1−x²) ≥ 1, → 1 as memory → ∞ (λ → 0) | VERIFIED; the closed form is my elementary rewriting (NEW-OBSERVATION, low novelty) | table above; lead's P-C1 has the same t₁ |
| C1.8 | Only the |e⟩ start, exact resonance and RWA give exact zeros; superposition starts, detuning (floor Δ²/(Δ²+4g²)) and counter-rotating terms (≈ 0.75(g/ω₀)²) leave residues | VERIFIED (pseudomode + mesolve, HEOM, analytic); the 0.75 coefficient is numerical, not derived | HEOM = pseudomode to 2e-8; physical spin-boson 7.2e-3 at g = 0.1 |
| C1.9 | Qubit + bath obeys its own MT at all times; the qubit's Bures speed ≤ σ_tot; hence qubit orthogonal ⇒ t ≥ πħ/(2σ_tot) | ESTABLISHED (fidelity/QFI monotonicity) + VERIFIED | margin 0, max speed ratio 0.99992 |
| C1.10 | The Deffner–Lutz "non-Markovian speed-up" is the reduced-state bound becoming loose after back-flow: τ_QSL/τ = 1 for τ ≤ t₁, < 1 after; in DL's setting it is visible only for γ₀ ≳ 40 | VERIFIED; interpretation consistent with DL's own wording (abstract + ar5iv) | DL ratios table; `sa3_memory_dl.png` |
| C1.11 | Fixed g: more memory = faster; fixed γ₀: memory slows the first 50% but speeds the 99% change by up to 18% (coarse scan) | VERIFIED (NEW-OBSERVATION as a comparison; elementary) | part 6 of `sa3_memory.py` |
| C2.1 | LT: max(MT, ML) is approached for every α but attained only at α = 1 (E₀ = lowest occupied level) | ESTABLISHED (Levitin & Toffoli 2009, ar5iv) + VERIFIED | exact families; brute force never < 1 |
| C2.2 | LT's α > 1 gap is 1 + (α² − 1)/(4k) + O(1/k²), not 1 + (α − 1)/(2k) (theirs is first order in α − 1); their eq. 31 sine argument (ar5iv rendering) should be (π/2)(1/α − 1) | NEW-OBSERVATION (minor corrections of asymptotic expansions; high confidence numerically; published PRL text not checked) | tables above |
| C2.3 | With an empty ground level the MT side is attained exactly; LT's "never" is convention-dependent | VERIFIED (elementary) | ratio 1.000000000000 |
| C3.1 | Spin-j cat: φ⊥ = π/(2j), saturating ΔJ_z·φ ≥ πħ/2 for every j; it is the fastest state for a fixed axis | ESTABLISHED in substance (MT + ΔJ_z ≤ jħ) + VERIFIED (j ≤ 50, ratio 1.000000) | `sa3_spin.py` |
| C3.2 | Coherent spin ⊥ the axis: φ⊥ = π for all j, ratio √(2j); 99% angle → √(2 ln 100/j) | VERIFIED (elementary) | table |
| C3.3 | Dicke |j,0⟩_x: exactly orthogonal at the first zero of P_j(cos φ) ≈ 2.405/(j+½); MT ratio → 1.0825 | VERIFIED (elementary; likely known) | table |
| C3.4 | φ⊥ ≥ π/√F_Q; cat = Heisenberg limit (F_Q = N²), coherent = SQL (F_Q = N); the speed limit and the metrology limit are the same ΔJ | ESTABLISHED (Braunstein & Caves 1994; Giovannetti–Lloyd–Maccone 2003 (abstract); Zwierz, Pérez-Delgado & Kok, PRL 105, 180402 (2010) (abstract: the Heisenberg limit as a Margolus–Levitin-type bound)) + VERIFIED | table |
| C3.5 | The cat's cyclic turn (π/j) carries an Aharonov–Anandan phase π: K3's great-circle Berry π at angle π/j | VERIFIED (Bargmann product) | `sa3_spin.py` geometry block |
| C3.6 | "The 4π experiment saturates ΔJ·φ ≥ πħ/2" stated in the literature | not found (3 searches); K4 #25b stays a restatement | — |

## Predictions vs outcomes (posted before running)

| # | prediction | outcome |
|---|---|---|
| P1 | 0 MT violations; min ratio ≈ 1.00–1.05 at F* = 0.5; median for d ≥ 3 at F* = 0.01 ≈ 1.3–2; adversarial → 1 | held; but the median at F* = 0.01 is 3.99 (pooled), so my median guess was **too low** |
| P2 | spread-fixed brachistochrone = πħ/Ω, never beaten; geodesic drives saturate MT with non-50/50 states | held |
| P3 | the naive driven ML fails, tan(θ/2); random violation fraction ≈ 15% (1–50%) | construction held (it is published, not new). **The fraction FAILED: 0.1–0.3%** |
| P4 | exact zeros iff g > λ/2, t₁ formula, ratio ≥ 1; superposition, detuning and non-RWA give no zero, ~(g/ω₀)² | held (coefficient ≈ 0.75) |
| P5 | DL ratio = 1 for τ ≤ t₁, < 1 after; fixed g: memory faster; fixed γ₀: slower start, exact zeros later | held; **missed** that in DL's setting the drop is invisible until γ₀ ≳ 40, and that memory also speeds the 99% change at fixed γ₀ |
| P6 | total-system MT never violated; ML ratio ≫ 1 | held |
| P7 | LT: tight as an infimum, attained only at α = 1 | held; extra findings on LT's expansions |
| P8 | cat π/(2j), coherent π and √(2j), 99% angles 1.4706/j and ≈ 3.03/√j | held to all digits given |
| P9 | (HEOM; I replaced the planned pure-dephasing run by a non-RWA check, see deferrals) HEOM = pseudomode to < 1e-4, residual 7.6e-3 / 6.1e-2 | held (2e-8; 7.5575e-3; 6.1358e-2) |

The lead's independent predictions (K8 START) for C1 (same t₁ formula, condition g > κ/4 with κ = 2λ) and C3 (99% at j = 10 after 54°; I get 53.9°) agree with the outcomes.

## Literature (and how far I read it)

| reference | used for | level read |
|---|---|---|
| Anandan & Aharonov, PRL 65, 1697 (1990) | time-dependent MT | abstract + secondary statements (search) |
| Carlini, Hosoya, Koike, Okudaira, PRL 96, 060503 (2006), arXiv:quant-ph/0511039 | brachistochrone: constant optimal H, T = arccos\|⟨f\|i⟩\|/ω, the geodesic | ar5iv full text (summarised by the fetch tool) |
| Hörnedal & Sönnerborn, PRA 108, 052421 (2023), arXiv:2303.09423 | the tilted co-rotating field beats any ML-type bound | abstract + construction on ar5iv |
| Okuyama, Takahashi & Ohzeki, arXiv:1802.00995 (comment on Deffner–Lutz) | "ML not established for time-dependent H except adiabatic" | search snippet / abstract |
| arXiv:1312.6268 ("QSL and optimal Hamiltonians for driven systems in mixed states") | ML with commuting H(t) | search snippet only (authors to verify) |
| Deffner & Lutz, PRL 111, 010402 (2013), arXiv:1302.5069 | bounds (Eqs. 16, 20, 21), damped JC, "speed-up" wording | ar5iv full text (via the fetch tool) |
| Garraway, PRA 55, 2290 (1997) | the pseudomode | bibliographic record + abstract (Lorentzian detail not seen in the 1997 text itself) |
| Tamascelli et al., PRL 120, 030402 (2018) | pseudomode with non-RWA coupling | **to verify** (from memory; not read) |
| Levitin & Toffoli, PRL 103, 160502 (2009), arXiv:0905.3417 | C2 | ar5iv full text (equations quoted by the fetch tool) |
| Ness, Alberti & Sagi (2022), arXiv:2206.14803 | dual ML for bounded spectra (context only) | search snippet |
| Braunstein & Caves, PRL 72, 3439 (1994) | F_Q = 4ΔJ² | as cited in K4; not re-read |
| Giovannetti, Lloyd & Maccone, PRA 67, 052109 (2003), arXiv:quant-ph/0210197 | entanglement needed for the speed limit | abstract (search) |
| Zwierz, Pérez-Delgado & Kok, PRL 105, 180402 (2010), arXiv:1004.3944 | Heisenberg limit from an ML-type bound | abstract (search) |
| Huelga et al., PRL 79, 3865 (1997) | GHZ under dephasing | **to verify** (from memory) |

## Deferrals and limits

- **Pure-dephasing spin-boson with HEOM:** deferred as unnecessary. With any continuous spectral density the decoherence function Γ(t) = ∫J coth(1 − cos ωt)/ω² dω is > 0 for all t > 0. So F ≥ (1 − e^{−Γ})/2 > 0, and a |+⟩ start is never exactly orthogonal (one-line proof). HEOM was used instead where it adds information: the non-RWA case, against an independent solver and a physical underdamped bath.
- The 0.75 coefficient of the non-RWA residue is numerical; I did not derive it.
- Brute-force C2 searches cap the levels at 40/t, so the α > 1 side cannot get close to 1 there (it needs E_max → ∞).
- Finite-temperature baths beyond T = 0.1 were not studied.

## Re-run commands (from the project root; each run alone, single-threaded)

```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
.venv/bin/python experiments/k8/sa3_drive.py        # all parts A A2 B C D E (+ figure): 197 s, 0.14 GB; or e.g. "sa3_drive.py A D" (12 s)
.venv/bin/python experiments/k8/sa3_memory.py       # 166 s, 0.56 GB
.venv/bin/python experiments/k8/sa3_heom.py         # 7 s
.venv/bin/python experiments/k8/sa3_lt.py           # 6 s
.venv/bin/python experiments/k8/sa3_spin.py         # 2 s
```

Runtimes are from the final clean re-run at a 1-min load of about 3.3; all five scripts exit 0. Outputs:
- `experiments/k8/sa3_drive_{A,A2,B,C,D,E}.json`
- `sa3_memory_results.json`, `sa3_heom_results.json`, `sa3_lt_results.json`, `sa3_spin_results.json`
- `sa3_drive_ratios.npz` (git-ignored)

## Figures (all looked at)

- `figures/k8/sa3_drive.png`: random-drive ratio distributions; the three "prices" of the tilted field.
- `figures/k8/sa3_memory.png`: P_e(t) with exact zeros; t₁ vs memory with the total-system MT price.
- `figures/k8/sa3_memory_dl.png`: Deffner–Lutz ratios vs γ₀ (DL's setting) and vs τ/t₁.
- `figures/k8/sa3_lt.png`: Levitin–Toffoli families approaching 1.
- `figures/k8/sa3_spin.png`: spin j = 5 overlaps; angles for a 100% or 99% change vs j.
