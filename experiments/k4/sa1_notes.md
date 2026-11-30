# K4.sa1 notes: quantum speed limits, numerically (H1 pure, H5 mixed/open)

Author: K4.sa1 (subagent of K4). Date: 2026-11-30. All numbers below come from the scripts listed at the end, re-run cleanly from the project root (each ≤ 53 s, ≤ 0.2 GB, single thread).

**Units.** The numerics use ħ = 1. Every product E·t is then a phase in radians and equals E·t/ħ in SI units.

**Dimension check.**
- [ΔE·t/ħ] = J·s / (J·s) = 1.
- arccos√F and α(F) are pure numbers.
- ‖ρ̇‖ has units 1/s, so ∫‖ρ̇‖ dt is a pure number.
- π is always a pure number here.

**Which π.**
- L = arccos√F ∈ [0, π/2] is the Fubini–Study angle (Bures angle for mixed states).
- Orthogonal ("100% change") ⇔ L = π/2.
- For a qubit, the Bloch-sphere angle is 2L, so "orthogonal" is the Bloch angle π.
- The π/2 in Mandelstam–Tamm (ΔE·t⊥/ħ ≥ π/2) *is* this Hilbert-space angle π/2.

---

## 0. The bounds I used: exact form, reference, verification

| name | formula (ħ explicit) | reference | checked how |
|---|---|---|---|
| MT (orthogonal) | t⊥ ≥ πħ/(2ΔE), ΔE² = ⟨H²⟩−⟨H⟩² | Mandelstam & Tamm, J. Phys. USSR 9, 249 (1945) (Engl. transl. of Izv. AN SSSR Ser. Fiz. 9, 122) | web search: bibliographic record found; full text not read |
| MT-gen (any fidelity) | ΔE·t/ħ ≥ arccos√F(t) **at every t** | Anandan & Aharonov, PRL 65, 1697 (1990) (geometric form); Bhattacharyya, J. Phys. A (1983) "Quantum decay and the Mandelstam–Tamm energy inequality" | AA record confirmed (vol/page). For Bhattacharyya only the title/journal/year were confirmed by a secondary citation; volume 16, page 2993 **to verify** |
| ML (orthogonal) | t⊥ ≥ πħ/(2⟨E−E₀⟩), E₀ = ground energy of H | Margolus & Levitin, Physica D 120, 188 (1998), quant-ph/9710043 | record confirmed |
| ML-gen (any fidelity) | ⟨E−E₀⟩·t/ħ ≥ α(F), with α(F) = min over z² ≤ F of ½(1+z)·arccos[(2F−1−z²)/(1−z²)] | Hörnedal & Sönnerborn, Phys. Rev. Research 5, 043234 (2023), arXiv:2301.10063, Eqs. (4)–(5) | formula read on ar5iv. With p = (1+z)/2 it is *identical* to the two-level optimisation min p·φ subject to 4p(1−p)sin²(φ/2) = 1−F, φ ∈ [0, π]. Implementation agrees with an independent brute-force minimisation to ≤ 1e-10 for F = 0 … 0.999999 |
| GLM (earlier ML-gen) | the same bound with a numerically fitted α | Giovannetti, Lloyd, Maccone, PRA 67, 052109 (2003), quant-ph/0210197 | record confirmed. Hörnedal–Sönnerborn state that their α equals GLM's up to the normalisation 2/π and that GLM's derivation was partly numerical |
| unified | t⊥ ≥ max(MT, ML) | Levitin & Toffoli, PRL 103, 160502 (2009), arXiv:0905.3417 | abstract (via search): when ⟨E−E₀⟩ ≠ ΔE no state attains it, but it is tight (approached arbitrarily closely by a family of states) |
| mixed MT (Uhlmann) | Bures angle A(ρ₀,ρ_t) ≤ ∫₀ᵗ ΔH dt′/ħ | Uhlmann, Phys. Lett. A 161, 329 (1992) "An energy dispersion estimate" | record and abstract (mp_arc 91-47) confirmed: Bures length of the Hamiltonian curve ≥ geodesic. Full text not read |
| mixed MT, QFI version | A(t) ≤ t·√F_Q/2 (time-independent H), with F_Q = 2Σ(λᵢ−λⱼ)²/(λᵢ+λⱼ)·\|Hᵢⱼ\|² ≤ 4ΔH² | Bures metric = F_Q/4: Braunstein & Caves, PRL 72, 3439 (1994) | record confirmed. Caveat from the literature: QFI and Bures metric can differ when the *rank changes*; unitary evolution keeps the rank fixed |
| mixed ML | Bures angle version of ML-gen with ⟨E−E₀⟩ → tr(ρ₀H) − E₀ | derived here by purification (§3.1). Hörnedal–Sönnerborn say GLM 2003 extended the bound to mixed states with the Uhlmann fidelity (I did not read GLM's proof) | numerically tested |
| Deffner–Lutz (open) | τ ≥ max{1/Λ^op, 1/Λ^tr}·sin²L(τ), with Λ^{op,tr} = (1/τ)∫₀^τ ‖ρ̇_t‖_{op,tr} dt and L = arccos√⟨ψ₀\|ρ_τ\|ψ₀⟩ | Deffner & Lutz, PRL 111, 010402 (2013), arXiv:1302.5069, Eq. (16) | text read on ar5iv. Pure initial state assumed. They call the op-norm version "ML-type" and the sharpest |
| del Campo et al. (open) | τ ≥ \|f(τ)−1\|·tr ρ₀² / √(tr[(𝓛†ρ₀)²]), f = tr(ρ₀ρ_τ)/tr ρ₀² | del Campo, Egusquiza, Plenio, Huelga, PRL 110, 050403 (2013), arXiv:1209.1737, Eq. (8) | Eq. (8) read on ar5iv. Journal reference confirmed by search. Time-independent Lindbladian; MT-type |
| Taddei et al. (open) | QFI of the system + environment purification | Taddei, Escher, Davidovich, de Matos Filho, PRL 110, 050402 (2013), arXiv:1209.0362 | record confirmed. **Not tested**: it needs a model of the environment (minimisation over Kraus representations) |

---

## 1. H1: pure states under random Hamiltonians (`sa1_pure_random.py`)

**Setup.**
- Haar-random states, 400 samples for each (d, spectrum) pair: 8400 samples in total.
- d ∈ {2, 3, 4, 8, 16, 32, 64}.
- Three Hamiltonian spectra:
  - GUE;
  - "Poisson": iid uniform levels with a Haar eigenbasis;
  - equally spaced levels with a Haar eigenbasis.

**Method.**
- The evolution is exact in the eigenbasis: A(t) = Σ p_k e^{−iE_k t}.
- Window length 400/ΔE; one period for d = 2 and for equal spacing.
- Grid of 48 points per fastest period. The first crossing is found by root-finding (brentq). Grid dips that come within 0.05 of the target are refined first, so narrow dips are not skipped.
- Ratio τ/bound at targets F* = 0.9, 0.5, 0.1, 0.01, 0.001, and at the refined global minimum F_min of the window.

**Result.** Zero violations of either bound, at any target, for any d or spectrum (tolerance 1e-9). **VERIFIED.**

| target F* | n reached | min τ/MT | median τ/MT | min τ/ML | median τ/ML | min τ/max(MT,ML) |
|---|---|---|---|---|---|---|
| 0.9 | 8334 | 1.00000 | 1.004 | 1.00000 | 7.45 | 1.00000 |
| 0.5 | 7945 | 1.00000 | 1.029 | 1.00001 | 3.19 | 1.00000 |
| 0.1 | 6850 | 1.00000 | 1.096 | 1.00002 | 2.30 | 1.00000 |
| 0.01 | 5702 | 1.00000 | 1.84 | 1.00000 | 3.07 | 1.00000 |
| 0.001 | 5044 | 1.00002 | 5.43 | 1.00019 | 9.07 | 1.00002 |
| F_min (deepest dip in window) | 8400 | 1.0008 | 40.6 | 1.0005 | 66.0 | 1.0005 |

**Where the ratio goes to 1.** Every ratio-1 sample is a d = 2 state, and each sits at the right weight:
- MT: p_max ≈ 0.501.
- ML at F* = 0.5: ground weight 0.835, i.e. excited weight p = 0.165 = p*(0.5).
- ML at F* = 0.01: p_max = 0.543, i.e. p = 0.457 = p*(0.01).

Minimum ratio by dimension (all spectra pooled):

| d | F*=0.1 MT | F*=0.1 ML | F*=0.01 MT | F*=0.01 ML |
|---|---|---|---|---|
| 2 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 3 | 1.0003 | 1.0012 | 1.0009 | 1.0081 |
| 4 | 1.0022 | 1.0358 | 1.0033 | 1.0050 |
| 8 | 1.0049 | 1.1140 | 1.0090 | 1.1009 |
| 16 | 1.0200 | 1.2327 | 1.0349 | 1.2450 |
| 32 | 1.0206 | 1.4277 | 1.0340 | 1.3515 |
| 64 | 1.0250 | 1.6138 | 1.0389 | 1.4160 |

**Small changes.** The MT-type bound is nearly tight for *every* state at small changes: the median ratio is 1.004 at F* = 0.9. **VERIFIED.**
- Reason: F(t) = 1 − ΔE²t²/ħ² + O(t⁴), so L ≈ ΔE·t/ħ at short times.
- The ML-type bound is very loose there (median 7.5). α(F) ≈ 0.690·(1−F) for F → 1, while the real τ grows like √(1−F). The ratio diverges as F → 1. **VERIFIED.**
- The constant 0.690 is (u/2)/sin²u with tan u = 2u, u = 1.1656 (my derivation, checked numerically).

**Large-d GUE.** The survival amplitude is the Fourier transform of the semicircle, A = 2J₁(Rt)/(Rt), with ΔE = R/2 and ⟨E−E₀⟩ = R. Predicted vs measured medians at d = 64:

| quantity | semicircle prediction | measured median (d = 64, GUE) |
|---|---|---|
| τ/MT at F* = 0.5 | 1.029 | 1.029 |
| τ/MT at F* = 0.01 | 1.163 | 1.19 (finite-d weight fluctuations) |
| τ/ML at F* = 0.01 | 2.46 | 2.45 |

**VERIFIED.**

**Exact orthogonality** is not generic.
- d = 2 needs p = ½ exactly. The smallest F_min among 1200 d = 2 samples was 1.6e-6.
- In d ≥ 3, |A(t)| comes arbitrarily close to 0 at long times whenever max p_k ≤ ½ and the levels are rationally independent (Kronecker's theorem). It never becomes exactly 0. **ESTABLISHED math; consistent here:**
  - 161/8400 windows dipped below F = 1e-8;
  - the smallest dip was 1.5e-13 (d = 8).
- This is why "first time to reach F*" is the right measurement, not "time to orthogonality".

**Adversarial check** (`sa1_adversarial.py`).
- Nelder–Mead minimisation of τ·⟨E−E₀⟩/α(F*) and of τ·ΔE/arccos√F*.
- Search space: weights and levels of d = 3, 4, 6 states, 25 random starts each, F* ∈ {0.5, 0.1, 0.01, 0.001}.
- Smallest ratio found: 1 − 1.7e-13 (ML) and 1 − 2.7e-13 (MT). This is the root-finding tolerance; nothing beats either bound. **VERIFIED.**
- The optimiser always collapses onto a two-level state:
  - ML: the ground level plus one excited level, with excited weight 0.165 / 0.360 / 0.457 / 0.487 for F* = 0.5 / 0.1 / 0.01 / 0.001. These are exactly p*(F) from the α formula.
  - MT: equal weights on *any* pair of levels, the ground level not required.
  - This is the asymmetry proved in §2.3.

Figure: `figures/k4/sa1_tau_vs_bound.png`.
- Log–log scatter of τ vs bound, with the line τ = bound.
- Left panel MT, right panel ML; series F* = 0.5, 0.1, 0.01.
- Times are in units of ħ/W (W = spectral width), so the three spectrum families share one scale.

---

## 2. Orthogonal families and saturation (`sa1_orthogonal.py`)

### 2.1 Numbers

**Two-level, equal weights, gap ω = 1:** τ⊥ = 3.141592653590 = π. τ/MT = τ/ML = 1.000000000000. **VERIFIED.**

**Equal-weight pair on levels (ε, ε+1) above an *unoccupied* ground level at 0:**

| ε | τ/MT | τ/ML |
|---|---|---|
| 0 | 1.000000 | 1.000000 |
| 0.1 | 1.000000 | 1.200000 |
| 0.5 | 1.000000 | 2.000000 |
| 1 | 1.000000 | 3.000000 |
| 5 | 1.000000 | 11.000000 |

The prediction τ/ML = 1 + 2ε/(E₁−E₀) holds exactly. **VERIFIED.**

**Uniform clock states** (levels E_k = kΔ, weights 1/N). The analytic predictions all hold to 6 digits:
- τ⊥ = 2πħ/(NΔ);
- τ⊥/ML = 2(N−1)/N;
- τ⊥/MT = 2√((N²−1)/3)/N → 2/√3 = 1.15470.

**VERIFIED.**

| N | τ⊥·Δ/ħ | τ⊥/ML | τ⊥/MT | τ⊥/max(MT,ML) | larger bound |
|---|---|---|---|---|---|
| 2 | 3.141593 | 1.00000 | 1.00000 | 1.00000 | equal |
| 3 | 2.094395 | 1.33333 | 1.08866 | 1.08866 | MT |
| 4 | 1.570796 | 1.50000 | 1.11803 | 1.11803 | MT |
| 5 | 1.256637 | 1.60000 | 1.13137 | 1.13137 | MT |
| 8 | 0.785398 | 1.75000 | 1.14564 | 1.14564 | MT |
| 16 | 0.392699 | 1.87500 | 1.15244 | 1.15244 | MT |
| 32 | 0.196350 | 1.93750 | 1.15414 | 1.15414 | MT |
| 64 | 0.098175 | 1.96875 | 1.15456 | 1.15456 | MT |
| 128 | 0.049087 | 1.98438 | 1.15467 | 1.15467 | MT |
| ∞ | → 0 | → 2 | → 2/√3 = 1.15470 | → 1.1547 | MT |

So the clock's ML ratio does go to 2, as the brief expected. But for N ≥ 3 the MT bound is the binding one, and the clock is only 15.5% slower than MT allows. The two-level state is the only clock that saturates.

**Tuned random-weight states.**
- N = 3, 4, 6, 8 levels; weights Dirichlet(1) with max p ≤ ½; levels chosen so that the phasor polygon closes at t = 1. That makes an exact zero of A at t = 1, and no earlier zero was found.
- 400 states per N; zero violations.

| N | min τ/MT | median τ/MT | min τ/ML | median τ/ML |
|---|---|---|---|---|
| 3 | 1.0002 | 1.23 | 1.0004 | 1.73 |
| 4 | 1.0010 | 1.82 | 1.0087 | 2.39 |
| 6 | 1.0232 | 1.96 | 1.1078 | 2.90 |
| 8 | 1.0641 | 2.00 | 1.1949 | 3.18 |

Lower envelope of τ⊥/max(MT,ML) against r = ⟨E−E₀⟩/ΔE:
- r ≈ 1: 1.0002;
- r ∈ [1.05, 3]: within 1–2% of 1;
- r < 0.95: ≥ 1.18, but only sparsely sampled.

**Levitin–Toffoli check.** I built two explicit 3-level families with an exact zero (construction in the docstring of `lt_families`).

| family | r = ⟨E−E₀⟩/ΔE | τ⊥/max as ε goes 1e-2 → 1e-5 |
|---|---|---|
| I (ε weight at high energy) | → 0.707 | 1.094 → 1.003 |
| I | → 0.45 | 1.174 → 1.006 |
| II (ε weight at the ground, pair raised) | → 2 | 1.008 → 1.00001 |
| II | → 6 | 1.155 → 1.0002 |

So the unified bound is approached with ⟨E−E₀⟩ ≠ ΔE, but never reached at finite ε. This is consistent with Levitin–Toffoli's abstract. **VERIFIED** for these r values; the constructions are mine, LT's own family is to verify.

### 2.2 Which states saturate (summary)

| bound | saturated (at the stated fidelity) by | status |
|---|---|---|
| MT, orthogonality | only equal-weight superpositions of two energy levels (any two, any degeneracy) | ESTABLISHED (standard; e.g. LT 2009, Deffner–Campbell review arXiv:1705.08023); VERIFIED here (random d = 2 min 1.0000; adversarial collapses onto these) |
| MT-gen, any F | the same equal-weight two-level states, at every instant up to orthogonality (great circle on the Bloch sphere). Every state saturates to first order as F → 1 | VERIFIED |
| ML, orthogonality | only equal-weight two-level states whose lower level is the ground state of H | ESTABLISHED (ML 1998); proof in §2.3; VERIFIED (ε-table) |
| ML-gen, F > 0 | only two-level states containing the ground level, with excited weight p*(F) (0.165, 0.360, 0.457, 0.487 at F = 0.5, 0.1, 0.01, 0.001). Equal weights do **not** saturate ML-gen at F > 0 | ESTABLISHED (Hörnedal–Sönnerborn 2023: "partly grounded effective qubit"); VERIFIED |
| max(MT,ML), ⟨E−E₀⟩ ≠ ΔE | nothing; approached by families (§2.1) | ESTABLISHED (LT 2009); VERIFIED for r ≈ 0.45, 0.71, 2, 6 |

### 2.3 Proof for the two-level case (and why ML needs the ground state)

**Setup.** Let |ψ₀⟩ = √(1−p)|0⟩ + √p|1⟩, with H|j⟩ = E_j|j⟩ and E₁ > E₀. Write ω = (E₁−E₀)/ħ and φ = ωt.

**(i) Fidelity.** A(t) = e^{−iE₀t/ħ}[(1−p) + p·e^{−iφ}], so

  F = |A|² = (1−p)² + p² + 2p(1−p)cos φ = 1 − 4p(1−p)·sin²(φ/2).

**(ii) When orthogonality is possible.** F = 0 requires 4p(1−p)·sin²(φ/2) = 1. Both factors are ≤ 1, so this needs p = ½ and φ = π (first time). Hence t⊥ = πħ/(E₁−E₀). For p ≠ ½, F_min = (1−2p)² > 0 and the state is never orthogonal.

**(iii) MT is saturated.** ΔE² = p(1−p)(E₁−E₀)², so at p = ½, ΔE = (E₁−E₀)/2 and πħ/(2ΔE) = πħ/(E₁−E₀) = t⊥.

**(iv) ML is saturated only if E₀ is the ground energy.**
- ⟨E⟩ − E₀ = p(E₁−E₀) = (E₁−E₀)/2 at p = ½, so πħ/(2⟨E−E₀⟩) = t⊥: saturated, *if E₀ is the ground energy of H*.
- If the true ground energy is E_g = E₀ − ε with ε > 0 (and unoccupied), the dynamics is unchanged, because A depends only on E₁ − E₀.
- But ⟨E − E_g⟩ = ε + (E₁−E₀)/2, so t⊥/t_ML = 1 + 2ε/(E₁−E₀) > 1.
- So ML compares the evolution with the energy *above the ground state*. Energy stored in an unused offset buys no speed. MT is shift-invariant and does not care.

**(v) MT-gen is saturated at every instant only for p = ½.**
- At p = ½, |A| = |cos(φ/2)|, so L(t) = arccos|cos(φ/2)| = φ/2 = ΔE·t/ħ for φ ≤ π. The equality holds at every instant.
- On the Bloch sphere: the Bloch vector of (|0⟩+|1⟩)/√2 runs along a great circle at angular speed ω = 2ΔE/ħ, and the Bloch angle is 2L.
- For p ≠ ½ the Bloch vector runs on a small circle. The arc length 2ΔE·t/ħ is then strictly longer than the geodesic angle 2L for t > 0, so the inequality is strict.

**(vi) ML-gen.**
- Two-level states with the ground level occupied have ⟨E−E₀⟩·t/ħ = p·φ.
- The first time they reach fidelity F satisfies 4p(1−p)·sin²(φ/2) = 1 − F with φ ∈ [0, π].
- α(F) is by definition the minimum of p·φ over p. So the bound is attained exactly at p = p*(F).
- That no *multi-level* state beats it is the content of Hörnedal–Sönnerborn 2023. I tested this, not proved it: 8400 random states plus the adversarial search, no counterexample.

**Why only two-level states (general d, sketch).**
- *ML.* Measure energies from the true ground (E_g = 0). Margolus–Levitin use cos x ≥ 1 − (2/π)(x + sin x) for x ≥ 0, with equality only at x = 0 and x = π. Applied to x_n = E_n·t/ħ:

  Re A ≥ 1 − (2/π)·⟨E⟩t/ħ + (2/π)·Im A.

  At A = 0 this gives t ≥ πħ/(2⟨E⟩). Equality needs every occupied level at x_n ∈ {0, π}. So only two levels are occupied: E = E_g (x = 0 is the ground state itself, because x is measured from the true ground energy) and E = E_g + πħ/t. Then A = 0 forces equal weights.

  This is the clean reason ML saturation needs the ground state. (The cosine inequality is from ML 1998; the equality-case argument is standard. I checked numerically on x ∈ [0, 200], step 1e-4, that the minimum is 0 and that equality holds only at x = 0 and x = π.)
- *MT.* MT follows from the Robertson inequality |d⟨P⟩/dt| ≤ 2ΔP·ΔE/ħ with P = |ψ₀⟩⟨ψ₀|. Saturation at all times needs (P−⟨P⟩)|ψ_t⟩ ∝ (H−⟨H⟩)|ψ_t⟩. That confines the motion to span{|ψ₀⟩, H|ψ₀⟩}, an effective two-level system. Then (v) forces equal weights.

  This is the standard argument (ESTABLISHED; I give only the sketch). The adversarial search, which always collapses to two equal-weight levels, is consistent with it.

### 2.4 The "π line" figure: `figures/k4/sa1_pi_line.png`

**Left panel (Mandelstam–Tamm plane).**
- x = ΔE·t/ħ, y = L = arccos√F.
- The MT bound is the line y = x up to y = π/2 (orthogonal = Bloch angle π), then flat.
- Every trajectory stays on or below it.
- The equal-weight two-level trajectory (thick black) runs *on* the line up to (π/2, π/2) and then reflects.
- Random states (d = 2, 4, 64) peel off below; d = 64 hugs the line longer.
- Clock states (N = 3, 8, 64) and tuned 3–6-level states reach exactly π/2, but further right: at x = π/2 × (their τ/MT ratio).

**Right panel (Margolus–Levitin plane).**
- x = ⟨E−E₀⟩·t/ħ, with the ML-gen boundary curve L_ML(x) = arccos√(α⁻¹(x)). The curve is not a line: it rises like √x near 0 and reaches π/2 at x = π/2.
- The equal-weight trajectory touches the curve only at (π/2, π/2).
- The ML-optimal two-level state for F = 0.1 (p = 0.36, green) touches it at L = arccos√0.1 (circled).

---

## 3. H5: mixed states, unitary evolution (`sa1_mixed.py`)

### 3.1 Purification argument for the mixed ML bound (derivation, here)

**Setup.** Let |Ψ₀⟩ = Σ√λ_k |k⟩|k⟩_anc be a purification of ρ₀, evolved with H ⊗ 1.

**Step 1: Uhlmann's theorem.** F(ρ₀, ρ_t) = max over purifications of |⟨Ψ₀|Ψ_t⟩|² ≥ |⟨Ψ₀|(U_t ⊗ 1)|Ψ₀⟩|². So the Bures angle is bounded by the Fubini–Study angle of the purified path: A(t) ≤ L_pur(t).

**Step 2: the purified state's energies.** The purified state has
- ⟨H ⊗ 1⟩ = tr(ρ₀H),
- the same ground energy E₀,
- variance ΔH².

**Step 3: apply the pure-state bounds.** Pure-state MT-gen gives L_pur(t) ≤ ΔH·t/ħ, which is Uhlmann's bound. Pure-state ML-gen gives α(F_pur(t)) ≤ (tr ρ₀H − E₀)·t/ħ. Since α is decreasing and F_pur ≤ F_Uhlmann:

  t ≥ ħ·α(F(ρ₀,ρ_t)) / (tr ρ₀H − E₀).

### 3.2 Numerics

**Setup.**
- 3000 samples: d ∈ {2, 3, 4, 8, 16}, GUE Hamiltonians, 200 samples per (d, ensemble).
- Ensembles:
  - HS: Hilbert–Schmidt random, full rank;
  - rank-⌊d/2⌋: these are pure for d = 2, 3, and are excluded from the "strictly mixed" minima;
  - depolarised: (1−q)|ψ⟩⟨ψ| + q·𝟙/d.
- Uhlmann fidelity via eigenvalues of √ρ₀·ρ_t·√ρ₀.
- First crossing by root-finding, same grid logic as for pure states.

**Result.** Zero violations for all three bounds (MT-Uhlmann, MT-QFI, ML-purification), all ensembles and targets. **VERIFIED.**

Minimum ratio over strictly mixed samples:

| F* | n | MT-Uhlmann | MT-QFI | ML-purif |
|---|---|---|---|---|
| 0.9 | 2291 | 1.0035 | 1.0002 | 1.117 |
| 0.5 | 1414 | 1.0054 | 1.0014 | 1.028 |
| 0.1 | 130 | 1.0116 | 1.0076 | 1.079 |
| 0.01 | 8 | 1.176 | 1.174 | 2.18 |

**How tight.**
- Medians at F* = 0.5:

  | ensemble | MT-Uhlmann | MT-QFI | ML |
  |---|---|---|---|
  | HS | 2.66 | 1.78 | 7.4 |
  | depolarised | 1.32 | 1.10 | 4.0 |

- The QFI version is always tighter. Median F_Q/(4ΔH²) = 0.41 (HS), 0.77 (rank-d/2), 0.26 (depolarised).
- Reason: classical mixing inflates ΔH without producing any motion. A thermal state has a large ΔH and does not move at all.

**Mixedness ceiling.**
- A unitary can never push the fidelity below F_floor = (Σᵢ √(λᵢ↓·λᵢ↑))², the eigenvalues paired largest with smallest.
- Checked: F_min < F_floor in 0/3000 samples. Median floor 0.22 for HS, 0.67 for depolarised.
- Full-rank states never reach Bures angle π/2: Fmin < 1e-6 in 0/2000 full-rank samples.
- The depolarised states reach their floor (median F_min/F_floor = 1.001).
- I believe this min-fidelity-over-the-unitary-orbit formula is known from the literature on fidelity between unitary orbits (Markham, Miszczak, Puchała, Życzkowski, PRA 77, 042111 (2008), **to verify**). Here it is **VERIFIED numerically** as a lower bound, not proved.
- For the qubit (1−q)|+⟩⟨+| + q·𝟙/2: F_min = 1 − (1−q)², so the largest Bures angle reachable is arcsin(1−q) < π/2. Analytic and VERIFIED: the left panel of `figures/k4/sa1_mixed.png` shows the plateaus at 1.120 (q = 0.1), 0.775 (q = 0.3), 0.412 (q = 0.6) and 0.100 (q = 0.9).

**A mixed state that saturates everything.** ρ₀ = (1/m)Σ_k|+_k⟩⟨+_k| in m disjoint, degenerate two-level blocks with the same gap. It is orthogonal at t = π/ω, and τ/MT-Uhlmann = τ/MT-QFI = τ/ML = 1.00000000 for m = 1, 2, 3. **VERIFIED.**

So mixed states *can* change by 100% at the pure-state π price, but only if every component is itself a saturating two-level superposition with a common gap. **NEW-OBSERVATION**, elementary, high confidence.

---

## 4. H5: open qubit dynamics (`sa1_open.py`, qutip 5.3.1, mesolve atol 1e-12 / rtol 1e-10)

**Convention.** e = basis(2,0) (σ_z = +1), g = basis(2,1), and σ₋ = sigmam() maps e → g (checked).

**What "100% change" means here.** The initial state is pure, so F(t) = ⟨ψ₀|ρ_t|ψ₀⟩ and "100% change" means F = 0.

**(a) Amplitude damping from |e⟩** (γ = 1, c = √γ·σ₋).
- F(t) = e^{−γt} (max deviation 4.9e-11). F > 0 for all finite t (F(12) = 6e-6): 100% change only as t → ∞. **VERIFIED.**
- Deffner–Lutz, operator norm: τ_QSL/τ = 1.00000 at F* = 0.9 … 0.001, i.e. exactly saturated. Reason: ‖ρ̇‖_op = γe^{−γt}, so ∫‖ρ̇‖ = 1 − e^{−γτ} = sin²L.
- DL trace norm: 0.5.
- del Campo: ‖𝓛†ρ₀‖_HS = γ, ratio (1−e^{−γτ})/(γτ) = 0.949, 0.721, 0.391, 0.215, 0.145, matching the prediction to 5 digits.
- All **VERIFIED**. This reproduces Deffner–Lutz's statement that the op-norm bound is attained for Markovian decay (their damped Jaynes–Cummings plateau).

**(b) Rabi drive H = (Ω/2)σ_x from |g⟩, Ω = 1.**

*Unitary case.* The π-pulse reaches F = 0 at Ωt = π exactly. This saturates both MT and ML (ΔE = ⟨E−E₀⟩ = Ω/2).

*With dephasing* (c = √(γφ/2)·σ_z, coherence decay rate γφ):
- The first-dip fidelity is F_dip > 0 for every γφ > 0. The weak-noise estimate (1 − e^{−πγφ/2Ω})/2 matches the numerics. **VERIFIED.**

  | γφ/Ω | F_dip (numerics) | weak-noise estimate |
  |---|---|---|
  | 0.01 | 0.00779 | 0.00779 |
  | 0.1 | 0.0728 | 0.0727 |
  | 0.5 | 0.278 | 0.272 |
  | 1 | 0.418 | 0.396 |

- For small noise, F_dip ≈ πγφ/(4Ω).
- For γφ ≥ 2Ω (critical damping of the Bloch z-component) there is no dip at all: F falls monotonically to ½. The best possible is then a "50% change".

*The price in time.*
- The dip time hardly moves (Ωt_dip = 3.1455 at γφ = 0.1Ω). The noise does not delay the flip; it removes the end point.
- Time to reach F* = 0.1, relative to the unitary time:

  | γφ/Ω | 0.01 | 0.02 | 0.05 | 0.1 | ≥ 0.2 |
  |---|---|---|---|---|---|
  | τ(0.1)/τ_U | 1.009 | 1.018 | 1.049 | 1.116 | never |

- F* = 0.01 is never reached for γφ ≥ 0.05Ω.
- Rule of thumb from the estimate: target F* is reachable only while γφ/Ω ≲ 4F*/π.

*With decay towards the initial state* (c = √γ·σ₋): F_dip = 0.109 (γ = 0.1Ω), 0.286 (0.3Ω), 0.637 (1.0Ω). With dephasing 0.1 plus decay 0.1: 0.175.

*Bound checks* (max over every 0 < τ ≤ 3π/Ω of τ_QSL/τ; it must be ≤ 1). All bounds hold. **VERIFIED.**

| case | DL-op | DL-tr | del Campo |
|---|---|---|---|
| unitary | 0.7246 | 0.3623 | 0.512 |
| dephasing 0.05 … 1.0 | 0.706 … 0.723 | 0.353 … 0.361 | 0.30 … 0.50 |
| decay 0.1 / 0.3 / 1.0 | 0.711 / 0.681 / 0.570 | 0.355 / 0.341 / 0.285 | 0.46 / 0.35 / 0.13 |

At the unitary π-pulse itself the analytic values hold to 5 digits:
- DL-op = 2/π = 0.6366;
- DL-tr = 1/π;
- del Campo = 1/(√2·π/2) = 0.4502.

**(b′) Drive from |e⟩ plus decay towards |g⟩ (dissipation helps).**

| γ/Ω | F_dip | Ωt at the dip |
|---|---|---|
| 0.3 | 0.177 | 2.59 |
| 1 | 0.171 | 1.88 |
| 3 | 0.064 | 1.28 |

- At γ = 3Ω, F = 0.1 is reached at τ = 0.80/Ω, faster than the unitary π-pulse time to F = 0.1 (2.50/Ω). The bath supplies the "speed".
- The open-system bounds account for this through ‖ρ̇‖, which includes the dissipator: DL-op ratio 0.962 there.
- F still never reaches 0. **VERIFIED.**

---

## 5. Predictions vs results (from the scratchpad entry at 13:13)

**P1 (no violations): CONFIRMED.**
- 0 / 8400 random pure states.
- 0 / 1600 tuned states.
- 0 / 3000 mixed states.
- Adversarial search: min 1 − 2.7e-13.

**P2 (tightness): partly right.**
- Right: large-d MT 1.02–1.06 at F* = 0.5 (measured 1.029); ML 2–2.5 at F* = 0.01 (measured 2.45).
- Wrong: the *pooled* median τ/MT at F* = 0.01 is 1.84, not 1.1–1.2. Small-d states that reach 0.01 do so late, after several oscillations. Only d ≥ 32 gives 1.2–1.3.

**P3 (clock): CONFIRMED** exactly: 2(N−1)/N, 2√((N²−1)/3)/N → 2/√3, and MT is the binding bound for N ≥ 3.

**P4 (mixed): CONFIRMED.** Bounds hold, full-rank states are never orthogonal, F_min ≥ F_floor.

**P5 (open): CONFIRMED.**
- DL-op saturated (1.00000) for decay.
- del Campo formula exact.
- F_dip formula good to ≈ 1% for γφ ≤ 0.3Ω.
- DL-op at the π-pulse = 2/π.

---

## 6. Surprises, caveats, what failed

1. **Nothing was refuted at the level of the bounds.** What *is* refuted is the naive reading "a 100% change costs exactly πħ/2 of energy × time" (**REFUTED** as a universal statement):
   - It is a lower bound, reached only by equal-weight two-level states (with the ground level, for ML).
   - Generic pure states in d ≥ 3 never become exactly orthogonal.
   - Mixed full-rank states, and qubits with any dephasing or decay, cannot reach 100% change at all.
2. **Clock states.** The intuitive "N-level clock is ML-limited, ratio 2" is true for ML. But the MT bound is the stronger constraint, and the clock sits only 15.5% above it.
3. **The π comes from measuring change as an angle.** It is not universal across bound types. **NEW-OBSERVATION**, elementary but worth stating for the π-idea:
   - Deffner–Lutz's sin² form has no π in it: 1 − F ≤ ∫‖ρ̇‖_op dt. For unitary dynamics this gives the orthogonality price ΔE·t/ħ ≥ 1, not π/2.
   - The π/2 appears only in geodesic (angle) bounds: MT-gen, Bures, ML-gen through arccos.
   - So "π = 100%" is precisely "orthogonal = a quarter turn (π/2) in Hilbert space = a half turn (π) on the Bloch sphere". It is a geometric statement.
4. **Open systems can beat the unitary π-price** (case b′). The extra "speed" comes from the bath, and is captured by ‖ρ̇‖. Do not compare open-system times with ΔE of the system Hamiltonian alone.
5. **Possible numerical blind spots.**
   - First-crossing detection uses a 48-points-per-period grid plus local refinement of near-target dips. A dip narrower than the grid that misses the 0.05 margin could make τ too large. That would only *increase* ratios, never create a false violation.
   - The "global minimum in the window" ratios (median 40–66) mainly reflect the window length (400/ΔE), not physics. Use the first-crossing numbers.
6. **Not tested:** Taddei et al. 2013 (needs an environment model); non-Markovian dynamics (Deffner–Lutz's speed-up); time-dependent driving.

---

## 7. Files

**Scripts** (run from the project root with `.venv/bin/python experiments/k4/<name>.py`):

| script | contents | runtime |
|---|---|---|
| `experiments/k4/sa1_qsl.py` | library: α(F) (Hörnedal–Sönnerborn), fidelity, first-crossing finder, ensembles | – |
| `experiments/k4/sa1_pure_random.py` | H1 task 1 | 31 s |
| `experiments/k4/sa1_orthogonal.py` | H1 tasks 2–4: two-level, clocks, tuned zeros, Levitin–Toffoli families, π-line figure | 1.3 s |
| `experiments/k4/sa1_adversarial.py` | adversarial search | 52 s |
| `experiments/k4/sa1_mixed.py` | H5 task 5 | 22 s |
| `experiments/k4/sa1_open.py` | H5 task 6 | 9 s |

**Figures** (all looked at):

| figure | what it shows |
|---|---|
| `figures/k4/sa1_pi_line.png` | headline: MT plane (the π line) + ML plane |
| `figures/k4/sa1_tau_vs_bound.png` | log–log τ vs bound, 8400 states |
| `figures/k4/sa1_mixed.png` | noisy-qubit ceiling + ratio ECDFs for mixed states |
| `figures/k4/sa1_open.png` | driven qubit with noise, F_dip vs γφ, open-system bound ratios |
