# K8.sa1: Part A (rings), report

Subagent sa1 of K8. Items A1 (spinor ring with a π holonomy), A2 (self-stressed charged ring) and A3 (charged string loop).
**Status:** all three items done. Nothing was deferred except the optional 3D toroidal well (see "Deferrals").

## Plain-language summary
- **A1.** A *spinning* charged particle on a ring already carries a "half turn per trip". Seen from a frame that turns with the ring, its wave comes back as minus itself after one trip, and that is exactly what spin ½ is.
  - Adding a second π twist (half a flux quantum through the hole) does not help. The two halves add to a full turn, and the ring's angular momentum becomes a whole number (0 or 1), so spin ½ is lost.
  - Without the extra twist, the ring has spin ½. Its g-factor is g = 2 only when the ring is wide and slow (non-relativistic). It falls to g_E = 1 + 2/π ≈ 1.64 when the ring is thinner than ħ/mc.
  - What sets g is the ring's *width*, not its radius. One exact rule governs all of it: g_E = 1 + ⟨σ_z⟩/(2J).
  - A ring made of spinless charge, K5's π ring, has g = 1 in every size, as K5 found.
- **A2.** K5's toy has light-speed charged energy held by a string. Adding its own electric and magnetic forces moves g from 2 to 2 + 4α/π = 2.0093.
  - The dependence on wire thickness cancels exactly in the thin-wire limit.
  - This is not the electron's anomaly: it is 4× too big. It is simply the generic size of an electromagnetic self-energy effect.
- **A3.** A quantised *bosonic* string loop never has spin ½; that needs fermions on the string (superstrings). For charged open-string states, the literature reports g = 2 at tree level.
  - Classically, a rotating string with charges at its light-speed ends also has g = 2.
  - K5's string toy turns out to be a known object, a "chiral vorton".

## A1: spinor ring with a π holonomy

### Model and definitions
- **Units.** ħ = c = m = 1, so lengths are in λ̄_C = ħ/(mc). The charge is q = +1; the electron (q = −e) only flips the sign of μ, and g is unchanged.
- **Hamiltonian.** H = σ_x Π_x + σ_y Π_y + m(r) σ_z, with Π = p − qA.
  - m(r) = m inside the annulus R − w/2 < r < R + w/2, and M → +∞ outside (same sign as m).
  - The flux through the hole is q A_φ = α/r, with α = qΦ/(2πħ), so α = ½ ⇔ Φ = Φ₀/2 = h/(2q). The field is zero in the annulus.
- **Spin and J.** The rotation generator is J_z = L_z + σ_z/2. This is fixed by rotation invariance of H, not by a representation choice.
  - The genuine choice is the sign of m. For m > 0, positive-energy states have their large component in the σ_z = +1 slot ("spin up") and J = +½ in the ground state. m < 0 gives the mirror image: J and μ flip, and g is the same.
  - Eigenstates are ψ = (f e^{i(j−½)φ}, i g e^{i(j+½)φ}) with j ∈ ℤ + ½.
- **Gauge invariance.** The kinetic angular momentum J_kin = r × (p − qA) + σ_z/2 has the sharp value ν = j − α. The canonical J_can = j differs by qΦ/(2πħ), which is ½ at Φ₀/2.
  - J_can is not gauge invariant: the singular gauge transformation e^{iφ/2} shifts it by ½.
  - The difference is usually read as the field angular momentum of the charge + flux-tube system. It belongs to the composite, not to the particle. Its derivation via P_field = qA(r_q) is "standard, source to verify"; idealised infinite solenoids have known subtleties.
  - g below uses J_kin. J_can numbers are in the CSV.
- **Radial equations** (derived in sa1_ringcore.py):
  - g′ + (ν+½)g/r = (E−m)f and f′ − (ν−½)f/r = −(E+m)g;
  - inside, f = A J_{ν−½}(kr) + B Y_{ν−½}(kr) and g = k/(E+m)·[A J_{ν+½} + B Y_{ν+½}].
- **Infinite-mass walls:** g = −f at r₁ and g = +f at r₂, i.e. ψ₂/ψ₁ = i e^{iθ_n} with θ_n the outward-normal angle.
  - This is the Berry–Mondragon "neutrino billiard" form (Proc. R. Soc. A 412, 53 (1987); I did not read the paper, so the form is to verify there).
  - I derived it as the M → ∞ limit of a mass step with exact Bessel-I/K continuation. E(M) − E_∞ ≈ −1.52/M, and g/f → ∓1 (check (a)).
- **Observables.**
  - Current: j = q ψ†σψ, so j_φ = 2q f g.
  - Moment: μ = ½∫(r × j)_z d²r = 2πq ∫ r² f g dr.
  - g-factors: g_rest = 2mμ/(qJ) and g_E = 2Eμ/(qJ) (K5's convention: E = total energy). μ_B = q/(2m).

### Exact identity (the key result)
**{H, (r × σ)_z} = 2(L_kin + σ_z).** This holds for any A(x, y) and any mass profile m(x, y); sympy proved it in check (i).
- σ_φ ψ satisfies the same wall condition, so for every eigenstate
  **μ = (q/2E)⟨L_kin + 2S_z⟩, i.e. g_E = 1 + ⟨σ_z⟩/(2J_kin).**
- Verified on 40 random states (sizes, flux, partial waves, radial excitations) to 1.1e-13.
- The same algebra holds in 3D: {H, (r×α)_z} = 2(L_kin,z + Σ_z) for H = α·Π + β m(x) (sympy).
  - A massless 3D cavity with the MIT-bag wall gives μ = 0.202296 qR and g_E = 1 + ⟨Σ_z⟩ = 1.653.
  - μ equals the bag-model expression (R/12)(4ω−3)/(ω(ω−1)) at ω = 2.0428, a formula I recall from the bag literature (to verify).
- **Reading.**
  - The "1" is K5's theorem that charge riding with energy gives g = 1 (K5 claim 12).
  - The spin adds ⟨σ_z⟩/(2J). For J = ½, g_E = 1 + ⟨σ_z⟩ ≤ 2, with g_E = 2 iff ⟨σ_z⟩ = 1 (pure upper component, the non-relativistic limit).
  - This is the 2D counterpart of K5's packet result (claims 23–24) that μ → μ_B only for wide, slow states.
- **Status.** VERIFIED. NEW-OBSERVATION for this program, though very likely known in some form (MIT-bag / Dirac-in-scalar-potential literature); not claimed as new physics.

### (ii) The geometric spin-connection π is not an extra knob
- **Tangent frame.** Write ψ = e^{−iσ_zφ/2} χ. Then σ·p becomes σ_x(−i∂_r − i/(2r)) + σ_y(−i∂_φ)/r (sympy, check (i)).
  - Here −i/(2r) is the spin connection, and e^{−iσ_z·π} = −1.
  - So a single-valued ψ has an **antiperiodic** tangent-frame χ ∝ e^{iνφ} with ν = J_kin ∈ ℤ + ½.
- **Consequences.**
  - The geometric π per turn *is* the half-integer J of 2D Dirac states. This is K3 claim 15: the great-circle Berry π equals R_z(2π) = −1 seen in the co-rotating frame.
  - Asking for an *extra* π (periodic χ) is the singular gauge transformation e^{iφ/2}, i.e. exactly the AB flux Φ₀/2.
  - So (i) and "extra (ii)" are one knob. The total holonomy is π (spin) + π (flux) = 2π ≡ 0, and J_kin becomes an integer.

### Methods and checks (`sa1_checks.py`, log `sa1_checks_log.txt`)

| check | result |
|---|---|
| (a) BC = M → ∞ limit of a mass step | M·(E − E_∞) → −1.525 (ν = ½), −1.510 (ν = −½), −1.522 (Φ₀/2, ν = 0); g/f → ∓1 |
| (b) independent staggered finite-difference radial solver at finite M | FD vs finite-step Bessel E: diff ≤ 5.7e-7 (M = 25…200, Richardson in h). FD μ (direct and −dE/dB) extrapolated in 1/M vs exact infinite-mass μ: 1.1e-6, −1.6e-7, 2.3e-6. Note: the FD wall error is first order in M·h, so M·h ≤ 0.01 is needed |
| (c) Hellmann–Feynman dE/dα = −⟨σ_φ/r⟩ | ≤ 6e-10 |
| (d) identity 2Eμ/q = J_kin + ⟨σ_z⟩/2 | 40 random states, max deviation 1.1e-13 |
| (e) thin-ring theory: strip mode tan(kw) = −k/m, E² = m² + k² + κ² (κ-independent; derived analytically) | annulus at R = 200…2000 matches E to ≤ 1e-7 (ν = ½); g_E = 1 + ⟨σ_z⟩_strip/(2J) to 6 digits. Massless strip ⟨σ_z⟩ = 2/π exactly; NR strip → 1 |
| (f) NR limit vs Schrödinger/Pauli annulus (Dirichlet), μ_Pauli = μ_B(l_kin + 2s_z) | (E−m)/E_Schr − 1 ∝ w^−0.99 (first order: infinite-mass walls act as Robin walls); μ − μ_Pauli ∝ w^−1.94 (second order). At w = 200 λ̄_C: μ = 0.99982 μ_B (Pauli 1), 1.49976 (1.5), 0.49988 (0.5) |
| (g) pitfall: wall mass of opposite sign | M = −30: 2 in-gap states (E = ±0.96…0.98); M = +30: none. Our convention avoids edge states |
| (h) intrinsic 1D Dirac ring; Klein–Gordon ring + Φ₀/2 | g_E = 1.000000000000 exactly in both; g_rest = m/E |
| (i) symbolic identities (2D, 3D, tangent frame) | all residuals 0 |
| (j) 3D MIT-bag-type cavity | 2Eμ/q = J_z + ⟨Σ_z⟩/2 = 0.8264947771 (both sides) |

### Results (`sa1_scan.py`, data `sa1_ring_g_data.csv`, figure `figures/k8/sa1_ring_g.png`)

**Ground states, ring shape fixed at w = 0.4 R** (R in λ̄_C):

| R | J (no flux) | E/mc² | μ/μ_B | ⟨σ_z⟩ | g_E | g_rest | Φ₀/2: ground J_kin | its μ/μ_B | Φ₀/2, J_kin = 1: g_E | g_rest | spinless π ring g_rest (g_E = 1) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 200 | +½ | 1.0007 | 0.99889 | 0.9993 | 1.99927 | 1.99777 | 0 | 0.49926 | 1.49963 | 1.49851 | 0.99923 |
| 50.2 | +½ | 1.0110 | 0.98425 | 0.9901 | 1.99014 | 1.96850 | 0 | 0.48964 | 1.49505 | 1.47871 | 0.98799 |
| 12.6 | +½ | 1.1297 | 0.84895 | 0.9181 | 1.91808 | 1.69790 | 0 | 0.40598 | 1.45863 | 1.29025 | 0.84879 |
| 3.17 | +½ | 1.9407 | 0.45385 | 0.7615 | 1.76153 | 0.90769 | 0 | 0.19585 | 1.37827 | 0.70670 | 0.37384 |
| 1.59 | +½ | 3.1415 | 0.27144 | 0.7055 | 1.70548 | 0.54288 | 0 | 0.11213 | 1.34899 | 0.42598 | 0.19797 |
| 0.501 (= ħ/2mc) | +½ | 8.4609 | 0.09803 | 0.6589 | 1.65886 | 0.19606 | 0 | 0.03892 | 1.32440 | 0.15472 | 0.06372 |
| 0.100 | +½ | 39.819 | 0.02059 | 0.6398 | 1.63982 | 0.04118 | 0 | 0.00804 | 1.31429 | 0.03257 | 0.01273 |

- **Every one of 52 configurations has the same ground state:** J = +½ without flux (J = −½ is higher), and J_kin = 0 with Φ₀/2 (J_kin = 1 is higher). This covers both w = 0.4R and the fat ring w = 1.6R.
  - The Φ₀/2 doublet splitting is tiny in the NR limit: 1.4e-7 mc² at R = 100.
- **Thin rings: the width sets g.** At R = 20 and at R = 1:
  - w = 0.003: g_E = 1.63700 for both radii (thin limit 1 + 2/π = 1.63662); with Φ₀/2 and J_kin = 1, 1.31850 (1 + 1/π = 1.31831); g_rest = 0.0033.
  - w = 30, R = 20: g_E = 1.99564, g_rest = 1.98630.
  - 2/π is the massless strip's ⟨σ_z⟩ = sin(kw)/(kw) at kw = π/2. It is a mode-shape number, not a meaningful π.
- **Fat ring** (w = 1.6R): g_E = 1.99996 (R = 200) down to 1.62105 (R = 0.1).
- **Reference rings.**
  - Intrinsic 1D Dirac ring: g_E = 1 exactly, g_rest = m/E = 0.708 at R = ħ/2mc. With Φ₀/2 its ground state has J = 0 and μ = 0.
  - Spinless π ring (Klein–Gordon + Φ₀/2): J = ±½ doublet, g_E = 1 exactly, reproducing K5/E5. Its g_rest = m/E → 1 only in the NR limit.
- **Canonical bookkeeping** (Φ₀/2 ground state): J_can = ½ and 2Eμ/(q·½) = ⟨σ_z⟩, i.e. 0.9993 (R = 200) to 0.640 (R = 0.1). Read with J_can, this state looks like a "g = 1 spin-½ ring" in the NR limit. The ½ is the charge–flux composite's field angular momentum, not the particle's.

### Interpretation
1. **Does a π holonomy make g = 2? No.**
   - A spinor already carries the spin-connection π.
   - Adding the AB π cancels it. J_kin becomes 0 or 1, the ground state has J_kin = 0 with μ ≠ 0 (μ_B/2 in the NR limit), and the lowest J_kin = 1 state has g_E = 1 + ⟨σ_z⟩/2 ≤ 3/2.
2. **The plain spinor ring has J = ½ and g ≤ 2.**
   - g = 2 holds only in the NR limit, and there it is the ordinary Pauli spin moment of an l = 0 state: the ring's orbital motion contributes nothing.
   - For rings thinner than λ̄_C, the particle is relativistic in the transverse direction, ⟨σ_z⟩ → 2/π, and g_E → 1.64; g_rest → 0 because E ≫ m.
3. **The zero-width limit of the 2D annulus (g_E → 1 + 2/π) is not the intrinsic 1D Dirac ring (g_E = 1).** The 2D ring keeps a transverse spin texture of size ⟨σ_z⟩ = 2/π.
4. **The π-per-trip of the spinor ring is a phase in the angle (e^{iνφ}, ν = ½), not E·T_trip/ħ.** The latter depends on R and has nothing to do with π here. E5's ring identity "π per trip ⇔ J = ħ/2" (K5 claim 16) requires light-speed circulation. The spinor ring gets J = ½ from the spin, at any speed.

## A2: the self-stressed charged ring (`sa1_a2_selfstress.py`, log + `sa1_a2_selfstress_table.csv`)

**Model.** K5's toy, unchanged except for its own EM fields:
- Null energy E_n carries the charge q at speed c on a torus of major radius R and minor radius a. The charge is either on the tube surface (S) or uniform in the tube (U); the null energy has the same distribution.
- A static, uncharged string binder sits at R with tension τ = energy density, the dominant-energy-condition limit (a Nambu–Goto string).
- Added: Coulomb energy U_E, magnetic energy U_B, field angular momentum L_f, and EM stresses.
- Imposed: E_total = mc² and L = ħ/2. Every EM quantity is O(α).

**Equations.**
- von Laue in-plane: 2πRτ = E_n + ∫(T^xx + T^yy)_EM.
- Tracelessness: ∫(T^xx + T^yy)_EM = U_E + U_B − ∫T^zz_EM.
- Virial (∫T^ij_EM = ∫x^i f^j, ESTABLISHED: Laue's theorem): this links the stress integrals to the forces.
- Totals: E = E_n + 2πRτ + U_E + U_B, L = E_n⟨r⟩/c + L_f, μ = qc⟨r⟩_q/2.

**Thin-wire result** (closed forms from K5 a3, plus +¼ internal terms for the uniform case):
- U_E = (αħc/2πR)(Λ + δ) and U_B = (αħc/2πR)(Λ − 2 + δ), with Λ = ln(8R/a) and δ = 0 (S) or ¼ (U). L_f = 2U_B R/c, and ∫T^zz_EM → 0.
- Solving gives R = λ̄_C(1 + 2α/π) and **g = 2 + 4α/π = 2.0092913**, *exactly*. Λ and δ drop out, because U_E − U_B = αħc/(πR) for both distributions and the logs cancel between E_n and L_f.
- The string still carries exactly E/2. The circulating energy is reduced by U_E + U_B; at a/R = 0.01 it turns 0.978π per trip instead of π.

**Forces.**
- The electric and magnetic hoop forces are equal and both outward: (λ²/4πε₀R)(Λ − 1) each.
- The pinch across the wire cancels (E = cB locally for a null current).
- Local hoop balance and von Laue are the same equation. Numerically, Σ r_i F^ρ_i (mutual + self hoop) equals U_E + U_B − T_z to 4e-13 – 1.5e-12 (S, U at a/R = 0.1, 0.01).
- ∫T^zz of the line-source field outside the tube = +2.5e-3, 2.5e-5, 2.5e-7 U_EM at a/R = 0.1, 0.01, 0.001, i.e. ∝ (a/R)².

**Finite thickness** (filament discretisation with exact coaxial-ring kernels; geometric-mean-distance self terms, checked by Monte Carlo; converged to < 1% of the correction):

| a/R | g − (2 + 4α/π), surface | uniform | with a DEC-minimal cross-section binder for T_z (S / U) |
|---|---|---|---|
| 0.3 | −3.9e-4 | −2.0e-4 | −2.0e-4 / −8.4e-5 |
| 0.1 | −5.7e-5 | −2.8e-5 | −2.3e-5 / −9.6e-6 |
| 0.03 | −6.4e-6 | −3.2e-6 | −2.1e-6 / −8.7e-7 |
| 0.01 | −8.3e-7 | −4.2e-7 | −2.3e-7 / −9.7e-8 |

The corrections scale ∝ (a/R)² (times a log) and depend on the distribution only at that order. The toy has no binder inside the cross-section, so it is not defined beyond O((a/R)²) anyway.

**Not a match.**
- (g − 2)/2 = 2α/π = 0.004646, which is 4× Schwinger's α/2π = 0.001161. The sign agreeing is a coincidence of this toy.
- The scale is generic. At L = ħ/2 the circulating energy is ~ħc/(2R), and any EM self-energy is α ħc/R × a geometric factor. Any classical charged structure of size ħ/mc gives (g − 2) = O(α) × geometry; the 1/π comes from the circumference 2πR.
- QED's α/2π comes from a loop correction to a *point* particle, a different mechanism. I do not tune a/R or anything else.
- **Status:** VERIFIED (algebra + independent filament numerics). The physical reading is SPECULATIVE, a toy as in K5.

## A3: quantising a charged string loop

**Literature** (what I actually read; the level is stated):
- **S. Ferrara, M. Porrati, V. L. Telegdi, "g = 2 as the natural value of the tree-level gyromagnetic ratio of elementary particles", Phys. Rev. D 46, 3529 (1992).**
  - Level: abstract page (journals.aps.org, read via a fetch tool that summarised it and allowed one short quote).
  - The abstract says their "natural" coupling "yields, for elementary particles of arbitrary-spin, a gyromagnetic ratio g=2 at the tree level", and that g = 2 "is also found for arbitrary-spin, charged excitations of the open string".
  - The full text was not read.
- **arXiv:hep-ph/0607187, "How Large is the 'Natural' Magnetic Moment?"** (author believed to be B. R. Holstein, to verify).
  - Level: ar5iv full text, relevant sentences extracted by the fetch tool.
  - It cites FPT for the statement that Compton scattering on spin-S targets violates unitarity at ω ~ m unless g = 2.
  - Citing Argyres & Nappi, it says open strings give exact equations of motion for massive charged states of arbitrary spin and "this procedure yields g_S = 2 for all spins".
- **P. C. Argyres & C. R. Nappi, "Massive spin-2 bosonic string states in an electromagnetic background", Phys. Lett. B 224, 89 (1989).**
  - Level: only secondary, via search snippets of later papers (e.g. arXiv:1011.6411, arXiv:2110.07623): a bosonic open string's first massive level (spin 2, D = 26) has g = 2.
- **Chiral strings and vortons.**
  - B. Carter & P. Peter, "Dynamics and integrability property of the chiral string model", Phys. Lett. B 466, 41 (1999). Level: abstract page.
  - J. J. Blanco-Pillado, K. D. Olum, A. Vilenkin, "Dynamics of superconducting strings with chiral currents", Phys. Rev. D 63, 103513 (2001). Level: abstract page + ar5iv vorton section via the fetch tool. It gives static ("vorton") solutions *of any shape* when the null current saturates 4F′²/μ = 1.
  - My reading (to verify): this saturation means current energy per length = string tension, which is exactly K5's string-binder toy with f = ½. **So K5's toy is a chiral vorton.**
  - Carter's review (astro-ph/9712116) reportedly gives J = N·Z for a circular vorton. Level: search snippet only; to verify.
- **Not re-read here; textbook (Polchinski; Green–Schwarz–Witten):**
  - bosonic string states have integer spin, and the closed bosonic string's ground state is a J = 0 tachyon;
  - spacetime fermions need worldsheet fermions (RNS with the GSO projection) or the Green–Schwarz formalism.
  - The massless-endpoint rotating string obeys E² = 2πT J: search snippet of arXiv:1801.00798, which agrees with my calculation below.

**Semiclassics** (`sa1_a3_strings.py`, sympy; flat space, Nambu–Goto tension T):
- **Open rotating rod.** The ends move at c. E = πTl, J = πTl²/(2c) = E²/(2πTc).
  - With the charge at the light-speed ends: **g = 2**.
  - With the charge proportional to energy: g = 1.
- **Closed folded string.** J = E²/(4πTc). Charge proportional to energy: g = 1.
- **Circular closed loop.** A Nambu–Goto circle cannot rotate about its own axis, because tangential motion is unphysical. With a null current u_n = T, it is a static chiral vorton: E = 4πRT, J = 2πR²T/c = E²/(8πTc), and with the charge on the current **g = 2**.
- For J = ħ/2 and E = mc², both g = 2 objects have size λ̄_C, the same as K5.

**Answer.**
- A *bosonic* closed loop has integer J. Its lowest state is J = 0 (tachyonic), so J = ½ is impossible.
- Half-integer J needs worldsheet fermions.
- For charged open-superstring/open-string excitations of any spin, the literature (FPT abstract; Argyres–Nappi via secondary sources) reports g = 2 at tree level.
- Classically, g = 2 appears whenever the charge sits on the light-speed rim with energy inside or in static tension (rod ends, chiral vorton), and g = 1 whenever charge rides with energy. This is the same lesson as K5.
- I did not quantise anything myself.

## Claims ledger

| # | claim | status | evidence |
|---|---|---|---|
| 1 | Infinite-mass BC g = ∓f (inner/outer) is the M → +∞ limit of a same-sign mass step; E(M) − E_∞ ≈ −1.52/M | VERIFIED (BC form as Berry–Mondragon 1987, to verify) | checks (a) |
| 2 | {H, (r×σ)_z} = 2(L_kin + σ_z) (2D) and {H, (r×α)_z} = 2(L_kin,z + Σ_z) (3D, β-type mass) ⇒ μ = (q/2E)⟨L_kin + 2S_z⟩, g_E = 1 + ⟨σ_z⟩/(2J) for every eigenstate | VERIFIED (sympy; 1.1e-13 on 40 states; 3D cavity); NEW-OBSERVATION for us, likely known | checks (d), (i), (j) |
| 3 | The geometric (spin-connection) π per turn is the half-integer J; an "extra" π is gauge-equivalent to AB flux Φ₀/2: one knob, not two | VERIFIED (sympy tangent-frame transform) | checks (i) |
| 4 | With Φ₀/2 the spinor ring's kinetic J is an integer. Its ground state has J_kin = 0 and μ ≠ 0 (→ μ_B/2 NR), so g is undefined. The lowest J_kin = 1 state has g_E = 1.4996 (R = 200) → 1.314 (R = 0.1), with limits 3/2 and 1 + 1/π | VERIFIED | scan, figure (a), (d) |
| 5 | Plain spinor ring: ground J = +½, g_E = 1 + ⟨σ_z⟩ from 1.9993 (R = 200, w = 0.4R) to 1.640 (R = 0.1); g_rest from 1.998 to 0.041. g = 2 only in the NR limit (Pauli spin moment, l = 0) | VERIFIED | scan, figure (a), (b) |
| 6 | For thin rings (w ≪ R), g depends on width only: g_E = 1 + ⟨σ_z⟩_strip/(2J), ⟨σ_z⟩_strip from 1 (mw ≫ 1) to 2/π (mw ≪ 1) | VERIFIED (strip theory derived, 6-digit agreement) | checks (e), figure (c) |
| 7 | Intrinsic 1D Dirac ring and spinless KG π ring: g_E = 1 exactly; the latter reproduces K5's π ring (J = ±½ doublet) | VERIFIED | checks (h) |
| 8 | The w → 0 limit of the 2D annulus (g_E → 1 + 2/π) is not the intrinsic 1D ring (g_E = 1) | VERIFIED | scan + checks (h) |
| 9 | NR limit: Dirac → Pauli μ_B(L + 2S); μ deficit ∝ (λ̄_C/w)², energy shift ∝ λ̄_C/w | VERIFIED | checks (f) |
| 10 | "A π holonomy on a ring of spinors gives J = ½ and g = 2" (K3 #5 guess) | REFUTED: the extra π removes J = ½; without it, g = 2 only non-relativistically and not as a ring effect | claims 3–5 |
| 11 | K5 toy + own EM fields (string at τ = ε, E = mc², L = ħ/2): g = 2 + 4α/π = 2.0092913, independent of ln(8R/a) and of the surface/uniform distribution in the thin-wire limit; finite-a corrections −5.7e-5 / −2.8e-5 at a/R = 0.1, ∝ (a/R)² | VERIFIED (closed forms + filament numerics, force virial = trace virial to 1e-12); physical reading SPECULATIVE | A2 log, table |
| 12 | (g − 2)/2 = 2α/π of this toy is not related to Schwinger's α/2π (factor 4; generic O(α) self-energy scale) | interpretation (no numerology claimed) | — |
| 13 | ∫T^zz_EM → 0 ∝ (a/R)² for a null current (pinch cancels); hoop balance ≡ von Laue | VERIFIED | A2 (2), virial check |
| 14 | Rotating NG open string with charges at its light-speed ends: g = 2 exactly; charge ∝ energy: g = 1; chiral vorton circle: g = 2 | VERIFIED (sympy); probably known, source not found | sa1_a3_strings.py |
| 15 | K5's string-binder toy is the static chiral vorton of the Carter–Peter chiral string model | NEW-OBSERVATION (link); reading of Blanco-Pillado et al.'s condition to verify | literature |
| 16 | Bosonic string loops have integer J (ground J = 0); J = ½ needs worldsheet fermions; open-string charged states have tree-level g = 2 (FPT 1992, Argyres–Nappi 1989) | ESTABLISHED (textbook; FPT at abstract level; A–N secondary) | literature |

## Predictions vs outcomes (posted in the scratchpad at 19:22, before any run)
- **A1-P0** (ii) = half-integer J, the extra π ≡ Φ₀/2: **confirmed** (sympy).
- **A1-P1** intrinsic 1D ring g_E = 1, g_rest = M/E; Φ₀/2 ground J = 0 with μ = 0: **confirmed**.
- **A1-P2** wide/NR ring: J = +½, g → 2 with μ < μ_B: **confirmed**. My sub-claim "deficit O(λ̄_C/w), first order" **FAILED**: the deficit is O((λ̄_C/w)²) (fit exponent −1.94). Only the energy shift is first order.
- **A1-P3** thin ring g_E = 1 + 2s, s = ½ → 1/π, R-independent; g_rest → 0; w → 0 ≠ 1D ring: **confirmed**. Here s = ⟨σ_z⟩/2, which the exact identity makes precise.
- **A1-P4** Φ₀/2: J_kin = 0 ground with μ ≠ 0; J_kin = 1 at 3/2 → 1 + 1/π; ν = 0 below ν = 1; canonical "g" = 2s: **confirmed**.
- **A1-P5** spinless KG π ring g_E = 1: **confirmed**.
- **A2-P** g = 2 + 4α/π, no a/R or distribution dependence at leading order, ∫T^zz → 0: **confirmed**. It falls as (a/R)², faster than my "O(a/R) or smaller".
- **A3-P** integer J for bosonic loops; FPT g = 2; rod with charged ends g = 2; K5 toy = chiral vorton: **confirmed** at the stated reading levels.
- **Process errors found by my own checks.**
  - The first FD check used M·h = 0.4, which gave an O(Mh) wall error. Fixed with M·h ≤ 0.01 plus Richardson.
  - A2 bug: K5's `ring_fields` assumes the source ring at z = 0, and I first passed absolute z. Caught because the force virial and the trace virial disagreed by ~1–4%; they now agree to 1e-12. The numbers above are post-fix.

## Deferrals
- **3D toroidal well for A1: deferred.**
  - The 2D annulus already answers the question exactly. The identity μ = (q/2E)⟨L_kin + 2S_z⟩ holds in 3D for any β-type confinement (sympy + spherical-cavity check), so a torus can only change ⟨Σ_z⟩, which stays ≤ 1 for J = ½.
  - A full 3D torus needs a 2D (ρ, z) Dirac eigen-solver with a curved infinite-mass wall. That is a few hours of careful numerics for no qualitative change.
- **A2: nothing deferred, but the toy has no cross-section binder.** Beyond O((a/R)²) the model itself is undefined.
- **A3: no quantisation of my own** (as instructed).

## Re-run commands (from the project root, single-threaded)
```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
.venv/bin/python experiments/k8/sa1_checks.py          #  ~8–15 s -> sa1_checks_log.txt
.venv/bin/python experiments/k8/sa1_scan.py            #  ~50 s at low load (longer when the machine is busy) -> sa1_ring_g_data.csv, figures/k8/sa1_ring_g.png
.venv/bin/python experiments/k8/sa1_a2_selfstress.py   #  ~15 s -> sa1_a2_selfstress_log.txt, sa1_a2_selfstress_table.csv
.venv/bin/python experiments/k8/sa1_a3_strings.py      #  ~0.5 s -> sa1_a3_strings_log.txt
```
`sa1_ringcore.py` is the solver module that the first two import. sa1_scan.py writes its printed summary to stdout (I saved it as `sa1_scan_log.txt`).

## Figures (looked at)
- `figures/k8/sa1_ring_g.png`, four panels:
  - (a) g_E vs R at w = 0.4R, without and with Φ₀/2, plus the fat ring, the spinless π ring and the intrinsic 1D ring. Lines mark K5's g = 1, free Dirac g = 2 and the thin limits 1 + 2/π, 1 + 1/π.
  - (b) g_rest, same set.
  - (c) g_E vs width at R = 20 and R = 1 against the thin-ring theory: the two radii overlap, so width is what matters.
  - (d) ground-state μ/μ_B, showing the J_kin = 0 state with μ ≠ 0.

## Files
- `experiments/k8/sa1_ringcore.py`, `sa1_checks.py`, `sa1_scan.py`, `sa1_a2_selfstress.py`, `sa1_a3_strings.py`
- `experiments/k8/sa1_ring_g_data.csv` (figure data), `sa1_a2_selfstress_table.csv`
- logs `sa1_checks_log.txt`, `sa1_scan_log.txt`, `sa1_a2_selfstress_log.txt`, `sa1_a3_strings_log.txt`
- `figures/k8/sa1_ring_g.png`
