# K8 — Leftovers II: rings, the cube's interior, speed limits and equalisation — results

Status: **done**. Every item of Parts A–D of the brief is tested, refuted or deferred with a reason, and Part E is done. Deferred within the brief: A1's 3D toroidal well, 2D/3D moving walls (B2), the HEOM pure-dephasing run (C1), and the mechanism of D4. The items the brief lists as "deferred unless the user asks" stay deferred; the scoreboard gives the reasons.

Session: lead K8 plus four subagents (sa1: A1–A3; sa2: B1–B3; sa3: C1–C3; sa4: D1–D4), 2026-11-30, 19:04–22:55 CET.
- K7 did not post in the scratchpad during this session and showed no CPU activity, so nothing of K7's was used or needed.
- The lead re-ran every subagent script from the project root: 21 runs, all exit 0, the longest 190 s. sa4's long FPUT campaigns were not repeated (about 4.4 core-hours); their summary modes and three short spot runs were, and they reproduce.
- The lead re-checked the key numbers with independent code that imports no subagent module (`experiments/k8/k8_verify.py`): **53 of 54 checks pass** (A 14, B1 6, B2 7 of 8, C 12, D1 5, D3 2, E 7; an earlier count of "46 of 47" in the scratchpad and in the reviewed draft was an addition slip). About 48 of them are substantive; the rest are arithmetic consistency checks (e.g. 2 + 4α/π against a quoted number, (−1)^N, a closed-form angle); two B2 checks were added post hoc. The one failure is a badly chosen time window in one of the lead's own pre-registered checks (B2, see "What failed").
- Claims the lead did **not** re-check with independent code (they rest on the subagent's work plus the lead's re-run of its script): 14 (near-wall coefficients), 15, 16 (the integral that refuted the lead's own prediction), 22–23, 29–31, 33, 36–38, 41–43, and sa1's finite-thickness g values, L_f = 2U_B R/c and ∫T^zz → 0 in claim 8. The senior reviewer independently recomputed several of them (see "Review record").
- Part E is in `experiments/k8/k8_part_e.py`.
- A senior review (Fable) attacked the draft; see "Review record".

## Plain-language summary (for the user)

1. **Rings.** A spinning charge on a ring already carries a half turn (π) per trip around the ring. This half turn is its spin ½, and it is there at any speed. It is a different π from your light-speed "π per trip" (energy × trip time), which K5 found to equal spin ħ/2 only by arithmetic. Adding a second π twist cancels the first: the ring's angular momentum becomes a whole number, and the electron's g = 2 does not appear, however one counts. Without the twist the ring has spin ½. It reaches g = 2 only when it is wide and slow, and then the 2 comes from the spin itself, not from the ring. Thin rings fall to g ≈ 1.64 (counting the ring's total energy as its mass). A ring of spinless charge stays at g = 1, as in K5.
2. **The cube's zero-point energy is not the same everywhere.** Compared with empty space it is *below zero* at every point we computed (a fine grid plus exact formulas near the walls) inside an ideal, perfectly conducting cube, and different at every point. It is least negative at the centre. In the ideal-metal model it falls without limit towards the 12 edges; a real metal cuts this off at distances of tens of nanometres. K2's positive number for the whole cube is what is left after a much larger, cutoff-dependent negative edge energy is thrown away; it is not stored anywhere in particular.
3. **A moving wall keeps the books closed** to 10⁻¹³: field energy plus work done on the wall stays constant. If the wall moves slowly, what stays fixed is each wave's energy × period (in quantum language: its number of quanta). Squeeze the box to half its size and every wave's energy doubles while its "tick" halves. Shaking the wall at the right rhythm pumps energy in exponentially, all of it paid by whoever shakes.
4. **The speed limit for a 100% change survives** time-dependent fields, optimal control and memory in the surroundings: for the whole system, the energy spread added up over time is at least h/4 (for a fixed Hamiltonian: spread × time ≥ h/4). A surrounding with memory can make a qubit exactly 100% different again at isolated moments, which a memoryless surrounding cannot. That needs idealised conditions (one special starting state, exact resonance, a simplified coupling), and it never happens sooner than the whole system's own limit. One earlier statement needs narrowing: "only 50/50 states reach the limit" holds for fixed Hamiltonians only.
5. **Equalisation.** The frozen, never-sharing chain from K6 is frozen only at certain chain lengths: 16, 31, 32 and 37 of the 33 lengths from 16 to 48. Every other length left the frozen state within about 10⁵ time units, and the seven lengths followed further all shared out their energy (by 10⁶–10⁸). The stability of one special periodic motion (a "q-breather") accounts for part of this pattern, not all of it. The quantum chain's long-time average is still rising at the largest size we could compute (0.969 of perfect equality at 20 spins). A simple model predicts it stops near 0.97, but the data cannot yet tell 0.97 from 1.
6. **Small items.**
   - A guess left open in K6 (claim 15) is now proved in two lines.
   - Heavy hydrogen (D₂) holds together more strongly than ordinary hydrogen by 78 meV. That is almost exactly the difference of their zero-point ("half a quantum", Maslov π) energies: within 2% from the simplest formula, and within 0.3–0.4% with the standard corrections, which is as close as the neglected small effects allow.

## Did anything we concluded before change when the harder calculations were done?

**Mostly no: the main conclusions held. Several were sharpened, and a few specific statements changed.**

- **Rings (Part A).**
  - K5's verdict stands: no ring of circulating charge explains the electron's g. The brief's question, whether a π twist on a ring of spinning charge gives g = 2, is answered **no** (for the 2D Dirac annulus with an Aharonov–Bohm half flux; a 3D torus was deferred, claim 1 says why it cannot change the answer).
  - The spin's own π is already a half-turn per trip, in the angle around the ring. A second π makes the kinetic angular momentum whole. Counted with the canonical angular momentum instead, the moment gives at most g = 1. Either way g = 2 does not appear.
  - g = 2 needs the spin's own magnetism, and it holds only for slow, wide states. One exact rule says how far g falls for fast or thin ones: g = 1 + (spin alignment)/(2J).
  - K5's string-bound light ring, now including its own electric and magnetic forces, gives g = 2.0093. That is not the electron's 2.0023, and the agreement in sign is a coincidence.
  - A quantised loop of bosonic string can never have spin ½.
- **The cube (Part B).**
  - K2's ledger holds, now also with a moving wall. K8 is consistent with K2's refutation of "the cube's positive zero-point energy pushes its walls out", and adds that the +0.0917 is not located anywhere: the local density is negative at every point computed. (A force would need the wall stress, which K8 did not compute.)
  - **New:** where the energy sits. It is not uniform. K2's two terms (K2 claim 11) now have a local reading. The −0.1047 ħc/L is the uniform contribution of the box's periodic copies. The +π/16 ħc/L is the finite remainder of the edge contribution, whose main part is a divergent negative edge energy that every regularisation throws away. Integrating the local density reproduces K2's number to 1e-6.
  - **New:** what stays fixed when a wall moves slowly is E/ω (E·T), not E.
- **Speed limits (Part C).**
  - K4's law holds for every drive and every environment, counted for the whole system.
  - **Changed:** "only 50/50 two-level states saturate it" (RESULTS ledger #1) holds only for time-independent Hamiltonians. Under driving, any state moving along a shortest path saturates it.
  - **Changed:** the mean-energy (Margolus–Levitin) form has no naive extension to driven systems. This was already published; we reproduced it.
  - K4's "dephasing removes the exact 100% point" (K4 claim 9, a driven qubit with Markovian dephasing) **stands**; pure dephasing by a continuous environment never restores it. **New:** a different, energy-exchanging environment with memory gives one special start an exact 100% point at isolated times, never sooner than the whole system's limit. Other starts, detuning or the full coupling leave a residue (claims 27–29).
- **Equalisation (Part D).**
  - K6's α-chain verdict ("equalises at ≈ 4·10⁸") is now accuracy-controlled to 10⁹.
  - **Changed:** K6's frozen β-chain (N = 32) is not "frozen below some size". Among N = 16–48, freezing occurs only at isolated lengths (finite-time evidence; see claim 35).
  - K6's quantum-chain number at N = 14 (0.895, from 4 random samples) is consistent with the larger samples within noise: 0.926 ± 0.006 (sa4, 40 samples), 0.914 ± 0.010 (lead, own 40). The long-time average keeps rising with size up to N = 20. A model predicts a ceiling near 0.97; the data cannot yet distinguish 0.97 from 1.
  - **Changed (status):** K6 claim 15 goes from conjecture to proved.

## Claims ledger

Statuses follow `00_PROGRAM.md` §3. "lead" means recomputed by the lead with independent code (`k8_verify.py` parts A–E, `k8_part_e.py`). Units ħ = c = m = 1 where not stated; λ̄_C = ħ/(mc); g_E ≡ 2(E/c²)μ/(qJ) (K5's convention, total energy), g_rest ≡ 2mμ/(qJ).

| # | claim | status | evidence |
|---|---|---|---|
| **A1** | **spinor ring with a π holonomy** | | |
| 1 | For every eigenstate of a 2D Dirac particle confined by a mass-type (scalar) potential, with any magnetic vector potential: μ = (q/2E)⟨L_kin + 2S_z⟩, i.e. **g_E = 1 + ⟨σ_z⟩/(2J_kin)**. It follows from {H, (r×σ)_z} = 2(L_kin + σ_z); the same algebra holds in 3D with Σ_z (any β-type confinement). So for J = ½, g_E ≤ 2, with equality only for a pure upper component (non-relativistic). Conditions: eigenstates; confinement by a mass-type (scalar) potential and magnetic fields only. An electrostatic potential V adds (q/2E)⟨V(r×σ)_z⟩ to μ and breaks it (hydrogen's bound-electron g differs); for non-circular confinement J means ⟨J_kin⟩ | VERIFIED (sa1: sympy, 40 states to 1.1e-13, 3D cavity; lead: own Bessel solver, 8 states to ≤ 2e-12; the reviewer re-derived the anticommutator). Probably a known virial-type identity (bag-model / scalar-confinement literature); one search did not find it stated, to verify | `sa1_checks.py`; `k8_verify.py A` |
| 2 | 2D Dirac annulus (infinite-mass walls), no extra holonomy: ground state J = +½ in all 52 configurations. g_E = 1.99927 (R = 200, w = 0.4R) → 1.918 (R = 12.6) → 1.659 (R = ħ/2mc) → 1.640 (R = 0.1); g_rest = 1.998 → 0.041 | VERIFIED (sa1; lead 1.999270 / 1.997775 / 1.658835) | `figures/k8/sa1_ring_g.png` (a, b) |
| 3 | The **width** sets g, not the radius: for w ≪ R, g_E = 1 + ⟨σ_z⟩_strip/(2J), from 2 (w ≫ λ̄_C) to the thin limit **1 + 2/π = 1.6366** (w ≪ λ̄_C), the same at R = 20 and R = 1. The 2/π is the massless strip's ⟨σ_z⟩ = sin(kw)/(kw) at kw = π/2, a mode-shape number, not a meaningful π | VERIFIED (sa1 strip theory, 6 digits; lead thin ring 1.636981) | figure (c) |
| 4 | The geometric (spin-connection) π per turn **is** the half-integer J of the spinor: in the tangent frame a single-valued spinor is antiperiodic. An "extra" π is gauge-equivalent to an Aharonov–Bohm flux Φ₀/2: one knob, not two | VERIFIED (sa1 sympy); consistent with this program's K3 claim 15 (the great-circle Berry π is R_z(2π) = −1 seen in a co-rotating frame). This angular π is not E5/K5's light-speed "π per trip" (E·T_trip/ħ = π), which depends on speed and radius; the spinor ring has its π at any speed | `sa1_report.md` A1 (ii) |
| 5 | With Φ₀/2 the kinetic J becomes an integer. The ground state has J_kin = 0 with μ ≠ 0 (→ μ_B/2 non-relativistically), so g is undefined. The lowest J_kin = 1 state has g_E = 1.4996 → 1.314 (limits 3/2 and 1 + 1/π). The canonical J is larger by ½; that ½ belongs to the charge + flux system (field angular momentum; derivation "standard", to verify) | VERIFIED (sa1; lead 0.499258 μ_B and 1.499634) | figure (a), (d) |
| 6 | References: a spinless charged ring + Φ₀/2 (Klein–Gordon) is E5/K5's π ring (J = ±ħ/2, g_E = 1 exactly, g_rest = m/E). An intrinsic 1D Dirac ring also has g_E = 1 exactly. The w → 0 limit of the 2D annulus (1.64) is *not* the intrinsic 1D ring (1.00) | VERIFIED (sa1) | `sa1_checks.py` (h) |
| 7 | The brief's question (from K3 #5: "put a π holonomy on a ring of spinor fields and check whether g changes"): does a π twist on a ring of spinning charge give g = 2? | **No** (tested for the 2D Dirac annulus with an Aharonov–Bohm half flux). With the extra π, the kinetic J is an integer; counted with the canonical J (½), 2Eμ/(qJ) = ⟨σ_z⟩ ≤ 1. Without it, g = 2 holds only non-relativistically, and there it is the ordinary Pauli spin moment of an l = 0 state: the ring's orbital motion contributes nothing | claims 1–6 |
| **A2** | **self-stressed charged ring** | | |
| 8 | K5's toy (light-speed energy carrying charge q at radius R, string binder with tension = energy density, E = mc², J = ħ/2) plus its own Coulomb and magnetic energy, field angular momentum (L_f = 2U_B R/c) and stresses: R = λ̄_C(1 + 2α/π) and **g = 2 + 4α/π = 2.0092913** for thin wires, exactly. The ln(8R/a) cancels because U_E − U_B = αħc/(πR) for a null current (the (1 − cos Δφ) kernel). Surface vs uniform charge does not matter at this order. Finite thickness: −5.7e-5 (surface), −2.8e-5 (uniform) at a/R = 0.1, ∝ (a/R)² × log | VERIFIED (sa1: closed forms + filament numerics, force virial = trace virial to 1e-12; lead: filament U_E − U_B = αħc/(πR) to 6e-17, and for a thick surface torus the *relative* deviation of U_E − U_B from αħc/(πR) is −4.8e-3 / −7.0e-4 / −1.0e-4 at a/R = 0.1 / 0.03 / 0.01; sa1's −5.7e-5 is the *absolute* shift of g, a different quantity). Not independently checked by the lead: sa1's finite-thickness g values, L_f = 2U_B R/c (thin-wire form follows from L_f = ∫ρ r × A, Coulomb gauge), ∫T^zz → 0. Physical reading SPECULATIVE (a toy, as in K5) | `sa1_a2_selfstress.py`; `k8_verify.py A` |
| 9 | That (g − 2)/2 = 2α/π is the electron's anomaly | **not a match** (4× Schwinger's α/2π). Any O(α) self-energy of an object of size ħ/mc is α × geometry, and the 1/π comes from the circumference. No numerology claimed | — |
| **A3** | **charged string loop** | | |
| 10 | A bosonic closed string has integer J (its ground state is a J = 0 tachyon), so J = ½ is impossible. Half-integer J needs worldsheet fermions (RNS) | ESTABLISHED (textbook: Polchinski; Green–Schwarz–Witten; not re-read) | `sa1_report.md` A3 |
| 11 | Charged open-string excitations of any spin have g = 2 at tree level | ESTABLISHED (Ferrara, Porrati & Telegdi, Phys. Rev. D 46, 3529 (1992), abstract read; Argyres & Nappi, Phys. Lett. B 224, 89 (1989), via citing papers only) | literature |
| 12 | Classical: a rotating Nambu–Goto rod with its charges at the light-speed ends has g = 2; charge spread like energy gives g = 1; a static chiral vorton with the charge on its null current has g = 2. K5's string-binder toy *is* a chiral vorton | VERIFIED (sa1 sympy); the vorton link is a NEW-OBSERVATION (Carter & Peter, PLB 466, 41 (1999), abstract; Blanco-Pillado, Olum & Vilenkin, PRD 63, 103513 (2001), abstract + vorton section; the reading of their condition is to verify) | `sa1_a3_strings.py` |
| **B1** | **where the cube's zero-point energy sits** | | |
| 13 | Renormalised local energy density in a perfectly conducting cube of side L: **T⁰⁰ < 0 at every point computed** (a 13,824-point grid over one octant plus the exact near-wall asymptotics; not a proof). Centre: T⁰⁰ = **−0.269625 ħc/L⁴** (−8.52·10⁻²⁷ J/m³ at L = 1 m), with u_E = +0.724584 and u_B = −0.994208. The electric part is positive and the magnetic part negative everywhere. The centre value is 19.7× the value for plates L apart | VERIFIED (sa2: Ewald image sums, plus an image-free mode-sum cross-check to 3.5e-8; lead: own mode sum + Richardson, centre to 7.6e-11, a second point to 2.8e-8) | `figures/k8/sa2_cube_energy_map.png`; `k8_verify.py B1` |
| 14 | Near-wall laws. **Face:** u_E = +3/(32π²z⁴) + 0.3068 and u_B = −3/(32π²z⁴) − 0.7951 cancel to a finite T⁰⁰ = −0.48830. **Edge:** T⁰⁰ → −1/(16π²ρ⁴). **Corner:** −27/(64π²R⁴) along the diagonal, which is three edges | ESTABLISHED (single plate; Deutsch & Candelas' wedge formula f(α)/720, f = (π²/α² + 11)(π²/α² − 1) = 45 at α = π/2, read as quoted in Fulling et al. arXiv:1212.6249) + VERIFIED (coefficients to ≥ 8 digits) | `figures/k8/sa2_cube_asymptotics.png` |
| 15 | Only the pure-translation and edge (double-reflection) image classes reach T⁰⁰; face and corner images cancel between E and B. This gives K2's "no surface or corner term" (K2 claim 12) a structural reason | DERIVED + VERIFIED (sa2) | `sa2_report.md` B1 |
| 16 | Integral of T⁰⁰ over the cube minus a wall layer δ: −3(π−2)L/(32π²δ²) + 3(π−2)/(16π²δ) + **0.0916574 ħc/L**. The finite part equals K2's global value to ≈ 1e-6 for two cut shapes. K2's two terms (K2 claim 11) get a local reading: −Z₃(2)/16π² = −0.104692 ħc/L is the uniform translation images; **+π/16** is the edge images displaced along their edge, i.e. the finite remainder of an edge contribution whose undisplaced (self-image) part is the divergent negative edge energy. With imaginary-time splitting the same images give K2's whole cutoff series | VERIFIED (sa2) + DERIVED; the decomposition arithmetic is K2's, the local attribution is new. The lead's prediction "≠ 0.0917 and negative" is **REFUTED** | `figures/k8/sa2_cube_integral.png` |
| 17 | The user's question "is it 100% the same everywhere?": no. Only 0.9% of the volume is within 10% of the centre value, 17.8% within a factor 2. The infinities belong to the perfect-conductor idealisation (real metals cut them off at tens of nm) | VERIFIED; the cutoff scale is SPECULATIVE (K2's c/ω_p ≈ 22 nm) | sa2 sign map |
| **B2** | **moving wall** | | |
| 18 | 1D cavity with a moving perfect mirror (exact solution via f(t + L) = f(t − L), Moore-type). The force on the mirror is F = ½(1 − v²/c²)(∂ₓA)², which is the pressure in the mirror's rest frame. **Field energy + work on the wall = constant** to 1.1e-13 (smooth compression) and 1.2e-14 (sudden start). The resting-mirror formula misses by 1.5e-3, i.e. O(v²) | VERIFIED (sa2; lead's own characteristics solver: 1.8e-14, 2.0e-14, 3.6e-16); ESTABLISHED physics (Moore, J. Math. Phys. 11, 2679 (1970), to verify) | `figures/k8/sa2_moving_wall_ledger.png` |
| 19 | **Adiabatic invariant.** Squeezing L → L/2 doubles each mode energy, and E·L (each mode's E/ω, its phase-space area E·T; in quantum language ħ × its number of quanta) is what stays fixed. While the wall moves, E₁/ω₁ wobbles by 0.159·v/c (empirical coefficient, not derived). The permanent change after stopping scales as v^1.13, v^2.15, v^2.89 (sudden, C¹, C² ramp; fitted slopes of sign-changing values) and stays below 1e-12 for a C^∞ ramp | VERIFIED (sa2; lead reproduces the C² values +3.65e-6 at v = 0.05 and +2.39e-7 at v = 0.02 exactly); ESTABLISHED in kind (adiabatic invariance, e.g. Landau & Lifshitz *Mechanics* §49–51, to verify) | `figures/k8/sa2_adiabatic_scaling.png` |
| 20 | **Resonant shaking at Ω = 2ω₁** (ε = 0.005): exponential energy growth, ×134 by t = 200. The late rate, 1.9995 εω₁ (lead 1.99969), matches one Doppler factor ln[(1+v)/(1−v)] per round trip (2.0007 εω₁). The early rate is ±εω₁, set by the pump phase. Ledger closes to 2e-11. The classical action Σ E_n/ω_n ("number of quanta" in quantum language) changes far less than E: it falls to ×0.41 (outward-first phase, while E grows to ×134 at t = 200) or rises to ×3.8 by t = 120 (inward-first phase, still growing about linearly, while E grows ×33): the wall mostly makes existing waves bluer. Even modes carry up to 3e-3 between round trips and vanish at whole round trips (unexplained) | VERIFIED (sa2; lead own code on [120, 200]); ESTABLISHED in kind (Dodonov review, arXiv:quant-ph/0106081, read by sa2; dynamical Casimir effect observed: Wilson et al., Nature 479, 376 (2011), abstract) | same figure, bottom row |
| 21 | **For "a tick" (K6):** when a box changes slowly, the tick h/E of each mode shrinks in step with the period, and what is conserved is E·T (in quantum language: number of quanta × h), not E | VERIFIED (classical field); the quantum reading is the standard adiabatic theorem, not computed here | claim 19 |
| **B3** | **cosmic ledger with massive neutrinos** | | |
| 22 | Neutrinos' rest-mass energy per comoving cube is constant from the start. The "move from the radiation to the matter column" is their motion energy redshifting away (heaviest state, 0.0501 eV, reaches w = 1/6 at z = 92.9). Today: 1.076e-12 J per comoving m³, 99.1% rest mass. Comoving and fixed ("bound") cube ledgers close to ≤ 2e-15; Λ is constant in a fixed cube | VERIFIED (sa2; the lead re-ran but did not re-derive it) | `figures/k8/sa2_cosmic_ledger.png` |
| 23 | Counting massive ν inside Ω_m = 0.315 moves matter–radiation equality from K2's z = 3419 to **3404** (Planck: 3402 ± 26). This supports K2 claim 23's guess, *if* Planck's Ω_m includes massive ν | VERIFIED (arithmetic); the condition is to verify | `sa2_cosmo_nu_output.txt` |
| **C1** | **drives and memory** | | |
| 24 | Time-dependent Mandelstam–Tamm, ∫σ_E(t)dt ≥ ħ·arccos√F: 0 violations in 4,000 exact piecewise + 120 smooth random drives (min ratio 1.0000002 at 50% change); adversarial search bottoms out at 1 − 1e-15. With the field strength (eigenvalue spread) capped, or with Carlini's trace constraint, nothing beats the constant 50/50 rotation (the brachistochrone saturates and is never beaten) | ESTABLISHED (Anandan & Aharonov, PRL 65, 1697 (1990), abstract; Carlini, Hosoya, Koike & Okudaira, PRL 96, 060503 (2006), ar5iv) + VERIFIED (sa3) | `figures/k8/sa3_drive.png` |
| 25 | Under driving, MT is saturated by any state moving along a Fubini–Study geodesic, including states far from 50/50 in the instantaneous eigenbasis (excited weight down to 0.0006). **K4's / RESULTS #1 "only 50/50 states saturate" is a statement about time-independent H** | ESTABLISHED in substance (geodesic criterion) + VERIFIED (sa3; lead) | `k8_verify.py C` |
| 26 | The naive driven Margolus–Levitin bound ∫(⟨H(t)⟩ − E₀(t))dt ≥ πħ/2 is **false**. A strong field tilted out of the motion plane by θ, with the state near its instantaneous ground state, gives ∫⟨H − E₀⟩dt/(πħ/2) = tan(θ/2) → 0 while MT stays saturated. The price: for a fixed time the field strength grows as 1/sin θ; at fixed ⟨H − E₀⟩ it grows as 1/(1 − cos θ) | ESTABLISHED (Hörnedal & Sönnerborn, "Closed systems refuting quantum-speed-limit hypotheses", arXiv:2303.09423 (2023), Phys. Rev. A 108, 052421: construction read by sa3 on ar5iv; authors and journal confirmed by the senior reviewer via a secondary citation) + VERIFIED (sa3; lead to 1e-11). Not this program's discovery | `k8_verify.py C` |
| 27 | **Memory restores exact 100% points.** Qubit in a Lorentzian bath (half-width λ, total coupling g; equivalent to one damped mode), start |e⟩, on resonance: P_e(t) has exact zeros iff g > λ/2. The first is at **t₁ = (π/2 + arcsin x)/(g√(1−x²)), x = λ/2g**. A memoryless bath has none | ESTABLISHED (standard damped-Jaynes–Cummings solution; textbook section to verify) + VERIFIED (sa3 three methods; lead: discrete 4,001-mode bath to 4e-8) | `figures/k8/sa3_memory.png` |
| 28 | t₁ is **never earlier than the whole system's price** π/(2g): ratio 1.069 / 1.540 / 3.930 at x = 0.1 / 0.5 / 0.9, → 1 only as the memory becomes infinite. The qubit's own speed never exceeds the total energy spread (max 0.99992 of it) | VERIFIED (sa3; lead); the closed form of the ratio is an elementary rewriting | same |
| 29 | Fragility: superposition starts never reach exact orthogonality. Detuning leaves a floor Δ²/(Δ² + 4g²); counter-rotating terms leave ≈ 0.75(g/ω₀)² (HEOM agrees to 2e-8; the coefficient is numerical, not derived) | VERIFIED (sa3; not re-checked by the lead) | `sa3_memory.py`, `sa3_heom.py` |
| 30 | The Deffner–Lutz "non-Markovian speed-up" is their reduced-state bound becoming loose once energy flows back (ratio = 1 up to t₁, < 1 after); in their setting it exists for γ₀ > 25.4 and is visible above ≈ 40. Whether memory "speeds up" depends on what is held fixed: at fixed g more memory is faster; at fixed Markov rate γ₀ memory slows the first 50% but speeds the 99% change by ≈ 18% (coarse scan) | VERIFIED (sa3); interpretation consistent with Deffner & Lutz, PRL 111, 010402 (2013) (abstract + ar5iv) | `figures/k8/sa3_memory_dl.png` |
| **C2** | **Levitin–Toffoli** | | |
| 31 | max(MT, ML) is approached for every α = σ_E/⟨E−E₀⟩ but attained only at α = 1 (or, by convention, with an empty lowest level). For α > 1 the gap of LT's family is 1 + (α² − 1)/(4k), not the 1 + (α − 1)/(2k) of LT's expansion, and the sine argument of LT's eq. 31 as rendered on ar5iv does not match the numerics ((π/2)(1/α − 1) does) | ESTABLISHED (Levitin & Toffoli, PRL 103, 160502 (2009), ar5iv) + VERIFIED; the discrepancies are a minor NEW-OBSERVATION, checked against the ar5iv rendering only (published text unverified) | `figures/k8/sa3_lt.png` |
| **C3** | **spin j** | | |
| 32 | A spin-j "cat" (|j,j⟩ + |j,−j⟩)/√2 turned about z is 100% different after **π/(2j)** (1.8° at j = 50), saturating ΔJ_z·φ ≥ πħ/2 for every j. A coherent state turned about a perpendicular axis needs π for every j (ratio √(2j)); 99% change needs 1.4706/j vs ≈ 3.03/√j. A Dicke state |j,0⟩ needs the first zero of P_j(cos φ) ≈ 2.405/(j + ½) | ESTABLISHED in substance + VERIFIED (sa3 j ≤ 50; lead: Dicke 2.7284° at j = 50, coherent 99% angle 53.94° at j = 10) | `figures/k8/sa3_spin.png` |
| 33 | φ⊥ ≥ π/√F_Q (pure states, F_Q = 4ΔJ²): the speed limit and the metrology limit are the same ΔJ. The cat sits at the Heisenberg limit (F_Q = N²), the coherent state at the standard quantum limit (F_Q = N). The cat's cyclic turn by π/j carries an Aharonov–Anandan phase π, which is K3's great-circle π | ESTABLISHED (Braunstein & Caves 1994; Giovannetti, Lloyd & Maccone 2003, abstract) + VERIFIED | `sa3_spin.py` |
| 34 | "The 4π neutron experiment saturates ΔJ·φ ≥ πħ/2" was not found stated in the literature (3 searches) | literature: not found; K4 #25b stays a restatement | — |
| **D1** | **β-FPUT, mode-1 start, βε = 0.01** | | |
| 35 | The frozen state exists only at **isolated chain lengths**. Among N = 16…48 (4 seeds each, to t = 6e5) it holds at N = 16, 31, 32, 37, confirmed to 1e8 (8 / 4 / 4 seeds; N = 32 to 1e9 in K6). At every other N it leaves the frozen state through the even modes (parity break; even share > 1e-3 at 2e4–1.2e5). A parity break is not yet equalisation: the seven lengths followed further (8 seeds each) equalise, T_B ≈ 8.5e7 (N = 24, 7/8 seeds by 1e8, after a second metastable packet until ≈ 1e7), 8.5e6 (33), 1.1e7 (34), 7.7e6 (36), 6.8e6 (40), 3.3e6 (48), 1.7e6 (64); λ = 1.1–2.6e-4. The other 22 lengths were not followed beyond 6e5. Once broken, the times are set by ε, not by Flach's R | VERIFIED (sa4; lead's own numba integrator and seeds: N = 16, 31, 37 frozen, even share ≤ 3e-7 to 2e5; N = 24, 33 broken, 0.73–0.91); NEW-OBSERVATION (literature not checked); "never" not concluded | `figures/k8/sa4_d1_nscan.png`, `sa4_d1_times_vs_N.png`; `k8_verify.py D1` |
| 36 | q-breather analysis (sa4's own Newton/Floquet code, validated on Flach–Ivanchenko–Kanakov's q₀ = 3 case: onset between R = 1.02 and 1.05). The q₀ = 1 breather loses stability into mode 2 at R ≈ 1.4–1.75, then restabilises in N-dependent windows (N = 32: R ∈ [5.5, 10]). That window explains K6's "R = 6.4 yet stable". The criterion "frozen ⇔ breather linearly stable" matches in 21 of the 23 lengths that have a breather result (N = 36, 38 not continuable; 41–48 not analysed). Since 19 of those 23 break, "always broken" alone scores 19/23; among the 4 stable-breather lengths (31, 32, 33, 37), 3 are frozen; among the 4 frozen lengths (16, 31, 32, 37), 3 have a stable breather. A further counter-example: N = 32 at ε = 0.015 has a stable breather, yet 8/8 trajectories break. So the breather **partly** accounts for the pattern | VERIFIED (sa4; the lead re-ran the validation and the N scan, not an independent Floquet code); NEW-OBSERVATION (FIK's papers, as read, have no q₀ = 1 analysis) | `figures/k8/sa4_qb_floquet.png` |
| **D2** | **α-FPUT, ε = 1e-3** | | |
| 37 | K6's 5e8–1e9 phase is now accuracy-controlled. With Yoshida-6 (4 seeds, energy error 6.6e-6 = 1.4% of the non-Toda remainder): cumulative ξ(1e9) = 0.924, window ξ = 0.956, modes 9–32 = 0.715; T_B = 2.5–4.0e8. This is the same as K6's Yoshida-4 run | VERIFIED (sa4, continuing K6's checkpoint) | `figures/k8/sa4_d2_alpha.png` |
| 38 | N-dependence: N = 64 equalises ≈ 8× sooner (T_B = 3.5–5.3e7); N = 16 is frozen and regular to 5e8 (ξ = 0.244 constant, λ ∝ 1/t) | VERIFIED (finite time); consistent with a critical size (Christodoulidi & Flach, arXiv:2511.08149, abstract) | same |
| **D3** | **quantum chain at N = 16–20** | | |
| 39 | Chebyshev time evolution matches full diagonalisation at N = 14 to 2.6e-13 (state) at t = 4475 | VERIFIED (sa4; lead re-ran) | `sa4_chain_check.csv` |
| 40 | Time-averaged equality meter (random-field XXZ, W = 1, mid-spectrum starts): 0.732 / 0.802 / 0.889 / 0.926 (exact, N = 8–14, 40 realisations each); 0.950 ± 0.006 (N = 16, 24 realisations), 0.959 ± 0.005 (N = 18, 12), 0.969 ± 0.002 (N = 20, 4). K6's 0.895 at N = 14 (4 realisations) is consistent with these within noise (≈ 1.5σ from 0.926, within 1σ of the lead's 0.914) | VERIFIED (sa4; lead's own ED with own seeds: 0.882 ± 0.014 (N = 12), 0.914 ± 0.010 (N = 14, 40 realisations), within ≈ 1σ, with a heavier low tail, min 0.64). The quoted errors at N ≥ 18 rest on few realisations and may be too small | `figures/k8/sa4_d3_meter.png`; `k8_verify.py D3` |
| 41 | Gaussian-envelope (ETH + Gaussian local density of states) model: the time-averaged meter tends to (1+x)^(−1/2)·e^{x/(2(1+x))}, x = r²/(2r+1), r = var(⟨s|H|s⟩)/⟨σ_s²⟩ (= 7/6 at W = 1), giving **0.974** at W = 1 (0.993 at W = 0.5), not 1. The data are still rising at N = 20 (+0.009 and +0.010 per ΔN = 2, no visible slowing; a linear continuation would cross 0.974 near N ≈ 21), so they **cannot yet tell 0.97 from 1** | NEW-OBSERVATION (sa4's derivation from standard ingredients; not found stated, not searched in depth); as an N → ∞ statement SPECULATIVE (model only; N = 20 has 4 realisations and an estimator calibrated only at N ≤ 14) | `sa4_chain_summary.txt` |
| 42 | K6 claim 32 (snapshot meter = e^{γ−1} × time-averaged meter) holds at N = 16, 18, 20 to 0.3–0.4% when the snapshots are taken late ([500, 4475]); with K6's earlier times the larger chains are still relaxing (0.979–0.995) | VERIFIED (sa4) | `figures/k8/sa4_d3_factorisation.png` |
| **D4** | **the ν ≈ 0.75 return exponent** | | |
| 43 | ν ≈ 0.73 belongs to starts with zero momentum: a p ≠ 0 control gives ν = 0.96, and another p = 0 start gives ν ≈ 0. It is not a counting artefact (re-arming at 1.2δ gives identical counts). It is not caused by the start point, where the share map has zero derivative and the fibre has a node (that adds only a slow ln(1/δ) term). Why single crossings grow sublinearly up to δ ≈ 0.005 is open | VERIFIED (partial); three of sa4's mechanisms REFUTED; mechanism **open** | `figures/k8/sa4_d4_split.png` |
| **E** | **small items (lead)** | | |
| 44 | **K6 claim 15 proved.** For any state that returns exactly after a period T, complete-or-not "return ticks" per second ≤ 2σ_E/(h√(1 − F_min)), where F_min is the lowest overlap with the start during one period. Proof: occupied energies are E₀ + ħωk_n with integer k_n and ω = 2π/T; 1 − |Σp_n e^{ik_nφ}|² = Σ_{m,n} p_m p_n·2 sin²((k_m − k_n)φ/2) ≤ 2 Σ_{m,n} p_m p_n (k_m − k_n)² = 4 Var(k), because sin² ≤ 1 ≤ d² for every nonzero integer d. With σ_E = ħω·√Var(k) this is F_min ≥ 1 − (σ_E T/πħ)², i.e. T ≥ πħ√(1 − F_min)/σ_E. The reduction holds for any exact period T (also when the k_n share a common factor). Equality iff exactly two levels are occupied (any weights) and T is the minimal period (k = {0, 1}); with a non-minimal T the bound is loose (factor 4 in F-terms for k = {0, 2}). The same idea (cos x ≥ −1 ≥ 1 − 2k) re-proves claim 13 (equality iff two levels, minimal period, p₀ ≥ ½) | NEW-OBSERVATION (elementary proof; not found stated; may be known) + VERIFIED (lead: 8,107 + 6,000 random periodic states, max ratio 1 to 1e-15; every two-level state exactly 1) | `k8_verify.py E`; `k8_part_e.py`; `figures/k8/k8_part_e.png` (left) |
| 45 | Literature for K6 claims 13–15: not found stated. The closest result is the isoholonomic MT bound for cyclic evolutions, T ≥ ħ√(θ(2π − θ))/σ_E with θ the Aharonov–Anandan phase (Sönnerborn, arXiv:2506.10215, Eq. 6, HTML partly read; attributed there to an earlier paper). It uses a different quantity; neither bound implies the other (claim 15 is the tighter one in 64.7% of random periodic states, looser in 27.1%), and both are tight for two-level states | literature (partial read) + VERIFIED comparison | `k8_part_e_output.txt` |
| 46 | **A measured zero-point difference (E2).** D₀(D₂) − D₀(H₂) = 630.29 cm⁻¹ = 78.15 meV (D₂ binds more strongly). ½(ω_e,H₂ − ω_e,D₂) = 642.86 cm⁻¹ (+2.0%); with the anharmonic terms (−ω_e x_e/4 + ω_e y_e/8) 628.01 (−0.36%); with Dunham Y₀₀ (D₂: 4.13 from NIST; H₂: 8.25 scaled as 1/μ, an estimate) 632.13 (+0.29%). The Y₀₀ step only moves −0.36% to +0.29%, the same size as the neglected isotope-dependent corrections to Born–Oppenheimer (≈ 2 cm⁻¹, not computed): the agreement is at the level of the neglected terms. **No prediction was posted before this comparison** (a breach of `00_PROGRAM.md` §3.3; the comparison is a textbook check, but it is not a prediction test) | ESTABLISHED (isotope effect on zero-point energy, textbook) + VERIFIED arithmetic. Constants: NIST CCCBDB experimental diatomics (Irikura 2007 key), NIST WebBook (Huber & Herzberg compilation). D₀ values 36118.07 cm⁻¹ (para-H₂, N = 0) and 36748.36 cm⁻¹ (D₂) from search snippets; the sources are to verify (the snippet's attribution of the H₂ value to arXiv:1804.11143 is doubtful: the reviewer finds that paper reports the ortho value 35 999.58 cm⁻¹; D₂: arXiv:2202.00532) | `k8_part_e.py`; figure (right) |
| 47 | **Mp(2N) vs Spin(N) (E3).** Turning N oscillators once round in phase space gives (−1)^N, ½ per oscillator, the zero-point/Maslov sign. The loop e^{iθ}·1_N in U(N) ⊂ Sp(2N, ℝ) winds N times in det, and π₁(Sp(2N, ℝ)) = ℤ, so its lift to the double cover Mp(2N) closes only for even N. A *spatial* 2π rotation (SO(N) ⊂ Sp(2N), det-winding 0) lifts to +1: orbital angular momentum is integer. So the metaplectic sign is not the spinor sign; K3's "analogous, not identical" now has a group-theoretic reason | standard group theory (source located, not read: Littlejohn, Phys. Rep. 138, 193 (1986), abstract and contents only) + VERIFIED (numerics: (−1)^N; integer L_z spectrum) | `k8_verify.py E` |

## Experiments

### A1 — a spinor ring with a π holonomy (sa1; `sa1_ringcore.py`, `sa1_checks.py`, `sa1_scan.py`; lead `k8_verify.py A`)
- **Question.** K5's light-speed "π per trip" ring has spin ħ/2 but g = 1. Does a π holonomy on a ring of *spinning* (Dirac) charge give g = 2?
- **Predictions (lead, posted before the runs).** (a) spinless + Φ₀/2: g_E = 1 (the E5 ring). (b) Intrinsic 1D spinor ring: g_E = 1. (c) 2D annulus: J = ½ automatically, g → 2 for wide rings, g_E → (1, 2) (≈ 1.6) for thin rings. (d) With Φ₀/2: integer J_kin. **All held.** The value 1.6 came from a crude edge-current estimate (1 + 2/π); the exact thin limit is 1 + 2/π for a different reason (claim 3).
- **Method.** 2D Dirac H = σ·(p − qA) + m(r)σ_z on an annulus R ± w/2 with infinite-mass walls, derived as the M → ∞ limit of a mass step. Exact Bessel solutions and a transcendental eigenvalue equation; an independent finite-difference solver; Hellmann–Feynman and −dE/dB checks of μ; NR limit against the Pauli annulus. μ = ½∫(r × j)_z with j = qψ†σψ; kinetic (gauge-invariant) J under flux. The lead's check is a separate Bessel solver built from independently derived radial equations.
- **Result.** Claims 1–7. The answer is no: the spinor's own π (a phase in the angle around the ring, e^{iφ/2}, present at any speed) *is* its spin, and a second π cancels it. This is not E5's light-speed "π per trip" (energy × trip time / ħ = π), which K5 showed equals spin ħ/2 only as an identity for light-speed rings. g = 2 appears only for slow, wide rings, as the Pauli spin moment. The exact identity g_E = 1 + ⟨σ_z⟩/(2J) explains the whole figure: the "1" is K5's "charge riding with energy" theorem (K5 claim 12), and the spin adds at most 1 for J = ½.
- **Figure.** `figures/k8/sa1_ring_g.png`: g_E and g_rest vs radius with and without Φ₀/2, with K5's g = 1 ring and the free-Dirac g = 2 marked; width scan; ground-state moments.
- **Deferred.** The 3D toroidal well. The identity holds in 3D for any β-type confinement, so a torus can only change ⟨Σ_z⟩ ≤ 1. That is a few hours of numerics with no qualitative change.

### A2 — the self-stressed charged ring (sa1; `sa1_a2_selfstress.py`; lead `k8_verify.py A`)
- **Prediction (lead).** g = 2/[1 − 2(U_E − U_B)/mc²], with the logs cancelling, g − 2 ≈ +(3.5…4)α/π. **Held**: 4α/π. My "7/4 for a uniform current" was wrong; the uniform case also has an internal electric term, and both give 2.
- **Method.** K5's toy with a static string (tension = energy density) and imposed E = mc², J = ħ/2. Closed-form thin-torus energies and field angular momentum, von Laue (∫T^ij = 0) and tracelessness of the EM and null parts, a local hoop-force balance (identical to von Laue), and filament numerics with exact coaxial-ring kernels for finite thickness.
- **Result.** Claims 8–9. The circulating energy now turns 0.978π per trip (at a/R = 0.01) instead of π, and the string still carries exactly E/2.

### A3 — quantising a charged string loop (sa1; `sa1_a3_strings.py`)
- **Result.** Claims 10–12. A bosonic loop cannot have J = ½. Tree-level g = 2 for charged open-string states is in the literature. Classically, g = 2 appears whenever the charge sits on a light-speed rim while the energy sits inside or in static tension, and g = 1 whenever charge rides with energy: the same lesson as K5.

### B1 — where the cube's zero-point energy sits (sa2; `sa2_cube_lib.py`, `sa2_cube_local.py`, `sa2_cube_integral.py`; lead `k8_verify.py B1`)
- **Question.** Is the cube's vacuum energy "the same everywhere"? How does the local density relate to K2's global +0.0917 ħc/L?
- **Predictions (lead).** Negative bulk ✓; finite at a face with ±E²/B² divergences ✓; −ħc/(16π²ρ⁴) at an edge ✓; centre −(0.02…0.10) ħc/L⁴ ✗ (it is −0.27); integrated finite remainder ≠ 0.0917 and negative ✗ (it *equals* 0.0917).
- **Method.** Free equal-time correlators G_ij = (2r_ir_j − δ_ijr²)/(π²r⁶), image rule E → −RE(Rx), B → +RB(Rx), and the box's reflection group (8 classes × lattice translations) summed by an Ewald split. Checks: α-independence (4e-15), an image-free mode sum (3.5e-8), the plate limit −π²/720 (1/A³ convergence), near-wall coefficients to ≥ 8 digits. The lead's independent check is a mode sum over TE/TM-type cavity modes with an e^{−λω} cutoff, the free part 3/(π²λ⁴) subtracted, extrapolated in λ²: it agrees to 7.6e-11 at the centre.
- **Result.** Claims 13–17. The local and global pictures differ only in how the divergent pieces are booked (δ-layer: −L/δ² edge term plus a cut-shape-dependent 1/δ term; frequency cutoff: 3L³/π²λ⁴ volume term plus −3L/4πλ² edge term). The finite part is identical.
- **Figures.** `figures/k8/sa2_cube_energy_map.png`: slice z = L/2 of u_E, u_B, −T⁰⁰, and line cuts towards a face, an edge and a corner. Also `sa2_cube_asymptotics.png` and `sa2_cube_integral.png`.

### B2 — a ledger with a moving wall (sa2; `sa2_moving_lib.py`, `sa2_moving_wall.py`, `sa2_adiabatic_scan.py`, `sa2_moving_wall_modes.py`; lead `k8_verify.py B2`)
- **Predictions (lead).** Ledger ≤ 1e-10 ✓ (1e-13–1e-14). E/ω: oscillating error ~v/c after a sudden start ✓, ≤ (v/c)² for a C² ramp ✓ (∝ v³). Resonance: exponential growth, ledger closes ✓.
- **Method.** Exact 1D solution A = f(t − x) − f(t + x) with f(t + L(t)) = f(t − L(t)), Moore-type. The correct moving-mirror pressure was derived and checked. Instantaneous-mode projections; an independent instantaneous-mode ODE formulation converges to it as 1/N. The lead's check is an independent characteristics solver (vectorised, with kink tracking).
- **Result.** Claims 18–21.
- **Figures.** `figures/k8/sa2_moving_wall_ledger.png` (field energy, work on the wall, their sum, E_n and E_n/ω_n; resonant case), `sa2_adiabatic_scaling.png`.
- **Deferred.** 2D/3D moving walls and a moving-boundary FDTD. The 1D exact route already answers closure, invariant and resonance, and a 3D scheme with a machine-precision ledger is a separate project. Expected differences there: a non-equidistant spectrum (no cascade at Ω = 2ω₁) and polarisation-dependent pressure. Quantum photon creation from vacuum (the dynamical Casimir effect proper) was not computed.

### B3 — massive neutrinos and a bound cube (sa2; `sa2_cosmo_nu.py`)
- **Result.** Claims 22–23. Neutrinos in a comoving cube hold 1.076e-12 J today, mostly rest mass. Their rest energy never moved between columns; their kinetic part redshifted away. A fixed cube's ledger closes to ≤ 2e-15.

### C1 — drives and memory (sa3; `sa3_drive.py`, `sa3_memory.py`, `sa3_heom.py`; lead `k8_verify.py C`)
- **Predictions (lead).** 0 MT violations ✓; brachistochrone saturates ✓; exact 100% points iff g > κ/4 (= λ/2) with t₁ = 2(π − arctan(2D/κ))/D ✓ (identical to sa3's form), never before π/(2g) ✓; Deffner–Lutz ratio < 1 in the strong-coupling regime ✓ (more precisely: only after the first back-flow). I did not foresee the driven-ML failure (claim 26).
- **Method.** Exact piecewise-constant and smooth random drives (d = 2–6) with adversarial optimisation; Carlini's brachistochrone; a damped Jaynes–Cummings pseudomode, a qubit + 3,000 discrete modes (exact single-excitation sector), qutip HEOM; Deffner–Lutz's own bound. The lead used a 4,001-mode discrete bath and a direct integration of the tilted-field drive.
- **Result.** Claims 24–30. In the user's words: no trick, no drive, no memory lets the whole system become 100% different faster than h/4 per unit of energy spread. Memory can only give back an exact 100% point that a memoryless environment destroys.
- **Deferred.** The HEOM pure-dephasing run. Under pure dephasing the populations stay fixed, so a 50/50 superposition can become exactly orthogonal to its start only if its coherence keeps full length, e^{−Γ(t)} = 1, i.e. Γ(t) = 0. For an environment with a continuous spectral density Γ(t) > 0 at all t > 0, so it never happens (a finite environment can bring Γ back to 0 at revival times). A one-line argument, so no run was needed.

### C2 — Levitin–Toffoli's family (sa3; `sa3_lt.py`)
- **Result.** Claim 31. LT state that the bound is approached, not attained, for α ≠ 1, and the exact family members confirm it.

### C3 — the rotational speed limit for spin j (sa3; `sa3_spin.py`)
- **Result.** Claims 32–34. In the user's language: the smallest turn that makes a spin 100% different is π/(2j), achieved by the "all up + all down" cat. The cost is that the cat carries the largest possible spread of angular momentum, jħ. The more spread, the smaller the turn needed: the same ΔJ that sets the precision of quantum sensors.

### D1 — β-FPUT frozen state vs N (sa4; `sa4_runs.py`, `sa4_qb.py`, `sa4_analyze.py`; lead `k8_verify.py D1`)
- **Predictions (lead).** N = 16 frozen ✓; N = 64 equalises within 1e8 ✓; a single break between N = 40 and 56 ✗ (there is no single break); "R ≈ 1 criterion does not predict the q₀ = 1 transition" ✓ in letter, but sa4 found an R ≈ 1.5 instability plus restabilisation windows that partly account for the pattern (claim 36, with its base rate).
- **Method.** 8-seed ensembles (mode 1 + 1e-8 noise) at N = 16, 24, 33, 34, 36, 40, 48, 64 to ≤ 1e8; 4-seed runs at 31 and 37 to 1e8; a 4-seed fine scan of every N = 16…48 to 6e5; a second integrator at N = 36; Lyapunov exponents. sa4 also wrote its own q-breather Newton/Floquet code, validated on FIK's q₀ = 3 case. The lead's check used an independent numba Yoshida-4 code with its own seeds at five N.
- **Result.** Claims 35–36. "Never or not yet" remains undecidable for the frozen N. What is new is that freezing is not a small-size property: it occurs at isolated N, partly accounted for by the stability windows of the slowest wave's periodic orbit (q-breather).

### D2 — α-FPUT control and N-dependence (sa4; `sa4_extend.py`, `sa4_runs.py`)
- **Prediction (lead).** T_B in 2–6e8 ✓ (2.5–4.0e8); T_eq(16) > T_eq(32) ✓ (frozen); T_eq(64) within 2× of T_eq(32) ✗ (8× sooner).
- **Result.** Claims 37–38.

### D3 — the quantum chain at N = 16–20 (sa4; `sa4_krylov.py`, `sa4_chain_analyze.py`; lead `k8_verify.py D3`)
- **Prediction (lead).** Meter 0.91 ± 0.02 (N = 16) and 0.93 ± 0.02 (N = 18), still rising ✗ (0.950, 0.959; rising ✓). Factorisation 1.00 ± 0.02 ✓ (with late snapshots).
- **Method.** Chebyshev propagation of 3 mid-spectrum product states per realisation, time average from 160 samples in [500, 4475]. The estimator was calibrated against exact diagonal ensembles at N ≤ 14 (raw estimator within ±0.0013). The envelope model was posted as a prediction before the N ≥ 16 runs. The lead's check is an independent ED with its own seeds at N = 12 and 14.
- **Result.** Claims 39–42.

### D4 — the ν ≈ 0.75 return exponent (sa4; `sa4_d4_return.py`)
- **Result.** Claim 43; the mechanism stays open, with a concrete next test in `sa4_report.md` §4.3.

### E1 — K6 claims 13–15 (lead; `k8_verify.py E`, `k8_part_e.py`)
- **Prediction (lead, before coding).** My proof sketch implies 0 violations and equality for every two-level state. **Held.**
- **Result.** Claims 44–45. The proof is two lines (claim 44).
- **Figure.** `figures/k8/k8_part_e.png` (left): every random periodic state stays below 1 for both bounds; two-level states sit exactly at 1 for claim 15.

### E2 — H₂ vs D₂ zero-point energies (lead; `k8_part_e.py`)
- **Result.** Claim 46. This is the everyday visibility of the Maslov π (K3): the ½ in ½ħω (the "π per cycle") makes heavy hydrogen 78 meV harder to break than light hydrogen. The zero-point energy is 5.7% (H₂) and 4.0% (D₂) of the well depth.
- **Figure.** `figures/k8/k8_part_e.png` (right).

### E3 — Mp(2N) vs Spin(N) (lead; `k8_verify.py E`)
- **Result.** Claim 47 (derivation in the claim; numerical check of both signs).

## What failed / refuted
- **K3's guess "a π holonomy on a spinor ring gives g = 2"**: refuted (claim 7).
- **"A classical self-stressed ring explains g − 2"**: not a match (claim 9; nobody claimed it, but it is the obvious temptation).
- **"The 4π experiment saturating ΔJ·φ ≥ πħ/2 is stated in the literature"**: not found (claim 34).
- **K4 / RESULTS #1 "only 50/50 states saturate"**: true only for time-independent H (claim 25).
- **The driven ML bound**: false (claim 26; published).
- **K6's tacit "frozen at small N, equalising at large N" (via K1's N = 64)**: wrong as a monotonic picture (claim 35).
- **Breach of the "predict first" rule:** for E2 (H₂/D₂) no prediction was posted before the comparison (claim 46). It is a textbook check, but it does not count as a prediction test.
- **Scratchpad timestamps:** three of the lead's entry headers were typed before reading the clock (19:12 → posted 19:09; 22:01 → 21:59; 22:41 → 22:29). Each was corrected in a later scratchpad entry; the append order, which shows that predictions came before comparisons, is unaffected.
- **Lead's own failed predictions** (posted before the comparisons):
  - P-B1: centre magnitude (−0.02…−0.10, actual −0.27) and "finite remainder ≠ +0.0917 and negative" (it equals +0.0917);
  - P-D1: single break between N = 40 and 56;
  - P-D2: T_eq(64) within 2× (it is 8×);
  - P-D3: 0.91 / 0.93 (actual 0.950 / 0.959);
  - P-A2 detail: κ = 7/4 for a uniform current (it is 2).
  - **Pre-registered independent check, B2:** "late growth rate on t ∈ [30, 60] = 2εω₁ ± 3%". Measured 1.3625 εω₁: for the outward-first pump phase the transient is still running there. My code agrees with sa2's 1.365 on that window, and gives 1.99969 εω₁ on [120, 200], post hoc.
- **Subagents' failed predictions** (from their reports):
  - sa1: the non-relativistic μ deficit is second order in λ̄_C/w, not first.
  - sa2: the early parametric rate's sign (it depends on the pump phase); "only odd modes excited" (even modes appear between round trips); centre u_E, u_B magnitudes 10–20% off.
  - sa3: driven-ML violation rate in random drives (0.1–0.3%, guessed 15%); median MT ratio at 99% change (3.99, guessed 1.3–2); the Deffner–Lutz behaviour right after t₁.
  - sa4: P1 "N = 24 frozen"; P2 a unique break near N = 36; P3 the T_A ranges; P4 "R alone decides"; P5 "no instability for q₀ = 1"; P12 "N = 24 not equalised"; P13 frozen ⇔ stable at N = 16 and 33; D4 predictions (a), half of (b), (e) (three mechanisms). sa4 also made and withdrew a 2% growth-rate match at N = 34 (energy rate vs amplitude rate; true ratio 0.51), documented in its report.

## Connections to other tracks (and to the π idea)
- **π per trip, again (K5, K3, E5).** The spinor's half-turn per trip *in the angle around the ring*, its spin ½ and K3's great-circle Berry π are one fact seen three ways. (E5's "π per trip" is a different π: energy × trip time / ħ for light-speed circulation.) A π twist is therefore not a new ingredient that can produce g = 2. The factor 2 of g is the spin's own magnetism, ⟨σ_z⟩ (claim 1).
- **The cube (K2, E3).** "100% per cube" is a ledger statement: it holds with moving walls (claim 18), and the cosmic version closes too (claim 22). The *distribution* inside is anything but equal (claims 13–17). Every π in B1 is again geometric: solid angles, round trips, the wedge angle π/α. None stands for 100%.
- **Ticks (K6).** A slowly moving wall changes the tick h/E of every wave but keeps E·T, the number of quanta, fixed (claims 19, 21). This is the E2 phase-space area that README's E2 already pointed to. Shaking at resonance makes ticks shorter (bluer waves) far more than it makes new ones (claim 20).
- **Speed limits (K4).** The two-level half-turn stays the floor for every system, now including driven and open ones (claims 24, 28). The spin-j cat shows the "100% change" for rotations: π/(2j) of turning, paid for with maximal ΔJ (claim 32). This is the same ΔJ that sets the Heisenberg limit of quantum sensors (claim 33).
- **Equalisation (K1, K6).** Equal sharing is still reached only on average, and not always (frozen windows). The quantum time average gets close to, but apparently not exactly to, perfect equality (claim 41). No 98% and no π appear as constants.
- **Zero-point π (K3).** The ½ in ½ħω is measurable as a 78 meV isotope difference in hydrogen binding (claim 46). Its group-theoretic sign (−1)^N differs from the spinor sign (claim 47).

## Scoreboard: every open item from RESULTS.md and K1–K6, after K8

| item (source) | status after K8 | where / why |
|---|---|---|
| Bench demonstration of the "100% change" limit (RESULTS #1, K4 #2) | **still open (needs the user)** | designed and simulated in K6 B3; real data needs the user's scope/sound-card recording |
| Never or not yet? low-energy FPUT (RESULTS #2, K1 #1, K6 #3, #4) | **α, ε = 1e-3: settled at N = 32 and 64** (equalises; N = 32 accuracy-controlled to 1e9); α at N = 16 frozen to 5e8 (**open**); **β, mode-1 start: changed** (frozen only at isolated N); "never" **still open** (not decidable by simulation) | K6 B2; K8 D1, D2 (claims 35–38) |
| Quantum equalisation (RESULTS #3, K1 #2, K6 #2) | **settled in substance** (Porter–Thomas, e^{γ−1} factorisation to N = 20); the N → ∞ limit of the time-averaged meter **still open** (a model says ≈ 0.97; the data, still rising at N = 20, cannot tell 0.97 from 1) | K6 B1; K8 D3 (claims 39–42) |
| Quantum vs classical return times (RESULTS #3, K1 #2) | settled in K6 (Kac's flux formula governs quantum returns; double-exponential in entropy; the 8-spin vs 8-oscillator comparison is SPECULATIVE and compares different targets) | K6 claims 34–35 |
| g from dynamics: Dirac packet in a weak B field (RESULTS #4, K5 #1) | **assigned to K7** | K7 brief B1 |
| Quantised charged string loop (RESULTS #4, K5 #4) | **settled** (bosonic: no J = ½; open-string states g = 2 at tree level, literature) | K8 A3 (claims 10–12) |
| Real walls: plasma-model Casimir piston at room temperature (RESULTS #5, K2 #1) | **assigned to K7** | K7 brief B2 |
| 3D FDTD ledger with a moving wall (RESULTS #5, K2 #3) | **settled in 1D** (exact, 1e-13–1e-14); 2D/3D **deferred** | K8 B2; 1D answers the questions, 3D is a separate project |
| Static 3D FDTD ledger of a 1 m cube with a conducting interior (K2 #3, first half) | **deferred** | K2's 2D static ledger already closes to 1e-14 and K8's moving-wall ledger to 1e-13; a 3D static run adds cost, not physics |
| Spinor ring with a π holonomy (RESULTS #6, K3 #5, K5) | **settled: refuted** | K8 A1 (claims 1–7) |
| K1 #3: 23/16, 17/16 and ν = 3/2 | settled (K6 B4) | K6 claims 44–46 |
| K1 #3 / K6 #5: the ν ≈ 0.75 exponent for p = 0 starts | **still open** (localised to p = 0 starts; three mechanisms refuted) | K8 D4 (claim 43) |
| K1 #4: N-body gravity without softening (regularised binaries), and the version on an expanding background (link to K2's dark-energy cube) | **deferred** | heavy, off this round's themes; the brief lists it as "deferred unless the user asks" |
| K1 #5: shear-pair criterion in the literature | settled (not found; stays low-novelty) | K6 claim 47 |
| K2 #2: a lone cube with outside modes (sign-definite statement for a real closed box) | **still open** | not in the K7/K8 briefs; hard (scattering or worldline methods; literature first) |
| K2 #4: local ⟨T^μν⟩ inside the cube | **settled** | K8 B1 (claims 13–17) |
| K2 #5: cosmology with massive ν; bound cube | **settled** | K8 B3 (claims 22–23); whether Planck's Ω_m includes ν is to verify |
| K3 #1: Mp(2N) sign (−1)^N vs Spin(N) | **settled** (derivation note) | K8 E3 (claim 47) |
| K3 #2: measured zero-point difference H₂/D₂ | **settled** | K8 E2 (claim 46) |
| K3 #3: Gouy factor 2 (Feng & Winful) | **deferred** | brief: "deferred unless the user asks"; literature reading, off the ring/cube themes |
| K3 #4: Na₃ half- vs integer-j re-analysis | **deferred** | brief: "deferred unless the user asks"; needs the disputed spectra |
| K4 #1: the real-signal constant 1.380 in the literature | **still open** | not in the K8 brief; low priority (very likely known) |
| K4 #3: Levitin–Toffoli's tight family | **settled** | K8 C2 (claim 31) |
| K4 #4: non-Markovian baths and driving | **settled**, with **changes** to K4 statements | K8 C1 (claims 24–30) |
| K4 #5: ML bound for Zitterbewegung in QFT | **deferred** | brief: "deferred unless the user asks"; needs a QFT vacuum treatment |
| K4 #6: rotational speed limit for spin j; Berry-phase version; literature for the 4π statement | **settled**; the literature statement was not found | K8 C3 (claims 32–34) |
| K5 #2: self-consistent charged null ring with its own EM stresses | **settled** (g = 2 + 4α/π, toy) | K8 A2 (claims 8–9) |
| K5 #3: literature (is g = 1 + v²/c² known? Lynden-Bell §IV and Hestenes eq. 141 verbatim; Huang's "spin"; Darwin ↔ ZB source; (g − 1) scaling; measured 2P value) | **still open** | not in the K7/K8 briefs; pure literature reading |
| K6 #1: literature for claims 13–14; proof of claim 15 | **claim 15 proved**; 13–14 not found stated; the isoholonomic relative was found | K8 E1 (claims 44–45) |
| K6 #6: the home tick experiment with real data | **deferred (needs the user)** | the analysis script is ready (K6 B3) |
| The vacuum "pull" (suction, Le Sage, voids, dark energy, magnetic stress) | **assigned to K7** | K7 brief Part A |

## Open questions & suggested next experiments
1. **Why are the β-FPUT frozen windows where they are?** Map the q₀ = 1 breather's stability windows against (N, βε) and compare them with the trajectories (exceptions N = 16 and 33). A literature search on q₀ = 1 q-breathers with fixed ends should come first.
2. **Does the quantum chain's time-averaged meter really stop at ≈ 0.97?** This needs N = 20–22 with more realisations, a check of the low-tail realisations (rare-region effects?), and W = 0.5, where the model says 0.993.
3. **The ν ≈ 0.75 return exponent** (sa4's concrete next test, `sa4_report.md` §4.3).
4. **Moving walls in 3D**, where the spectrum is not equidistant, and the quantum (vacuum) version of B2: photon creation by a moving mirror.
5. **Is the spinor-ring identity g_E = 1 + ⟨σ_z⟩/(2J) in the bag-model literature?** It very likely is.
6. **The 0.159·v/c wobble of E₁/ω₁** and the counter-rotating residue 0.75(g/ω₀)² are numerical coefficients awaiting derivations (no π-reading is offered for 0.159 without one).
7. Carried over: the bench/home experiments with the user's data; K2 #2 (a lone real cube); K4 #1 (1.380 literature); K5 #3 (literature); the K3/K4 deferred items above.

## Review record
A senior reviewer (Fable) attacked the complete draft against the brief, the program rules, the four subagent reports, the lead's checks and the scratchpad. It recomputed with its own code:
- the annulus g values (shooting solver: 1.9992704 / 1.6588354 / 1.6369814; 0.499258 μ_B and 1.4996336 with Φ₀/2) and the identity (1e-9–1e-12);
- 2/π for the massless strip;
- g = 2 + 4α/π from the stated assumptions;
- Z₃(2), −Z₃(2)/16π² and π/16;
- the cube centre by a direct image sum (−0.269624) and the face, edge and corner coefficients by hand;
- the t₁ ratios (1.069128 / 1.539601 / 3.929587; the lead's and sa3's forms are identical);
- the moving-mirror force and the Doppler rate (2.00066 εω₁);
- the claim-44 proof including gcd > 1 (max violation 3e-16);
- the H₂/D₂ arithmetic, the spin-j angles, and the D3 envelope limits (0.97411 / 0.99285, r = 7/6, 2/3).

**All matched.** It found no critical error and the proof of K6 claim 15 correct. All 16 objections were accepted; what changed:
1. **(major)** K4's dephasing statement is not overturned. K4 claim 9 concerns Markovian dephasing; K8 tested an energy-exchange bath with one special start. The "Changed" bullet, summary item 4 (now with the idealisations: special start, resonance, rotating-wave coupling) and the C1 pure-dephasing argument (orthogonality needs e^{−Γ} = 1, not e^{−Γ} > 0) were rewritten.
2. **(major)** "Every other length thaws and shares out its energy" became "leaves the frozen state within ~1e5; the seven lengths followed further equalise by 1e6–1e8". The scoreboard's "settled for α" became "settled at N = 32, 64; N = 16 open".
3. **(major)** The breather criterion's "21 of 23" now carries its denominators (23 of 33 lengths analysed), the base rate (19/23 for "always broken"), the informative 3-of-4 scores and sa4's counter-example (N = 32, ε = 0.015). It "partly accounts for" the pattern.
4. **(major)** D3: "≈ 0.97, not 1" became "still rising at N = 20; a model predicts ≈ 0.97; the data cannot yet tell 0.97 from 1". r = 7/6 corrected. K6's 0.895 is "consistent within noise", moved out of "Changed".
5. **(major)** Cube:
   - the perfect-conductor caveat was added to the summary;
   - "negative everywhere" now reads "at every point computed (grid + asymptotics)";
   - "K2's refutation reinforced" became "consistent with K2; adds that the +0.0917 is not located anywhere";
   - the −0.1047 + π/16 split is K2 claim 11's arithmetic, so only its local reading is new, and the +π/16 is explained as the finite remainder of a divergent negative edge energy.
6. **(major)** Rings:
   - the spinor's angular π is distinguished from E5's light-speed "π per trip" (sa1's point, which the draft had dropped);
   - "spin ½ is lost" was made gauge-honest (with the canonical J the moment gives at most g = 1, so by either count no g = 2);
   - the K3 guess is no longer put in quotation marks: K3 #5 only asked "whether g changes";
   - the summary says that 1.64 uses the total energy as the mass.
7. **(major)** E2:
   - disclosed that no prediction was posted (a §3.3 breach);
   - the Y₀₀ step is "at the level of the neglected terms";
   - the D₀ citation is marked doubtful (the reviewer finds arXiv:1804.11143 reports the ortho value).
8. (minor) Claim 44's equality condition: "two occupied levels and T the minimal period" (not "adjacent levels"); valid for gcd > 1.
9. (minor) Claim 8: relative deviation (lead) vs absolute g shift (sa1) labelled; the items not checked by the lead are named.
10. (minor) The header now separates substantive checks from arithmetic ones and lists the claims the lead did not re-check independently. (Recounting them afterwards, the lead found the total was 53 of 54, not 46 of 47 as in the draft; corrected.)
11. (minor) Claim 1: conditions added (an electrostatic potential breaks the identity); "probably a known virial-type identity; one search did not find it". The reviewer's recollection of a 1960s quark-model source was not verified and is not cited.
12. (minor) Labels:
    - claim 4 no longer cites the project's own K3 as "ESTABLISHED";
    - claim 47 is "standard; source located, not read";
    - claim 31 no longer asserts a typo in the published PRL;
    - claim 26's attribution is narrowed (Hörnedal & Sönnerborn, PRA 108, 052421, via the reviewer's secondary citation).
13. (minor) B2 wording:
    - "number of quanta" is now "in quantum language";
    - the ×0.41 / ×3.8 cases are separated by phase and time;
    - two misleading panel titles in `sa2_moving_wall_ledger.png` were fixed ("the total changes ×0.4–×4"; "spreads to higher (mostly odd) modes"; script re-run, numbers unchanged);
    - the "≈ 1/2π" hint for 0.159 was dropped.
14. (minor) Transcriptions: Dicke angle at j = 50; Deffner–Lutz "exists for γ₀ > 25.4, visible above ≈ 40"; field scaling 1/(1 − cos θ) at fixed ⟨H − E₀⟩; summary item 4 states the time-integrated form.
15. (minor) The scratchpad timestamp slips are now disclosed here, and sa4's P3 and P12 were added to the failed predictions.
16. (minor) Scoreboard rows were added for quantum vs classical return times, the static 3D FDTD ledger and K1 #4's expanding-background variant; this record replaces the placeholder.

Not changed: the reviewer's suggestion to cite a possible 1960s source for claim 1 (its own memory, unverified; not cited per §3.5).

## Files
- **Subagent reports:** `experiments/k8/sa1_report.md`, `sa2_report.md`, `sa3_report.md`, `sa4_report.md`.
- **sa1 (rings):** `experiments/k8/sa1_ringcore.py`, `sa1_checks.py`, `sa1_scan.py`, `sa1_a2_selfstress.py`, `sa1_a3_strings.py`; data `sa1_ring_g_data.csv`, `sa1_a2_selfstress_table.csv`; logs `sa1_*_log.txt`.
- **sa2 (cube):** `experiments/k8/sa2_cube_lib.py`, `sa2_cube_local.py`, `sa2_cube_integral.py`, `sa2_moving_lib.py`, `sa2_moving_wall.py`, `sa2_adiabatic_scan.py`, `sa2_moving_wall_modes.py`, `sa2_cosmo_nu.py`; outputs `sa2_*_output.txt`, `sa2_*.csv`.
- **sa3 (speed limits):** `experiments/k8/sa3_drive.py`, `sa3_memory.py`, `sa3_heom.py`, `sa3_lt.py`, `sa3_spin.py`; results `sa3_*_results.json`, `sa3_drive_*.json`.
- **sa4 (equalisation):** `experiments/k8/sa4_runs.py`, `sa4_extend.py`, `sa4_qb.py`, `sa4_krylov.py`, `sa4_d4_return.py`, `sa4_analyze.py`, `sa4_chain_analyze.py`, `sa4_queue.sh`, `sa4_chain.sh`; tables `sa4_summary.txt`, `sa4_chain_summary.txt`, `sa4_d4_summary.txt`, `sa4_*.csv`. Checkpoints live in `experiments/k8/sa4_ckpt/` (git-ignored); the summary modes rebuild every table and figure from them in about 3 s. The long campaigns need about 4.4 core-hours (`sa4_report.md` §9).
- **Lead:** `experiments/k8/k8_verify.py` (parts A, B1, B2, C, D1, D3, E; each < 3 min) and `experiments/k8/k8_part_e.py` (8 s; output `k8_part_e_output.txt`).
- **Figures (all looked at):** `figures/k8/`:
  - sa1: `sa1_ring_g.png`;
  - sa2: `sa2_cube_energy_map.png`, `sa2_cube_asymptotics.png`, `sa2_cube_integral.png`, `sa2_moving_wall_ledger.png`, `sa2_adiabatic_scaling.png`, `sa2_cosmic_ledger.png`;
  - sa3: `sa3_drive.png`, `sa3_memory.png`, `sa3_memory_dl.png`, `sa3_lt.png`, `sa3_spin.png`;
  - sa4: `sa4_d1_nscan.png`, `sa4_d1_times_vs_N.png`, `sa4_d1_vs_R.png`, `sa4_d1_even_modes.png`, `sa4_qb_floquet.png`, `sa4_d2_alpha.png`, `sa4_d3_meter.png`, `sa4_d3_factorisation.png`, `sa4_d4_split.png`;
  - lead: `k8_part_e.png`.
- **Re-run from the project root**, prefixed `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`: `.venv/bin/python experiments/k8/<script>.py` (arguments as listed in each report).
