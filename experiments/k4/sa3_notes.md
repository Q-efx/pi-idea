# K4.sa3: H4, the 1 m³ cube's ultimate limits (notes)

Scripts (run from the project root, each takes under 10 s):
- `.venv/bin/python experiments/k4/sa3_cube_limits.py` prints all rates, the Lloyd/Bremermann/Bekenstein numbers and the sanity table, and draws `figures/k4/sa3_cube_rates.png`.
- `.venv/bin/python experiments/k4/sa3_thermal_pure_state.py` checks that a thermal state is stationary, measures how fast thermal-like pure states orthogonalise against N, checks the ML N-cycle formula, and draws `figures/k4/sa3_thermal_pure_state.png`.

Every formula is dimension-checked in code with `sympy.physics.units`; all 11 checks pass. π, 2 and ln 2 are pure numbers.

## 0. What the papers actually say (checked against the arXiv full texts)

| Item | What I found | Status |
|---|---|---|
| Margolus & Levitin, "The maximum speed of dynamical evolution", *Physica D* **120**, 188–195 (1998), arXiv:quant-ph/9710043 | Eq. (4): τ⊥ ≥ h/(4E), where E is the **average energy minus the ground-state energy**, so τ⊥ ≥ πħ/(2⟨E−E₀⟩). The bound is reached by (\|0⟩+\|2E⟩)/√2. | ESTABLISHED (read in the text) |
| ML, MT form as they quote it | Eq. (5): τ⊥ ≥ h/(4ΔE). Reference: Mandelstam & Tamm, J. Phys. (USSR) **9**, 249–254 (1945). | ESTABLISHED |
| ML, long sequences | Eq. (13): an **exact cycle of N mutually orthogonal states** needs τ⊥ ≥ (N−1)/N · h/(2E). Equality holds only for the equal-weight harmonic ladder, Eq. (14). Quote: "for very long evolutions that form a closed cycle, the maximum transition rate between orthogonal states is only half as great as it is for an oscillation between two states." Sec. 2.3 shows that ordinary macroscopic systems can reach 2E/h for long (non-cyclic) sequences. | ESTABLISHED. VERIFIED numerically for N = 2…1000: step·2E/h = (N−1)/N, Gram matrix orthogonal to 1e−13 |
| ML abstract, "adding one joule … never … more than about 3×10³³ operations per second" | This is the **long-sequence** rate 2E/h = 3.018×10³³ s⁻¹ J⁻¹. It is not the two-state rate 4E/h = 6.04×10³³. | VERIFIED |
| ML on frames | Count orthogonal states in the rest frame. "a system with total relativistic energy E_r cannot pass through more than 2E_r t_r/h different orthogonal states". Here ML themselves use the total energy as an (upper) bound. | ESTABLISHED |
| Lloyd, "Ultimate physical limits to computation", *Nature* **406**, 1047–1054 (2000), arXiv:quant-ph/9908043 | "a system with average energy E can perform a maximum of 2E/πħ logical operations per second. A one kilogram computer has average energy E = mc² = 8.9874×10¹⁶ joules. Accordingly, the ultimate laptop can perform a maximum of 5.4258×10⁵⁰ operations per second." Lloyd's numbers count **two-state flips** (NOT gates). Operations that cycle through many states go "at a rate E/πħ — half as fast". His memory estimate (photons only, 1 kg in 1 L): k_BT = 8.10×10⁻¹⁵ J, T = 5.87×10⁸ K, S = 2.04×10⁸ J/K, I = 2.13×10³¹ bits. On energy: "in order to take full advantage of the memory space available, the ultimate laptop must turn all its matter into energy … looks like a thermonuclear explosion". For ordinary matter he estimates "~10⁴⁰ operations per second". | ESTABLISHED. VERIFIED below |
| Bremermann | (i) 1962, "Optimization through evolution and recombination", in *Self-Organizing Systems* (Yovits, Jacobi, Goldstein eds., Spartan Books). There he states the conjecture "No data processing system whether artificial or living can process more than 2×10⁴⁷ bits per second per gram of its mass", derived from E_max = mc², ΔE·Δt ≥ h, giving E_max/h bits per unit time. (ii) Proc. 5th Berkeley Symposium (1967), "Quantum noise and information" (title to verify). (iii) Int. J. Theor. Phys. **21**, 203 (1982). The "limit" usually quoted, mc²/h = 1.3564×10⁵⁰ bit/s per kg, is the 1962 formula. The 2×10⁴⁷ per gram is that value rounded up by a factor of 1.47. | ESTABLISHED (1962 text read online; 1967 title to verify) |
| Bekenstein, "Universal upper bound on the entropy-to-energy ratio for bounded systems", *Phys. Rev. D* **23**, 287–298 (1981) | S ≤ 2πk_B R E/(ħc). R is the radius of a sphere enclosing the system and E is the **total** energy including rest mass. Black holes attain the bound. Proof for QFT: Casini, *Class. Quantum Grav.* **25**, 205021 (2008), via positivity of relative entropy. | ESTABLISHED (abstract and Wikipedia summary; I did not read the paper's full text) |

## 1. The rates: cube variant × energy choice

Single-step ML rate 2E/(πħ) = 4E/h. For a long sequence of distinct states, halve it (2E/h); Bremermann is E/h (a quarter). The spread row uses Mandelstam–Tamm, 2ΔE/(πħ).

| Energy choice | 1 m³ air, 20 °C, 1 atm (1.204 kg) | 1 m³ water, 20 °C (998.2 kg) | 1 kg |
|---|---|---|---|
| rest energy mc² | E = 1.08×10¹⁷ J → **6.5×10⁵⁰ /s** | 8.97×10¹⁹ J → **5.4×10⁵³ /s** | 8.99×10¹⁶ J → **5.43×10⁵⁰ /s** |
| nuclear: all nucleons burned to ⁵⁶Fe | 0.124 % of mc² → 8.1×10⁴⁷ /s | 0.175 % → 9.5×10⁵⁰ /s | hydrogen: 0.892 % → 4.8×10⁴⁸ /s |
| chemical | ≈ 0 (N₂/O₂ is already at its chemical ground state) | ≈ 0 (water is already burned) | H₂+O₂ mixture: 1.59×10⁷ J → 9.6×10⁴⁰ /s |
| thermal ⟨E−E₀⟩, ML | 2.52×10⁵ J → **1.5×10³⁹ /s** | 7.04×10⁸ J → **4.2×10⁴² /s** | water: 7.05×10⁵ J → 4.3×10³⁹ /s |
| thermal spread ΔE = √(k_BT²C_V), MT | 3.20×10⁻⁸ J → **1.9×10²⁶ /s** | 2.22×10⁻⁶ J → **1.3×10²⁸ /s** | water: 7.0×10⁻⁸ J → 4.2×10²⁶ /s |
| thermal equilibrium state ρ ∝ e^{−βH}, actual rate | **0** (stationary) | **0** | **0** |

All entries are VERIFIED (computed in `sa3_cube_limits.py`). The inputs and their status:
- **Air.** N = pV/(k_BT) = 2.5035×10²⁵ molecules (41.57 mol, M = 28.966 g/mol).
  - ⟨E−E₀⟩: translations and rotations give 252.4 kJ, vibrations 0.09 kJ, total 252.5 kJ. E3 used pV/(γ−1) = 253.3 kJ (Ar counted as diatomic there). The reference point is the ideal-gas ground state: molecules at rest, J = 0, v = 0.
  - Against **frozen air at 0 K**, add the cohesive and latent energy, which gives ≈ 0.53 MJ and a rate of 3.2×10³⁹ /s. This is rough: N₂ latent heats come from memory and are to verify. On the log scale it is a 0.3-decade shift. The ortho/para nuclear-spin constraints on J = 0 are ignored (changes of order k_B·3 K per molecule).
  - C_V = 863.2 J/K.
- **Water.** The reference point is **ice Ih at 0 K**, with the zero-point motion inside E₀.
  - Ice from 0 to 273 K: 5.18 kJ/mol. This assumes C_p ∝ T^n, with n fixed by C_p(273 K) = 37.8 J/(mol K) and the calorimetric S(273 K) = 38.09 J/(mol K) (Giauque & Stout 1936). Both numbers are from memory, to verify, ±0.3 kJ/mol.
  - Melting: 6.007 kJ/mol (ESTABLISHED). Liquid from 0 to 20 °C: 1.51 kJ/mol.
  - Total 12.70 kJ/mol = 705 kJ/kg, so ⟨E−E₀⟩ = 7.04×10⁸ J per m³.
  - c_v(20 °C) = 4.157 kJ/(kg K) (IAPWS value, to verify); ρ = 998.207 kg/m³.
- **Nuclear.** Atomic-mass bookkeeping down to ⁵⁶Fe, which has the lowest mass per nucleon (ESTABLISHED). Electron capture p→n is included; neutrino losses are ignored. This is the ground state at fixed baryon number.
- **Chemical, 1 kg.** 2H₂+O₂ → 2H₂O(l), Δ_fH = −285.83 kJ/mol (CODATA), giving 15.9 MJ/kg of mixture.

**Lloyd reproduced (VERIFIED).**
- 2mc²/(πħ) = 5.42557×10⁵⁰ /s with CODATA constants. With Lloyd's rounded constants (ħ = 1.0545×10⁻³⁴, c = 2.9979×10⁸) I get 5.42585×10⁵⁰, i.e. exactly his "5.4258×10⁵⁰".
- Photon-gas memory, 1 kg in 1 L: T = 5.871×10⁸ K, S = 2.041×10⁸ J/K, I = 2.133×10³¹ bits. All match.
- 1 kg black hole: R_s = 1.4852×10⁻²⁷ m, I = 3.8273×10¹⁶ bits. Both match.
- Operations per bit per second: 2.5×10¹⁹. Lloyd writes "≈10¹⁹"; his formula carries a 1/π that the text extraction dropped, and with it the value is 2.5×10¹⁹.

**Bremermann factor (VERIFIED).** ML single step / Bremermann = 4E/h ÷ E/h = **4 exactly**. ML long sequence / Bremermann = **2 exactly**. For 1 kg: Bremermann 1.356×10⁵⁰, ML long sequence 2.71×10⁵⁰, ML single step 5.43×10⁵⁰ per second. The factor comes only from which uncertainty constant is used: Bremermann took ΔE·Δt ≥ h, ML proved h/4 for one step and h/2 per step for long runs.

## 2. Which E is the right one (the centre of H4)

1. **E₀ is the ground state of the Hamiltonian that actually generates the dynamics, in the sector the dynamics can reach.** ESTABLISHED (ML 1998, Sec. 2: "if … no energies below some E_min are allowed, we should take our zero of energy there").
   - A constant added to H (E4: "+1000 to every energy changes nothing") only multiplies the state by a global phase. It cannot make the state orthogonal to itself.
   - So **mc² of conserved particles is such a constant**. The rest-energy pointer of 1 kg turns at mc²/ħ = 8.5×10⁵⁰ rad/s, but all components turn together and nothing changes.
   - A complete change needs a **relative** phase of π between components. That is the precise sense in which "π = 100% change" lives here (see K4.sa1/sa2).
2. **A loose bound is still a bound.** With any reference E_ref ≤ E₀, the inequality τ⊥ ≥ πħ/(2⟨E−E_ref⟩) remains true, just weaker. So Lloyd's 5.4×10⁵⁰ is a true upper limit for 1 kg of anything.
   - It is reachable only if the dynamics can convert the rest mass: matter–antimatter annihilation, or baryon-number violation through black-hole formation and evaporation. Lloyd says so explicitly (he conserves energy, charge and angular momentum but not baryon number, and he states that the laptop "must turn all its matter into energy").
   - For ordinary matter on ordinary timescales the relevant E − E₀ is thermal plus chemical: 10⁵–10⁹ J per m³ instead of 10¹⁷–10²⁰ J. That brings the ceiling down by 11 to 12 orders of magnitude. NEW-OBSERVATION (bookkeeping only, high confidence).
3. **The thermal (equilibrium) cube does not change at all.**
   - ρ ∝ e^{−βH} commutes with H, so ρ(t) = ρ. VERIFIED: ‖ρ(t)−ρ‖ = 1.1×10⁻¹⁵ for a random 6×6 H, even though Tr ρ ΔH² ≠ 0.
   - The MT bound for mixed states holds but is not tight here. Its rate is 0, not 10³⁹.
   - The speed limits say how fast a suitably prepared state could change, not how fast equilibrium air does.
4. **For any thermal-like pure state, the spread ΔE (MT) binds, not ⟨E−E₀⟩ (ML).** NEW-OBSERVATION in this form (the general idea is standard; the numbers are new here; high confidence). Evidence from `sa3_thermal_pure_state.py`:
   - Take N oscillators with canonical weights. Then S(t) = Π(1−q_i)/(1−q_i e^{−iω_it}), and |S| ≥ Π(1−q)/(1+q) > 0, so **exact orthogonality is never reached**. Only "99.99…%" change is possible.
   - The first time the overlap reaches 1% is t = 2.146 ħ/ΔE = √(ln 100)·ħ/ΔE, the Gaussian value, reproduced to 3 digits at N = 10⁵.
   - That is 1.459× the MT-for-1% bound ħ·arccos(0.1)/ΔE, and the bound was never violated.
   - It is far above the ML time: the ratio grows as N^0.500 (fit for N ≥ 10³).
   - Reason: ΔE/⟨E−E₀⟩ ≈ 1/√N. For the cube: air 1.27×10⁻¹³, water 3.15×10⁻¹⁵.
   - Extrapolated: air reaches 1% overlap after ~7×10⁻²⁷ s, i.e. ~1.4×10²⁶ global complete changes per second. The ML time is 6.6×10⁻⁴⁰ s, a gap of 1.1×10¹³. Water: ~10²⁸ /s, gap 4×10¹⁴.
   - To actually run at the ML rate 2E/h, ML's own construction (Sec. 2.3) needs a flat energy distribution from E₀ up to 2E, so ΔE ≈ 0.58 E. For the air cube this is a superposition ranging from "frozen solid" to "twice as hot". It is about as far from thermal as a state can be. (The unified bound τ ≥ max(πħ/2E, πħ/2ΔE) is usually credited to Levitin & Toffoli, PRL 103, 160502 (2009), to verify.)
   - The canonical ΔE also assumes a canonical preparation. A cube whose energy is known more sharply (microcanonical window δE) changes even more slowly, at ~δE/ħ.
5. **Local versus global "100% changes".** NEW-OBSERVATION, medium-high confidence; the oscillator model supports it.
   - **Global.** The whole cube's quantum state becomes orthogonal to its earlier self ~10²⁶ times per second (MT, set by ΔE).
   - **Local, counted separately.** Each molecule's own state changes completely at about k_BT/ħ = 3.8×10¹³ /s: a thermal wave packet moves its own width in ~ħ/k_BT = 2.6×10⁻¹⁴ s. Summed, N·k_BT/ħ = 9.6×10³⁸ /s, the same order as the thermal ML ceiling 1.5×10³⁹. Per molecule the ML rate is 3k_BT/(πħ) = 0.95 k_BT/ħ.
   - **Collisions** complete 8.8×10³⁴ /s.
   - Lloyd's "operations" are **local** counts summed over parallel gates (he notes ΔE_total ≈ √N·ΔE_gate ≪ E). That is why the thermal ML number is meaningful as a ceiling on local events, while the global state moves through only ~ΔE·t/ħ mutually orthogonal states.
   - The many-body product makes the global state orthogonal through N tiny changes (Π(1−a/N) → e^{−a}, an orthogonality-catastrophe-like effect) long before any single molecule has changed completely.
   - The wave-packet picture is a choice of decomposition (unravelling) of the stationary ρ. That choice is physically motivated by decoherence, but it is a choice.

**Verdict.** The right E is ⟨E−E₀⟩ above the ground state of the Hamiltonian and particle content the dynamics can actually change; for a room-temperature cube that is the thermal (plus any chemical) energy. Rest energy gives a valid but unreachable ceiling unless matter is annihilated. The equilibrium cube changes at rate 0, and a realistic warm pure state is limited by ΔE, not E. The realistic number for air is therefore "thermal". Read as a ceiling on local events, it is ~10³⁹ /s, and warm air already runs within a factor ~2 of it. Read as whole-cube orthogonal states, it is ~10²⁶ /s.

## 3. Information bounds (R = √3/2 m)

- Bekenstein's R must enclose the system. The smallest sphere containing a 1 m cube is the circumscribed sphere through its 8 corners, R = √3/2 m = 0.866 m. The inscribed sphere (0.5 m) would cut the corners off. The bound is linear in R, so this choice is a factor of 1.73 against 16 to 17 orders of magnitude of slack.

| | Bekenstein 2πRE/(ħc ln2), E = mc² | Actual entropy S/(k_B ln2), 20 °C | All mc² turned into light in 1 m³ | Holographic, sphere R |
|---|---|---|---|---|
| air | 2.69×10⁴³ bits | 8.61×10²⁶ bits (S = 8241 J/K; 198.23 J/(mol K) incl. mixing) | 1.4×10³² bits (T = 1.1×10⁸ K) | 1.30×10⁷⁰ bits |
| water | 2.23×10⁴⁶ bits | 3.98×10²⁹ bits (S = 3.81×10⁶ J/K; 68.68 J/(mol K)) | 2.1×10³⁴ bits (T = 5.9×10⁸ K, the same as Lloyd's 1 kg/L) | 1.30×10⁷⁰ bits |
| 1 kg | 2.23×10⁴³ bits | water: 3.98×10²⁶ bits | 1.2×10³² bits | (same sphere) 1.30×10⁷⁰ |

- Standard entropies used (298.15 K, 1 bar; CODATA key values): N₂ 191.609, O₂ 205.152, Ar 154.846, CO₂ 213.785, H₂O(l) 69.95 J/(mol K). Last digits to verify.
  - They were corrected to 293.15 K and the partial pressures, plus ideal mixing.
  - VERIFIED from statistical mechanics (Sackur–Tetrode, rigid rotor, vibration, O₂ triplet): N₂ 191.56 (−0.02 %), O₂ 205.13 (−0.01 %), Ar 154.85 (0.00 %).
- The holographic bound for R = 0.866 m equals the Bekenstein bound of a black hole of that radius: M = 5.8×10²⁶ kg ≈ 98 Earth masses. VERIFIED, both 1.3013×10⁷⁰.
- Slack: Bekenstein exceeds the actual entropy by 3×10¹⁶ (air) and 6×10¹⁶ (water). Roughly, Bekenstein counts as if every particle could store information down to its Compton wavelength, while real matter stores it at the thermal scale. Holographic exceeds Bekenstein for 1 kg by 6×10²⁶. NEW-OBSERVATION as phrasing; the numbers are VERIFIED.
- **Where the 2π comes from.** ESTABLISHED context; my algebraic reconstruction checked by hand.
  - In the heuristic argument (Bekenstein 1981; generalized second law), a box of radius R and energy E is lowered to just outside a black hole's horizon.
  - At its centre, a proper distance ≈ R from the horizon, the redshift factor is ≈ κR/c², so the hole gains only ΔE_∞ ≈ E·κR/c².
  - The hole's entropy rises by ΔE_∞/T_H with T_H = ħκ/(2πck_B). That gives ΔS_BH = 2πk_B E R/(ħc). Surface gravity κ cancels.
  - The generalized second law then demands S_box ≤ ΔS_BH.
  - So **Bekenstein's 2π is the 2π of the Hawking/Unruh temperature**, k_BT = ħa/(2πc). That in turn is the period 2π of the Euclidean (imaginary-time) angle around a horizon. Equivalently (Bisognano–Wichmann, 1975/76, to verify), the vacuum in a Rindler wedge is thermal with respect to the boost generator at "inverse temperature" 2π. Casini (2008) uses exactly this modular Hamiltonian, K = 2π∫x T₀₀.
  - For the π idea: this 2π is **one full turn** (of an imaginary-time angle), not the π of a complete change.
  - The heuristic buoyancy details were debated (Unruh & Wald 1982, to verify).

## 4. Sanity table (VERIFIED unless marked rough)

| Process | Rate [1/s] | Comment |
|---|---|---|
| ML ceiling, 1 m³ water, rest energy | 5.4×10⁵³ | unreachable without annihilation |
| ML ceiling, 1 kg, rest energy (Lloyd) | 5.43×10⁵⁰ | Bremermann: 1.36×10⁵⁰ |
| ML ceiling, air, thermal | 1.5×10³⁹ | |
| Σ over molecules of k_BT/ħ (air) | 9.6×10³⁸ | local wave-packet changes; within ×1.6 of the ceiling |
| Lloyd's "ordinary matter" computer, 1 kg | ~10⁴⁰ | Lloyd's estimate |
| molecular collisions in 1 m³ air | 8.8×10³⁴ | d = 3.7 Å (to verify), ⟨v⟩ = 463 m/s, mean free path 66 nm, 7.0×10⁹ collisions per molecule per second; 1.7×10⁴ below the thermal ceiling |
| whole-cube orthogonal states, air (MT, ΔE) | 1.9×10²⁶ (1.4×10²⁶ at 1 % overlap) | canonical preparation assumed |
| thermal photons in 1 m³ at 20 °C | ML 3.4×10²⁸; MT 1.8×10²¹; wall hits 2.3×10²³ | E = 5.59 µJ, 5.11×10¹⁴ photons, C_V = 7.62×10⁻⁸ J/K, ΔE = 3.0×10⁻¹³ J; wall hits assume black walls |
| exascale supercomputer | ~10¹⁸ FLOP/s | rough |
| laptop | ~10¹² ops/s | rough |
| equilibrium cube (ρ ∝ e^{−βH}) | 0 | stationary |

The local events (collisions, photon wall hits) outnumber the global MT count. That is no contradiction: each event is a complete change of a *part*. Mutually orthogonal states of the *whole* number only ~ΔE·t/ħ.

**Dark energy and zero-point energy (for K2).** Both sit in E₀, as constants identical in every state of the cube. They therefore give **zero** change capacity. If one naively inserted the 5.3×10⁻¹⁰ J of dark energy per m³ into 2E/(πħ), one would get 3.2×10²⁴ /s. That number is meaningless for the same reason mc² of conserved matter is.

## 5. Plain language (for the user)

Your 1 m³ cube can change "100%", into a state with nothing in common with the one before, at most N times per second, where N = 4E/h: four times its energy divided by Planck's constant.
- With E = mc² (Lloyd's "ultimate laptop" choice) N is about 10⁵⁰ for a kilogram, but only if you could turn the matter itself into light, for example with antimatter.
- Ordinary air can only rearrange its heat (253 kJ), so its ceiling is N ≈ 10³⁹ per second. The molecules really do get close to that: each one "renews" itself about 4×10¹³ times a second, and the whole cube sees about 10³⁵ collisions per second.
- The cube **as a whole**, though, becomes a completely new quantum state only about 10²⁶ times a second, because that is set by how *uncertain* its energy is, not by how much it has.
- A cube sitting quietly in equilibrium does not change at all, rate 0.
- The π in all of this is the half-turn of a relative phase that makes a state 100% different. The rest energy turns the phase of everything together, and that never changes anything.

## Files
- `experiments/k4/sa3_cube_limits.py`, `experiments/k4/sa3_thermal_pure_state.py`, `experiments/k4/sa3_notes.md`
- `figures/k4/sa3_cube_rates.png` (horizontal log bar chart of all rates, viewed), `figures/k4/sa3_thermal_pure_state.png` (orthogonalisation time against N with the ML/MT lines, viewed)
