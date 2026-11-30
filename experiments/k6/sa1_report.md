# K6.sa1 — Ticks: dictionary, "2π⁻¹ = −360°", ticks per joule, and a home experiment — report

Scope: T1 (tick dictionary + observability + Compton-clock literature), T1b ("2π⁻¹ = −360°"), T2 (how many ticks energy buys), B3 ("see a tick at home", design and simulation only).
Status: done. Every item tested. One new elementary result (T2, off-midpoint cap) came out of a surprise in the data.
Rules: `research/00_PROGRAM.md` §3. Each prediction was posted to the scratchpad before its comparison (entries `[K6.sa1]` 14:54, 15:02, 15:04, 15:10).

## Plain-language summary (for the user)

1. **Your tick is the Planck relation.** One full turn (2π) of a quantum pointer takes the time h/E, so "energy = h × ticks per second".
   - Quoting energies in hertz is a choice of units (set h = 1), not a discovery. Since 2019 the SI even fixes h exactly, so the kilogram corresponds to 1.356·10⁵⁰ ticks per second.
   - Your 60 s tick belongs to an energy of 1.1·10⁻³⁵ J. That is the gap between two spin states of a proton in a magnetic field of 0.39 nT (about 1/100,000 of the Earth's field).
2. **A lone tick cannot be seen.** Shifting every energy by the same amount changes nothing measurable; we checked this to 50 digits.
   - Only *differences* tick visibly: atomic transitions, the 50 Hz voltage, the second hand of a clock against its dial.
   - So "2π = mc²" becomes: mc² × tick = h, and the mc² tick of a single particle is invisible on its own. It could only show up multiplied by a *difference* of times between two paths.
   - Whether the 2013 "Compton clock" really ticks at mc²/h is disputed in the literature.
3. **"2π⁻¹ = −360°" is right for turns, wrong for numbers.**
   - Undoing a full turn is a full turn backwards, and in the mathematics of rotations "inverse" really becomes "minus".
   - For the number 2π it fails: 1/(2π) = 0.159, not −6.283.
   - A nice twist: +360° and −360° end in the *same* position. Only the path remembers the direction.
   - A spin-½ particle needs 720° to come back; at 360° it picks up a minus sign.
4. **Energy buys complete ticks, not mere returns.**
   - A *complete* tick (0% → 100% → 0%) needs energy above the lowest occupied level. At most 2 × (that energy)/h complete ticks per second are possible, e.g. 3·10³³ per second per joule.
   - Only a 50/50 mix of two levels reaches this limit. It does so by being 100% different at exactly *half* a tick, which is your "π = 100%".
   - A state that is 100% different at any other moment gets at most half as many ticks.
   - A tick that merely *returns* without passing 100% can be far cheaper (a 99/1 mix returns 50× more often per joule).
   - mc² of matter at rest buys no ticks at all.
5. **You can see a tick at home** with a function generator, an oscilloscope, two resistors and two capacitors, or with a laptop sound card.
   - The pointer goes around once per 20 ms.
   - The "change" between the signal and a delayed copy runs 0% → 100% (5 ms) → 0% (10 ms).
   - Add a DC offset and the 10 ms return disappears.

## Claims ledger

| # | claim | status | evidence |
|---|---|---|---|
| 1 | E = h·f: energy can be counted in ticks per second (tick = h/E). "Energy in Hz" is the unit convention h = 1; h is exact in the SI since 2019 | ESTABLISHED (Planck relation; SI 2019) | `sa1_ticks.py` |
| 2 | Tick table (10 rows: e⁻ and p Compton, ZB, 1 J, H 1S–2S, 532 nm, 1 eV, Cs, 50 Hz, 60 s). Every row dimension-checked twice: SI-exponent bookkeeping and sympy units (agreement 1.2e-16) | VERIFIED (inputs ESTABLISHED with sources) | `sa1_tick_table.csv`, `figures/k6/sa1_tick_ladder.png` |
| 3 | SI second = 9 192 631 770 Cs-133 hyperfine ticks exactly; tick 1.087827757·10⁻¹⁰ s, hν = 6.0911·10⁻²⁴ J = 3.8018·10⁻⁵ eV | ESTABLISHED (BIPM, "SI base unit: second", quoted; SI Brochure 9th ed. 2019) | web search; `sa1_ticks.py` |
| 4 | H 1S–2S: f = 2 466 061 413 187 035(10) Hz (2011), 2 466 061 413 187 018(11) Hz (2013); tick 4.0550·10⁻¹⁶ s, 10.199 eV | ESTABLISHED (Parthey et al. PRL 107, 203001 (2011); Matveev et al. PRL 110, 230801 (2013)) | web search; the two values differ by 17 Hz (1.1 σ combined) |
| 5 | The user's 60 s tick: ΔE = h/60 s = 1.1043·10⁻³⁵ J = 6.893·10⁻¹⁷ eV; mass equivalent 1.2287·10⁻⁵² kg. As a Larmor period: proton spin in 0.391 nT, electron spin in 0.595 pT (proton in 50 µT: 2129 Hz) | VERIFIED (arithmetic) | `sa1_ticks.py` |
| 6 | The user's chain "100 N·m × (100 m/s)²" has dimension kg·m⁴·s⁻⁴, not J. Not chased further (standing instruction) | VERIFIED (sympy) | `sa1_ticks.py` |
| 7 | H → H + C·1 changes no probability and no expectation value; a lone energy eigenstate's probabilities never move | ESTABLISHED (textbook) + VERIFIED: float64 ≤ 2e-11 at C = 1e4 (pure rounding, grows ∝ C·t); 5e-52 at 50 digits; eigenstate 3e-15 | `sa1_ticks.py` part 2a |
| 8 | Ramsey fringes, integrated in the *lab* frame (all absolute phases carried), depend only on the detuning δ. Shifting both levels by C = 300 or 1000 leaves the fringe curve unchanged to 4.3e-10 (ODE tolerance); changing the gap by +2 moves the central fringe by +2.000 | VERIFIED | `figures/k6/sa1_observability.png` |
| 9 | Two-arm interferometer with internal energy mc²: P = cos²(mc²Δτ/2ħ). Only the proper-time *difference* enters; the absolute τ is irrelevant to 3.7e-13 | VERIFIED (elementary) | `sa1_ticks.py` part 2c |
| 10 | For a recoiling atom the arm-difference frequency f_C·(λ_C/λ)²/2 equals the recoil frequency h/(2mλ²). Cs at 852 nm: 2066.34 Hz per photon recoil, 2.07·10⁵ Hz for 10 recoils (matches the order of the "~100,000 fewer oscillations per second" in the Berkeley release). It scales as 1/m, not m | identity VERIFIED (2e-16); recoil frequency ESTABLISHED. That this is what Lan et al. measured is to verify against the paper | `sa1_ticks.py` part 2c |
| 11 | "Compton clock" (Lan et al. 2013) claims a clock referenced to a particle's mass through its Compton frequency. This is contested; see the literature section. Our result (claims 7–10) does not decide the dispute. It shows that only differences are observable, and that the measured beat is a kinetic-energy (recoil) difference | literature: CLAIMED and CONTESTED (sources below); not adjudicated here | web search |
| 12 | With h, c and Δν_Cs fixed (SI 2019), 1 kg ↔ c²/h = 1.35639·10⁵⁰ Hz = 1.4755·10⁴⁰ Cs ticks per second | ESTABLISHED consequence; number VERIFIED | `sa1_ticks.py` |
| 13 | "x⁻¹ = −x" holds for turns: (e^{iθ})⁻¹ = e^{−iθ}, R(θ)⁻¹ = R(−θ) (≤ 3e-13 over θ ∈ [−4π, 4π]). The logarithm turns products of turns into sums (log R(a)R(b) = a + b) | ESTABLISHED + VERIFIED | `sa1_rotations.py` |
| 14 | "(2π)⁻¹ = −2π" for the number 2π: 0.159155 vs −6.283185. "2π⁻¹" means 2/π = 0.636620 by precedence | REFUTED (for numbers) | `sa1_rotations.py` |
| 15 | In SO(2), R(+360°) = R(−360°) = identity (6e-16). The sign survives only as the winding number ±1 of the path lifted to the covering line (π₁(SO(2)) = ℤ) | ESTABLISHED + VERIFIED | `sa1_rotations.py` |
| 16 | Spin ½: U(360°) = −1, U(720°) = +1, and U(+360°) = U(−360°) = −1. Interferometer with one arm turned: dark at 360° (I = 4e-33), bright at 720°. For a lone spinor the −1 is a global phase (probabilities change by 1e-16) | ESTABLISHED (Rauch et al. 1975; Werner et al. 1975, as cited in K4 #25b) + VERIFIED | `figures/k6/sa1_rotations.png` |
| 17 | Complete ticks (0 → 100% → 0, exact return): rate ≤ 2⟨E−E₀⟩/h and ≤ 2ΔE/h (E₀ = lowest occupied level). Equality only for 50/50 two-level states | ESTABLISHED in substance (ML 1998 and MT 1945, each applied twice: there and back; ML's "cycle of N orthogonal states" with N = 2, exact wording in ML 1998 to verify) + VERIFIED: 4,504 complete-tick states, 0 violations, max ratio 1.000000000000 reached only by the 597 exact 50/50 states | `sa1_t2_ticks.py`, `figures/k6/sa1_t2_ticks.png` |
| 18 | *Return* ticks are NOT capped by ⟨E−E₀⟩ or ΔE. 7.6% of random and 25.9% of dominant-ground states beat 2⟨E−E₀⟩/h (max ratio 1.08·10³). The 99/1 two-level state is 50× over the ML-type rate and 5.03× over the MT-type rate | VERIFIED; REFUTES the unqualified "ticks per second ≤ 2⟨E−E₀⟩/h" | same |
| 19 | Envelope for any exactly periodic state: return ticks/s ≤ 2⟨E−E₀⟩ / (h(1 − √F_min)), with F_min the lowest fidelity within a period. Equality iff exactly two levels are occupied. Proof: √F_min ≥ 2p₀ − 1 and ⟨E−E₀⟩ ≥ g(1 − p₀), with g the level spacing gcd. A second proof of claim 17 (F_min = 0) | NEW-OBSERVATION (elementary; likely known in some form; confidence high) + VERIFIED: 15,704 states, 0 violations, tight (slack 1.000000) | same |
| 20 | **Off-midpoint cap.** If a complete tick's 100% moment is *not* exactly at half the period, then complete ticks/s ≤ ⟨E−E₀⟩/h, half the general cap. Equality iff the occupied levels are {E₀, E₀+g, E₀+2g} with p₀ = p₂. Proof below (|sin nφ| ≤ n·sin φ) | NEW-OBSERVATION (proved; not seen stated; may be known; confidence high) + VERIFIED: 3,478 such states, max ratio 0.500000000000, 759 equality states all of the predicted form | same |
| 21 | Return ticks/s ≤ (E_max − E₀)/h, with equality iff two levels are occupied | VERIFIED (trivial: E_max − E₀ is a multiple of g) | same |
| 22 | MT-side envelope: return ticks/s ≤ 2ΔE/(h√(1 − F_min)) (the two-level curve) | conjecture: held for all 15,704 states, NOT proved (SPECULATIVE). Proven but looser: MT applied twice, π/(2 arccos√F_min) | same |
| 23 | 1 J above E₀ buys ≤ 2/h = 3.018·10³³ complete ticks/s; single 100% changes ≤ 4/h = 6.037·10³³ /s (= Lloyd's 2E/(πħ)) | VERIFIED; Lloyd ESTABLISHED (Nature 406, 1047 (2000), re-checked) | `sa1_t2_ticks.py` |
| 24 | Ticks are bought by energy above the lowest occupied level. mc² of conserved matter is a global phase and buys none | ESTABLISHED (ML 1998; K4 #21) + VERIFIED (claim 7) | — |
| 25 | A complete 60 s tick needs ⟨E−E₀⟩ ≥ h/120 s and ΔE ≥ h/120 s (= 5.52·10⁻³⁶ J), saturated by a 50/50 pair split by h/60 s = 1.10·10⁻³⁵ J. A 60 s return tick with 1% excited weight needs only 1.1·10⁻³⁷ J | VERIFIED | `sa1_t2_ticks.py` |
| 26 | LP/HP RC pair (R₁C₁ = R₂C₂): the outputs are exactly 90° apart at every frequency, with equal amplitude at f = 1/(2πRC) (48.2 Hz for 3.3 kΩ, 1 µF). Simulated with tolerances (R 1%, C 5%): 90.03 ± 0.99°, axis ratio 1.033 ± 0.025, pointer tick 20.0002 ± 0.0010 ms | ESTABLISHED (circuit theory) + VERIFIED (simulation) | `sa1_home_sim.py`, `figures/k6/sa1_home_pointer.png` |
| 27 | Signal vs delayed copy, pure 50 Hz sine: x = 1 − R² reaches 100% at 4.9999 ± 0.0010 ms and is back at 10.0000 ms (8-bit scope: 0.155 ± 0.034% left; sound card: 0.0000%). The return is one turn of the ±50 Hz relative phase (θ = 2ωτ); the signal itself needs 20 ms | VERIFIED (simulation, 20 realisations; no hardware) | `figures/k6/sa1_home_change.png` |
| 28 | DC (0.587 × amplitude) + 50 Hz: first 100% at 7.4245 ± 0.096 ms (K4's limit 1.380/⟨ω⟩₊ = 7.42 ms; naive π/2⟨ω⟩₊ = 8.45 ms). Still 96.60 ± 0.58% at 10 ms, back only at 20 ms: the DC breaks the half-period (mirror) symmetry, consistent with K1 #13. AC-coupled sound cards lose the DC and show the pure-sine 5/10 ms | VERIFIED (simulation) | same |
| 29 | The DC + sine set-up sits *at* K4's limit, so with scope noise the per-run ratio τ₁₀₀/(1.380/⟨ω⟩₊) = 1.0002 ± 0.0007 (min 0.9988). A home reading slightly below the limit is estimation scatter, not a violation | VERIFIED (simulation) | `sa1_home_sim_summary.txt` |

## Predictions vs outcomes

| prediction (posted before the run) | outcome |
|---|---|
| S1: tick table numbers (e⁻ 8.093e-21 s, ZB 4.047e-21, p 4.408e-24, 532 nm 1.775e-15 s / 2.33 eV, 1 J 6.63e-34 s); lead P1 likewise | held (all digits) |
| S2: constant shift ≤ 1e-14 | held at C = 1 (2e-15). At C = 1e4 float64 gives 2e-11, from rounding ∝ C·t, not physics: 50-digit arithmetic gives 5e-52. My "≤ 1e-14" was too optimistic for large C in floating point |
| S2: Ramsey fringes depend only on δ; unchanged under a common shift | held (4.3e-10 = ODE tolerance) |
| S2: Compton-clock critiques will be Wolf et al. and Schleich–Greenberger–Rasel (as the brief also suggested) | **partly failed.** Wolf et al. (2011, 2012), Sinha & Samuel (2011) and Schleich–Greenberger–Rasel (2013) critique the *2010 redshift* interpretation of atom interferometers (Müller, Peters, Chu, Nature 2010), not the 2013 clock directly. The critique I found addressed to atom-interferometer *clocks* is Peil & Ekstrom, PRA 89, 014101 (2014). No dedicated published comment on Lan et al. 2013 was found |
| S3 / lead P3: inverse = negation for rotations; R(±360°) = identity; spin ½ −1 at 360°, +1 at 720° | held. Extra: in SU(2), +360° and −360° are also the same element (both −1) |
| S4 / lead P4: complete ticks ≤ 2⟨E−E₀⟩/h, equality only 50/50; return ticks not bounded (99/1 → 50×) | held (0 violations; 50.000) |
| S4: envelope r ≤ 1/(1−√F_min), 0 violations, tight on two-level states | held |
| S4: fraction of random states with r > 1: d=2 ≈ 0.50, d=3 ≈ 0.05, d≥4 < 0.01 | held: 0.494 / 0.034 / 0.003 / 0 |
| S4: MT two-level envelope holds (60% confidence) | held in all 15,704 states, still unproven |
| (after the first run) off-midpoint cap r ≤ 1/2, equality only {0,g,2g} with p₀ = p₂ | held: 3,478 states, max 0.500000000000, 759 equality states all of that form. *Not* anticipated before the first run: the LP-tuned states stopping at exactly 0.5000 was a surprise that led to the proof |
| S5: 1 J → 3.02e33 complete ticks/s; 60 s tick 5.5e-36 J; proton in 0.39 nT | held |
| S6 / lead P9: B3 values (20 ms pointer, 5/10 ms change, 7.42 ms / 96.6% / 20 ms with DC, sound card loses DC) | held. Scope residual at 10 ms predicted ~0.1%, got 0.155%: my assumed trace size (6 div) was larger than in the simulated set-up |

**Bugs of my own caught on the way:**
1. **T2 zero search.** scipy's bounded Brent stops at |Δx| ≈ √eps·|x|, so zeros at θ ≈ 5 were located only to |A| ≈ 1e-7. This missed some second zeros and misclassified 34 LP states. Fixed by refining in local coordinates. Detected zeros now have |A| ≤ 2.4e-10, while every non-complete state has |A| ≥ 1.4e-5.
2. **T2 zero pairs inside one grid cell.** Three LP states had a zero pair straddling T/2 within one grid cell. These are recovered from the exact mirror identity |A(T−t)| = |A(t)|, which is checked per state to 1e-14.
3. **LP feasibility tolerance.** The HiGHS solutions (~1e-7 feasibility) are now polished onto the constraints, to 1e-13.
4. **B3 analysis tool, four fixes:**
   - The frequency estimate was biased on 6-period records; it is now a least-squares DC + harmonics fit.
   - Spectral moments were polluted by Hann leakage and broadband noise (ω_rms off by a factor 1.7); they are now taken from the fitted lines.
   - The autocorrelation was biased by overlaps of a fractional number of periods (first zero at 5.046 ms instead of 5.000 ms); every lag now uses a fixed whole-period window.
   - German CSV (';' separator, decimal comma) was not parsed; fixed.

## T1 — the tick dictionary

Tick = h/E, the time for one full 2π turn of the pointer e^{−iEt/ħ}. Rows sorted by tick length (`experiments/k6/sa1_tick_table.csv`):

| system | formula | E (J) | E (eV) | ticks/s f = E/h (Hz) | tick h/E (s) | E/c² (kg) | observable? |
|---|---|---|---|---|---|---|---|
| 1 J (lone energy) | h/(1 J) | 1.0000e+00 | 6.2415e+18 | 1.5092e+33 | 6.6261e-34 | 1.1127e-17 | no: global phase |
| proton Compton (lone pointer) | h/(m_p c²) | 1.5033e-10 | 9.3827e+08 | 2.2687e+23 | 4.4077e-24 | 1.6726e-27 | no: global phase |
| Zitterbewegung / π-ring relative tick | h/(2 m_e c²) | 1.6374e-13 | 1.0220e+06 | 2.4712e+20 | 4.0466e-21 | 1.8219e-30 | formally, as a ±mc² difference in 1-particle Dirac theory; no free-electron ±mc² superposition in QFT; ZB only in simulators (K4 #25, K5) |
| electron Compton (lone pointer) | h/(m_e c²) | 8.1871e-14 | 5.1100e+05 | 1.2356e+20 | 8.0933e-21 | 9.1094e-31 | no: global phase; only as mc²·Δτ/ħ between two arms |
| hydrogen 1S–2S | 1/f | 1.6340e-18 | 1.0199e+01 | 2.4661e+15 | 4.0550e-16 | 1.8181e-35 | yes: a transition (difference), measured to 4.2e-15 |
| green photon 532 nm | λ/c | 3.7339e-19 | 2.3305e+00 | 5.6352e+14 | 1.7746e-15 | 4.1545e-36 | yes: optical frequency (beat between photon numbers n, n+1; atomic transitions) |
| 1 eV | h/(1 eV) | 1.6022e-19 | 1 | 2.4180e+14 | 4.1357e-15 | 1.7827e-36 | unit conversion only |
| Cs-133 hyperfine | 1/(9 192 631 770 Hz) | 6.0911e-24 | 3.8018e-05 | 9.1926e+09 | 1.0878e-10 | 6.7773e-41 | yes: a transition; defines the SI second |
| 50 Hz mains, one quantum hf | 1/(50 Hz) | 3.3130e-32 | 2.0678e-13 | 5.0000e+01 | 2.0000e-02 | 3.6862e-49 | yes: the voltage pointer (coherent state = beat of neighbouring photon numbers). Pointer tick 20 ms; energy split (lamp flicker) every 10 ms |
| the user's 60 s tick | ΔE = h/(60 s) | 1.1043e-35 | 6.8928e-17 | 1.6667e-02 | 6.0000e+01 | 1.2287e-52 | only as a difference (a two-level splitting; e.g. a proton spin precessing in 0.39 nT, or a clock's second hand read against the dial) |

**Units, kindly.**
- "Energy in hertz" is not a discovery. It says that h converts joules into ticks per second (1 eV ≙ 241.8 THz), just as c converts seconds into metres.
- Since the 2019 SI, h is exact, and the kilogram itself is defined through h, c and the Cs tick: 1 kg ↔ 1.356·10⁵⁰ Hz.

**Observability.**
- (a) A constant added to every energy multiplies the state by e^{−iCt/ħ}. Every probability and expectation value is unchanged: 5e-52 at 50 digits; float64 drifts only by rounding ∝ C·t.
- (b) A Ramsey clock (π/2 pulse, free evolution, π/2 pulse) integrated in the lab frame shows that the fringes depend only on the detuning between the laser and the level *difference*. The absolute "ticking" of each level drops out (`figures/k6/sa1_observability.png`).
- (c) Two arms with internal energy mc² give P = cos²(mc²Δτ/2ħ). The mc² tick can only appear multiplied by a proper-time *difference*. For a recoiling atom that difference frequency equals the recoil frequency h/(2mλ²): 2066 Hz per photon for Cs at 852 nm.

**What this means for "2π = mc²".**
- The consistent statement is mc² × (one tick) = h.
- For a single particle at rest that tick is a global phase and cannot be observed directly.
- What can be observed is mc² × (a difference of proper times), and in practice that equals a kinetic-energy difference.

**The Compton clock: what is claimed, and what is contested** (only what was found):
- *Claimed.* S.-Y. Lan et al., Science 339, 554–557 (2013), DOI 10.1126/science.1230767 (bibliographic data verified; the article text could not be read here). Per the UC Berkeley release (10 Jan 2013):
  - an atom interferometer is combined with an optical frequency comb;
  - the measured quantity is the difference in matter-wave oscillations between a moving and a resting Cs atom, "around 100,000 fewer oscillations per second";
  - the Cs matter-wave frequency is quoted as ~3·10²⁵ Hz (our m_Cs c²/h = 2.9935·10²⁵ Hz);
  - the clock is "100 million times less precise" than the best atomic clocks.

  Müller's arXiv:1312.6449 (Fermi school 2013) abstract reports 4 ppb absolute accuracy and a proposed mass standard.
- *Contested.* All of the following were found by web search:
  - Wolf, Blanchet, Bordé, Reynaud, Salomon, Cohen-Tannoudji, CQG 28, 145017 (2011) (arXiv:1012.1194). The "Compton phase" difference between the arms is zero in GR, so atom gravimeters do not test the redshift at the Compton frequency. Reply to the comment by Hohensee et al.: CQG 29, 048002 (2012) (arXiv:1201.1778).
  - Sinha & Samuel, CQG 28, 145018 (2011) (arXiv:1102.2587). Their core objection, paraphrased from the abstract: an atom is not a clock ticking at the Compton frequency.
  - Schleich, Greenberger, Rasel, NJP 15, 013007 (2013). The origin of the phase shift is representation-dependent, so accuracy claims drawn from one representation are unfounded.
  - These three target the 2010 redshift claim of Müller, Peters and Chu (Nature 2010; volume and page to verify), not the 2013 clock directly.
  - Peil & Ekstrom, PRA 89, 014101 (2014) (arXiv:1402.6621), on atom-interferometer clocks. Their abstract (paraphrased) concludes that the clock's performance contradicts the idea that it is referenced to a divided-down Compton oscillation, which suggests there is no physical oscillation at the Compton frequency.
  - Supporters' view as reported: John Close (ANU), quoted in the Berkeley release (as returned by our fetch): "It is a clock."
- *Our position.* Not adjudicated. Our numerics agree with the uncontroversial part: only differences are observable, and the beat is a recoil (kinetic-energy) frequency ∝ 1/m. Mass enters through h/m.

## T1b — "2π⁻¹ = −360°"

`sa1_rotations.py` (0.5 s), `figures/k6/sa1_rotations.png`.

**Numbers.** For numbers the rule fails:
- (2π)⁻¹ = 0.159155;
- "2π⁻¹" = 2/π = 0.636620 (operator precedence);
- −2π = −6.283185;
- 1/360 = 0.002778.

**Turns.** For turns the rule is exact:
- (e^{iθ})⁻¹ = e^{−iθ} and R(θ)⁻¹ = R(−θ), to 3e-13;
- log(R(a)R(b)) = a + b and log(R(a)⁻¹) = −a, to 12 digits.

So "undo a full turn" = "a full turn backwards". The user's sentence is correct when "2π" names the *operation* of turning once, and "⁻¹" means "undo".

**The sign does not survive as a position.**
- R(+360°) and R(−360°) are the same matrix, the identity (6e-16).
- Lifting the path to the covering line gives +1 and −1 turns: the sign lives only in the winding number.

**Spin ½.**
- U(θ) = e^{−iθσ_z/2} gives U(360°) = −1 and U(720°) = +1. The spinor's phase makes only half a tick per full rotation.
- U(+360°) = U(−360°) = −1 as well.
- In an interferometer with one arm turned and one not, the output is dark at 360° (4e-33) and bright at 720°.
- For a lone spinor the −1 is a global phase (probabilities change by 1e-16): visible only against an unturned reference, the same lesson as T1.

## T2 — how many ticks can energy buy?

`sa1_t2_ticks.py` (32 s), `figures/k6/sa1_t2_ticks.png`, `sa1_t2_summary.txt`.

**Set-up.** Units ħ = 1. Exactly periodic states have integer levels n_k ≥ 0, with n = 0 the lowest *occupied* level (E₀), g = gcd of the levels, and return period T = 2π/g (h/g in SI). The ratio r = (ticks per second)/(2⟨E−E₀⟩/h) = g/(2⟨E−E₀⟩).

**Ensembles.**
- 8,400 random (Dirichlet weights, random levels, d = 2…8);
- 2,800 dominant-ground;
- 3,000 polynomial complete ticks, with coefficients of (1 + 2a z^m + z^{2m})Q(z) or (1 + z^m)Q(z);
- 1,500 LP-tuned complete ticks (random interior points of {p ≥ 0, Σp = 1, A(θ*) = 0} on random levels);
- 4 exact 50/50 states.

**Two meanings of "tick".**
- *Complete tick* (0% → 100% → 0%): the cap is 2⟨E−E₀⟩/h.
  - Proof 1, ML twice: ψ(t⊥) has the same energy distribution as ψ(0), so the way back also needs ≥ h/(4⟨E−E₀⟩).
  - Proof 2: the envelope below at F_min = 0.
  - The same holds with ΔE (MT twice).
  - Numerically: 0 violations in 4,504 complete-tick states. Ratio 1 occurs only for the 50/50 two-level states. Both legs individually satisfy ML (min 1.000000000) and are mirror images.
- *Return tick* (exact return, whatever happens in between): no cap from ⟨E−E₀⟩ or ΔE.
  - A two-level state with weight p up returns every h/gap with ⟨E−E₀⟩ = p·gap, so r = 1/(2p) → ∞.
  - 99/1: r = 50.000 (ML-type) and 5.03 (MT-type).
  - What does cap return ticks is the envelope below, and the occupied energy *range*: f_rev ≤ (E_max − E₀)/h.

**Envelope (claim 19).**
- |A(t)| ≥ p₀ − (1−p₀) = 2p₀ − 1, and ⟨E−E₀⟩ ≥ g(1−p₀), because every excited occupied level lies at least g above E₀.
- Hence return ticks/s = g/h ≤ 2⟨E−E₀⟩ / (h(1 − √F_min)).
- Equality iff only E₀ and E₀ + g are occupied.
- Tight on all two-level states; 0 violations in 15,704.
- Generalised ML applied twice gives the looser π/(2α(F_min)) (K4's α).

**Off-midpoint cap (claim 20).**
- Scale g = 1 and write P(w) = Σ p_k w^k with P(e^{iφ}) = 0, 0 < φ < π (orthogonal at a time other than T/2).
- The imaginary part gives p₁ sin φ = −Σ_{k≥2} p_k sin kφ. Inserting this into the real part gives
  p₀ = Σ_{k≥2} p_k sin((k−1)φ)/sin φ ≤ Σ_{k≥2}(k−1)p_k,
  using |sin nφ| ≤ n sin φ.
- So ⟨n⟩ = p₁ + Σ_{k≥2} k p_k ≥ p₀ + p₁ + Σ_{k≥2} p_k = 1, i.e. ⟨E−E₀⟩ ≥ g and complete ticks/s ≤ ⟨E−E₀⟩/h.
- Equality needs every occupied k ≥ 3 to be absent (the inequality is strict there), so the support is {0, 1, 2} with p₀ = p₂.
- In words: only states that are 100% different at *exactly half a tick* can get more than half the maximum rate, and the best of them (50/50) hits the maximum. The user's "π = 100% at half a tick" is the efficient pattern.
- Numerics: 3,478 off-midpoint complete ticks, max r = 0.500000000000, 759 equality states, all {0, g, 2g} with p₀ = p₂.

**Interpretation for the user.**
- 1 J of energy above the lowest occupied level buys at most 2/h = 3.0·10³³ complete ticks per second.
- A single 100% change can happen at most 4/h = 6.0·10³³ times per second per joule. This is the same number as Lloyd's "2E/πħ operations per second" (Lloyd, Nature 406, 1047 (2000); for operations that cycle through many states Lloyd quotes half that rate, per K4 sa3's quote).
- mc² does not buy ticks: for matter that is not annihilated it is part of E₀, a global phase.
- A *complete* 60 s tick needs at least 5.5·10⁻³⁶ J above E₀ and the same spread, e.g. a proton spin in 0.39 nT set perpendicular to the field (a 50/50 Zeeman superposition).
- A wall clock's second hand ticks every 60 s on a battery for an entirely different reason. It is a classical, dissipative counter (see K6.sa2's T3: counting needs an arrow), and the speed limits are far from binding for it.

## B3 — "See a tick at home": protocol (design and simulation; nothing was built here)

Scripts: `experiments/k6/sa1_home_sim.py` (expected traces, 7 s) and `experiments/k6/sa1_home_analyse.py` (your analysis tool).
Figures: `figures/k6/sa1_home_pointer.png`, `sa1_home_change.png`, `sa1_home_flicker.png`, `sa1_home_analysis_demo.png`.

### Safety first
- **Never connect anything to the mains** (the wall socket), not even through an adapter you built. Everything here runs from a function generator, a phone or a laptop.
- Keep all signals at **10 V or less**. The settings below use 4 V peak-to-peak.
- On an oscilloscope, connect all black ground clips to the **same** point. Never clip a ground lead onto a signal point.
- The lamp experiment is filmed only. You never touch the lamp's wiring.

### Shopping list
**Option A, the best view:**
- a function generator that can add a DC offset, ideally with two channels;
- a two-channel digital oscilloscope with **XY mode** and CSV export (USB stick);
- a breadboard and jumper wires;
- **2 resistors of 3.3 kΩ** (1%);
- **2 capacitors of 1 µF, film or ceramic, not electrolytic** (the signal swings both ways);
- two probes (set to ×1) or BNC-to-clip leads.

**Option B, cheapest:**
- a laptop with a **stereo line input**, or a USB sound card that has one. Many laptop headset jacks accept only a mono microphone; check yours (to verify per device).
- a 3.5 mm stereo cable;
- a phone or a second computer to play a tone;
- the free program Audacity to record and export WAV;
- optionally a software oscilloscope with XY mode (any; names to verify).

**Option C, no electronics at all:** a phone with slow-motion video (240 or 960 frames/s) and a lamp.

### Experiment 1: the pointer (one pointer tick = 20 ms)
1. **Wiring (Option A).**
   - Generator output (red) goes to a breadboard row called IN; generator ground (black) goes to the ground rail.
   - *Low-pass:* IN → 3.3 kΩ → point A → 1 µF → ground. Probe CH1 at A.
   - *High-pass:* IN → 1 µF → point B → 3.3 kΩ → ground. Probe CH2 at B.
   - Scope ground clips go to the ground rail.
2. **Settings.**
   - Generator: sine, 50 Hz, 4 Vpp, offset 0. Set the output to "High-Z" if available, so that the displayed volts are the real ones (to verify per model).
   - Scope: 0.5 V/div on both channels, 5 ms/div, trigger on CH1.
3. **What you should see.**
   - Two sine waves of about 1.4 V amplitude, shifted by a quarter period (5 ms).
   - Switch to **XY mode**: a circle, or an upright ellipse.
   - Turn the generator frequency until the ellipse becomes a circle. That frequency is 1/(2π·R·C) ≈ 48 Hz; your components may shift it by ~5%.
   - The two signals are exactly 90° apart at *every* frequency; only their heights match at one frequency.
   - The bright dot runs around the circle once per period: at 50 Hz that is **50 laps per second, one lap = one pointer tick = 20 ms**.
4. **Slow motion (optional).** A two-channel generator can make the circle directly: set channel 2 to the same frequency with a 90° phase.
   - At 0.5 Hz you can watch the dot go round.
   - At 1/60 Hz = 0.0167 Hz it goes round once a minute: *your* 60 s tick. This works only if your generator goes that low and your scope can do XY at slow time bases (to verify per model).
5. **Option B.** Make a test tone with `.venv/bin/python experiments/k6/sa1_home_analyse.py --make-wav tone.wav --freq 50`. It has a sine on the left channel and a cosine on the right.
   - Play it from the phone or laptop into the stereo line input at moderate volume.
   - Record 2–5 s in Audacity, export WAV and run the analysis (below).
   - The sound card's own filter shifts both channels alike, so the circle survives (simulated phase 90.98° with slightly different filters on the two channels).
6. **Analyse.** Save a CSV from the scope (time, CH1, CH2) and run:
   `.venv/bin/python experiments/k6/sa1_home_analyse.py yourfile.csv`
   (if the CSV has no time column, add `--fs <samples per second>`). It prints "laps per second" and "pointer tick", and draws the circle.
   - *Expected (simulated, 8-bit scope):* pointer tick 20.000 ms (± 0.002 ms), phase 90° ± 1° from component tolerances, height ratio 1.03.

### Experiment 2: the 100% change and back (0% → 100% → 0% per 10 ms)
1. Use one channel: CH1 straight at the generator, 50 Hz sine, no offset. Record at least 100 ms (≥ 5,000 samples per second) and save the CSV. With a sound card, record the left channel of the test tone or any plain 50 Hz tone.
2. Run the analysis script. It compares the signal with a copy of itself delayed by τ and computes the **change x = 1 − R(τ)²**. R is how alike the two are (1 = identical, 0 = "orthogonal", −1 = mirror image).
3. **What you should see:**
   - x rises from 0% to **100% at τ = 5 ms**;
   - x falls back to **0% at τ = 10 ms**;
   - x repeats every 10 ms;
   - the signal itself, sign included, is back at 20 ms.
   - *Expected (simulated):* 100% at 5.000 ms; back at 10.000 ms with 0.15% left on an 8-bit scope and 0.0000% on a sound card.
4. **What it means.** Two hands turn at once (see the dial in `figures/k6/sa1_home_change.png`):
   - The **pointer** (the voltage) turns once per **20 ms**.
   - The **relative phase** between the +50 Hz and −50 Hz parts of the signal turns twice as fast: once per **10 ms**. That is the dial angle θ = 2ωτ, and the change is x = sin²(θ/2).
   - Half a dial turn (θ = π, 5 ms) is the 100% change. A full dial turn (2π, 10 ms) brings the change back to 0%, although the voltage then has the opposite sign. The measure x does not see signs, just like the energy split between the two stores in E2.
   - This is classical wave mathematics that is *identical* to the quantum two-level clock (K4 claim 12; ħ cancels). It does not show mc², or anything quantum.

### Experiment 3: break the symmetry with a DC offset
1. Generator: 50 Hz, 4 Vpp (amplitude 2 V), **offset +1.17 V** (= 0.587 × amplitude).
   - Scope **DC coupling** (important), 1 V/div.
   - Record and analyse as in Experiment 2.
2. **What you should see:**
   - The first 100% change comes at **τ ≈ 7.4 ms**. That is earlier than the naive "π/2 over the mean frequency" (8.45 ms), and equal to K4's real-signal limit 1.380/⟨ω⟩₊, which the script prints.
   - At 10 ms the change is still **≈ 97%**, not 0%.
   - The change returns to 0% only at **20 ms**.
   - *Expected (simulated):* 7.42 ± 0.10 ms; 96.6 ± 0.6% at 10 ms; return at 20.000 ms.
3. **What it means.** The DC part is a third "level" at frequency 0. The relative phases between DC and ±50 Hz need the full 20 ms to line up again, so the 10 ms return needs the mirror symmetry of a pure sine (K1 #13).
   - This optimum offset makes the signal reach "100% different" as early as any signal with the same mean frequency can.
   - Because the set-up sits exactly on that limit, your reading may land ±0.2% on either side of the printed limit: that is measurement scatter, not a broken law (simulated ratio 1.0002 ± 0.0007).
4. **Pitfall.** A sound card **cannot** do this experiment: its input blocks DC, and you will simply get the pure-sine 5 ms / 10 ms again (simulated). A scope set to AC coupling does the same.

### Experiment 4 (optional): the lamp's 100 Hz rhythm
1. Film a lamp, or a white wall it lights, in slow motion: 240 or 960 frames/s, with the phone held steady.
2. **What you should see.** The brightness pulses **100 times per second**, every 10 ms:
   - 2.4 frames per pulse at 240 fps;
   - 9.6 frames per pulse at 960 fps;
   - on normal playback (30 fps) the pulse appears at about 12 Hz or 3 Hz respectively.
   - Some phones show dark horizontal bands instead (rolling shutter); their spacing also encodes the 100 Hz.
   - Cheap LED lamps flicker strongly; good LED drivers and incandescent bulbs flicker less. How much is to verify per lamp; the 10% curve in the figure is illustrative only.
3. **What it means.** The lamp's power follows V², the *energy split*. It repeats every half cycle (10 ms), while the voltage pointer needs 20 ms: E2's "the split repeats every π". In countries with 60 Hz mains: 120 Hz, every 8.3 ms.

### Pitfalls (summary)
- Use film or ceramic capacitors, not electrolytic ones.
- Make sure the RC pair uses the same R and C values; otherwise the 90° shifts a few degrees.
- Use DC coupling for Experiment 3. Sound cards cannot show DC.
- Record whole periods, at least 5 of them. The script picks a whole-period window by itself.
- If the CSV's first column is a sample number rather than a time, pass `--fs`.
- The script reads CSV with `,` or `;` (German decimal commas are fine) and WAV files.

## Literature (exactly what was checked)

**Verified by web search during this session:**
- BIPM, "SI base unit: second" (web page): "… the caesium frequency Δν_Cs, the unperturbed ground-state hyperfine transition frequency of the caesium-133 atom, to be 9 192 631 770 when expressed in the unit Hz …". The page refers to the SI Brochure (2019); search results identify this as the 9th edition.
- C. G. Parthey et al., PRL 107, 203001 (2011), arXiv:1107.3101: f(1S–2S) = 2 466 061 413 187 035(10) Hz, 4.2·10⁻¹⁵.
- A. Matveev et al., PRL 110, 230801 (2013): 2 466 061 413 187 018(11) Hz, 4.5·10⁻¹⁵ (920 km fibre link to PTB).
- S.-Y. Lan et al., "A Clock Directly Linking Time to a Particle's Mass", Science 339(6119), 554–557 (2013), DOI 10.1126/science.1230767 (bibliographic data only; full author list to verify). UC Berkeley news release of 10 Jan 2013 (quotes above).
- H. Müller, arXiv:1312.6449 (proceedings, Enrico Fermi school 2013), abstract: 4 ppb absolute accuracy.
- P. Wolf, L. Blanchet, C. J. Bordé, S. Reynaud, C. Salomon, C. Cohen-Tannoudji, CQG 28, 145017 (2011), arXiv:1012.1194. Reply: CQG 29, 048002 (2012), arXiv:1201.1778.
- S. Sinha, J. Samuel, CQG 28, 145018 (2011), arXiv:1102.2587.
- W. P. Schleich, D. M. Greenberger, E. M. Rasel, NJP 15, 013007 (2013), DOI 10.1088/1367-2630/15/1/013007. Companion: Greenberger, Schleich, Rasel, PRA 86, 063622 (2012) (DOI from arXiv:1210.0005).
- S. Peil, C. R. Ekstrom, PRA 89, 014101 (2014), arXiv:1402.6621.
- S. Lloyd, "Ultimate physical limits to computation", Nature 406, 1047–1054 (2000), arXiv:quant-ph/9908043.

**To verify (not confirmed here):**
- Schleich–Greenberger–Rasel PRL 110, 010401 (2013) ("Redshift controversy in atom interferometry: representation dependence of the origin of phase shift"): the search did not return it.
- Müller, Peters, Chu, Nature 2010: volume and page.
- The Hohensee–Chu–Peters–Müller comment (CQG): details.
- Pease 2013 Nature news (cited on Wikipedia).
- Margolus & Levitin 1998: exact wording of the N-cycle statement.
- Cs-133 atomic mass 132.905451961 u and the D2 wavelength 852.347 nm (illustrative inputs only).
- Lamp flicker depths, sound-card coupling corners (20 Hz assumed), and device features (XY at slow time bases, stereo line inputs).

From K4, not re-checked: Mandelstam–Tamm 1945, Margolus–Levitin 1998, Rauch et al. 1975, Werner et al. 1975.

## Files (all run from the project root with `OMP_NUM_THREADS=1 .venv/bin/python experiments/k6/<name>`)
- `sa1_ticks.py` (2.4 s): tick table, dimension checks, observability tests, recoil identity.
  - Outputs: `sa1_tick_table.csv`, `figures/k6/sa1_tick_ladder.png`, `figures/k6/sa1_observability.png`.
- `sa1_rotations.py` (0.5 s): T1b. Output: `figures/k6/sa1_rotations.png`.
- `sa1_t2_ticks.py` (32 s): T2 ensembles, bounds, envelope, off-midpoint cap. Imports `experiments/k4/sa1_qsl.alpha_ml` unchanged.
  - Outputs: `sa1_t2_summary.txt`, `figures/k6/sa1_t2_ticks.png`.
- `sa1_home_analyse.py` (`--demo` 1.3 s): the user's analysis tool. `--demo` writes `sa1_demo_scope_pointer.csv`, `sa1_demo_scope_dc.csv`, `sa1_demo_soundcard.wav` and `figures/k6/sa1_home_analysis_demo.png`; `--make-wav` writes a stereo test tone.
- `sa1_home_sim.py` (7 s): B3 expected traces and the noise study.
  - Outputs: `sa1_home_sim_summary.txt`, `figures/k6/sa1_home_pointer.png`, `figures/k6/sa1_home_change.png`, `figures/k6/sa1_home_flicker.png`.
- All 8 figures were looked at after their final render.

## Open issues
1. Prove or refute the MT-side envelope r_MT ≤ 1/√(1−F_min) (claim 22). It held for 15,704 states; I have only the looser MT-twice proof.
2. Check whether claims 19 and 20 are known (literature on polynomials with non-negative coefficients and unimodular roots, and on ML for cyclic evolutions). Until then they are NEW-OBSERVATION, labelled "may be known".
3. Read Lan et al. 2013 itself (403 here) to confirm what exactly was measured and the 4 ppb figure. Look for a dedicated comment on that paper.
4. B3 is simulated only. The first real CSV from the user would test the analysis tool on an unknown scope format.
