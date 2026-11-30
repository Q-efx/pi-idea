# K6.sa2: ticks need an arrow (T3), and K1's small leftovers (B4)

Status: **T3 done; B4 done** (all three items addressed; one control prediction failed, reported below).
Honesty rules: `research/00_PROGRAM.md` §3. Predictions were posted to the scratchpad before each comparison
(`[K6.sa2]` entries 14:50, "15:40" and "15:35"; see the timestamp note at the end).

## Plain-language summary

- **A circle that can run both ways does not count time.** On a perfectly reversible ring (no driving, A = 0) the pointer
  wanders back and forth. On average it never gets anywhere (⟨n⟩ = 0), its spread grows like √t, and the mean waiting
  time for the first full forward lap is infinite. The user's "circle without start or end" really is endless, but it
  cannot keep score of time.
- **A ring that counts must be pushed one way, and every tick then costs entropy.** For any ring of this kind:
  precision per tick ≤ (entropy produced per tick)/(2 k_B). This is the thermodynamic uncertainty relation (TUR).
  It held for all 20 000 random rings tested, with 0 violations. Ten times more precise ticks cost at least ten times
  more entropy.
- **The number of states also caps precision.** A ring with N states can never do better than N ticks' worth of
  precision per tick, however hard it is driven: precision ≤ N·tanh(A/2N) ≤ min(N, A/2).
- **Caveat.** The TUR is proven for jump processes and overdamped motion. Clocks with inertia (pendulum, quartz) can
  beat it (Pietzonka, PRL 2022). So "≥ 2𝒮 k_B per tick" is a law for this class of clocks, not for every clock. The
  need for a one-way push (A > 0) to *count* survives in his model too.
- **K1 leftovers.** 23/16 and 17/16 are now derived exactly. ν = 3/2 is derived and verified to three decimals, and a
  general law ν = N − 3/2 is predicted and verified at N = 4. The "shear-pair" statement was not found in the
  literature as such; both of its ingredients are textbook.

## T3. Ring clock

### Model and derivation (posted before simulating; agrees with the lead's P5)

- **Model.** N states on a ring; rate k₊ᵢ (i → i+1) and k₋ᵢ (i → i−1).
  - Affinity per lap: A = Σᵢ ln(k₊ᵢ/k₋ᵢ), in units of k_BT, so A is dimensionless.
  - Tick count: net winding n(t) = X(t)/N (laps), where X = number of forward jumps − number of backward jumps.
- **Uniform ring** (k₊/k₋ = e^{A/N}).
  - Every state has the same exit rates, so the forward and backward jumps are two independent Poisson streams. For
    all t:
    - ⟨n⟩ = (k₊−k₋)t/N
    - Var n = (k₊+k₋)t/N²
  - Precision 𝒮(t) = ⟨n⟩²/Var n = (k₊−k₋)²t/(k₊+k₋), which grows linearly in t.
  - **Precision per tick** 𝒮/⟨n⟩ = N·tanh(A/2N) (dimensionless).
- **Entropy per tick Σ = A·k_B, for any single-cycle ring.** In steady state every edge carries the same net current
  J (laps per unit time), so σ = J·Σᵢ ln(k₊ᵢ/k₋ᵢ₊₁) = J·A.
- **TUR**, 𝒮 ≤ Σ_tot/(2k_B): for the uniform ring it reads N tanh(A/2N) ≤ A/2, i.e. tanh x ≤ x.
  - It always holds, and is tight only as A/N → 0.
  - The gap is 1 − ratio ≈ A²/(12N²).
- **Limits.**
  - A → 0: ⟨n⟩ = 0, and precision per tick ≈ A/2 → 0. The winding only diffuses, with Var n = (k₊+k₋)t/N².
  - A → ∞: precision per tick → N (the lap time is Erlang-N), at infinite entropy cost.
  - For any ring at A → ∞: precision per tick = (Σ1/kᵢ)²/Σ(1/kᵢ²) ≤ N (Cauchy–Schwarz); checked exactly in
    `sa2_ring.py` [5].
- **Lap = winding record.** Lap k ends the first time the lifted position reaches k·N.
  - The walk is skip-free, so laps are i.i.d. (a renewal process).
  - Uniform ring: ⟨τ⟩ = N/(k₊−k₋) and Var τ = N(k₊+k₋)/(k₊−k₋)³, so ⟨τ⟩²/Var τ = N tanh(A/2N), the same as the
    precision per tick.
  - For any ring, the renewal theorem gives lim 𝒮/⟨n⟩ = ⟨τ⟩²/Var τ.

### Methods

| Method | Notes |
|---|---|
| Exact tilted generator | L(s) = L₀ + (e^{s/N}−1)K₊ + (e^{−s/N}−1)K₋. J = λ′(0) and V = λ″(0) from perturbation theory, checked against finite differences of the eigenvalue. An edge counter (integer net crossings of edge 0→1) gives the same J and V. |
| Exact finite-time moments | Two forms: a block-Toeplitz matrix exponential (any start), and a closed form for the stationary start that stays stable at large t, Var n(t) = Vt + 2·1ᵀL₁(Q^#)²(e^{L₀t} − I)b. The two agree to 1e-5. |
| Cancellation-free lap recursion | Periodic recursions for the mean and variance of the step passage times: k₊ᵢTᵢ − k₋ᵢTᵢ₋₁ = 1 and k₊ᵢvᵢ − k₋ᵢvᵢ₋₁ = 1/rᵢ + (k₊ᵢk₋ᵢ/rᵢ)(Tᵢ₋₁+Tᵢ)². They are solved in log space with positive sums only. This is the primary method for the scan, because float64 generator algebra fails at strong rate disorder. |
| Gillespie simulations | numba, 20 000 runs per check. |

**Numerical checks**
- Uniform generator vs N tanh(A/2N): 2e-13 over 25 (N, A) pairs.
- Lap recursion vs 200-digit mpmath tilted generator: 3.7e-13 on the 50 hardest rings.
- float64 generator agrees to < 1e-8 on 11 129 of 11 415 well-conditioned rings. The remaining rings have small A and
  bottlenecks, so J is a small difference of large fluxes.

### Results

**Random-ring scan.** 20 000 rings: N = 2…50; A log-uniform in [0.01, 100]; rates log-uniform over 0–3 decades;
25% have a bottleneck edge.

| Quantity | Value |
|---|---|
| TUR ratio prec/(Σ/2), minimum | 0.0203 (N = 28, A = 99, prec = 1.006) |
| TUR ratio, maximum | 0.99999998 |
| TUR violations | **0** |
| Saturation (ratio > 0.99), A < 0.1 | 100% of rings |
| Saturation, A ∈ [0.1, 1) | 62% |
| Saturation, A ∈ [1, 10) | 2% |
| Saturation, A ∈ [10, 100] | 0% |
| (1 − ratio)/A² at A < 0.1 | 4e-5 … 8e-2 |
| max prec/(N tanh(A/2N)) | 1.0000000000: no ring beats the uniform ring of the same N |
| min prec/tanh(A/2) | 0.99999999937: no ring is worse than a one-step ring |
| max prec/N | 0.9994 |

- Saturation happens near equilibrium only, for any rate disorder. This is linear response: J = L·A with variance rate
  2L.
- **Adversarial search.** Nelder–Mead over all 2N log-rates (N = 2, 3, 5, 8; A = 0.5, 5, 50), with the optimum
  re-checked in mpmath.
  - Maximum: always N tanh(A/2N), within 1e-5.
  - A separate minimisation (`sa2_tur_scan.py floor`, log `sa2_tur_floor.log`) found the minimum tanh(A/2) to ≤ 2e-10
    relative (N = 2…8, A = 0.5…40).
- **Finite-time TUR** (stationary start, 1800 (ring, t) pairs, t = 0.01…1000 laps): max 𝒮(t)/(σt/2) = 0.99999974.
- **Gillespie vs exact.**
  - 𝒮(t) for the uniform ring, and for a random ring from the stationary start and from state 0: |z| ≤ 1.6.
  - Lap accuracy on 6 rings: |z| ≤ 1.2.
  - Successive laps are uncorrelated: lag-1 r = −0.007 ± 0.004.

**The reversible circle (A = 0, N = 10, k₊ = k₋ = 5)**

| t | ⟨n⟩ | Var n | exact t/N |
|---|---|---|---|
| 1 | +0.003 ± 0.002 | 0.100 | 0.1 |
| 10 | +0.004 ± 0.007 | 1.006 | 1 |
| 100 | −0.018 ± 0.022 | 9.92 | 10 |
| 1000 | +0.0005 ± 0.071 | 100.3 | 100 |

First forward lap (20 000 runs):
- 99.2% complete a lap by t = 1e5. A symmetric walk returns, but backward laps are just as likely.
- The tail is P(τ > s) ∝ s^(−1/2): 0.250 / 0.083 / 0.023 / 0.0076 at s = 1e2 / 1e3 / 1e4 / 1e5.
- The sample mean grows like √(cap): 22 → 77 → 260 → 720.
- So **the mean time to the first tick is infinite**, and the lap accuracy ⟨τ⟩²/Var τ is 0.

**Figures (all looked at)**
- `figures/k6/sa2_tur.png`: precision per tick vs entropy per tick.
  - Shows the TUR line Σ/2 with the forbidden region shaded, uniform-ring curves for N = 2, 10, 50, the floor
    tanh(Σ/2), 6000 random rings, and the Gillespie lap accuracies.
  - Every point lies in the band between tanh(Σ/2) and min(N, Σ/2).
- `figures/k6/sa2_trajectories.png`: winding n(t) at A = 0 (5 runs, wandering around 0, |n| ≤ 4 by t = 60), at A = 2
  (3 runs, about 6 laps) and at A = 20 (3 runs, about 46 laps), with the means J·t dashed.
- `figures/k6/sa2_lap_tails.png`: survival of the first-lap time. A = 0 follows s^(−1/2) out to 1e5; A = 4 decays
  exponentially by s ≈ 40.

### Literature (verified by web search; what each source says, as read)

| Source | What was read | Status |
|---|---|---|
| Barato & Seifert, PRL 114, 158101 (2015), arXiv:1502.05944 | "Cost ≥ 2k_BT/ε²". Abstract via arXiv; the body was read only as a summary of the ar5iv HTML. Proven in linear response, and for unicyclic networks beyond it. Their unicyclic bound Eq. (20), Cε² ≥ (A/N)coth(A/2N), i.e. precision ≤ N tanh(A/2N), rests on a stationarity argument whose uniqueness step the supplement says is not rigorously proven. | ESTABLISHED (as stated) + VERIFIED here (scan + adversarial search) |
| Gingrich, Horowitz, Perunov, England, PRL 116, 120601 (2016), arXiv:1512.02212 | General proof of the long-time TUR (as a small-fluctuation corollary). | ESTABLISHED |
| Horowitz & Gingrich, arXiv:1707.03805 | Finite-time version. Journal reference not checked. | ESTABLISHED (to verify the journal) |
| Barato & Seifert, "Cost and precision of Brownian clocks", PRX 6, 041053 (2016), arXiv:1610.07960 | Exactly our ring model. "For a fixed affinity A, this product is indeed minimized for … uniform rates", so Cε² ≥ (A/N)coth(A/2N) ≥ max(2, A/N). They also show periodically driven clocks can reach any precision at arbitrarily low cost if N is very large. | ESTABLISHED |
| Pietzonka, Barato, Seifert, PRE 93, 052145 (2016), arXiv:1512.01221 | Sec. V.A, Eq. (52): coth(A/2) ≥ F ≥ (1/N)coth(A/2N) for unicyclic networks, with F = 1/(precision per tick). The upper side is proven (App. C); the lower side is "supported by numerical evidence". | I first found the floor tanh(A/2) numerically and thought it might be new. It is ESTABLISHED; VERIFIED here. |
| Erker, Mitchison, Silva, Woods, Brunner, Huber, PRX 7, 031022 (2017), arXiv:1609.06704 | Accuracy defined as (t_tick/Δt_tick)² (their Eq. 5). For their 3-qubit, two-bath clock in weak coupling, Eq. (8) gives accuracy = d·tanh[ΔS_tick/(2d)], which is our N tanh(A/2N) with d (ladder length) in place of N. As d → ∞ it tends to ΔS_tick/2 (Eqs. 9–10). Linear at low dissipation, saturating at d. | ESTABLISHED (as read on ar5iv); a quantum clock of this kind obeys the same formula |
| Pearson, Guryanova, Erker, Laird, Briggs, Huber, Ares, PRX 11, 021029 (2021), arXiv:2006.08670 | A stochastically driven nanomembrane clock. After removing nonthermal noise they find a linear relation between accuracy and entropy per tick, "within an order of magnitude of the theoretical bound". | ESTABLISHED (abstract) |
| Pietzonka, "Classical pendulum clocks break the thermodynamic uncertainty relation", PRL 128, 130606 (2022), arXiv:2110.02213 | An underdamped oscillator with an escapement violates the TUR. The TUR is proven only for discrete systems and overdamped motion. Violations occur at small A with vanishing speed. | ESTABLISHED; limits the scope of our "cost per tick" message |
| Derrida, J. Stat. Phys. 31, 433 (1983) (velocity and diffusion constant of periodic hopping models) | Recalled from memory, not checked. | to verify |

### Optional estimate: a quartz wall clock (order of magnitude only; SPECULATIVE as a comparison)

- **Power.** Spec values of 16–130 µA at 1.5 V were found via search (datasheet figures, to verify). That is 24–195 µW,
  i.e. 2.4e-5 to 2.0e-4 J per 1-s tick.
- **Entropy and TUR cap.** At 293 K this is Σ ≈ 6e15 to 5e16 k_B per tick, so the TUR cap would be 𝒮 ≤ 3e15 to 2.4e16
  per tick.
- **Achieved precision.** A drift of 1–15 s per month, if it were all random diffusion, would mean 𝒮 ≈ 2.6e6/σ² =
  1e4 to 3e6 per tick. The drift figure is a typical consumer value and is not sourced here.
- **Comparison.** The clock dissipates about 10⁹ to 10¹² times the TUR minimum for that precision.
- **Caveats.**
  - Most of that power drives the stepper motor, not the timekeeping.
  - Most drift is systematic (temperature, ageing), not diffusive.
  - A quartz resonator is a high-Q inertial oscillator, outside the TUR's proven domain (Pietzonka 2022).
  - This estimate is therefore an illustration of scale, not a test.

### Interpretation (SPECULATIVE / interpretation, labelled)

- **The quantum pointer is reversible and records nothing.** e^{−iEt/ħ} turns forever at zero entropy cost because its
  evolution is unitary. It also leaves no record, and a lone pointer's phase is unobservable (see SA1).
- **Counting is where the cost enters.** It requires an irreversible step per tick (A > 0) and therefore entropy:
  Σ ≥ 2𝒮 k_B per tick for Markov/overdamped counters.
- **Two kinds of "tick".** The user's full turn (2π) is free as a phase. As a *counted* tick it needs an arrow.
- This matches Erker et al.'s statement (paraphrased from the abstract) that an autonomous quantum clock must produce
  entropy, given that quantum machines cannot reach perfect efficiency at finite power.

## B4. K1 leftovers

### (a) 23/16 and 17/16: DERIVED (`sa2_b4_shares.py`)

**Model** (K1.sa2): ω₀ = 0, κ = 1, fixed ends, start x₁ = 1, p = 0, so H = 1. Site energy = own kinetic energy + ½ of
each internal spring + **all** of a wall spring.

**Derivation**
- Modes: φ_k(i) = √(2/(N+1)) sin(iθ_k), with θ_k = kπ/(N+1) and ω_k² = 2 − 2cos θ_k.
- Exact time average: ⟨E_i⟩ = Σ_k (A_k²/4)[ω_k²φ_k(i)² + φ_kᵀM_iφ_k], with A_k = φ_k(1). This equals
  (N+1)⁻² Σ_k g_i(θ_k), where g_i is a cosine polynomial vanishing at 0 and π.
- For harmonics |m| < 2(N+1): Σ_{k=1}^{N} cos(mθ_k) = N, −1, 0 for m = 0, m even, m odd.
- Hence Σ_k g_i(θ_k) = (N+1)·mean(g_i), and **(N+1)⟨s_i⟩ = (1/π)∫₀^π g_i(θ)dθ, independent of N.**

**Values**

| Site | (N+1)⟨s_i⟩ = kinetic + potential | Total |
|---|---|---|
| site 1 | 3/4 + 11/16 | **23/16** |
| site 2 | 1/2 + 9/16 | **17/16** |
| sites 3…N−2 | 1/2 + 1/2 | 1 |

- **Per spring** (× 1/(N+1)): wall spring 3/8, first internal spring 5/8, all others 1/2.
- **When it is exact.** The highest harmonics are 6 (site 1) and 8 (site 2), so the values are exact for N ≥ 4. N = 3
  aliases the middle site to 9/8 (23/16 + 9/8 + 23/16 = 4 = N+1). N = 2 gives 3/2, 3/2.
- **Check against K1's code:** N = 4…64 agree to 2e-15.
- **Status:** DERIVED + VERIFIED. The numbers depend on K1's site-energy convention (wall spring fully to the end site).
- **Kinetic part.** It shows the same "start site keeps 1.5×" pattern as weak coupling (3/4 = 1.5 × 1/2). The springs
  pass part of the potential excess to site 2.

### (b) ν = 3/2 for the N = 3 site-1 start: DERIVED + VERIFIED (`sa2_b4_return.py`)

**Mechanism** (prediction posted before computing; it refines K1's post-hoc "1 + ½")

1. **The start sits on an edge.** s₃ = 0 at the start, and E₃ = p₃²/2 + (x₃−x₂)²/4 + x₃²/2 = 0 needs three conditions.
   So the preimage of a₀ on the phase torus T³ is a set of isolated points, not a curve.
   - Found numerically: 2 points, φ0 and φ0 + (π, π, π), for both strong and weak coupling.
2. **Time reversal (p = 0) makes the start a turning point.** x moves quadratically in the phase mismatch, and only p₃
   is linear.
   - Measured at mismatch 1e-2: d = 6.1e-3 along ∇p₃, but 1.7e-5 along the other transverse direction and 6.4e-6
     along the flow. Both of the last two scale as (mismatch)².
3. **The flow lies inside the thin slab.** ω·∇p₃ = −(Kx₀)₃ = 0. More generally, a site with zero energy feels zero
   force, so ṗ₃ = 0 automatically.

**Consequence**
- The return set is a slab of thickness ∝ δ (along ∇p₃) and width ∝ √δ (the other transverse direction).
- The flow sees a cross-section ∝ δ·δ^{1/2}, so τ ∝ δ^(−3/2).
- K1's "edge gives 1, turning point gives ½" is right. Items 1 and 3 are what make it exact.

**Tests**

| Case | Prediction | Exact flux method | Direct time scan |
|---|---|---|---|
| N = 3 site-1, strong | 3/2 | ν = 1.503, 1.502, 1.501, 1.500 for δ = 1e-2 → 1e-4 | ν = 1.51 (K1: 1.51) |
| N = 3 site-1, weak | 3/2 | ν = 1.510, 1.502, 1.500, 1.501 | ν = 1.53 (K1: 1.56) |
| site-1 with p₁ = 0.3 (no turning point) | 2 | ν = 2.08, 2.01, 2.00 | fit 1.87 (pre-asymptotic) |
| N = 4 site-1 (two zero-energy sites) | N − 3/2 = 5/2 | ν = 2.504, 2.502 | — |
| generic p = 0 start, all shares > 0 (x = (1, 0.6, −0.3)) | 1 | — | **0.73–0.78** for δ ∈ [0.005, 0.025]; 0.95–0.98 for δ ∈ [3e-4, 1.3e-3] |

- **Exact flux method.** It is the Kac flux through the slab, τ = (2π)^N / (|ω|·projected area), on a grid aligned with
  the Hessian of d². It agrees with the direct scan to 0.4% (strong) and 0.3–1.5% (weak) at δ = 0.01 and 0.005.
- **Status of the 3/2 law:** DERIVED + VERIFIED (strong and weak coupling).
- **Status of the p₁ = 0.3 control:** VERIFIED.
- **Status of ν = N − 3/2:** NEW-OBSERVATION, moderate confidence. Verified at N = 3 and 4 only.
- **Generic p = 0 control: FAILED at moderate δ, then held at small δ.**
  - My post-hoc log-correction model predicted 1/(τδ) = c₁ + c₂ ln(1/δ), with local ν ≈ 0.86 at 1e-3. It **FAILED**:
    1/(τδ) saturates at about 7 instead of 7.9–9.2.
  - ν → 1 holds asymptotically, so the original prediction is fine at small δ.
  - The 0.73–0.78 is a pre-asymptotic crossover whose mechanism I have not established.

### (c) Literature on K1's "shear-pair criterion" (#5): NOT FOUND as stated

- **Ingredients found.**
  - Landau & Lifshitz, *Mechanics*, 3rd ed., §12, "Determination of the potential energy from the period of
    oscillation". The title is verified from the book's table of contents via search. The content (T(E) fixes only the
    width x₂(U) − x₁(U); a symmetric well is unique) comes from secondary sources, not read in the book itself.
  - "Sheared potentials" share the same T(E): Terra, de Melo e Souza, Farina, "Is the tautochrone curve unique?",
    arXiv:1610.01006, Am. J. Phys., DOI 10.1119/1.4963770 (year to verify). Their abstract says **Morse and Pöschl–Teller
    potentials are sheared relative to each other**. That is K1's own pair (Morse vs tanh²x = Pöschl–Teller-type), so
    K1's pairing is a known one.
  - Even potentials give half-period antiperiodicity x(t+T/2) = −x(t), so odd harmonics only. This is standard; one
    instance is in arXiv:nlin/0301016 per a search summary, not read.
- **Not found.** Any source that states the combination: identical T(E) partners differ in the kinetic/potential split
  rhythm, so the half-period rhythm is a symmetry property, not a period property.
- **Verdict.** K1 #5 stays NEW-OBSERVATION with low novelty: an elementary corollary of two textbook facts, likely
  folklore. Only a quick search (about five queries) was done.

## Predictions vs outcomes

| # | Prediction (posted first) | Outcome |
|---|---|---|
| P5 / own | precision per tick = N tanh(A/2N); Σ = A k_B; TUR ⇔ tanh x ≤ x; limits A/2 and N | held (2e-13) |
| P-a | lap accuracy = precision per tick; at A = 0, ⟨τ⟩ = ∞ | held (|z| ≤ 1.2; s^(−1/2) tail) |
| P-b | no violations; ratio → 1 as A → 0 for every ring; min ratio about 0.02–0.05 | held (0 violations; min 0.0203) |
| P-c | uniform ring optimal; cap N | held (turned out ESTABLISHED, Barato–Seifert) |
| P-d | Gillespie = exact; finite-time TUR holds | held |
| B4 (i) | 23/16, 17/16, interior 1; exact for N ≥ 4 | held |
| B4 (ii) | ν = 3/2 by the slab mechanism; controls 2, 1, N − 3/2 | 3/2, 2 and 5/2 held; "1" for the generic p = 0 start held only asymptotically (0.73–0.78 at moderate δ) |
| B4 extra | log law with local ν ≈ 0.86 at 1e-3 | **FAILED** (0.98; 1/(τδ) saturates) |

## Claims ledger

| # | Claim | Status | Evidence |
|---|---|---|---|
| 1 | Uniform ring: precision per tick = N tanh(A/2N); entropy per tick = A k_B (any ring) | derived; ESTABLISHED (Barato & Seifert, PRX 2016) + VERIFIED | `sa2_ring.py` [1], 2e-13 |
| 2 | TUR prec ≤ Σ/2: 0 violations in 20 000 random rings; min ratio 0.0203; saturated only near equilibrium | ESTABLISHED (Barato–Seifert 2015; Gingrich et al. 2016) + VERIFIED | `sa2_tur_scan.py`, log |
| 3 | tanh(A/2) ≤ prec per tick ≤ N tanh(A/2N) ≤ min(N, A/2) for unicyclic rings | ESTABLISHED (PRE 93, 052145 Eq. 52; lower side proven, upper side numerically supported / Barato–Seifert 2015 Eq. 20) + VERIFIED (scan + adversarial) | `sa2_tur_scan.py` [1], [3] |
| 4 | Lap accuracy = long-time precision per tick (renewal) | VERIFIED (exact recursion = generator; Gillespie |z| ≤ 1.2) | `sa2_ring.py` [2], `sa2_gillespie.py` [2] |
| 5 | Finite-time TUR from a stationary start | ESTABLISHED (Horowitz & Gingrich, arXiv:1707.03805) + VERIFIED (max 0.99999974) | `sa2_tur_scan.py` [2] |
| 6 | Reversible ring: ⟨n⟩ = 0, Var n = (k₊+k₋)t/N², mean first-lap time infinite (s^(−1/2) tail) | VERIFIED (elementary random-walk result) | `sa2_gillespie.py` [3], `sa2_lap_tails.png` |
| 7 | Erker et al.'s quantum clock has the same law, d·tanh(ΔS/2d) | ESTABLISHED (PRX 7, 031022, Eq. 8, as read) | literature |
| 8 | Inertial clocks can break the TUR, so "≥ 2𝒮 k_B per tick" is class-specific | ESTABLISHED (Pietzonka PRL 128, 130606) | literature |
| 9 | Quartz clock dissipates about 10⁹–10¹² × the TUR minimum for its precision | SPECULATIVE (estimate; inputs to verify; TUR not strictly applicable) | this report |
| 10 | Pointer phase is free; counting needs an arrow | SPECULATIVE / interpretation | — |
| 11 | Strong-coupling site shares 23/16, 17/16, 1 (kinetic 3/4, 1/2, 1/2), exact for N ≥ 4 | DERIVED + VERIFIED (2e-15) | `sa2_b4_shares.py` |
| 12 | ν = 3/2 for the N = 3 site-1 start (slab: δ × √δ, flow inside the slab) | DERIVED + VERIFIED (flux 1.500, direct 1.51/1.53) | `sa2_b4_return.py` |
| 13 | Site-1 start, p = 0: ν = N − 3/2; with p ≠ 0, ν = 2 at N = 3 | NEW-OBSERVATION (moderate confidence; N = 3, 4 only) + VERIFIED | `sa2_b4_return.py` |
| 14 | "Log correction" for generic p = 0 starts | **REFUTED** (my own post-hoc model) | `sa2_b4_return_more.log` |
| 15 | Shear-pair criterion stated in the literature | not found; ingredients ESTABLISHED; K1 #5 stays low-novelty NEW-OBSERVATION | search |

## Files (run from the project root; prefix with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1`)

| Script | What it does | Run time |
|---|---|---|
| `experiments/k6/sa2_ring.py` | library + exact self-test | < 1 s |
| `experiments/k6/sa2_tur_scan.py` | writes `sa2_tur_scan.csv` (log `sa2_tur_scan.log`) | 86 s |
| `experiments/k6/sa2_tur_scan.py floor` | adversarial minimisation, floor tanh(A/2) (log `sa2_tur_floor.log`) | 11 s |
| `experiments/k6/sa2_gillespie.py` | writes `sa2_gillespie.npz` (log `sa2_gillespie.log`) | 24 s |
| `experiments/k6/sa2_figures.py` | three figures in `figures/k6/` (needs the two files above) | 5 s |
| `experiments/k6/sa2_b4_shares.py` | 23/16, 17/16 derivation and check | 19 s |
| `experiments/k6/sa2_b4_return.py flux` | flux method; logs in `sa2_b4_return_*.log` | 70 s |
| `experiments/k6/sa2_b4_return.py direct` | direct time scan | 162 s |
| `experiments/k6/sa2_b4_return.py more` | N = 4 and the generic p = 0 control | 157 s |

K1 code was imported (`experiments/k1/sa2_linear.py`), never edited.

## Open issues

- **The upper bound N tanh(A/2N) for general unicyclic rings.** It is ESTABLISHED only up to the uniqueness gap noted by
  Barato & Seifert and PRE 93, 052145. Our numerics support it.
- **The pre-asymptotic ν ≈ 0.75 for generic p = 0 starts is unexplained.**
- **The quartz-clock inputs** (current draw, drift) come from search summaries and typical values, to verify.
- **Not read in full:** Derrida 1983 (not checked at all); Landau–Lifshitz §12 (only its table of contents was seen
  directly).
- **Timestamp note.** My scratchpad entries headed "15:25", "15:40" and "15:35" were typed without `date`. The true
  order was: T3 milestone at about 15:20; B4 predictions at about 15:26, before `sa2_b4_return.py` first ran at 15:27;
  B4 interim and the log-law prediction at about 15:33, before the `more` part ran at about 15:38. Each prediction
  still preceded its comparison.
