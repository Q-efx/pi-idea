# K6.sa3: T4 "returning = all ticks line up" and B1 "quantum equalisation"

Subagent K6.sa3, 2026-11-30. Rules: `research/00_PROGRAM.md` §3.

Predictions were posted to `research/SCRATCHPAD.md` before each comparison, in the `[K6.sa3]` entries headed 14:59 (START), 15:12 (Q2b), 15:24 (Q4b) and 15:31 (Q7b).
- Three of those headers carry estimated rather than real clock times (corrected in the 15:35 entry).
- The append order, which is the evidence that each prediction came first, is correct.

## Plain-language summary

- **A return is all pointers making whole ticks together.** In a box, at T_rev = 4mL²/(πħ) pointer n has turned exactly n² times. The wave comes back to the last digit (10⁻¹⁴). At simple fractions of T_rev it comes back as 2, 3, 4 … copies (the Talbot effect).
  - An oscillator returns every period. Every pointer has then made whole ticks plus one shared half tick, so the state comes back multiplied by −1.
- **Spoil the ticks slightly and the return blurs.** With E_n ∝ n² + εn³ the best return near T_rev misses 100% by 4π²ε²R, where R is a number fixed by the packet. This formula was predicted before the run and holds to better than 0.7%.
  - If ε is a fraction p/q, the return is exact again, at q·T_rev, or already at (q/2)·T_rev when p and q are both odd.
- **How often a system nearly returns depends on how many independent clock hands it has, not on how many pointers.**
  - The n² + εn³ box has only two hands (ωt and εωt) however many levels it uses. Near-returns within tolerance δ therefore come every ∝ 1/δ.
  - M unrelated levels have M − 1 hands, so the waiting time grows as δ^−(M−2).
  - Kac's rule ("mean waiting time = 1 / the fraction of time spent near the start") predicts the waiting times with no free parameter, to within 0.2–5%.
  - The best returns come at times set by the continued fraction of ε.
- **Quantum equalisation is real, but never 100% at an instant.**
  - In a chaotic spin chain (and in a random matrix) the snapshot shares follow the exponential Porter–Thomas law. The equality meter then reads e^(γ−1) = 0.655 × (the time-averaged meter). For a random matrix that is ≈ 0.655, the same number K1 found for a classical gas of oscillators.
  - A real spin chain (14 spins) started in one configuration reads 0.59. Its time average is itself not perfectly flat (0.90), and 0.655 × 0.90 = 0.59. The formula "snapshot = 0.655 × time average" holds to 0.2%.
  - A strongly disordered (many-body-localised) chain never equalises. It keeps ~75% of its start pattern for ever: the quantum version of K1's Anderson result.
- **Quantum returns take exponentially long in the number of occupied levels.**
  - The wait to get back to an overlap F* grows as e^(F*·D_eff).
  - Kac's rule, evaluated exactly, predicts the measured waits to within 4% over four decades.
  - Because D_eff grows like e^S, this is a double exponential in the entropy, known from the black-hole literature. It is far longer than K1's classical returns: roughly 10¹¹⁸ ħ/J for 8 spins to come back within 1%, against ~10¹⁵ for 8 classical oscillators. This is an order-of-magnitude estimate, SPECULATIVE.
- **For the π idea.** A return is a moment when every phase has wrapped a whole number of times (multiples of 2π) at once. π enters only through the tick, a full turn of each pointer, never as a special share or a special waiting time.

Sections: T4a–T4c, B1, B1 return times, predictions vs outcomes, claims ledger, literature, open issues, files.

## T4a: exact revivals (`sa3_revivals.py`, < 1 s)

**Set-up.** Units ħ = m = L = 1, so E_n = n²π²/2 and pointer n turns E_n t/(2πħ) times.

- At T_rev = 4/π that count is exactly n², a whole number for every pointer.
- Dimension check: 4mL²/(πħ) has unit kg·m²/(J·s) = s.

**Prediction vs result.** All predicted (14:59 entry) and all VERIFIED.

| check | max error |
|---|---|
| E4's 3-level state, ψ(4/π) − ψ₀ (naive float time 4/π) | 3.5e-15 |
| 200-level Gaussian packet, same | 6.6e-14 (limited by the rounding of t = 4/π times phases up to 2π·200²) |
| half revival ψ(T/2) = −ψ₀(L−x) (mirror image) | 7e-15 (exact phases), 3e-14 (naive) |
| Talbot ψ(pT/q) = Σ_k a_k ψ̃₀(x + 2Lk/q), a_k = (1/q)Σ_m e^{−2πi(pm²+km)/q} | ≤ 1.5e-14 for 1/3, 1/4, 1/5, 2/5, 1/6, 3/7, 5/8 |
| copies: q copies for odd q, q/2 for even q, each of weight 1/q or 2/q | exact (\|a_k\|² printed) |
| HO ψ(2π/ω) = −ψ₀ | 1.4e-15 |
| HO ψ(π/ω) = −iψ₀(−x) | 3.5e-15 |

**Talbot derivation.** At τ = p/q the phase factor e^{−2πipn²/q} is periodic in n with period q. Expand it in the q discrete Fourier modes e^{2πikn/q}. Each mode translates the odd, 2L-periodic extension ψ̃₀ by 2Lk/q, and the expansion coefficients are Gauss sums.

**Oscillator.** At one period each pointer has made n + ½ ticks: whole ticks plus one shared half tick. The state comes back exactly, multiplied by e^{−iπ} = −1. That sign is the zero-point energy's half tick; it is a global phase and cannot be seen.

Figure `figures/k6/sa3_talbot.png` (looked at): stacked |ψ(x)|² at t = 0, ¼, ⅓, ½, 1 · T_rev, and F(t) over one T_rev. F(t) reaches 1 at T_rev, 0.5 at ¼ and ¾, and ≈ 0.6 at ⅓ and ⅔ (overlapping copies).

## T4b: perturbed box E_n ∝ n² + εn³ (`sa3_perturbed.py`, 25 s)

**Derivation (posted 14:59, before running).**

- In units of T_rev, pointer n turns (n² + εn³)τ times. Every phase is n²θ₁ + n³θ₂ with only two hands, θ₁ = 2πτ and θ₂ = 2πετ.
- Near (θ₁, θ₂) = (0, 0) the defect is 1 − F ≈ Var_p(n²Δθ₁ + n³Δθ₂).
- Letting the time adjust means choosing Δθ₁ freely, which is a linear regression of n³ on n². Hence:
  - **1 − F_max ≈ 4π²ε²R**, with R = Var(n³) − Cov(n²,n³)²/Var(n²);
  - the best time shifts by η* = −ε·Cov/Var T_rev, which is ≈ −(3/2)εn₀ T_rev;
  - for a Gaussian packet (1 ≪ σ ≪ n₀), R ≈ (9/2)n₀²σ⁴ + 15σ⁶.
- Non-perturbatively the leftover quadratic chirp gives **F_max ≈ [1 + (ε/ε_c)²]^{−1/2}**, with ε_c = 1/(6πn₀σ²).
- 15:12, Q2b: in a wide window the revival "re-locks" at **ε_m = m/(3n₀(n₀−m))**, at τ = (n₀−m)/n₀. There the local revival time T_rev/(1+3εn₀) is again a whole number of classical periods.

**Results**

| packet (n₀, σ) | R | measured / predicted (1 − F_max), all points with 1 − F < 1e-3 | ε_c |
|---|---|---|---|
| (10, 1.5) | 2221 | 0.9964–1.0000 (26 pts) | 2.4e-3 |
| (20, 2) | 28470 | 0.9972–1.0000 (22 pts) | 6.6e-4 |
| (30, 1) | 4045 | 0.9935–1.0000 (25 pts) | 1.8e-3 |
| (40, 4) | 1.82e6 | 0.9982–1.0000 (15 pts) | 8.3e-5 |

- **Chirp law.** It holds for σ ≥ 2 down to F ≈ 0.15:
  - (40, 4): F = 0.806 / 0.397 / 0.142 measured vs 0.802 / 0.390 / 0.133 predicted;
  - (20, 2): 0.742 / 0.338 vs 0.732 / 0.321.
  - It fails for σ = 1 (discrete packet; expected), and beyond the floor F ~ 0.15–0.4.
- **Re-locking (n₀ = 20, σ = 2).** Peaks at m = 1–4:

  | m | F | ε measured | ε predicted | τ measured | τ predicted |
  |---|---|---|---|---|---|
  | 1 | 0.990 | 8.75e-4 | 8.77e-4 | 0.9498 | 0.95 |
  | 2 | 0.967 | 1.84e-3 | 1.85e-3 | 0.8998 | 0.90 |
  | 3 | 0.938 | 2.93e-3 | 2.94e-3 | 0.8496 | 0.85 |
  | 4 | 0.907 | 4.15e-3 | 4.17e-3 | 0.7997 | 0.80 |

  - **Failed sub-prediction (peak heights).** I estimated the peak height from the k³ residual 15σ⁶ (0.971 at m = 1). That was too pessimistic, because the time shift also absorbs the part of k³ that is correlated with k.
  - Post hoc, 1 − 4π²·6σ⁶(ετ)² gives 0.9895 at m = 1 (measured 0.9902). It is not valid for m ≥ 3, where the phases are no longer small.
  - The m = 5 peak sits at the window edge (τ = 0.75) and is cut off.
- **Rational ε = p/q (prediction Q3, 9/9 confirmed; n₀ = 20, σ = 2, levels 1–41).**
  - First exact revival at **q/2** when p and q are both odd: 1/7 → 3.5, 3/7 → 3.5, 5/13 → 6.5, 1/5 → 2.5.
  - At **q** otherwise: 2/7, 1/8, 3/8, 4/13, 2/9.
  - Before that the best F is 0.874–0.988, and F(q/2) ≈ 0 in the "otherwise" cases.
  - Reason: n²(n+1) is always even, so (θ₁, θ₂) = (π, π) is an exact return point as well as (0, 0). This refines the lead's P6, which predicted q·T_rev only.

Figure `figures/k6/sa3_perturbed.png` (looked at).
- Left: 1 − F_max vs ε for the 4 packets, with the 4π²ε²R lines and the chirp curves. The dots sit on the lines over 6 decades.
- Right: n₀ = 20, the tracked branch (decays) vs the wide window (re-locks at the dotted ε_m).

## T4c: near-return statistics (`sa3_kac_returns.py`, ~3 min)

**Distance.** δ(t) = min_χ ‖ψ(t) − e^{iχ}ψ₀‖ = √(2(1 − √F)).
- It is Lipschitz with constant ΔE/ħ, the Fubini–Study speed (Anandan–Aharonov, PRL 65, 1697 (1990), as cited in K4).
- The event-safe step is therefore h = |δ − δ_j|/ΔE.
- τ̄(δ) = T_run / (number of entries into the δ-ball).

**Kac flux formula (derived, posted 14:59).** For a linear flow v on a d-torus and a target ellipsoid {xᵀQx < δ²}:

  τ̄ = Vol(T^d) · √det Q / (N_ret · V_{d−1} · δ^{d−1} · √(vᵀQv))

Here V_k is the volume of the unit k-ball and N_ret the number of exact return points.

- **Generic M levels.** Relative phases live on T^{M−1}; Q = Cov_p (det = Πp_n); √(vᵀQv) = ΔE/ħ. So:
  **τ̄ = (2π)^{M−1}√(Πp_n) / (V_{M−2} δ^{M−2} ΔE/ħ)**. For M = 2 this gives exactly the beat period 2πħ/|E₂−E₁|.
- **Box n² + εn³.** The flow is on T² for any M, with Q₂ = Cov_p(n², n³). So:
  **τ̄ = π√det Q₂ / (N_ret δ σ_E) T_rev**, with σ_E = std_p(n² + εn³).
  - N_ret is the gcd of the 2×2 minors of the matrix of rows (n² − n₁², n³ − n₁³).
  - That gives N_ret = 22 for n = 1, 2, 3; 6n₀² − 2 for three consecutive levels around n₀; and 2 for any M ≥ 4 consecutive levels from 1.

**Results** (ε = (√5−1)/2; equal weights; levels n = 1..M; generic u_n ~ U(0, 1), ω_n = 2πu_n):

| system | fitted exponent | predicted | measured / Kac (small δ) |
|---|---|---|---|
| box M = 3 (N_ret = 22) | −1.000 | −1 | 1.000 (δ ≤ 0.13), 0.976 at δ = 0.6 |
| box M = 4 | −1.00 for δ ≤ 0.03 (−1.43 when fitted up to δ = 0.1) | −1 | 1.000–1.002 (δ ≤ 0.031) |
| box M = 6 | −1.001 | −1 | 0.998–1.002 (δ ≤ 0.09) |
| box M = 10 | −0.998 | −1 | 0.996–1.003 (δ ≤ 0.21) |
| generic M = 3 | −1.003 | −1 | 0.995–1.015 |
| generic M = 4 | −2.057 | −2 | 0.90–1.04 (≥ 500 entries); 1.42 at the last point (191 entries, correlated bursts) |
| generic M = 5 | −3.010 | −3 | 0.985–1.012 |

**Surprise (not predicted).** For the box with M ≥ 4, returns above a crossover tolerance δ_c are far *more frequent* than Kac with exact returns only:

| M | δ_c | ratio just above δ_c |
|---|---|---|
| 4 | 0.035–0.045 | 0.54 |
| 6 | 0.09–0.12 | 0.48 |
| 10 | 0.21–0.27 | 0.47 |

- **Cause (found post hoc).** The distance function on T² has genuine non-exact local minima: "almost lining up" points.
  - M = 4: four at depth 0.0412 (±g and ±g + (π, π)), then a ladder k·g at 0.0824, 0.1235, … (δ(2g) = 2δ(g)).
  - M = 6: depth 0.1040, 0.2076, ….
- **Extended Kac (post hoc).** Adding every local minimum k of depth d_k with its quadratic form Q_k (rate ∝ √(δ² − d_k²)) reproduces the measured τ̄ to **0.996–1.002 over the whole δ range** for M = 4 and 6 (62 and 126 minima with depth < 0.62).
  - Kac's flux rule therefore governs all of it; one just has to count every near-return point.
- **Records (continued fractions).**
  - Predicted (Q4b): close returns at lattice points (A/2, B/2) with A ≡ B (mod 2), at τ = A/2, with δ = π|εA − B|·√det Q₂/σ_E.
  - Measured for M = 4: records at τ = 10.513 (δ = 0.0614), 44.497 (0.0145), 188.501 (0.00343). Predicted: 10.5 (0.0614), 44.5 (0.0145), 188.5 (0.00342).
  - M = 6: 10.514 (0.159), 44.497 (0.0376), matching the prediction to 3 digits.
  - The other records (12.4, 32.1 for M = 4; 11.05, 33.4 for M = 6) are the non-exact minima above.
  - My hand-enumerated list in the 15:24 entry wrongly included τ = 34; the rule itself is right.
  - A first version of the record finder missed τ = 188.5 because its grid filter ignored the Lipschitz bound. This is fixed, and the version in the file is the fixed one.

**Comparison with K1 #17.**
- K1: N classical oscillators give δ^{−(N−1)} (full state) and δ^{−(N−2)} (shares).
- Here: a quantum state with M incommensurate levels, up to global phase, gives δ^{−(M−2)}. This is the same "d − 1 for a linear flow on a d-torus" law with d = M − 1, because the unobservable global phase removes one dimension.
- The perturbed box has d = 2 for all M. The exponent counts independent clock hands, not pointers.

Figures (looked at):
- `figures/k6/sa3_kac_returns.png`. Left: box M = 3, 4, 6, 10, with the Kac lines and the dashed extended-Kac curves. Right: generic M = 3, 4, 5.
- `figures/k6/sa3_records.png`: record returns vs the predicted continued-fraction times.


## B1: quantum equalisation (`sa3_chain.py` 116 s, `sa3_chain_plots.py` 5 s)

**System.** H = J Σ(SˣSˣ + SʸSʸ + ΔSᶻSᶻ) + Σ h_i Sᶻ_i with h_i ~ U[−W, W], J = Δ = 1, open ends, sector Sᶻ = 0, full dense ED.
- Sizes N = 8, 10, 12, 14 (D = 70, 252, 924, 3432), with 60 / 30 / 10 / 4 disorder realisations.
- Disorder W = 0.5, 1 (chaotic) and 8 (MBL-like).
- Starts: Néel, and 3 "mid" configurations whose ⟨s|H|s⟩ is closest to Tr H / D (infinite temperature).
- GOE reference H = (A + Aᵀ)/√(2D), started from a basis vector.

**Chaos certificate.** ⟨r⟩ (middle half of the spectrum):

| W | N = 8 | 10 | 12 | 14 | reference |
|---|---|---|---|---|---|
| 0.5 | 0.517 | 0.530 | 0.529 | 0.529 | |
| 1 | 0.493 | 0.512 | 0.519 | 0.530 | |
| 8 | 0.406 | 0.396 | 0.387 | 0.390 | |
| GOE | 0.532 | 0.527 | 0.531 | 0.533 | |
| GOE (large-N numerics) | | | | | 0.5307(1) |
| Poisson | | | | | 2 ln 2 − 1 = 0.3863 |

The reference values are from Atas, Bogomolny, Giraud, Roux, PRL 110, 084101 (2013), Table I; I read them on arXiv:1212.5611. W = 1 reaches the GOE value only at N = 14, while W = 0.5 is GOE-like from N = 10.

**Predictions (posted 14:59, Q5/Q6).**
- H is real, so eigenvector shares follow the real Porter–Thomas law (χ²₁), with meter 2e^{γ−2} = 0.482.
- Snapshots follow the complex (exponential) Porter–Thomas law.
- The equality meter factorises: **e^{S_snap}/D = e^{γ−1} · e^{S_diag}/D**, because p_s = m_s·x_s with x_s ~ Exp(1) and E[x ln x] = 1 − γ.
- Also predicted: GOE snapshot → 0.655; chain e^{S_diag}/D O(1) below 1 and not → 1 with N; W = 8 keeps its memory.

**Results**

| quantity | N = 8 | 10 | 12 | 14 | prediction | verdict |
|---|---|---|---|---|---|---|
| GOE snapshot meter | 0.6465 | 0.6538 | 0.6552 | 0.6555 | e^{γ−1} = 0.6552 | ✓ |
| GOE eigenvector meter | 0.4922 | 0.4839 | 0.4835 | 0.4825 | 2e^{γ−2} = 0.4821 | ✓ |
| GOE D·⟨p_start⟩_time | 2.94 | 2.99 | 2.94 | 2.95 | 3 (⟨c⁴⟩ = 3/D²) | ✓ |
| factorisation ratio, GOE | 1.030 | 1.011 | 1.003 | 1.001 | 1 | ✓ |
| factorisation ratio, W = 1 mid | 1.070 | 1.038 | 1.017 | 1.002 | 1 | ✓ (finite-D excess ~ few/D_eff) |
| factorisation ratio, W = 0.5 mid | 1.045 | 1.018 | 1.005 | 1.002 | 1 | ✓ |
| factorisation ratio, W = 8 | 1.28 | 1.25 | 1.25 | 1.27 | fails (non-Gaussian amplitudes) | ✓ |
| time-averaged meter, W = 1 mid | 0.737 | 0.781 | 0.888 | 0.895 | O(1) below 1, not → 1 | ✗ / inconclusive (rises) |
| time-averaged meter, W = 0.5 mid | 0.895 | 0.939 | 0.977 | 0.988 | same | ✗ (→ 1) |
| snapshot meter, W = 1 mid | 0.517 | 0.531 | 0.592 | 0.587 | 0.56–0.64 | ✓ only for N ≥ 12 |
| snapshot meter, W = 1 Néel (β ≈ 0.7–0.9) | 0.457 | 0.373 | 0.403 | 0.361 | falls e^{−cN} | ~ (noisy) |
| snapshot meter, W = 8 Néel | 0.057 | 0.023 | 0.0077 | 0.0026 | ≪ 0.655, falling | ✓ |
| Néel imbalance of the time average, W = 8 | 0.714 | 0.716 | 0.725 | 0.752 | ≳ 0.7, kept | ✓ |
| Néel imbalance of the time average, W = 1 | 0.138 | 0.141 | 0.048 | 0.114 | → 0 | roughly (noisy, 4 realisations at N = 14) |

**Porter–Thomas shape** (N = 14, W = 1, mid start, 24 late times, 8.2·10⁴ shares). The KS distance to Exp(1) is:
- 0.148 for the raw D·p_s, which is a mixture with a heavier tail;
- **0.010** for p_s/⟨p_s⟩_time;
- 0.002 for the GOE raw shares.

Eigenvector shares follow χ²₁. The GOE matches the curve; the chain does after dividing by a local mean, with a slightly heavy tail above x ≈ 8.

**Reading.** The quantum snapshot is "Boltzmann-spread" exactly as K1's classical snapshot is. A random matrix scores 0.655, the same e^{γ−1} as K1 #21: the exponential law is the same in both cases, a complex Gaussian amplitude in quantum mechanics and a uniform point on the simplex classically.
- A real chain started in one configuration scores less (0.59 at N = 14, W = 1). The reason is that its *time average* is itself not flat over configurations (0.895, the energy-shell envelope plus finite size).
- The factorisation predicts the snapshot value from the time average to 0.2%.
- My claim that the time-averaged meter stays O(1) below 1 is not supported at N ≤ 14: it rises with N. A Gaussian-kernel estimate gives an asymptotic envelope deficit of only ~0.97, which is too small to separate from finite-size effects here.

**Diagonal ensemble vs thermal** (mean |⟨O⟩_DE − ⟨O⟩_thermal|; O = Sᶻ_i or bond energies; canonical with β fixed by ⟨H⟩ within the sector; microcanonical = average over the nearest 2% of eigenstates, at least 8):

| W, start | N = 8 → 14, Sᶻ vs microcanonical | Sᶻ vs canonical | bonds vs microcanonical | fitted slope in ln D (Sᶻ, bonds) |
|---|---|---|---|---|
| 0.5 mid | 0.048 → 0.0089 | 0.043 → 0.0063 | 0.030 → 0.0034 | ≈ −0.43, −0.55 |
| 1 mid | 0.088 → 0.028 | 0.084 → 0.027 | 0.052 → 0.012 | −0.32, −0.40 |
| 1 Néel | 0.070 → 0.034 | 0.048 → 0.022 | 0.051 → 0.020 | −0.21, −0.26 |
| 8 Néel | 0.27 → 0.37 | 0.30 → 0.38 | 0.15 → 0.19 | +0.08, +0.05 |

- ✓ Chaotic chains thermalise in the time average, with deviations shrinking as D grows.
- ✓ The MBL-like chain does not: its deviations are 0.3–0.4, not shrinking. This is the quantum analogue of K1 #15 (Anderson): the start pattern is remembered for ever.
- ✗ The predicted D^{−1/2} rate is not reached (measured D^{−0.2} … D^{−0.4} at W = 1). The predicted "canonical worse than microcanonical" also fails: canonical is equal or better at every N.

Figures (looked at):
- `figures/k6/sa3_porter_thomas.png`
- `figures/k6/sa3_meter.png`: GOE jumps to 0.655 within t ≈ 2/σ_H. The chain mid start needs ~300 ħ/J to reach 0.59, the Néel start plateaus at 0.36, and W = 8 stays near 0.
- `figures/k6/sa3_thermal.png`


## B1: quantum return times (`sa3_qreturns.py`, ~4 min)

**Set-up.** The survival probability F(t) = |Σ p_n e^{−iE_n t/ħ}|² fluctuates around the IPR = Σp_n² = 1/D_eff.
- Measured: τ̄(F*), the mean time between entries into {F ≥ F*}, with the same event-safe stepping as T4c.

**Prediction Q7 (14:59), the Rice formula for random phasors.** A ≈ complex Gaussian with E|A|² = 1/D_eff gives an up-crossing rate √(F*D_eff λ₂/π)·e^{−F*D_eff}, so

**τ̄ = √(π/(λ₂F*D_eff)) · e^{F*D_eff}**, with λ₂ = Σp_n²(E_n−Ē)²/Σp_n².

This is the lead's τ₀·e^{F*D_eff} with an explicit prefactor.
- **Q7b (15:31).** |A| ≤ 1 thins the tail. The 2D random-flight rate function gives an extra factor e^{F*²s₄/(4s₂⁴)} (s_k = Σp_nᵏ; e^{MF*²/4} for equal weights).
- **For F* → 1 with few levels.** The Kac torus law of T4c takes over.

**Added after the first run (post hoc).** The flow on T^D is uniquely ergodic, because generic E_n are rationally independent. Kac's flux formula is therefore exact: τ̄⁻¹ = ½E_uniform[|Ḟ| δ(F − F*)]. I evaluated it by Monte Carlo over uniform phases (6·10⁷ samples; 2.5·10⁷ for N = 8). This is not a fit. Numbers below are from the final clean re-run.

| system | D_eff | meas/Rice | meas/(Rice × LD) | meas/Kac-MC (bins ≥ 5000 samples; sparse bins in brackets) | range of τ̄ |
|---|---|---|---|---|---|
| equal weights M = 32 | 32 | 0.98 → 1.86 | 0.85–0.95 | — | 5 → 1.3·10⁴ |
| equal weights M = 16 | 16 | 0.96 → 3.99 | 0.81–1.13 | — | 5 → 1.1·10⁴ |
| equal weights M = 8 | 8 | 0.92 → 114 | 0.72–1.08 up to F* = 0.79, then fails | 0.991–1.006 (1.14 at F* = 0.95, 32 samples) | 4 → 7·10⁴ |
| XXZ N = 6 (D = 20), Néel, W = 1 | 6.6 | 0.78 → 206 | 0.52–1.36, then 3–16 | 1.002–1.042 (0.90 at 366 samples) | 7 → 3·10⁴ |
| XXZ N = 8 (D = 70), Néel, W = 1 | 17.7 | 0.88 → 65 | 0.67–1.16 (to F*D_eff = 6.7), 1.5–2.3 beyond | 0.980–1.005 (1.08, 1.04, 0.88 with 1660, 363, 60 samples) | 7 → 2.5·10⁵ |
| GOE D = 20 | 10.7 | 0.90 → 3.6 | 0.68–0.93 | 0.990–1.012 | 9 → 1.1·10³ |
| GOE D = 70 | 25.8 | 0.95 → 6.3 | 0.73–0.92 | — | 10 → 3.3·10⁴ |

- M = 8 near F* = 1: measured 3645 / 7.3·10⁴ against the torus law 3939 / 7.0·10⁴ at F* = 0.87 / 0.95. That is the predicted bend-over to Kac's power law.

**Reading.**
- Quantum returns obey Kac's lemma exactly, with the uniform measure on the phase torus T^D playing the role of the microcanonical measure.
- In the many-level regime τ̄ ≈ e^{F*·D_eff}: exponential in the number of occupied levels. The lead's form held, and its prefactor and leading correction are now derived and tested.
- As F* → 1 with few levels this becomes Kac's power law δ^{−(D−2)}. Both are limits of one formula.
- Because D_eff ~ e^S for a chaotic many-body state, the time to approach F* → 1 is a double exponential in the entropy. Barbón & Rabinovici state this explicitly (Fortsch. Phys. 52 (2004) 642, arXiv:hep-th/0403268, Fig. 2 caption, read here): "Poincaré recurrence times … scale like a double exponential of the entropy".

**Comparison with K1 #32/#33.**
- K1: 8 classical oscillators, δ = 0.01, ~10¹⁵ time units (torus of dimension 8).
- The quantum state of 8 spins has D = 70 pointers. With the torus formula restricted to the 65 levels with p_n > δ², a δ = 0.01 return takes ~10¹¹⁸ ħ/J; for 6 spins, ~10³¹.
- These are order-of-magnitude formula values, SPECULATIVE: the formula is verified numerically only up to M = 5 here.
- The classical cube estimate (K1 #33) is single-exponential in S. A full quantum-state recurrence is double-exponential. The two are different targets: a phase-space cell versus the whole wavefunction.

Figure `figures/k6/sa3_qreturns.png` (looked at).
- Left: equal weights, with the Rice, Rice × LD, torus and exact-Kac (+) curves.
- Right: chains and GOE, rescaled by √(λ₂F*D_eff/π), each with its own Rice × LD curve and exact-Kac points.

## Predictions vs outcomes

| # | prediction (posted before the run) | outcome |
|---|---|---|
| Q1 | box revival at 4/π, mirror at ½, Talbot Gauss-sum copies, HO −ψ₀ at T | ✓ all to ≤ 7e-14 |
| Q2 | 1 − F_max = 4π²ε²R, shift −ε·Cov/Var; chirp [1+(ε/ε_c)²]^{−1/2} | ✓ 0.994–1.000; chirp ✓ for σ ≥ 2 |
| Q2b | re-locking at ε_m = m/(3n₀(n₀−m)), τ = (n₀−m)/n₀ | ✓ positions to ≤ 1%; ✗ peak heights (k³ estimate too pessimistic) |
| Q3 | ε = p/q: exact at q/2 if p, q odd, else q (refines lead P6) | ✓ 9/9 |
| Q4 (= lead P6) | box n² + εn³: τ̄ ∝ δ^{−1} for every M, with Kac prefactor | ✓ exponent and prefactor (0.996–1.003) below δ_c |
| — | (not predicted) excess returns above δ_c from non-exact near-return points | found; explained post hoc by extended Kac (0.996–1.002) |
| Q4 | generic M levels: δ^{−(M−2)}, prefactor (2π)^{M−1}√Πp/(V_{M−2}δ^{M−2}ΔE) | ✓ −1.003/−2.057/−3.010; prefactor within 1–5% |
| Q4b | records at τ = A/2 (A ≡ B mod 2, best \|εA−B\|) | ✓ 10.5, 44.5, 188.5 (δ to 3 digits); ✗ my hand list included 34 (arithmetic slip) |
| Q5 | GOE snapshot 0.655, eigenvectors 0.482, factorisation snapshot = 0.655 × time average | ✓ |
| Q5 | chain time-averaged meter O(1) below 1 and not → 1 with N | ✗ (it rises: 0.74 → 0.90 at W = 1, 0.90 → 0.99 at W = 0.5) |
| Q5 | chain snapshot 0.56–0.64 | ✓ for N ≥ 12 only |
| Q5 | Néel meter falls e^{−cN} | ~ noisy, not clean |
| Q5 | W = 8: ⟨r⟩ ≈ 0.39, meter ≪ 0.655 falling, imbalance ≳ 0.7 kept | ✓ |
| Q6 | W = 1 deviations ∝ D^{−1/2}; canonical worse than microcanonical | ✗ slope −0.2 to −0.4; canonical equal or better |
| Q6 | W = 8 deviations O(0.1–0.4), not shrinking | ✓ |
| Q7 (lead) | τ̄ ~ τ₀ e^{F*D_eff} | ✓ form; Rice prefactor alone drifts at large F* |
| Q7b | × e^{F*²s₄/(4s₂⁴)}; bend-over to Kac power law near F* = 1 | ✓ for many levels (0.8–1.15); ✗ for few dominant levels (N = 6); bend-over ✓ (M = 8) |

## Claims ledger

| # | claim | status | evidence |
|---|---|---|---|
| 1 | Box: at T_rev = 4mL²/(πħ) every pointer has made n² whole turns, so ψ returns exactly; at T_rev/2 the mirror image −ψ₀(L−x) | ESTABLISHED (textbook revivals; Robinett, Phys. Rep. 392, 1 (2004)) + VERIFIED | 3.5e-15 / 6.6e-14 / 7e-15, `sa3_revivals.py` |
| 2 | Talbot: at p/q·T_rev, ψ = Σ_k a_k ψ̃₀(x + 2Lk/q) with Gauss-sum a_k (q or q/2 copies) | ESTABLISHED (Berry & Klein, J. Mod. Opt. 43, 2139 (1996); fractional revivals, Averbukh & Perelman, Phys. Lett. A 139, 449 (1989), title to verify) + VERIFIED | ≤ 1.5e-14, 7 fractions; `figures/k6/sa3_talbot.png` |
| 3 | HO returns every period with global phase −1: whole ticks plus one shared zero-point half tick | ESTABLISHED + VERIFIED | 1.4e-15 |
| 4 | Perturbed box n² + εn³: 1 − F_max = 4π²ε²R (regression residual of n³ on n²) at small ε | NEW-OBSERVATION in this form (moderate confidence that it is new; the superrevival literature treats the cubic term, Bluhm & Kostelecký PRA 51, 4767 (1995), formula not checked there) + VERIFIED | ratio 0.994–1.000, 4 packets; `sa3_perturbed.png` |
| 5 | Chirp law F_max ≈ [1+(ε/ε_c)²]^{−1/2}, ε_c = 1/(6πn₀σ²), for σ ≥ 2 | VERIFIED (derived here) | e.g. 0.397 vs 0.390 |
| 6 | Re-locked revivals at ε_m = m/(3n₀(n₀−m)), τ = (n₀−m)/n₀ | NEW-OBSERVATION (low–moderate confidence of novelty; Averbukh–Perelman-type t_rev/t_cl commensurability) + VERIFIED | positions ≤ 1% |
| 7 | Rational ε = p/q: exact revival at q·T_rev, or at q/2·T_rev when p, q are both odd ((π,π) is a return point since n²(n+1) is even) | NEW-OBSERVATION (elementary; likely known) + VERIFIED | 9/9 |
| 8 | n² + εn³ phases are integer combinations of two clock hands, so near-returns live on T²: τ̄ ∝ δ^{−1} for every M | VERIFIED (lead P6) | exponents −1.000/−1.00/−1.001/−0.998 |
| 9 | Kac flux formula on the torus, with N_ret = gcd of 2×2 minors (22 for n = 1..3, 2 for M ≥ 4), predicts τ̄ without fit | Kac's lemma ESTABLISHED (Kac 1947, as in K1 #30); formula application VERIFIED | 0.996–1.003 |
| 10 | Generic M incommensurate levels: τ̄ = (2π)^{M−1}√Πp/(V_{M−2}δ^{M−2}ΔE/ħ); M = 2 gives the beat period | VERIFIED (M = 3, 4, 5); the explicit formula is NEW-OBSERVATION as stated (likely known in recurrence literature, to verify) | `sa3_kac_returns.png` right |
| 11 | Quantum M levels (global phase removed) ≅ K1's classical "shares" exponent: d − 1 with d = M − 1 | VERIFIED; consistent with K1 #17 | — |
| 12 | Coarse-tolerance returns are dominated by non-exact near-return points (depth 0.0412 for M = 4, 0.1040 for M = 6); extended Kac including all minima matches 0.996–1.002 | VERIFIED (post hoc, not predicted) | `sa3_kac_returns.py` post-hoc block |
| 13 | Best returns at τ = A/2 with A ≡ B (mod 2) minimising \|εA − B\| (continued fractions with a parity rule) | VERIFIED (10.5, 44.5, 188.5) | `sa3_records.png` |
| 14 | ⟨r⟩: W = 1 → GOE (0.530 at N = 14), W = 8 → Poisson (0.390) | ESTABLISHED reference values (Atas et al. PRL 110, 084101 (2013)); VERIFIED here | table |
| 15 | Snapshot shares of chaotic dynamics are complex Porter–Thomas (exponential) relative to their time average; eigenvector shares real PT (χ²₁) | ESTABLISHED (Porter & Thomas, Phys. Rev. 104, 483 (1956); random-matrix theory) + VERIFIED | KS 0.010 (scaled), 0.002 (GOE) |
| 16 | Equality-meter factorisation e^{S_snap}/D = e^{γ−1}·e^{S_diag}/D | NEW-OBSERVATION (simple; moderate confidence that it is new in this form) + VERIFIED | ratio 1.002 at D = 3432 (W = 0.5, 1), 1.001 GOE |
| 17 | GOE snapshot meter = e^{γ−1} = 0.655, the same number as K1's classical Boltzmann snapshot (K1 #21) | VERIFIED | 0.6555 at D = 3432 |
| 18 | A chain started in one configuration scores below 0.655 (0.59 at N = 14, W = 1) because its time average is not flat | VERIFIED (N ≤ 14); asymptotics open | table |
| 19 | "Chain time-averaged meter stays O(1) below 1 as N grows" | REFUTED at N ≤ 14 (it rises), or at best inconclusive at W = 1 | 0.737 → 0.895 |
| 20 | Chaotic chain: time averages of local observables approach thermal values as D grows | ESTABLISHED (ETH: Deutsch PRA 43, 2046 (1991), to verify; Srednicki PRE 50, 888 (1994); Rigol et al. Nature 452, 854 (2008)) + VERIFIED | slopes −0.2…−0.55 in ln D |
| 21 | "Deviations ∝ D^{−1/2}; canonical worse than microcanonical" | REFUTED (at these sizes) | slopes −0.2…−0.4 (W = 1); canonical ≤ microcanonical |
| 22 | Strong disorder (W = 8): no equalisation; time average keeps the Néel pattern (imbalance 0.71–0.75), deviations 0.3–0.4 not shrinking | ESTABLISHED (MBL; Pal & Huse PRB 82, 174411 (2010), h_c ≈ 3.5 ± 1.0) + VERIFIED | table, `sa3_thermal.png` |
| 23 | Quantum survival-probability returns obey Kac's lemma exactly (flux through {F = F*} under uniform phases) | VERIFIED (post-hoc evaluation; 0.98–1.04 over 4 decades where bins hold ≥ 5000 samples) | `sa3_qreturns.py` |
| 24 | τ̄ ≈ √(π/(λ₂F*D_eff))·e^{F*D_eff}·e^{F*²s₄/(4s₂⁴)} for many levels | VERIFIED to 0.67–1.16 (many-level cases); fails for few dominant levels | table |
| 25 | Full quantum recurrence time is double-exponential in entropy | ESTABLISHED as a statement (Barbón & Rabinovici 2004, read); consistent with claims 10, 23–24 here | — |
| 26 | 8 spins return within δ = 0.01 after ~10¹¹⁸ ħ/J vs ~10¹⁵ for 8 classical oscillators (K1 #32) | SPECULATIVE (formula verified only for M ≤ 5) | formula evaluation |

## Literature (verification status)

- Atas, Bogomolny, Giraud, Roux, PRL 110, 084101 (2013), arXiv:1212.5611. Read Table I (⟨r̃⟩_GOE = 0.5307(1), Poisson 2ln2 − 1, surmise 4 − 2√3): **verified**.
- Porter & Thomas, "Fluctuations of nuclear reaction widths", Phys. Rev. 104, 483 (1956): bibliographic record **verified** (INSPIRE).
- Bocchieri & Loinger, "Quantum recurrence theorem", Phys. Rev. 107, 337 (1957): **verified** (record and abstract).
- Barbón & Rabinovici, "Long time scales and eternal black holes", Fortsch. Phys. 52, 642 (2004), arXiv:hep-th/0403268: the double-exponential sentence was **read** in the PDF (Fig. 2 caption).
- Berry & Klein, J. Mod. Opt. 43, 2139 (1996): **verified** (record).
- Robinett, Phys. Rep. 392, 1 (2004): **verified** (record).
- Averbukh & Perelman, Phys. Lett. A 139, 449 (1989): **cited by many; exact title to verify**.
- Bluhm & Kostelecký (superrevivals), PRA 51, 4767 (1995) (arXiv quant-ph/9508024): **verified** (abstract). PRA 50, R4445 (1994) is **as cited by others, to verify**.
- Pal & Huse, PRB 82, 174411 (2010): **verified** (h_c ≈ 3.5 ± 1.0 from the arXiv text).
- Srednicki, PRE 50, 888 (1994): **verified**. Rigol, Dunjko, Olshanii, Nature 452, 854 (2008): **verified**. Deutsch, PRA 43, 2046 (1991): **to verify** (not searched).
- Kac, Bull. AMS 53, 1002 (1947), and Anandan & Aharonov, PRL 65, 1697 (1990): as cited in K1/K4, **not re-checked here**.

## Open issues

1. Whether the chain's time-averaged meter tends to 1 or to a constant below 1 as N → ∞ (W = 1). This needs N ≥ 16 (D = 12870, Lanczos/Krylov) and more starts.
2. The approach of diagonal-ensemble local values to thermal ones is slower than D^{−1/2} here. Separating the 1/N ensemble differences from the fluctuations needs larger N and more realisations (only 4 at N = 14).
3. Large-deviation correction for few dominant levels (chain N = 6): only the exact Kac flux works there. A closed form is open.
4. The extended-Kac (near-return points) check was done for M = 4 and 6 only. M = 10 needs a finer T² search.
5. Novelty of claims 4, 6, 7, 10 and 16 was not checked against the revival/recurrence literature in depth.

## Files

**Scripts** (run from the project root; times on a loaded 4-core machine):
- `experiments/k6/sa3_revivals.py` (< 1 s)
- `experiments/k6/sa3_perturbed.py` (~25 s)
- `experiments/k6/sa3_kac_returns.py` (~3 min)
- `experiments/k6/sa3_chain.py` (~2 min) → writes `experiments/k6/sa3_chain_results.npz`
- `experiments/k6/sa3_chain_plots.py` (5 s; needs the npz)
- `experiments/k6/sa3_qreturns.py` (~4 min)

**Data:** `experiments/k6/sa3_revivals_table.csv`, `experiments/k6/sa3_perturbed.npz`, `experiments/k6/sa3_kac_returns.npz`, `experiments/k6/sa3_chain_results.npz`.

**Figures** (all looked at): `figures/k6/sa3_talbot.png`, `sa3_perturbed.png`, `sa3_kac_returns.png`, `sa3_records.png`, `sa3_porter_thomas.png`, `sa3_meter.png`, `sa3_thermal.png`, `sa3_qreturns.png`.

