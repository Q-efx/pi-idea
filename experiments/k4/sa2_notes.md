# K4.sa2: notes on H2 (energy circle vs the cos² law) and H3 (percent ↔ angle ↔ energy·time)

Subagent K4.sa2, 2026-11-30. All numbers come from the scripts below. Each script runs from the project root, single-threaded:

| script | what | runtime |
|---|---|---|
| `experiments/k4/sa2_lc_qubit.py` | LC ↔ qubit map; coherent-state fidelity; Fock-space check | 1 s |
| `experiments/k4/sa2_real_ml_constant.py` | real-orthogonality ML constant: analytic, LP, 127k random spectra, Nelder–Mead | ≈ 2 min |
| `experiments/k4/sa2_signals.py` | 13 synthetic waveforms vs the MT / ML-type bounds | 2 s |
| `experiments/k4/sa2_dictionary.py` | x % dictionary, α(F) two ways, qutip check, random and optimised d-level search; writes `sa2_dictionary.csv` | ≈ 1 min |

Figures (each one was looked at before it is cited here):

- `figures/k4/sa2_lc_qubit.png`
- `figures/k4/sa2_real_ml_constant.png`
- `figures/k4/sa2_signals_bounds.png`
- `figures/k4/sa2_signals_examples.png`
- `figures/k4/sa2_dictionary.png`

Status labels follow `research/00_PROGRAM.md` §3.

---

## H2.1: the LC circuit is a qubit, and ħ cancels

**Map.** These are E2's variables, with their units:

- X = q/√(2C): unit C/√F = √(C·V) = √J.
- Y = i·√(L/2): unit A·√H = √J.
- X² + Y² = E (J).

The equations of motion are dX/dt = ωY and dY/dt = −ωX, with ω = 1/√(LC) (1/√(H·F) = 1/s).

So the dimensionless unit vector v = (X, Y)/√E obeys

  iκ dv/dt = H v,  H = −κω σ_y,

for **any** constant κ with units of J·s. This gives:

- levels ∓κω
- splitting ΔE_split = 2κω
- in the start state "all energy in C", v₀ = (1, 0): ⟨H⟩ = 0, ΔH = κω, and ⟨H⟩ − E_min = κω
- survival |⟨v₀|v(t)⟩|² = cos²(ωt) = cos²(ΔE_split·t/2κ) = E_C/E

**What the two "levels" are.** The eigenvectors of σ_y are (1, ±i)/√2. The components of v along them are (X ∓ iY)/√(2E), the positive- and negative-frequency parts e^{∓iωt} of the real oscillation. A real oscillation is therefore *automatically* a two-level superposition with equal weights (½, ½). Those two components are exactly the states that saturate both quantum speed limits.

**What plays ħ, and what plays ΔE.**
- ħ plays no role: it cancels. The script uses κ = ħ (CODATA), κ = 1 J·s and κ = E/ω (the oscillator's own action J). All three give identical dynamics, t_MT and t_ML, to machine precision.
- The only physical quantity is ΔE_split/κ = 2ω = 628.3 rad/s, i.e. **100 Hz**. That is the Bohr frequency of the effective qubit, and it is exactly E2's 100 Hz lamp flicker.
- With κ = J = E/ω, the "energy spread" becomes ΔH = E. MT then reads E·t⊥ ≥ (π/2)·J, and E·(T/4) = (π/2)·J is an identity, because E·T = 2πJ (E2's phase-space area).
- So in the classical circuit the **action J plays ħ**, and the π here is just T = 2π/ω.

**Numbers** (VERIFIED, `sa2_lc_qubit.py`). Circuit: L = 1 H, C = 10.1321 µF, U₀ = 325 V, E = 0.535103 J, T/4 = 5 ms.

| check | result |
|---|---|
| max \|dv/dt − ω(Y, −X)\|/ω, finite differences on the leapfrog trajectory | 2.5e-8 |
| max \|qubit survival − E_C/E (leapfrog)\| | 2.9e-8 (leapfrog discretisation error at 20 000 steps/period) |
| max \|ψ(t) − (X, Y)/√E\| | 2.7e-8 |
| measured t⊥ (E_C = 0), exact and leapfrog | 5.000000 ms |
| MT bound πκ/(2ΔH) | 5.000000 ms |
| ML bound πκ/(2⟨H − E_min⟩) | 5.000000 ms |
| t⊥/t_MT | 1.000000: **the C→L transfer saturates MT and ML exactly** |

**Which π** (VERIFIED). At full transfer, t = T/4:

| angle | value | meaning |
|---|---|---|
| LC phase-space angle ωt | **π/2** (a quarter turn) | equals the Fubini–Study angle arccos\|⟨v₀\|v⟩\| for a real vector |
| Bloch angle between start and end state | **π** (antipodal) | |
| relative phase of the ±κω energy components | **π** | |
| energy-split angle 2ωt in E_C/E = (1 + cos 2ωt)/2 | **π** | |

So "100 % moved ⇔ π" is true for the Bloch angle, the relative phase and the split angle. In E2's own phase-space circle the same event is a quarter turn, π/2. See `figures/k4/sa2_lc_qubit.png`, panel 2.

Status: map and saturation VERIFIED. The algebra is ESTABLISHED: any linear oscillator is a two-mode rotation; Okuyama & Ohzeki 2018 and Shanahan et al. 2018 make the general point that speed limits exist for classical dynamics (see References).

## H2.2: the same circuit as a quantum coherent state

The state is |α⟩ with |α|² = n̄. Using E = ħω(n̄ + ½):

| quantity | formula | value |
|---|---|---|
| one quantum | ħω | 3.3130e-32 J |
| mean number of quanta | n̄ = E/(ħω) − ½ (dimensionless) | **1.6151e31** |
| energy spread | ΔE = ħω√n̄ | 1.3315e-16 J |
| MT time | π/(2ω√n̄) | **1.244e-18 s** |
| ML time | πħ/(2E) | 3.1e-34 s (irrelevant here; MT is the binding bound) |

The fidelity is F(t) = |⟨α|α(t)⟩|² = exp(−2n̄(1 − cos ωt)) = exp(−4n̄ sin²(ωt/2)), i.e. F = exp(−2n̄(1 − c)), where c = cos ωt is the classical overlap from H2.1.

**Fidelity check.** A Fock-space computation for n̄ = 1, 4, 25 and 100 reproduces the formula to ≤ 2e-14 and gives ΔE/(ħω√n̄) = 1.000000. VERIFIED.

**When the state is "different".** The MT-fidelity bound is ħ·arccos√F/ΔE.

| target F | reached at | MT-fidelity bound | ratio |
|---|---|---|---|
| 0.5 | 6.594e-19 s | 6.221e-19 s | 1.06 |
| 1e-2 | **1.700e-18 s** | 1.165e-18 s | 1.46 |
| 1e-6 | **2.944e-18 s** | 1.243e-18 s | 2.37 |
| 1e-12 | 4.163e-18 s | 1.244e-18 s | 3.35 |
| classical full transfer, T/4 = **5 ms** | F = 10^(−1.4e31) | | |

- The state is never exactly orthogonal: the minimum F over a cycle is exp(−4n̄) at T/2.
- (T/4)/t(F = 1e-2) = 2.9e15, which is of order √n̄ = 4.0e15.
- t·ω·√n̄ → √(ln 1/F) exactly: the decay is Gaussian.

**Meaning.**
- The quantum state becomes practically orthogonal once its phase-space point has moved by about one quantum cell (|α|·ωt ≈ 1). That takes a rotation of only ~1/√n̄ rad.
- The *classical* "100 % of the energy moved" is a statement about the expectation value of one macroscopic observable (E_C), and it takes a quarter turn.
- So "100 % change" is not one thing: it depends on what counts as different. The two candidate times differ by a factor 3e15. See `figures/k4/sa2_lc_qubit.png`, panel 3.

Status: VERIFIED. The coherent-state overlap formula itself is ESTABLISHED (Glauber).

## H2.3: a classical speed limit for signals

**Setup.** Take a real signal s(t) with one-sided power spectrum P(ω) ≥ 0, normalised to 1, on ω ≥ 0 (DC allowed). Its analytic signal gives

  C(τ) = ∫ P(ω) e^{iωτ} dω  (a characteristic function),  R(τ) = Re C(τ) = ⟨s, s(·+τ)⟩/⟨s, s⟩.

This is the quantum survival amplitude with E = ħω, so MT and ML are theorems about Fourier transforms of non-negative spectra. ħ only converts energy into frequency.

**The bounds:**
- **(a) MT, complex:** |C(τ)| = 0 needs τ ≥ π/(2σ_ω), where σ_ω is the RMS width of P. Fidelity version: |C| = c needs τ ≥ arccos(c)/σ_ω.
- **(b) MT, real:** the two-sided spectrum (P/2 at ±ω) is a symmetric distribution with mean 0 and characteristic function R. MT applied to it gives: R(τ) = 0 needs τ ≥ π/(2ω_rms), with ω_rms² = ⟨ω²⟩₊ (carrier included). The quantity τ·ω_rms is dimensionless.
- **(c) ML, complex**, with the ground at ω = 0: |C| = 0 needs τ ≥ π/(2⟨ω⟩₊). With the ground at the lowest line: τ ≥ π/(2(⟨ω⟩₊ − ω_min)).
- **(c′) ML-type, real orthogonality only (R = 0).** This is a linear programme in x = ωτ: minimise E[x] subject to E[cos x] = 0.
  - The optimum is a tangent line from the "free" DC point (0, 1) to the curve cos x. It touches at x* where (1 − cos x) = x sin x, i.e. **tan(x*/2) = x***, so x* = 2.3311223704 (0.742π).
  - Then cos x ≥ 1 − x/c_R for all x ≥ 0, with **c_R = x*/(1 − cos x*) = 1/sin x* = 1.3800501397**. So R(τ) = 0 requires ⟨ω⟩₊·τ ≥ 1.380, which is 0.8786 × π/2.
  - The bound is tight: a DC weight of 0.408 plus a single line at x* with weight 0.592.
  - **The session lead's prediction (≈ 1.38) is confirmed.**

**Checks of the 1.380 constant** (VERIFIED, `sa2_real_ml_constant.py`, `figures/k4/sa2_real_ml_constant.png`):

- **Global inequality.** min over x ∈ (0, 200] of cos x − (1 − x/c_R) = +1.7e-10, attained at x = x*.
- **LP on a grid** x ∈ [0, 30], dx = 1e-3:

  | problem | result | support |
  |---|---|---|
  | real ML (E[cos] = 0) | 1.380050 | {0, 2.331}, weights {0.408, 0.592} |
  | complex ML (+ E[sin] = 0) | 1.570796 = π/2 | |
  | real MT: min √E[x²] | π/2 | at x = π/2 |
  | complex MT: min std, scanning the mean | π/2 | |

- **Brute force.** 150 000 random K-line spectra (K = 2…6, DC included in half of them), scaled to ⟨ω⟩₊ = 1:
  - 127 429 reach R = 0. The minimum ⟨ω⟩τ₀ is **1.380050**, and **none** fall below c_R.
  - **59 % fall below π/2**, so the naive π/2 is *not* a bound for real signals.
  - Without a DC line: min 1.381956, and 52 % still fall below π/2. Lines near DC mimic DC.
  - Every spectrum satisfies ω_rms·τ₀ ≥ π/2 (min 1.570796).
  - Nelder–Mead refinement converges to 1.380050 with lines {0, 1.6892⟨ω⟩} and weights {0.408, 0.592}.
- **Complex case.** 400 000 random 3-line spectra solved exactly for C(τ = 1) = 0; 88 994 have valid weights. min σ·τ = 1.570797, min ⟨ω⟩·τ = 1.570819, min (⟨ω⟩ − ω_min)·τ = 1.570798. MT and both ML variants hold and are approached.

Status of c_R = 1.380: NEW-OBSERVATION (high confidence in the number; low confidence that it is new). A web search found no statement of it; the closest literature is the ML proof itself, which uses Re and Im together. It is probably known implicitly, because it is also the small-change limit of the Hörnedal–Sönnerborn α (see H3.4).

**Waveforms** (VERIFIED, `sa2_signals.py`). Periodic signals use an integer number of cycles (exact FFT lines, circular autocorrelation); transients are zero-padded (linear autocorrelation). Re C equals R to ≤ 8e-16 for every signal. Each bound column gives **measured / bound**: ≥ 1 means the bound holds, = 1 means it is tight.

| waveform | τ₀ (R = 0), ms | MT-real π/(2ω_rms) | ML-real 1.380/⟨ω⟩₊ | naive π/(2⟨ω⟩₊) | τ(\|C\| = ½), ms | MT-fidelity (π/3)/σ | ML-fidelity 0.728/⟨ω⟩₊ | τ(\|C\| = 0), ms | MT-complex π/(2σ) | ML-complex π/(2⟨ω⟩₊) |
|---|---|---|---|---|---|---|---|---|---|---|
| sine 50 Hz | 5 | **1.000** | 1.138 | **1.000** | never | — | — | never | — | — |
| mains 50 Hz + odd harmonics (THD 7 %) | 5 | 1.067 | 1.161 | 1.020 | never | — | — | never | — | — |
| sine 50 Hz on DC offset 0.587 | 7.42 | 1.142 | **1.000** | **0.879 ✗** | 6.864 | 1.012 | 1.754 | never | — | — |
| square wave 50 Hz (harmonics < 50 kHz) | 5 | 20.1 | 3.77 | 3.32 | never | — | — | never | — | — |
| full-wave rectified 50 Hz | never (min R = 0.64) | — | — | — | never | — | — | never | — | — |
| plucked string A2, 110 Hz, decaying | 2.092 | 1.142 | 1.207 | 1.060 | never | — | — | never | — | — |
| Gaussian pulse, baseband, σ = 1 ms | never (R > 0) | — | — | — | 2.963 | 1.208 | 2.294 | never | — | — |
| Gaussian RF pulse, 10 kHz, σ = 0.3 ms | 0.025 | 1.001 | 1.138 | 1.000 | 0.4995 | 1.124 | 43.1 | never | — | — |
| linear chirp 1–5 kHz, 50 ms | 0.08336 | 1.055 | 1.138 | 1.000 | 0.1722 | 1.046 | 4.46 | never | — | — |
| band-limited noise 0–4 kHz | 0.1252 | 1.152 | 1.137 | 0.999 | 0.1526 | 1.048 | 2.63 | never | — | — |
| telephone-band noise 0.3–3.4 kHz | 0.1354 | 1.111 | 1.137 | 0.999 | 0.1942 | 1.045 | 3.09 | never | — | — |
| AM radio-like, 10 kHz carrier, m = 0.5 | 0.025 | **1.000** | 1.138 | 1.000 | never | — | — | never | — | — |
| DSB-SC two-tone (10 kHz ± 500 Hz) | 0.025 | 1.001 | 1.138 | 1.000 | 0.3333 | **1.000** | 28.8 | 0.5 | **1.000** | 20.0 (1.000 with ground at ω_min) |

**Findings, waveform by waveform:**

- **Proven bounds hold for every waveform** (VERIFIED). This covers MT-real, ML-real (1.380), MT-fidelity, ML-fidelity (from H3) and MT-complex. See `figures/k4/sa2_signals_bounds.png`: every point lies on or above y = x except the naive one.
- **MT-real is tight for a pure tone** (sine, ratio 1.000). It is near-tight for narrowband signals: AM 1.0001, RF pulse 1.001, DSB 1.001, mains 1.07.
- **ML-real (1.380) is tight for the DC-biased sine.** This is the optimal spectrum, a realistic "AC on a DC offset" signal.
- **The naive π/(2⟨ω⟩₊) for R = 0 is not a theorem.** The DC-biased sine violates it (0.879), as do 59 % of random spectra.
  - It is met *exactly* by any single tone and by any flat (rectangular) band. Analytically, R = 2cos(ω̄τ)·sin(Bτ/2)/(Bτ), so R = 0 at ω̄τ = π/2. The chirp gives 1.0000.
  - The noise signals give 0.999 only because their realisation is finite (periodogram fluctuations).
- **MT-complex is exactly tight for the DSB-SC two-tone signal**, which is the classical copy of the 50/50 qubit. ML-complex is then loose (20×) with the ground at DC, and tight with the ground at the lower line.
  - No other waveform reaches |C| = 0 exactly. That is generic: it needs Re C and Im C to vanish together. Gaussian tails and noise only get small, not zero.
- **MT-fidelity at |C| = ½ (a 75 % change) is near-tight (1.00–1.21) for every waveform that gets there.** ML-fidelity is loose for narrowband signals (large ⟨ω⟩₊).
- **Signals that never become orthogonal:** non-negative signals (rectified sine, baseband Gaussian), because R > 0 identically.
- **Square wave:** R = 0 at T/4, exactly like the sine. But ω_rms grows like √N_harmonics, so MT-real is loose by 20× here and diverges for an ideal square wave. Bounds built from spectral moments can be arbitrarily loose.
- **Mains:** any half-wave-symmetric signal (odd harmonics only) has τ₀ = T/4 *exactly*, whatever its harmonic content, because cos(nπ/2) = 0 for every odd n.

## H3.4: percent ↔ angle ↔ energy·time

**Definitions.**
- "x % change" ≡ 1 − F, with F = |⟨ψ₀|ψ_t⟩|².
- Bloch angle θ = 2·arccos√(1 − x). Equivalently **x = sin²(θ/2) = (1 − cos θ)/2**.
- Fubini–Study angle = θ/2 = arccos√F.

**Dimensions.** Every entry in the table below is (energy × time)/ħ, a pure number; θ is dimensionless.

**MT for arbitrary fidelity.** ΔE·t ≥ ħ·arccos√F = ħθ/2.
- Mandelstam & Tamm 1945 for F = 0; extended to arbitrary F by Bhattacharyya 1983 and in geometric form by Anandan & Aharonov 1990.
- Hörnedal & Sönnerborn 2023 state it as their Eq. (2).
- Tight for the equal-weight two-level state. Status: ESTABLISHED; VERIFIED here.

**ML for arbitrary fidelity.** ⟨E − E₀⟩·t ≥ ħ·α(F).
- Giovannetti, Lloyd & Maccone 2003 obtained α numerically; Hörnedal & Sönnerborn 2023 derived it analytically.
- Form 1 (two-level): α(F) = min over two-level states (weights 1 − p and p, φ = E₁t/ħ) of p·φ, subject to 4p(1 − p)·sin²(φ/2) = 1 − F.
- Form 2: **Hörnedal & Sönnerborn 2023, Eq. (5):** α(δ) = min over z² ≤ δ of (1 + z)/2 · arccos((2δ − 1 − z²)/(1 − z²)). The two forms are identical with p = (1 + z)/2. HS footnote 4: GLM's α is (2/π) × this α.

**Checks** (VERIFIED, `sa2_dictionary.py`, `figures/k4/sa2_dictionary.png`):

- **Two forms agree.** My φ-minimisation and HS Eq. (5) agree to ≤ 6e-15 at all ten x values.
- **Small-change limit.** α(1 − x)/x → 0.690045 at x = 1e-4. The predicted value is **c_R/2 = 0.690025**, with φ* → 2.3311 = x*.
  - Same linear programme as the real-signal problem: for small p, 1 − F ≈ 2(1 − Re⟨ψ₀|ψ_t⟩).
  - So the 1.380 constant of H2.3 *is* the small-change ML slope. NEW-OBSERVATION (connection; probably implicit in HS).
  - For comparison, MT at small x is ΔE·t ≥ ħ√x (ratio to √x: 1.000017).
- **Exact evolution.** The optimal two-level states were evolved with qutip `sesolve` (resource = 1 eV), and the first time F = 1 − x was compared with the prediction. Worst relative deviation 1e-14 for x < 100 %; at 100 %, F reaches 5e-25 at the predicted time.
- **Random d-level states.** E₀ = 0 occupied, energies U(0, 1), Dirichlet weights; d = 2, 3, 4, 6, 8; 20 000 states; targets x = 10, 50, 90, 99 %. Between 8 926 and 18 937 states reach each target.
  - min ⟨E⟩t/α = 1.0000036, 1.00000045, 1.00000027, 1.00000018.
  - min ΔE·t/(ħ·arccos√F) = 1.00000000. MT is tight to leading order for *any* state at small x, since F ≈ 1 − (ΔE·t/ħ)².
  - Nothing beats either bound.
- **Optimised d-level states.** Nelder–Mead over d = 3, 5, 8, with 6 random starts plus 2 near-optimal starts per case. The minimum ratio is 1.00000000 (worst case 1.00000026) for both bounds at all four targets. Nothing beats either bound.

## H3.5: the dictionary

Full precision is in `experiments/k4/sa2_dictionary.csv`. That file also lists the GLM-normalised α·2/π and the optimal ML state (p*, φ*). "MT time @ 1 eV" means ΔE = 1 eV; "ML time @ 1 eV" means ⟨E − E₀⟩ = 1 eV.

| change x | Bloch θ (rad) | θ (deg) | θ/π | FS angle θ/2 | min ΔE·t (ħ) | min ΔE·t (h) | min ⟨E−E₀⟩·t (ħ) | min ⟨E−E₀⟩·t (h) | MT time @ 1 eV | ML time @ 1 eV | MT time @ 1 J | ML time @ 1 J |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 % | 0.2003 | 11.48° | 0.0638 | 0.1002 | 0.1002 | 0.0159 | 0.0069 | 0.0011 | 6.59e-17 s | 4.56e-18 s | 1.06e-35 s | 7.30e-37 s |
| 2 % | 0.2838 | 16.26° | 0.0903 | 0.1419 | 0.1419 | 0.0226 | 0.0139 | 0.0022 | 9.34e-17 s | 9.14e-18 s | 1.50e-35 s | 1.46e-36 s |
| 10 % | 0.6435 | 36.87° | 0.2048 | 0.3218 | 0.3218 | 0.0512 | 0.0712 | 0.0113 | 2.12e-16 s | 4.68e-17 s | 3.39e-35 s | 7.50e-36 s |
| 25 % | 1.0472 | 60.00° | 1/3 | 0.5236 | 0.5236 | 0.0833 | 0.1873 | 0.0298 | 3.45e-16 s | 1.23e-16 s | 5.52e-35 s | 1.97e-35 s |
| 50 % | 1.5708 | 90.00° | 1/2 | 0.7854 | 0.7854 | 0.1250 | 0.4163 | 0.0662 | 5.17e-16 s | 2.74e-16 s | 8.28e-35 s | 4.39e-35 s |
| 75 % | 2.0944 | 120.00° | 2/3 | 1.0472 | 1.0472 | 0.1667 | 0.7280 | 0.1159 | 6.89e-16 s | 4.79e-16 s | 1.10e-34 s | 7.68e-35 s |
| 90 % | 2.4981 | 143.13° | 0.7952 | 1.2490 | 1.2490 | 0.1988 | 1.0203 | 0.1624 | 8.22e-16 s | 6.72e-16 s | 1.32e-34 s | 1.08e-34 s |
| 98 % | 2.8578 | 163.74° | 0.9097 | 1.4289 | 1.4289 | 0.2274 | 1.3158 | 0.2094 | 9.41e-16 s | 8.66e-16 s | 1.51e-34 s | 1.39e-34 s |
| 99 % | 2.9413 | 168.52° | 0.9362 | 1.4706 | 1.4706 | 0.2341 | 1.3889 | 0.2210 | 9.68e-16 s | 9.14e-16 s | 1.55e-34 s | 1.46e-34 s |
| 100 % | **π** | 180° | **1** | π/2 | **π/2** | **1/4** | **π/2** | **1/4** | 1.034e-15 s | 1.034e-15 s | 1.66e-34 s | 1.66e-34 s |

How to read the table:

- Percent is **not linear** in angle. 25 / 50 / 75 / 100 % sit at exactly π/3, π/2, 2π/3 and π, but 1 % is already 0.064π (11.5°) and 99 % is 0.936π.
- The last 1 % (99 → 100 %) costs 6.4 % of the MT price (0.100ħ of 1.571ħ) and 11.6 % of the ML price (0.182ħ).
- For a small change, MT costs ħ√x but ML costs only 0.69·ħ·x.
- At 1 eV of spread, a complete change takes ≈ 1 fs. At 1 J it takes 1.66e-34 s.

## H3.6: verdict. Is this the honest version of "π represents 100 %"?

**Where the idea is right.** There is a genuine, tight, experimentally relevant law:
- *a complete (100 %) change costs at least ΔE·t = πħ/2, and also ⟨E − E₀⟩·t = πħ/2.*
- On the Bloch sphere the "100 % different" state sits at angle π. The percent ↔ angle dictionary is exact: x = sin²(θ/2), and 100 % ⇔ θ = π.
- E2's LC circuit is a *classical* system that saturates this law exactly: the energy moves 100 % from C to L when the relative phase of its ±ω components reaches π, at T/4.
- The same bound governs every wave and signal, through Fourier analysis.

(ESTABLISHED: MT 1945, ML 1998, Bhattacharyya 1983, HS 2023. VERIFIED: every number here.)

**What the π really is.**
- It is an *angle*: the relative phase π between two energy components, i.e. half a turn of the beat (Bohr) frequency, which produces complete destructive interference.
- πħ/2 = h/4: written with h, the law is ΔE·t ≥ h/4 and **no π appears**. Equivalently, t⊥ = (½ Bohr period) for an equal two-level state.
- So π enters because angles are measured in radians and ħ = h/2π. The invariant content is "**half a turn of a relative phase**", not the number 3.14159…
- This matches E2: the energy split repeats every π, the same half-turn.

**Where the idea needs correcting:**
1. **π measures the change, not the energy.**
   - The energy in the law is the *spread* ΔE or the mean *above the ground state*, not the total energy content.
   - An energy eigenstate can hold 100 % of the energy and change 0 % forever.
   - The cube's "100 % energy" and the "100 % change" are different 100 %s.
2. **Which π depends on the picture.**
   - In E2's own phase-space circle, full transfer is a quarter turn, π/2 (also the Hilbert-space Fubini–Study angle).
   - It is π only on the Bloch sphere, for the relative phase, and for the energy-split angle.
3. **"100 % different" depends on what is compared.**
   - The LC circuit's quantum state is practically orthogonal after ~1.7e-18 s (F = 1 %).
   - Its energy split is 100 % moved only after 5 ms, 3e15 times later.
   - The speed limit gives a *minimum*, not *the* time.
4. **The constant depends on the notion of orthogonality.**
   - Complex (quantum) orthogonality: π/2.
   - Real-signal orthogonality with the mean frequency: 1.380 (from tan(x/2) = x). The "π/2" is not universal.
5. **"Endless time."**
   - The phase winds on forever, and a two-level system returns (100 % → 0 % → 100 %).
   - A coherent state never becomes exactly orthogonal (min F = e^{−4n̄}). Generic many-level states never reach F = 0 either.
   - So "100 %" is a special point that only symmetric, two-component states hit exactly.

Net: "π = 100 %" is right as **"a 100 % change = a half-turn (π) of a relative phase, and it costs at least h/4 of energy × time"** (NEW-OBSERVATION as a formulation of the user's idea; the physics is ESTABLISHED). It is not right as "π = 100 % of the energy" (REFUTED by the energy-eigenstate counterexample), and not as a linear percent scale.

---

## Claims ledger (sa2)

| # | claim | status | evidence |
|---|---|---|---|
| 1 | LC ↔ qubit: H = −κωσ_y, splitting 2κω, ΔH = κω; κ (ħ) cancels; splitting/κ = 2ω = E2's 100 Hz | VERIFIED (algebra ESTABLISHED) | sa2_lc_qubit.py; deviation 2.9e-8 (leapfrog) |
| 2 | C→L transfer at T/4 saturates MT and ML exactly (ratio 1.000000) | VERIFIED | sa2_lc_qubit.py |
| 3 | The two "levels" are the ±ω components of the real oscillation, with weights ½, ½ | VERIFIED | eigen-decomposition, weights [0.5, 0.5] |
| 4 | With κ = J = E/ω, E·t⊥ = (π/2)·J, an identity from E·T = 2πJ | VERIFIED (trivial) | sa2_lc_qubit.py |
| 5 | Which π: phase-space angle π/2 = FS angle; Bloch angle = relative phase = split angle = π | VERIFIED | sa2_lc_qubit.py, fig panel 2 |
| 6 | Coherent state: n̄ = 1.615e31, t_MT = 1.244e-18 s, F = 1e-2 at 1.70e-18 s, F = 1e-6 at 2.94e-18 s, vs T/4 = 5 ms | VERIFIED | sa2_lc_qubit.py (+ Fock check ≤ 2e-14) |
| 7 | Survival amplitude = characteristic function, so MT and ML are Fourier statements about non-negative spectra; classical signals obey them | ESTABLISHED (cf. Okuyama–Ohzeki 2018, Shanahan et al. 2018); VERIFIED on 13 waveforms | sa2_signals.py |
| 8 | Real orthogonality: ⟨ω⟩₊τ₀ ≥ c_R = 1/sin x* = 1.380050, tan(x*/2) = x*; tight (DC 0.408 + line 0.592) | VERIFIED (analytic + LP + 127k random + NM); NEW-OBSERVATION (not found in the literature) | sa2_real_ml_constant.py |
| 9 | The naive π/(2⟨ω⟩₊) is not a bound for real signals (DC-biased sine 0.879; 59 % of random spectra) but is exact for single tones and flat bands | VERIFIED | sa2_signals.py, sa2_real_ml_constant.py |
| 10 | MT-real π/(2ω_rms) holds for all waveforms, tight for a pure tone, ≤ 1.07 for narrowband | VERIFIED | sa2_signals.py |
| 11 | DSB-SC two-tone saturates MT-complex (1.000); |C| = 0 is non-generic otherwise | VERIFIED | sa2_signals.py |
| 12 | Odd-harmonic (half-wave-symmetric) signals have τ₀ = T/4 exactly | VERIFIED (+ one-line proof) | mains, square |
| 13 | Non-negative signals never reach R = 0 | VERIFIED (trivial) | rectified, Gaussian |
| 14 | Percent ↔ angle: x = sin²(θ/2); 25/50/75/100 % ↔ π/3, π/2, 2π/3, π | ESTABLISHED; VERIFIED | sa2_dictionary.py |
| 15 | MT for fidelity: ΔE·t ≥ ħ·arccos√F, tight (equal two-level) | ESTABLISHED (Bhattacharyya 1983; HS 2023 Eq. 2); VERIFIED | qutip, random and optimised d ≤ 8 |
| 16 | ML for fidelity: ⟨E−E₀⟩·t ≥ ħα(F); my two-level minimisation = HS Eq. 5 to 6e-15; nothing in d ≤ 8 beats it | ESTABLISHED (HS 2023; GLM 2003 numerically); VERIFIED | sa2_dictionary.py |
| 17 | Small-change ML slope α ≈ (c_R/2)·x = 0.690·x, the same tan(φ/2) = φ constant as real-signal orthogonality | NEW-OBSERVATION (connection; medium–high confidence that it is implicit in HS) | sa2_dictionary.py (0.690045 vs 0.690025) |
| 18 | πħ/2 = h/4: with h there is no π; π = half a turn of a relative phase | ESTABLISHED (arithmetic) | — |
| 19 | "π = 100 % of the energy" | REFUTED (energy eigenstate: 100 % of the energy, 0 % change) | — |

## References (checked by web search on 2026-11-30)

- **L. Mandelstam, I. Tamm**, J. Phys. USSR 9, 249 (1945). Confirmed via secondary citations (arXiv:1207.2208, arXiv:1003.4870); the original was not seen.
- **N. Margolus, L. B. Levitin**, "The maximum speed of dynamical evolution", Physica D 120, 188–195 (1998); arXiv:quant-ph/9710043. Confirmed.
- **K. Bhattacharyya**, "Quantum decay and the Mandelstam–Tamm energy inequality", J. Phys. A 16, 2993 (1983). Confirmed via bibliographies only (abstract not seen).
- **J. Anandan, Y. Aharonov**, PRL 65, 1697 (1990). **To verify** (not searched).
- **V. Giovannetti, S. Lloyd, L. Maccone**, "Quantum limits to dynamical evolution", Phys. Rev. A 67, 052109 (2003); arXiv:quant-ph/0210197. Confirmed (arXiv record).
- **N. Hörnedal, O. Sönnerborn**, "Margolus–Levitin quantum speed limit for an arbitrary fidelity", Phys. Rev. Research 5, 043234 (2023); arXiv:2301.10063. Confirmed. Eq. (2) (MT for fidelity δ) and Eq. (5) (α(δ)) were read from the arXiv HTML. The relation α_GLM = (2/π)·α_HS is from their footnote 4.
- **M. Okuyama, M. Ohzeki**, "Quantum speed limit is not quantum", PRL 120, 070402 (2018); arXiv:1710.03498. Confirmed.
- **B. Shanahan, A. Chenu, N. Margolus, A. del Campo**, "Quantum speed limits across the quantum-to-classical transition", PRL 120, 070401 (2018); arXiv:1710.07335. Confirmed.
- Glauber coherent-state overlap |⟨α|β⟩|² = e^{−|α−β|²}: textbook (ESTABLISHED).

## Open points

- Whether the 1.380 constant (real orthogonality) has a name in signal-processing or characteristic-function literature: not found; "to verify".
- Real-signal fidelity bounds (Re C = c instead of 0) were not derived. Same LP: minimise E[x] subject to E[cos x] = c.
