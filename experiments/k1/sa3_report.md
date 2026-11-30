# K1.sa3 report: FPUT return vs equalise (H3, H6b)

Fixed-end FPUT chain, N moving particles, symplectic 4th-order Yoshida integrator (`experiments/k1/fput.py`).
Shares e_k = E_k/ΣE_k of the harmonic mode energies. ξ = e^S/N, PR/N = 1/(NΣe_k²).
All scripts run from the project root with `OMP_NUM_THREADS=1 … .venv/bin/python experiments/k1/<script>`.
They are deterministic and seeded.

## Plain-language summary
- **Low energy: the chain comes back.** Put all the energy into the slowest wave of a 32-bead chain, and after 153 swings 98.1 % of it has returned to that wave. The "98 %" is a coincidence of the historic parameters; other settings give 93–99 %. The returns themselves pulse with a slower beat of about 23 returns.
- **Higher energy: the chain equalises, in two senses.**
  - At any single instant the energy is never evenly spread. It is randomly split, with a fixed typical evenness ξ ≈ 2/3 (exactly the "uniform on the simplex" prediction).
  - Averaged over time, the split heads to 100 % with no 98 % stop. The gap shrinks like 1/(averaging time).
- **In between, finite run time hides the answer.** At ε = 1e-3 (α) the chain takes about 1e8 time units to get going. At ε = 0.01 (β) nothing changes over 5e7. We cannot tell "never" from "not yet".
- **An exact return of a chaotic chain is possible in principle, but absurdly slow.** It would take about 1e52 swings just for the energy split, against about 1e29 swings in the age of the universe.

## (a) Return: the historic FPU recurrence (`sa3_recurrence.py`)
Set-up: α-FPUT, N = 32, α = 1/4, q_j = sin(jπ/33), p = 0. Parameters from the appendix code of Dauxois, Peyrard & Ruffo.
This gives E = 0.0747 and ε = 2.3e-3; the α = 1 equivalent is α²ε = 1.5e-4. T_1 = 2π/ω_1 = 66.03.
- **VERIFIED.** The mode-1 share returns to **98.10 % at T_R = 153.4 T_1** (figures/k1/sa3_recurrence.png).
  - Before the return, the mode-1 share drops to 8.6 %.
  - Halving dt (0.1 → 0.05) gives the same values: peak times differ by ≤ 0.5 T_1 and peak values by ≤ 1.7e-3 over 60 recurrences.
  - Relative energy error: 2.7e-7 (dt = 0.1) and 1.7e-8 (dt = 0.05).
- **ESTABLISHED + VERIFIED (scaling).** Toda's estimate T_R ≈ 0.38·N^{3/2}/√(aα)·T_1 (DPR eq. 5) holds for 9 runs with N = 16, 32, 64 and a = 0.5, 1, 2.
  - Measured/Toda = 1.10–1.23, so the scaling holds but the prefactor is about 0.42–0.47.
  - Zabusky's prefactor 0.31, as quoted by DPR, is 29 % low for the historic run. Whether a and T_1 are defined the same way in the original papers is "to verify".
- **VERIFIED (super-recurrence).** The heights of the recurrence peaks beat with a period of about 3500 T_1 ≈ 23 T_R (figures/k1/sa3_superrecurrence.png).
  - The best later return is 98.54 % at 3625 T_1, only slightly above the first return. Later super-peaks decay: about 97, 95, 91, 88 % up to 2e4 T_1, the lowest single peak being 50.6 %.
  - DPR say the super-recurrence restores the initial state "with a much higher accuracy". That is not the case for these parameters. Tuck & Menzel 1972 has not been read (to verify).
- **REFUTED as universal.** The closest return depends on the parameters: 92.9–99.0 % across the 9 runs. The "98 %" of the historic run is a coincidence of a = 1, N = 32 and α = 1/4.

## (b) Equalise (`sa3_equip_scan.py alpha|beta`, `sa3_thermal.py`, `sa3_long.py`, `sa3_dtcheck.py`)
Set-up:
- α runs use α = 1 (α-FPUT at (α, ε) ≡ α = 1 at α²ε). β runs use β = 1 (≡ β = 1 at βε).
- The other modes are seeded with an energy fraction 1e-8 at random phases. See also the parity check below.
- t_max = 1e7 (1.5e5 T_1 at N = 32); t_max = 1e6 for β with ε ≥ 0.3, which equalises by 3e3.
- All relative energy errors are ≤ 4.7e-4. α runs: no bond crossed the cubic barrier r = −1. The exception is α, N = 64, ε = 1e-2 (min r = −1.02); that point is dropped.

Map: ξ of the late-window time average [t_max/2, t_max]:

| α = 1 | ε = 1e-4 | 2e-4 | 5e-4 | 1e-3 | 2e-3 | 5e-3 | 1e-2 |
|---|---|---|---|---|---|---|---|
| N = 16 | | | | 0.24 | 0.29 | 0.95 | 1.00 |
| N = 32 | 0.14 | 0.17 | 0.22 | 0.29 | 0.87 | 0.99 | 1.00 |
| N = 64 | | | | 0.67 | 0.97 | 1.00 | (escaped) |

| β = 1 | ε = 3e-3 | 1e-2 | 2e-2 | 3e-2 | 0.1 | 0.3 | 1 |
|---|---|---|---|---|---|---|---|
| N = 16 | | 0.07 | | 0.99 | 0.99 | 1.00 | |
| N = 32 | 0.05 | 0.08 | 0.99 | 1.00 | 1.00 | 1.00 | 1.00 |
| N = 64 | | 0.99 | | 1.00 | 1.00 | 1.00 | |

- **VERIFIED.** Within t_max, equalisation switches on sharply in ε, and larger N equalises at lower ε. Example: β, ε = 0.01 gives 0.07 / 0.08 / 0.99 for N = 16 / 32 / 64. A literature reference for the N dependence: to verify.
  - Figures: figures/k1/sa3_map_alpha.png, figures/k1/sa3_map_beta.png, figures/k1/sa3_xi_time_alpha.png, figures/k1/sa3_xi_time_beta.png.
- **t_eq** (cumulative ξ ≥ 0.9), N = 32:
  - α: 1.2e5 (ε = 1e-2), 1.1e6 (5e-3), > 1e7 (≤ 2e-3).
  - β: 2.5e3 (ε = 1), 3.3e3 (0.3), 9.6e3 (0.1), 1.9e5 (0.03), 1.2e6 (0.02), > 1e7 (≤ 0.01).
  - Local slopes d ln t_eq/d ln ε steepen as ε falls:
    - β, N = 32: −0.2 (ε 0.3–1), −1.0 (0.1–0.3), −2.5 (0.03–0.1), −4.5 (0.02–0.03), < −3.1 (0.01–0.02).
    - β, N = 64: −0.7, −1.6, −3.2. β, N = 16: −2.4, −3.8.
    - α, N = 32: −3.3 (5e-3–1e-2), < −2.4 below. α, N = 64: −2.1 (2e-3–5e-3).
  - **No single power law fits our range.** Literature: Onorato et al. 2015 (PNAS 112, 4208) find numerically t_eq ∝ ϵ^{-8}, with ϵ ∝ α·(energy)^{1/2}, i.e. ∝ (α²E)^{-4}. That holds for periodic boundaries with random-phase ensembles, a different set-up from ours. It is not tested here.
  - Lvov & Onorato 2018 (PRL 120, 144301) report two different β scalings (exponents: to verify).
- **"Never" or "not yet".** Extended runs (`sa3_long.py`):
  - **VERIFIED (α, ε = 1e-3, N = 32, to t = 1e8).** The cumulative ξ goes 0.28 (1e7) → 0.34 (3e7) → 0.55 (1e8). It is slowly equalising, so this is "not yet": t_eq > 1e8. Relative energy error 5.6e-4 at dt = 0.2.
  - **VERIFIED (β, ε = 0.01, N = 32, to t = 5e7).** The time-averaged shares stay frozen at (0.658, 0.262, 0.061) in three modes, with ξ = 0.076 unchanged from 1e5 to 5e7. Relative energy error 5.4e-7.
  - No drift is visible over 2.7 decades. On these times this is "return" (quasi-periodic).
  - Whether equalisation happens much later cannot be decided with a finite t_max (SPECULATIVE either way). Below about ε = 5e-4 (α) and 0.01 (β), "never" and "not yet" cannot be told apart here.
- **VERIFIED (P4).** Instantaneous ξ, thermalised, 8000 snapshots 200 apart; Dirichlet Monte-Carlo values in brackets:
  - β, ε = 0.1: N = 16: 0.6806 ± 0.0022 (0.6810); N = 32: 0.6681 ± 0.0015 (0.6681; with dt/2: 0.6653 ± 0.0016); N = 64: 0.6600 ± 0.0007 (0.6617).
  - α, ε = 0.01, N = 32: 0.6635 ± 0.0029.
  - PR/N at N = 32: 0.5275 ± 0.0018 (Dirichlet 0.5274).
  - So the snapshot measure does stop at a fixed value, ≈ 2/3, which is not 98 %.
- **NEW-OBSERVATION (moderate confidence that it is not stated elsewhere in this form).** At strong nonlinearity, the snapshot ξ sits below the Dirichlet value.
  - Cause: E_k = P_k²/2 + ω_k²Q_k²/2 has unequal kinetic and potential means (s² = ⟨ω_k²Q_k²⟩ < T = ⟨P_k²⟩).
  - "Two-gamma" model, K ~ Γ(½, T) and U ~ Γ(½, s²), with s²/T as measured:
    - β, ε = 1 (s²/T = 0.45): measured 0.6470 ± 0.0008, model 0.6481.
    - β, ε = 0.3 (s²/T = 0.65): measured 0.6627 ± 0.0008, model 0.6622.
- **VERIFIED (Boltzmann).** N·e_k over modes and times follows Beta(1, N−1) ≈ e^{−x} (figures/k1/sa3_dirichlet.png).
  - P(N·e > 3) = 0.0444 / 0.0474 / 0.0492 for N = 16 / 32 / 64. Beta gives 0.0444 / 0.0473 / 0.0486, and e^{−3} = 0.0498.
- **VERIFIED (no 98 % plateau).** For averaging windows W much longer than the memory time, 1 − ξ(energies averaged over W) ∝ 1/W (figures/k1/sa3_window.png).
  - At W = 1e5: 0.0012 for β, ε = 1 (slope −1.00); 0.0037 for β, ε = 0.1 (slope −0.84); 0.026 for α, ε = 0.01 (slope −0.44, long memory).
  - "98 %" is just one window length: W ≈ 1.6e3 for β, ε = 1, and > 1e5 for α, ε = 0.01.
- **VERIFIED (parity, β).** β-FPUT, ε = 0.1, N = 32 (figures/k1/sa3_parity_beta.png).
  - Without a seed, the even-mode share grows from round-off (1e-27) to 0.5 by t ≈ 3e3: the odd manifold is unstable.
  - With a 1e-8 seed it gets there by t ≈ 1e3. The final state is the same (cumulative ξ = 0.999).
- dt-halving (`sa3_dtcheck.py`): Conclusions are unchanged when dt is halved:
  - α, ε = 1e-3 (dt 0.2 / 0.1): ξ_late 0.288 / 0.306.
  - α, ε = 5e-3 (0.1 / 0.05): ξ_late 0.989 / 0.994; t_eq 1.13e6 / 1.04e6.
  - β, ε = 0.03 (0.1 / 0.05): ξ_late 0.997 / 0.997; t_eq 1.9e5 / 2.5e5.
  - β, ε = 1 (0.05 / 0.025): ξ_late 0.998 / 0.998; t_eq 2.5e3 / 1.8e3.
  - Relative energy errors drop from ≤ 1.3e-4 to ≤ 9.5e-6. In chaotic runs t_eq changes by up to 1.45×, which is single-trajectory noise.

## (c) H6b: exact return of the chaotic state (`sa3_kac.py`)
- **ESTABLISHED.** Kac's lemma: mean return time = τ/μ(A). Source: M. Kac, Bull. Amer. Math. Soc. 53, 1002–1010 (1947).
  - For a flow: mean time between entries = (mean sojourn time)/μ.
  - For Dirichlet shares, μ(e_1 ≥ 1−δ) = δ^{N−1} exactly.
- **VERIFIED (N = 8, β, ε = 0.3, t = 2e7).** The time fraction with e_1 ≥ 1−δ is δ^7 × (0.99, 1.00, 1.02, 1.04, 1.07, 1.14, 1.29) for δ = 0.8 … 0.25 (figures/k1/sa3_kac.png).
  - Mean sojourn time: 2.5–7 time units. Mean return time: 36 → 3.1e4 time units.
- **SPECULATIVE (order-of-magnitude extrapolation), N = 32.**
  - Shares back to ≥ 98 % in mode 1: μ = 0.02^31 = 2e-53, so T_ret ~ 1e52 T_1 (with τ ~ 10).
  - Full phase-space return (shares and phases, 2N−1 = 63 dimensions within 2 %): μ ~ 1e-107, so T_ret ~ 1e106 T_1.
  - Age of the universe (13.8 Gyr): about 2e29 T_1 for an atomic chain (√(m/κ) ~ 3e-14 s, an assumption) and about 4e19 T_1 for a string with T_1 = 10 ms.
- **Interpretation.** The 153-T_1 return in (a) is not a Poincaré recurrence of a chaotic state. At low ε the motion is near-integrable (KdV/Toda picture, DPR), so only a few effective degrees of freedom have to line up. Once the chain is chaotic, a return is possible in principle but takes more than 1e20 ages of the universe.

## (d) API: `experiments/k1/fput.py`
- `run_fput(N, alpha, beta, energy, mode=1, t_max, dt, n_samples, seed=0, noise=0.0, amp=None, state0=None, full=False)` → `(t, Ek, rel_err)`, plus an `info` dict if `full=True`.
  - `energy` is the exact total nonlinear H, with the mode displaced and p = 0.
  - `noise` is the energy fraction spread over the other modes.
  - `amp` gives the historic q_j = amp·sin(jkπ/(N+1)).
  - `state0` continues a run.
- `run_fput_log(...)` → `(t, Ek, wts, rel_err, info)`, with log-spaced chunks.
- `group_shares(Ek, groups)` takes 1-based modes and returns an array of shape (n, len(groups)).
- Also: `shares`, `xi`, `pr`, `running_mean`, `weighted_running_mean`, `dirichlet_xi`, `omegas`, `T1`, `mode_matrix`.
- Speed: about 0.1 µs per step at N = 32. A call with t_max = 2e4 takes 0.02–0.1 s, plus about 1 s for JIT compilation.
- Suggested sphere figure, groups `[[1],[2,3],list(range(4,33))]`, N = 32, 4001 samples:
  - **Low ε (return):** `run_fput(32, 0.25, 0, amp=1.0, t_max=1.1e4, dt=0.1, n_samples=4001)`. This covers about 165 T_1, one full loop. The path goes from (1,0,0) out to g2 up to 0.88 and g3 up to 0.51, then back to (0.981, 0.014, 0.005) at T_R.
  - **High ε (equalise):** `run_fput(32, 0, 1.0, energy=0.3*32, t_max=2e4, dt=0.05, n_samples=4001, noise=1e-8)`. This equalises by about 3e3. The late shares are (0.040, 0.066, 0.89) ± (0.035, 0.041, 0.05).
  - Mark the equalised target a* = (√(1/32), √(2/32), √(29/32)) = (0.18, 0.25, 0.95).
  - With these unequal groups the equalised point is not the symmetric centre of the sphere. Equal-size groups would centre it, but the low-ε run would then sit still at one vertex.

## Caveats
- Single deterministic initial condition per point, with no ensemble. In the chaotic regime t_eq varies by an O(1) factor with dt and seed.
- t_eq depends on the 0.9 criterion. The scan's late-window snapshot ξ uses only about 200 samples (±0.01); use the `sa3_thermal.py` values for P4.
- With fixed ends, the chain is equivalent to a periodic chain of 2(N+1) particles restricted to odd states, so literature exponents for periodic random-phase set-ups do not transfer directly.
- Run times: each `sa3_equip_scan.py` run uses about 2 min of CPU. Under machine load 6–10 that became 3.5–5.2 min of wall time. All other scripts take under 3.5 min of wall time.


## References (exactly as found by web search; "to verify" where not read)
- T. Dauxois, M. Peyrard, S. Ruffo, "The Fermi-Pasta-Ulam 'numerical experiment': history and pedagogical perspectives", arXiv:nlin/0501053.
  - Written for an Eur. J. Phys. issue; volume and pages to verify.
  - Used here: the appendix code (N = 32, α = 0.25, a = 1, q_j = a·sin(πj/(N+1))), eq. (5) (Toda's T_R), the Zabusky prefactor 0.31, and the remark on super-recurrence.
- E. Fermi, J. Pasta, S. Ulam, "Studies of Nonlinear Problems I", Los Alamos report LA-1940 (May 1955); computations by M. Tsingou. Not read.
- J. L. Tuck, M. T. Menzel, "The superperiod of the nonlinear weighted string (FPU) problem", Adv. Math. 9, 399 (1972). Only as cited by secondary sources; not read.
- M. Onorato, L. Vozella, D. Proment, Y. V. Lvov, "Route to thermalization in the α-Fermi–Pasta–Ulam system", PNAS 112, 4208 (2015), arXiv:1402.1603. Periodic boundaries, random phases, t_eq ∝ ϵ^-8 with ϵ ∝ α·(energy)^1/2.
- Y. V. Lvov, M. Onorato, "Double scaling in the relaxation time in the β-FPUT model", PRL 120, 144301 (2018), arXiv:1802.07686. Exponents to verify.
- M. Kac, "On the notion of recurrence in discrete stochastic processes", Bull. Amer. Math. Soc. 53, 1002–1010 (1947).
