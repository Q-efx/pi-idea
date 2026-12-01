# K7.sa4 — B1: g from Dirac dynamics; spin tick vs orbit tick — report

Status: done (2D, p_z = 0, pure magnetic field). 3D / electric fields deferred (see "Open issues").

## Plain-language summary
- A Dirac electron in a magnetic field has a ladder of energies on which "flip the spin" and "go one orbit
  step up" cost **exactly** the same energy, at every rung, also relativistically. That degeneracy *is* g = 2:
  the spin tick and the orbit tick are the same tick. Measured: spin/orbit frequency ratio = 1 to 1e-8 … 3e-12.
- Measured against the *non-relativistic* cyclotron frequency eB/m, the spin turns slightly slower
  (g_c = 1.990 / 1.980 / 1.952 at b = 0.01 / 0.02 / 0.05). This is no anomaly, only the relativistic mass:
  ω_s = eB/Ē exactly, Ē = mean energy of the two rungs involved.
- For a moving packet the quantity that stays exactly locked is the spin *relative to the local momentum*
  (helicity Σ·π: conserved in any static magnetic field, uniform or not). Averaged arrows ⟨Σ⟩ and ⟨π⟩ drift apart
  slowly (+2.3 % of ω_c at b = 0.05, ∝ b; ~1e-10 at 1 T), because the spin-up and spin-down halves of the
  packet sit on different rungs and so orbit at slightly different (relativistic) speeds.
- Adding an anomaly a (Dirac–Pauli term), the spin-relative-to-momentum angle turns at exactly ω_a = a·eB/m,
  for every speed (BMT). The round-1 π ring (g = 1, a = −½) turns its spin half a turn (π) per orbit.
- Numerical trap found: the standard split-step integrator itself fakes an anomaly a = (mc²·dt/ħ)²/12.

## Conventions
ħ = c = m = 1; electron charge q = −1; B = b ẑ, b = eB/m² = B/B_c, B_c = m²c²/(eħ) = 4.414e9 T (1 T ↔ b = 2.27e-10);
symmetric gauge A = (b/2)(−y, x, 0); π = p − qA; Dirac rep., Σ = diag(σ, σ), βΣ = diag(σ, −σ); p_z = 0.
Pauli term H_P = −μ′βΣ·B, μ′ = aq/(2m) (sign fixed by the NR limit: moment (1 + a)(q/m)S, g = 2(1 + a); checked
numerically: at rest ω_s = E₁ − E₀ + a·b). Angles: φ_s = arg⟨Σ₊⟩, φ_o = arg⟨π₊⟩ (both increase, counter-clockwise);
helicity angle Θ = atan2(−⟨β(Σ×π)_z⟩, ⟨Σ·π⟩) ≈ spin angle − momentum angle.
Propagators: Strang split-step (exact kinetic step in k-space, exact potential step cos θ + iα·Â sin θ, Pauli phase)
and an exact Chebyshev exp(−iHt) (≈1e-13). Initial packets projected with P₊ = ½(1 + H(H²)^(−1/2)) (Chebyshev in H²).
Exact reference: Landau-level (LL) model `sa4_landau.py` (cyclotron Fock space; guiding centre traced out).
Frequencies: least-squares slope of the unwrapped phase (error = max(regression s.e., half-window spread)) and a
matrix pencil; the same fit is always applied to the exact LL series (fit bias cancels).

## Claims ledger
| # | claim | status | evidence |
|---|---|---|---|
| 1 | q = −e, p_z = 0: blocks {↓φ_n, lower ↑φ_(n−1)} and {↑φ_n, lower ↓φ_(n+1)} give E(n,↓) = √(m²+2neB) − h, E(n,↑) = √(m²+2(n+1)eB) + h (h = a·eB/2m); at a = 0, E(n,↑) = E(n+1,↓) | ESTABLISHED (Dirac LL: Rabi, Z. Phys. 49, 507 (1928) — citation found in a reference list, text not read) + VERIFIED | sa4_algebra.py (sympy + explicit Fock action 1e-16); sa4_spectrum.py: levels read from the dynamics on each βΣ_z ladder = √(1+2bn) to ≤ 1.7e-7 |
| 2 | Grid simulation = exact LL series for ⟨Σ₊⟩, ⟨βΣ₊⟩, ⟨Σ_z⟩, ⟨π₊⟩, ⟨Σ·π⟩, per-ladder ⟨π⟩: max deviation ≤ 9e-14 (rest, 8 of 9 cases; b = 0.01, σ = ℓ_B: 3.6e-11 from the box edge, 2e-14 with L = 240), ≤ 2.4e-13 (moving, 8 cases), ≤ 2.3e-12 (Pauli, 12 cases) | VERIFIED | sa4_rest/moving/pauli logs + JSON |
| 3 | Rest, σ = ℓ_B (lowest LL): single line ω_s = E₁ − E₀ = eB/Ē exactly; g_c = 2ω_s/(eB/m) = 2m/Ē = 1.990099 / 1.980390 / 1.952354 (b = 0.01/0.02/0.05), fit error ≤ 3.5e-15 | VERIFIED; the identity (E_(n+1)² − E_n² = 2eB) is elementary | sa4_rest.py, figures/k7/sa4_rest_g.png |
| 4 | g from dynamics: ω_s / ω_orbit = 1.0000000000 ± 3e-12, 1.0000000057 ± 5.7e-9, 1.0000000139 ± 1.4e-8 (b = 0.05/0.02/0.01), ω_orbit = top pencil line of a ↓ LLL packet kicked by 0.005 (error bar includes the pencil's own bias on exact data). g = 2ω_s/ω_orbit = 2 | VERIFIED (g = 2 exact in Dirac theory: ESTABLISHED) | sa4_rest_*.json "ratio" |
| 5 | Rest, σ ≠ ℓ_B: LL content P(n) = (1−t²)t^(2n), t = (σ²−ℓ²)/(σ²+ℓ²); σ = ℓ/2 and 2ℓ give identical spin signals; lines ω_n = E_(n+1) − E_n; phase-slope g_c = 1.9336 / 1.9620 / 1.9796. The "O(v²)" correction is again eB/Ē_n per level | VERIFIED (dev ≤ 9e-14) | sa4_rest_g.png (a) |
| 6 | Centred packets: in-plane ⟨Σ⟩ = ⟨βΣ⟩ exactly (lower-lower spin term vanishes by J_z; ≤ 2e-17); amplitude 2C²/(1+C²), C² = (E₁+1)/2E₁ | VERIFIED | rest JSON max_Slo |
| 7 | [H, Σ·π] = 0 for H = α·π + βm and ANY static A (non-commuting π_i, 3D); broken by V(x) or a Pauli term. In 2D also [H, βΣ_z] = 0 and [H, β(Σ×π)_z] = 0 | VERIFIED (sympy); helicity conservation for g = 2 in a magnetic field is textbook-known (source to verify) | sa4_algebra_log.txt |
| 8 | ⟨Σ·π⟩, ⟨β(Σ×π)_z⟩ constant to ≤ 7e-15 (uniform B, σ = ℓ_B and 2ℓ_B) and ≤ 1.9e-15 in B_z = b[1 + ½cos(x/8)e^(−y²/128)] (exact propagator) | VERIFIED | sa4_moving.json, sa4_helicity.png (a) |
| 9 | Level-by-level lock: pencil lines of the spin signal = lines of the βΣ_z = −1 (↓) ladder's orbit (7 digits); the ↑ ladder's orbit lines are shifted by one level (ω_(n+1)) | VERIFIED | sa4_moving_log.txt |
| 10 | Averaged arrows drift: (ω_Σ − ω_π)/(eB/m) = +0.0226…0.0249 (b = 0.05, p₀ = 0.2–0.5, long./trans.), +0.0085 (b = 0.02), +0.0046 (b = 0.01) ≈ b/(2E²); cause: ↑/↓ halves on different rungs → different relativistic cyclotron frequencies; |⟨Σ₊⟩| decays as they separate (0.99 → 0.39 in 6 T_c at p₀ = 0.3, b = 0.05) | NEW-OBSERVATION for us (implicit in the known spectrum; numbers sure) + VERIFIED vs LL | moving JSON |
| 11 | Dirac–Pauli, 2D, uniform B: e^(−iHt) = e^(−iH_D t)e^(−i(ab/2)βΣ_z t) ⇒ (⟨Σ·π⟩, ⟨β(Σ×π)_z⟩) rotates rigidly; Θ(t) = Θ₀ + a·(eB/m)·t exactly, any γ, any packet | VERIFIED (sympy identity + numerics: slope = ab to ≤ 1e-14 rel. for a = −0.5, 0.02, 0.05, 0.1, 0.2; p₀ = 0.1/0.3/0.5, γ_orbit = 1.05/1.08/1.15); agrees with BMT ω_a = a eB/m for v ⊥ B (Bargmann, Michel, Telegdi, PRL 2, 435 (1959); citation checked, text not read) | sa4_pauli_scan.json, sa4_pauli.png |
| 12 | g = 1 (a = −½): at rest ω_s = E₁ − E₀ − b/2 = 0.023808848 = 0.4878 × orbit tick (b = 0.05); moving: spin/orbit turns = 0.4857 (b = 0.05, p₀ = 0.3), 0.4908 (b = 0.02, p₀ = 0.2) = BMT 1 + aγ_orbit (0.460, 0.481) + the a-independent Zeeman term of #10 → ≈ π per orbit | VERIFIED | sa4_spin_orbit_ticks.png |
| 13 | Strang split-step ≡ Dirac–Pauli with a_spur = (mc²dt/ħ)²/12: a_spur/dt² = 0.0840 / 0.0835 / 0.0834 / 0.0833 (dt = 0.196 … 0.025, b = 0.05), 0.0840 / 0.0835 / 0.0834 (b = 0.02), → 1/12; with local B in a non-uniform field (0.110 ≈ 1.32/12). Mechanism: cyclotron frequency lowered by 0.0775 dt² (rel.), spin precession +0.009 dt². To resolve a_e = 1.16e-3 one needs dt ≪ 0.12 ħ/mc² | NEW-OBSERVATION (numerical, coefficient to 4 digits; not derived; may be known in the numerical-Dirac literature, to verify) | sa4_convergence.json, sa4_moving.json |
| 14 | Split-step otherwise: ω_s error +0.0033…0.0038 dt² (window-dependent), order 1.999, Richardson → 2e-10; ⟨Σ·π⟩ error ∝ dt⁴ (uniform) / dt² (non-uniform, order 2.000), no secular trend; negative-energy weight created ∝ dt⁴ (3.4e-6 at dt = 0.2) | VERIFIED | sa4_helicity.png (b) |
| 15 | Free positive-energy projection leaves negative weight ≈ b/8 (1.2e-3 / 2.4e-3 / 5.9e-3 at σ = ℓ_B), seen as a Zitterbewegung line at −2.049 ≈ −2⟨E⟩ (amplitude 1.1e-2) in ⟨Σ₊⟩; the field projection leaves ≤ 5e-27 and no fast line | VERIFIED (b/8 empirical) | sa4_convergence_log.txt |
| 16 | Real numbers from ω_a = a eB/m (CODATA masses): electron a = 0.00115965 at 1 T → f_a = 32.46 MHz; muon a_μ = 0.00116592 at 1.45 T → 228.87 kHz. Fermilab Run-1 ω_a analysis (Muon g−2 Collab., arXiv:2104.03247, read via ar5iv; journal ref to verify) uses "ω_ref = 2π×0.2291 MHz" at 1.45 T | VERIFIED arithmetic; consistent with the experiment's quoted reference frequency | — |
| 17 | B_c = m²c²/(eħ) = 4.414e9 T (b = 1) | VERIFIED (CODATA); naming after Schwinger, Phys. Rev. 82, 664 (1951) (paper exists per INSPIRE; that B_c is defined there: to verify) | — |
Not chased: the measured a = α/2π + … (QED loops, not Dirac theory).

## The lead's P-B1, scored
- Degeneracy "E(n,↓) = E(n+1,↑)": **held**, with labels swapped for my q = −e convention (E(n,↑) = E(n+1,↓)).
- 2ω_s/b = 1.9901 / 1.9804 / 1.9524: **held** (1.990099 / 1.980390 / 1.952354, fit error ≤ 4e-15).
- ω_s/ω_orbit(measured) = 1: **held** for the orbit of the same rung (↓ packet): 1 ± 3e-12 … 1 + 1.4e-8 ± 1.4e-8.
  **Not** for averaged ⟨Σ⟩ vs ⟨π⟩ of a moving spin-x packet: they drift at ≈ b/(2E²)·ω_c (#10).
- Σ·π commutes with H for any static B, conserved also in non-uniform B: **held** (sympy; ≤ 1.9e-15).
- Split-step drift ∝ dt²: **held** in non-uniform B (order 2.000); in uniform B ⟨Σ·π⟩ is better (dt⁴), but the
  split-step adds a *secular* drift of ⟨β(Σ×π)_z⟩ (fake anomaly dt²/12, #13) that nobody predicted.
- ω_a = a eB/m for rest and moving packets: **held exactly** (Θ slope ≤ 1e-14; at rest ω_s(a) − ω_s(0) = ab to 1e-15).
- a = −½ ⇒ π per orbit: **held approximately**: 0.488–0.491 turns per orbit at γ ≈ 1.02–1.08 (exact BMT: 1 + aγ).
- Muon 228.9 kHz, electron 32.5 MHz: **held** (228.87 kHz; 32.46 MHz; Fermilab ω_ref = 2π × 0.2291 MHz).

## My failed predictions (all posted before the comparison)
- P5 "no secular drift of spin angle − orbit angle (< 1e-3 ω_c)" — **failed** for averaged arrows (+0.023 ω_c at
  b = 0.05); caught by the exact LL model before any moving simulation. Exact lock holds only for Θ (helicity).
- "Split-step error ~ effective-field rescaling dt²/3" — **failed**: frequency error is 0.0035 dt² (≈ 90× smaller),
  but there is an unpredicted fake anomaly dt²/12.
- "Split-step Θ slope exact to ≤ 1e-6 with a Pauli term" — **failed** (2.1e-3 relative at dt = 0.05; same cause).
- START P6 sign of the Pauli rotation (cos − sin) — corrected to cos + sin by sympy before use.
- Pauli spin/orbit ratios predicted 0.4852, 1.0469, 1.0793, 1.1333, 1.2414; measured 0.4857, 1.0475, 1.0813,
  1.1339, 1.2422 (held to 0.2 %). M3 drift at b = 0.02 predicted 0.009, measured 0.0085.
- Scratchpad: two of my headers carry wrong times (10:33 → 10:26, 10:41 → 10:37); corrected in later entries.

## Numerical checks
dx halved (b = 0.05: N 128 → 256) or box ×1.5: ω changes ≤ 5e-16 rel., LL deviation stays ≤ 1.1e-14. b = 0.01,
L = 160: deviation 1.4e-11 from edge weight 2.5e-10; L = 240 → 2e-14 (dx irrelevant). Norm drift ≤ 5e-13; edge
weight ≤ 3e-10 (≤ 2e-9 in the drifting non-uniform run); negative-energy weight after field projection ≤ 5e-27,
at the end ≤ 5e-27 (Chebyshev). LL truncation tails ≤ 1e-29 (artefact levels at the Fock cutoff excluded).

## Open issues / deferred
- 3D (p_z ≠ 0): [H, βΣ_z] ≠ 0 there, so the exact rigid rotation of #11 needs re-derivation; Σ·π stays conserved
  (#7). Deferred: 3D grids for many cyclotron periods exceed the 5-min budget.
- Electric fields (Pauli term iβα·E, Thomas precession) not tested; BMT's E-terms untested here.
- Analytic derivation of the 1/12 in #13 (third-order BCH terms; my quick attempt gave inconsistent factors).
- Literature: a source for helicity conservation of g = 2 in magnetic fields; the journal reference of
  arXiv:2104.03247; whether the split-step fake g − 2 is documented.

## Re-run (from the project root; env OMP/OPENBLAS/MKL/NUMBA_NUM_THREADS=1; cases cached in experiments/k7/sa4_ckpt/,
## delete sa4_ckpt/*.npz to recompute; peak RAM < 0.3 GB)
| command | runtime |
|---|---|
| `.venv/bin/python experiments/k7/sa4_algebra.py` | 1 s |
| `.venv/bin/python experiments/k7/sa4_landau.py` (LL self-check) | 2 s |
| `.venv/bin/python experiments/k7/sa4_rest.py --b 0.05` / `--b 0.02` / `--b 0.01` | 77 s / 182 s / 156 s |
| `.venv/bin/python experiments/k7/sa4_spectrum.py` | 39 s |
| `.venv/bin/python experiments/k7/sa4_moving.py` | 217 s |
| `.venv/bin/python experiments/k7/sa4_pauli.py --part scan` / `--part fig` | 138 s / 94 s |
| `.venv/bin/python experiments/k7/sa4_convergence.py` | 145 s |
| `.venv/bin/python experiments/k7/sa4_figures.py` (after the above) | 2 s |
| fast: `sa4_rest.py --fast`, `sa4_moving.py --fast`, `sa4_pauli.py --fast`, `sa4_convergence.py --fast` | 30 s, 37 s, 11 s, 51 s |
