# K1.sa4 report: H5 (gravity does not equalise) and H6 (recurrence times)

All scripts run from the project root with `.venv/bin/python experiments/k1/sa4_<name>.py` and single threads. They are seeded and print every number below. Shared kernels are in `sa4_nbody.py`: numba O(N²), Plummer softening, KDK leapfrog, G = 1. Figures were checked by eye.

## H5: gravity clumps instead of equalising

| # | claim | status | evidence |
|---|---|---|---|
| 1 | Cold uniform sphere (N=256, ε=0.03 R): 2K/\|U\| overshoots to 1.71 at 1.04 t_ff, then the bound part settles at **2K/\|W\| = 1.001 ± 0.043**. W is the softened Clausius virial; 2K/\|U\| = 0.92 only because U ≠ W when ε > 0. | VERIFIED | `sa4_h5_collapse.py`, \|ΔE/E\| = 3.6e-5 (ε=0.015: 1.1e-5, 0.999 ± 0.044) |
| 2 | Core shrinks and halo expands. r10 goes 0.44→0.06, r50 0.76→0.20. **16 % (ε=0.015: 19 %) of the mass is ejected unbound**, so r90 runs off beyond 25 (mean over t > 10 t_ff). I predicted 5–15 %, so the ejected fraction was slightly underpredicted. | VERIFIED | `figures/k1/sa4_collapse.png` |
| 3 | **P5: negative heat capacity.** A Plummer sphere (N=256) is cooled by drag with a cooling time of 35 t_cr. It stays virialised (2K/\|W\| = 1.000 ± 0.039), shrinks and heats up: **dK/dE = −0.92** over the whole run and **−0.98 over the first half** (ε=0.01; ε=0.005 gives −0.93/−0.98). Without gravity the same particles (an ideal gas in a reflecting sphere) give **dK/dE = +1.000**. So C/(Nk) = −1.6 instead of +1.5. | VERIFIED (P5 within ±0.1) | `sa4_h5_heatcap.py`; drag ledger error \|E + E_removed − E0\|/\|E0\| = 3e-4 (gas 1.6e-15); `figures/k1/sa4_heat_capacity.png` |
| 4 | Softening accounts for the whole deviation from −1. With 2K = −W, the relation is K = −E/(2U/W − 1). Using the measured U/W gives a predicted slope of −0.914; the measured slope is −0.918 (ε=0.005: −0.932 vs −0.934). U/W rises from 1.00 to 1.03–1.04 as the core contracts. | VERIFIED | same script |
| 5 | **Clumping vs spreading** (N=256, unit cube, reflecting walls, the same start in each case, 4 seeds, 64 cells). Normalised cell entropy: gravity off **0.967**, Poisson 0.9685 ± 0.0057, gravity on **0.687**. σ²/mean: 1.02 vs **27.5**. Mass in the densest 10 % of cells: 0.185 vs **0.653**. A gas restarted from the clumped state is back in the Poisson band after 0.55 t_ff. | VERIFIED | `sa4_h5_clump.py`, gravity runs \|ΔE/E\| ≤ 1.3e-4, gas exact; `figures/k1/sa4_clumping.png` |
| 6 | Even a perfectly "equalised" random gas reads **96.9 %, not 100 %**, on the cell-entropy scale. This is the finite-N bias 1 − (M−1)/(2N ln M) = 0.970, the known bias of the plug-in entropy estimator (Miller–Madow; reference to verify). It goes to 100 % only as the number of particles per cell → ∞, which is a cousin of E3c's 1/√n. | VERIFIED (numbers); link to "98 %" is NEW-OBSERVATION, low novelty | same script |
| 7 | **Evaporation** (Plummer N=128, ε=0.02, ≈110 t_rh, conservative): **20–26 % of the stars escape**. The binding energy per unit mass of the bound part rises ×1.3–1.5, in steps at each escape. Core "temperature" (K per unit mass of the inner 20 %) rises **×1.6–2.0** while the halo cools to ×0.1–0.2 and expands. | VERIFIED | `sa4_h5_evaporation.py`, \|ΔE/E\| ≤ 2.3e-4; `figures/k1/sa4_evaporation.png` |
| 8 | "The whole bound remainder gets hotter" is false here: K per unit mass goes 0.22→0.21 and 0.25→0.17. The core collapses to r10 ≈ 1.5–2 ε, where softening breaks K = −E. From the printed averages, U/W ≈ 1.3–1.5 there. | REFUTED as I stated it; it holds for the core (artefact of softening, explained) | same script |

**Why "the universe equalises its cubes" fails for gravity (plain words).** For a gas in a box, the even spread is the state of maximum entropy, so the gas runs towards it and stays there.

For a self-gravitating system the even spread is not the maximum-entropy state. Moving mass inwards releases potential energy, which shows up as extra kinetic energy ("heat"), and that raises the velocity-space entropy more than the loss in position-space entropy. The system therefore gains entropy by building a dense hot core and pushing energy into an expanding, cooling halo, or into escaping stars. Because K = −E, losing energy makes it hotter, so the core never "cools down" to an even state.

There is no global entropy maximum at all for an unbounded self-gravitating system; in a box, an isothermal state is only a local maximum below a critical density contrast. The established sources for this are Antonov 1962 and Lynden-Bell & Wood 1968, which coined "gravothermal catastrophe". In the gravity case clumping *is* the second law at work, not a violation of it.

## H6: recurrence times

| # | claim | status | evidence |
|---|---|---|---|
| 9 | **Kac's lemma** (mean return time to A = τ_step/μ(A)), checked on the Ehrenfest urn with R = 20 and 4e8 steps. Return to "all balls in A": 1.046e6 measured vs 2^20 = 1.049e6 (381 returns). To k=15: 67.70 vs 67.63. To k=10: 5.67 vs 5.68. | ESTABLISHED (Kac 1947) + VERIFIED | `sa4_h6_kacring.py` |
| 10 | **Kac ring** (N=2000, μ=0.1). The imbalance follows (1−2μ)^t on average over 300 rings (to 0.005 for t ≤ 60), then sits on a plateau. The state returns **exactly at t = N = 2000** with 200 markers. With 201 markers all colours are swapped at N (Δ = −1) and the state is home at 2N. | ESTABLISHED (Kac 1956) + VERIFIED | `figures/k1/sa4_kac_ring.png` |
| 11 | The plateau fluctuation is √[(1+r²)/(1−r²)]/√N with r = 1−2μ, i.e. 2.13/√N, not 1/√N. I derived this before running. Measured: 0.044 (20 marker sets: 0.047 ± 0.005) vs 0.048 predicted. N=8000: 0.0239 vs 0.0239. | VERIFIED; NEW-OBSERVATION only in the sense that I derived it here (probably in Gottwald & Oliver 2009, not checked) | same script |
| 12 | The ring returns after 2N steps, not after the 2^N = 10^602 steps that Kac's lemma would give for an ergodic walk over all colourings. This is because the ring is integrable, not ergodic. The quick return is a property of the special dynamics, not of the second law. | VERIFIED (arithmetic + simulation) | same script |
| 13 | **P6: 1 m³ of air** (20 °C, 1 atm, n = 2.50e25, 41.6 mol). Dry air including mixing entropy: S = 8236 J/K (pure N₂: 7940), so **log10 τ_rec ≈ S/(k ln10) = 2.6e26** (pure N₂: 2.5e26). Choosing a classical tolerance instead of one quantum cell adds +0.5e26 to +1.3e26, and the choice of time unit adds at most 44. So the order 10^26 holds in any unit. | VERIFIED (estimate; method ESTABLISHED; assumes ergodicity) | `sa4_h6_air.py`; Sackur–Tetrode reproduces CODATA S(Ar) = 154.846 |
| 14 | A spontaneous **2 % energy "un-equalisation"** of the cube has log10 P ≈ **−2.2e21** (E3c 1/√n model; 2 % = 1e11 σ) to −5.4e21 (canonical diatomic gas, σ = 1.26e-13). The waiting time is 10^(2e21…5e21) in any unit. For comparison, the age of the universe is 10^17.6 s. | VERIFIED (estimate) | same script |
| 15 | Bridge to E3c: a 2 % wobble occurs about **once per age of the universe** in a cube of **~3e5 molecules** (side ≈ 0.23 µm), almost independently of the attempt time (1e-12 to 1e-6 s gives 2.7–3.4e5). It occurs once per second at ~1e5 molecules, and E3c's 2,500 particles wobble by 2 % all the time (1σ). | VERIFIED (estimate); NEW-OBSERVATION as a framing, low novelty | same script |

**Recurrence table (methods).** The numbers for the first two rows are the sibling subagents' (sa2, sa3).

| System | Method | Return time |
|---|---|---|
| 3-mode linear system | Quasi-periodic motion on a torus. To bring k relative phases back within δ, μ(A) = (δ/2π)^k, so τ ~ T(2π/δ)^k | sa2 |
| FPUT chain | Low energy: near-integrable FPU recurrence (short, not Poincaré). Thermalised: Kac with μ(A) = δ^(N−1) for the shares (sa3: Dirichlet) | sa3 |
| Kac ring, N = 2000 | Exact (integrable) | 2000 or 4000 steps |
| 1 m³ air | Kac with μ(A) = e^(−S/k) | 10^(2.6·10^26) in any unit |

**Reconciling the circle and the arrow.** The Kac ring is literally a circle: deterministic, reversible and exactly periodic. Yet for almost all of its period it looks equalised, with fluctuations of order 1/√N. "Returning" is true in principle. "Equalised" is what you see, because the set of equalised states is overwhelmingly large and the return time grows like e^(S/k).

## References (exactly as found by web search; anything not seen is marked)
- Kac, M. (1947), "On the notion of recurrence in discrete stochastic processes", Bull. Amer. Math. Soc. 53(10), 1002–1010 (Project Euclid listing).
- Kac, M. (1956), "Some remarks on the use of probability in classical statistical mechanics", Bull. Acad. Roy. Belg. (5) 42, 356–361. Original text not seen. Kac, *Probability and Related Topics in Physical Sciences* (1959): Wikipedia lists the publisher as the AMS; details to verify.
- Gottwald, G. A. & Oliver, M. (2009), "Boltzmann's dilemma: an introduction to statistical mechanics via the Kac ring", SIAM Review 51(3), 613–635, doi:10.1137/070705799.
- Lynden-Bell, D. & Wood, R. (1968), "The gravo-thermal catastrophe in isothermal spheres and the onset of red-giant structure for stellar systems", MNRAS 138, 495–525.
- Antonov, V. A. (1962), "Most probable phase distribution in spherical star systems and conditions for its existence", Vestnik Leningrad Univ. 7, 135. English reprint in the IAU Symposium volume *Dynamics of Star Clusters* (1985), pp. 525–540, doi:10.1017/S007418090014776X.
- Lynden-Bell, D., "Negative specific heat in astronomy, physics and chemistry", arXiv:cond-mat/9812172 (journal reference to verify).
- Binney, J. & Tremaine, S., *Galactic Dynamics*, 2nd ed., Princeton UP (2008). A secondary source cites pp. 567–572 for the gravothermal catastrophe; to verify.
- Cox, J. D., Wagman, D. D. & Medvedev, V. A. (1989), *CODATA Key Values for Thermodynamics*: S°(298.15 K, 1 bar) N₂ 191.609 ± 0.004, O₂ 205.152 ± 0.005, Ar 154.846 ± 0.003 J/(K mol). The Cp values for N₂/O₂ used in the small T correction (< 0.3 %) are to verify.
- Planck Collaboration (2020), "Planck 2018 results. VI. Cosmological parameters", A&A 641, A6, doi:10.1051/0004-6361/201833910: age 13.8 Gyr (the ±0.020 Gyr is to verify).
- Boltzmann (1896), "Entgegnung auf die wärmetheoretischen Betrachtungen des Hrn. E. Zermelo", Wied. Ann. 57, 772–784, and (1897) Wied. Ann. 60, 392–398 (page numbers as given by the Stanford Encyclopedia). **Boltzmann's own numerical estimate is UNVERIFIED.** A search snippet (secondary, attributed to Uffink 2007) says "about 10^(10^19) seconds for a cubic centimetre of air"; I could not read the original or the secondary text. For comparison, our method gives 10^(2.6·10^20) for 1 cm³. Both are double exponentials whose exponent is of order the number of molecules (2.5e19).

## Caveats
- Softening (ε = 0.005–0.03) suppresses hard binaries. In real clusters, binaries halt core collapse and heat the cluster. Here the core stalls at about ε instead, which causes the refuted claim 8. N ≤ 256 is small, so seed scatter is visible (escape fraction 20 % vs 26 %).
- Energy errors: collapse ≤ 3.6e-5; drag runs (ledger) 3.4e-4; clumping ≤ 1.3e-4; evaporation ≤ 2.3e-4. The reflecting walls and the drag are not symplectic.
- The recurrence estimates assume ergodicity on the energy shell, which is not proven for air. The return "tolerance" changes log10 τ by O(N), which is the same order as S/k but does not change the 10^26.
- The 2 % estimates use Gaussian/large-deviation forms for an ideal gas exchanging energy with its surroundings, and the attempt time is a guess. It enters only logarithmically.
