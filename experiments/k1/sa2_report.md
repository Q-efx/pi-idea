# K1.sa2: linear chains (H2) and measured recurrence (H6a)

**Model.** Fixed-end chain, solved exactly by eigendecomposition. Site energy E_i = p_i²/2 + ω0²x_i²/2 + ½ of each internal spring + **all** of a wall spring (my choice, so that ΣE_i = H exactly). Consequence: "x_1 = 1" is not quite "all energy at site 1"; s_1(0) = 0.958 at κ=0.1 and 0.75 at ω0=0.
- weak coupling: ω0=1, κ=0.1; strong coupling: ω0=0, κ=1
- "random" start: Gibbs-like draw (seed 7 in sa2_h2, seed 5 in sa2_recurrence)
- "eqmodes" start: equal mode energies, random phases

All scripts run from the project root in ≤65 s, use ≤0.7 GB, and are deterministic.

**Integrator cross-check** (`sa2_crosscheck.py`), velocity Verlet, N=8 weak, t ≤ 1000:
- dt=0.01: state error 5.9e-3, |ΔH|/H 2.7e-5, mode-share drift 6.9e-6, site-share error 3.3e-4
- the error ratio between dt=0.02 and dt=0.01 is 4.00, as expected for a 2nd-order method
- verdict: the exact solution and the integrator agree to the integrator's own accuracy. **VERIFIED**

## H2 (`sa2_h2.py`, `sa2_disorder.py`, `sa2_sphere.py`)

1. **Normal-mode shares are frozen.** **VERIFIED**
   - max|ε_k(t)−ε_k(0)|/H ≤ 1.0e-15 at 2000 random t ≤ 1e5, for all 16 cases (N = 2, 3, 8, 32; weak/strong; site1/random)
   - the site energies sum to H within 2e-15
   - Fig. `figures/k1/sa2_modes_frozen.png`
2. **Exact time average.** For non-degenerate ω_k, every ω_k±ω_l cross term averages out, leaving
   `⟨E_i⟩ = Σ_k (ε_k/2)[φ_k(i)² + φ_kᵀM_iφ_k/ω_k²]` (kinetic + potential site weight of each mode). **VERIFIED** against a 2e5-sample Monte Carlo time average to ≤3.5e-4. Below, "ξ_avg" means ξ of the time-averaged shares.
   - **Weak limit.** ⟨s_i⟩ = Σ_k φ_k(1)²φ_k(i)² = 1/(N+1), and 1.5/(N+1) at the start and mirror sites. This follows from a cosine-sum identity.
     - P3 is **VERIFIED** exactly as κ→0: ξ_avg = 0.9837, 0.9828, 0.9939 (N = 3, 8, 32).
     - At κ=0.1 the end sites hold (N+1)⟨s_1⟩ = 1.4896 and ξ_avg = 0.9857, 0.9837, 0.9942.
   - **Strong coupling (ω0=0) makes the average slightly MORE equal.**
     - (N+1)⟨s_1⟩ = 1.4375 and (N+1)⟨s_2⟩ = 1.0625 (N = 8, 32). These look like the exact values 23/16 and 17/16, but I have not derived them.
     - ξ_avg = 0.9937, 0.9876, 0.9953.
     - The κ-sweep moves monotonically between the two limits, so P3 is the minimum over all couplings. Fig. `sa2_kappa_sweep.png`
   - **N=2 is the exception.** Its time average is exactly 50/50 for any start and coupling, because |φ_k(i)|² = ½. **VERIFIED** (ξ_avg = 1.0000)
   - **Random starts.** The time average is set by the frozen mode content. For N=32 weak over 2000 Gibbs starts, ξ_avg has mean 0.9937 and range 0.974 to 0.998. For seed 7, the site averages range from 0.74/N to 1.22/N.
   - **Conclusion: the chain remembers its start, but only weakly.** **VERIFIED**
     - ξ_avg = 98 to 99.5%, while PR/N = 0.964 to 0.99.
     - ξ_avg ≈ 0.983 at N=8 echoes the user's "98%". This is a measure-dependent coincidence, **SPECULATIVE** as any link to that idea.
   - Figs. `sa2_time_average.png`, `sa2_xi_running.png` (the running average climbs to these values in T ~ 10²–10³, then stays put)
3. **Instantaneous ξ = e^S/N vs thermal.**
   - **P4 VERIFIED:** Dirichlet(1) gives E[ξ] = 0.6810, 0.6682, 0.6618 (N = 16, 32, 64; the limit e^(γ−1) = 0.6552), and PR/N = 0.5275 (N=32).
   - **Snapshots look thermal.** One trajectory (weak, site-1 start) gives E[ξ] = 0.697, 0.687, 0.683. The chain's own Gibbs ensemble gives 0.703, 0.691, 0.685. In strong coupling the values are 0.741, 0.731, 0.726 against Gibbs 0.747, 0.736, 0.730, with similar spreads. **VERIFIED**
   - **My prediction "≈Dirichlet within 0.02" was marginal.** The gaps are 0.016, 0.019, 0.021, so it fails at N=64. The right thermal reference is the chain's own Gibbs ensemble, not Dirichlet(1).
   - **The real difference is in the mode shares.** The mode-share ξ is a single frozen number: 0.756 for N=32 weak site-1 and 0.627 for the random start. In a thermal state it fluctuates (Dirichlet sd 0.06). Fig. `sa2_xi_distribution.png`. **VERIFIED**
4. **Disorder** (N=32, ω0,i ~ U[0.5, 1.5], κ=0.05, start at site 16).
   - Seed 2026: ⟨s_16⟩ = 0.973 for ever, ξ_avg = 0.036, and only 3 sites get more than 1e-3. With κ=0.2: 0.689 and 0.10.
   - The uniform chain gives ⟨s_16⟩ = 0.0453 ≈ 1.5/33.
   - Over 20 seeds at κ=0.05: ⟨s_start⟩ mean 0.826, range 0.353 to 0.984. My prediction (>0.9) held only for the showcase seed.
   - Anderson localisation is **ESTABLISHED** (P. W. Anderson, Phys. Rev. 109, 1492 (1958)) and **VERIFIED** here. Fig. `sa2_disorder.png`
5. **N=3 sphere path** (Fig. `sa2_sphere_N3.png`). Path points:
   - start a0 = (0.979, 0.204, 0)
   - time-average point √⟨s⟩ = (0.610, 0.505, 0.610) weak, (0.600, 0.530, 0.600) strong
   - equal-share point (0.577, 0.577, 0.577)

   Shares are quadratic in the state, so they move with the frequencies ω_k−ω_l, plus O(κ) wiggles at ω_k+ω_l.
   - **The path fills a 2D region densely.** N=3 has two independent difference frequencies, and the 2D region it covers is bounded, not the whole octant. Octant coverage at t = 3e4 is 55% (weak) and 41% (strong). **VERIFIED**
   - **Over one beat it looks like a closed curve.** Coverage over one beat (t ≤ 120, weak) is 9%.
     - Reason: the weak uniform N=3 chain is near-resonant, ω1+ω3−2ω2 = −3.8e-3 ≈ −κ²/2 + O(κ³). It is close to perfect state transfer (Christandl et al., PRL 92, 187902 (2004); the claim "uniform chains only for N ≤ 3" is *to verify*). The curve drifts on the time scale 2π/3.8e-3 ≈ 1645.
     - A single independent frequency gives only a curve; this is the case for N=2.

## H6a (`sa2_recurrence.py`, Fig. `sa2_recurrence.png`)

**Method.** Event-safe adaptive stepping. Both distances are Lipschitz in time with constant ω_max (|da/dt|² ≤ żᵀGż/2H ≤ ω_max²). Visits shallower than about 1% of δ may be missed. I measured three times:
- τ̄: Kac mean interval between entries
- τ_pass: like τ̄, but an entry counts only after the path has gone beyond 2δ
- τ_1: the first return

τ_1 is too noisy to fit (fits are given in the script output).

**Prediction** (scratchpad 13:16): the brief's "μ ∝ δ^d" applies to a *map*. In a *flow*, time itself lines up one phase, so ν = d − 1.

| return of | prediction | measured ν (τ_pass, δ ≤ 0.1) | status |
|---|---|---|---|
| full state, N=2 / 3 / 4 | N−1 = 1 / 2 / 3 | 1.00 / 1.99 to 2.01 / 3.02 (weak), 3.14 (strong) | **VERIFIED** |
| full state, Kac-flux prefactor τ̄ = (2π)^N √(Πw_k) / (V_{N−1} δ^{N−1} √(Σw_kω_k²)) | ratio 1 | 0.98 to 1.02 for δ ≤ 0.1 (N = 2, 3); within 3% (N=4, δ ≥ 0.05) | **VERIFIED** (my derivation from torus equidistribution) |
| shares, N=2 | 0 (δ-independent) | −0.6 to 0.0 (slightly negative: fast-wiggle clustering) | **VERIFIED** |
| shares, N=3, generic start (eqmodes) | N−2 = 1 | 1.01 (weak), 1.00 (strong) | **VERIFIED** |
| shares, N=3, Gibbs draw seed 5 (mode 3 holds only 1.9%) | 1 | strong: 0.77 overall, local slope 1.00 at δ ∈ [0.01, 0.025]; weak: 0.21, local slope 0.19 | strong **VERIFIED** at small δ; weak **REFUTED in this δ range** |
| shares, N=3, site-1 start with p=0 | I wrote "reduced/crossovers" | local slope over δ ∈ [0.01, 0.025]: 1.56 (weak), 1.51 (strong) | my written prediction was wrong |

Notes on the last two rows:
- **Gibbs draw, seed 5.** Post hoc: the path is nearly 1D over this δ range, because one mode is almost empty. In the weak case the beats are also near 1:1, which keeps the weak path a near-closed curve down to δ = 0.01.
- **Site-1 start.** Post hoc, ν = 3/2 = 1 + ½. The start sits on the a₃=0 edge, where the distance grows linearly in the mismatch. Time reversal makes the start a turning point, where the distance grows quadratically, which contributes the ½. **NEW-OBSERVATION**, moderate confidence.

**N or N−1 phases?**
- **Full state:** all N phases must line up, so ν = N−1.
- **Weak coupling (rotating-wave limit):** shares see only the N−1 phase *differences*, because the global phase is invisible to them.
- **Strong coupling:** phase *sums* enter too, so the shares depend on all N phases. But the share sphere has only N−1 dimensions, so each share point has a 1D preimage (a fibre).
- In both cases a share return needs N−1 conditions, and the flow supplies one of them, so ν_share = N−2 (generic start). The only difference is the prefactor: τ_full/τ_share at δ = 0.035 is 16–56 (weak) and 12–270 (strong).

**Extrapolation to δ = 0.01** (time units 1/ω0 or 1/√κ):

| | full state, Kac-flux formula | shares, heuristic τ_full·δ/2π |
|---|---|---|
| N=8 | 10^14.7 to 10^15.6 | ~10^12 to 10^13 (±1 decade) |
| N=32 | 10^64 to 10^65 | ~10^61 to 10^62 |

**SPECULATIVE** for the shares column; the measured factor c in front of the heuristic is 0.06 to 1.5 at N=3. For N=32 strong site-1 start the formula gives 10^60.7, but it is invalid there: one mode carries so little weight that its ellipsoid semi-axis (6.4 rad) exceeds π.

For scale, take ω0 = 2π × 1 Hz. The age of the universe (13.8 Gyr, Planck 2018, digits to verify) is then 10^18.4 time units.
- N=8 returns to δ = 0.01 in about 10^7 years.
- N=32 needs about 10^46 ages of the universe.

Kac's lemma: **ESTABLISHED**, M. Kac, Bull. Amer. Math. Soc. 53, 1002–1010 (1947). Checked by web search.

## Caveats

- Site energies depend on how spring energy is split between sites; wall springs go fully to the end sites.
- "Random" results depend on the draw, as the seed-5 case shows.
- Recurrence fits use 11 δ values in [0.01, 0.3] with ≥20 visits each. For N=4 there is no data below δ = 0.05.
- The ν = 3/2 explanation came after the measurement.

## API for the lead

`linear_share_path(N=3, omega0=1.0, kappa=0.1, t_max=2000.0, n_samples=20000, init="site1", seed=0) -> (t, a)`, with `a.shape == (n_samples, N)` and Σa² = 1 to within 1e-15. The default call takes 5 ms.
- `init` accepts `'site1'`, `'site<j>'`, `'random'`, `'eqmodes'`, or a tuple `(x0, p0)`.
- Import it from `experiments/k1/sa2_linear.py`.
