# Cusp-Lens Connection: Two Exits from the Quantum Regime

**Status:** Tier 2 result (April 10, 2026). Two distinct decoherence exits exist for the Heisenberg chain under Z-dephasing, set apart by sector conservation: a state ends in the sectors it starts in. Crossing CΨ = 1/4 does not set them apart: at every tested N (5, 6, 7) there are states that cross it and overlap the slow mode, with a Bell pair and also with a single excitation alone.

**Scripts:** `simulations/psi_opt_cusp_trajectory.py`, `simulations/boundary_straddling_sweep_v2.py`, `simulations/crossing/one_excitation_at_the_quarter.py`

**Related:** [Concentrator Geometry](../dynamics/CONCENTRATOR_GEOMETRY.md) (lens exit), [Critical Slowing at the Cusp](CRITICAL_SLOWING_AT_THE_CUSP.md) (cusp exit), [Asymptotic Sector Projection](../../docs/proofs/PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md) (proof of the sector conservation and of the end states), [n_XY Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) (why a single excitation cannot reach the odd modes)

**Authors:** Thomas Wicht, Claude (Opus 4.6)

---

## Executive summary

Under Z-dephasing the states of the Heisenberg chain compared here end in two different ways, told apart by the excitation sectors they occupy (a sector holds the configurations with the same number of excitations; SE is the sector of a single one):

1. **The lens exit**: single-excitation states ride the slow Liouvillian eigenmode of their sector and thermalize within it. After decoherence, the system is classical but structured: it remembers how many excitations it has.

2. **The cusp exit**: states spread over several sectors thermalize within each of them. After decoherence, the distribution of the population across the sectors survives. The name comes from Bell+center (N=5, a Bell pair on the sites 2 and 3, |+⟩ on the other three), which crosses the Mandelbrot cusp at CΨ = 1/4 on its way.

Crossing 1/4 protects nothing: CΨ passes it smoothly, and what slows down there is the iteration of the recurrence R = C(Ψ+R)², not the state ([Critical Slowing](CRITICAL_SLOWING_AT_THE_CUSP.md)). How long coherence lasts is decided by the light (the dephasing) that falls on it, and by the hopping. Inside one sector a coherence joins two configurations that differ at two sites or more, and the light at each of them counts; between neighbouring sectors it can be one site. A superposition of neighbouring sectors can keep coherence longer than a single excitation can: at N=5 the slowest mode between the sectors 0 and 1 fades at the rate 0.167, the lens mode at 0.318 (Slow 2 and Slow 1 of [Concentrator Geometry](../dynamics/CONCENTRATOR_GEOMETRY.md#the-two-slow-modes-ibm-torino-chain)). It need not: a superposition of the sectors 2 and 3 has nothing slower than 0.375.

Of the states compared here, the SE states (psi_opt, W_5, sac_tuned_W5) start below 1/4 on every pair, and those with a Bell pair start above it on that pair. That is a property of these starts, not of the sector: a single excitation can also start above 1/4, or cross it on the way ([the corollary on W_N](#cψ0-for-w_n-analytical)). The exits are not complementary halves of a unified mechanism; both are consequences of the sector structure.

The names and numbers behind this: psi_opt is the single-excitation state that overlaps the slow mode most, W_5 the evenly spread one, and sac_tuned_W5 has amplitudes in proportion to 1/√γ. The chains of N = 5, 6 and 7 have J = 1 in H = J Σ(XX + YY + ZZ). Their rates γ are 2.336, 0.099, 0.050, 0.072, 0.051 from site 0 to site 4 at N=5; at N=6 and N=7 site 0 has 2.336 and the others rise evenly from 0.050 to 0.099.

---

## The sector conservation theorem

Z-dephasing (jump operator L_k = sqrt(gamma_k) Z_k) does not flip bits: Z|0> = |0>, Z|1> = -|1>. The Heisenberg Hamiltonian (XX + YY + ZZ bonds) conserves total excitation number: the XX+YY terms swap excitations between sites, the ZZ term adds diagonal energy shifts, and none of these create or annihilate excitations. Together, these two properties lock each excitation-number sector:

**A state that starts in the single-excitation sector stays there forever under Heisenberg + Z-dephasing dynamics.** Dephasing destroys coherences (off-diagonal elements) within the sector but cannot move population between sectors. The Hamiltonian redistributes population within the sector but cannot move it out.

The underlying symmetry is U(1) conservation: H and every jump operator commute with the total excitation number operator Σ_k (I − Z_k)/2. This directly implies sector locking; the proof, with the state each sector ends in, is [Asymptotic Sector Projection](../../docs/proofs/PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md). The [n_XY Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) is a coarser reading of the same symmetry: whether the count of X and Y in a Pauli string is even or odd tells only whether w_bra − w_ket is. Single-excitation density matrices live entirely in the even-parity subspace and cannot couple to odd-parity modes.

The theorem holds for any N, any graph topology, and any Z-dephasing profile. It needs a Hamiltonian that keeps the excitation count, which a transverse field or a bond with J_x ≠ J_y does not. Amplitude damping (T1), which lowers the count, breaks it too. The n_XY parity survives T1, and the Π mirror does not ([`direct_sum_scope_probe.py`](../../simulations/mirror/direct_sum_scope_probe.py)): the Π operator, not the spectral palindrome, which under T1 alone, without the Z-dephasing, survives at a halved centre for the Hamiltonians [F137](../../docs/ANALYTICAL_FORMULAS.md#f137) names.

Each sector also ends evenly mixed, as the next sections have it, if the graph is connected and every site has light. With less light it can fail: with light on the centre alone, (|1_0⟩ − |1_4⟩)/√2 stays pure on the N=5 chain, while light on any one of the other sites is enough there.

---

## Why evenly spread SE states start below the cusp

CΨ = Tr(rho_pair^2) * L1_pair / (d_pair - 1), where rho_pair is the 2-qubit reduced density matrix of an adjacent pair. For a single-excitation state on N qubits, each pair's reduced state is obtained by tracing out N-2 qubits. This tracing reduces the purity: Tr(rho_pair^2) < 1 whenever the pair is entangled with the rest of the chain.

The CΨ budget of an evenly spread excitation is limited. At t=0, W_5 has CΨ = 0.069 on every pair, a factor 3.6 below the cusp at 1/4. (psi_opt, whose weight grows towards site 4, has 0.073 in the mean over neighbouring pairs and 0.155 on its best pair.) For W_N the gap grows with N: the normalized coherence of a pair is 2/(3N) and dilutes as the excitation spreads across more qubits.

F60 in `docs/ANALYTICAL_FORMULAS.md` has a low start for a different state class, read on the whole state and not on a pair: GHZ_N starts at CΨ(0) = 1/(2^N - 1), which falls below 1/4 at N >= 3. The mechanism differs: GHZ has one coherence among 2^N dimensions, SE states spread across N dimensions.

The cusp crossing at CΨ = 1/4 requires strong coherence within one pair of qubits, as a Bell pair has it; the pair need not be entangled ([Who Sits on the Quarter](WHO_SITS_ON_THE_QUARTER.md#on-the-level-nothing-found)). A single excitation spread evenly over three or more sites starts without it (the corollary on W_N below).

---

## The two exits: asymptotic analysis

### Lens exit (SE states)

A state starting in the single-excitation sector thermalizes within that sector. At t -> infinity: the density matrix becomes the maximally mixed state within the SE subspace:

    rho_inf = (1/N) * sum_k |e_k><e_k|

Purity: 1/N. Eigenvalue spectrum: N eigenvalues at 1/N, rest zero. The system is classical but retains the structural information "exactly one excitation exists, location unknown." This is a classical probability distribution over N sites.

### Cusp exit (multi-sector states)

A state spanning multiple excitation sectors (e.g., Bell+center on N=5, which populates all 6 sectors w=0..5 via |+> factors) thermalizes within each occupied sector independently. At t → ∞: the density matrix approaches a block-diagonal mixture, maximally mixed within each sector, weighted by the initial sector populations. Purity: Σ_w p_w²/C(N, w), with p_w the population of sector w. That is 11/320 for Bell+center at N=5, close to 1/2^N, but 1/2 for GHZ_N, whose two sectors hold one basis state each. Coherence is destroyed; all that survives is the population distribution across sectors.

### What separates the two, and what does not

The sector conservation theorem guarantees that no trajectory of this generator can cross from one exit to the other. An SE state will always land on the lens exit. A multi-sector state will always land on the cusp exit. The boundary between the two exits is the sector structure itself.

Crossing 1/4 is not that boundary. Take the N=5 chain of this page and one excitation on site 4, all of it in one sector. CΨ of the pair (3,4) rises from 0 to 0.261 at t ≈ 0.31 and falls back through 1/4, and the overlap with the slow mode, measured as in the V2 test below, is 0.282. (|1_3⟩ + |1_4⟩)/√2 starts at 1/3, falls through 1/4, and overlaps with 0.680. The same two starts at the far end of the chain do both at N=6 and N=7 as well, the single site only just: its CΨ peaks at 0.253 (`simulations/crossing/one_excitation_at_the_quarter.py`). The V2 test finds multi-sector states that do both: a Bell pair for the crossing, one more excitation for the overlap.

---

## Boundary test V2: correct overlap measurement

**Status:** V2 replaces the retracted V1 (below). That the overlap depends on the site of the excitation and not on the Bell pair, which V1 was retracted for, is correct physics. V1 used the right eigenvector and divided by its Frobenius norm, V2 uses the left one and divides by the value of the best state. The choice of the eigenvector changes nothing here: with a real H and Z-dephasing the left mode is the complex conjugate of the right one, and the candidates are real. So the two sweeps differ by one factor per N (1.12, 1.99, 1.99), and by what the threshold of 0.10 lets through: 3, 2 and 0 candidates at N = 5, 6, 7 in V1, 6, 3 and 7 in V2.

**The correct observable** is c_slow = Tr(L_slow^dag rho_0), where L_slow is the LEFT eigenoperator of the slow Liouvillian mode. This gives the biorthogonal decomposition coefficient: rho(t) = sum c_lambda R_lambda exp(lambda t), c_lambda = Tr(L_lambda^dag rho_0). See derivation in `simulations/boundary_straddling_sweep_v2.py`.

**Why the Bell pair does not appear in c_slow.** The Liouvillian is block-diagonal by excitation-number sector pair (w_bra, w_ket). L_slow is the slowest mode of the (w=1,w=1) block, the one a single excitation can reach; the other blocks have modes of their own, some of them slower. Both right AND left eigenoperators respect the block structure, because H and the jumps commute with the excitation number. For candidate state |psi> = cos(theta)|e_k> + sin(theta)|f_{c1,c2,k}>, the SE block of rho_0 is cos^2(theta)|e_k><e_k|, which depends only on theta and k. The Bell pair information lives in the (w=1,w=3) coherences and in the (w=3,w=3) block, which L_slow cannot see.

**Sanity checks** (N=5 IBM chain):
- psi_opt: normalized overlap = 1.001. PASSED (expected 1.0; the sweep divides by the real part of c_slow(psi_opt) only).
- Bare Bell+(2,3) x |000>: |c_slow| = 0. PASSED (expected 0, no SE content).
- Independence: overlap at k=0 is 0.1004 for Bell pairs (1,2), (2,3), (3,4); spread = 0. CONFIRMED.

**Results** (normalized overlap = |c_slow| / |c_slow(psi_opt)|):

| N | exc site | norm overlap | CΨ_max(0) | Cusp? | Pattern |
|---|----------|-------------|-----------|-------|---------|
| 5 | 4 (far end) | 0.141 | 0.333 | Yes | Consistent across all Bell pairs |
| 5 | 0 (sacrifice) | 0.100 | 0.333 | Yes | Same |
| 5 | 1 | 0.091 | 0.333 | Yes | Same |
| 6 | 4 | 0.233 | 0.333 | Yes | Best N=6 candidate (sites 2 and 3 not tried) |
| 7 | 5 | 0.179 | 0.333 | Yes | Best N=7 candidate (sites 3 and 4 not tried) |

All 53 candidates are cusp-active (each starts above 1/4 on the pair that holds |00⟩ and |11⟩). The slow-mode overlap is entirely determined by where the displaced excitation sits and by how much of the state lies in the SE sector (one half with a Bell pair). With the whole state in it, that is one excitation on site k and nothing else, the overlap is

| N | site 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| 5 | 0.201 | 0.182 | 0.048 | 0.149 | 0.282 | | |
| 6 | 0.028 | 0.137 | 0.363 | 0.520 | 0.466 | 0.187 | |
| 7 | 0.017 | 0.087 | 0.246 | 0.398 | 0.452 | 0.359 | 0.136 |

and all 53 candidates follow from this table by their SE share. The overlap does not follow the light site by site: at N=5 the quietest site is site 2 (γ = 0.050), and it overlaps least. The table has the magnitudes of the diagonal of L_slow, and that diagonal sums to zero: the even mixture of all sites is stationary, so it has no share in the slow mode. At N=5 the slow mode is a single real one and its diagonal is real, so it has to change sign along the chain. It runs -0.201, -0.182, -0.048, +0.149, +0.282, and site 2 lies next to the change. (At N=6 and N=7 the slowest mode is one of a pair that also oscillates.)

**Physical picture.** The two properties (cusp activity and slow-mode coupling) are geometrically decoupled in these states. The Bell pair, (|00⟩ + |11⟩)/√2, provides cusp activity (CΨ > 1/4) but contributes nothing to c_slow. The displaced excitation provides c_slow but starts without concurrence on any pair. They coexist in the same state without interference. "Straddling" in the sense of open question 1 (OQ-114) is easy at small N: a Bell pair plus an excitation on a site with a large entry in the table achieves both, and a single excitation can do it without a Bell pair (above). The overlap of the candidates is modest (max 14% of psi_opt at N=5, 23% at N=6, 18% at N=7) for two reasons: only cos^2(theta) = 1/2 of the state weight is in the SE sector, and an excitation on one site is a poor copy of the mode.

Scripts: `simulations/boundary_straddling_sweep_v2.py`, and `simulations/crossing/one_excitation_at_the_quarter.py` for the table per site. Data: `simulations/results/boundary_straddling_v2/`.

---

## Boundary test V1 (retracted)

> **RETRACTED 2026-04-12.** The sweep described below measured
> slow-mode overlap by SE x SE block projection only, discarding the
> cross-sector (w=1, w=3) coherence that carries the Bell-pair
> signature. Results are numerically correct for the computed
> observable but do not answer OQ-114. Overlap values in the sweep
> table are determined by the position of the second excitation
> alone, independent of bell_pair location -- the empirical signature
> of the projection bug. OQ-114 remains open pending a V2 sweep with
> a correctly defined Hilbert-Schmidt overlap in the full
> {w=1, w=3} sector space. See review/MERGE_LOG_methodology.md
> for full analysis.
>
> The text below is preserved for historical reference only. Do not
> cite any conclusion from this section.

---

## Boundary test: non-symmetric two-excitation states

**Motivation.** OQ-114 below asked whether a state with both high CΨ on one pair and slow-mode overlap could straddle the two exits. CONCENTRATOR_GEOMETRY.md Open Question #2 asked the same from the opposite direction: can a multi-excitation state reach the slow mode? This section answers both.

**Candidates.** Three families of non-symmetric two-excitation states were tested: (A) Bell+ on the central pair plus a displaced excitation on each spectator site, (B) Bell+ on off-center pairs plus displaced excitation at the most asymmetric sites, and (C) tuned concurrence (cos θ |00> + sin θ |11>) plus displaced excitation (N >= 6, θ in {π/6, π/4, π/3}). Total: 53 candidates across N=5, 6, 7.

**Method.** Sector-restricted Liouvillian. Candidate states span excitation sectors w=1 and w=3 only. Sector conservation under Heisenberg + Z-dephasing is exact (proven in the sector conservation theorem above), so the evolution within {w=1, w=3} × {w=1, w=3} is exact. This reduces the Liouvillian from 16384×16384 to 1764×1764 at N=7. Slow mode extracted from the SE-restricted block (N² × N²), justified by SE fraction = 1.000 for N=3-7 chain.

**Thresholds** (defined before seeing data):
- Cusp-active: max pair CΨ crosses 1/4 at some t > 0.
- Lens-active: slow-mode Frobenius overlap >= 0.10.

**Results.**

| N | Candidates | Straddles | Cusp-only | Max overlap | Best candidate |
|---|------------|-----------|-----------|-------------|----------------|
| 5 | 9  | 3 | 6  | 0.1257 | exc on site 4 (quietest, γ = 0.051) |
| 6 | 18 | 2 | 16 | 0.1173 | exc on site 4 (γ = 0.087) |
| 7 | 26 | 0 | 26 | 0.0901 | exc on site 5 (γ = 0.089) |

All 53 candidates are cusp-active (the Bell pair ensures CΨ(0) > 1/4 on at least one pair). Five candidates straddle both exits, all with the displaced excitation on the quiet end of the sacrifice chain. No lens-only candidates exist.

**Mechanism.** The slow mode concentrates on quiet qubits (the lens shape, see [Concentrator Geometry](../dynamics/CONCENTRATOR_GEOMETRY.md)). When the displaced excitation is placed on a quiet site, the w=1 component of the density matrix has its excitation there, overlapping the slow mode's SE block. The overlap is modest (10-13%) because only the w=1 sector contributes; the w=3 sector has negligible projection onto the SE-dominated slow mode.

**N-scaling.** The overlap decreases with N: 0.126 (N=5), 0.117 (N=6), 0.090 (N=7). At N=7, no candidate reaches the 10% threshold. This dilution occurs because the slow mode's per-site weight spreads across more qubits as N grows, reducing the single-site projection.

**Conclusion.** Boundary states that straddle both decoherence exits exist at small N (5, 6) but the straddling is marginal (12.6% at best) and vanishes by N=7. The two-exit separation is not absolute for small chains but becomes robust as N grows. Combined with the symmetric-two-excitation exclusion (CONCENTRATOR_GEOMETRY Level 2, AUC < 0.09), the two-excitation candidate class is substantially exhausted.

Script: `simulations/boundary_straddling_sweep.py`. Data: `simulations/results/boundary_straddling/`.

---

## Instantiation: N=5 sacrifice chain [80, 8, 79, 53, 85]

### CΨ definition used

CΨ_pair = Tr(rho_pair^2) * L1_pair / 3 for each adjacent pair, then CΨ_mean = mean over (0,1), (1,2), (2,3), (3,4). For Bell+ on N=2 this reproduces CΨ(t) = f(1+f^2)/6, confirming consistency with [Critical Slowing at the Cusp](CRITICAL_SLOWING_AT_THE_CUSP.md).

### Initial CΨ values

| State | CΨ_mean(0) | CΨ_max(0) | Position |
|-------|------------|-----------|----------|
| Bell+center | 0.417 | 1.000 | above 1/4 |
| psi_opt | 0.073 | 0.155 | far below |
| W5_full | 0.069 | 0.069 | far below |
| sac_tuned_W5 | 0.066 | 0.087 | far below |

psi_opt stands here for its magnitudes, [0.099, 0.239, 0.428, 0.572, 0.651], without the phases of the V2 optimum. This real state overlaps the slow mode by 0.968.

### Crossing analysis

Read on CΨ_mean:

| State | Crosses 1/4? | t_cross | \|dCΨ/dt\| | Dwell prefactor |
|-------|-------------|---------|------------|-----------------|
| Bell+center | YES | 0.258 | 0.542 | 3.69 |
| psi_opt | NO | n/a | n/a | n/a |
| W5_full | NO | n/a | n/a | n/a |
| sac_tuned_W5 | NO | n/a | n/a | n/a |

The mean of Bell+center crosses 1/4 at t = 0.258 with dwell prefactor 3.69, that is 2/|dCΨ/dt| in units of t. (`crossings.json` has 0.551 and 3.63, the slope at the neighbouring grid point t = 0.25.) Behind the mean are two crossings: the pair (0,1), which is |++⟩, starts at 1 and falls through 1/4 at t = 0.199; the Bell pair (2,3) starts at 1/3, rises to 0.501 and falls through at t = 0.767. The other two pairs start at 1/6 and stay below. F59 in `docs/ANALYTICAL_FORMULAS.md` gives a closed-form prefactor for two-sector states. It does not apply here: it is for light alone, without bonds, and its two sectors are not excitation sectors but Pauli strings without X and Y and strings with one fixed number of them, while Bell+center has strings with several such numbers. The 3.69 is a numerical result in units of t, not to be set beside the dimensionless prefactor of F59.

The mean alone would not show that the three single-excitation states never cross, since one pair can cross while the mean stays low. Pair by pair, over all ten pairs and up to t = 20, the largest CΨ is 0.155 for psi_opt, 0.069 for W5_full and 0.109 for sac_tuned_W5.

### Asymptotic states

From the sector populations at t = 0, by the formula above:

| | psi_opt | Bell+center |
|---|---|---|
| Purity | 0.200 = 1/5 | 0.034 = 11/320 |
| SE sector pop | 100% | 18.75% = 3/16 |
| Top populations | each \|e_k> at 20% | \|00000>, \|11111> at 6.25% |

Scripts: `simulations/psi_opt_cusp_trajectory.py` (the trajectories, up to t = 20), `simulations/crossing/one_excitation_at_the_quarter.py` (the crossings pair by pair, the end states). Data: `simulations/results/psi_opt_cusp/`.

---

## The failed unification hypothesis

The investigation started from the hypothesis that the slow Liouvillian eigenmode (which protects psi_opt) and the Mandelbrot cusp (which Bell+ crosses) are the same spectral feature. This was falsified: psi_opt starts far below CΨ = 1/4 and never crosses it.

The initial conclusion was "independent budgets." Tom pushed the analysis further by asking what happens on the other side of the transition. The asymptotic analysis showed where the states end: all of them lose their coherence and keep the populations of their sectors, which is one sector for an SE state and several for the others. This reframed the separation: not independent budgets, but **different exits**, each leading to a different classical ensemble.

### The two-exit table

| | Lens exit (SE states) | Cusp exit (multi-sector states) |
|---|---|---|
| Starting CΨ | below 1/4 for the spread states tested here | above 1/4 for the states with a Bell pair tested here; GHZ_N for N ≥ 3 starts below |
| Crosses cusp? | No, for these; other single excitations do | Yes, for those with a Bell pair |
| Slowest rate in reach, N = 5 | the lens mode, 0.318 | depends on the sectors: 0.167 for 0 and 1, 0.283 for 1 and 2, 0.375 for 2 and 3 |
| Asymptotic state | Maximally mixed in the one sector (N states) | Block-diagonal: maximally mixed in each occupied sector |
| What survives | The sector populations: one, so the excitation count | The sector populations: several |

A state with all its weight in one sector of two or more excitations stands in neither column. It ends maximally mixed in that sector.

---

## CΨ(0) for W_N (analytical)

The reduced density matrix for any pair (a,b) of the W_N state is:

    rho_ab = diag((N-2)/N, 1/N, 1/N, 0) + (1/N)|01><10| + (1/N)|10><01|

This follows from W_N having exactly one excitation shared equally among N qubits. The matrix is the same for all pairs by permutation symmetry.

From this: Tr(rho_ab^2) = (N^2 - 4N + 8)/N^2, L1 = 2/N, Psi = L1/3 = 2/(3N).

**CΨ(0) for W_N = 2(N^2 - 4N + 8) / (3N^3)**

Verified numerically at N=2-10 within machine precision (`simulations/crossing/cpsi_wn_analytical.py`). At N=2 this gives 1/3 (recovering Bell+). At N=3: 10/81 = 0.123. At N=5: 26/375 = 0.069.

**Corollary: W_N states are born below the fold for N >= 3.** The inequality CΨ(0) < 1/4 holds for all N >= 3 (the cubic 3N^3 - 8N^2 + 32N - 64 is positive for N >= 3). The corollary is a statement about W_N at t = 0 and does not extend to single-excitation states in general: (|1_0⟩ + |1_1⟩)/√2 has pair-CΨ = 1/3 on the pair (0,1) at t = 0, and a walker |1_0⟩ on the N = 3 Heisenberg chain (Pauli convention H = J Σ(XX+YY+ZZ), J = 1, γ = 0.05) rises from pair-CΨ 0 to 0.263 on (0,1) at t ≈ 0.31. The [Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) and sector conservation constrain which modes a single-excitation state can reach, not the value of a t = 0 pair reading.

The W_N value itself does not depend on chain, topology, or gamma profile, being read at t = 0. See F62 in `docs/ANALYTICAL_FORMULAS.md`.

---

## Open questions

1. **Boundary states between sheets.** A state with both high CΨ on one pair (approaching 1/4) and slow-mode overlap might straddle the two exits. Two-excitation states with one high-concurrence pair are candidates.

> *Resolved (2026-04-12, V2):* see "Boundary test V2" section above. The overlap depends on the displaced excitation and not on the Bell pair: L_slow reads the SE block, and the Bell pair sits in the others. Straddling is easy (a Bell pair plus an excitation on a site where the slow mode is strong), and the two properties (cusp activity, slow-mode coupling) are decoupled in these states. Largest normalized overlap in the sweep: 14% of psi_opt at N=5, 23% at N=6. A single excitation on the last site does both without a Bell pair, with 28% at N=5.

2. **N-scaling of sector locking.** The SE sector has N states out of 2^N. As N grows, the "classical-but-structured" exit preserves an exponentially shrinking fraction. Does the lens protection scale?

3. **The bifurcation surface.** The cusp is a saddle-node bifurcation of the recurrence (fold catastrophe, codimension 1). The lens exit is a spectral-gap phenomenon, not a catastrophe in the technical sense. Mapping the boundary between the two exits in state space (which initial states land on which asymptotic ensemble) is a geometrical question about the Liouvillian's spectral landscape. The boundary may itself have nontrivial topology for multi-excitation states.

> *Resolved:* with light on every site of a connected graph, which ensemble a state lands on is read off its sector populations at t = 0, and no spectrum enters ([Asymptotic Sector Projection](../../docs/proofs/PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md), consequences 1 and 2).

---

## Files

- `simulations/psi_opt_cusp_trajectory.py` (CΨ trajectory computation)
- `simulations/crossing/one_excitation_at_the_quarter.py` (one excitation: overlap per site, crossings, end purities)
- `simulations/boundary_straddling_sweep_v2.py` and `simulations/results/boundary_straddling_v2/` (the 53 candidates)
- `simulations/crossing/cpsi_wn_analytical.py` (CΨ(0) of W_N)
- `simulations/results/psi_opt_cusp/trajectories.json` (raw data)
- `simulations/results/psi_opt_cusp/trajectories.png` (plot)
- `simulations/results/psi_opt_cusp/crossings.json` (crossing analysis)
- [Concentrator Geometry](../dynamics/CONCENTRATOR_GEOMETRY.md) (lens exit details)
- [Critical Slowing at the Cusp](CRITICAL_SLOWING_AT_THE_CUSP.md) (cusp exit details)
- [Asymptotic Sector Projection](../../docs/proofs/PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md) (proof of sector conservation and of the end states)
- [n_XY Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) (why a single excitation cannot reach the odd modes)
