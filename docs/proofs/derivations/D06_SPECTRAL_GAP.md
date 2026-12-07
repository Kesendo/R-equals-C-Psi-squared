# D6: Spectral Gap and the Time ln(dim)/gap

**What this derivation is about:** The spectral gap (the decay rate of the slowest non-stationary mode, the rate of the late decay) is exactly 2γ in the strong-coupling regime on a graph where that regime exists (decided by the exceptional count, Corollary D.3, below), and the slowest exponential has then fallen to 4^(−N), one part in the number of modes, at the time N·ln(4)/(2γ); how far a run is from its long-time state at that time is read below, at sampled couplings of the open Heisenberg and XY chains at N = 2..5. The gap is NOT independent of the coupling: below an N-dependent threshold in Q = J/γ it is Zeno-suppressed and far smaller.

**Source formulas:** 3 (decay rate bounds); F1 plays no part in the derivation below
**Tier:** 1 above Q*_gap(N), and 1 for the Q → 0 asymptote below it, the leading term of the gap at every N ([Theorem E](../PROOF_WEIGHT1_DEGENERACY.md#the-zeno-end)). Note: Q*_gap(N) is bisected; at N = 2..5 it is identified with an
exact point of F50's exceptional set (closed forms at N = 2, 3, 4, an algebraic number of degree 48
at N = 5; by hand at N = 2, bisection and exact root agreeing at N = 3, 4, 5, and a theorem wherever the 2γ regime
exists, since every mode slower than 2γ is a real mode of a diagonal block), and no lower
bound on min{⟨n_XY⟩ > 0} is derived anywhere for the real modes (the complex ones have ⟨n_XY⟩ ≥ 1). The reading of the time
N·ln(4)/(2γ) against runs (below) claims no tier: its inequalities are proved, their values computed at sampled couplings
**Status:** VERIFIED for Q > Q*_gap(N) (N=2-5, deviation < 1e-14 at Q = 20); below Q*_gap the value 2γ fails and the gap tends to the Zeno asymptote, proved; the time N·ln(4)/(2γ) read against runs at sampled couplings (open Heisenberg and XY chains, N = 2..5)

<!-- STAGE 0 SWEEP RECORD
For the section "The time read against runs", swept 2026-12-05 by two readers (the documents; the code and the typed layer), searched by the primitive (how long a run takes to come within a given distance of its long-time state for every start; a bound on that distance in time; the gap as the late rate against a rate from t = 0; the long-time state; which starts are slowest; other durations built on the same gap), the load-bearing hits then read at their source.
docs/ANALYTICAL_FORMULAS.md: D6 restates the line; F55 is the same reading at the fraction 1/100 (K_death = ln 10, from experiments/dynamics/TRAPPED_LIGHT_LOCALIZATION.md); F3, F4 and F50 hold no statement in time. No store gives the time ln(dim)/gap a source, a distance or a size for it.
docs/proofs/: PROOF_ABSORPTION_THEOREM §5 (the real part as the asymptote of an envelope) and §4.3 (mixing to the steady manifold needs the Q*_gap condition), PROOF_WEIGHT1_DEGENERACY (the count at exceptional couplings: N = 2 defective at γ/J = 2; Theorem A: every complex eigenvalue and every defective one has Re λ ≤ −2γ), PROOF_ASYMPTOTIC_SECTOR_PROJECTION (the long-time state; it addresses no rate of convergence, and reports one run's entry-wise distance from its limit at one time, t = 400, for light on the centre seat), PROOF_MISSING_PHASE_RELAXATION_SCALE (a reciprocal spectral scale of one sector at N = 7, which it does not call a relaxation time of its distances), PROOF_F4_KERNEL_DIMENSION_BY_COMPONENTS (the kernel).
docs/GLOSSARY.md: the two thresholds (the coherence horizon Q*(N) and the gap threshold Q*_gap, of the Heisenberg and of the XY chain) and their units, the XY chain's gap threshold being the horizon's exceptional point on the floor at N = 2 and N = 3; its reserved word "certified" (exact algebra or outward-rounded interval arithmetic), which this section's floating-point bound does not take. docs/WHERE_T_GOES.md: ρ_∞ as the start's orthogonal projection onto the kernel; D6's time among the durations MirrorWorld holds outside its buckets.
experiments/: K_DOSIMETRY (|+⟩^N on the Heisenberg chain, Hamiltonian-dead, its purity in closed form and the dose to a purity target, checked against propagation: the start this section computes in exact arithmetic, read there by purity and here by trace distance); TAU_MAX_SPECTRAL_GAP (a rejected formula; its note on method drops the 1/e time of a coherence and names a purity one's floor that the threshold cannot always reach); CHAIN_GAP_SECTOR_DIAGNOSTIC and hypotheses/F1_DISSIPATION_GAP_PATTERN (gaps smaller than 2γ). reflections/ON_TWO_TIMES: the horizon set by the slowest mode a start overlaps, without a threshold. review/: EMERGING_QUESTIONS EQ-010 holds the sector weights of the long-time state and a later entry restates the gap; nothing on the time.
docs/CAUGHT_ERRORS.md: the entry of 2026-08-20 (the gap 2γ stated without the fence of a uniform rate; the population diagonal puts 0 in the numerical range) and of 2026-11-14 (e^(tL) contracts the Hilbert-Schmidt norm); none against the line itself, which the entry of 2026-08-20 quotes as downstream of the gap.
The OpenArcs registry: f55_cavity_tier_chain (its next step starts at D6's gap), mirrorworld_owns_no_time (D6's time as a duration the world holds), site_resolved_vacuum_block (the fence of a uniform rate).
The typed layer: no Claim for D6; F3DecayRateBoundsPi2Inheritance and F55 on the gap; ExceptionalCouplingSetClaim with ExceptionalCouplingWitness (the threshold as a point of F50's set, N = 2 a defective double root), ZenoEndWitness, CoherenceHorizonWitness, HandoverFloorClaim (the floor crossing of the XY chain) and TwoByTwoExceptionalPointClaim; ingredients of the reading under other objects: PhaseRigidity in Core (the Petermann factors of the eigenmodes of a non-normal L, which CoherenceHorizonWitness uses), an exact steady state in MirrorLocalityBoundWitness, a closed-form long-time state of a Dicke start in KIntermediateAsymptoteQuarterInheritance (F98) and a trace distance between two states in RecordLawWitness; no store states a prefactor of the norm of e^(tL) as such, and LocalGlobalEpLink in Core holds what such a prefactor is made of, the condition number of an eigenvector matrix and a Riesz projector's norm; the distance of a run from its long-time state is held as a share and not as a trace distance, with no size attached: DZeroDecomposition in Diagnostics (ρ_d0 the long-time state) with MemoryAxisRho.MemoryFraction, printed along a run by the exploration test F80LiftDynamicsExploration and tabulated as "Memory / total" in docs/water/PROTON_WATER_CHAIN. compute/MirrorWorld: Formulas.D6_MixingTime, pinned as the formula. simulations/: verify_derivations.py prints the time; simulations/framework's d_zero_decomposition builds the long-time state. fw.Confirmations: nothing on the time; ibm_ep_onset_may2026 names the 1/N long-time value of a dephased single-excitation walk and says its Part A hardware does not test that asymptote.
For the third bound, swept 2026-12-06 by the primitive (a bound on the trace distance through the Choi matrix; the diamond norm; Watrous' program; a dual point Z ⪰ J): experiments/verification/THE_MEASURED_GENERATOR.md with simulations/measured_generator_samach_fig8.py, the same program on a difference of two fitted channels, and experiments/README.md's row for it; docs/CAUGHT_ERRORS.md, the entries of that landing and of this section's (where the bound was reported by a reader and left open); docs/ANALYTICAL_FORMULAS.md, docs/GLOSSARY.md, docs/proofs/, the OpenArcs registry and fw.Confirmations: no diamond norm; the typed layer: no diamond norm, and a Choi matrix in other roles (SodiumExperimentInStringsWitness, a test that a map is no pulse; CrossoverMirrorSqrtNinetyClaim, a Choi rank), none as a norm; the measured generator's sweep record holds the repository's other uses of the word Choi, none of them a distance between channels.
Adjacent, checked: the third bound here and the Fig. 8 reading of the measured generator are one program on two maps, a difference of two fitted channels there and of e^(tL) and its long-time projection here, and the two pages now point at each other (this section's paragraph, that page's sweep record); F55 and this time are one reading at two fractions, and F55 derives from D6's gap only; K_DOSIMETRY's start is the exact start here, PROOF_ABSORPTION_THEOREM §5 already points to it, and TAU_MAX_SPECTRAL_GAP does not cite it; the defective point of PROOF_WEIGHT1_DEGENERACY at N = 2 is this page's threshold Q*_gap(2) = 1/2, and the glossary's exceptional point on the floor is the XY chain's threshold at N = 2 and N = 3.
-->

## Derivation

From F3: above the coupling threshold Q*_gap(N) the minimum nonzero decay rate is
2*gamma (w=1 modes).

    Spectral gap = min{|Re(lambda)| : lambda != 0} = 2*gamma      (Q > Q*_gap(N))

Note what does NOT establish this. F50 counts the modes sitting AT 2*gamma; that
is existence, not minimality. The minimum is a separate fact, and it is the one
that fails below threshold.

Measured Q*_gap(N) by bisection at gamma = 0.05: 0.5000 (N=2), 0.8002 (N=3),
1.3422 (N=4), 1.8194 (N=5). The chain's smallest exceptional gamma/J of F50, where
a real eigenvalue -2*gamma from a diagonal joint-popcount block (p,p) sits on the line,
is known exactly
([the count at exceptional couplings](../PROOF_WEIGHT1_DEGENERACY.md#the-count-at-exceptional-couplings),
gate [`f50_exceptional_couplings.py`](../../../simulations/spectral/f50_exceptional_couplings.py) G6),
and at N = 2..5 it is 1/Q*_gap(N): by hand at N = 2, and at N = 3, 4, 5 the exact root agrees
with the six decimals the bisection prints, with the spectrum checked on both sides of it at
relative offset 10⁻⁶. The identification is a consequence of F50 together with
[the count as a plane crossing](../PROOF_WEIGHT1_DEGENERACY.md#the-count-as-a-plane-crossing): every mode
slower than 2γ is a real, semisimple mode of a diagonal block, never a complex pair, and it leaves the
half-plane above the line only at a point of E, so wherever the 2γ regime exists its threshold is 1/min E(N, G). The regime exists exactly when every block's count is full, #E_p = C(N, p) − c_p (Corollary D.3 there, of the inertia identity, Theorem D), which on the chain is proved through N = 5 and read in float at N = 6 and at the Hamiltonian end through N = 16, on the uniform XY chain proved at every N, and fails on the N = 4 ring and K₄ and, under Heisenberg coupling, on the N = 4 star (the XY star at N = 4 has it, its debts zero, the outlier of [THE_STAR_FROZEN_SEAM](../../THE_STAR_FROZEN_SEAM.md); gate I6 of [`f50_inertia_identity.py`](../../../simulations/spectral/f50_inertia_identity.py)).
That gives closed forms at N = 2, 3, 4: Q*_gap(2) = 1/2, Q*_gap(3) = √((1 + √17)/8)
= 0.800243, Q*_gap(4) = 1/x₀ = 1.342243 with x₀ = 0.745022 the smallest positive root
of 9x¹² + 132x¹⁰ + 68x⁸ − 1696x⁶ − 2240x⁴ + 1280x² + 256 (x = gamma/J); at N = 5, Q*_gap(5) = 1/0.549647 = 1.819350 with 0.549647 a root of a degree-48 polynomial from the (2, 2) block. Q*_gap is a function of the Hamiltonian as well: the
same bisection on the XY chain gives 0.7071 (N=3), 0.9393 (N=4), 1.1861 (N=5).
Q*_gap is independent of gamma, since gap/gamma depends on Q alone.

As Q -> 0 the gap approaches

    Spectral gap -> 2*(1 - cos(pi/N)) * 2*J^2/gamma               (Q -> 0)

Zeno suppression: strong dephasing freezes the transport that would give a mode
its light. The populations then relax under the Laplacian of the exclusion graph,
which is the spin-½ ferromagnet Σ_b(1 − SWAP_b) for every anisotropy, and on the
chain, as on every tree, its gap in every popcount block 1 ≤ p ≤ N − 1 is that of block p = 1, the path's, so
at uniform γ and J this asymptote is the gap of L as Q → 0 at every N
([the Zeno end](../PROOF_WEIGHT1_DEGENERACY.md#the-zeno-end),
gate [`f50_zeno_end_ferromagnet.py`](../../../simulations/spectral/f50_zeno_end_ferromagnet.py), live at `inspect --root zeno`),
reached in every block 1 ≤ p ≤ N − 1 by the same density wave Σ_l cos(π(l − ½)/N)·n_l, l = 1, …, N;
under a positive profile of rates and couplings the bonds carry the weights 4J_b²/(γ_i + γ_j)
and the gap is that weighted chain's. At N = 3, γ = 0.3, J = 0.001 the gap is 1.1·10⁻⁵ of 2γ. This is an
asymptote, not a second regime covering (0, Q*_gap). It is good to about 1% only for
Q ≲ 0.1, and near Q*_gap it fails badly and not even in one direction: at 98% of
Q*_gap the measured/predicted ratio is 1.67 (N=2), 1.43 (N=3), 0.91 (N=4), 0.77
(N=5), so the asymptote undershoots at small N and overshoots from N=4 on. In
between neither closed form applies and the gap is a number one computes.

Above threshold the gap determines:
- The slowest decoherence timescale: tau_slow = 1/(2*gamma)
- The time at which the slowest exponential has fallen to one part in dim = 4^N,
  the number of modes:

    e^(-gap * t_D6) = 4^(-N)   at   t_D6 = (1/gap) * ln(dim) = N*ln(4) / (2*gamma)

  [F55](../../ANALYTICAL_FORMULAS.md#f55)'s K_death = ln(10) is the same reading at the
  fraction 1/100 and does not grow with N; t_D6 grows linearly with N because its
  fraction shrinks with N.

Above Q*_gap(N), on a graph where the regime exists (above), and within the
number-conserving XY/Heisenberg family, the gap is 2*gamma. The THRESHOLD is
not H-independent (see the XY values above), and off that family the value fails
outright: a generic real symmetric H has a one-dimensional kernel and no
2*gamma level at all.

## The time read against runs

What t_D6 says about a run needs a target, a distance and a size ε for that distance. The target is
not one steady state: the kernel is (N+1)-dimensional, spanned by the popcount-sector
projectors P_w: with Z light on every site the kernel is the diagonal operators that
commute with H ([WHERE_T_GOES](../../WHERE_T_GOES.md)), a diagonal operator commutes with the
hopping exactly when it takes one value on every set of configurations the hops connect,
and on a chain with J ≠ 0 those sets are the popcount sectors, with or without the ZZ term
(for the Heisenberg Hamiltonian this is F4's kernel-dimension extension, proof:
[kernel dimension by components](../PROOF_F4_KERNEL_DIMENSION_BY_COMPONENTS.md); the gate
below counts N + 1 kernel rates at each of its scan points). A run tends to ρ_∞, the
Hilbert-Schmidt-orthogonal projection of its start onto that span
(the same page; for the Heisenberg
Hamiltonian the sector projection of
[PROOF_ASYMPTOTIC_SECTOR_PROJECTION](../PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md), which
addresses no rate of convergence). The distance here is the trace distance
T(t) = ½·‖ρ(t) − ρ_∞‖₁.

The gap is the rate of the late decay, not a rate that holds from t = 0. A start on the
diagonal has no X or Y letter and pays the light nothing at first. And at N = 2 the
threshold Q = 1/2, on the boundary of the condition Q > Q*_gap, is a defective point on
the gap itself ([the count at exceptional couplings](../PROOF_WEIGHT1_DEGENERACY.md#the-count-at-exceptional-couplings):
"At γ/J = 2, both for N = 2 and on the N = 4 ring, the extra modes are defective"), and
of such a point [the Absorption Theorem's proof](../PROOF_ABSORPTION_THEOREM.md), §5,
says "Re λ is the asymptote of an envelope, not the envelope": from |01⟩ the distance
there is T(t) = ½·√((1 + 2γt)² + (2γt)²)·e^(−2γt), which is 0.1463 at t_D6. The XY
chain's threshold at N = 3 is such a point too ([GLOSSARY](../../GLOSSARY.md), on the XY
gap threshold at N = 2 and N = 3: "the pair's darker real branch reaches the floor at
the EP itself").

One bound holds for every start at once. Since e^(tL) and the orthogonal projector P
onto the span both fix ρ_∞, ρ(t) − ρ_∞ = (e^(tL) − P)(ρ₀ − ρ_∞), and with
‖ρ₀ − ρ_∞‖₂ ≤ 1 and ‖A‖₁ ≤ 2^(N/2)·‖A‖₂

    T(t) <= (1/2) * 2^(N/2) * ||e^(tL) - P||

with the operator norm on Hilbert-Schmidt space. That norm is never below e^(−gap·t),
e^(λt) being an eigenvalue of e^(tL) − P for every eigenvalue λ ≠ 0 of L (P kills its
eigenvector, the kernels of L and of L† being the same). A second bound uses that L keeps
the popcounts of ket and bra, so that e^(tL) − P falls into blocks E_ab:

    T(t) <= lambda_max(K),   K_aa = (1/2) * ||E_aa|| * sqrt(C_a - 1),   K_ab = (1/2) * sqrt(min(C_a, C_b)) * ||E_ab||

with C_a = C(N, a) and K a symmetric matrix of N + 1 rows, derived in the header of
[`d6_time_reading.py`](../../../simulations/d6_time_reading.py). A third bound reads the Choi
matrix J = Σ_ij E(|i⟩⟨j|) ⊗ |i⟩⟨j| of E = e^(tL) − P. E(ρ₀) = ρ(t) − ρ_∞ is Hermitian and
traceless, so T is the largest Tr(M·E(ρ₀)) over 0 ≤ M ≤ I, and that trace is
Tr((M ⊗ ρ₀ᵀ)·J); for any Z ⪰ 0 with Z ⪰ J

    T(t) <= lambda_max(Tr_out Z)

The least value this takes over such Z is, by Watrous' duality (not derived here), half the
diamond norm of e^(tL) − P, a difference of two channels (P is one,
ρ ↦ Σ_w Tr(P_w ρ)·P_w/C(N, w)): the dual side of the semidefinite program that
[`measured_generator_samach_fig8.py`](../../../simulations/measured_generator_samach_fig8.py)
runs for [the measured generator](../../../experiments/verification/THE_MEASURED_GENERATOR.md#what-the-papers-fig-8-decides).
Since e^(tL) − P annihilates the trace of every operator, that value bounds starts entangled
with an ancilla as well. The gate takes Z = J₊, the positive part of J, which needs no solver, and solves the program where J₊ leaves 1/100 undecided, on the
C(2N, N) pairs of output and input configurations with equal popcount, off which J vanishes;
each point is read on the full space after a shift that leaves Z − J and Z without a negative
eigenvalue, never at the solver's own value. That gate evaluates the three
bounds in floating point at t_D6 on the open Heisenberg and on the open XY
chain, at twenty couplings from 1.0001 to 40 times the threshold, beside ten starts, seven
named and three random pure states (two of the named coincide at N = 2 and N = 3), and a
search over pure starts that begins from them and from ten more random ones. At t_D6
above the threshold the least the norm can be is 4^(−N); at the scan points it lies between
1 and 11.4 times that, and is 1.0000 times it at 65 of the 160 (twenty couplings, two chains,
four N). The second bound is the smaller of the first two at the couplings nearest the threshold
and not at all of them, and the third, at Z = J₊, is below both at every scan point. Each
bound's largest value over those couplings, rounded up, each
at the coupling nearest the threshold (at N = 2 the two Hamiltonians differ by a function
of the popcount, and the two chains are one reading):

| N | Heisenberg, first bound | by blocks | by the Choi matrix, Z = J₊ | XY, first bound | by blocks | by the Choi matrix, Z = J₊ |
|---|-----------|----|----|-----------|----|----|
| 2 | 0.3575 | 0.1892 | 0.1806 | 0.3575 | 0.1892 | 0.1806 |
| 3 | 0.1319 | 0.0803 | 0.0506 | 0.1864 | 0.1073 | 0.0708 |
| 4 | 0.0385 | 0.0230 | 0.0125 | 0.0816 | 0.0480 | 0.0260 |
| 5 | 0.0112 | 0.0077 | 0.0031 | 0.0313 | 0.0183 | 0.0080 |

At the threshold itself, where it is a defective point (N = 2 on both chains, N = 3 on
the XY chain), the norm the gate computes equals the larger singular value of the 2×2 block the hand
formula above comes from, e^(−x)·[[1 + x, x], [−x, 1 − x]] with x = 2γt, which is
(x + √(1 + x²))·e^(−x); the XY chain at N = 3 has such a block on the plane the glossary
names for N = 2 and 3 ("the plane spanned by |0⟩⟨0| − |N−1⟩⟨N−1| and its commutator with
the hopping closes entry-wise"). At t_D6, x = N·ln 4, the first bound is 0.35750 and 0.18642.

Read as "every start is within ε of its long-time state at t_D6":

- **ε = 1/4.** Holds for every start at each of the twenty couplings: the bound by blocks
  is below 1/4 at every scan point. The first bound is too for N = 3, 4, 5, and at N = 2
  exceeds 1/4 at the six couplings up to 1.1 times the threshold; the search over pure
  starts finds at most 0.179 at N = 2.
- **ε = 1/100.** Fails at N = 2 and N = 3, and at N = 4 near the threshold: on the
  Heisenberg chain at the three couplings up to 1.01 times it, on the XY chain at the five
  up to 1.05. On the Heisenberg chain with one rate on every site, as here, |+⟩^N
  commutes with H along its whole run ([K_DOSIMETRY](../../../experiments/gamma/K_DOSIMETRY.md)),
  ρ(t) = ⊗(I + g·X)/2 with g = e^(−2γt), and its trace distance to ρ_∞ = I/2^N is the
  total variation between N coins of bias g and N fair ones. At t_D6, where
  g = 4^(−N), that is exactly 33/1024 at N = 2 and 12287/1048576 = 0.0117 at N = 3,
  at every Q. On the XY chain one of the ten starts exceeds 1/100 at each of the twenty
  couplings for N = 2 and N = 3. At N = 4 the ten starts are not enough: on the XY chain
  the start |1100⟩ exceeds 1/100 at the four couplings up to 1.02 (0.0193 at 1.0001 times
  the threshold), and a search over pure starts (an alternating maximisation,
  described in the gate's header; what it finds is a start, never a bound) adds 1.05 there,
  with 0.0143, and on the Heisenberg chain the three couplings, with 0.0116 at 1.0001 (these
  three values rounded down), none
  of the ten starts exceeding 1/100 on that chain at N = 4. At every other coupling of N = 4
  and at every coupling of N = 5 one of the three bounds, the third at Z = J₊ or at the program's
  point, is at most 1/100, so 1/100 holds there for every start: J₊ decides all of them but one, Heisenberg at N = 4 and 1.02 times the
  threshold, where the program's point gives 0.00975 (rounded up) beside the search's start
  at 0.009746 (rounded down). At each of the 160 scan points either a start is found above
  1/100 or a bound is at or below it.

Both ε are trace distances: this 1/4 is not the CΨ quarter, and this 1/100 is a distance
where F55's 1/100 is the fraction left of the slowest exponential. Apart from the exact values of |+⟩^N, the comparisons
are of floating-point values; the nearest a compared value comes to its ε is 0.00988 against
1/100, and the gate checks that none lies within its tolerance of its ε, a
tolerance at the scale of the propagation's rounding and not a proven bound on it.

How long a start takes to come within a fixed ε is a different number from t_D6. For
|+⟩^N on the Heisenberg chain the dose K = γt at which T falls to 1/4 (T never rises
along a run: e^(tL) is positive and keeps the trace, so it contracts the trace norm, and
it fixes ρ_∞) is 0.441, 0.529,
0.603, 0.634 at N = 2..5 and 1.952 at N = 1000, where N·ln(4)/2 is 693; at the seven
N the gate reads (2, 3, 4, 5, 10, 100, 1000) it lies between 0.22 and 0.27 above ln(N)/4. The normal approximation of the two
coin counts gives that difference as −½·ln(2Φ⁻¹(5/8)) = 0.2253 at large N, Φ the standard
normal distribution function; at N = 1000 it is 0.2252. The 693 is the formula's value:
on the Heisenberg chain the 2γ regime is proved through N = 5 ([F55](../../ANALYTICAL_FORMULAS.md#f55), Valid for). Whether some start needs a time that
grows faster with N than this one's ln(N)/4, along couplings above the threshold, is not
known here.

## Numerical verification

| N | Gap (numerical) | Gap (formula) | Deviation |
|---|----------------|--------------|-----------|
| 2 | 0.1000000000   | 0.1000000000 | < 4e-16   |
| 3 | 0.1000000000   | 0.1000000000 | < 2e-15   |
| 4 | 0.1000000000   | 0.1000000000 | < 6e-15   |
| 5 | 0.1000000000   | 0.1000000000 | < 1e-14   |

(gamma = 0.05, J = 1.0 for all tests, i.e. Q = 20, far above every Q*_gap(N). The
same script at the repository's canonical Q = 1.5 reports "VERIFIED for N in
[2, 3, 4] at Q = 1.50 (N in [5] below threshold, gap != 2*gamma there)", and at Q = 0.4
"NOT APPLICABLE (Q below every threshold; nothing tested)". The 1e-14 deviations above are a
strong-coupling result, not a universal one.) The gate of the time reading finds the
smallest nonzero rate at 2γ, within its tolerance, at each of its 160 scan points, from
1.0001 to 40 times the threshold on both chains at N = 2..5, and below 2γ by more than
that tolerance at 0.9999 times each threshold.

Script: [`simulations/verify_derivations.py`](../../../simulations/verify_derivations.py) for the gap;
[`simulations/d6_time_reading.py`](../../../simulations/d6_time_reading.py) for the time read against runs
(results in `simulations/results/d6_time_reading.txt`; it needs cvxpy with the Clarabel solver).

## Replaces

Numerical search for the smallest nonzero eigenvalue, provided Q > Q*_gap(N). In
that regime the late decay rate needs only gamma, and t_D6 only N and gamma; below
it the rate needs J as well, and N·ln(4)/(2γ) is no longer ln(dim)/gap.

See [the Absorption Theorem proof](../PROOF_ABSORPTION_THEOREM.md) section 4.3
and [`simulations/spectral/absorption_ladder_regimes.py`](../../../simulations/spectral/absorption_ladder_regimes.py).
