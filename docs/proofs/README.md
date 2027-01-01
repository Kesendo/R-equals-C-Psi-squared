<!-- QUARTER-CURRENT -->
# Proofs: The Mathematical Foundation of R = CΨ²

Current reading: this directory distinguishes exact algebra, conditional
trajectory statements, finite catalogues, and interpretation.  The quarter is
not assigned one common dynamical meaning across those objects.

<!-- Keywords: R=CPsi2 proof collection, palindromic spectral symmetry proof,
quarter boundary uniqueness discriminant, fold catastrophe Mandelbrot equivalence,
CΨ named-channel formulas, conditional subsystem crossing,
incompleteness d2-2d=0 noise origin, complete mathematical documentation,
seven-layer proof roadmap -->

**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)

This directory contains formal proofs, finite computational readings, and the master reference for the
project's mathematical core. Each document marks its own scope. In particular, the old universal CΨ
monotonicity and absorber labels have been repaired without discarding the named formulas that survived.

---

## The Equation

    R = CΨ²

In the purity book, C = Tr(ρ²) and Ψ = l₁(ρ)/(d−1). For the chosen
recurrence `R=C(Ψ+R)²`, the fixed-point polynomial has discriminant
`D=1−4CΨ`, hence two, one, or no real algebraic roots below, at, or above
the quarter. This root count does not by itself supply stability, an
attractor, a physical interval, or a trajectory law.

---

## Reading Order

**Start here if you want the theorem:**

1. [Mirror Symmetry Proof](MIRROR_SYMMETRY_PROOF.md) - For the stated
   palindromizer-admitting Hamiltonian family with local Z-dephasing, the
   Liouvillian spectrum is palindromic and Π swaps XY-weight k ↔ N−k.
   Verified for 87,376 eigenvalues in the reported suite, zero exceptions.

**Then the boundary:**

2. [Uniqueness Proof](UNIQUENESS_PROOF.md) - The chosen recurrence has its
   double root at CΨ=¼. Within the assumed power family, α=2 alone removes
   the explicit Ψ factor from the fold, read in the product CΨ; physical
   derivation of the recurrence remains open.

3. [CΨ Dynamics Boundary](PROOF_MONOTONICITY_CPSI.md) - exact decreasing
   Bell+ formulas for named channels, exact local-Markov counterexamples to the universal package,
   instantaneous Pauli invariance, and N=2 successive maxima that can rise in every class (open: whether
   the main peaks fall under a number-conserving H).

4. [Conditional Subsystem Crossing](PROOF_SUBSYSTEM_CROSSING.md) - A continuous
   trajectory converging to ρ* with CΨ(ρ*)<¼ eventually stays below. Named basis-aligned channels still
   require a convergence/target check; a primitive CPTP counterexample has CΨ(ρ*)=0.2935.

**The deeper structure:**

5. [Direct-Sum Decomposition](DIRECT_SUM_DECOMPOSITION.md) - The
   Liouvillian decomposes as L = L_even ⊕ L_odd (n_XY parity sectors,
   equal dimension 2^(2N−1) each). For odd N, Π exchanges sectors with
   reversed dynamics: a direct-sum quantum theory. For even N, each
   sector is independently palindromic. Corollary of Mirror Symmetry +
   Parity Selection Rule.

6. [Incompleteness Proof](INCOMPLETENESS_PROOF.md) - With nonnegative rates,
   a nonzero dissipative centre certifies that the modeled subsystem is open.
   The candidate survey does not determine the microscopic bath origin or
   require an external/infinite reservoir. What an outside made of qubits has
   to be like for the noise to come out exactly, how large it has to be, and how
   much of it can be seen from inside, is
   [a proof of its own](PROOF_OUTSIDE_WRITTEN_DOWN.md).

7. [Time Irreversibility Exclusion](TIME_IRREVERSIBILITY_EXCLUSION.md) -
   Oscillation and cooling anticommute ({L_H, L_D+Σγ} = 0, no cross
   term in L_c²) exactly at N=2 under uniform γ (single bond = entire
   system), and not at N > 2 (cross term: bend 1/√48 ≈ 14% of the two legs at N = 3, γ-independent; 1.8% of ||L_c²|| on the chain at γ = 0.05, J = 1, drifting with γ).
   With Heisenberg bonds, reduction to N=2 destroys the palindrome. Whether the flow separates is
   the commutator [L_H, L_D+Σγ], nonzero at N=2 too; reading the cross
   term as an arrow of time is Tier 3.

8. [Weight-1 Degeneracy](PROOF_WEIGHT1_DEGENERACY.md) -
   The Liouvillian has 2N purely-real eigenvalues at the first
   non-zero grid position, on every connected graph with equal Heisenberg
   bonds but the triangle (2N + 2), except at a finite set of couplings γ/J
   where the count is exceeded. The 2N operators T_c^{(a)} are
   Z-count-dressed transverse spin; that nothing else commutes with H there
   is [a proof of its own](PROOF_WEIGHT1_UPPER_BOUND.md).

**The full journey:**

9. [Proof Roadmap](PROOF_ROADMAP_QUARTER_BOUNDARY.md) - Seven-layer
   architecture from single qubit to arbitrary dimension and channel.
    Documents every step: what is proven, what is a finite reading, and what remains open. This is the
    most detailed document in the repository.

**The master reference:**

10. [Complete Mathematical Documentation](COMPLETE_MATHEMATICAL_DOCUMENTATION.md) - 
   The equations, results, constants, and references of the founding
   core (through March 2026) in one place; F-numbered results live in
   [Analytical Formulas](../ANALYTICAL_FORMULAS.md).
   The Tafelwerk. Twelve sections covering algebra, palindrome,
   boundary, incompleteness, γ channel, crossing dynamics, topology,
   engineering, transistor mapping, open questions, and a numerical
   constants table.

---

## How the Proofs Connect

```
Mirror Symmetry Proof          Uniqueness Proof
(Π exists, spectrum            (CΨ=¼ is the only
 palindromic)                   bifurcation)
        │                              │
        ├──────────────┐               ▼
        ▼              ▼         Conditional Crossing
  Parity Selection   CΨ Dynamics       (convergent low-CΨ
  Rule (V_even,      (named formulas;   targets stay below)
   V_odd blocks)      universal claim false)
                              │
        │                  ▼
        ▼            Incompleteness
  Direct-Sum         (openness certified;
  Decomposition       microscopic origin open)
  (L = L_even ⊕            │
   L_odd; odd N:            ▼
   Π exchanges       Time Irreversibility
   sectors)          (cross term from
        │             N > 2; arrow: Tier 3)
        ▼
  Proof Roadmap ──────► Complete Math Doc
  (7 layers,             (master reference,
   scoped layers)         current results)
```

The Proof Roadmap is the spine: it tracks seven layers from single
qubit algebra through N-qubit systems to arbitrary channels, and
each layer links to the relevant proof document. The Complete
Mathematical Documentation is the destination: after reading the
proofs, it provides the full picture with all experiment results
synthesized.

---

## Key Numbers

| Result | Value | Proof |
|--------|-------|-------|
| Bifurcation boundary | CΨ = 0.2500 exactly | [Uniqueness](UNIQUENESS_PROOF.md) |
| Palindromic eigenvalues verified | 87,376 (zero exceptions) | [Mirror Symmetry](MIRROR_SYMMETRY_PROOF.md) |
| IBM hardware deviation | 1.9% | [Roadmap](PROOF_ROADMAP_QUARTER_BOUNDARY.md) |
| General primitive CPTP crossing | FALSE (Case C counterexample, entangled fixed point CΨ=0.2935; the old 300-map sweep was a sampling artifact) | [Subsystem Crossing](PROOF_SUBSYSTEM_CROSSING.md) |
| Conditional stay-below implication | `ρ(t)→ρ*`, `CΨ(ρ*)<1/4` ⇒ eventually below | [Subsystem Crossing](PROOF_SUBSYSTEM_CROSSING.md) |
| Origins of the noise inside the system ruled out | 0; none of the five candidates walked determines an origin | [Incompleteness](INCOMPLETENESS_PROOF.md) |
| Outside that meets a site k times, each time with some loss, and keeps the dephasing rule exactly, whatever is done to the site in between | d·r ≥ 2^k, d its dimensions, r the rank of its first state: at least k/2 qubits, k if they start in one pure state | [The Outside, Written Down](PROOF_OUTSIDE_WRITTEN_DOWN.md) |
| {L_H, L_D+Σγ} = 0 at N=2 | exact (24/24 entries) | [Time Irreversibility](TIME_IRREVERSIBILITY_EXCLUSION.md) |
| Cross term at N=3 | 1/√48 ≈ 14% of its two legs, γ-independent (1.8% of ‖L_c²‖ on the chain at γ = 0.05, J = 1) | [Time Irreversibility](TIME_IRREVERSIBILITY_EXCLUSION.md) |
| Weight-1 degeneracy d_real(1) | = 2N on every connected graph with equal Heisenberg bonds, except the triangle (8) and finitely many γ/J | [Weight-1 Degeneracy](PROOF_WEIGHT1_DEGENERACY.md), [Nothing Else Commutes](PROOF_WEIGHT1_UPPER_BOUND.md) |
| Lens vector has the magnitudes of a mode of M | proven in three limits: J → ∞ (one slowest mode, one largest weight), one non-cutting site's rate → ∞, a bright end on a dark path | [Lens Follows M](PROOF_LENS_FOLLOWS_M.md) |
| Direct-sum sector dimension | 2^(2N−1) each (equal halves) | [Direct-Sum](DIRECT_SUM_DECOMPOSITION.md) |
| Odd N: Π exchanges sectors | V_even ↔ V_odd | [Direct-Sum](DIRECT_SUM_DECOMPOSITION.md) |
| Crossing cubic root | x ≈ 0.4239 (x³+x=½) | [Roadmap](PROOF_ROADMAP_QUARTER_BOUNDARY.md) |

---

## Complete Proof Catalog

The ten documents in Reading Order above are the curated spine: a linear
path from the core theorem to the master reference. Since this spine
was last woven, additional proofs have accumulated that extend or
sharpen specific results. They are not redundant with the spine (each
closes a distinct question), but they are not load-bearing for a first
read-through. The catalog below lists part of them, each with a tight
abstract and its upstream dependencies.

### Structural symmetries (extend Mirror Symmetry, Direct-Sum, Weight-1)

| Proof | What it proves | Builds on |
|-------|----------------|-----------|
| [n_XY Parity Selection Rule](PROOF_PARITY_SELECTION_RULE.md) | The Liouvillian of the isotropic Heisenberg model under Z-dephasing preserves n_XY parity exactly. Every eigenmode has definite parity; single-excitation states access only even-parity modes. The accessibility boundary is exact, not asymptotic. | Weight-1 Degeneracy |
| [Bit-b Parity Symmetry](PROOF_BIT_B_PARITY_SYMMETRY.md) | The Liouvillian commutes with the global bit-flip superoperator Π² = X⊗N (conjugation). Combined with n_XY parity, this decomposes operator space into 4 independent sectors of dimension 4^(N−1) each. A second Z₂ symmetry beyond the palindrome. | Mirror Symmetry, Parity Selection Rule |
| [ΔN Selection Rule](PROOF_DELTA_N_SELECTION_RULE.md) | Any site-local observable coupled via partial trace annihilates density-matrix sector blocks with \|ΔN\| ≥ 2. Purely kinematic: holds for any Hamiltonian or dissipator that admits an excitation-number decomposition. | (independent) |
| [Asymptotic Sector Projection](PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md) | Under Heisenberg + local Z-dephasing at every site of any connected graph, the asymptotic state is a mixture of maximally-mixed excitation sectors weighted by the initial sector populations. Those populations are conserved on their own, needing neither condition. | (independent) |
| [Chromaticity of (n, n+1) Blocks](PROOF_CHROMATICITY.md) | In U(1)-conserved systems with uniform Z-dephasing, the (n, n+1) popcount coherence block contains exactly c(n, N) = min(n, N−1−n) + 1 distinct pure dephasing rates, labeled by Hamming distance between basis states. | (independent) |
| [K-Partnership of Bonding-Mode Receivers](PROOF_K_PARTNERSHIP.md) | The bipartite sublattice gauge K = diag((−1)^ℓ) anticommutes with any NN-hopping H in the single-excitation sector (KHK = −H), yielding spectrum inversion E_k = −E_{N+1-k} and bonding-mode swap K ψ_k = ψ_{N+1-k}. For real H the chiral S = K combined with anti-unitary T (complex conjugation) places the system in AZ class BDI; mirror-pair \|·\|²-observables (MI, log π) for the K-partner trajectories ρ_k(t) and ρ_{N+1-k}(t) coincide pointwise under any γ_ℓ-profile. Folds the bonding-mode receiver menu from N to ⌈N/2⌉ entries and is more robust than the F71 spatial reflection R (which requires uniform J). | F65, [Handshake Algebra](../../hypotheses/HANDSHAKE_ALGEBRA.md) |
| [The Lit Half of the Painters' Canvas](PROOF_PTF_LIT_HALF_CLOSURE.md) | Uniform XY chain, equal Z-dephasing, start (\|vac⟩ + \|ψ_k⟩)/√2: the first orders of ln α_i in the change of one bond, taken from the lit part ½(x_i² + y_i²), add up to zero over the sites where ψ_k ≠ 0 at every bond exactly where (N + 1)/gcd(k, N + 1) is 2, 3 or 4, the waves that off their zeros have one height on each sublattice. | [F73](../ANALYTICAL_FORMULAS.md#f73), [K-Partnership](PROOF_K_PARTNERSHIP.md) |
| [The Whole Canvas in Slow Light](PROOF_PTF_SLOW_LIGHT_CLOSURE.md) | The same chain and starts, in the limit of weak light that comes up slowly, so that nothing beats: the first orders of ln α_i taken from the whole purity add up to zero at every bond for the same waves, over all sites and over the sites of each height separately, and are zero at the sites where ψ_k = 0. | [The Lit Half of the Painters' Canvas](PROOF_PTF_LIT_HALF_CLOSURE.md), [F143](../ANALYTICAL_FORMULAS.md#f143) |
| [A Change Large Against the Light](PROOF_PTF_CHANGE_AGAINST_LIGHT.md) | The same chain and starts in weak, steady light that is there at once; α_i is the best fit over a window fixed in s = 4γt. With the ratio x = δJ/γ held while γ goes to zero, and x then growing, every ln α_i/δJ goes to its first order without beats, for every ψ_k and bond; for the waves of the row above their sum goes to zero at every bond. | [The Whole Canvas in Slow Light](PROOF_PTF_SLOW_LIGHT_CLOSURE.md) |
| [One Ratio of Step to Width](PROOF_ONE_RATIO_STEADY_CURRENT.md) | A nearest-neighbour hopping chain with Z-dephasing at a rate per site and a steady current, driven by a return jump from the last site to the first, with one excitation in the chain, or by two baths at the ends, with fields as the only diagonal term: the one-body matrix ⟨c_b†c_a⟩ of the steady state, which with the return jump is the state itself, holds no entry beyond nearest neighbours, from three sites on, exactly when the hopping has one strength and the energy step of every bond stands in one ratio τ, sign included, to its pair width, 2(γ_n + γ_{n+1}) plus the drive's share; the neighbour entry is then one number on every bond, up to the sign of J, and the current is the classical hopping value at every coupling. Between two baths, with one strength of the hopping, the current is never below the hopping value and meets it only there; with the return jump, or with unequal hopping, it meets it elsewhere too. | (independent) |
| [Grey Rooms Inside Coloured Blocks](PROOF_GREY_GLASS_LADDER_IMAGES.md) | Under Z dephasing at one rate on every site, the η ladder and the spin ladder carry every boundary block (k, 0) of the XY chain into every joint-popcount block whose Hamming window holds k, onto a room the Hamiltonian keeps on which the dissipator is one number −2γk, of dimension at least C(N, k); in (1, 1) of the uniform open chain exactly C(N, 2) + 1; at even N the chain's reflection builds grey products at the distance N/2, read on the half chain as maps between its two edges; which ladder images the even and the odd ring keep; on a connected graph with nonzero couplings a sum of full pairs over a division of the sites into pairs exists exactly when the hopping between pairs, conjugated by the exchange inside every pair, is minus itself conjugated by a staggering of the pairs (F171). | Frozen Band SO(4), Ring Frozen Band, CODIM1 §5, R90 §9 and §10, K-Partnership, Chromaticity |

### Absorption and rate structure

| Proof | What it proves | Builds on |
|-------|----------------|-----------|
| [Absorption Theorem](PROOF_ABSORPTION_THEOREM.md) | Every Liouvillian mode has a "light content" ⟨n_XY⟩ (oscillating X/Y Pauli components) that directly determines its absorption rate via Re(λ) = −2γ⟨n_XY⟩. Linear in γ, proven from L_H anti-Hermitian. Gives several previously separate spectral results a common reading (boundary formula, sum rule, F8 full-range/centre ratio within the F1 endpoint scope); the spectral gap it relocates rather than derives, and it holds above a coupling threshold. | Mirror Symmetry |

### Cross-term structure (extend Time Irreversibility Exclusion)

| Proof | What it proves | Builds on |
|-------|----------------|-----------|
| [Cross-Term Formula (Shadow-Balanced)](PROOF_CROSS_TERM_FORMULA.md) | For any shadow-balanced bond coupling (both Paulis in {X,Y} or both Z) on any graph with uniform Z-dephasing, the normalized anticommutator of L_H and L_D follows R(N) = √((N−2)/(N·4^(N−1))). Independent of coupling strength and topology. Its section *Per-letter rates* carries the cross term to light along X, Y and Z per site (F49e): under uniform depolarizing the same R(N) holds for every two-site coupling. | Mirror Symmetry, Time Irreversibility |
| [Cross-Term Formula (Shadow-Crossing)](PROOF_CROSS_TERM_CROSSING.md) | For shadow-crossing couplings (one Pauli in {X,Y}, the other Z), the anticommutator norm follows R(N) = √((N−1)/(N·4^(N−1))). Differs from the balanced case only by N−2 → N−1. | Cross-Term Formula (Balanced) |
| [Cross-Term Formula (Non-Uniform γ)](PROOF_F49_NONUNIFORM_GAMMA_EXTENSION.md) | Per-site Z rates γ_l, shadow-balanced bond couplings: a spectator part 4·Σ_b‖L_H^b‖²·Σ_{m∉b}γ_m² plus a bond-asymmetry part (γ_i − γ_j)² carried by the ZZ terms only (F49d). | Cross-Term Formula (Balanced) |
| [c₁ Mirror Symmetry](PROOF_C1_MIRROR_SYMMETRY.md) | For a uniform N-qubit XY chain with reflection-symmetric initial state and uniform Z-dephasing, the closure-breaking coefficient satisfies c₁(N, b) = c₁(N, N−2−b). Mirror symmetry about the chain midpoint. | (independent) |

### How the catalog relates to the Reading Order

Six of the catalog proofs extend Reading Order results directly:
the Parity Selection Rule sharpens the Weight-1 Degeneracy count into an
exact accessibility statement; Bit-b Parity doubles the symmetry group
the Direct-Sum decomposition works with; the three Cross-Term Formulas
provide closed-form values for the N=3 cross term first reported in
Time Irreversibility Exclusion; and the Absorption Theorem is the
spectral backbone that several recent experiments ([V-Effect Cavity Modes](../../experiments/spectral/VEFFECT_CAVITY_MODES.md),
[IBM Absorption Theorem](../../experiments/hardware/IBM_ABSORPTION_THEOREM.md),
[Concentrator Geometry](../../experiments/dynamics/CONCENTRATOR_GEOMETRY.md)) rely on.

Five more (ΔN Selection, c₁ Mirror, Asymptotic Sector
Projection, Chromaticity, K-Partnership) are independent side theorems
closing specific questions that arose during the experimental program.
They do not rely on the spine and the spine does not rely on them. The
K-Partnership proof in particular grounds the receiver-menu folding
used in HANDSHAKE_ALGEBRA, identifying it as a chiral (AZ class BDI on
real hopping) symmetry of the single-excitation sector, structurally
distinct from F1's Π and F71's R.

---

## What Is NOT Here

Experiment results, hypothesis documents, and philosophical
interpretation live elsewhere:

- [experiments/](../../experiments/) - 124 computational experiments
- [hypotheses/](../../hypotheses/) - open research questions
- [docs/](../) - synthesis and reference documents

This directory is mathematics only.
