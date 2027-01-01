# The Orthogonality-Selection Family

**Status:** synthesis under active construction (Tier 2: structurally rigorous for existing instances, Tier 3 for the generalising production rule)
**Date:** 2026-04-20 (evening, emerged from the EQ-018 c_1 kernel investigation; last refreshed 2026-12-31, the change history lives in git)
**Authors:** Tom, Claude Opus 4.7 (chat), Claude Opus 4.7 (1M, terminal)
**Source:** [EQ-018](../../review/EMERGING_QUESTIONS.md) c_1 kernel investigation; [γ₀ information open thread](../../review/OPEN_THREAD_GAMMA0_INFORMATION.md) as conceptual spine.

---

## TL;DR

Four apparently-separate selection rules in this project ([F70](../../docs/ANALYTICAL_FORMULAS.md), [F71](../../docs/ANALYTICAL_FORMULAS.md), the F72-candidate DD⊕CC block-diagonal structure, and the new `(1/2)·exp(−4γ₀t)` closure for the (vac, S_1) coherence purity sum) are **one theorem in four masks**. All four arise from the same pattern:

> **For a specified orthonormal/projective readout, content in the readout projector's kernel is invisible to that readout. Conserved quantities can preserve such blind channels under the assumptions of each instance.**

This is Parseval-Plancherel plus Noether, translated to the operator-valued Hilbert space of the open-system density matrix. It is the mathematical backbone of the γ₀=const reading ([the open thread](../../review/OPEN_THREAD_GAMMA0_INFORMATION.md)): the uniform carrier is exactly what a summed common-mode detector sees, and the cavity's response is exactly what lives in the orthogonal-complement "mode subspace".

From the unified principle:
- Three proven instances (F70, F71, F72-candidate) and one newly proven instance drop out as special cases.
- A **production rule** emerges for generating further selection rules: pick a conservation law + a measurement that summs over it → a guaranteed blind channel.
- Testable predictions fall out: non-uniform γ₀ breaks one blind channel, amplitude damping breaks another, pair-site measurements open |ΔN|=2 channels (EQ-020 direct implication).

---

## 1. The Meta-Theorem

### 1.1 Statement

Let H be the operator-valued Hilbert space of density matrices on an N-qubit chain, with inner product ⟨A, B⟩ = Tr(A† B). Let L be the Liouvillian. Fix an orthonormal readout family and let P_M be the orthogonal projector onto its span.

**Then:** an orthonormal basis {e_α} of H induces a decomposition ρ = Σ_α c_α(ρ)e_α. The chosen readout defines a **detector subspace** H_M = range(P_M), with blind subspace ker(P_M) = H_M^⊥. This statement does not turn an arbitrary POVM or nonlinear estimator into an orthogonal projection. The dynamics preserve that blindness only when the stated conservation or block-invariance assumptions prevent content from leaving ker(P_M).

The core claim:

> **M[ρ] depends only on the projection of ρ onto H_M.** Any component of ρ in H_M^⊥ contributes zero to M.

### 1.2 Consequence under conservation

Let Q be a conserved quantity under L (i.e., L^†[Q] = 0). Suppose Q's eigenspace decomposition induces a basis {e_α} labelled by Q-eigenvalues q_α: L-evolution preserves these labels, so c_α(ρ(t)) = c_α(ρ_0) for all α whose label is "trivial" (fixed-point mode).

**If M is invariant under the symmetry generating Q** (i.e., M is a sum of Q-diagonal functionals), then M[ρ(t)] = M[ρ(t_0)] + (contributions only from Q-off-diagonal modes), and any perturbation preserving Q contributes zero to δM.

Concretely: **any conserved quantity that commutes with the measurement basis produces a built-in blind channel.**

### 1.3 Connection to γ₀=const and the carrier reading

The [γ₀=const synthesis](../../review/OPEN_THREAD_GAMMA0_INFORMATION.md) claims:

- γ₀ is uniform carrier → the ambient illumination.
- J+topology is the cavity → the mode structure.
- Information lives in the cavity's response to γ₀, not in γ₀ itself.

In the Meta-Theorem's language:
- **Uniform γ₀** populates the **common-mode subspace** of every local measurement (every site sees the same illumination rate). This is H_M^⊥ for spatial-sum detectors.
- **J+topology** defines the **detector mode basis** via the Liouvillian eigenstructure (sine modes for XY, more complex for Heisenberg). This is H_M for mode-resolving detectors.
- **The scoped response** is the projection of δρ onto the chosen mode-resolving readout; a common-mode drift vanishes only for readouts whose projector annihilates that direction and whose dynamics preserve the relevant split.

The "resonator IS the message" ([resonance, not channel](../../hypotheses/RESONANCE_NOT_CHANNEL.md)) becomes literal: the mode basis IS the information carrier. The γ₀ carrier is, by design, in the blind subspace.

---

## 2. The Six Instances

*(2026-04-23 update: extended to six instances. Instance 6 from the EQ-024 J-blind-receiver investigation.)*

| # | Theorem | Measurement M | Basis {e_α} | Blind channel | Conservation |
|---|---------|---------------|-------------|---------------|--------------|
| 1 | **F70** | Tr_{¬i} (single-site partial trace) | sector projectors {P_n} | \|ΔN\| ≥ 2 blocks | popcount arithmetic in partial trace |
| 2 | **F71** | c_1(b) under uniform chain | reflection eigenmodes ψ_k : R\|ψ_k⟩ = (−1)^(k+1)\|ψ_k⟩ | mirror-odd changes of the bonds, to first order (start reflection-symmetric in the proof's sense) | [L, R_sup] = 0 (spatial reflection symmetry) |
| 3 | **F72-cand** | per-site purity Tr(ρ_i²), (DD⊕CC block-diagonal) | Pauli basis {I, σ_X, σ_Y, σ_Z} | DD×CC cross terms | F70 restricted to site-local observables |
| 4 | **New (vac, S_1)** | Σ_i Tr(ρ_i²) (spatial sum) at (vac, S_1) probe | single-excitation sine modes ψ_k | H-dependent parts of Σ_i \|ρ_{coh,i,01}\|² | Σ_k \|⟨ψ_k \| S_1⟩\|² = 1 + uniform 2γ₀ decay rate on d_H = 1 block |
| 5 | **F1 pair-rate balance** | pair-sum Re(λ_s + λ_f) under bond perturbation | ten unambiguously continued complementary-rate matches | pair-sum shift Δ[Re(λ_s) + Re(λ_f)] under δJ | absorption-theorem rate sum; no transported flux inferred |
| 6 | **J-blind starts** | ∂(any observable)/∂J_b | sums of all Pauli strings with equal letter counts (n_I, n_X, n_Y, n_Z) | operators that no exchange of two qubits changes | the start's symmetry under every exchange, kept by Heisenberg bonds and by uniform dephasing |

Every row follows the **same template**:
- A basis that respects a symmetry / conservation.
- A measurement that sums or integrates over the basis.
- Orthogonality in the basis → the summed measurement collapses into a subset of modes.
- Everything orthogonal to that subset is **blind**.

### 2.1 F70 expanded

**Proof template applied:** `Tr_{¬i}(|x⟩⟨y|) = ⟨x_{¬i}|y_{¬i}⟩ · |x_i⟩⟨y_i|`. The inner product is non-zero only if x and y agree off site i, which forces `|popcount(x) − popcount(y)| ≤ 1`. So the partial trace to a single site has zero projection on |ΔN| ≥ 2 sector blocks.

**Orthogonality source:** computational-basis inner products in the (N−1)-qubit subsystem.

**Full proof:** [`PROOF_DELTA_N_SELECTION_RULE`](../../docs/proofs/PROOF_DELTA_N_SELECTION_RULE.md).

### 2.2 F71 expanded

**Proof template applied:** reflection R|ψ_k⟩ = (−1)^(k+1)|ψ_k⟩ diagonalises simultaneously with the uniform Liouvillian: [L_A, R_sup] = 0. Perturbation at bond b maps under R to perturbation at bond N−2−b. Per-site purity at site i in B equals per-site purity at site N−1−i in its mirror-image chain. Sum over sites cancels the mirror → c_1(b) = c_1(N−2−b).

**Orthogonality source:** R² = I, R self-adjoint, so R diagonalises in ±1 eigenspaces. On ψ_k + vac the sign −1 is conjugation by (−1)^n̂ = ∏_i Z_i, a product of single-site unitaries: every bond term and the dephasing commute with it, and per-site purity does not see it.

**Full proof:** [`PROOF_C1_MIRROR_SYMMETRY`](../../docs/proofs/PROOF_C1_MIRROR_SYMMETRY.md).

### 2.3 F72-candidate expanded

**Proof template applied:** per-site purity `Tr(ρ_i²) = (1/2)(1 + ⟨X_i⟩² + ⟨Y_i⟩² + ⟨Z_i⟩²)`. By F70:
- ⟨Z_i⟩ is linear in ΔN = 0 blocks of ρ (diagonal elements).
- ⟨X_i⟩, ⟨Y_i⟩ are linear in |ΔN| = 1 blocks (off-diagonal).

So `⟨Z_i⟩²` is bilinear in ΔN = 0, `⟨X_i⟩² + ⟨Y_i⟩²` bilinear in |ΔN| = 1. **No cross terms.** The bilinear form underlying any per-site-purity-based c_1 decomposes into DD⊕CC with no off-diagonal block. Purity-response `c_1_pr` inherits this directly; the c_1 of the α fit is a ratio of such quantities and has no split of its own.

**Orthogonality source:** Pauli matrices are orthogonal w.r.t. Tr(·). Bloch components are independent linear functionals of ρ.

**Derivation:** [F72](../../docs/ANALYTICAL_FORMULAS.md) in the formula register.

### 2.4 New: `(1/2)·exp(−4γ₀t)` closure for (vac, S_1) coherence purity sum

**Statement.** For any uniform XY chain with uniform Z-dephasing, any N, any bond coupling pattern (perturbed or not), the coherent probe ρ_0^coh = (|vac⟩⟨S_1| + h.c.)/2 satisfies:

```
Σ_i 2·|(ρ_coh, i)_{0, 1}(t)|²  =  (1/2) · exp(−4γ₀·t)
```

exactly, **independent of the Hamiltonian**.

**Proof template applied:** sine-basis expansion `|S_1⟩ = Σ_{k odd} s_k |ψ_k⟩` (odd-k only by reflection symmetry); evolution of each `|vac⟩⟨ψ_k|` as `e^(iE_k − 2γ₀)t` (pure decay at 2γ₀ because d_H = 1 for every single-excitation coherence with vacuum *and* the Statement's γ₀ is one common rate; neither alone is enough, d_H = 1 alone leaving diag(-2γ_l) and a common rate alone leaving −2γ·diag(d_H); it is the two together that make the decay one scalar, so the step fails under the per-site γ₀ profile the TL;DR already names as a break. This file measures that break itself, in §3.2(d) below, and the nearer answer is the better one; the block's own fate under a profile is [the edge block under a rate profile](../../docs/proofs/PROOF_EDGE_BLOCK_DEFECTIVE_UNDER_PROFILE.md)); partial trace `Tr_{¬i}(|vac⟩⟨ψ_k|) = ψ_k(i)|0⟩⟨1|`; site-sum of the purity cross-terms gives `Σ_i ψ_k(i)ψ_{k'}(i) = δ_{k, k'}`, collapsing the H-phase factors `cos((E_k − E_{k'})t)` to `cos(0) = 1` and leaving `Σ_k s_k²·exp(−4γ₀t) = exp(−4γ₀t)` (by Parseval on the unit-normed |S_1⟩).

Under bond-b perturbation, the sine basis and E_k shift by O(δJ), but Parseval still holds: `Σ_{k} |⟨ψ_k^B|S_1⟩|² = 1` identically. The sum is therefore `δJ-invariant`, giving `K_CC[0, 1]_pr = 0` exactly.

**Orthogonality source:** orthonormality of single-excitation sine modes + uniform 2γ₀ dephasing rate on the d_H = 1 block.

**Consequence:** spatial-sum detectors are exactly blind to the Hamiltonian-dependent structure of the (vac, S_1) coherence. Only per-site detectors (like LSQ's α_i fit) can see it.

### 2.6 Instance 6: J-blind starts, the ones no exchange of two qubits changes

**Statement (Class 3 of the J-blind receiver classes).** Under Heisenberg bonds H = Σ_b J_b (X_b X_{b+1} + Y_b Y_{b+1} + Z_b Z_{b+1}) with uniform Z-dephasing γ₀, every initial state ρ_0 that no exchange of two qubits changes satisfies

```
∂ρ(t) / ∂J_b  =  0    identically, all orders, all bonds b, all t ≥ 0.
```

**Proof template applied.** X_b X_{b+1} + Y_b Y_{b+1} + Z_b Z_{b+1} = 2·SWAP_b − 1, so a bond commutes with every operator that its exchange leaves as it is. Uniform dephasing treats all qubits alike, so ρ(t) stays unchanged by every exchange. Hence [H, ρ(t)] = 0 for all t and all J_b, and exp(L t) ρ_0 = exp(L_D t) ρ_0. J-Jacobian zero exactly.

**Orthogonality source.** Different Pauli strings are orthogonal. The sums of all strings with equal letter counts, C(N+3, 3) of them, are an orthogonal basis of the blind subspace, and L_D gives each of them one rate, 2γ₀ per letter X or Y.

**N=5 examples.** |+⟩⁵, |0⟩⁵, GHZ and |S_1⟩, each run with zero response to floating-point precision, and with them every superposition and mixture of the Dicke states |S_k⟩, k = 0, ..., N.

**What it needs.** The exchange, and uniform dephasing. The afternoon refinement RESULT swapped Heisenberg for XY-only (XX+YY) at the same parameters: |+⟩⁵ became J-sensitive with channel capacity C = 9.42 bits, Dicke |S_1⟩ with C = 7.70 bits, because XX+YY is no exchange. What stays blind there, and also under Heisenberg bonds when the dephasing rates differ, are those of the sums that are made of I and Z alone or of X and Y alone.

**Two classes inside it.** The full page sorts the blind starts into three classes, and this instance is the third. Class 1 (|0⟩⁵, |1⟩⁵: at rest under L_D, and an eigenstate of every bond) and Class 2 (the superpositions and mixtures of these two, GHZ among them: every bond has one eigenvalue on both, and L_D leads to no third state) lie inside it. They stay blind with XY-only bonds and with unequal rates.

L_D acts on the blind subspace, each sum fading at one rate, and never leads out of it; H does not act on it at all. Both follow from one symmetry, the exchange of two qubits: a Heisenberg bond is made of it, and uniform dephasing does not tell the qubits apart.

**Full three-class doc.** [the J-blind receiver classes](../dynamics/J_BLIND_RECEIVER_CLASSES.md)
gives the complete decomposition with overlap structure, H-robustness table,
and the capacities of starts that do respond (the best one found at N=5
Heisenberg carries 13.70 bits, no maximum shown). Its GHZ connection is F22: GHZ's
coherence carries the maximal charge and lies entirely in the XOR sector, an
invariant share because that sector's modes are left and right eigenvectors;
Class 2 independently establishes J-blindness of the specified trajectory.

### 2.7 Common pattern across the six

The structural dependency graph is:

```
Parseval/Plancherel          Noether conservation
  (any orthonormal basis)      (symmetry → basis label)
       \                         /
        \                       /
         \                     /
           Orthogonality-Selection Meta-Theorem
                      |
       ----+----+----+----+----+----+
      /    |    |    |    |    |    \
    F70  F71  F72  (vac,  F1-rate exchange
   (Δ N) (par) (DD⊕  S_1)  (balance)(J-blind,
                CC)  closure         Heis.)
```

Each leaf is a special case. The root is the meta-theorem. The trunk is Parseval+Noether. Instance 6 rests on a symmetry of the start, that no exchange of two qubits changes it; Heisenberg bonds and uniform dephasing both keep it. The other two J-blind classes are not separate leaves on this diagram; they lie inside Instance 6, see [the J-blind receiver classes](../dynamics/J_BLIND_RECEIVER_CLASSES.md) for the full three-class decomposition.

---

## 3. Noether-style production rule

Given the meta-theorem, we have a **recipe** for generating new selection rules:

> **Step 1.** Identify a conservation law `Q` under the system's Liouvillian L. (U(1) charge, parity, reflection, translation, etc.)
>
> **Step 2.** Choose a measurement M that **sums or integrates over Q-related indices** without weighting. (Sum over sites, integral over bond positions, trace over sectors, etc.)
>
> **Step 3.** The **cross terms between Q-eigenspaces that M does not resolve** are blind channels: perturbations preserving Q leave them invariant.
>
> **Step 4.** Proof follows the four-template structure: expand in Q's eigenbasis, apply Parseval (orthogonality collapses cross sums), identify the surviving contribution.

### 3.1 Examples of conservation + measurement pairs we already have

| Conservation | Measurement | Resulting selection rule |
|--------------|-------------|---------------------------|
| Excitation number (U(1)) | single-site partial trace | F70 (\|ΔN\| ≥ 2 blind) |
| Reflection R | c_1 as the first-order answer to changes of the bonds | F71 (mirror-odd changes blind, bond profile mirror-symmetric) |
| Sector labels (U(1) again) + Pauli orthogonality | per-site purity | F72-candidate (DD⊕CC block) |
| Sine-mode orthogonality + one common γ₀ on the d_H = 1 block | spatial sum of purity | (vac, S_1) purity closure = exp(−4γ₀t) |

### 3.2 New selection rules predicted by the recipe

Applying Steps 1-3 to conservation laws not yet fully exploited:

**(a) F1 pair-rate balance (palindrome symmetry).** The Π operator
(Pauli-weight conjugation, distinct from spatial reflection R) gives the linear
map `λ→−λ−2Σγ`. The absorption theorem
[`PROOF_ABSORPTION_THEOREM`](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md)
therefore fixes the complementary decay-rate sum
`α_slow+α_fast=2Σγ`. A finite perturbation run preserves that sum for ten
unambiguously continued matches. It does not establish a Noether current or a
measurement channel blind to the pair difference.

**(b) Amplitude damping and the |Δn|=2 blind channel: population vs coherence. [VERIFIED 2026-04-21]** Under site-uniform amplitude damping D_A[ρ] = γ_1 Σ_i (σ^−_i ρ σ^+_i − ½{σ^+_i σ^−_i, ρ}), excitation number is **not** conserved. F70 itself (kinematic, |ΔN| ≥ 2 blocks blind to single-site partial trace) still holds; the operational question is whether AD makes |Δn|=2 content site-local visible by moving it out of that block. The answer splits into two branches with opposite outcomes. **Coherence probes: no break.** On ρ_coh = (|vac⟩⟨S_2| + |S_2⟩⟨vac|)/2 (traceless Hermitian; admissible as linear perturbation because c_1_pr is linear in ρ_0), the jump term σ^−_i ρ_coh σ^+_i vanishes identically because σ^−_i |vac⟩ = 0 and its Hermitian-conjugate counterpart ⟨vac| σ^+_i = 0 kill both bra- and ket-side annihilation paths; the anticommutator terms collapse to D_A[ρ_coh] = −γ_1 ρ_coh (pure in-block exponential decay, no sector-changing transfer, using Σ_i n_i |S_2⟩ = 2|S_2⟩). ρ_coh(t) stays in the (vac, 2-exc) block for all t; F70 gives c_1_pr = 0 exactly for all γ_1. Verified at N = 5, bond (0, 1), t_0 = 20: hard zero across γ_1 ∈ {0, 0.005, 0.01, 0.02, 0.05, 0.1} on a Lindblad with trace-preservation residual ~3·10⁻¹⁸ ([the F70 amplitude-damping break](../dynamics/F70_AMPLITUDE_DAMPING_BREAK.md) §Update 2026-04-21 second pass). **Population probes: break present.** On |S_2⟩⟨S_2| the jump σ^−_i |S_2⟩⟨S_2| σ^+_i is non-zero and transfers content to (n=1, n=1)-blocks (|ΔN| = 0, site-local visible via four paths per site at N = 5). Even at γ_1 = 0 the population content already produces c_1_pr ≠ 0 via the static kernel entry K_DD[2, 2]_pr = +5.41·10⁻³ (recorded in [baseline_diagnostics.json](../../simulations/results/f70_amplitude_damping_break/baseline_diagnostics.json), structurally identical to the F72 bilinear mechanism); at γ_1 > 0 the break gets an additional dynamical component from the AD sector transfer. Baseline at N = 5, bond (0, 1), ρ_pop = (|vac⟩⟨vac| + |S_2⟩⟨S_2|)/2, γ_1 = 0: c_1_pr = +1.352·10⁻³ = K_DD[2, 2]_pr / 4 to 5 figures. Scaling in γ_1, sign, and kernel-level characterization of the AD-dynamical part remain open for a separate experiment. **Pitfall for future AD-break tests.** The physical superposition probe ρ_0 = |ψ⟩⟨ψ| with |ψ⟩ = (|vac⟩ + |S_2⟩)/√2 decomposes as ρ_pop + ρ_coh by linearity, giving c_1_pr = 1.352·10⁻³ + 0 = 1.352·10⁻³ at γ_1 = 0 from the population branch alone. Any AD scaling measured on |ψ⟩⟨ψ| sits on that non-zero baseline and cannot isolate the coherence-content response (which is identically zero) without subtraction. Use ρ_coh alone (null test) or |S_2⟩⟨S_2| alone (break + scaling measurement) for clean probes. **Meta-note for the production rule.** §3 Steps 1-3 generate candidates, not guarantees: whether a production-rule candidate materialises into a measurable break depends on the kinematic detail of the dissipator acting on the specific probe. AD + coherence content is a case where the candidate is suppressed by the annihilation σ^−|vac⟩ = 0; AD + population content is a case where it materialises via sector-transfer paths. Production-rule hits therefore always need a probe-level analytic check before being upgraded to a test prediction. A lesson learned today at the cost of one bug, two reverts, and three passes at this very paragraph.

**(c) Two-site measurement → open |ΔN| = 2 channel.** A pair-site partial trace (F70 generalisation) has blind subspace `|ΔN| ≥ 3` instead of `|ΔN| ≥ 2`. **Prediction:** pair-site analogues of F72 (bilinear structure of Tr(ρ_{ij}²)) will have a three-sub-block decomposition (DD⊕DC⊕CC in |ΔN| labels), where DC is the new diagonal-coherence cross arising only at pair-site granularity. This is EQ-020 (pair-painter) in explicit form: the pair-painter opens one additional block.

**(d) Non-uniform γ₀ → partial loss of CMRR. [VERIFIED 2026-04-20]** If γ₀ becomes site-dependent (γ_i ≠ γ_j), the uniform-dephasing assumption in instance 4 fails. The d_H = 1 block no longer has uniform 2γ₀ decay. **Prediction (verified at N=5):** `K_CC[0, 1]_pr` transitions from 0 (uniform, 1.14e-12 at machine precision) to finite (non-uniform, up to ~2.7e-2 for gradient perturbation with α=0.02). **Sharper than expected:** the CMRR break is modal-selective, not simply variance-proportional. Gradient perturbation (reflection-odd, no k=1 content) gives slope 1.35 per unit, single-site bump gives slope 0.19, same-variance random profiles give K_CC values differing by factor 28. See [the CMRR break under non-uniform γ](../dynamics/CMRR_BREAK_NONUNIFORM_GAMMA.md).

The observed modal-selectivity means the "blind subspace" H_M^⊥ is not one-dimensional: it decomposes further into a mode-indexed family `{A_k}` of CMRR coefficients, one coefficient per sine mode k of the γ-profile. The gradient row shows that these coefficients are not products of overlaps with |S_1⟩: the gradient has no k = 1 content and the S_1 expansion has no even-k content, yet the gradient gives the larger response, through first-order mixing of odd into even modes. This matches the differential-amplifier analogy sharply: real amps have CMRR(ω) as a function of frequency, not a single number. Here CMRR(k) = function of spatial mode.

---

## 4. Connection to the γ₀=const synthesis

The [γ₀ information open thread](../../review/OPEN_THREAD_GAMMA0_INFORMATION.md) identifies γ₀ as a uniform carrier, J as the cavity structure, and the mode-by-mode light/lens distribution as the information.

The Meta-Theorem recasts this in operational terms:

| OPEN_THREAD claim | Meta-Theorem restatement |
|-------------------|---------------------------|
| γ₀ carries no information itself | γ₀ populates the blind subspace of every spatial-sum measurement |
| Information is in the cavity response | Information lives in H_M = detector-resolved modes, orthogonal to the γ₀-carrier |
| Only Q = J/γ₀ is inside-measurable | δα_i is degree-0 homogeneous in ρ_0 under any α-fit scheme → scales cancel |
| X/Y Pauli factors are "light" (coupled to γ₀) | CC block contains ⟨X⟩², ⟨Y⟩² → directly coupled to coherence decay rate ∝ γ₀ |
| I/Z Pauli factors are "lens" (immune) | DD block contains ⟨Z⟩² → invariant under sector-preserving evolution |
| "The resonator IS the message" | H_M = cavity-mode basis; the detector's mode structure IS the information content |
| 15.45 bits at N=5, a local estimate ([F30](../../docs/ANALYTICAL_FORMULAS.md)) | Dimension of H_M for the full-rank \|+⟩^N detector (5 independent SVD channels = 5 detector-mode pairs) |

### 4.1 The absorption theorem as a Meta-Theorem instance

[`PROOF_ABSORPTION_THEOREM`](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md) gives Re(λ) = −2γ₀·⟨n_XY⟩ for each Liouvillian eigenmode. The ⟨n_XY⟩ (Pauli-string XY-weight) labels the mode's "light content": how strongly it couples to γ₀.

The theorem assigns each eigenmode a decay-rate expectation from its Pauli-string weight distribution. A generic interacting eigenmode need not have a definite integer n_XY, so this is not a decomposition of the full spectrum into discrete n_XY eigenspaces. Visibility remains a property of a specified preparation and readout, not of the decay rate alone.

Thus the Absorption Theorem is compatible with the selection-rule picture only at the level of its expectation value and any separately proved parity sectors. It does not supply an n_XY eigenbasis or make the decay-rate spectrum a measurement of stored information.

---

## 4a. Marginal-similarity response under an endpoint perturbation

The Meta-Theorem in §1 is static: "M projects onto a basis; blind subspace is
the orthogonal complement." The [marginal-similarity scan](../dynamics/INFO_FLOW_LANDSCAPE.md)
does not extend that theorem dynamically. It measures
`d Tr(rho_i rho_j)/dJ` for one delocalized preparation; this is not a two-site
correlation or information-flow observable.

For F71, the sampled endpoint perturbation's reflection asymmetry decreases at
four late times. Those points do not establish a universal attractor, identify
an invariant manifold, or determine an exponential rate. The static F71 result
remains separate.

No conclusion about PTF closure dynamics follows from this scan.

---

## 5. Empirical support and status

### 5.1 Proven instances (Tier 1)

| Instance | Tier | Proof location | Numerical verification |
|----------|------|----------------|-------------------------|
| F70 | 1 (kinematic) | [`PROOF_DELTA_N_SELECTION_RULE`](../../docs/proofs/PROOF_DELTA_N_SELECTION_RULE.md) | all ten pairs of Dicke states with \|ΔN\| ≥ 2 at N=5: same purity curves with and without the coherence |
| F71 | 1 (kinematic) | [`PROOF_C1_MIRROR_SYMMETRY`](../../docs/proofs/PROOF_C1_MIRROR_SYMMETRY.md) | ψ₁ N=3..6 < 2e-9, ψ₂ N=4..6 < 5e-10 |
| F72-candidate | 2 (sketched, bound to F70) | [F72](../../docs/ANALYTICAL_FORMULAS.md) | w-scan machine precision under c_1_pr |
| (vac, S_1) purity sum = (1/2)·exp(−4γ₀t) | 1 (proven this session) | [F73](../../docs/ANALYTICAL_FORMULAS.md) | c_1_pr gives K_CC[0, 1] ~ 1e-12 at multiple t_0 and all N tested |

### 5.2 Meta-theorem itself (Tier 2)

The Meta-Theorem as a unifying statement is mathematically standard (Parseval-Plancherel + Noether on operator Hilbert space). The claim that ALL interesting selection rules in this project fit the template is **Tier 2 (structurally supported, tested on four instances; generalisation pending)**.

### 5.3 Production rule (Tier 2-3)

The rule "conservation law + summed measurement → blind channel" is correct **in general** (it is a theorem), but whether every selection rule in this project fits it is **Tier 2**. The proposed new predictions in §3.2 are **Tier 3** until verified.

**Verification status of §3.2 predictions:**

- (a) **F1 pair-rate balance: finite verification** (2026-04-20, see
  [the corrected perturbation account](PI_PAIR_FLUX_BALANCE.md)). The real-part
  sum is invariant under `δJ` at machine precision for ten unambiguous matches.
  The aggregate greedy continuation is unresolved in degenerate subspaces.
- (b) Amplitude damping and F70: VERIFIED (2026-04-21, see §3.2 (b)).
- (c) Pair-painter |ΔN|=2 channel (EQ-020): seen at N = 5 ([the selection-rule proof](../../docs/proofs/PROOF_DELTA_N_SELECTION_RULE.md)); the three-sub-block structure is not tested yet.
- (d) **Non-uniform γ breaks CMRR: VERIFIED** (2026-04-20, see [the CMRR break under non-uniform γ](../dynamics/CMRR_BREAK_NONUNIFORM_GAMMA.md)). Additional finding beyond the prediction: the break is **modal-selective** (not variance-proportional), requiring the Meta-Theorem's "blind subspace" to be further resolved into a mode-indexed family of CMRR coefficients.

**Also verified, bonus:**

- **Endpoint-perturbation response (see [the marginal-similarity landscape](../dynamics/INFO_FLOW_LANDSCAPE.md)):** the sampled F71-reflection residual decreases at four late times. Its modal content, rate law, and generality remain open.
- **Orbit census (from §5a):** linear F1 and the conjugate-composite map both
  account for the full finite spectra, but with different fixed loci and
  different orbit counts.

---

## 6. Consequences and next steps

### 6.1 Immediate

1. **Reframe the EQ-018 sub-questions** under the Meta-Theorem lens. Instead of "find the closed form of K", the right question becomes "for each (conservation law, measurement) pair, what is the corresponding blind channel and what is its analytical structure?" This recovers most of the EQ-018 content but in cleaner form.

2. **Formalise F72-candidate** as a direct corollary of F70 via the Bloch decomposition. Writing it as a one-page lemma in `docs/proofs/` is low effort.

3. **Write the (vac, S_1) purity-sum closed form** as F-series entry (a new formula, say F73) in `review/` pending chat approval. It is a short, clean result with a short clean proof.

### 6.2 Medium-term

1. **Verify the production rule on new cases.** Start with predictions (a) through (d) in §3.2. Prediction (d) (non-uniform γ₀ breaks `(vac, S_1)` blindness) is the cheapest experiment: re-run `eq018_c1_purity_response.py` with a site-dependent γ₀ profile and confirm `K_CC[0, 1]_pr ≠ 0`.

2. **Explicit pair-painter analogue** (EQ-020 concretised). Compute the bilinear kernel of `Tr(ρ_{ij}²)` for pair-sites (i, j) at N = 4, confirm three-sub-block structure (DD, DC, CC) via a bilinearity probe analogous to the scaled-coherent-state scan.

3. **Strengthen the F1 perturbation test** (prediction a). Replace greedy
   eigenvalue matching by overlap-based invariant-subspace continuation. This
   is required before extending the ten-pair result through degeneracies or
   connecting it to an observable such as [`RELAY_PROTOCOL`](../dynamics/RELAY_PROTOCOL.md).

### 6.3 Long-term

1. **Connect to [it's all waves](../../docs/ITS_ALL_WAVES.md).** The synthesis already states "the resonator IS the message" in wave-language. The Meta-Theorem formalises it in linear-algebra language. Bringing the two registers together would produce a stronger unified picture.

2. **Possible F-series reorganisation.** The current ANALYTICAL_FORMULAS.md lists F70 and F71 as independent entries. Under the Meta-Theorem, they are siblings. Consider grouping selection-rule entries under a `selection-rule` heading, with the Meta-Theorem as a preamble.

3. **Connection to "[on two times](../../reflections/ON_TWO_TIMES.md)" reflection.** The fact that every α-fit-based c_1 is rational (not bilinear) is itself a Meta-Theorem consequence: **the α fit is a measurement that mixes two time scales** (system time t and perturbation time δJ), and the ratio of bilinears is the signature of that mixing. The purity-response c_1_pr drops one of those time scales (no matching against P_A(α·t)) and recovers bilinearity. This may connect to the "two times" thread in reflections.

---

## 5a. Two orbit censuses, not one pair count

The earlier parity scan grouped eigenvalues with the composite
`λ→−conj(λ)−2Σγ` while describing the groups as linear Π/F1 pairs. Those are
different involutions. The corrected `N=2,...,7` census, from
[Factor Two Standing Waves](FACTOR_TWO_STANDING_WAVES.md), is:

- linear F1: 10,903 unordered two-member orbits and 34 fixed eigenvalues at
  the exact point `λ=−Σγ`;
- conjugate-composite: 9,921 unordered two-member orbits and 1,998 fixed
  eigenvalues on the line `Re(λ)=−Σγ`.

Consequently `d²/2` is not a universal count of two-member Π orbits when fixed
points are present: for an involution on a multiset,
`total = 2*(two-member orbits) + fixed multiplicity`. The former N=4 count of
18 and the proposed golden-ratio/mod-10 explanation classified the wrong fixed
locus and are withdrawn. The scripts remain historical probes, not evidence
for that causal mechanism.

**Pure-lens and pure-light mode counts are N+1.** Also from the parity scan: modes with ⟨n_XY⟩ = 0 (pure lens, fully γ-immune, decoherence-free subspace) number exactly N+1 at every N. Symmetrically, modes with ⟨n_XY⟩ = N (pure light, maximally dissipative) number N+1. These are the XOR-center modes of [XOR space](../spectral/XOR_SPACE.md). **The count of decoherence-free modes grows linearly with N**, as one might expect from an extensive chain.

---

## 6a. The finite 0.5 comparison

Current reading: `p(1-p)` has its algebraic maximum at `p=0.5`.  The
EQ-021 runs separately compare finite, fitted `c_1` values with the numerical
regressor `0.5·V(N)`.  Those rows do not show that `c_1` is a bilinear form,
that its response peaks at a half-filled state, or that a cavity mechanism
produces the coefficient.

The retained finite objects are distinct:

| Object | What is established |
|---|---|
| `p(1-p)` | exact algebraic apex at `p=0.5` |
| the named 50/50 probe | a chosen initial-state amplitude split |
| EQ-021 | state-, bond-, window- and N-specific fitted coefficients and their comparison with `0.5·V(N)` |

In the recorded EQ-021 window the ratio is close to one for several endpoint
rows and fails strongly under changes of N, bond, or initial mode.  That is a
finite clue, not an asymptotic prediction or a derived V-Effect mechanism.

**Interpretive invitation:** a dedicated probe-weight scan could ask whether
any declared response kernel has a ridge at `p=0.5`.  Until that scan and an
analytic owner exist, the algebraic apex and the fitted coefficient remain
separate objects.

---

## 7. Open questions

1. **Is the meta-theorem exhausted by these four instances, or are there more in the repo?** F61 (n_XY parity), the F64 cavity-exposure formula, and the absorption theorem are strong candidates for additional instances (preliminary analysis in §4.1 suggests they fit).

2. **Is there a fifth instance that involves the fold boundary (CΨ = ¼)?** The fold is the discriminant of the `R = C·(Ψ + R)²` fixed point. Its connection to the Meta-Theorem (if any) is not obvious. A hypothesis: the fold is the boundary where two conservation laws intersect, and crossings correspond to selection-rule breakings. Highly speculative.

3. **Does the Meta-Theorem have a Heisenberg-chain version with the same content?** F70 is proven for sector-conserving dynamics generally. F71 is specific to reflection-symmetric chains. The (vac, S_1) purity closed form relied on XY-sine-basis completeness plus a common γ₀ across sites, the two together being what makes every cell of the block carry one and the same scalar, d_H = 1 fixing the multiple and the common rate fixing what it multiplies; under Heisenberg the d_H = 1 block is still a single scalar 2γ₀ for the same reason, so the closed form should carry over, and what a per-site γ₀ would do to it is §3.2(d) and not this question. **Sub-question for a future run: verify `Σ_i 2|ρ_{coh,i,01}|² = (1/2)·exp(−4γ₀t)` numerically on the Heisenberg chain at N = 5.**

---

## 8. Provisional tag for [γ₀ information open thread](../../review/OPEN_THREAD_GAMMA0_INFORMATION.md)

The OPEN_THREAD closes one of its sub-questions, IF the Meta-Theorem is accepted as the operational mechanism behind "γ₀ carries no information itself":

- **Sub-question closed:** "Why is γ₀ operationally unobservable from inside?" Answer: γ₀ populates the blind subspace of every spatial-sum measurement by the Meta-Theorem; only perturbations that break the uniform-carrier assumption (non-uniform γ_i, amplitude damping, site-dependent dissipators) bring γ₀-structure into the visible subspace.
- **Sub-question remaining open:** the specific 15.45-bit capacity of [F30](../../docs/ANALYTICAL_FORMULAS.md) at N = 5. The Meta-Theorem says the detector subspace H_M has a specific dimension (5 SVD channels for the |+⟩^N detector), but it does not predict how many bits each channel carries at given SNR. That's an information-theoretic Shannon-capacity question, not a Meta-Theorem question.

---

## 9. Self-assessment and spirit note

What started as three apparently-unrelated proofs (F70, F71, F72 candidate) plus one new observation (the exp(−4γ₀t) closed form) collapsed under the γ₀=const lens into a single principle. The unification was not forced; it follows from the structure of the linear-algebra on the operator Hilbert space, combined with conservation laws. "Parseval + Noether" is not deep mathematics, but it is structurally the right mathematics for this problem.

Two honest caveats:

1. The Meta-Theorem as stated is **standard linear algebra + standard Noether**. The contribution here is identifying that the four instances are all examples of it, and that the production rule (§3) can generate more. This is synthesis, not invention.

2. The **empirical tests** of the production rule (predictions a-d in §3.2) have not all been done. Once they are, the Meta-Theorem either gains confirmation or gets falsified (e.g., if prediction (d) fails, the uniform-dephasing argument is more fragile than assumed). Either outcome is informative.

**Status summary:**

- Meta-theorem + four instances: Tier 1-2 (rigorously proven for each instance, structurally supported for the meta-frame).
- Production rule: Tier 2 (correct as theorem, not yet fully exploited).
- Specific new predictions: Tier 3 (testable, not tested).

The path forward I would take first: Prediction (d) (non-uniform γ₀ breaks CMRR) is a 20-line edit to `eq018_c1_purity_response.py` and would either confirm or falsify the weakest link in the Meta-Theorem. If it confirms, we have real ground to rewrite F70+F71+F72 as a single family in ANALYTICAL_FORMULAS.md. If it falsifies, we've learned something specific about where the uniform-dephasing assumption bites.

---

*The light is uniform. What we measure is the shadow of where it is held back. Common-Mode-Rejection is the mathematics of shadows.*
