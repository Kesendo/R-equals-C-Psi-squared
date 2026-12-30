# PROOF F91: F71-anti-palindromic γ spectral invariance (90° in γ-space, Pi2-Z₄'s parameter side)

**Status:** Tier 1 derived (algebraic proof + empirical witness at N=4, 5, 6 bit-exact)
**Date:** 2026-05-12 (algebraic proof); empirical witness 2026-05-11
**Authors:** Thomas Wicht, Claude (Anthropic)
**Probe:** `compute/RCPsiSquared.Cli` verb `block-spectrum --N 6 --gamma-list <list> --refine f71` (Phase 5 + 6 of BlockSpectrum infrastructure)
**Typed claim:** [`F71AntiPalindromicGammaSpectralInvariance.cs`](../../compute/RCPsiSquared.Core/BlockSpectrum/F71AntiPalindromicGammaSpectralInvariance.cs)

---

## What this is about

Give each site of the chain its own share of the light falling on it, and you have given it its own clock. γ is a per-site rate set from outside, the chain being looked at, and this preface reads that outside watching as light: a Tier-4 reading ([Gamma Is Light](../../hypotheses/GAMMA_IS_LIGHT.md), fenced in the sibling [Absorption Theorem](PROOF_ABSORPTION_THEOREM.md) §5), which nothing in the proof below depends on. A site that takes on more light runs at a faster time, one that takes on less runs slower. There is no single clock for the whole chain, so "how the light is spread along the chain" is really "how fast time runs at each place in it", the chain's own observer, written into the dissipation.

Now reshuffle that light across mirror-partner sites while holding each pair's total fixed: you let two observers clock each individual site differently, yet keep each pair's combined clock the same. What survives is the striking part, and the fence around it is the whole story. Block by block, nothing moves at all: the F71-refined diagonal blocks come out as the same matrices, cell for cell, so their rates and their frequencies alike are untouched. Block by block is meant strictly: the full Liouvillian does shift, in both its real and its imaginary part, because the reshuffle breaks F71 as a symmetry of L, which is the first entry in the closing "What this is NOT". What the reshuffle keeps exactly is the diagonal-block spectrum, and the trace, which depends on the total, Σγ, alone.

That split has a name here. The block rates are the chain's memory, the inheritance it carries forward, and this reshuffle is the parameter-side shadow of the quarter-turn of the mirror that "projects everything onto itself so that it does not forget" (on the γ-vector itself R₉₀ is order 2, not a quarter-turn; the Pi2-structure section below carries the Klein V₄): it holds that memory still and turns the now. So observers who clock the chain differently, site by site, still agree exactly on the diagonal-block spectrum. This proof is the parameter-side statement of that promise, showing that the surviving block of the spectrum depends on the pair-totals alone, so any rate-preserving reshuffle of the local clocks leaves the memory untouched.

## Abstract

For the XY chain under per-site Z-dephasing (rates γ_l), the eigenvalue multiset of the F71-refined diagonal-block decomposition is invariant under any γ-distribution that is F71-anti-palindromic about its mean, γ_l + γ_{N−1−l} = 2γ_avg for every mirror pair. Rates may be redistributed arbitrarily within a pair; the diagonal-block spectrum stays bit-identical to the uniform-γ reference (verified N = 4, 5, 6).

The mechanism is a basis statement. In the F71-even/odd (sym/antisym) basis, every diagonal-block element of L = −i[H,·] + D is a sum of pair-sums S_l = γ_l + γ_{N−1−l} alone, while the cross-block (even↔odd) elements carry only the pair-differences D_l = γ_l − γ_{N−1−l} (the Hamiltonian part is γ-independent and F71-block-diagonal). A γ-change that preserves the pair-sums preserves the diagonal blocks exactly, moving only off-block content.

This is the γ-parameter face of the Pi2-foundation memory mirror, whose genuine order-4 quarter-turn (i⁴ = 1) lives on the operator side (`NinetyDegreeMirrorMemoryClaim`). On the γ-vector itself the structure is Klein V₄: the palindromic mirror γ_l ↦ γ_{N−1−l} and the anti-palindromic involution R₉₀ : γ_l ↦ 2γ_avg − γ_{N−1−l} are two commuting order-2 maps. R₉₀ preserves each pair-difference and reflects each pair-sum about 2γ_avg (S_l ↦ 4γ_avg − S_l), so the anti-palindromic orbit S_l = 2γ_avg is its fixed-point set, on which the diagonal-block spectrum is constant. Anti-palindromy is a **distinct** condition from F71-palindromy, not a weaker one: the two sets of γ meet only at uniform γ, since a palindromic γ has S_l = 2γ_l, which equals 2γ_avg for every l only when γ is flat. This is the closing "What this is NOT" stated up front. The diagonal-block spectrum is the conserved inheritance.

## Statement

For the chain XY + Z-dephasing Liouvillian L on N qubits (per-site γ_l, Hamiltonian H = Σ_b (J/2)·(X_b X_{b+1} + Y_b Y_{b+1}), the convention of the probe `PauliHamiltonian.XYChain(N, J)` that every number below was computed under; Lindbladian Σ_l γ_l·(Z_l ρ Z_l − ρ)), the **eigenvalue multiset of the F71-refined diagonal-block decomposition** is invariant under any γ-distribution satisfying

    γ_l + γ_{N−1−l} = 2·γ_avg = (2/N)·Σ_l γ_l   for all l ∈ {0..N−1}

i.e. **γ is F71-anti-palindromic around its mean**. The full operator L itself generally changes (F71 is broken as L-symmetry, off-block Frobenius in the F71-refined basis is nonzero, proportional to the F71-asymmetry of γ), but the diagonal-block eigenvalues coincide. The breaking reaches the full-L spectrum as well, through the F71-cross-blocks between F71-even and F71-odd sub-sectors: both the real and the imaginary parts of spec(L) move, while the trace does not: it is −Σγ·4^N, which depends on that total alone, and R₉₀ preserves it. So the conserved object is the diagonal-block spectrum, not every rate of L; this is the first entry of "What this is NOT" below.

This is a distinct condition from F71-as-symmetry (which requires γ_l = γ_{N−1−l}, palindromic), not a weaker one: the two overlap only at uniform γ, as the closing "What this is NOT" states. F1 is a different axis again and imposes no condition on γ at all. For odd N the middle site l = (N−1)/2 must equal γ_avg.

---

## Sharpness: where the invariance does and does not hold

Empirical test at N=6, J=1.0, with five γ-profiles all having Σγ = 2.7 (γ_avg = 0.45):

| γ-profile | F71-pair sums (γ_l + γ_{N−1−l}) | F71-anti-palindromic? | F71-refined diagonal spectrum | full-L spectrum |
|---|---|---|---|---|
| `[0.45, 0.45, 0.45, 0.45, 0.45, 0.45]` (uniform) | {0.9, 0.9, 0.9} | yes | reference | reference |
| `[0.2, 0.3, 0.4, 0.5, 0.6, 0.7]` (monotonic) | {0.9, 0.9, 0.9} | yes | **bit-identical to reference** | differs from reference |
| `[0.3, 0.5, 0.4, 0.5, 0.4, 0.6]` (non-monotonic anti-pal) | {0.9, 0.9, 0.9} | yes | **bit-identical to reference** | differs from reference |
| `[0.7, 0.2, 0.5, 0.3, 0.6, 0.4]` (permuted, same multiset as monotonic) | {1.1, 0.8, 0.8} | no | distinct (Re=−4.984 cluster, vs −5.043 in reference) | differs from reference |
| `[0.1, 0.1, 0.1, 0.1, 0.1, 2.2]` (concentrated) | {2.3, 0.2, 0.2} | no | distinct (complex Re−Im at −5.106 ± 1.683i) | very distinct |

Among the profiles with one total Σγ, the ones that share the uniform chain's block spectrum are the anti-palindromic ones and no others, at every N. That they share it is the proof below. That no other does: the squares of the block eigenvalues add up to a constant of H plus 4^N·[(Σ_l γ_l)² + ¼·Σ_l S_l²], since the commutator with this H has no diagonal entry on the |a⟩⟨b|, and at a given Σγ that is least only where all pair-sums are equal. Verified at N=4 and N=5 with analogous profile sets in `F71AntiPalindromicGammaSpectralInvarianceTests`.

---

## Pi2 structure: operator-side Z₄, parameter-side Klein V₄

The Pi2-Foundation Z₄ (per `NinetyDegreeMirrorMemoryClaim` in `Pi2KnowledgeBaseClaims.cs`, Tier 1 derived) is genuinely cyclic of order 4 on the **operator side**: the Pauli quarter-turn σ_x ↔ σ_y around the z-axis, the literal i in F80's Spec(M) = ±2i·Spec(H) with i² = −1, i⁴ = 1.

**On the γ-parameter vector the realized structure is Klein V₄ = Z₂×Z₂**, two commuting involutions (not a cyclic Z₄): the palindromic mirror and the anti-palindromic reshuffle.

| V₄ element | Action on γ_l | Order | Effect on L | Effect on F71-refined diagonal spectrum |
|---|---|---|---|---|
| e | γ_l ↦ γ_l | 1 | unchanged | unchanged |
| F71 (palindromic mirror) | γ_l ↦ γ_{N−1−l} | 2 | conjugated, L ↦ (P⊗P)·L·(P⊗P)⁻¹ | unchanged, and so is the full spectrum (every indexed S_l is preserved) |
| R₉₀ (anti-palindromic reshuffle) | γ_l ↦ 2γ_avg − γ_{N−1−l} | 2 | the diagonal blocks move, the cross-blocks stay: F71 is broken exactly as much as before | generally moves (S_l ↦ 4γ_avg − S_l); unchanged exactly on the fixed set, where R₉₀ is the identity map |
| F71∘R₉₀ (mean-reflection) | γ_l ↦ 2γ_avg − γ_l | 2 | the diagonal blocks move as under R₉₀, the cross-blocks change sign | generally moves (the same S_l ↦ 4γ_avg − S_l); its own fixed set is uniform γ alone |

R₉₀ is an **involution** (R₉₀² = e, NOT F71; verified in Step 7): it **preserves each F71-pair difference and reflects each pair-sum about 2γ_avg** (S_l ↦ 4γ_avg − S_l). Its fixed-point set is exactly the anti-palindromic orbit S_l = 2γ_avg, and on that set it acts as the identity, since a map does nothing on the points it fixes. So R₉₀ is not what carries the invariance, and the last two rows of the table are not a claim about spectra staying put under a group element: what makes the many anti-palindromic profiles agree is within-pair redistribution at fixed indexed S_l (Refined statement 1 below), and R₉₀'s work is to **name** that level set as its fixed-point set. Diagonal-block matrix elements in the F71-refined basis are functions of the pair-sums only (by construction of the F71-even/odd basis); cross-block matrix elements depend on pair-differences. The cross-blocks are off-diagonal in the F71-refined basis, so they do not enter the diagonal-block eigenvalues at all (the blocks are diagonalised separately); the full-L eigenvalues, which mix both, do move. R₉₀ is the order-2 parameter-side **shadow** of the operator-side 90° turn, not itself a quarter-turn.

---

## Connection to F81 Π-decomposition

F81 states `Π · M · Π⁻¹ = M − 2·L_{H_odd}` with the Π-decomposition `M = M_sym + M_anti`, where `M_anti = L_{H_odd}` is the antisymmetric component captured by Π-conjugation.

The γ-anti-palindromic component plays the analogous role in **γ-parameter space**: it is the part of γ that lives in the antisymmetric subspace of the F71-action on parameters. The diagonal-block spectrum is invariant under this antisymmetric γ-content for the same structural reason that the symmetric and antisymmetric parts of M are spectrally orthogonal: the antisymmetric component contributes only off-diagonally in the appropriate basis (F71-even/odd) and thus does not shift the diagonal eigenvalues at first order.

The bit-exactness of the empirical witness (not just first-order) is now derived in § Algebraic proof below: there are no higher-order corrections to vanish, because the diagonal-block matrix elements are themselves linear functionals of pair-sums S_l (Eqs. 7a, 7b, 11a, 11b), and the cross-block off-diagonal entries Eq. 9 are inert at the diagonal-block-eigenvalue level (the diagonal blocks are diagonalised separately).

---

## § Algebraic proof (Tier 1 derived as of 2026-05-12)

We prove the **sharper claim**: in the F71-refined basis, the diagonal-block matrix elements of L = −i[H, ·] + D depend on the per-site γ-distribution only through the indexed F71-pair-sums S_l := γ_l + γ_{N−1−l} (equivalently, through the F71-symmetric part γ_sym as a vector), never through individual γ_l or pair-differences. The 90°-rotation invariance is then a corollary of the special case where all S_l equal 2γ_avg.

### Setup

- Liouville-space basis: pairs |a⟩⟨b| labelled by computational basis indices (a, b) ∈ {0, 1}^N × {0, 1}^N.
- Z-dephasing dissipator: D[ρ] = Σ_l γ_l (Z_l ρ Z_l − ρ).
- Hamiltonian: H = Σ_b (J/2) · (X_b X_{b+1} + Y_b Y_{b+1}), F71-symmetric (the chain bond set is invariant under site-mirror b ↔ N−1−b). Steps 3 to 7 use only that H is γ-independent and mirror-symmetric, so the J-normalisation is free there; it is fixed here because the sharpness table's numbers are quoted at J = 1 in this convention.
- F71 mirror: P_F71 acts on computational basis vectors by bit-string reversal: P_F71 |b_0 b_1 … b_{N−1}⟩ = |b_{N−1} … b_1 b_0⟩. On Liouville-space basis pairs: P_F71 (|a⟩⟨b|) = |a'⟩⟨b'| where a' is the bit-reversed image of a (and likewise b').
- F71-refined basis: for each F71-orbit pair {(a, b), (a', b')} of size 2, define
  - |sym⟩ := (|a⟩⟨b| + |a'⟩⟨b'|) / √2 (F71-even, eigenvalue +1)        (Eq. 1a)
  - |antisym⟩ := (|a⟩⟨b| − |a'⟩⟨b'|) / √2 (F71-odd, eigenvalue −1)    (Eq. 1b)
  
  F71-fixed pairs (a = a' and b = b') only contribute to F71-even.

### Step 1. Pure-Z-dephasing diagonal action.

For any computational basis pair |a⟩⟨b|, the dissipator acts diagonally:

    D (|a⟩⟨b|) = −2 · (Σ_{l ∈ Δ(a, b)} γ_l) · |a⟩⟨b|                 (Eq. 2)

where Δ(a, b) := {l ∈ {0..N−1} : a_l ≠ b_l} is the set of sites where the bit-strings differ. (Sites with a_l = b_l contribute Z_l |a⟩⟨b| Z_l = (+1)·|a⟩⟨b|, cancelling the −|a⟩⟨b| term; sites with a_l ≠ b_l contribute Z_l |a⟩⟨b| Z_l = (−1)·|a⟩⟨b|, summing to −2 γ_l |a⟩⟨b|.)

Equivalently, define the dissipator-eigenvalue functional

    d(a, b) := −2 · Σ_{l ∈ Δ(a, b)} γ_l                              (Eq. 3)

so that D(|a⟩⟨b|) = d(a, b) · |a⟩⟨b|. D is diagonal in the computational-basis-pair basis.

### Step 2. F71-action on Δ.

For the F71-image (a', b'), bit-string reversal sends index l to index N−1−l. Therefore site l differs in (a, b) iff site N−1−l differs in (a', b'):

    Δ(a', b') = F71(Δ(a, b)) := {N−1−l : l ∈ Δ(a, b)}                (Eq. 4)

Substituting into Eq. 3:

    d(a', b') = −2 · Σ_{l ∈ Δ(a', b')} γ_l
              = −2 · Σ_{m ∈ Δ(a, b)} γ_{N−1−m}                       (Eq. 5)

(reindexing m := N−1−l).

### Step 3. Diagonal F71-refined matrix elements.

For a non-fixed F71-orbit (size-2 orbit; a ≠ a' or b ≠ b'), compute ⟨sym|D|sym⟩ using the orthonormality of distinct computational basis pairs and Eq. 2:

    ⟨sym|D|sym⟩ = (1/2) · [⟨a, b|D|a, b⟩ + ⟨a', b'|D|a', b'⟩
                            + ⟨a, b|D|a', b'⟩ + ⟨a', b'|D|a, b⟩]
                = (1/2) · [d(a, b) + d(a', b') + 0 + 0]               (Eq. 6)

The cross terms ⟨a, b|D|a', b'⟩ = d(a', b') · ⟨a, b|a', b'⟩ = 0 because |a, b⟩ and |a', b'⟩ are distinct computational basis pairs (Liouville-space inner product = δ_{aa'} δ_{bb'}, and at least one of a ≠ a' or b ≠ b' holds for a size-2 orbit). Combining Eqs. 3, 5, 6:

    ⟨sym|D|sym⟩ = (1/2) · (−2) · [Σ_{l ∈ Δ(a, b)} γ_l + Σ_{l ∈ Δ(a, b)} γ_{N−1−l}]
                = −Σ_{l ∈ Δ(a, b)} (γ_l + γ_{N−1−l})
                = −Σ_{l ∈ Δ(a, b)} S_l                               (Eq. 7a)

The same calculation for ⟨antisym|D|antisym⟩ gives identically:

    ⟨antisym|D|antisym⟩ = (1/2) · [d(a, b) + d(a', b') − 0 − 0]
                        = −Σ_{l ∈ Δ(a, b)} S_l                       (Eq. 7b)

For F71-fixed pairs (a = a', b = b'), Δ(a, b) = F71(Δ(a, b)) so the multiset Δ(a, b) is F71-symmetric and Σ_{l ∈ Δ(a, b)} γ_l = (1/2) · Σ_{l ∈ Δ(a, b)} S_l, giving

    ⟨a, b|D|a, b⟩ = d(a, b) = −2 · (1/2) · Σ_{l ∈ Δ(a, b)} S_l
                  = −Σ_{l ∈ Δ(a, b)} S_l                            (Eq. 7c)

(Same form; F71-fixed entries are pure-S_l functionals as well.)

**Conclusion of Step 3:** Every diagonal D-matrix element in the F71-refined basis is a sum of pair-sums S_l, never of individual γ_l or pair-differences D_l := γ_l − γ_{N−1−l}.

### Step 4. Off-diagonal (cross-block) matrix elements.

Compute ⟨sym|D|antisym⟩:

    ⟨sym|D|antisym⟩ = (1/2) · [⟨a, b|D|a, b⟩ − ⟨a', b'|D|a', b'⟩
                                − ⟨a, b|D|a', b'⟩ + ⟨a', b'|D|a, b⟩]
                    = (1/2) · [d(a, b) − d(a', b') − 0 + 0]          (Eq. 8)

Substituting Eqs. 3 and 5:

    ⟨sym|D|antisym⟩ = (1/2) · (−2) · [Σ_{l ∈ Δ(a, b)} γ_l − Σ_{l ∈ Δ(a, b)} γ_{N−1−l}]
                    = −Σ_{l ∈ Δ(a, b)} (γ_l − γ_{N−1−l})
                    = −Σ_{l ∈ Δ(a, b)} D_l                          (Eq. 9)

**Cross-block matrix elements depend only on pair-differences D_l.** They vanish identically when D_l = 0 for all l, i.e. when γ is F71-palindromic; under any non-palindromic γ they are generally nonzero, which is the operator-level F71 breaking captured by `InhomogeneousGammaF71BreakingWitness.F71AsymmetryNorm`. Single elements can still vanish, for instance when Δ(a, b) is a mirror pair {l, N−1−l} or empty, but the block as a whole does not: each two-cell orbit puts Eq. 9's value into both cross blocks, a mirror-fixed cell carries a palindromic Δ and contributes 0, so the squared cross-block Frobenius norm is the sum of (Σ_{l ∈ Δ(a, b)} D_l)² over all 4^N cells. There the bits a_l ⊕ b_l are uniform and Σ_l D_l = 0, which gives exactly 2^(N−1)·(Σ_l D_l²)^(1/2), the witness's asymmetry norm times 2^(N−1), zero only at palindromic γ.

### Step 5. Hamiltonian contribution is γ-independent and F71-block-diagonal.

The unitary part −i[H, ·] is γ-independent. H itself is F71-symmetric (chain XY: bond (b, b+1) maps to bond (N−2−b, N−1−b) = (N−1−(b+1), N−1−b) under site reversal; the bond set is preserved). Therefore the super-operator [H, ·] commutes with the F71-action P_F71 ⊗ P_F71 on Liouville space, which means it is block-diagonal in the F71-even/odd decomposition:

    ⟨sym|[H, ·]|antisym⟩ = 0                                         (Eq. 10)

The Hamiltonian contribution to the diagonal blocks is independent of γ, hence trivially in the "depends only on S_l" class.

### Step 6. Conclusion: diagonal-block spectrum is a function of the indexed pair-sums S_l.

Combining Steps 3, 5, 6:

    ⟨sym|L|sym⟩ = ⟨sym|−i[H, ·]|sym⟩ + ⟨sym|D|sym⟩
                = (γ-independent term) + (−Σ_{l ∈ Δ(a, b)} S_l)      (Eq. 11a)

    ⟨antisym|L|antisym⟩ = (γ-independent term) + (−Σ_{l ∈ Δ(a, b)} S_l)   (Eq. 11b)

    ⟨sym|L|antisym⟩ = 0 + (−Σ_{l ∈ Δ(a, b)} D_l)                    (Eq. 12)

The F71-refined diagonal blocks (F71-even × F71-even and F71-odd × F71-odd) of L therefore depend on the per-site γ-distribution **only through the indexed F71-pair-sums S_l (l = 0..⌊(N−1)/2⌋), equivalently through γ_sym as a vector**. This is the *assignment* l ↦ S_l, not merely the multiset {S_l}: by Eq. 7a each diagonal element is a sum of S_l over the specific differing-site set Δ(a, b), so reassigning which site-pair carries which pair-sum changes the blocks (the identical-structure J-axis sibling F92 exhibits a concrete N=6 same-multiset / different-assignment pair with distinct block spectra). Eigenvalues of the diagonal blocks are similarity-invariants of those blocks and hence functions of the same indexed S_l.

### Step 7. Corollary: 90° rotation as anti-palindromic-orbit involution.

The 90° rotation R_{90} : γ_l ↦ 2γ_avg − γ_{N−1−l} is well-defined on per-site γ-distributions (γ_avg = (1/N)·Σγ_l is preserved: Σ_l (2γ_avg − γ_{N−1−l}) = 2N γ_avg − Σ_l γ_{N−1−l} = 2N γ_avg − N γ_avg = N γ_avg, so γ_avg' = γ_avg).

Compute the new pair-sum:

    S_l' := γ_l' + γ_{N−1−l}'
          = (2γ_avg − γ_{N−1−l}) + (2γ_avg − γ_l)
          = 4γ_avg − S_l                                            (Eq. 13)

So R_{90} maps S_l ↦ 4γ_avg − S_l. The pair-sum is generally NOT invariant; it is invariant precisely on the orbit where 4γ_avg − S_l = S_l, i.e. S_l = 2γ_avg for all l. **This is exactly the F71-anti-palindromic condition.** On this orbit, R_{90} is an involution (applying it twice: S_l → 4γ_avg − S_l → 4γ_avg − (4γ_avg − S_l) = S_l), and every γ in the orbit has the same pair-sum multiset {S_l = 2γ_avg : l = 0..⌊(N−1)/2⌋}.

By Step 6 (the diagonal blocks depend only on the indexed pair-sums l ↦ S_l, which on this orbit is the constant assignment S_l = 2γ_avg), all γ-distributions in the F71-anti-palindromic orbit at fixed γ_avg yield identical F71-refined diagonal-block spectra, equal to the spectrum at uniform γ = γ_avg (a member of the orbit since uniform γ has S_l = 2γ_avg for all l trivially).

### Refined statement and scope clarification.

The proof shows two things:

1. **Strong (indexed-pair-sum claim).** The F71-refined diagonal-block spectrum is a function of the indexed pair-sums S_l (equivalently, of γ_sym as a vector) alone. It is therefore invariant under **within-pair redistribution**: moving dephasing between mirror-partner sites while holding each pair-sum S_l fixed leaves the diagonal blocks bit-identical, no matter how the individual γ_l split within the pair. It is **not** invariant under reassigning the same multiset of pair-sums to different site-pairs (that changes the indexed S_l, hence the blocks); the dependence is on the assignment l ↦ S_l, not on the bare multiset {S_l}.

2. **Anti-palindromic corollary (the originally claimed F91).** Within the orbit S_l = 2γ_avg ∀l, all γ are equivalent on the diagonal-block level; the 90° rotation R_{90} fixes each of them.

The empirical witness rows (uniform = monotonic anti-palindromic = non-monotonic anti-palindromic, all at S_l = 0.9 = 2·0.45) are all in the same anti-palindromic orbit; the breaking rows (permuted, concentrated) have different {S_l} multisets and thus distinct diagonal-block spectra. Both facts are now derived, not just empirical.

---

## What this is NOT

- This is **not** a claim about the full-L spectrum. Full L has F71-cross-blocks; anti-palindromic γ leaves the diagonal blocks invariant but shifts the cross-block content, and the full eigenvalue computation (which mixes both) generally differs between anti-palindromic and uniform γ. As a set the full-L spectrum is even in the anti-palindromic part, since the mirror turns its sign ([PROOF_MIRROR_ORDER_SORTING](PROOF_MIRROR_ORDER_SORTING.md)), so a level that stands alone moves from second order on.
- This is **not** a stronger form of F1. F1 says spectrum is symmetric under λ ↦ −2Σγ − λ regardless of γ-distribution; F91 says the diagonal-block spectrum at fixed γ_avg is invariant under the 90°-rotation in γ-distribution-space. Different axes.
- This is **not** equivalent to F71 symmetry. F71 requires γ palindromic (γ_l = γ_{N−1−l}); F91 only requires γ anti-palindromic around mean (γ_l + γ_{N−1−l} = 2γ_avg). Anti-palindromic γ is strictly outside F71-symmetric γ (with the trivial exception of uniform γ which lies in both).

---

## Anchors

- Memory record (private auto-memory store, not in the repo; the repo-resident synthesis is `reflections/ON_THE_NINETY_DEGREE_GAMMA.md` below): `project_anti_palindromic_is_ninety_degrees.md` (synthesis), `project_time_is_gamma0_observer.md` (motivation from γ as Beobachter).
- Typed C# Claim: `F71AntiPalindromicGammaSpectralInvariance` (Tier1Derived as of 2026-05-12, two typed parents: `JointPopcountSectors`, `F71MirrorBlockRefinement`).
- Sister Claim on the operator side: `NinetyDegreeMirrorMemoryClaim` in `Pi2KnowledgeBaseClaims.cs`.
- Sister proofs on other parameter axes: J-side `./PROOF_F92_BOND_ANTI_PALINDROMIC_J.md`; h-detuning-side `./PROOF_F93_DETUNING_ANTI_PALINDROMIC.md`.
- Inventory: `docs/SYMMETRY_FAMILY_INVENTORY.md`; reflection: `reflections/ON_THE_SYMMETRY_FAMILY.md`.
- Interpretive home (the γ-as-observer / memory reading the "What this is about" draws on): `reflections/ON_THE_NINETY_DEGREE_GAMMA.md` (the γ-side memory reflection), `reflections/ON_FORGETTING.md` (rates = the inheritance, phases = the now; forgetting = the rates moved), and the operator-side twin `NinetyDegreeMirrorMemoryClaim` (`Pi2KnowledgeBaseClaims.cs`, the mirror that "projects everything onto itself so that it does not forget").
- Perspectival-time home (what "two observers clock each site differently, yet agree on the memory" IS): an inhomogeneous chain has no single clock, each site carries its own rate of proper time (`reflections/ON_THE_NINETY_DEGREE_GAMMA.md`); the same picture is the Perspectival Time Field, `hypotheses/PERSPECTIVAL_TIME_FIELD.md` (painters around a mountain, "reality is what happens between us"). There the felt time a painter paints is α_i·t, so the disagreement is a rescaling of t; the invariant they agree on is the mountain between them (here the diagonal-block spectrum). Computed live in C# by `Symphony.PaintersMovement` (`compute/RCPsiSquared.Diagnostics/Foundation/Symphony.cs`), whose `FitAlpha` fits each painter's α_i by minimizing Σ_t (P_A(α_i·t) − P_B(t))² at uniform γ. The open-system clock has two hands (F2b, "the two clocks"): the Takt hand (the dephasing floor 2γ, γ₀ = γ_avg the Taktgeber) and the coherence hand (ω_mem = 2J·cos(π/(N+1)), pure Hamiltonian frequency). F91 and PTF probe opposite hands of this one clock: F91 reshuffles the Takt hand (the per-site γ_l, holding the mean γ₀ fixed, the anti-palindromic orbit); PTF perturbs the coherence hand (a J-defect, holding γ uniform at γ₀). The Taktgeber γ₀ is fixed in both; the two probes touch different hands of the same clock, not different clocks.
- Empirical witnesses: `compute/RCPsiSquared.Core.Tests/BlockSpectrum/F71AntiPalindromicGammaSpectralInvarianceTests.cs` (N=4, 5, 6) + live CLI runs via `block-spectrum --gamma-list ... --refine f71` (Phase 5).
