# PROOF F93: F71-anti-palindromic h spectral invariance (h-detuning Pi2-Z₄ twin of F91/F92)

**Status:** Tier 1 derived (algebraic argument parallel to F91/F92 + empirical witness to rounding at N=4, 5)
**Date:** 2026-05-12
**Authors:** Thomas Wicht, Claude (Anthropic)
**Typed claim:** [`F93DetuningAntiPalindromicSpectralInvariance.cs`](../../compute/RCPsiSquared.Core/SymmetryFamily/F93DetuningAntiPalindromicSpectralInvariance.cs)

---

## Abstract

F93 is the detuning face of the three-axis anti-palindromic family. The same anti-palindromic reshuffle that F91 runs on the dephasing rates γ and F92 runs on the bond couplings J, F93 runs on the per-site longitudinal fields h_l: for the XY chain with uniform J, per-site Z-detuning Σ_l h_l Z_l, and uniform Z-dephasing, the F71-refined diagonal-block eigenvalue multiset is invariant under any h that is F71-anti-palindromic around its mean, h_l + h_{N−1−l} = 2·h_avg. Redistribute the detuning between mirror-partner sites by equal and opposite amounts (holding each pair-sum fixed) and the diagonal-block spectrum does not move; F71 breaks as an L-symmetry in the cross-blocks, and the full-L spectrum does move.

The scope is longitudinal because the blocks are cut by popcount first, and a transverse field h_l X_l or h_l Y_l undoes that cut. The mirror's part of the argument does not read the letter: under a field along X or Y the mirror-even and the mirror-odd half of the whole operator space keep their spectra in the same way. With F91 (γ-axis) and F92 (J-axis), F93 completes the parameter-side Klein V₄ family (the operator-side Z₄'s order-2 shadow on each parameter axis): one algebraic identity (diagonal blocks see only the F71-symmetric pair-sums, never the anti-symmetric pair-differences) instantiated on every coordinate that feeds the Liouvillian. It is the parameter-side shadow of F81's operator-level Π-split, and the reflection ON_THE_NINETY_DEGREE_GAMMA reads γ₀ as the observer's clock that makes the whole family one.

## Statement

For the chain XY + per-site Z-detuning + uniform Z-dephasing Liouvillian L on N qubits (Hamiltonian H = (1/2) Σ_b J_b · (X_b X_{b+1} + Y_b Y_{b+1}) + Σ_l h_l · Z_l with uniform J, inhomogeneous h), the **F71-refined diagonal-block eigenvalue multiset** is invariant under any h-distribution satisfying

    h_l + h_{N−1−l} = 2·h_avg = (2/N)·Σ_l h_l   for all l

i.e. **h is F71-anti-palindromic around its mean**.

**Scope restriction:** the statement is about **longitudinal** h_l Z_l detuning, which keeps the joint popcounts the blocks are cut by. A transverse h_l X_l or h_l Y_l mixes them. What it leaves is the coarser cut into the mirror-even and the mirror-odd half of the whole operator space, and on these two halves the invariance holds as well: the mirror carries the field's term at site l to site N−1−l whatever its letter, so the anti-palindromic part changes sign and has no entry inside either half.

**Middle-site constraint:** for N odd, the middle site at l = (N−1)/2 is F71-fixed (l = N−1−l). Anti-palindromy then requires h_{(N−1)/2} = h_avg. For N even, all sites pair up; no middle constraint.

## Parameter-side Klein V₄ (h-axis)

Same parameter-side structure as F91 (γ-axis) and F92 (J-axis): on the h-vector, Klein V₄ = Z₂×Z₂ (two commuting involutions), the order-2 shadow of the genuine operator-side Z₄ (i⁴ = 1; `NinetyDegreeMirrorMemoryClaim`). Action on h_l (sites l ∈ {0..N−1}):

| V₄ element | Action on h_l | Order | Effect on L | Effect on F71-refined diagonal spectrum |
|---|---|---|---|---|
| e | h_l ↦ h_l | 1 | unchanged | unchanged |
| F71 (palindromic mirror) | h_l ↦ h_{N−1−l} | 2 | conjugated, L ↦ (P⊗P)·L·(P⊗P)⁻¹ | unchanged, and so is the full spectrum (every indexed U_l is preserved) |
| R₉₀ (anti-palindromic reshuffle) | h_l ↦ 2·h_avg − h_{N−1−l} | 2 | the diagonal blocks move, the cross-blocks stay: F71 is broken exactly as much as before | generally moves (U_l ↦ 4·h_avg − U_l); unchanged on the fixed set, where R₉₀ is the identity map |
| F71∘R₉₀ (mean-reflection) | h_l ↦ 2·h_avg − h_l | 2 | the diagonal blocks move as under R₉₀, the cross-blocks change sign | generally moves (the same U_l ↦ 4·h_avg − U_l); its own fixed set is uniform h alone |

R₉₀ is an involution (R₉₀² = e, not F71): it preserves each pair-difference and reflects each pair-sum about 2·h_avg (U_l ↦ 4·h_avg − U_l), with the anti-palindromic orbit U_l = h_l + h_{N−1−l} = 2·h_avg as its fixed-point set. The diagonal-block spectrum is constant there because the pair-sums are the same, site pair by site pair.

## Algebraic mechanism (parallel to F91/F92)

Define U_l := h_l + h_{N−1−l} (h-pair-sum at site-pair (l, N−1−l)), parallel to F91's S_l and F92's T_b.

The h_l Z_l detuning contributes to L diagonally in computational basis (Z_l is diagonal):

    [h_l Z_l, |a⟩⟨b|] = h_l (z_l(a) − z_l(b)) · |a⟩⟨b|

where z_l(x) = +1 if bit l of x is 0, else −1. The contribution is purely diagonal in Liouville-space.

In the F71-refined basis: diagonal-block matrix elements ⟨sym|h_l Z_l|sym⟩ pick up the average over the F71-orbit pair (a, b) and (a', b') = (F71(a), F71(b)). The h-coefficient that enters is U_l = h_l + h_{N−1−l} (since F71 maps site l ↔ N−1−l, and z_l(a') = z_{N−1−l}(a) in the orbit average).

Therefore **diagonal-block matrix elements depend on h only through pair-sums** U_l; cross-block entries depend on pair-differences h_l − h_{N−1−l}.

The XY chain Hamiltonian (uniform J) is F71-symmetric per Step 5 of PROOF_F91 (all three pages use H = (J/2)·(XX+YY); the symmetry does not depend on the factor); its share of each F71-block does not depend on h. The uniform Z-dephasing is diagonal, with eigenvalue −2γ·popcount(a⊕b) on |a⟩⟨b| and the same on its mirror image, and independent of h, so it preserves the F71-block structure.

Anti-palindromy U_l = 2·h_avg ∀l is the orbit on which all h give identical diagonal-block spectra equal to uniform h_avg.

## Empirical witness

| N | uniform h = 0.4 | anti-palindromic h | full-L Frobenius leak (F71 off-block) |
|---|---|---|---|
| 4 | spectrum reference | equal to rounding | nonzero (h_l ≠ h_{N−1−l} per pair) |
| 5 | spectrum reference | equal to rounding | nonzero |

Verified by `F93DetuningAntiPalindromicSpectralInvarianceTests.Spectrum_InvariantUnderAntiPalindromicH_*` using the F71-refined diagonal-block spectrum (`F71MirrorBlockRefinement.ComputeSpectrumPerBlock`); the full-L spectrum (via `LiouvillianBlockSpectrum.ComputeSpectrumPerBlock`) does NOT match across anti-palindromic h profiles, consistent with F91/F92's analogous caveats. A detuning does not commute with X⊗N, so both engines solve every sector for this H instead of pairing them.

## The three-axis family is complete (so far)

F91 + F92 + F93 cover the three parameter axes that:
1. Appear in chain XY+Z-deph+h_l Z_l Hamiltonian/dissipator at the bilinear-coupling level
2. Preserve joint-popcount conservation (no transverse fields, no T1 amplitude damping)
3. Have non-trivial F71 action (each axis transforms under bit-reversal of the site index)

Further parameter axes (e.g. T1 rates if T1 is added per site; ZZ-couplings if Heisenberg chain replaces XY chain) would extend the family. The structural identity is generic; each new axis is a new typed Claim by the same template.

## Anchors

- Memory record: F91 + F92 + F93 close the three-axis family for chain XY+Z-deph+h_l Z_l
- Typed claim: `F93DetuningAntiPalindromicSpectralInvariance` (Tier1Derived, two parents)
- Sister proofs: F91 `./PROOF_F91_GAMMA_NINETY_DEGREES.md`, F92 `./PROOF_F92_BOND_ANTI_PALINDROMIC_J.md`
- Inventory: `docs/SYMMETRY_FAMILY_INVENTORY.md`
- Reflection: `reflections/ON_THE_SYMMETRY_FAMILY.md`
