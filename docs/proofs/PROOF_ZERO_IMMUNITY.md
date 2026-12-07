# Zero-Sector Immunity: The Palindrome Holds on the Diagonal (w=0) and (w=N) Blocks for Every 2-Body Hamiltonian

**Tier:** 1 (analytical proof) + 2 (numerical verification at N=3, N=4 to 10⁻¹⁵ precision).
**Date:** 2026-04-25
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Companion:** [V-Effect Boundary Localization](../../experiments/mirror/V_EFFECT_BOUNDARY_LOCALIZATION.md) (numerical results), [Bit-b Parity Symmetry](PROOF_BIT_B_PARITY_SYMMETRY.md) ([L, Π²] = 0 analytically), [Zero Is the Mirror](../../hypotheses/ZERO_IS_THE_MIRROR.md) (Σγ=0 as the unitary ground state)
**Typed claim:** [`ZeroSectorImmunityClaim`](../../compute/RCPsiSquared.Core/Symmetry/ZeroSectorImmunityClaim.cs) (Tier 1 derived; parents F1PalindromeIdentity + F61 + F63 + AbsorptionTheoremClaim). **Live witness:** `inspect --root zeroimmune` ([`ZeroSectorImmunityWitness`](../../compute/RCPsiSquared.Diagnostics/Foundation/ZeroSectorImmunityWitness.cs)) builds a random parity-violating 2-body H and reads ‖M|(w=0)‖ = ‖M|(w=N)‖ ≈ 0 while ‖M‖ > 0 (added 2026-06-15, closing the typed-layer gap).

---

## Abstract

The palindromic residual M = Π·L·Π⁻¹ + L + 2Σγ·I measures how far an open spin chain departs from exact mirror symmetry when its Hamiltonian is not palindromic. This proof shows that on the two extreme XY-weight sectors, w=0 (the classical strings {I, Z}^⊗N) and w=N (the fully transverse strings {X, Y}^⊗N), the diagonal blocks of the residual vanish identically for **every** 2-body Hamiltonian under Z-dephasing at any rate per site, with no assumption on H beyond being a sum of two-site bilinears (parity-violating, exotic, and random couplings included). Three facts force it: the Z-dephasing dissipator cannot reach w=0 (I and Z commute with Z); the commutator [H, ·] cannot remain in w=0 or in w=N (the only bond term that keeps either sector is ZZ, since a letter X or Y flips its site's weight bit, and ZZ commutes with every I/Z string and, anticommuting at both of its sites, with every all-transverse string); and Π maps w=0 ↔ w=N, so the uniform −2Σγ decay at w=N returns as exactly the shift the centered palindrome requires. A single-site Z field, the one I/Z term with an odd number of Z, breaks both blocks.

The extreme sectors are thus the eternal mirror within the dissipative system: they are protected not by any choice of Hamiltonian but by the Pauli algebra itself, and they carry the Σγ=0 mirror ground state of ZERO_IS_THE_MIRROR (eigenvalues paired λ ↔ −λ) forward to every noise level. The "zero" generalizes from zero noise (Σγ=0) to zero XY-weight (w=0). On the diagonal, the palindrome-breaking, such as the V-Effect mode-orphaning first seen at N=3, sits in the boundary sectors 0 < w < N, which is where the next level of structure forms; off the diagonal it reaches w=0 and w=N as well (§"Where the theorem stops").

## Theorem statement

Let L be the Lindblad superoperator for an N-qubit chain with an arbitrary 2-body Hamiltonian H, a real combination of two-site bilinears σ_a^l σ_b^m with a, b ∈ {X, Y, Z}, and Z-dephasing rates γ_l per site:

```
L(ρ) = −i [H, ρ] + Σ_l γ_l · (Z_l · ρ · Z_l − ρ).
```

Let Π be the per-site conjugation operator with Π·σ_a·Π⁻¹ given by I↔X (sign 1), Y↔Z (sign i). Let w(σ_α) = Σ_l 𝟙[α_l ∈ {X, Y}] (XY-weight, "bit_a" total).

Define the centered residual:

```
M = Π · L · Π⁻¹ + L + 2Σγ · I    where Σγ = Σ_l γ_l.
```

**Theorem (Zero-Sector Immunity).** The matrix M restricted to the (w=0, w=0) block is identically zero for **every** 2-body Hamiltonian H, regardless of whether H respects bit_a or bit_b parity. Equivalently, for every pair of Pauli strings σ_α, σ_β ∈ {I, Z}^⊗N:

```
⟨σ_α | (Π · L · Π⁻¹ + L + 2Σγ · I) | σ_β⟩ = 0.
```

The analogous statement holds for the (w=N, w=N) block: there L carries the dissipator's uniform −2Σγ and no Hamiltonian part (Lemma 2', below), and Π carries the empty (w=0, w=0) block of L onto it, so the same cancellation −2Σγ + 0 + 2Σγ = 0 closes it.

## Proof

### Lemma 1: dissipator vanishes on w=0 strings

Let σ_α be a w=0 Pauli string: σ_α = ⊗_l σ_{α_l} with α_l ∈ {I, Z}. Then for every site l:

- If α_l = I: Z_l · I_l · Z_l = Z_l² = I_l = σ_{α_l}. ✓
- If α_l = Z: Z_l · Z_l · Z_l = Z_l = σ_{α_l}. ✓

Both σ_{α_l} = I and σ_{α_l} = Z commute with Z_l. Therefore Z_l · σ_α · Z_l = σ_α, and:

```
D_{Z_l}(σ_α) = Z_l · σ_α · Z_l − σ_α = 0     for σ_α in w=0.
```

The full Z-dephasing dissipator gives zero on the w=0 sector.

### Lemma 2: (w=0, w=0)-block of [H, ·] vanishes

Let H = Σ bond_term be a 2-body Hamiltonian, written on chain bonds (l, l+1) for definiteness; nothing below uses adjacency, so any pair of sites (l, m) works the same way. Each bond_term has the form J · σ_a^l · σ_b^{l+1} with a, b ∈ {0, 1, 2, 3} = {I, X, Y, Z} and J real (Hermiticity).

For σ_α in w=0 (each site I or Z), consider [bond_term, σ_α]. Per site l, the relevant operations are:

| σ_a (Hamiltonian) | σ_{α_l} | σ_a σ_{α_l} | σ_{α_l} σ_a | result Pauli |
|--------------------|---------|--------------|--------------|---------------|
| I | I | I | I | I (in w=0) |
| I | Z | Z | Z | Z (in w=0) |
| X | I | X | X | X (raises bit_a) |
| X | Z | XZ = −iY | ZX = iY | ±iY (raises bit_a) |
| Y | I | Y | Y | Y (raises bit_a) |
| Y | Z | YZ = iX | ZY = −iX | ±iX (raises bit_a) |
| Z | I | Z | Z | Z (in w=0) |
| Z | Z | I | I | I (in w=0) |

For [bond_term, σ_α], the per-site action either preserves bit_a (when σ_a ∈ {I, Z}) or raises bit_a by one (when σ_a ∈ {X, Y}).

For a 2-body bond_term σ_a^l σ_b^{l+1} acting on σ_α in w=0: the resulting Pauli string has bit_a = (bit_a(a) at site l) + (bit_a(b) at site l+1). So:

- (I, I), (I, Z), (Z, I), (Z, Z) bond pairs (i.e., bond_term ∈ {II, IZ, ZI, ZZ}): commutator stays in w=0 sector.
- (X or Y, I or Z), (I or Z, X or Y) bond pairs: commutator raises weight by 1 → goes to w=1.
- (X or Y, X or Y) bond pairs: commutator raises weight by 2 → goes to w=2.

The only **non-trivial** 2-body bond_terms (i.e., not pure identity) that stay in w=0 are:

```
{IZ, ZI, ZZ}.
```

(II is just a constant shift in the Hamiltonian, contributes zero to the commutator.)

Of these:
- IZ and ZI are 1-body terms (single-site Z-fields), not 2-body bond couplings.
- **ZZ** is the only proper 2-body bond term that preserves w=0.

For ZZ acting on σ_α in w=0: each Z commutes with each I or Z. Therefore [Z_l Z_{l+1}, σ_α] = 0 for any σ_α with α_l ∈ {I, Z} and α_{l+1} ∈ {I, Z}.

Combining both observations: for any 2-body Hamiltonian H and any σ_α in w=0:

```
projection of [H, σ_α] onto w=0 sector = 0.
```

Equivalently, the (w=0, w=0)-block of the commutator superoperator [H, ·] is identically zero.

### Lemma 3: Π maps w=0 ↔ w=N

Π acts per site as I→X (sign 1), X→I (sign 1), Y→iZ (sign i), Z→iY (sign i). On bit_a:

| input | bit_a | output | bit_a |
|-------|-------|--------|-------|
| I | 0 | X | 1 |
| X | 1 | I | 0 |
| Y | 1 | iZ | 0 |
| Z | 0 | iY | 1 |

Per site, Π flips bit_a: 0 ↔ 1. Therefore on N sites, Π maps total weight w → N − w. In particular:

- w=0 → w=N
- w=N → w=0

The (w=0, w=N) sector pair is closed under Π action.

### Lemma 4: dissipator on w=N gives −2Σγ uniformly

Let σ_β be a w=N Pauli string: each site has σ_{β_l} ∈ {X, Y}. For each l:

Z_l · X_l · Z_l = −X_l (anti-commutation). Z_l · Y_l · Z_l = −Y_l. Either way, Z_l σ_{β_l} Z_l = −σ_{β_l}.

For the full string: Z_l σ_β Z_l = (−1) · σ_β (the −1 comes from the site l where Z anti-commutes; all other sites are unchanged since Z_l commutes with σ_{β_m} for m ≠ l, regardless of σ_{β_m}, because [Z_l, anything on site m] = 0).

So D_{Z_l}(σ_β) = Z_l σ_β Z_l − σ_β = −σ_β − σ_β = −2 σ_β.

Total dissipator: Σ_l γ_l · D_{Z_l}(σ_β) = Σ_l γ_l · (−2 σ_β) = −2 Σγ · σ_β.

```
dissipator(σ_β) = −2Σγ · σ_β   for σ_β in w=N.
```

### Combining: the (w=0, w=0)-block of M

For σ_α, σ_β in w=0, compute ⟨σ_α | M(σ_β) ⟩ where M = Π·L·Π⁻¹ + L + 2Σγ · I.

**L(σ_β):**
- L(σ_β) = −i [H, σ_β] + dissipator(σ_β).
- dissipator(σ_β) = 0 (Lemma 1).
- (w=0, w=0)-projection of −i[H, σ_β] = 0 (Lemma 2).

So the (w=0, w=0)-projection of L(σ_β) = 0.

**Π·L·Π⁻¹(σ_β):**

First, Π⁻¹ takes σ_β (w=0) to a w=N string σ_β' with some phase: Π⁻¹(σ_β) = (−i)^{|σ_β|_Z} · σ_β'' where σ_β'' has X on sites where σ_β has I, and Y on sites where σ_β has Z.

Apply L to σ_β'':
- L(σ_β'') = −i [H, σ_β''] + dissipator(σ_β'').
- dissipator(σ_β'') = −2Σγ · σ_β'' (Lemma 4).
- For the [H, σ_β''] part, **Lemma 2'** (the w=N analogue of Lemma 2): a bond letter X or Y on a site where σ_β'' carries X or Y gives I or Z there (X·X = I, X·Y = iZ, Y·X = −iZ, Y·Y = I), so the product leaves w=N; a letter I or Z keeps the site transverse. The (w=N, w=N)-projection of [H, σ_β''] therefore comes only from bond terms built of I and Z, which among the bilinears is ZZ alone. ZZ anticommutes with σ_β'' at both of its sites, so it commutes with σ_β'', and the projection is zero.

Now apply Π to L(σ_β''). Π maps w=N → w=0. The (w=0)-projection of Π(L(σ_β'')) equals Π applied to the (w=N)-projection of L(σ_β'').

Specifically, the dissipator part: Π(−2Σγ · σ_β'') = −2Σγ · Π(σ_β'') = −2Σγ · (phase factor) · σ_β.

Combining the phase factors of Π and Π⁻¹: Π · Π⁻¹ = identity, so Π·(Π⁻¹(σ_β)) = σ_β. The compounded phases cancel, giving:

(w=0, w=0)-projection of Π · (dissipator part of L · Π⁻¹) (σ_β) = −2Σγ · σ_β.

For the Hamiltonian part, Π carries the (w=N, w=N)-projection of −i[H, ·] onto the (w=0, w=0) block (Lemma 3), and that projection is zero (Lemma 2'):

(w=0, w=0)-projection of Π · (−i[H, ·]) · Π⁻¹ on w=0 strings = 0.

Therefore:

```
(w=0, w=0)-projection of Π·L·Π⁻¹(σ_β) = −2Σγ · σ_β + 0 = −2Σγ · σ_β.
```

**M(σ_β) = Π·L·Π⁻¹(σ_β) + L(σ_β) + 2Σγ · σ_β:**

(w=0, w=0)-projection:

```
−2Σγ · σ_β + 0 + 2Σγ · σ_β = 0.    ∎
```

## What this proof says cleanly

1. **The dissipator can never reach the w=0 sector.** Z-dephasing is built from Z operators, which commute with all w=0 Pauli strings. There is no decay, no information loss, no thermalization within w=0.

2. **The Hamiltonian commutator can never stay in w=0.** Any bond term that preserves w=0 is built from Z operators, and Z commutes with all w=0 strings. So [H, ·] maps w=0 strings either out of w=0 (to higher weights) or trivially to zero.

3. **The Π-conjugation perfectly accounts for the dissipator shift.** Π maps w=0 ↔ w=N. On w=N, dissipator gives −2Σγ uniformly. Π brings this back to w=0 as exactly the −2Σγ shift that the palindrome relation requires.

These three facts together force the (w=0, w=0)-block of the palindromic residual to vanish identically, **without any assumption on the form of H beyond being a sum of two-site bilinears**.

## What this implies structurally

The "extreme sector" w=0 is the algebraic fixed point of the Lindblad palindrome. Whatever sum of two-site bilinears we write down (Heisenberg, XXZ, XY-model, parity-violating exotic, even random), the (w=0, w=0)-block of the palindromic residual is zero.

This means: **the parts of the operator algebra that are entirely in the {I, Z}-sector are immune to every form of 2-body coupling**. They cannot decohere (Z-dephasing trivial), they cannot evolve within the sector (the commutator carries every {I,Z} string out of it or to zero), and the diagonal block of the residual on them is zero.

The (w=N, w=N)-block has the mirrored story: w=N is "all transverse", decays at the uniform −2Σγ, and again only ZZ keeps the sector, commuting with it (Lemma 2').

On the diagonal, the V-Effect break observed at N=3 in the cases with XX or ZZ on bond (0,1) and XY on bond (1,2) ([V_EFFECT_BOUNDARY_LOCALIZATION](../../experiments/mirror/V_EFFECT_BOUNDARY_LOCALIZATION.md)) sits in the boundary sectors 0 < w < N because the extreme diagonal blocks are protected by this immunity. The same break also reaches the extremes off the diagonal, which the theorem does not cover.

## Where the theorem stops

Three limits, each computed exactly in the Pauli-string basis (unit couplings; the field at N = 3, 4, 5, the off-diagonal blocks at N = 3, 4, the one-letter terms at N = 3; [`veffect_residual_all_blocks.py`](../../simulations/mirror/veffect_residual_all_blocks.py)). The second was already read in [the V-Effect palindrome](../../experiments/mirror/V_EFFECT_PALINDROME.md), whose cross blocks w = 0↔2 and 1↔3 fire.

1. **A single-site Z field breaks both extreme blocks.** It is an I/Z term with one Z, so it anticommutes with every all-transverse string and Lemma 2' fails: a unit field on one site gives ‖M|(w=0)‖ = ‖M|(w=N)‖ = 4√2, 8, 8√2 at N = 3, 4, 5. A single-site X field breaks nothing; it leaves M = 0 everywhere.
2. **The off-diagonal blocks are not protected.** The theorem is about the diagonal blocks (w=0, w=0) and (w=N, w=N). A block that joins w=0 or w=N to another weight can carry the breaking: XX on bond (0,1) with XY on bond (1,2) gives ‖M‖ = 4√2 on the blocks (0,2), (2,0), (1,3) and (3,1) at N = 3, and at N = 4 it reaches (0,2) and (2,4) and their transposes with norm 8.
3. **Terms with one X/Y letter never touch a diagonal block.** A Pauli letter X or Y flips its site's weight bit and I or Z keeps it, so a term with m letters X or Y changes w by an amount of the same parity as m. A term with one X/Y letter (XZ, YZ, ZX, ZY) has no diagonal part at all, and when it breaks the palindrome it does so only in the blocks (w, w ± 1): YZ on every bond leaves every diagonal block of M zero and breaks (0,1), (1,2), (2,3) and their transposes at N = 3.

## Connection to ZERO_IS_THE_MIRROR

[Zero Is the Mirror](../../hypotheses/ZERO_IS_THE_MIRROR.md) shows that at Σγ = 0, the centered Liouvillian satisfies Π·L·Π⁻¹ = −L exactly, with eigenvalue pairing λ ↔ −λ.

The current theorem is a refined statement: even at Σγ > 0, the (w=0, w=0) block of L itself vanishes (no decay and no motion within the sector), and the residual's diagonal block there is zero. The "zero" of ZERO_IS_THE_MIRROR generalizes from "zero noise" (Σγ = 0) to "zero-weight sector" (w = 0). Both are about the algebra reaching back to a center where dissipation does not bite.

The deeper reading: w=0 is the eternal mirror within the dissipative system. The Hamiltonian carries w=0 strings out into w > 0, but the residual's block on w=0 itself stays at zero. The palindrome at zero is not about a single point in parameter space; it is a structural feature of the operator algebra at the extreme weight sectors, present at every Σγ ≥ 0.

## References

- [V-Effect Boundary Localization](../../experiments/mirror/V_EFFECT_BOUNDARY_LOCALIZATION.md): N=3, N=4 numerical verification.
- [Bit-b Parity Symmetry](PROOF_BIT_B_PARITY_SYMMETRY.md): [L, Π²] = 0 for all N, for Hamiltonians whose terms each hold an even number of Y's and Z's.
- [Parity Selection Rule](PROOF_PARITY_SELECTION_RULE.md): [L, n_XY-parity] = 0 (bit_a parity is conserved).
- [Zero Is the Mirror](../../hypotheses/ZERO_IS_THE_MIRROR.md): Σγ=0 as the palindromic ground state.
- [Primordial Qubit](../../hypotheses/PRIMORDIAL_QUBIT.md): C²⊗C² parity structure (bit_a, bit_b).
- [V-Effect Palindrome](../../experiments/mirror/V_EFFECT_PALINDROME.md): the original "14 of 36" empirical V-Effect finding.
