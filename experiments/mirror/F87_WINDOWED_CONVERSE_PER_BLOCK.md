# The Windowed F87 Converse, Per Block: Where the Odd Cycle Breaks the Pairing

**Status:** A localization, not a proof: it says where the break sits. The per-block decomposition
is analytic (the transpose relation M(−ω) = M(ω)^T) and verified bit-exact at N=4; the localization
(which block breaks) is read off the same N=4 anchor. That a non-bipartite pair is hard is proved
elsewhere: on the whole diagonal cell by the count of the two ends of the spectrum
([the F103 proof §7.3](../../docs/proofs/PROOF_F103_F87_Z2_CUBED_REFINEMENT.md)), and on the letters, in
the windowed regime at every γ > 0, by the
[two-reflection theorem](../../docs/proofs/PROOF_F87_WINDOWED_MONOMIAL_CONVERSE.md) §5 (F117,
verifier [`simulations/f87_pascal_gram_positivity.py`](../../simulations/f87_pascal_gram_positivity.py)).
**Date:** 2026-05-30
**Authors:** Thomas Wicht, Claude (Opus 4.8)
**Script:** [`simulations/f87_block_localize.py`](../../simulations/f87_block_localize.py)
**Builds on:** [the F103 proof §7.3](../../docs/proofs/PROOF_F103_F87_Z2_CUBED_REFINEMENT.md) (the
first-order reduction, [`f87_first_order_degenerate.py`](../../simulations/f87_first_order_degenerate.py)),
[the bipartite-chirality diagonal cell](BIPARTITE_CHIRALITY_DIAGONAL_CELL.md) (the criterion + the
clock's tick), the chiral K ([the K-partnership proof](../../docs/proofs/PROOF_K_PARTNERSHIP.md)), and
the F80 one-sidedness of M ([the F80 proof](../../docs/proofs/PROOF_F80_BLOCH_SIGNWALK.md)).

---

## The question

The F87 trichotomy sorts a Pauli pair, under single-letter dephasing, into truly / soft / hard by
whether the Liouvillian spectrum pairs each λ with −λ − 2σ. The pairs of this page are those of the
[diagonal cell](BIPARTITE_CHIRALITY_DIAGONAL_CELL.md), for Z-dephasing words with an even number of X and Y
together and an odd number of Y and Z together. §7.3 reads the windowed
converse (non-bipartite ⟹ hard, body count k < N) as a first-order-in-γ statement: at γ = 0 the
Liouvillian L = −i[H, ·] is purely imaginary and trivially symmetric about −σ; the break grows
first order in the dephasing tick, and the **degenerate first-order dephasing block** , the
dissipator D̂ diagonalized within each degenerate-frequency subspace of the H-eigenbasis coherences
|E_a⟩⟨E_b| , reproduces the actual break bit-exact, with c = 0 ⟺ bipartite. This note asks
not *why* the block spectrum fails to pair, but **where**.

## The decomposition: the pairing is per block

The first-order modes are μ = −iω + γ·s, where ω = E_a − E_b is the frequency and s is an
eigenvalue of the per-frequency dephasing block

```
M_ω[(a',b'),(a,b)] = Σ_l ⟨E_a'|Z_l|E_a⟩ ⟨E_b|Z_l|E_b'⟩  −  N·δ.
```

The palindrome sends μ to −μ − 2σ = −i(−ω) + γ·(−s − 2N) (σ = Nγ): a mode in the **−ω block** with
shift −s − 2N. Now the backbone. Exchanging a and b turns
the minus-frequency block into the transpose of the plus-frequency one,

```
M(−ω) = M(ω)^T,
```

so the two share a spectrum (verified to machine precision, max ±ω mismatch ≈ 2·10⁻¹⁴). The
partner shifts −s − 2N therefore have to land back in the *same* block's spectrum, and the
palindrome collapses to a condition **on each block separately**:

> **soft ⟺ for every frequency ω, the block spectrum {s ∈ eig M_ω} is symmetric about −N**
> (equivalently, the pure Z-overlap part Z_ω := M_ω + N·I is symmetric about 0).

A hard pair cannot pair its full spectrum because at least one of its frequency blocks is itself
asymmetric about −N. This is finer than "the spectrum fails to pair": it says the failure is
block-local.

## What the blocks show (N = 4)

The size-weighted sum of the per-block asymmetries about −N reproduces the measured break c
exactly ([`f87_block_localize.py`](../../simulations/f87_block_localize.py)):

```
SOFT  XXZ+ZXX  (bipartite)      c = 0.0000   no block breaks
FLUX  IXY+XIY  (non-bipartite)  c = 0.1191   ω=0 (size 40)  +  (±2,     each 0.369)
REAL  XXZ+XZX  (non-bipartite)  c = 0.2559   ω=0 (size 40)  +  (±1.236, each 0.667)  +  (±3.236, each 0.298)
```

Three facts fall out:

1. **The ω = 0 block always breaks.** This is the diagonal-frequency sector: the populations
   |E_a⟩⟨E_a| together with any same-energy coherences. In both hard cases it is the robust
   breaker (FLUX 0.32, REAL 0.48), present whenever the pair is hard.
2. **The ω ≠ 0 blocks break in equal ± pairs.** This is exactly the transpose relation
   M(−ω) = M(ω)^T: the +ω and −ω blocks share a spectrum, so they share an asymmetry.
3. **A bipartite pair breaks nothing**, block by block, consistent with c = 0.

## Why ω = 0 is the cleanest place to attack the converse

When a chiral K exists, V = X^⊗N·K commutes with H and anticommutes with every Z_l. Multiplying a coherence
by it from the right, ρ ↦ ρV, therefore keeps the frequency and turns the sign of every Z_l ρ Z_l: it maps each
ω block to itself and Z_ω to −Z_ω, so every block is symmetric about 0. That is fact 3.

What sets ω = 0 apart is the identity. It commutes with every H and stands in Z₀ at the top, at +N, so its
partner at −N has to be found in the same block, and that partner is V. With an odd cycle there is none, and
ω = 0 is the block the table shows breaking in every hard case. For two Mixed templates the question for this
one block, Z₀ symmetric about 0 ⟺ bipartite, is whether −N is reached at all; with a pure-D template −N can
be reached too, but less often than +N. That is the cleanest entry for a proof.

## Honest status

- **A localization, not a proof** (the proofs are named in the Status note).
  What is added: the pairing is *per block* (analytic, via the transpose relation), and the break
  *localizes* (ω = 0 always; ω ≠ 0 in equal ± pairs). The set-level claim becomes per-block:
  Z_ω symmetric about 0 at every ω ⟺ bipartite.
- **The transpose relation is N-general; the localization table is N = 4** (the §7.3 /
  BIPARTITE_CHIRALITY anchor). The per-block reduction does not depend on N.
- **First-order (small-γ) statement.** It reads the converse off the degenerate first-order
  blocks; §7.3's result (first-order reproduces the break bit-exact) is what licenses that.
- **Windowed only.** At full support (k = N) two mixed terms never close an odd cycle (§7.4, the
  flip-generator |S| ≤ 2 argument); this note is only about the windowed regime k < N, where one
  can appear.

## Anchor

- Script: [`f87_block_localize.py`](../../simulations/f87_block_localize.py) (per-block asymmetry,
  the size-weighted sum = c, and the transpose check M(−ω) = M(ω)^T).
- The ω = 0 block alone decides soft or hard; [the F103 proof §7.5](../../docs/proofs/PROOF_F103_F87_Z2_CUBED_REFINEMENT.md)
  derives it.
