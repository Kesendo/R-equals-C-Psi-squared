# MirrorWorld objects: the access layer

The full account of each object of this group whose account is longer than a line of the README's table, in the words it had as a row of that table. The index, one line per object, is [What is here](../README.md#what-is-here); each object's own head comment sits in its `.cs` file.

## Marginal

[`Marginal.cs`](../Marginal.cs)

**the local page** (adopted 2026-07-12, the k=2 doorway): the reduced state of a chosen site-set, the partial trace as an atom -- lifted from the two inline kernels the F72 and F73 pins already carried. LIVE reads (recomputed from the cloud at read time); obeys F70 (`PROOF_DELTA_N_SELECTION_RULE`): a \|S\|-site page carries only \|Δpopcount\| ≤ \|S\| content. Works over `Field` and `Restless`; keep-order defines the page bits (little-endian)

## DoubleSlit

[`DoubleSlit.cs`](../DoubleSlit.cs)

**the double slit, composed** (2026-07-12): `Field` at N=1 named under the phenomenon so it is recognizable where the atoms alone were not; humps = the immortal diagonal, fringe = the between paying −2γ, V = 2\|ρ_LR\|/(ρ_LL+ρ_RR). Nothing new computed; meaning in `docs/quantum/DOUBLE_SLIT_TRANSLATED.md`, run mode `doubleslit`

## Cat

[`Cat.cs`](../Cat.cs)

**Schrodinger's cat, composed** (2026-07-12): `Field` at N, the k=N twin of `DoubleSlit` -- two definite branches \|0..0>,\|1..1> (the immortal diagonal) + the coherence between them (k=N) paying −2Nγ, dying N× faster than the slit's k=1. Nothing new computed; meaning in `docs/quantum/SCHRODINGERS_CAT_TRANSLATED.md`, run mode `cat N`

## SpookyAction

[`SpookyAction.cs`](../SpookyAction.cs)

**spooky action, composed** (2026-07-12): the k=2 middle of the triptych the slit (k=1) and the cat (k=N) are the ends of -- `Field` at N=2 holding the Bell skeleton + the two `Marginal` pages. The sock drawer (00/11 records) is immortal; the spook \|00⟩⟨11\| pays −2γ·2 = −2(γ_A+γ_B); the pages are BLIND to it (F70 kinematics), and in the living world page A stays I/2 exactly, as under every Z profile (no k=1 content, H keeps the poles), while the carrier pays only the watched side's rate. Meaning in `docs/quantum/SPOOKY_ACTION_TRANSLATED.md`, run mode `spooky`

## Witness

[`Witness.cs`](../Witness.cs)

**the witness reading** (adopted 2026-07-18, F135 + F136): who records and WHAT, read off pair pages in closed form (no propagator, no eigensolver) -- private watchers must be even, the shared dressers' parity picks the family (all even + write bond -> pointer record, Z_S in the ZY channel; all odd -> Bell record 1/2 Phi + 1/2 Psi with ZERO pointer content; mixed -> dark), the Bell letter alternates YY/XX with the dresser count m (sign(c1c2) = (-1)^m, signs closed-form), the hinge V_S = 0 is global (a pendant S role-swaps into its neighbor's witness), and the prices are exact (Bell pays both sites, pointer only the witness, the writers' watching is free). First sighting FROM the reading: the anti-pointer FANS OUT -- K_{R+1,2} gives deg(S) = 2 yet R perfect XX bits and a Bell-record clique among the corners (Law B's deg-bound belongs to the pointer family only). Uniform statics = HEB 2004 + the evolution's degree rotation, credited in `docs/proofs/PROOF_RECORD_LETTER_LAW.md`. Parallel ZZ entries touching either page site are summed as exact binary64 dyadics; an effective edge that is not exactly representable as a finite binary64 value is rejected before integer/parity classification. Run mode `witness`
