# PROOF: Two Pairs Beside One Dephased Seat

**Status:** Tier 1, by hand, with an exact test. Two pairs of qubits stand beside one or more further ones, one of these further ones dephased along Z, all joined by Heisenberg bonds. If every qubit outside the pairs is joined to the four alike, the four bonds between the pairs are equal, and the only fields are of one size, along one direction perpendicular to z on both qubits of the first pair and along another on both of the second, then the spectrum is a palindrome at every real strength, whatever the bonds inside the two pairs (§2). With a nonzero field, the two directions not on one line, unequal bonds inside the pairs and the seat joined to the pairs, neither a colouring nor a site symmetry carries it (§3). The smallest case has five qubits. The counts of §4, what the cube's instruments see and the rows that break are readings at the rows named there.
**Date:** 2026-12-24
**Registry:** [F165](../ANALYTICAL_FORMULAS.md#f165), the index of the proof this page stands beside.
**Authors:** Thomas Wicht, Claude (Opus 5.6)
**Builds on:** [F158](PROOF_PALINDROME_TWO_END_COUNT.md) (an invertible operator that commutes with H and anticommutes with every jump carries the palindrome); [one dephased seat](PROOF_ONE_DEPHASED_SEAT.md) (the setting, the words, and the cases at N = 3, 4 and 7 beside which this one stands); [F157](../ANALYTICAL_FORMULAS.md#f157) (the blind seat).

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader)

docs/proofs/PROOF_ONE_DEPHASED_SEAT.md: the setting; the N = 4 family (a pair met through its difference); the N = 7 triangles; class S (a pair's singlet at N = 3); the double singlet at N = 5; the carriers' locality; the sheet and blindness
docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md: Lemma 3 (an invertible far element built block by block); §(f11), step 5 (far elements of orthogonal ranges add); §(e)
docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md, Theorems 4 and 7: both ends split by a conserved charge, diagonal in Z
docs/proofs/PROOF_UNIFORM_LAW.md, Layer A: multiplicity space times spin, the general form of a group met through its total spin
docs/proofs/PROOF_RING_N4_DIHEDRAL_LOCK.md, Sections 2 and 3: two pairs with equal bonds across, H = J·S_A·S_B
docs/proofs/PROOF_STAR_OPTICAL_CONFOCAL_SATURATION.md, experiments/spectral/STAR_CONFOCAL_LIMIT.md: a star's leaves met through their total spin
docs/THE_ONE_SQUARE.md, "Where the cube is silent", and compute/MirrorWorld/instruments/THEODOLITE.md, "Decide a silence": the silence decided where each end holds one operator
docs/GLOSSARY.md: Colouring; The blind seat
reflections/ON_TWO_PASTS_AND_ONE_FUTURE.md: the N = 4 family and the N = 7 triangles, told
docs/ANALYTICAL_FORMULAS.md: F138 (the converse's failures, SWAP times a half-turn), F157, F158, F165, F50's split by total spin, F137 (a field that a second site's letter decides)
experiments/crossing/SINGLET_UNDER_A_SHARED_FIELD.md: what is shared by a pair never touches its singlet
experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md: the conditioned colour; the element SWAP times a half-turn; the sweeps at one bond weight
experiments/mirror/EXCHANGE_FROM_V_EFFECT.md, experiments/mirror/ASYMMETRIC_EXCHANGE_FROM_V_EFFECT.md, docs/carbon/SINGLET_FISSION_AND_THE_TWO_CLOCKS.md: two pairs joined by one bond, which moves both singlets at once
experiments/mirror/THE_CUBE_SITE_BY_SITE.md, compute/MirrorWorld/Theodolite.cs (ReadSectors, and what it leaves outside), compute/MirrorWorld/Sextant.cs: what the cube's instruments can carry
experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md (F166): pairing block by block of a conserved number, each about its own centre
experiments/seats/THE_CENTRE_LINE_AT_ONE_SEAT.md: one lit seat under XY bonds, cut by conserved quantities that are not diagonal
compute/RCPsiSquared.Core/Symmetry/OneDephasedSeatClaim.cs, compute/RCPsiSquared.Diagnostics/Foundation/TrianglePalindromeLocusWitness.cs: the seat proof, typed and live
compute/RCPsiSquared.Core/Symmetry/SeatCutBlindnessClaim.cs: F157, typed
compute/RCPsiSquared.Diagnostics/Foundation/DephasedSeatFlipBlockWitness.cs: the double singlet's row, two far elements
simulations/seats/blind_seat_palindrome_sweep.py: site symmetries and blindness, read by code
compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, arc f138_converse_failures
docs/CAUGHT_ERRORS.md: the carriers' locality read where its premise fails; "site symmetry" doing two jobs

Checked for adjacency. Joined in the text: the double singlet with §(f11), the conditioned colour with Theorem 7, the N = 4 family and the N = 7 triangles, the cube's silence where each end holds one operator with its silence here. Adjacent and not joined: Layer A and the pages that meet a group of sites through its total spin (PROOF_RING_N4_DIHEDRAL_LOCK, PROOF_STAR_OPTICAL_CONFOCAL_SATURATION, F50's split) with the seat proof, neither side naming the other but for Layer A, which the seat proof cites; PROOF_ONE_DEPHASED_SEAT names §(f5) of F158 and not §(f11), though its singular far elements are §(f11)'s; THE_CENTRE_LINE_AT_ONE_SEAT, which names the seat proof in its own record only; F137 and F166, mirrors put together sector by sector of another conserved quantity.

Searched without a hit: simulations/framework/confirmations.py and the C# ConfirmationsRegistry, experiments/hardware/ and the flights in it, experiments/spectral/ beyond the star page, experiments/dynamics/, experiments/nmr/, experiments/verification/, experiments/gamma/, experiments/foundations/, experiments/substrates/, docs/PREDICTIONS.md, docs/EXCLUSIONS.md, docs/LITERATURE_REVIEW.md, docs/LITERATURE_REVIEW_2026Q2.md, hypotheses/ (its mediator bridge, two pairs beside a fifth qubit, meets one site of each pair), the typed claims and witnesses beyond those named. Outside literature not searched.
-->

## What this is about

Take five qubits and let one of them stand in light: dephasing along Z on that one site, the seat. The other four are two pairs. Heisenberg bonds join them all: the seat to each of the four with one strength, each qubit of one pair to each of the other with one strength, and the two inside a pair with a strength of the pair's own. A field along X stands on both qubits of the first pair, a field along Y of the same size on both of the second. Every way in which a state can fade has a rate and a frequency, and the whole list of them can be mirror-symmetric about a centre: for each way of fading there is a partner that oscillates at the same frequency and fades as much faster than the centre as the first fades slower. That is the palindrome, and this arrangement keeps it at every choice of the strengths.

Two reasons for a palindrome are familiar from [the page on one dephased seat](PROOF_ONE_DEPHASED_SEAT.md). A colouring is a Pauli string, a letter or the identity on each site, that anticommutes with the light's Z while every term of the Hamiltonian commutes with it. Once the fields and the seat's bonds are there, there is none here: Heisenberg bonds want the same letter everywhere, the first field wants X and the second Y. A site symmetry is a relabelling of the sites together with a half-turn of every spin that turns the light's Z over and leaves the Hamiltonian as it is. Exchanging the two pairs while turning X into Y would be one if the bonds inside the two pairs were equal. They need not be: join the five each to each at one strength and leave out the bond inside one pair, and the palindrome stands without either reason.

What carries it is what a pair can feel. Two spins can stand opposite in every direction, the singlet; then whatever pulls on both alike [cancels](../../experiments/crossing/SINGLET_UNDER_A_SHARED_FIELD.md), and the pair feels neither its field nor its neighbours. Or they act together as one spin, the triplet, and feel both. Here everything outside a pair pulls on its two spins alike, so nothing ever changes which of the two it is, and the bond inside the pair is only a number added to the energy. That leaves four separate cases:

| the first pair | the second pair | what turns the light's Z over and leaves the rest as it is |
|---|---|---|
| triplet | triplet | exchange the pairs, with the half-turn that carries X to Y |
| triplet | singlet | the half-turn about X, the first pair's field |
| singlet | triplet | the half-turn about Y, the second pair's field |
| singlet | singlet | the half-turn about any axis across the light |

In the first case the exchange is allowed although the bonds inside the pairs differ, because there they are numbers and no longer bonds. Put together, the four are one operator, and it is the same operator at every strength.

Nothing in this needs exactly five. Any number of further qubits can stand outside the pairs, each joined to the four alike with a strength of its own, joined among themselves by any Heisenberg bonds and free of fields, and the light may fall on any of them. So with one dephased seat under Heisenberg bonds there are palindromes that neither a colouring nor a site symmetry carries at every N from 3 on: a locus of the triangle at N = 3 and a family at N = 4, both on the page beside this one, and two pairs from N = 5.

The seat is blind in F157's sense: an excitation put on it spreads evenly over each pair and never reaches the difference of its two sites. So the family fits the conjecture on the page beside this one, that from five sites on, under Heisenberg bonds with letter fields, a palindrome without a colouring needs its seat blind, and does not decide it.

## 1. The setting

The sites are 1 and 2, the first pair, 3 and 4, the second, and a set G of N − 4 ≥ 1 further sites, the seat 0 among them. σ_l is the vector of the Pauli matrices on site l, S₁₂ = σ₁ + σ₂ and S₃₄ = σ₃ + σ₄. With real numbers c_g for g in G, J₁₂, J₃₄, q and h, and unit vectors n and m perpendicular to z,

  H = H_G + Σ_{g∈G} c_g·σ_g·(S₁₂ + S₃₄) + J₁₂·σ₁·σ₂ + J₃₄·σ₃·σ₄ + q·S₁₂·S₃₄ + h·(n·S₁₂ + m·S₃₄),

H_G being any real combination of Heisenberg bonds among the sites of G. In couplings: J_g1 = J_g2 = J_g3 = J_g4 = c_g, and J₁₃ = J₁₄ = J₂₃ = J₂₄ = q. The jumps are Z on one or more sites l of G at positive rates γ_l, on the seat 0 alone for one dephased seat, and the generator is L(ρ) = −i[H, ρ] + Σ_l γ_l·(Z_l·ρ·Z_l − ρ), with eigenvalues λ; σ without an index is the sum of the rates. Fields along letters are n = x and m = y, and the smallest case is G = {0}, N = 5.

For a unit vector u perpendicular to z write R_u for the product of u·σ_l over all N sites l, the half-turn of every spin about u. It is Hermitian and squares to 1. Conjugation with it turns every σ_l by π about u, so it commutes with every Heisenberg bond, anticommutes with every Z_l and carries a field along f to one along the image of f. It commutes with every permutation of the sites.

P = (3 + σ₁·σ₂)/4 and P′ = (3 + σ₃·σ₄)/4 are the projectors onto the triplets of the two pairs, σ₁·σ₂ being 1 on the triplet and −3 on the singlet, and Q = 1 − P and Q′ = 1 − P′ those onto the singlets.

## 2. The theorem

Let k be a unit vector perpendicular to z whose half-turn exchanges n and m: their bisector (n + m)/|n + m|, or, for m = −n, a unit vector perpendicular to z and to n. Let SWAP exchange site 1 with 3 and site 2 with 4.

**Theorem.** The operator

  W = P·P′·SWAP·R_k + P·Q′·R_n + Q·P′·R_m + Q·Q′·R_k

is Hermitian with W² = 1, commutes with H and anticommutes with Z_g for every g in G. So the spectrum of the generator, with its multiplicities, is unchanged under λ ↦ −λ − 2σ, at every N ≥ 5 and at every real value of the numbers in H.

*Proof.* *Four cases.* S₁₂·S₁₂ = 6 + 2·σ₁·σ₂, and the components of a total spin commute with its square, so the components of S₁₂ commute with σ₁·σ₂; on the singlet S₁₂·S₁₂ is zero, so S₁₂ vanishes there. Every term of H that touches the first pair does so through S₁₂, except J₁₂·σ₁·σ₂, and the same holds for the second pair. So H and every Z_g commute with P and with P′ and keep the ranges of the four products P·P′, P·Q′, Q·P′ and Q·Q′. There H is

  on P·P′:  H_G + Σ_g c_g·σ_g·(S₁₂ + S₃₄) + q·S₁₂·S₃₄ + h·(n·S₁₂ + m·S₃₄) + J₁₂ + J₃₄,
  on P·Q′:  H_G + Σ_g c_g·σ_g·S₁₂ + h·n·S₁₂ + J₁₂ − 3J₃₄,
  on Q·P′:  H_G + Σ_g c_g·σ_g·S₃₄ + h·m·S₃₄ − 3J₁₂ + J₃₄,
  on Q·Q′:  H_G − 3J₁₂ − 3J₃₄.

*In each of them.* Every R_u keeps the bonds. On P·Q′ the one field left lies along n, which the half-turn about n fixes; on Q·P′ the same holds with m; on Q·Q′ no field is left, and R_k does what the half-turn about any axis perpendicular to z would. On P·P′ the half-turn about k carries h·(n·S₁₂ + m·S₃₄) to h·(m·S₁₂ + n·S₃₄), and SWAP carries that back; SWAP keeps every other term there, the two pairs being joined alike to every site of G, S₁₂ and S₃₄ commuting and J₁₂ + J₃₄ being a number. So on each of the four ranges the operator that W names there commutes with H. It anticommutes with every Z_g, since every R_u does and SWAP moves no site of G.

*Together.* The four products are orthogonal projectors that add up to 1. R_u commutes with each of them, and SWAP, which exchanges P with P′, commutes with P·P′. So W keeps the four ranges and acts on each by a Hermitian operator that squares to 1, SWAP and R_k commuting. The statement about the spectrum is F158's: W is an invertible operator that commutes with H and anticommutes with every jump. ∎

None of the numbers in H stands in W: for given n and m one operator serves every strength, and it commutes with the bonds and with the fields separately. It is homogeneous under Z^⊗N, every Pauli string in it holding a number of letters X or Y of the parity of N, the parity by which [the paragraph on the sheet and blindness](PROOF_ONE_DEPHASED_SEAT.md#blind-dephased-seats-and-palindromes-beyond-colourings-and-site-symmetries) sorts such operators.

## 3. Neither a colouring nor a site symmetry

The swap of 1 and 2 keeps H and the light, and so does that of 3 and 4. They turn nothing over, so they carry no palindrome. Colourings and site symmetries are products of one-site operators, alone or followed by a permutation of the sites, and under the conditions below no operator of this form carries the palindrome.

**Proposition.** Let h ≠ 0, n ≠ ±m and J₁₂ ≠ J₃₄, and let the bonds connect the seat 0 with the pairs (at N = 5: c₀ ≠ 0). Then no invertible product of one-site operators, alone or followed by a permutation of the sites, commutes with H and anticommutes with Z₀.

*Proof.* Let U be such an operator, a product A of one-site operators followed by a permutation π. U†U = A†A commutes with H and with Z₀, and so does its square root, a product of one-site operators; dividing U by it leaves an operator of the same form that is unitary, so take U unitary. Conjugation with U then carries an operator on site l to one on site π(l) and turns σ_l by a rotation 𝓡_l. It keeps H, so it keeps the sum of the bonds and the sum of the fields, each by itself. The bond between i and j goes to the one between π(i) and π(j), so J_ij times the rotation 𝓡_i·𝓡_jᵀ is J_π(i)π(j) times 1; a rotation that is a multiple of 1 is 1, so J_π(i)π(j) = J_ij always, and 𝓡_i = 𝓡_j where the bond is not zero. So one rotation 𝓡 stands on every site that the bonds connect with 0, the two pairs among them. It carries z to −z, Z₀ being reversed, and a rotation that does so is a half-turn about an axis perpendicular to z. The fields stand on the sites 1 to 4 and nowhere else, so π permutes these four, and 𝓡 carries the field on l to the field on π(l).

If π sends a site of the first pair into the first pair, 𝓡 fixes n and is the half-turn about n. A site of the second pair then goes into the second pair, and 𝓡m = m gives m = ±n; or into the first, and 𝓡m = n = 𝓡n gives m = n. Both are excluded. So π sends both sites of the first pair into the second, and J₃₄ = J_π(1)π(2) = J₁₂, which is excluded too. ∎

Each condition is needed. Without a field, or with n and m on one line, R_n commutes with all of H. At J₁₂ = J₃₄ the exchange of the pairs is a site symmetry, SWAP·R_k commuting with all of H. And where the bonds do not connect the seat with the pairs, X on the seat and on every site that they do connect with it commutes with H and anticommutes with Z₀.

## 4. The ends, the cube, the seat, and where it breaks

**The two ends at N = 5.** At the row c₀ = 3, J₁₂ = 1, J₃₄ = 2, q = 5, h = 7, with X on the first pair and Y on the second, [the end count](../../compute/MirrorWorld/instruments/ENDCOUNT.md) reads five independent operators at each end, exactly: at the near end those that commute with H and with Z₀, at the far end those that commute with H and anticommute with Z₀. The four cases say which: each of the three with a triplet holds one at each end, its projector and its part of W, and the case of two singlets holds two, Q·Q′ times 1 and Z₀ at the near end, times X₀ and Y₀ at the far one. The same five and five stand where every bond has strength 1, the bond between 3 and 4 is missing and the fields have size 1. At c₀ = 3, J₁₂ = J₃₄ = 1, q = 5 and h = 7, equal bonds inside the pairs, both ends read seven: the two cases with one triplet are then the same up to the exchange of the pairs and a turn about z, which the light does not see, and hold four in place of two.

**What the cube sees.** At the first of these rows two instruments that read [the letter cube](../../compute/MirrorWorld/instruments/LETTERCUBE.md) look for a mirror, a map that turns the spectrum over, and find none. [The sextant](../../compute/MirrorWorld/instruments/SEXTANT.md) puts one map of a single site on every site alike, tries each of the 192 that the cube's moves make, finds none that serves and takes its yes from the count. [The theodolite](../../compute/MirrorWorld/instruments/THEODOLITE.md) looks for maps ρ ↦ A·ρ·B or ρ ↦ A·ρᵀ·B, A and B products over the sites whose factors are diagonal or anti-diagonal, and may relabel the sites or turn their axes first. It finds none that carries L to −L − 2σ or to −L† − 2σ, either of which would pair the spectrum; what it prints is one that carries L to itself, the swap of 3 and 4. It can also let a mirror follow numbers that H conserves, but only letters on single undephased sites, and a Heisenberg bond conserves no letter on either of its sites; here the numbers are σ₁·σ₂ and σ₃·σ₄, which belong to two sites each. The theodolite's silence alone does not set the row apart. It prints the same at equal bonds inside the pairs, where the exchange of the pairs with a half-turn carries the palindrome, since it relabels the sites on both sides of ρ together and never asks for their exchange on one side alone. What sets the row apart is that for a mirror that factorises over the sites, alone or followed by multiplication with a site permutation, there is nothing to find. [Where the cube is silent](../THE_ONE_SQUARE.md#where-the-cube-is-silent) shows such a silence where each end holds one operator; here each holds five, and the reason takes one step more. The first step of [the carriers' locality](PROOF_ONE_DEPHASED_SEAT.md#blind-dephased-seats-and-palindromes-beyond-colourings-and-site-symmetries), which needs no count, is that such a mirror sends the identity to an operator U of the form of §3, a product alone or followed by a permutation, that commutes with H and anticommutes with Z₀; relabelling the sites on both sides of ρ first changes nothing in this, since it keeps the identity. Then U†U is a product of one-site operators at the near end, the span of P·P′, P·Q′, Q·P′, Q·Q′ and Z₀·Q·Q′. A combination of P and Q is a product over the two sites only as a multiple of 1, the same holds for P′ and Q′, and Z₀ stands beside Q·Q′ alone; so U†U is a multiple of 1, not zero because a mirror is invertible; so U is invertible, and the proposition excludes it.

**The blind seat.** The sites 1 and 2 are joined alike to every other site, so e₁ − e₂, with e_l one excitation on site l, is an eigenvector of the bonds' weighted graph Laplacian, and it vanishes on all of G. So every site of G is blind, the seat 0 among them, in the first of the ways that the page beside this one names: a permutation of the sites that fixes the seat and keeps the bonds. The same holds for e₃ − e₄, and e₁ + e₂ − e₃ − e₄ is a third such eigenvector, which at unequal bonds inside the pairs no permutation gives: the two sites of a pair move alike in it, so the bond between them drops out, as in the theorem. All couplings may be positive, and then the Laplacian of the connected graph has the one zero eigenvalue it must have; no drop of its rank is involved.

**Where it breaks.** Three rows outside the setting, each one change away from the first row above: two field sizes, 7 and 8, leave four far operators against five near ones; one of the four bonds between the pairs at 6 in place of 5 leaves none against one; one of the four bonds to the seat at 4 in place of 3 leaves one against two. The palindrome is lost in all three, exactly. Three rows, not a classification.

## 5. Its neighbours

- *The family at N = 4,* on [the page beside this one](PROOF_ONE_DEPHASED_SEAT.md#blind-dephased-seats-and-palindromes-beyond-colourings-and-site-symmetries), also turns on the singlet and the triplet of a pair, but there the other spins meet the pair through the difference σ₁ − σ₂, which carries the one into the other. Its operator depends on the field on the pair, and its couplings have both signs.
- *The construction at N = 7,* on the same page, is this arrangement with a triangle in place of each pair, met through its total spin alone, X on one and Y on the other, and no bonds between them. A triangle can act as a spin 3/2 or as a spin 1/2, so there are cases in which the two triangles feel differently; there the exchange carries one such case into another, and for that the levels inside the two triangles have to agree. The page finds two unlike triangles whose levels do. A pair feels in one way or not at all, so nothing has to agree, and any two bonds inside the pairs are allowed.
- *The double singlet at N = 5,* on the same page: X₀ and Y₀ times the projector onto two singlets commute with H and anticommute with Z₀, at a blind seat or not, wherever the seat carries no field, the fields are equal within the pairs, the seat is joined to both sites of a pair alike and the bonds between the pairs balance, J₁₃ + J₂₄ = J₁₄ + J₂₃. They are the last of the four cases here, where the other three complete them to an invertible operator. That is the step by which [F158, §(f11)](PROOF_PALINDROME_TWO_END_COUNT.md) goes from a part that pairs to a larger one: Hermitian operators of the far end whose ranges are orthogonal add up, and here the ranges of the four fill the space.
- *The conditioned colour* of [the palindrome as a colouring](../../experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md): there the letter Z on an undephased site, which H conserves, decides which colour a neighbour takes, and [Theorem 7 of the complement connection](PROOF_PALINDROME_COMPLEMENT_CONNECTION.md#theorem-7-a-conserved-charge-splits-the-ends-into-sectors) splits both ends by a conserved charge of that kind, a sum of letters Z. Here the conserved quantities are σ₁·σ₂ and σ₃·σ₄, and what they decide is a half-turn of every spin, in one case with an exchange of the pairs.

## 6. The test

Three tests in [`EndCountTests`](../../compute/MirrorWorld.Tests/EndCountTests.cs), exact in integers, run with `dotnet test compute/MirrorWorld.Tests --filter "FullyQualifiedName~Two_Pairs"`:

- *One operator at every strength.* W is written out as a sum of Pauli strings and commutes with each part of H taken alone: the four bonds of each site outside, the bond inside each pair, the four between the pairs, the fields, the bond between two sites outside. H is a real combination of these parts, so this is every real strength. W anticommutes with Z on every site outside and is invertible. Read with X and Y at N = 5 and at N = 6, there with a second site outside and the light on both, and at N = 5 with the directions (1, 0) and (−7, 24)/25. In the last two the operator read is a multiple of W and its square a multiple of 1; at N = 5 with X and Y no multiple of W has whole coefficients, and its parts on P·P′ and Q·Q′ are read 2^(5/2) times as large, which changes neither what it commutes with nor that it is invertible. One bond to the seat alone, one bond between the pairs alone, the field on one pair alone, the two fields' half-turns exchanged and a wrong bisector all fail through the same check.
- *Neither a colouring nor a site symmetry.* At the first row of §4 and at the one with every bond of one strength and one missing: five and five, no Pauli string, and among all permutations of the sites with the 24 rotations of the letters only the two swaps, their product and the identity keep H and the light, none of them turning Z over; the seat is blind for three of the four directions of one excitation beside its own. At equal bonds inside the pairs seven and seven, with the exchange found.
- *Where it breaks.* The three rows of §4.

The first row of §4 can be read by hand, each entry a Pauli string and its strength, then the rate on each site; it answers near 5, far 5, `PalindromeByCount (exact)`:

```bash
dotnet run --project compute/MirrorWorld -- endcount read 5 "XXIII:3,YYIII:3,ZZIII:3,XIXII:3,YIYII:3,ZIZII:3,XIIXI:3,YIIYI:3,ZIIZI:3,XIIIX:3,YIIIY:3,ZIIIZ:3,IXXII:1,IYYII:1,IZZII:1,IIIXX:2,IIIYY:2,IIIZZ:2,IXIXI:5,IYIYI:5,IZIZI:5,IXIIX:5,IYIIY:5,IZIIZ:5,IIXXI:5,IIYYI:5,IIZZI:5,IIXIX:5,IIYIY:5,IIZIZ:5,IXIII:7,IIXII:7,IIIYI:7,IIIIY:7" 1,0,0,0,0
```

With `sextant decide` or `theodolite read` in place of `endcount read`, and `Z` after the rates, the same line gives the two other readings of §4.

Typed in `OneDephasedSeatClaim` (`compute/RCPsiSquared.Core/Symmetry/OneDephasedSeatClaim.cs`), together with [one dephased seat](PROOF_ONE_DEPHASED_SEAT.md).

## Open

Whether, under Heisenberg bonds with letter fields, a palindrome without a colouring needs its seat blind on five sites or more ([on up to four it does](PROOF_ONE_DEPHASED_SEAT_FOUR_SITES.md)), and whether the N = 4 family with a fifth spin attached can pair with neither a colouring nor a site symmetry carrying it, are open on [the page beside this one](PROOF_ONE_DEPHASED_SEAT.md#open), and this family decides neither. What groups larger than a pair can stand in the pairs' place is read only for the triangles of N = 7.
