# The Cascade on the Ising Chain: a Palindrome Held from the Lit End

**Date:** 2026-12-22
**Authors:** Thomas Wicht, Claude (Opus 5.6)
**Status:** Proved here, for a transverse-field Ising chain with light along Y on its first site: the operator that carries the palindrome (called W below), at every length and for all real couplings; the spectrum as sums over an even number of modes of a hopping chain; the lost palindrome for two other ways of lighting the chain, when no coupling is zero. Proved when no bond and no transverse field is zero: that Z fields on sites before the last break the palindrome, at every length; the second-order formula for the shift of W's eigenvalue under one weak Z field there, and that this shift is never zero; for which sites the field's sign cannot matter. Measured, for equal couplings: how the shift goes with the distance and the length, up to 18 sites with an end field as strong as the bonds and up to 8 without one, next to the last site up to 40; the shift at stronger fields for one setting, up to 8 sites. Measured with slightly uneven couplings: the pairing distance of the whole spectrum at 5 sites. The frequency count behind the thresholds is an argument, tested at two distances from the last site. Theorem 1, the even sums, the two other lights and Theorem 2 with formula (3) are also a claim in the repository's C# layer, `IsingChainCascadeClaim`.
**Script:** [`ising_cascade_one_lit_end.py`](../../simulations/ising_cascade_one_lit_end.py) → [`ising_cascade_one_lit_end.txt`](../../simulations/results/ising_cascade_one_lit_end.txt), two to three minutes. "Stage A" to "stage I" below are its parts; its PASS lines are checks, its indented lines readings.
**Live:** `dotnet run --project compute/RCPsiSquared.Cli -- inspect --root isingcascade --N 4`, with `--N` from 2 to 5, reads the claim on whole-number couplings, in whole numbers and fractions: W against the commutator at lengths up to 64 sites; the even sums without an eigensolver, on every Pauli string, at each length up to N; at N itself both ends of the spectrum, counted the way the script counts them, and the coefficient of ε² in (3), one fraction from two linear systems. Distance and length, the thresholds, the stronger fields, the pairing distance and the sites where the field's sign cannot matter are read by the script alone.

## What this is about

Take a chain of N qubits. Neighbours are coupled by ZZ, every site feels a field along X, and light falls on the first site only, along Y: dephasing, which damps every operator that carries an X or a Z there. On the last site there may also be a field along Z. This is the Ising chain in a transverse field, lit at one end.

Left to itself, such a chain fades, and every way it can fade has a rate and a frequency. Together they are the spectrum of its evolution, and this spectrum has two ends: the near end, where nothing fades, and the far end, the fastest rate the light allows. Here the spectrum is a palindrome. Every way of fading has a partner, and the rates of two partners always add up to the same number. The partner of the state that does not fade is an operator that the light damps in full and the Hamiltonian leaves alone, and this page is about that operator.

With all couplings on, the field on the last site included, no single Pauli string (one letter X, Y, Z or nothing on every site) does that. A sum of N + 1 strings does. The first string is Z on the lit site. What the field there makes of it is cancelled by the second string, what is left of the second by the third, and so on down the chain, until the field on the last site closes the sum. [The palindrome as a colouring](THE_PALINDROME_AS_A_COLOURING.md#what-a-sum-is-anticommuting-strings-and-a-defect-cascade) calls this way of building a sum a defect cascade and works one out on a single bond, with three strings. Here one runs through a whole chain, of any length. Where a transverse field is zero it stops at that site.

With all bonds and all transverse fields on, a field along Z on any site before the last breaks the palindrome, and the second half of the page asks how much. A weak field moves the partner at the far end toward slower fading, by an amount that grows as the square of the field. If the field on the last site is as strong as the bonds and the transverse field weaker than they are, that amount shrinks with the distance from the light: well inside the chain by (h/J)² with every site, h being the transverse field and J the bond (read at five ratios from 0.2 to 0.8), and once the chain is long it no longer depends on the length. Near the light it goes otherwise, at small h/J much faster, and the smaller the ratio, the deeper this reaches. Next to the last site it goes otherwise too, and without the field on the last site the distance does not protect at all (read along chains with equal couplings at one ratio, 0.6). All this is about the one partner at the far end. How far the whole spectrum is from pairing is another question, read here at five sites only, and without the end field its answer looks different.

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader: hidden on GitHub, read by every session, agent and hook)

- experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md: the defect cascade on one bond (three strings, XX + YY); its Open bullet "How far the anticommuting sums reach" asks whether the cascade always ends and whether the sums are Majorana objects.
- simulations/results/anticommuting_sum_certificates.json, entries 81 to 87 (three sites) and 1041 to 1077 (four sites), 0-based: 44 rows of this chain and this light as numbers, times Z on the site of the cut; producer simulations/anticommuting_sum_census.py.
- docs/CAUGHT_ERRORS.md, entry of 2026-12-22 on the end count's grammar, "Left open": the closed form of the six-site element, "written nowhere"; it is (2) at q = 2, letters turned. An entry on one lit seat holds a three-string sum.
- compute/MirrorWorld/instruments/ENDCOUNT.md and compute/MirrorWorld.Tests/EndCountTests.cs (The_Verdict_Reads_The_Grammar_Element_Where_The_Ranks_Would): that six-site row; compute/RCPsiSquared.Diagnostics/Foundation/PalindromeStringSpanWitness.cs has it too.
- docs/ANALYTICAL_FORMULAS.md: F158, the criterion used here; F138, the exceptions carried by anticommuting sums (YYZ + ZXX); F157, the parity law of blind seats, the one-particle half of Theorem 1.
- experiments/seats/THE_SEAT_THAT_CUTS.md, docs/proofs/PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA.md (Lemma J), compute/RCPsiSquared.Core/Symmetry/SeatCutBlindnessClaim.cs, compute/MirrorWorld/BlindSeat.cs: F157's parity law and the node lemma, on one excitation of the qubit chain.
- experiments/seats/THE_CENTRE_LINE_AT_ONE_SEAT.md: one lit seat turned into a chain lit at its first site, XY bonds; sets and complements of modes, read on the centre line; the zero mode of an odd chain, nonzero exactly at the even sites.
- docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md (F158).
- docs/proofs/PROOF_ABSORPTION_THEOREM.md: the rate as the weight on the damped letters.
- docs/THE_ONE_SQUARE.md section 9: the element that commutes with H and anticommutes with every jump, as a move on the cube.
- experiments/spectral/N10_BLOCK_SPECTRUM_PUSH.md and compute/RCPsiSquared.Core/BlockSpectrum/Prosen/OneSidedSectorClosedForm.cs: sector spectra as subset sums of one-particle values, XY chain, every site lit.
- docs/LITERATURE_REVIEW.md, the section on PT-symmetric Liouvillians (Prosen 2012); docs/LITERATURE_REVIEW_2026Q2.md, one line on edge-spin coherence in Ising and XYZ chains (arXiv:1701.00797, abstract only: strong zero modes keep an edge spin coherent).
- docs/proofs/PROOF_SIGNED_MASK_BALANCE.md: dephased chains through Majorana bilinears, other papers of Shibata and Katsura and of Fendley.
- docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md (F165): the other complement, of a bitstring; Theorem 6 (dark sites, invertible blocks) covers this chain for N at least 2: one lit site, the one block h_0 + i J_0 Z_1 up to a phase.
- docs/water/PROTON_WIRE_CROSSING.md: this Hamiltonian with light along Z on every site, far end empty under any bias. docs/water/PROTON_WATER_CHAIN.md: the same without bias.
- docs/proofs/PROOF_ONE_DEPHASED_SEAT.md, family D, and simulations/mirror/n3_offletter_locus_gate.py: one lit end, three strings, other bonds, N = 3.
- compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, arc f138_converse_failures: open whether a palindrome without a colouring needs a blind dephased seat at every N, Heisenberg bonds; the one-letter exception rows as anticommuting sums.
- docs/GLOSSARY.md, "Majorana operators, Majorana degree": the strings S and T in the frame with X and Z exchanged.
- experiments/mirror/LATTICE_DEAD_SET_RULE.md (F132): the Majorana degree as a conserved number, XY chain with fields along the jump's letter, any set of lit sites, most of its gate with the last site lit alone.
- Break sizes elsewhere: experiments/mirror/THE_PALINDROME_CLASSIFIER.md (tilted field, no bonds, quadratic), docs/proofs/PROOF_SIGNED_MASK_BALANCE_BREAK_SIZE.md (strong light on every site), simulations/afm_field_palindrome.py (Heisenberg, every site lit, rates only), experiments/mirror/PTF_PALINDROME_BREAKING_PERTURBATIONS.md with docs/proofs/PROOF_F87_WINDOWED_MONOMIAL_CONVERSE.md section 4 and hypotheses/PERSPECTIVAL_TIME_FIELD.md (one Z field on an XY chain, every site lit along Z: broken at every N, third moment quadratic in the field).
- hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md: XY chain lit at one end, rates that add up to twice the light, a zero mode at three sites.
- reflections/ON_FORGETTING.md: a field tilted along the light breaks the mirror; reflections/ON_THE_ONE_SQUARE.md: one site of three lit, a mirror no site-by-site move carries.
- Outside, read at the source: arXiv:1209.0472, 1512.03441, 2006.00746, 1805.10060, 2404.04255; abstracts only: 0801.1257, 2212.04785, 2512.07742 (strong zero modes of integrable spin-S chains with a boundary field), 2609.28994 (transverse-field Ising chain driven at one end, its steady state).

Adjacency: F165's Theorem 6 and F158 through anticommuting sums decide the same chain by two criteria; the 44 census rows, the six-site row and formula (2) are one family and did not say so; F157's parity law and the anticommuting sums share the zero mode of an odd chain and do not cite each other; PROTON_WIRE_CROSSING and THE_PALINDROME_CLASSIFIER both break a transverse field's palindrome with a longitudinal one and do not cite each other.

Searched without a hit: recovered/, fw.Confirmations, the Stitch and the Sieve of compute/MirrorWorld/ (one jump set on every site).
-->

## The cascade

Sites 0 to N − 1, all couplings real:

    H = Σ_{k=0}^{N−2} J_k Z_k Z_{k+1} + Σ_{k=0}^{N−1} h_k X_k + a·Z_{N−1},
    L(ρ) = −i[H, ρ] + γ(Y₀ρY₀ − ρ),   γ > 0.

An eigenvalue λ of L is a way of fading, with rate −Re λ and frequency Im λ. The *near end* is λ = 0, reached by the operators that commute with H and with Y₀. The *far end* is λ = −2γ, reached by those that commute with H and anticommute with Y₀. "Near end" and "far end" always mean the two ends of the spectrum, never those of the chain. By [F158](../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md), the repository's criterion, the spectrum is a palindrome, λ ↔ −2γ − λ, exactly when the two ends have the same dimension, and an invertible operator at the far end is enough for that.

Write b_k = J_k for k ≤ N − 2 and b_{N−1} = a: the Z field on the last site is treated as one more bond. Three families of strings:

    S_k = X₀…X_{k−1} Z_k  (0 ≤ k ≤ N − 1),    S_N = X₀X₁…X_{N−1},
    T_k = X₀…X_{k−1} Y_k  (0 ≤ k ≤ N − 1).

These 2N + 1 strings anticommute pairwise and square to 1. They are the glossary's [Majorana operators](../../docs/GLOSSARY.md#fermions-jordan-wigner-majoranas-the-spectator-ladder) in the frame with X and Z exchanged, with the parity string S_N as the last one. H and the light are made of them:

    X_k = i S_k T_k,    Z_kZ_{k+1} = i T_k S_{k+1},    Z_{N−1} = i T_{N−1} S_N,    Y₀ = T₀.

So H = i Σ_k (h_k S_kT_k + b_k T_kS_{k+1}), and its commutator moves a string only to its neighbours:

    −i[H, S_k] = −2h_k T_k + 2b_{k−1} T_{k−1},    −i[H, T_k] = 2h_k S_k − 2b_k S_{k+1}      (1)

(terms with an index outside the range are absent). This is one particle hopping on a chain of 2N + 1 places, S₀, T₀, S₁, T₁, …, T_{N−1}, S_N, with the hops h₀, b₀, h₁, b₁, …, h_{N−1}, a in this order. The light stands on its second place, T₀.

**Theorem 1.** Let q be the first site with h_q = 0, or q = N if there is none, and (an empty product being 1)

    W = Σ_{k=0}^{q} c_k S_k,    c_k = h₀h₁⋯h_{k−1} · b_k b_{k+1}⋯b_{q−1}.      (2)

Then W ≠ 0, [H, W] = 0, Y₀W = −WY₀ and W² = (Σ_k c_k²)·1. So the spectrum of L is a palindrome at every N, for all real J_k, h_k and a.

*Proof.* c_q = h₀⋯h_{q−1} is not zero. By (1), −i[H, W] = Σ_k 2(b_k c_{k+1} − h_k c_k) T_k with c_{q+1} = 0. For k < q both products are h₀⋯h_k·b_{k+1}⋯b_{q−1}·b_k, and for k = q < N both are zero. Every S_k anticommutes with T₀ = Y₀, and since the S_k anticommute pairwise the cross terms of W² cancel. So W is invertible and stands at the far end, and F158 gives the palindrome. ∎

Stage A checks this in integer arithmetic, on strings for N = 2 to 12 and on dense matrices for N = 2 to 6; turning one sign, or adding a Z field on a site before the last, makes the commutator nonzero every time. Stage B runs through all 64 patterns of vanishing couplings at N = 3.

- **With every coupling nonzero** q = N, and all N + 1 strings are needed. **At a = 0** with the others nonzero only the last one survives, W is X^⊗N up to scale, and one string carries the palindrome. [The colouring page](THE_PALINDROME_AS_A_COLOURING.md) calls that a colouring, one letter chosen for each site.
- **A site without X field cuts the cascade.** For q < N, W touches the sites after q not at all and the site q only through Z_q, so anything built of Z_q and of operators on the sites after it may be added to H. The six-site example on [the end count's page](../../compute/MirrorWorld/instruments/ENDCOUNT.md) is this with q = 2 and with X and Y exchanged on the first site, W = 100·ZIIIII + 30·YZIIII + 9·YXZIII, and (2) is its closed form at all values. The colouring page also keeps a list of palindromes that no colouring explains, each with the operator that carries it, written in numbers. For ZZ bonds on a path of three or four sites and this light the list has 7 and 37 entries, and all 44 are the cut cascade times Z_q, exactly up to one common factor (stage A). Z_q commutes with H and with the light there, so the product serves as well as W. In some of them a later site has its field along Y. That changes only the letters: turning a site after the first about Z leaves the bonds and the light alone, so its field may point anywhere across Z.

## The mirror as a complement

The product of all 2N + 1 strings is a multiple of 1, so a product of an odd number of them equals, up to a phase, the product of the others, an even number. Every operator on the N sites is therefore a unique combination of products of an even number of the strings. The light damps such an even product at the rate 2γ exactly when T₀ is among its factors; for a single string, or any odd number, it is the other way round, T₀ = Y₀ itself being left alone. The commutator with H acts on one factor at a time. So on the even products L is the hopping chain, filled with an even number of particles that exclude each other. Let C be the matrix of one particle, the hopping (1) with −2γ on the diagonal at T₀, and call its eigenvectors the chain's modes, counted with multiplicity. The eigenvalues of L are the 4^N sums over an even number of the 2N + 1 eigenvalues of C (stage I, N = 2, 3, 4).

As a single factor W is the mode with eigenvalue zero; as an operator on the N sites it is a sum of products of an even number of strings, each S_k being up to a phase the product of the other 2N, and there it stands at −2γ. That a chain with an odd number of places and nothing on its diagonal has such a mode, and that the mode is zero on every second place, is the parity law of [the seat that cuts](../seats/THE_SEAT_THAT_CUTS.md) (F157): there for one excitation hopping along the qubits, here for a string hopping along the strings. The light stands on one of the places the mode leaves out.

When the J_k and h_k are all nonzero, a zero or not, the other 2N modes decay. The real part of an eigenvalue μ is −2γ times the weight of its mode on T₀, so a mode that does not decay has none there. If μ ≠ 0, the equation at S₀ then says that its component on S₀ is zero, the one at T₀ that h₀ times that component equals J₀ times the one on S₁, so this is zero too, the one at S₁ the same for T₁, and so on to T_{N−1}; the one at S_N then says it for S_N itself, a zero or not: there is no such mode. If μ = 0, the equations at the S_k say one after the other that it has no weight on any T_k, and those at the T_k are the conditions of Theorem 1, whose only solution up to scale is W. The eigenvalue zero is simple, since W is a null vector of C from the left as well and W·W ≠ 0. And the trace of C makes all eigenvalues add up to −2γ.

That shows the palindrome a second time, and what W does in it. Take the complement of a set of modes: the two sums add up to −2γ. But 2N + 1 is odd, so the complement of an even set is odd, and the eigenvalues of L are the sums over even sets. Adding or removing the mode of eigenvalue zero repairs the parity and costs nothing. **The mirror is the complement, and W is the mode that makes it even.** (This is the complement of a set of modes. The complement of a bitstring is another thing, and [F165](../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md) reads the palindrome from it, with every site lit and, in later theorems, with sites left dark. Its Theorem 6 covers this chain, of two sites or more, at all couplings, and is a second criterion for it.)

It also shows that with all J_k and h_k nonzero each end has dimension one. The near end is the empty set, the identity. The far end is reached only by all 2N decaying modes together. They span the 2N directions across W, and the product of 2N orthogonal directions across W is W up to scale, as the product of all strings but one is that one.

**The light has to stand where W has none of itself.** Let every coupling be nonzero, a included.

- *Light along Z on the first site* stands on S₀, on the first string of W. A mode without weight on S₀ has none on T₀ by the hop h₀, then none on S₁ by the next, and so on to the last place. So no mode is spared: all 2N + 1 decay, their sum is −2γ again, and only all of them together reach it. That set is odd, so it is not among the sums. The far end is empty and the palindrome is gone, at every N. (Here the parity decides: at N = 2, 3 and 4 the sums over even sets are the spectrum and those over odd sets are not, stage I.)
- *Light along Y on every site.* The rates add, and the far end lies at minus twice their sum. An operator there must anticommute with every Y_k, so it anticommutes with Y₀ and is W up to scale. But Y₁ commutes with the string S₀ = Z₀, which W contains. The far end is empty again, for every N ≥ 2.

At a = 0 both keep their palindrome, through X^⊗N, which anticommutes with Y and Z on every site. Stage B counts both at N = 3, 4 and 5. For light along the bond letter Z on every site, [the proton wire](../../docs/water/PROTON_WIRE_CROSSING.md) has the same outcome: a field along Z on any site empties the far end.

## A field before the last site

The last site's Z field belongs to the cascade. The sites before it, 0 to N − 2, have none so far. Give them fields ε_k Z_k.

**Theorem 2.** Let N ≥ 2 and let the J_k and h_k be nonzero, a zero or not. If any ε_k is not zero, the far end is empty and the spectrum is not a palindrome.

Two sites and a field ε on the first show why. The field makes the string YX out of W's string XX. W may only contain strings that anticommute with the light, so with X or Z on the first site, and among these only ZX can cancel YX, through h₀. But through the bond ZX makes IY, and none of them cancels IY. In general the bond and the field at site k come together as Z_k(J_kZ_{k+1} + ε_k), and the cascade can answer the bond's letter Z_{k+1} but not the bare number beside it. The last site has no next site: what Z_{N−1} multiplies is the number a alone, and that is why the field there counts as one more bond.

*Proof.* Let U commute with H + Σ ε_k Z_k and anticommute with Y₀. Write H_{≥k} for the part of the Hamiltonian on the sites from k on and G_k for what Z_k multiplies in it, so H_{≥k} = h_kX_k + Z_kG_k + H_{≥k+1} with G_k = J_kZ_{k+1} + ε_k for k ≤ N − 2. Since U anticommutes with Y₀, U = X₀A₁ + Z₀B with A₁ and B on the sites from 1 on. Sorted by the letter on site 0, the commutator vanishes when

    {G₀, A₁} = 2h₀B,    [G₀, B] = 0,    [H_{≥1}, B] = 0,    [H_{≥1}, A₁] = 0.

B commutes with Z₁ and with H_{≥1}, so with [H_{≥1}, Z₁] ∝ Y₁, so with everything on site 1, then with Z₂ through the bond, and so on to the last site: B is a number β₀. Now go down the chain. At step k, A_{k+1} lives on the sites from k + 1 on, commutes with H_{≥k+1}, and {G_k, A_{k+1}} = 2h_kβ_k. Write A_{k+1} = P + X_{k+1}R + Y_{k+1}F + Z_{k+1}Q.

- *If ε_k = 0,* the anticommutator is 2J_k(Z_{k+1}P + Q), so P = 0 and Q is the number β_{k+1} = h_kβ_k/J_k. In [H_{≥k+1}, A_{k+1}] = 0 the letter Z gives F = 0, the letter Y gives {G_{k+1}, R} = 2h_{k+1}β_{k+1}, and the letter X gives [H_{≥k+2}, R] = 0. So A_{k+2} = R goes into step k + 1.
- *At the first k with ε_k ≠ 0,* the letters X and Y of the anticommutator give R = F = 0, and the letter Z gives J_kP + ε_kQ = 0. The letter Y of [H_{≥k+1}, A_{k+1}] = 0 is then h_{k+1}Q = 0. So Q = P = 0, and β_k = 0.

Every β is a nonzero multiple of β₀, so all of them vanish, and going back up the chain so does U. The near end holds the identity, so the two ends differ, and F158 says that the spectrum is not a palindrome. ∎

Stage B counts this at N = 3, 4 and 5 for one field, and at N = 3 and 4 for every choice of sites and signs, the fields all of size 1 or each as large as its bond, with and without the end field.

**How far does the far partner move?** Put one weak field ε·Z_s on a site s ≤ N − 2, with the J_k and h_k nonzero. W's eigenvalue, which stood at −2γ, moves to −2γ + δ. To first order nothing happens, since Tr(W[Z_s, W]) = 0. To second order

    δ = ε² · 4w_s · ∫₀^∞ det[Eᵀ e^{Ct} E] dt + O(ε³),    w_s = Σ_{k>s} c_k² / Σ_k c_k².      (3)

The columns of E are an orthonormal basis of the places from T_s to S_N with one direction taken out, the part of W on them. In words: Z_s commutes with the strings of W up to s and turns the sign of every later one, so w_s is the share of W that feels the field. The determinant is the amplitude with which the block of places behind the field, filled except for that one direction, is still in place after the time t, and the integral adds these amplitudes up until the block has emptied, by spreading along the chain and in the end into the light.

*Derivation.* Let V = −i[Z_s, ·] and K = L + 2γ. K has W as its only null vector, on the left and on the right; V is anti-Hermitian, and VW is orthogonal to W. Second-order perturbation theory gives δ = ε²⟨VW, K⁻¹VW⟩/⟨W, W⟩. Z_s is, up to a phase, S₀T₀⋯S_{s−1}T_{s−1}S_s, a product of 2s + 1 strings; it commutes with S_k for k ≤ s and anticommutes with S_k for k > s. So VW is, up to a phase, 2(Σ_{k>s} c_k²)^{1/2} times the product of 2s + 2 orthonormal directions: the 2s + 1 strings of Z_s, and the normalized v ∝ Σ_{k>s} c_k S_k. For orthogonal directions the product is the antisymmetrised one, and on antisymmetrised products of an even number of factors e^{Lt} acts as e^{Ct} on each factor, while the overlap of two of them is the determinant of the factors' overlaps. With the 2s + 2 directions as the columns of a matrix D, ⟨VW, e^{−Kt}VW⟩ = 4 Σ_{k>s} c_k² · e^{−2γt} det[Dᵀe^{−Ct}D]. On the complement of W all eigenvalues of K have positive real part, so K⁻¹ is the integral of e^{−Kt} there. Jacobi's identity for complementary minors, with det e^{Ct} = e^{−2γt}, turns e^{−2γt}det[Dᵀe^{−Ct}D] into det[Eᵀe^{Ct}E]. ∎

Three routes meet on (3) in stage C: the integral, a linear solve for K⁻¹VW in the full space of operators, and the eigenvalue itself, whose distance from the sum of the second and third order falls as ε⁴. For the field on the last site, s = N − 1, which moves nothing, the formula has to give zero although w_s is not zero, and it does.

**The shift is never zero to second order, and it points inward.** W is Hermitian, so VW and u = K⁻¹VW are Hermitian too, and the commutator with H adds nothing to ⟨Ku, u⟩, since Tr(u[H, u]) = 0. What remains of K is 2γ on operators that commute with Y₀ and zero on those that anticommute with it. So the coefficient of ε² is ⟨Ku, u⟩/⟨W, W⟩ = 2γ‖u₀‖²/‖W‖², where u₀ is the part of u that commutes with Y₀ (stage C). It is not negative. Were it zero, u would anticommute with Y₀, and W − εu would commute with H + εZ_s up to order ε². Then the recursion of Theorem 2, run to first order in ε, says at step s that the part of W with the letter X on site s + 1 is zero. But S_N belongs to that part, with the coefficient h₀⋯h_{N−1} ≠ 0. So the coefficient in (3) is positive on every site before the last.

**The sign of ε.** V changes the number of factors in a product. Z_s has 2s + 1 of them; for even m its commutator with a product of m factors that shares j of them is nonzero only for odd j and has m + 2s + 1 − 2j factors. That is an odd number. The product of all 2N + 1 strings is a number, so the same operator is the product of the other 2(N − s) − m + 2j, an even number again. Since m is even and j odd, this is m + 2(N − s + 1), up to a multiple of 4. L without the field keeps m.

- *If N − s is even,* V always changes m by 2 up to a multiple of 4. The map that multiplies a product of m factors by (−1)^{m/2} then commutes with L and turns the sign of V: the whole spectrum is the same for ε and −ε.
- *At a = 0* it is the same on every site: X^⊗N turns every Z field, leaves the rest of H alone and turns Y₀ into −Y₀, which is the same light. With a ≠ 0 the same turn takes (ε, a) to (−ε, −a), so whatever is odd in ε is odd in a.
- *If N − s is odd and a ≠ 0,* the sign can enter. The third order is a matrix element of V between two products of 2s + 2 factors, since K⁻¹ keeps their number. That asks for j = 3s + 2 − N, so for N ≤ 3s + 1.

Stage E compares the whole spectra at ε = ±0.4 for N = 2, 3 and 4, with and without the end field. For N = 3 to 6 the rule leaves a third order on one site each at N = 4, 5 and 6 (s = 1, 2, 3) and on none at N = 3, and it is present on exactly those three sites. Where it is absent a higher one can follow: at N = 6 and s = 1 the odd part of the shift falls by a factor of 27.5 when ε = 0.1 is halved, close to the 32 of a fifth order.

## Distance and length

Equal couplings J_k = J = 1 and h_k = h, an end field a = J, γ = 0.5. The table is δ/ε² to second order at N = 14 (stage D, which runs the even lengths from 6 to 14, and for small h/J N = 18).

| h/J | s = 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| 0.3 | 6.7·10⁻³ | 5.5·10⁻⁵ | 7.2·10⁻⁷ | 2.3·10⁻⁸ | 1.9·10⁻⁹ | 1.7·10⁻¹⁰ | 1.6·10⁻¹¹ | 1.4·10⁻¹² | 1.3·10⁻¹³ |
| 0.6 | 0.121 | 0.050 | 0.030 | 0.012 | 4.2·10⁻³ | 1.5·10⁻³ | 5.4·10⁻⁴ | 1.9·10⁻⁴ | 6.9·10⁻⁵ |
| 0.8 | 0.42 | 0.56 | 0.45 | 0.29 | 0.18 | 0.12 | 0.073 | 0.045 | 0.027 |
| 1 | 0.86 | 1.71 | 1.73 | 1.57 | 1.40 | 1.24 | 1.07 | 0.90 | 0.74 |
| 1.5 | 0.25 | 0.48 | 0.68 | 0.70 | 0.70 | 0.70 | 0.70 | 0.69 | 0.68 |

Two factors make up δ/ε². One is w_s, the share of W behind the field; for these couplings, with x = (h/J)², it is (x^{s+1} − x^{N+1})/(1 − x^{N+1}), and (N − s)/(N + 1) at h = J. The other is what is left, r_s = δ/(ε²w_s), the shift per share.

- **h < J: the distance protects.** W has its weight next to the light, and w_s falls by (h/J)² with every site until the last few. Well inside the chain r_s is flat, so δ falls by (h/J)² per site: r_s is 3.3·10⁻⁴ at h/J = 0.3, to within three percent over the sites 4 to 8; 0.69 at 0.6, to within one percent over 3 to 7; about 1.7 at 0.8.
- **Near the light it goes otherwise, and at small h/J this reaches deep.** At h/J = 0.6 and 0.8 the first sites fall more slowly than (h/J)², and at 0.8 the shift even grows from s = 0 to s = 1. At 0.3, 0.25, 0.2 and 0.15 they fall faster. At N = 18 δ falls from site to site by 290, 210 and 169 at h/J = 0.25, by 781 down to 455 over the first six sites at 0.2, and by 2645 down to 1787 over the first seven at 0.15. That is nearer to (h/J)⁴ per site, 1/256, 1/625 and 1/1975, than to (h/J)², 1/16, 1/25 and 1/44. The flat r_s is reached after about six sites at 0.25 (3.0·10⁻⁶) and eight at 0.2 (4.6·10⁻¹⁰); at 0.15 it is not reached within these seven. One reading of the second (h/J)², not derived: at frequency zero nothing runs freely along the chain, and what the light feels of a change s sites away falls by h/J per site, as W itself does, and enters squared.
- **For h < J the length stops mattering once the chain is long.** At a fixed site δ/ε² settles as the chain grows. From N = 12 to 14 it moves by less than two percent up to s = 6 at h/J = 0.3 and 0.6, and by up to ten percent at 0.8, where W reaches further.
- **On the first sites the light itself counts.** At h/J = 0.6 and N = 12, r_0 is 0.11, 0.34 and 0.23 at γ = 0.1, 0.5 and 2, while from s = 3 to 6 the same change of γ moves r_s by about one percent at most.
- **h > J, read at h/J = 1.5: no protection.** W then has its weight next to the last site, w_s is close to 1 at every site away from it, and inside the chain the shift is the same everywhere.
- **At h = J** the values still grow with the length at N = 14. What they do beyond is open.
- **Without the end field, a = 0,** W is X^⊗N, it carries a letter X on every site and w_s = 1. At h/J = 0.6, the only ratio read along the chain, δ/ε² is 2.7 at s = 0 and between 5.4 and 6.5 on the other sites up to N − 3, for N up to 8. On site N − 2 it climbs with the length, from 5.6 at N = 4 to 7.48 at N = 20, and stays there up to N = 40. At smaller h/J it is larger there, 31 at 0.2 and 17 at 0.3, the same for N = 5, 7 and 9.

**Why r_s is flat, and when it is not.** This is a count of frequencies, not a proof, and it is for an end field a = J. For h < J the frequencies of the hopping chain fill the band from 2(J − h) to 2(J + h), with both signs. The field turns the far end's operator into another one, VW: 2(N − s) − 1 modes of the block behind the field (the places from T_s on), or, the same operator read through the complement, 2s + 1 modes of the part before it together with W (the product already holds S₀ to S_s, so the v of the derivation may be completed to W). W stands at frequency zero and the field does not oscillate, so (3) picks out what VW has at frequency zero. VW spreads along the chain at any h/J. But the amplitude in (3) swings through zero as it dies away, and unless the frequencies of its modes can add up to zero, what it gathers with one sign it loses again with the other: W cannot leak into the chain. An odd number 2n + 1 of them can when n + 1 of the lowest are balanced by n of the highest, (n + 1)(J − h) ≤ n(J + h), that is h/J ≥ 1/(2n + 1). Both readings are of one operator, so both conditions must hold, and the smaller number decides (without the end field the chain has two more modes near frequency zero, one at each end of the chain, and the count forbids nothing):

    h/J ≥ 1/(2n + 1),    n = min(s, N − 1 − s).

Well inside a long chain n is large and the condition holds. What the integral then measures is the rate at which W leaks into the chain, set by how many combinations of frequencies lie at zero; it knows neither the distance nor, as measured above, the light. The count says when W can leak into the chain. It does not say how deep the light reaches: at small h/J the light's own part is the larger one for many sites, and the flat value shows only behind it. That flat value is small there, since it takes many modes at once to reach zero.

Next to the last site the condition can fail with the light far away, and that can be tested (stage H). At s = N − 2 the threshold is h/J = 1/3, at s = N − 3 it is 1/5. Below the threshold r_s should fall with every site added between the field and the light, without end. Above, it should stop falling once the chain is long enough for its frequencies to lie close together.

| s | h/J | r_s at N = 6, 10, 14, 18, 22, 30, 40 |
|---|---|---|
| N − 2 | 0.30 | 7.5·10⁻⁶, 3.5·10⁻⁹, 3.7·10⁻¹², 6.7·10⁻¹⁵, 1.6·10⁻¹⁷, 1.5·10⁻²², 1.2·10⁻²⁸ |
| N − 2 | 0.32 | 1.7·10⁻⁵, 2.6·10⁻⁸, 1.3·10⁻¹⁰, 1.3·10⁻¹², 1.8·10⁻¹⁴, 7.0·10⁻¹⁸, 6.6·10⁻²² |
| N − 2 | 0.33 | 2.6·10⁻⁵, 7.7·10⁻⁸, 1.0·10⁻⁹, 3.2·10⁻¹¹, 1.7·10⁻¹², 1.0·10⁻¹⁴, 4.0·10⁻¹⁷ |
| N − 2 | 0.34 | 4.0·10⁻⁵, 2.5·10⁻⁷, 1.2·10⁻⁸, 2.4·10⁻⁹, 2.0·10⁻⁹, 1.5·10⁻⁸, 1.1·10⁻⁸ |
| N − 2 | 0.35 | 6.1·10⁻⁵, 9.6·10⁻⁷, 4.0·10⁻⁷, 2.0·10⁻⁶, 1.9·10⁻⁶, 2.3·10⁻⁶, 1.3·10⁻⁶ |
| N − 2 | 0.42 | 1.7·10⁻³, 4.3·10⁻³, 4.8·10⁻³, 4.6·10⁻³, 4.3·10⁻³, 4.2·10⁻³, 4.3·10⁻³ |

At 0.33 it falls at every even length up to 30, and further to N = 40. At 0.34 it stops falling near N = 20 and wanders between 1.7·10⁻⁹ and 4.4·10⁻⁸ from there on, and at 0.35 between 0.7·10⁻⁶ and 3.2·10⁻⁶ from N = 16 on. So for these lengths the threshold lies between 0.33 and 0.34. At s = N − 3 the values at 0.15 and 0.18 fall at every even length up to N = 16, to 1.7·10⁻²³ and 1.1·10⁻²⁰, while those at 0.23 and 0.30 stay near 1.2·10⁻¹⁰ and 6.9·10⁻⁵ from N = 12 to 18. The rows below the threshold are read from the square that makes the shift positive, 2γ‖u₀‖², by a linear solve on products of three and five strings, where nothing cancels; the rows above it from the plain sum over sets of modes. The two routes agree wherever both were run and the sum has digits left, that is up to N = 22 at s = N − 2 and N = 12 at s = N − 3, and for the smallest values not as far. Beyond that each row stands on its own route; for the solve there is a check of its accuracy, the same number read once at the light and once at the block. Stage H also shows the cancelling, at N = 60 and s = 58: at h/J = 0.30 and at 0.42 the amplitude has died to below 10⁻⁴ of its first value by t = 30, and up to t = 40 its size adds up to 7.8 and 5.8 (four times the integral, as in r_s), but with its signs to less than 10⁻⁴ and to 4.3·10⁻³.

**Beyond second order.** For J = a = 1 and h = 0.6 the shift divided by ε² at ε = 0.3 is 0.145, 0.150, 0.152, 0.152 for N = 5, 6, 7, 8 with the field on site 0, and 0.072, 0.093, 0.103, 0.108 with the field on site 1, there still rising (stage G). That is above the second order, on site 1 by a factor of two: here a strong field is held off less well than a weak one.

**The whole spectrum is another quantity.** The pairing distance is the smallest radius within which every eigenvalue can be given a partner of its own. Stage F reads it at N = 5 with slightly uneven couplings, J_k near 1 and h_k near 0.3. With a = 0.3 it falls between ε = 0.1 and 0.01 by factors of 93 to 707, where ε² gives 100, and at ε = 0.01 it is about one to three times the second-order shift of W's eigenvalue. With a = 0 it is larger at ε = 0.01 than at 0.1 on all four sites before the last, and on sites 1 to 3 it lies nine to fifty times below that shift. The shift no longer shows in it. On site 1, at ε = 0.01, the reason is that the eigenvalues change partners. A second eigenvalue stands 4.7·10⁻⁵ from the far end, and its mirror image as far from the near end. The field moves W's eigenvalue to 2.2·10⁻³ from the far end, but it moves the second one at the near end almost exactly as far from there, so these two pair with each other, and the state that does not fade pairs with the one left at 4.7·10⁻⁵. What the pairing distance measures there, 2.3·10⁻⁴, comes from a pair in the middle of the spectrum. How it goes with ε at a = 0, and what it does on longer chains, is open.

## Beside the literature

Our route was the list of palindromes without a colouring, the cascade behind one of its entries, and F158. On the chain itself the sum is known as the edge zero mode. Fendley, following Kitaev's reading of the Ising chain in fermions, writes it for varying couplings (2012, [arXiv:1209.0472](https://arxiv.org/abs/1209.0472)) as Ψ_left = a₁ + (f₁/J₁)a₂ + (f₁f₂/J₁J₂)a₃ + …, with f the transverse field and no field along Z on the last site. For a ≠ 0 that is, term for term, the first N terms of (2) divided by b₀⋯b_{N−1}, his a_k being S_{k−1}; the string S_N is not in it. It commutes with H up to a remainder, which he gives for equal couplings as f(f/J)^{L−1} times the last operator, L being the length of the chain, small for f < J. In his paper on the XYZ chain (2015, [arXiv:1512.03441](https://arxiv.org/abs/1512.03441)) he states that with a fixed spin at the other end the zero mode commutes without taking the length to infinity, and that it then no longer produces degeneracies. A fixed spin behind the last site is our field a, and S_N the string that reaches it. What we ask of the operator is something else: not to pair levels of H, but to anticommute with the light and so reflect the spectrum of L.

Shibata and Katsura (2020, [arXiv:2006.00746](https://arxiv.org/abs/2006.00746)) solve the transverse-field Ising chain with light along Z on both end sites, map it to a hopping chain with imaginary potentials at its two ends, and state, for equal rates γ, the symmetry of its spectrum about the line Re λ = −2γ, through Prosen's PT symmetry with U = Π_i σ_i^x. That U is our W at a = 0. They have no field along Z. With one on the last site, and every coupling nonzero, the far end is empty: it already is for the light on the first site alone, and a second jump only adds a condition. Vasiloiu, Carollo and Garrahan (2018, [arXiv:1805.10060](https://arxiv.org/abs/1805.10060)) put light along Z on the last site and follow the zero mode at the first: multiplying by it takes an even eigenmode of L to an odd one with nearly the same eigenvalue. In our words, their light commutes with that mode, so multiplying by it leads from L to L and keeps λ. Ours anticommutes with W, and multiplying by W takes an eigenmode of L at λ to one of L† at −2γ − λ. L† has the same spectrum as L, so the spectrum is reflected.

Javed and co-authors (2024, [arXiv:2404.04255](https://arxiv.org/abs/2404.04255)) put light along Z on the first site alone, the setting in which our far end is empty as soon as a ≠ 0, and follow the edge modes of the one-particle matrix. In their supplement a Z field on the lit site enters the matrix as one extra place before the first, as our field on the last site does behind the last. That the generator reduces to one-particle values when the jump is linear in the strings, as Y₀ = T₀ is, is Prosen's third quantization (2008, [arXiv:0801.1257](https://arxiv.org/abs/0801.1257)). The parity of the filling has its place in the work on boundary-lit Ising chains too: Shibata and Katsura carry it as a conserved charge, and Zheng, Wang and Chen (2022, [arXiv:2212.04785](https://arxiv.org/abs/2212.04785)) build the spectrum from one-particle values under a parity constraint.

## Open

- **The cascade on other chains.** [The colouring page](THE_PALINDROME_AS_A_COLOURING.md#open) asks whether the defect cascade always ends and fixes its coefficients, and whether the anticommuting sums are Majorana objects. On this family it ends at every length, its coefficients are fixed up to scale when every coupling is nonzero, and the strings are Majorana operators. The other rows of that page, among them the XX + YY chains, are not answered here.
- **The flat r_s.** That r_s tends to a constant inside a long chain, and the threshold next to the last site, are measured and argued by the frequency count, not proved. The value of the constant is not derived.
- **h = J,** where the shift still grows at N = 14; and end fields between 0 and J. For h > J only h/J = 1.5 was read.
- **The pairing distance** of the whole spectrum beyond five sites.
