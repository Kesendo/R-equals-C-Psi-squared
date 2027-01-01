# One ratio of step to width: where the hopping current of a dephased chain is exact

**Date**: 2027-01-01 · **Status**: proven for every N ≥ 2. A chain of XX + YY bonds under Z-dephasing at any rates
γ_n ≥ 0 per site carries a steady current, kept either by a return jump from the last site to the first, with one
excitation in the chain, or by two baths at the ends, with fields as the only diagonal term. The one-body matrix of
the steady state holds nothing beyond nearest neighbours exactly when the couplings have one strength and every
bond's step stands in one ratio to its width; the current is then the classical hopping value at every coupling.
Between two baths with one strength of the coupling the current has the converse as well; with the return jump it
has none. The gate is exact: fractions throughout, no tolerance
**Authors:** Thomas Wicht, Claude (Fable 5.2)
**Script**: [`one_ratio_steady_current.py`](../../simulations/one_ratio_steady_current.py)

<!-- STAGE 0 SWEEP RECORD
docs/proofs/PROOF_WEIGHT1_DEGENERACY.md, Theorem E (d) and "Which filling lasts longest": the same ratio ΔV_e/Γ_e, squared, as the first correction of a hop's Lorentzian, for decaying modes at strong light; Lemma 3 there: a Schur complement that leaves a real symmetric positive semidefinite matrix, the kind of elimination part (d) here uses on the far entries
compute/RCPsiSquared.Diagnostics/Foundation/ZenoEndWitness.cs (inspect root zeno), arc zeno_end_live_witness (retired) in compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs: those weights live
docs/proofs/PROOF_COHERENCE_HORIZON_SLOPE.md, "The slow mode": a decaying mode coupled to every coherence range, where keeping only neighbours gives a wrong slope
docs/THE_ONE_SQUARE.md §8 and §9: the bond turns a one-site population into XY − YX; with rates per site a string's cost is a sum over its sites; a damping jump is two transverse lights and an arrow
experiments/gamma/K_DOSIMETRY.md: the same move, ZI − IZ into XY − YX
docs/proofs/PROOF_RING_FROZEN_BAND.md, "On the letter cube": the bond's letters XX + YY and the current's letters XY − YX at k_Z = 2, a Z field carrying one into the other
experiments/mirror/THE_CUBE_SITE_BY_SITE.md, the two-site chain with cooling and heating (MirrorLocalityBoundClaim, inspect root locality): an exact steady state that carries a current, without dephasing
docs/ANALYTICAL_FORMULAS.md F126 and docs/proofs/PROOF_DEPHASING_FRONT_RENEWAL.md: exact populations of one excitation at one rate, no step, no drive
docs/ANALYTICAL_FORMULAS.md F123 and docs/proofs/PROOF_DIFFUSION_RAYLEIGH_CLOSURE.md: bond weights J_b²/2γ in a decay rate
docs/WHERE_T_GOES.md, its sweep record: the detuned hop's Lorentzian named
docs/proofs/PROOF_MISSING_PHASE_SLOW_READOUT.md: the bond current −(X₀Y₁ − Y₀X₁) from continuity
experiments/seats/THE_SPACINGS_AT_ONE_LIT_SEAT.md, "Where it meets other work": the hopping chain under dephasing on every site with boundary losses in its two-point sector, named there from outside work and read for spectra
docs/proofs/PROOF_F93_DETUNING_ANTI_PALINDROMIC.md: profiles of Z fields, read for the spectrum
simulations/f112_gain_loss_carrier_check.py: gain on the first site, loss on the last, a Z field, read for another quantity
compute/MirrorWorld/Cone.cs: the one-excitation machine with rates and bonds per site, without site energies
docs/LITERATURE_REVIEW.md, ENAQT, and experiments/gamma/RESONANT_RETURN.md: outside work that sets dephasing rates per site for a sink population or a steady flux, Lawrence, Wang and Segal (2026) among it, beside the house's profile at a fixed sum of rates, which is read there for another quantity
Adjacent: THE_CUBE_SITE_BY_SITE (a steady state with a current) and PROOF_WEIGHT1_DEGENERACY (the dephased hop) do not cite each other; PROOF_COHERENCE_HORIZON_SLOPE and PROOF_DIFFUSION_RAYLEIGH_CLOSURE share D = J²/2γ and do not cite each other; Theorem E (d) and this page read one ratio on one hop, there for decay and here for a steady current, joined by a line there and by the section on scope here; docs/LITERATURE_REVIEW.md, ENAQT, and this page both read the chain of Lawrence, Wang and Segal (2026), there for where its dephasing sits and here for an exact current, joined by a line there
Searched, nothing on a steady current through a dephased chain with steps, on a steady state without far coherences, or on the ratio being one number: docs/GLOSSARY.md, docs/CAUGHT_ERRORS.md, docs/PREDICTIONS.md, docs/proofs/derivations/, hypotheses/, reflections/, recovered/, simulations/framework/ (confirmations.py, diagnostics/, workflows/), the other committed scripts under simulations/, experiments/ with its flights and null results, the Claim graph and ConfirmationsRegistry in compute/RCPsiSquared.Core/, the rest of compute/RCPsiSquared.Diagnostics/, compute/MirrorWorld/ objects and instruments
-->

## What this is about

An excitation hops along a chain of N sites. Every site has an energy of its own and stands in light of its own
strength, and a drive keeps a current flowing from the first site to the last. In strong light the current is a
classical one. Every bond is a resistor, the resistors stand in series, and an energy step across a bond raises its
resistance by the factor one plus the square of the step over the rate at which the light blurs the pair of sites
it joins. At finite light this classical value is in general an approximation, and the papers that print it say so.

This page says when it is no approximation. Give every bond two numbers: its *step* D_n, the energy of the excitation
on site n minus its energy on site n+1, and its *pair width* W_n, the rate at which the light on the two sites, and
the drive where it touches one of them, damp the coherence between them.

    site      1 ───── 2 ───── 3 ───── 4
    step         D₁      D₂      D₃
    width        W₁      W₂      W₃            D₁/W₁ = D₂/W₂ = D₃/W₃ = τ

Let every bond have the same coupling J. If the step stands in one ratio τ to the width on every bond, sign included,
then, whatever J is,

- an excitation is shared coherently between neighbouring sites only: its coherence between two sites that are not
  neighbours is zero,
- between neighbours that coherence is one and the same number on every bond,
- and the current is the classical value, exactly.

The coherence meant is the one-body matrix ⟨c_b†c_a⟩ of the Setting. With the return jump the chain holds one
excitation and this matrix is its whole state. Between two baths it holds many; there the matrix is that of the
two-point correlations, and the state can carry further correlations across distance that this matrix does not
see.

The reason can be seen on one bond. The hopping turns a difference of two occupations into the bond's current. The
step turns current into exchange, the bond's other string, and the light damps both alike, so the exchange stands to
the current as the step to the width. The coherence between next-nearest neighbours is fed by the *difference*
between two neighbouring bonds, and beyond that only by coherences that reach further still. The current is the same
on every bond, because the occupations stand still. If the ratio is the same too, the exchange is the same and the
difference is zero. A matrix without any far coherence is then at rest, and only one matrix is at rest.

For the one-body matrix the statement runs both ways: nothing beyond neighbours exactly when the ratio is one number
and the hopping has one strength. For the current it depends on the drive. Between two baths, with one strength of
the hopping, the current never lies below the classical value and equals it exactly when the ratio is one number.
With the return jump there are chains of more than one ratio whose current equals the classical value, and between
two baths there are such chains once the hopping differs from bond to bond.

## Setting

The Pauli book, a bond written J·(XX + YY) with no factor ½, as in
[the weight-1 proof](PROOF_WEIGHT1_DEGENERACY.md#the-zeno-end): sites n = 1, …, N,

    H = Σ_n J_n·(X_nX_{n+1} + Y_nY_{n+1}) + V,        light:  γ_n·(Z_nρZ_n − ρ) on site n,  γ_n ≥ 0,

with V diagonal in the configurations. The excitation is the state with Z = −1 and a_n = |0⟩⟨1| = (X_n + iY_n)/2
removes it, so the hop amplitude of bond n is 2J_n. Two drives:

- **R, the return jump**: the jump a_1†a_N at rate g > 0, which takes the excitation off the last site and puts it on
  the first. The chain holds one excitation, V may be any diagonal term, and ε_n is its value with the excitation on
  site n.
- **B, two baths**: the jump a_1† at rate G > 0 on the first site and the jump a_N at rate G on the last. Here V is a
  sum of fields, Σ_n h_n Z_n, so that an excitation on site n costs ε_n = −2h_n up to a constant. (From three sites
  on, a ZZ term keeps the equations below from closing in this drive; in drive R terms κ_b·Z_bZ_{b+1} are one more
  site energy, −2(κ_{n−1} + κ_n).)

**The one-body matrix.** Let c_n = Z_1⋯Z_{n−1}·a_n and ρ_ab = ⟨c_b†c_a⟩, an N × N Hermitian matrix. In drive R it is
the density matrix on the N states with the excitation on one site. Its diagonal holds the occupations p_n = ρ_nn,
and the entries beside the diagonal hold two combinations of strings on a bond,

    ρ_{n,n+1} = ¼⟨X_nX_{n+1} + Y_nY_{n+1}⟩ − (i/4)⟨X_nY_{n+1} − Y_nX_{n+1}⟩,

the *exchange string* X_nX_{n+1} + Y_nY_{n+1} and the *current string* X_nY_{n+1} − Y_nX_{n+1}. The next entries hold
the same two with a Z between,
ρ_{n,n+2} = ¼⟨X_nZ_{n+1}X_{n+2} + Y_nZ_{n+1}Y_{n+2}⟩ − (i/4)⟨X_nZ_{n+1}Y_{n+2} − Y_nZ_{n+1}X_{n+2}⟩. An entry ρ_ab with
|a − b| ≥ 2 is called a *far* entry: the two letters at its ends and a Z on every site between. In drive B the state
also holds strings that are no entry of this matrix, among them the same letters with an identity between. Those
need not be empty where the far entries are: on the three-site chain that the gate below solves in the full space,
⟨X_1X_3 + Y_1Y_3⟩ = +0.0228 and ⟨X_1Y_3 − Y_1X_3⟩ = −0.0225 while ρ_13 = 0. In both drives the matrix obeys a closed
set of linear equations,

    dρ_ab/dt = −i(ε_a − ε_b)ρ_ab − 2i(J_{a−1}ρ_{a−1,b} + J_aρ_{a+1,b} − J_{b−1}ρ_{a,b−1} − J_bρ_{a,b+1})
               − (2(γ_a + γ_b) + d_a + d_b)·ρ_ab                                             (a ≠ b)        (1)

    dp_n/dt = j_{n−1} − j_n + s_n,        j_n = 4J_n·Im ρ_{n,n+1},                                          (2)

where entries with an index outside 1, …, N are zero and j_0 = j_N = 0. The drive enters twice. It damps the entries
that touch an end site, d_N = g/2 in drive R and d_1 = d_N = G/2 in drive B, every other d_n being zero. And it feeds
and drains the end occupations, s_1 = g·p_N and s_N = −g·p_N in drive R, s_1 = G·(1 − p_1) and s_N = −G·p_N in
drive B, every other s_n being zero. In drive R the occupations add up to 1. The *current* η is the number of
excitations that leave the last site per unit of time in the steady state, η = g·p_N or G·p_N; by (2) it is the value
of j_n on every bond, which is −J_n times the expectation of the current string.

**Step and width.** For bond n, between the sites n and n+1,

    D_n = ε_n − ε_{n+1},            W_n = 2(γ_n + γ_{n+1}) + d_n + d_{n+1}.

With fields the step is D_n = 2(h_{n+1} − h_n). The width is the rate in (1) for the entry ρ_{n,n+1}. In the symbols
of [Theorem E](PROOF_WEIGHT1_DEGENERACY.md#the-zeno-end), D_n is the change ΔV_e of V across the hop and
2(γ_n + γ_{n+1}) is the rate Γ_e of the coherence it passes through; the width adds the drive's share, g/2 on the
last bond in drive R and G/2 on the first and on the last bond in drive B (at N = 2 the one bond carries both).

**The hopping value.** Let an excitation hop between the sites n and n+1 at the rate

    k_n = 8J_n²·W_n / (W_n² + D_n²)

in either direction, as a classical walker. In its steady state p_n − p_{n+1} = η/k_n on every bond, and the drive
fixes the rest:

    drive R:   η = 1 / (N/g + Σ_n n/k_n),            drive B:   η = 1 / (2/G + Σ_n 1/k_n).

A bond with W_n = 0 and D_n = 0 counts with 1/k_n = 0. These two numbers are the hopping value of the chain. At
D_n = 0, on a bond without a share of the drive, the rate k_n is 8J_n²/W_n, the weight |t_b|²/(γ_i + γ_j) of
Theorem E's generator, and the factor W_n²/(W_n² + D_n²) is the Lorentzian whose first correction Theorem E (d)
carries.

## The theorem

Let every J_n ≠ 0, the drive's rate positive and every γ_n ≥ 0. The steady state of (1), (2) is unique.

**(a) The one-body matrix.** For N ≥ 3, every far entry of the steady state is zero if and only if

    J_n² is one number J² on every bond      and      D_n = τ·W_n on every bond, with one real number τ.

**(b) Its form.** In that case, on every bond,

    ρ_{n,n+1} = (τ + i)·η / (4J_n),            p_n − p_{n+1} = η·(1 + τ²)·W_n / (8J²).

**(c) The current.** In that case the current is the hopping value, at every J:

    drive R:   η = 1 / (N/g + ((1 + τ²)/8J²)·Σ_n n·W_n),        drive B:   η = 1 / (2/G + ((1 + τ²)/8J²)·Σ_n W_n).

**(d) Between two baths, the converse for the current.** In drive B let J_n² = J² on every bond, and let no bond
without width carry a step, so that the hopping value is defined. Then the current is at least the hopping value,
and equals it if and only if D_n = τ·W_n on every bond.

At N = 2 there is no far entry, and (b) and (c) hold for every chain, with τ = D_1/W_1. In drive R, and in drive B
with unequal J_n², (c) has no converse (the list below).

So with one ratio the steps enter the current only through the factor 1 + τ², and on every bond the exchange string
stands to the current string as the step to the width: ⟨X_nX_{n+1} + Y_nY_{n+1}⟩ = −τ·⟨X_nY_{n+1} − Y_nX_{n+1}⟩ =
τ·η/J_n. With fields, on a bond with a width, the factor −τ is 2(h_n − h_{n+1})/W_n.

**An example.** Four sites, J = 1, rates γ = (¼, ½, ¼, ½), drive R at g = 1. The widths are (3/2, 3/2, 2). With
τ = 1 the steps equal the widths, which the fields h = (0, ¾, 3/2, 5/2) give. Then η = 8/53, the occupations are
(18, 15, 12, 8)/53, every neighbour entry is (2/53)·(1 + i), and every far entry is zero. At J = 10 the same chain
has η = 800/3221, again the hopping value. Between two baths at G = 1 the widths are (2, 3/2, 2), the fields
h = (0, 1, 7/4, 11/4), the current η = 8/27 and the occupations (19, 15, 12, 8)/27.

## Proof

**Lemma (one steady state).** Call 𝓛₀ the right side of (1), (2) without its source, the term g·p_N in s_1 for drive R
and the constant G in s_1 for drive B. Then 𝓛₀ is invertible. *Proof.* Let 𝓛₀Φ = 0 for an N × N matrix Φ. The hopping
and the energies act as −i[T, Φ], with T the real symmetric matrix that has the ε_n on its diagonal and the hops
2J_n beside it; this contributes nothing to Re⟨Φ, 𝓛₀Φ⟩, so

    0 = Re⟨Φ, 𝓛₀Φ⟩ = −Σ_{a≠b} (2(γ_a + γ_b) + d_a + d_b)·|Φ_ab|² − (drive's rate)·Σ_{n an end the drive drains} |Φ_nn|²,

the drained ends being site N in drive R and both ends in drive B. Every term is zero by itself. So Φ_NN = 0, every
entry of the last row and column is zero, because its rate contains d_N > 0, and every entry with a positive rate is
zero. What is left of 𝓛₀Φ = 0 is [T, Φ] = 0. With e_N the unit vector of site N, Φ·Tᵏe_N = Tᵏ·Φ e_N = 0 for every k,
and the vectors Tᵏe_N span everything, T being tridiagonal with nonzero hops. So Φ = 0. ∎ In drive B the steady state
solves 𝓛₀ρ = −G·e_1e_1ᵀ and is unique. In drive R it solves 𝓛₀ρ = −g·p_N·e_1e_1ᵀ, so every solution is a multiple of
𝓛₀⁻¹(e_1e_1ᵀ); the equations are those of a density matrix, so a solution of trace 1 exists, and it is the only one.

**The state of (b) solves the equations.** Let J_n = ±J and D_n = τW_n, and take the matrix with the neighbour
entries and occupation differences of (b) and no far entry. In (1) at distance three or more every term is a far
entry. At distance two, for the entry (n, n+2), what is left is −2i(J_nρ_{n+1,n+2} − J_{n+1}ρ_{n,n+1}) =
−2i(J_n/J_{n+1} − J_{n+1}/J_n)·(τ + i)η/4, which vanishes since J_n² = J_{n+1}². At distance one, (1) reads

    (W_n + iD_n)·ρ_{n,n+1} = 2iJ_n·(p_n − p_{n+1}),                                                          (3)

and with D_n = τW_n the left side is W_n(1 + iτ)(τ + i)η/(4J_n) = i(1 + τ²)W_n·η/(4J_n), which is the right side. In
(2), j_n = 4J_n·Im ρ_{n,n+1} = η on every bond, so the inner sites are at rest, and the two ends are at rest when
p_N = η/g in drive R, and when p_N = η/G and p_1 = 1 − η/G in drive B. Adding the differences of (b) up from the last
site gives every p_n, and the last condition, Σp_n = 1 in drive R and p_1 = 1 − η/G in drive B, is the formula of (c).
By the lemma this is the steady state.

**No far entry forces one ratio.** Let N ≥ 3 and let the steady state have no far entry. By (2) the current is the
same on every bond, J_n·Im ρ_{n,n+1} = η/4. It is not zero: if it were, p_N = 0, the real part of (3) on the last
bond, whose width is positive, would give ρ_{N−1,N} = 0, the distance-two equations would pass the zero on to every
bond, and (3) would make all occupations equal to p_N = 0, which contradicts Σp_n = 1 in drive R and p_1 = 1 in
drive B. The equation of the entry (n, n+2) leaves J_nρ_{n+1,n+2} = J_{n+1}ρ_{n,n+1}. Its imaginary part, with
J_n·Im ρ_{n,n+1} the same on both bonds, gives J_n² = J_{n+1}². The real part of (3) is
W_n·Re ρ_{n,n+1} = D_n·Im ρ_{n,n+1}, and Re ρ/Im ρ is now the same on both bonds, so D_n = τW_n with one τ. ∎

**The current between two baths, (d).** Let J_n = J on every bond, the signs turned away by the gauge of the list
below, and let no bond without width carry a step. Collect the far entries above the diagonal in a vector F and the
neighbour entries in z = (ρ_{n,n+1})_n. By (1),

    K·F = −2iJ·S·z,        (S·z)_(n,n+2) = z_{n+1} − z_n  and zero on the entries farther out,

with K = Λ + iA, Λ the diagonal matrix of the far entries' rates 2(γ_a + γ_b) + d_a + d_b ≥ 0 and A real symmetric
(the energy differences on its diagonal, ±2J between two far entries that differ by one step of one index). K is
invertible. If Kw = 0, then w†Λw = Re w†Kw = 0, so w is zero on every entry with a positive rate, among them the last
column, whose rates contain d_N. The equation of an entry (a, b+1) at distance three or more has all its terms in the
columns b+1 and b+2 except −2iJ·w_(a,b); with those two columns empty it empties column b, for b = N−1, N−2, … in
turn. This uses only that w is zero on the last column and that Kw is zero at distance three or more.

With F taken out, (1) at distance one becomes

    (W + iD)·z + Q·z = 2iJ·(p_n − p_{n+1})_n,        Q = 4J²·SᵀK⁻¹S,                                          (4)

with W and D the diagonal matrices of the widths and the steps. Q is complex symmetric. M = Re Q is real symmetric,
and for a real vector v, vᵀMv = 4J²·w†Λw ≥ 0 with w = K⁻¹Sv. If vᵀMv = 0, this w is zero on the last column and
Kw = S·v is zero at distance three or more, so w = 0 as above and S·v = 0: v is one number on every bond. Hence W + M
is positive definite, the end bonds having a width.

By (2), Im z_n = η/(4J) on every bond. The current is not zero: otherwise z would be real, the real part of (4) would
be (W + M)·z = 0, so z = 0 and F = 0, and by (4) all occupations would be equal, against p_N = η/G = 0 and
p_1 = 1 − η/G = 1. Write z = (y + i·𝟙)·η/(4J), with y real and 𝟙 the vector of ones. S annihilates 𝟙, so the real
part of (4) is (W + M)·y = δ, with δ the vector of the steps D_n, and its imaginary parts, added over the bonds,
lose Q because 𝟙ᵀSᵀ = 0: 8J²(p_1 − p_N)/η = ΣW_n + δᵀy. With p_1 − p_N = 1 − 2η/G,

    1/η = 2/G + (ΣW_n + δᵀy) / (8J²),

and the hopping value is the same expression with y⁰ in place of y, where y⁰_n = D_n/W_n on the bonds with a width
and zero on the others, so that W·y⁰ = δ. Both W and M are positive semidefinite, hence

    δᵀy = 2δᵀy − yᵀ(W + M)y ≤ 2δᵀy − yᵀWy = δᵀy⁰ − (y − y⁰)ᵀW(y − y⁰) ≤ δᵀy⁰,

and η is at least the hopping value. Equality needs yᵀMy = 0. Then y is one number τ on every bond, M·y = 0, and
δ = W·y: D_n = τ·W_n. The other direction is (c). ∎

With the return jump, (4) holds with that drive's rates, but the occupations add up with the weights 1, 2, …, N−1 on
the bonds in place of ones; S does not annihilate that vector, and the term with Q stays. The elimination is of the
kind of Lemma 3 in [the weight-1 proof](PROOF_WEIGHT1_DEGENERACY.md#the-count-as-a-plane-crossing): a block whose
Hermitian part is its rates is taken out, and the statement rests on a real symmetric, positive semidefinite matrix
that it leaves on the rest; there the coherences are taken out of a decaying block, here the far entries out of a
steady state.

## Why, on the letter cube

One bond, read by the moves of [The One Square](../THE_ONE_SQUARE.md#8-the-hamiltonian-on-the-cube) §8. There a
Pauli string has the height k_Z, the number of its letters X or Y, which is what Z-dephasing charges, and the
weight, the number of its letters other than I. The occupations are strings of I and Z, on the quiet edge k_Z = 0.
The bond's hopping takes the difference of two one-site populations to the current string
X_nY_{n+1} − Y_nX_{n+1}, at k_Z = 2. A Z field keeps k_Z and the weight and turns X into Y on its site, a step along a
face diagonal of the cube; on the two sites of a bond only the difference of the
fields acts, [h_nZ_n + h_{n+1}Z_{n+1}, X_nY_{n+1} − Y_nX_{n+1}] = 2i(h_n − h_{n+1})·(X_nX_{n+1} + Y_nY_{n+1}), and it
carries the current string into the exchange string and back. The light charges a string twice the rate of every
site on which it carries X or Y. With rates per site that is no function of the cube's point, but it is the same
charge, 2γ_n + 2γ_{n+1}, for the two strings of one bond. A bath at rate G on an end site is two equal transverse
lights of G/4 and an arrow, a move of the dissipator itself, along the edge from I to Z
([§9](../THE_ONE_SQUARE.md#9-the-moves-and-the-two-questions)). X and Y on that site pay G/2 more, which is the
drive's share of the width. Z on that site pays G, and with the arrow, whose coefficient has one sign at the feeding
end and the other at the draining end, that makes the terms s_1 and s_N of (2). The return jump acts on two sites at
once, which the cube's arrows do not cover; its share g/2 is read in the block of one excitation. So on one bond the
occupations feed the current string, the step turns it into the exchange string, and both fade at the width: at
rest, as long as nothing else feeds them, the expectation of the exchange string is 2(h_n − h_{n+1})/W_n times that
of the current string, which is −τ times it, in size step over width.

Let both bonds have the same coupling. The hop of the neighbouring bond takes each of the two strings one plane up in
weight, from two letters to three at the same height, to the strings with a Z between, and the bond's own hop takes
the neighbour's two to the same strings with the opposite sign. So, apart from moves among themselves (the fields at
their ends, the hops to the strings one site longer), the strings with a Z between are fed by differences between two
neighbouring bonds alone, of their current strings and of their exchange strings. The current cannot differ between
bonds. The exchange does not differ when the ratio does not. Then a state in which this family is empty beyond the
bonds is at rest; that it is the only one is the lemma.

With unequal hopping the two conditions pull apart. The feed of the three-site string takes bond n+1 times J_n and
bond n times J_{n+1}, while continuity makes J_n times the expectation of the current string the same on both; they
agree only at J_n² = J_{n+1}².

The family read here, the occupations and the combinations XX + YY and XY − YX of two end letters with a Z on every
site between, is the one-body matrix, and (1), (2) say that nothing outside it feeds it. The same two letters with an
identity between are other strings. With one excitation the site between is empty, Z = +1 there, and they are the
strings of the family. Between two baths they are not, and the closing of the family says nothing about them (the two
numbers of the Setting).

## What it needs, and what it does not say

- **The current and its converse.** Between two baths with one strength of the hopping, (d) is the converse: off the
  chains of one ratio the current lies above the hopping value, in all 300 random chains of the gate as it must.
  Elsewhere there is no converse. In drive R at N = 4, with J = 7/13, rates (3/11, 2/7, 5/13, 3/19), g = 4/17 and
  the ratios of the three bonds held at (2, 1, r₃), the current lies above the hopping value at r₃ = −⅓ and below it
  at r₃ = 0, with far entries at both; it crosses near r₃ = −0.0391, on a chain whose ratios are three different
  numbers. Of 300 random chains in drive R the current lies below the hopping value in 24 and above in 276. At three
  sites in drive R with one coupling and both widths positive, (4) with the weights 1 and 2 on the two bonds gives
  the whole answer: with the ratios r_n = D_n/W_n and λ = 2(γ_1 + γ_3) + g/2, the rate of the one far entry, the
  current minus the hopping value has the sign of (r_1 − r_2)·(r_1·(λ − W_1) − r_2·(2λ + W_2)). So the current is
  the hopping value exactly when the two ratios are one number or r_1·(λ − W_1) = r_2·(2λ + W_2); J does not enter.
  An instance: rates (¼, ½, ¼), g = 1 and steps (3/2, 0) have the widths (3/2, 2), λ = 3/2 and the ratios 1
  and 0; at J = 1 the far entry is (12 + 12i)/713 and the current is the hopping value, 8/31, and at J = 7/13 both
  are 56/337. In drive B with unequal hopping, the three sites with J = (1, 2), rates (2, 2, 1), G = 4 and steps
  (44/7, −44/7) have the widths (10, 8), two ratios and far entries, and their current is the hopping value,
  560/1483.
- **One strength of the hopping.** Another |J| on one bond breaks (a), and in the chains of the gate it moves the
  current by −0.13 % to +1.2 % at 4/3 of the coupling on the second bond. It need not move it: between two baths,
  J = (1, 3), rates (1, 3, 1), G = 4 and steps (5, 5) give the widths (10, 10), one ratio and far entries, and the
  current is the hopping value, 72/161. The sign of J on a bond is a gauge: every entry that reaches across the bond
  changes sign, and the occupations and the current do not.
- **One ratio, sign included.** In the chains of the gate, one and a half times the ratio on the first bond moves the
  current by −0.24 % to +0.14 %, and one step turned round, the last, by +6 % to +14 %.
- **The drive's share belongs to the width.** In the chains of the gate, steps set by 2(γ_n + γ_{n+1}) alone miss the
  current by −0.06 % to +0.02 %. A chain with one coupling, one tilt, not zero, on every bond and one positive rate
  on every site has one ratio only up to three sites between two baths, where both bonds are end bonds; from four
  sites on its inner bonds are narrower than its end bonds, and by (d) its current lies above the hopping value (by
  +0.014 % to +0.015 % at four to six sites in the chain of gate row I). Enlarging the two end steps by the factor
  end width over inner width makes it exact.
- **The rates may be zero.** Nothing above needs light on every site, or on any: without any light only the bonds
  that the drive touches have a width, every other step has to be zero, and the statement still holds.
- **Baths that pull both ways.** Let each bath feed and drain its end, the first site fed at G(1 + f)/2 and drained at
  G(1 − f)/2, the last site the other way round, with a bias 0 < |f| ≤ 1; drive B is f = 1. The steady one-body matrix is
  then f times the one at full bias plus (1 − f)/2 on the diagonal, for every chain. So (a) and (b) hold with f·η in
  place of η, and f·η is the net current. At f = 0 nothing flows and no chain has a far entry.
- **The steady state, not the modes.** This page speaks of the steady state under a drive. For decay without a drive
  two neighbours stand beside it: in [the coherence horizon](PROOF_COHERENCE_HORIZON_SLOPE.md) the slow mode of the
  long chain, with no step at all, is coupled to every range of coherence, and keeping only neighbours gives a wrong
  slope there; [Theorem E](PROOF_WEIGHT1_DEGENERACY.md#the-zeno-end) (d) reads the same ratio for the slow modes at
  strong light, squared, as the first correction of the hop's rate.
- **Not examined.** Hopping beyond nearest neighbours, graphs other than the chain, drives that feed or drain a site
  inside the chain, two baths of different rates, and more than one excitation, with the return jump at all and
  between two baths under a ZZ term.

The percentages of gate row E, which are those in the bullets on the hopping's strength and on the ratio and the
first pair in the bullet on the drive's share, are current over hopping value minus one in three chains of each
drive (N = 3, 4, 5, J = 7/13, τ = 5/3, rates between 0.05 and 0.9), each with a far entry that is not zero.

## What is printed elsewhere

The route here was the cube's reading of one bond, then the derivation above by hand, then the gate. Held against
it, with what each source states and where:

- **Žnidarič** (arXiv:1005.1271, 2010): the XX chain without fields, one dephasing rate, two baths with a bias. The
  exact equations for the strings with a Z on every site between (Eq. 11, 12 there) have only the trivial solution
  beyond neighbours, so of these strings the steady state holds the current of each bond and nothing else, no
  exchange and no current longer than a bond; Eq. (13) there gives the current's coefficient. That is the case τ = 0
  at one rate.
- **Žnidarič and Horvat** (arXiv:1207.5952, 2013): the same chain with arbitrary fields ε_j and one rate. Their
  Eq. (9) to (11) are the exact set (1), (2). Their Appendix A sets every far entry to zero, as an approximation for
  large disorder or large dephasing, and solves: Eq. (A3) is the real part of (3), the exchange coefficient as the
  current coefficient times step over width, and Eq. (A5) gives the hopping value (gate row I). They state no
  condition under which setting the far entries to zero is exact. They note that analogous formulas for the
  diffusion constant were obtained earlier for particles spreading in an electric field, citing Dunlap and Kenkre
  (1988) and Kolovsky, Ponomarev and Korsch (2002).
- **Jacob, Bettmann, Lacerda, Zawadzki, Clark, Goold and Mendoza-Arenas** (arXiv:2407.21715, read in v3 of
  22 October 2024): the chain with one tilt U and one rate between two baths. Their "tridiagonal approximation" gives
  Eq. (28), the same coefficient, Eq. (29) for arbitrary fields and Eq. (30) for the tilt. After Eq. (30) they state
  that it is exact for L = 2 and L = 3, where it is their own exact Eq. (22) and (24), and without tilt, citing
  Žnidarič (2010), Žnidarič and Horvat (2013) and Turkeshi and Schirò (2021), and that otherwise it is an
  approximation that deviates only at very small rates and sizes. What the exact cases have in common they do not
  say. At full bias, f = 1, and ħ = 1 their Eq. (30) is twice the hopping value of drive B under γ = γ_theirs/2 and
  D = −2U, the factor two being magnetization against excitations, and their exact cases are the chains of one
  ratio: one bond, two end bonds, or no step (gate row I).
- **Monthus** (arXiv:1701.05090, 2017): fields h_j, couplings J_j and rates γ_j per site, written as here.
  Eq. (46) there is k_n, the end bonds with the bath's share in the width, and Eq. (68) is the series law, by
  second-order perturbation theory for strong disorder in the fields or strong dephasing, with the end
  magnetizations held at the baths' values.
- **Hoyer, Sarovar and Whaley** (arXiv:0910.1847, 2010): an infinite chain with energies, couplings and rates per
  site. Their Eq. (10) is the rate k_n, reached by neglecting the second off-diagonal, and Eq. (11) a diffusion
  coefficient from it; for constant step, coupling and rate they say it matches the known one, citing Kolovsky et
  al. and Dunlap and Kenkre.
- **Cao and Silbey** (J. Phys. Chem. A 113, 13825, 2009): pair rates and arbitrary energies with a trap. Their
  Eq. (14) is k_n and Eq. (15) the weighted series sum for the trapping time. The two-site case is exact (Eq. 4);
  beyond it they name the next order, rates between sites that are not neighbours, with the small parameter
  |J|²/(Γ² + Δ²) (Eq. 16 to 18).
- **The infinite chain with one tilt and one rate**, which has one ratio on every bond by construction and no drive.
  Kolovsky, Ponomarev and Korsch (arXiv:quant-ph/0206108, 2002) give the diffusion coefficient with the same
  Lorentzian, Eq. (14), from a classical model and again by dropping the far coherences (Eq. 16 to 18). Singh
  (arXiv:cond-mat/0612261, 2006) solves the mean-square displacement in closed form at any rate, Eq. (25), for a
  driven chain that a rotating-wave step turns into the tilted one with the detuning as its step. Dunlap and Kenkre
  (Phys. Rev. B 37, 6622, 1988) state in their abstract exact solutions for the mean-square displacement under the
  stochastic Liouville equation in a time-dependent field; Kenkre and Parris (Phys. Rev. B 65, 205104, 2002) give a
  drift velocity with the Lorentzian ℰα₀/(ℰ² + α₀²), Eq. (31), from the Boltzmann equation in the relaxation-time
  form with a thermal distribution, and say that it agrees with a result of Dunlap and Kenkre.
- **The drive R** is the trapping and renewal process of Lawrence, Wang and Segal (arXiv:2604.23005, v1 of
  24 April 2026), the jump √γ_l·|1⟩⟨N| beside dephasing at a rate per site; their rates are 4γ_n and their tunnelling
  strength between neighbours is 2J. Their chain also has longer hops, which this page leaves out.

Read at the source: the passages named. Not opened: the full text of Dunlap and Kenkre (1988), and of Haken and
Strobl (1973) and Haken and Reineker (1972), whose abstracts carry no energy step; Turkeshi and Schirò (2021), named
above only as Jacob et al. cite them. In the sources opened we did not
find the condition of one ratio, the vanishing of the far entries under it, rates per site beside steps in an exact
statement, or the reason; that is a statement about those sources.

## The gate

[`one_ratio_steady_current.py`](../../simulations/one_ratio_steady_current.py), under a minute, must print
"ALL GATES PASS". Every input is a fraction, every system is solved by elimination over the Gaussian rationals, and
every comparison is exact: ==, ≠, or an inequality between exact numbers. Floats occur only where a number is
printed.

- **A, the bridge.** The Lindbladian on the full 2^N-dimensional space, built from Pauli matrices with unequal
  couplings, fields and rates, acts on the one-body matrix as (1), (2) say, entry by entry, at N = 3 and 4 in both
  drives. Five wrong conventions fed through the same door fail: the pair width γ_a + γ_b, the hop J, the energies −h
  and +2h, and the transposed matrix. In drive R the ZZ couplings enter as site energies and fail when left out. In
  drive B the image of every c_b†c_a under the adjoint Lindbladian stays in the span of these operators and the
  identity with fields alone, and leaves it with a ZZ coupling at N = 3; at N = 2 it stays (an exact rank).
- **B, the strings.** The two operator identities of the setting.
- **C, the theorem.** The "if" half of (a), and (b) and (c), by an independent solve in 168 chains: both drives, N = 3
  to 6, τ = 0, 1, −1, 5/3, −7/4, 2/13, 9/2, J = 1/50, 7/13, 3, 56 of them with a site at rate zero. The sign of Re ρ =
  τ·Im ρ is asserted, not its modulus. At N = 2, 40 chains with any step.
- **D, the algebra at larger N.** The state of (b) put into (1), (2), residual == 0 and, in drive R, trace 1, up to
  N = 24; the same state with one far entry, on a chain with another ratio, or with twice the current, fails.
- **E, what breaks it.** The four mutations of the list above, in chains that are exact through the same door before
  the mutation. Each leaves a far entry, as (a) requires, and in these chains it moves the current. The printed
  ranges are asserted.
- **F, what does not.** One bond with −J; no light at all.
- **G, the whole state in strings.** The steady state of drive B at N = 3 by a 64 × 64 solve on the full space:
  the three-site strings with a Z between are zero, the exchange string is 2(h_n − h_{n+1})/W_n times the current
  string, and −J⟨XY − YX⟩ is the hopping value. The two strings with an identity between are not zero on that
  chain; in the block of one excitation they are the strings with a Z between. With another ratio on one bond the
  strings with a Z between are not zero either.
- **H, where (c) has no converse.** In drive R the sign change of the list above, with the crossing found by exact
  bisection; at three sites the instance of the list, 40 chains on the condition of the list, exact at their
  couplings and each failing when r_1 is moved by 1/7, and the sign of the list's product against the sign of
  current minus hopping value in 240 chains; the two chains with unequal hopping between two baths, exactly;
  the counts in 300 random chains of each drive, every one of them of more than one ratio and with a far entry.
- **I, the printed formulas.** Jacob et al. Eq. (30), Monthus Eq. (46) and Žnidarič and Horvat Eq. (A5), typed in
  their own symbols, against the hopping value at random fractions; the chain of Jacob et al. exact at L = 2, 3, not at 4, 5, 6, and
  exact again with enlarged end steps.
- **J, baths with a bias.** The bridge with four bath jumps at f = 3/7; the state at f = 3/7, −2/5 and 0 against f
  times the state at full bias plus (1 − f)/2 on the diagonal, on one-ratio chains and on others; the net current.
- **K, part (d).** On 60 chains between two baths, 7 of them with a bond without width: the real part of (4),
  (W + M)·y = δ, and its imaginary part on every bond, exactly; M symmetric and positive semidefinite by exact
  pivots; the sum over the bonds; the current strictly above the hopping value in the 40 chains of more than one
  ratio and equal to it, with y one number and M·y = 0, in the 20 of one ratio. With the baths' share left out of the
  far rates, or with the energies in K of the wrong sign, the identities fail in each of the 40.
- **X, the example** of this page against literal fractions.

The C# witness [`OneRatioSteadyCurrentWitness`](../../compute/RCPsiSquared.Diagnostics/Foundation/OneRatioSteadyCurrentWitness.cs)
(`inspect --root oneratio`, with `--N`, `--drive R|B` and the fractions `--tau`, `--J`, `--rate`) recomputes at
inspect time, exactly over ℚ(i): the bridge at N = 3 from Pauli matrices, the steady state by elimination, (b) and (c)
against it, and a control with the ratio τ + 1 on the first bond. The control's far entries must appear, by (a);
between two baths its current must lie above its hopping value, by (d); with the return jump its current is read
and not required to differ. The witness asks for a width on every bond, and its default is the example above. The
result is live as this witness; the Claim graph holds no claim for it.
