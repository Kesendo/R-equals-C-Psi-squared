using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>The palindrome with the jump on one seat alone
/// (<c>docs/proofs/PROOF_ONE_DEPHASED_SEAT.md</c>): the Heisenberg triangle at N = 3, with letter fields, with
/// planar fields and with fields off the plane, and at N = 4 and N = 7 palindromes with neither a colouring nor a site symmetry fixing the dephased
/// seat; on a page of their own (<c>docs/proofs/PROOF_ONE_DEPHASED_SEAT_TWO_PAIRS.md</c>), palindromes that
/// neither carries, on two pairs beside the seat at every N ≥ 5; and, on another
/// (<c>docs/proofs/PROOF_ONE_DEPHASED_SEAT_FOUR_SITES.md</c>), that under Heisenberg bonds with letter fields a palindrome
/// without a colouring needs its seat blind on up to four sites. Theorem numbers
/// are those of the complement connection (<see cref="PalindromeComplementConnectionClaim"/>), which reads every
/// site dephased and then undephased sites under its own hypotheses.
///
/// <para><b>Common triangle carrier.</b> With jump Z on site 0, Heisenberg couplings s=J01, t=J02, r=J12,
/// all real and nonzero, and field h(X1+Y2), the common Z0-odd commutant of the bond Hamiltonian and X1+Y2
/// is a line iff (s-t)(st+sr+tr)=0, zero otherwise. Its generator squares to (s²+t²)³ I. This classifies
/// one invertible carrier independent of h, not every fixed-h palindrome. Exact symbolic gate:
/// <c>simulations/mirror/triangle_common_carrier_gate.py</c>.</para>
///
/// <para><b>The triangle's palindromic locus at N = 3.</b> Heisenberg triangle, jump Z on site 0 only, a letter field
/// of free magnitude on every site, at most one coupling zero: a row pairs exactly when it is coloured, carries the
/// 1↔2 swap with a π rotation about an axis perpendicular to z (J01 = J02), or lies on e₂ = J01J02 + J01J12 + J02J12 = 0
/// with no field on 0 and fields of equal magnitude perpendicular to z on 1 and 2.
/// Necessity by an exact computer-assisted elimination: <c>simulations/n3_palindrome_covering.py</c> (certificate) and
/// <c>simulations/n3_palindrome_covering_gate.py</c> (independent gate); live at <c>inspect --root trianglelocus</c>
/// (<c>TrianglePalindromeLocusWitness</c>), which recomputes both ends exactly over Q at points.</para>
///
/// <para><b>The triangle with planar fields.</b> Same triangle and jump, no field on 0, fields f₁, f₂ (the section's f_u,
/// f_v) of any direction perpendicular to z, at most one coupling zero: a row pairs exactly when f₁ ∥ f₂, when J01 = J02 and |f₁| = |f₂|,
/// when e₂ = 0 and |f₁| = |f₂| at any angle, or on R1 = J12(J01 − J02)² − J01J02(J01 + J02) = 0, R2 = f₁·f₂ + 2e₂ = 0,
/// R3 = (J01 + J12)|f₁|² + (J02 + J12)|f₂|² + 2(J01 + J02 + J12)(f₁·f₂) = 0; with site 0 at an end only the first.
/// Both directions exact and computer-assisted: <c>simulations/mirror/n3_planar_field_locus_gate.py</c>; live at
/// <c>inspect --root trianglelocus</c> with <c>--fu</c>, <c>--fv</c>, which recomputes both ends exactly over Q at
/// points and on a planar grid.</para>
///
/// <para><b>The triangle with a planar field on d.</b> Same triangle and jump, at most one coupling zero, a field f₀ ≠ 0
/// perpendicular to z on 0 and fields f₁, f₂ perpendicular to z on 1 and 2, of any size: a far element exists exactly
/// when f₁ and f₂ lie on the line of f₀, when J01 = J02 and the π rotation about f₀'s axis carries f₁ onto f₂, when
/// J01 = J02 and f₁ = f₂ (the singlet of 1 and 2, whose element is singular), or when J01 = 0, f₁ ⊥ f₀ and
/// f₀ + f₁ + f₂ = 0, or the same with 1 and 2 exchanged; the row pairs exactly in all but the singlet's class off the
/// line of f₀. By hand: the field on 0 enters one letter equation, the hop block H_01 is invertible and the hop space
/// is H_01 times the commutant of H_01†·H_01 (the adjoint times the block), read by strata (<c>simulations/triangle_field_on_d_gate.py</c>); live at
/// <c>inspect --root trianglelocus</c> with <c>--fd</c>.</para>
///
/// <para><b>The triangle with fields off the plane.</b> Same triangle and jump, at most one coupling zero, fields of any
/// direction. A z part on 0 breaks every row: Tr(H·Z_0) = 8·f₀^z is an odd word of F158 §(f5). With f₀ perpendicular to
/// z or zero and a z part on 1 or 2 a row pairs exactly when J01 = J02 and the π rotation about an axis n ⊥ z carries f₁
/// onto f₂ (so the z parts are opposite), with f₀ on n when f₀ ≠ 0, carried by SWAP₁₂·(n·σ)^⊗3; with f₀ ≠ 0 and
/// J01 = J02 the far end is one line on that class, one on the singlet row f₁ = f₂, and zero elsewhere. By hand: an invertible
/// far element makes the two diagonal blocks over site 0's bit similar, the dimers in the conditioned fields f ± J·ẑ,
/// and with the odd word Tr(Z_0·H³) that leaves J01 = J02, opposite z parts and equal lengths; with f₀ ≠ 0 the table
/// along X_0 and Y_0 on the previous section's hop space gains eight rows that leave only the axis (<c>simulations/triangle_z_part_gate.py</c>).</para>
///
/// <para><b>Blind dephased seats, and palindromes beyond colourings and site symmetries.</b> On the triangle the Krylov determinant of the
/// dephased seat under the signed one-magnon Laplacian is −(s − t)·e₂: s = t a site symmetry fixing it, e₂ = 0 a rank
/// drop that blinds every seat (F157, <see cref="SeatCutBlindnessClaim"/>). At N = 4, H = e·σ1·σ2 + a·(σ0 − σ3)·(σ1 − σ2) with fields 0, −h·X1, h·X2, g·Y3
/// pairs for every real a, g ≠ 0 and every real e, h, for h ≠ 0 with neither a colouring nor a site symmetry fixing site 0, its carrier
/// in closed form and depending on h (exact, computer-assisted: <c>simulations/mirror/n4_pair_channel_family.py</c>, elimination and dense gate);
/// at N = 7 a construction, a dephased centre joined to two scalene weighted triangles with different weight sets, equivalent as spin representations carrying their Hamiltonians, pairs with no rank drop and no site symmetry
/// (<c>simulations/seats/blind_seat_carriers_gate.py</c>). The sheet and blindness: on the triangle with Heisenberg bonds of
/// which at most one is zero, the jump Z on site 0 alone and nonzero planar fields f₁, f₂ on sites 1 and 2 neither
/// parallel nor antiparallel, a far element of odd height (every string with an odd number of letters X or Y) exists
/// with no field on site 0 exactly when site 0 is blind and |f₁| = |f₂|, and with a nonzero planar field f₀ on site 0 exactly
/// when J01 = J02, |f₁| = |f₂| and f₀ lies on the line of f₁ + f₂ (<c>simulations/blind_seat_sheet_gate.py</c>; live in
/// <c>TrianglePalindromeLocusWitness</c>, node "the sheet and blindness"); under Heisenberg bonds on any connected graph, with fields
/// perpendicular to z and none on site 0, for far elements homogeneous under Z^⊗N at a seat that is not blind, the block from one excitation to N − 1 is a multiple of X^⊗N at every N (F157's
/// commutant), and at N = 3 none of even height exists (from the bonds and the jump alone) and, of odd height, only with the
/// fields on one line, through that block (by hand; <c>simulations/blind_seat_block_lemma_gate.py</c>); at N = 4 none of either
/// height with the fields off one line, and with them on one line, some field nonzero, class A's colouring alone, but on the
/// antiparallel locus (a field zero, the other two opposite, the field-free site k coupled to them as site 0 is, with opposite couplings to the two), where the
/// hop (X_0X_k + Y_0Y_k) ⊗ |𝓉⟩⟨𝓉| on the triplet state of the other two joins it, by a descent from the element's top component under two conditions on the sectors
/// that a raising lemma and a case analysis supply there, on the locus the case analysis naming the one subspace the first
/// condition misses (by hand; <c>simulations/blind_seat_descent_gate.py</c>), the
/// conditions sufficient at every N and, as a row at N = 5 shows, not necessary; live in <c>DephasedSeatFlipBlockWitness</c>, inspect root
/// <c>flipblock</c>. At N = 5, at a seat that is not blind, the second condition fails exactly at a double singlet (site 0's couplings equal within two pairs, the
/// couplings across the pairs balanced) tuned to the vacuum's energy, and on a double singlet with the fields equal within the pairs
/// X_0 or Y_0 times the projector onto the two pairs' singlets is a far element, also with the fields off one line, the first condition
/// failing there (by hand; <c>simulations/blind_seat_double_singlet_gate.py</c>). E pairs at a seat that is not blind through an element of no definite height, which this does not
/// reach.</para>
///
/// <para><b>Two pairs beside the dephased seat, at every N ≥ 5.</b> Every bond is a Heisenberg bond. Sites 1, 2 and 3, 4 are two pairs,
/// every other site, the dephased one among them, is joined to the four alike and carries no field, the four bonds across are equal, and a field of one size stands along a
/// direction n on both sites of the first pair and along m on both of the second, n and m perpendicular to z. With P, P′ the triplet projectors
/// of the pairs, Q, Q′ the singlet ones, R_u = (u·σ)^⊗N and k the unit vector perpendicular to z whose half-turn exchanges n and m,
/// W = P·P′·SWAP_(12↔34)·R_k + P·Q′·R_n + Q·P′·R_m + Q·Q′·R_k is a Hermitian unitary that commutes with H and anticommutes with Z on
/// every site outside the pairs, at every real strength, the bonds inside the pairs included: H meets a pair only through its total
/// spin, so a singlet feels neither field nor neighbours and the bond inside a pair is a number. With a nonzero field, n and m not on
/// one line, unequal bonds inside the pairs and the dephased seat joined to them, neither a colouring nor a site symmetry carries it;
/// the seat is blind through the swap inside a pair (by hand; exact in integers in <c>EndCountTests</c> of MirrorWorld.Tests).</para>
///
/// <para><b>One dephased seat on up to four sites.</b> Heisenberg bonds of any real strength, at most one field along X, Y or Z on every
/// site, jump Z on site 0 alone, and at most four sites connected with site 0 by the bonds, site 0 among them. If the row pairs, then on
/// these sites all fields lie along one letter, X or Y, or site 0 is blind there (F157's determinant of e₀, 𝓛e₀, 𝓛²e₀, … is zero); so at a
/// seat that is not blind a row pairs exactly when it is coloured there. Every trace of a product of H's and Z_0's with an odd number of Z_0's
/// vanishes on a palindromic row (F158 §(f5)); seen from the seat's two positions, with the other spins of the lower one turned half around X,
/// such a trace asks whether anything notices that the fields along Y and Z are reversed. On a palindromic row with no field on site 0
/// or one along X, by hand at every N, Σ J_0j·z_j = Σ J_0j²·z_j = 0 for the fields z_j along Z and, with x₀ ≠ 0 along X on site 0,
/// Σ J_0j²·y_j = 0 for those along Y; there Σ J_0j⁴·y_j = 0 as well, by an identity that the gate checks on four sites, enough for every N. The rest is an exact case distinction in
/// whole numbers, 129 cases (<c>simulations/mirror/n4_one_dephased_seat_gate.py</c>, needs python-flint).</para></summary>
public sealed class OneDephasedSeatClaim : Claim
{
    /// <summary>F158, whose Lemma 1's second corollary puts both ends on spans of Pauli strings and whose Lemma 3 with its
    /// theorem lets an invertible far element carry the palindrome: every carrier here is such an element.</summary>
    public PalindromeTwoEndCountClaim TwoEndCount { get; }

    /// <summary>The complement connection, whose far equations, written before Theorem 6's spanning-tree hypothesis, the
    /// section on planar fields solves on a component without an invertible spanning tree, outside that hypothesis; its
    /// Theorems 2, 4, 5 and 7 are read beside the sections, and Theorem 6's note on an invertible hop block beside the
    /// section with a planar field on d, adjacent rather than built on.</summary>
    public PalindromeComplementConnectionClaim ComplementConnection { get; }

    /// <summary>F157, the blind seat: on the triangle the dephased seat's Krylov determinant −(s − t)·e₂ vanishes
    /// exactly where the seat is blind, and under Heisenberg bonds with letter fields every palindrome without a
    /// colouring at one dephased seat sits on a blind one on up to four sites; beyond, that is a conjecture.</summary>
    public SeatCutBlindnessClaim BlindSeat { get; }

    public OneDephasedSeatClaim(
        PalindromeTwoEndCountClaim twoEndCount,
        PalindromeComplementConnectionClaim complementConnection,
        SeatCutBlindnessClaim blindSeat)
        : base("With the jump Z on one dephased seat alone, under Heisenberg bonds. On the triangle on (d, u, v) with " +
               "couplings s = J_du, t = J_dv, r = J_uv and e2 = st + sr + tr: at real nonzero couplings the common space " +
               "of carriers that serve the whole field line h(X_u + Y_v) is a line when (s - t)e2 = 0 and zero otherwise " +
               "(by hand, with an exact gate). With letter fields and at most one coupling zero, a row pairs exactly when it " +
               "is coloured, carries the u<->v swap composed with a pi rotation about an axis perpendicular to z (s = t), or " +
               "lies on e2 = 0 with no field on d and fields of equal magnitude perpendicular to z on u and v (an exact, " +
               "computer-assisted elimination with a stored certificate and an independent gate). With no field on d and " +
               "fields of any direction perpendicular to z, at most one coupling zero, it pairs exactly with parallel or " +
               "antiparallel fields (one of them zero included), at s = t with fields of equal length, at e2 = 0 with fields of equal length at any angle, and on " +
               "one further locus of three polynomial relations (both directions exact and computer-assisted). With a nonzero " +
               "planar field on d as well, it pairs exactly with the fields on u and v on the line of the field on d, at s = t " +
               "with the field on v the mirror image of the field on u in that line, and at s = 0 with the field on u " +
               "perpendicular to the field on d and the three fields summing to zero, or the same with u and v exchanged; " +
               "a far element exists exactly there and at s = t with equal fields on u and v, where off the line of the field " +
               "on d the row does not pair " +
               "(by hand, with an exact gate). With fields of any direction, a z part on d breaks every row (an odd word " +
               "of F158), and with at most one coupling zero, the field on d perpendicular to z or zero and a z part on u " +
               "or v a row pairs exactly at " +
               "s = t with the field on v the image of the field on u under a pi rotation about an axis perpendicular to z, " +
               "the axis along the field on d when d has one (by hand, with an exact gate). The dephased " +
               "seat's Krylov determinant under the signed one-magnon Laplacian is -(s - t)e2, so the swap and reciprocal " +
               "classes sit on a blind seat (F157). Beyond the triangle, with one dephased seat, Heisenberg bonds and " +
               "letter fields: a family at N = 4 pairs for every real a, g nonzero and, at a nonzero field h, with neither a " +
               "colouring nor a site symmetry fixing d, through a closed-form carrier (exact, computer-assisted); at N = 7 a " +
               "construction, a dephased centre joined to two scalene weighted triangles with different weight sets, " +
               "equivalent as spin representations carrying their Hamiltonians, " +
               "pairs with neither a colouring nor any site symmetry and with no rank drop of the Laplacian; at N = 5, for a, h nonzero, the N = 4 carrier survives no attachment of a fifth spin by " +
               "isotropic bonds as a product W4 x Q; at every N >= 5 two pairs of sites beside d give rows that pair with neither " +
               "a colouring nor a site symmetry carrying them (by hand, with an exact test). That with one dephased seat, " +
               "Heisenberg bonds and letter fields every palindrome without a colouring needs a blind " +
               "dephased seat is proven where the bonds connect d, directly or through others, with at most three sites (partly by hand, partly by an exact, " +
               "computer-assisted case distinction) and is a conjecture beyond. In the widened N = 4 family (the pair seen from 0 and 3 through its " +
               "difference only, the family's fields, J03 = 0, h, g and the two difference couplings nonzero) a far element even under the pair's swap with " +
               "a nonzero singlet block exists exactly where the pair carries a mode that vanishes at 0 and at 3. " +
               "Where a row pairs through one far element, for Pauli jumps, a mirror that " +
               "factorises over the sites, alone or followed by a site permutation, exists only where that element is a " +
               "product times a site permutation fixing the watched seat; a mirror conditioned on the bits of an " +
               "undephased site needs a letter there that H conserves, a second element of the near end, so none " +
               "arises. On the triangle, with at most one coupling zero, no field on d and nonzero planar fields on u " +
               "and v neither parallel nor antiparallel, a far element of odd height exists exactly when d is blind and " +
               "the two fields have one length; with a nonzero planar field on d added, exactly when s = t, the two fields have " +
               "one length and the field on d lies on the line of their sum. On the triangle with fields perpendicular " +
               "to z, at a seat that is not blind none of even height exists, from the bonds and the jump alone.",
               Tier.Tier1Derived,
               "docs/proofs/PROOF_ONE_DEPHASED_SEAT.md + " +
               "docs/proofs/PROOF_ONE_DEPHASED_SEAT_TWO_PAIRS.md (two pairs beside the seat, at every N >= 5) + " +
               "docs/proofs/PROOF_ONE_DEPHASED_SEAT_FOUR_SITES.md (up to four sites: coloured, or the seat blind) + " +
               "docs/ANALYTICAL_FORMULAS.md (F165, the index entry; F157, the blind seat) + " +
               "docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md (Theorem 6's far equations) + " +
               "docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md (F158, Lemma 1's second corollary, Lemma 3 and section (f5)) + " +
               "experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md (the colouring rule)")
    {
        TwoEndCount = twoEndCount ?? throw new ArgumentNullException(nameof(twoEndCount));
        ComplementConnection = complementConnection ?? throw new ArgumentNullException(nameof(complementConnection));
        BlindSeat = blindSeat ?? throw new ArgumentNullException(nameof(blindSeat));
    }

    public override string DisplayName =>
        "F165: with one dephased seat, palindromes beyond colourings and site symmetries (the one dephased seat)";

    public override string Summary =>
        "the triangle's loci exact at N = 3 on connected rows (letter fields: colourings, the swap class, the reciprocal class on e2 = 0; " +
        "planar fields with none on d: one locus more; with a planar field on d: the line of that field, the swap class " +
        "on its axis and a family with d at the end of a path; off the plane only the swap class, never with a z part " +
        "on d), the dephased seat blind on (s - t)e2 = 0; at N = 4, at N = 7 and, on two pairs beside the seat, at every N >= 5 " +
        $"palindromes carried by neither a colouring nor a site symmetry fixing the dephased seat ({Tier.Label()}); that under " +
        "Heisenberg bonds with letter fields a palindrome without a colouring needs its dephased seat blind is " +
        "proven on up to four sites and a conjecture beyond";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("a common carrier for the triangle's whole field line",
                summary: "Heisenberg triangle, jump Z0 only, field h(X1+Y2), real nonzero s=J01, t=J02, r=J12: " +
                         "the common odd commutant of the bond Hamiltonian and X1+Y2 is a line exactly when " +
                         "(s-t)(st+sr+tr)=0, including the branch intersection, and zero otherwise. Its generator " +
                         "squares to (s^2+t^2)^3 I. This classifies one invertible carrier independent of h, not " +
                         "every fixed-h palindrome. Exact symbolic gate: simulations/mirror/triangle_common_carrier_gate.py.");

            yield return new InspectableNode("the triangle's palindromic locus at N = 3",
                summary: "Same triangle and jump, a letter field of free real magnitude on every site, at most one " +
                         "coupling zero: a row pairs exactly when it is coloured (A), carries the 1<->2 swap with a pi " +
                         "rotation about an axis perpendicular to z (B, J01 = J02), or lies on e2 = J01J02 + J01J12 + J02J12 = 0 " +
                         "with no field on 0 and fields of equal magnitude perpendicular to z on 1 and 2 (C). Sufficiency from F138, the symmetry element " +
                         "and the common carrier; necessity by exact elimination over the ten word orbits in two charts, " +
                         "certificate and independent gate: simulations/n3_palindrome_covering.py and " +
                         "simulations/n3_palindrome_covering_gate.py; live: inspect --root trianglelocus.");

            yield return new InspectableNode("the triangle with planar fields",
                summary: "Same triangle and jump, no field on 0, fields f1, f2 of any direction perpendicular to z, at " +
                         "most one coupling zero: a row pairs exactly when f1 || f2 (A), J01 = J02 and |f1| = |f2| (B), " +
                         "e2 = 0 and |f1| = |f2| at any angle (C), or on R1 = J12(J01-J02)^2 - J01J02(J01+J02) = 0, " +
                         "R2 = f1.f2 + 2e2 = 0, R3 = (J01+J12)|f1|^2 + (J02+J12)|f2|^2 + 2(J01+J02+J12)(f1.f2) = 0 (E); " +
                         "with site 0 at an end only A. Both directions exact and computer-assisted: " +
                         "simulations/mirror/n3_planar_field_locus_gate.py; live: inspect --root trianglelocus --J 1,2,6 " +
                         "--fu 8,0 --fv -5,3.");

            yield return new InspectableNode("the triangle with a planar field on d",
                summary: "Same triangle and jump, at most one coupling zero, a field f0 != 0 perpendicular to z on 0 and " +
                         "fields f1, f2 perpendicular to z on 1 and 2, any size: a far element exists exactly when f1 and f2 lie " +
                         "on the line of f0 (A), when J01 = J02 and the pi rotation about f0's axis carries f1 onto f2 (B on the " +
                         "axis), when J01 = J02 and f1 = f2 (S: the singlet of 1 and 2, its element singular, the row unpaired " +
                         "off A), or when J01 = 0, f1 perpendicular to f0 and f0 + f1 + f2 = 0, or the same with 1 and 2 " +
                         "exchanged (D); the row pairs exactly in A, B on the axis and D. By hand: the field on 0 enters one " +
                         "letter equation, the hop block H01 = p + 2(J01 s1- + J02 s2-) (s1- = |1><0| on site 1; p = |f0| in the frame where f0 lies along +x) is " +
                         "invertible, and the hop space is H01 times the commutant of H01^dag H01 (the adjoint times the block), " +
                         "four-dimensional exactly when J01 J02 != 0 " +
                         "(eight at J01 = 0), read by " +
                         "strata. Gate: simulations/triangle_field_on_d_gate.py; live: inspect --root trianglelocus with --fd.");

            yield return new InspectableNode("the triangle with fields off the plane",
                summary: "Same triangle and jump, at most one coupling zero, fields of any direction. A z part on 0 breaks " +
                         "every row (Tr(H Z0) = 8 f0^z, an odd word of F158 section (f5)). With f0 perpendicular to z or zero " +
                         "and a z part q1 or q2 on 1 or 2, a row pairs exactly when J01 = J02 and the pi rotation about an axis n " +
                         "perpendicular to z carries f1 onto f2 (so q2 = -q1), with f0 on n when f0 != 0 (B off the plane), " +
                         "carried by SWAP12 (n.s)^(x)3. By hand: an invertible far element makes the diagonal blocks H_00 and " +
                         "H_11 similar, the dimers in the fields f1 +- J01 z, f2 +- J02 z, which asks J01 q1 + J02 q2 = 0, " +
                         "J02 q1 + J01 q2 = 0 where J12 != 0, and (J01 q1 - J02 q2)(|f1|^2 + J01^2 - |f2|^2 - J02^2) = 0; " +
                         "with the odd word Tr(Z0 H^3) = 16(3 J12 (J02 q1 + J01 q2) - J01^2 q1 - J02^2 q2) that leaves J01 = " +
                         "J02, q2 = -q1, |f1| = |f2| (the words Tr(Z0 H^2) and Tr(Z0 H^3) alone leave a branch, which the relation J02 q1 + J01 q2 = 0 closes, " +
                         "J12 times it being a combination of odd words, one with three jumps); with f0 != 0 and J01 = J02 the table along X0 and Y0 on the " +
                         "hop space of the section with a planar field on d gains eight rows from the z parts, which leave B off the plane with f0 on its axis " +
                         "and the singlet row (far end one line on each, zero elsewhere). " +
                         "Gate: simulations/triangle_z_part_gate.py.");

            yield return new InspectableNode("blind dephased seats, and palindromes beyond colourings and site symmetries",
                summary: "On the triangle the Krylov determinant of the dephased seat under the signed one-magnon " +
                         "Laplacian is -(s-t)e2, the common-carrier factor: s = t is a site symmetry fixing d (B), e2 = 0 a " +
                         "rank drop of the Laplacian that blinds every seat (C) (F157). At N = 4, H = e s1.s2 + " +
                         "a (s0 - s3).(s1 - s2) with fields 0, -hX1, hX2, gY3 pairs for every real a, g != 0 and every real e, h, " +
                         "near = far = 1, for h != 0 with neither a colouring nor a site symmetry fixing site 0 (exact, computer-assisted); its " +
                         "carrier, in closed form, depends on h. At N = 7 a construction (a dephased centre joined by one coupling c > 0 to all six " +
                         "sites of two scalene weighted triangles with different weight sets, equivalent as spin representations carrying their Hamiltonians, " +
                         "no bonds between them, fields " +
                         "h X on one and h Y on the other, h != 0) pairs with no rank drop and no site symmetry, the centre " +
                         "still blind. Gates: " +
                         "simulations/mirror/n4_pair_channel_family.py, simulations/seats/blind_seat_carriers_gate.py. That under Heisenberg " +
                         "bonds with letter fields a palindrome without a colouring at one dephased seat needs that seat " +
                         "blind is proven on up to four sites (the node on up to four sites) and a conjecture beyond; " +
                         "off the letters at N = 3 blindness is not necessary, a Heisenberg row pairing with the seat not blind " +
                         "(simulations/mirror/n3_offletter_locus_gate.py, PROOF_ONE_DEPHASED_SEAT's Open list; those rows, E and D, pair through far " +
                         "elements that are not of odd height, of no definite height, E's at the rows read and D's on every row of " +
                         "the family off the colouring class, by the section with a planar field on d). On the triangle with Heisenberg bonds of which at most one is zero, the jump Z " +
                         "on site 0 alone and nonzero planar fields f1, f2 on sites 1 and 2 neither parallel nor antiparallel, a " +
                         "far element of odd height (every string with an odd number of letters X or Y) exists, with no field on " +
                         "site 0, exactly when site 0 is blind and |f1| = |f2|, and with a nonzero planar field f0 on site 0 exactly when " +
                         "J01 = J02, |f1| = |f2| and f0 lies on the line of f1 + f2 (the paragraph on the sheet and blindness; gate " +
                         "simulations/blind_seat_sheet_gate.py; live: inspect --root trianglelocus --J 3,6,-2 --fu 3,4 --fv 5,0, with --fd x,y " +
                         "for a field on site 0, node 'the sheet and blindness'). In the widened N = 4 family (the pair (1, 2) seen " +
                         "from 0 and 3 through its difference only, b0 = (J01 - J02)/2 and b3 = (J13 - J23)/2, the family's " +
                         "fields, J03 = 0, h, g, b0, b3 nonzero) a far element even under the pair's swap has the sheet IIIY, " +
                         "and one with a nonzero singlet block exists exactly where the pair carries a mode that vanishes " +
                         "at 0 and at 3, b3 = -b0. At every N, with fields perpendicular to z and none on site 0, the block of a far " +
                         "element homogeneous under Z^N from one excitation to N - 1 is a multiple of X^N where site 0 is not blind " +
                         "(F157's commutant), and at N = 3 a seat that is not blind leaves none of even height and, of odd height, " +
                         "only the fields on one line (gate simulations/blind_seat_block_lemma_gate.py). At N = 4 a seat that is not " +
                         "blind leaves none of either height with the fields off one line, and with them on one line, some field " +
                         "nonzero, only class A's colouring, but on the antiparallel locus (one field zero, the other two opposite, " +
                         "the field-free site k coupled to them as site 0 is, with opposite couplings to the two), where the hop (X0 Xk + Y0 Yk) (x) |t><t| on the " +
                         "triplet state t of the other two joins it, a second element of even height, by a descent from the top component under two conditions, the cyclic " +
                         "space of the bonds, the jump and the raising field part on the vacuum being everything and no vector of " +
                         "the sectors 1 to N - 1 with site 0 excited in every term at the vacuum's energy, which a raising lemma and " +
                         "a case analysis supply there, on the antiparallel locus the case analysis naming the one subspace the " +
                         "cyclic space misses (gate " +
                         "simulations/blind_seat_descent_gate.py); at N = 5, at a seat that is not blind, the second condition fails exactly at a double singlet " +
                         "(site 0's couplings equal within two pairs, the couplings across the pairs balanced) tuned to the vacuum's " +
                         "energy, and on a double singlet with the fields equal within the pairs X0 or Y0 times the projector onto " +
                         "the two pairs' singlets is a far element, also with the fields off one line, the first condition failing there " +
                         "(gate simulations/blind_seat_double_singlet_gate.py); whether any other far element homogeneous under Z^5 exists at N = 5 at a seat that is not blind with the fields off one line is open; live: inspect --root flipblock " +
                         "--N 4 --bonds 0-1:1,0-2:2,0-3:-1,1-2:3,2-3:1 --fields '1:3,4;2:5,0'; E pairs at a seat that is not " +
                         "blind through an element of no definite height).");

            yield return new InspectableNode("two pairs beside the seat, at every N >= 5",
                summary: "Sites 1, 2 and 3, 4 are two pairs; G is every other site, d = 0 among them. H = H_G + sum over g in G of " +
                         "c_g s_g.(S12 + S34) + J12 s1.s2 + J34 s3.s4 + q S12.S34 + h(n.S12 + m.S34), H_G any Heisenberg bonds in G, " +
                         "S12 = s1 + s2, S34 = s3 + s4, n and m unit vectors perpendicular to z, jumps Z on sites of G. H meets each pair " +
                         "only through its total spin, so it conserves whether a pair is a triplet or a singlet, the singlet feels " +
                         "neither field nor neighbours, and the bond inside a pair is a number, 1 or -3 times its strength. In each of " +
                         "the four cases a half-turn of every spin about an axis perpendicular to z keeps H and reverses every Z_g: " +
                         "about k, which exchanges n and m, together with the exchange of the pairs, on two triplets; about n or m " +
                         "where one pair is a triplet; about any such axis on two singlets. Put together with the projectors P, P' onto the " +
                         "triplets and Q, Q' onto the singlets, W = P P' SWAP R_k + P Q' R_n + Q P' R_m + Q Q' R_k is Hermitian with " +
                         "W^2 = 1, and no strength stands in it. With h != 0, n and m not on one line, J12 != J34 and d joined to the " +
                         "pairs, no invertible product of one-site operators, alone or followed by a site permutation, commutes with H and " +
                         "anticommutes with Z_d; the swaps inside the pairs keep H and turn nothing over; five sites joined each to each at one strength " +
                         "but for the bond (3, 4) are such a row. Every seat of G is blind " +
                         "(F157) through those swaps. Exact in integers: Two_Pairs_* in compute/MirrorWorld.Tests/EndCountTests.cs " +
                         "(N = 5 and 6 with X and Y, N = 5 with X and a direction between the letters; each part of H alone; controls that fail). Proof: " +
                         "docs/proofs/PROOF_ONE_DEPHASED_SEAT_TWO_PAIRS.md.");

            yield return new InspectableNode("up to four sites: coloured, or the seat blind",
                summary: "Heisenberg bonds of any real strength, at most one field along X, Y or Z on every site, jump Z on site 0 " +
                         "alone, at most four sites connected with site 0 by the bonds, itself among them. If the row pairs, then on these " +
                         "sites all fields lie along one letter, X or Y, or site 0 is blind there (F157: det(e0, L e0, ..., L^(n-1) e0) = 0, L " +
                         "the Laplacian of their bonds); so at a seat that is not blind a row pairs exactly when it is coloured there. On a " +
                         "palindromic row every trace of a product of H's and Z0's with an odd number of Z0's vanishes (F158 section (f5)). " +
                         "So on a palindromic row with no field on site 0 or one along X, at every N, sum J0j zj = sum J0j^2 zj = 0 for the fields zj along " +
                         "Z (by hand); and on a palindromic row with a field x0 != 0 along X on site 0, at every N, both sum J0j^2 yj = 0 (by hand) and " +
                         "sum J0j^4 yj = 0 (by an identity the gate checks on four sites, which decide it for every N) for the fields yj along Y. " +
                         "The rest is an exact case distinction over the traces as polynomials with whole coefficients, 129 cases. " +
                         "Gate: simulations/mirror/n4_one_dephased_seat_gate.py (needs python-flint). On two chains these traces all vanish " +
                         "up to ten factors H, which the gate reads one by one, and the rows do not pair, which " +
                         "Two_Chains_Short_Words_Miss in compute/MirrorWorld.Tests/EndCountTests.cs counts. Proof: " +
                         "docs/proofs/PROOF_ONE_DEPHASED_SEAT_FOUR_SITES.md.");

            yield return new InspectableNode("the carriers' locality",
                summary: "Where a row pairs through one far element W, for Pauli jumps, a mirror that factorises over " +
                         "the sites, alone or followed by a site permutation, sends the identity to W, so it exists only " +
                         "where W is a product times a site permutation fixing the watched seat, and then W has rank one " +
                         "across that seat and the rest. A mirror conditioned on the bits of an undephased site needs a " +
                         "letter there that H conserves, a second element of the near end, so where near = 1 none arises. " +
                         "Read at the rows the proof names (C, D, E and the N = 4 family have rank 2 at the watched seat, " +
                         "so neither kind of mirror carries them); live: the operator Schmidt ranks of W across the three " +
                         "cuts at inspect --root trianglelocus. The same lemma in rank form, for a thermal steady state, is " +
                         "MirrorLocalityBoundClaim's (finding 1 of experiments/mirror/THE_CUBE_SITE_BY_SITE.md), adjacent, not a parent.");

            yield return new InspectableNode("scope, and what would falsify it",
                summary: "The triangle's loci need Heisenberg bonds with at most one coupling zero and the jump Z on d " +
                         "alone, letter fields for the first, no field on d and fields perpendicular to z for the second, " +
                         "and every field perpendicular to z with a nonzero one on d for the third; for the first two a counterexample " +
                         "is a row of the setting that pairs outside the classes or a row of a class that does not pair, for the " +
                         "third a row with a far element outside A, B on the axis, S, D and D', a row of A, B on the axis, D or D' " +
                         "that does not pair, a row of S off the line of the field on d that pairs, or a row of any of them " +
                         "without a far element. Off the plane (a z part on u or v, the field on d perpendicular to z or zero) " +
                         "a counterexample is a row outside B off the plane that pairs, a row of it that does not, or, with a " +
                         "field on d and s = t, a far element outside B off the plane and the singlet row, or a singlet row " +
                         "without one. The N = 4 proposition falls to a real row of the family with a, g != 0 that " +
                         "does not pair; the two pairs to a row of their setting that does not pair, or to a product of one-site " +
                         "operators, alone or followed by a site permutation, that carries one where the conditions named in the node on the two pairs hold; the theorem on up to four sites, and beyond them the conjecture, to a palindrome under Heisenberg bonds with letter fields and one " +
                         "dephased seat, without a colouring, whose dephased seat is not blind. The carriers' locality needs " +
                         "Pauli jumps and a row that pairs through one far element; the sheet and blindness, at most one " +
                         "coupling zero, nonzero fields on u and v perpendicular to z, neither parallel nor antiparallel, and " +
                         "no field on d or a planar one; the block from one excitation to N - 1 falls to a far element homogeneous " +
                         "under Z^N whose block is not a multiple of X^N at a seat that is not blind, and at N = 3 to such an " +
                         "element at a seat that is not blind of even height (a planar field on d allowed), or of odd height with the " +
                         "fields not on one line, and at N = 4 to such an element at a seat that is not blind with the fields not on " +
                         "one line, or on one line with some field nonzero one of odd height, a second one off the antiparallel " +
                         "locus or a third on it, and at every N, at a " +
                         "seat that is not blind where the descent's two conditions hold, to such an element with the fields off " +
                         "one line or, on one line, one that is not a multiple of class A's colouring; at N = 5, at a seat that is not blind, " +
                         "the double singlet falls to a d-unexcited eigenvector of H_b with two excitations off the double singlet, a " +
                         "double singlet without one or with two independent ones, a vector with site 0 excited at the vacuum's energy " +
                         "among three excitations off a double singlet tuned to it, or such a double singlet without one, and at any " +
                         "double singlet with the fields equal within the pairs to X0 or Y0 times the projector onto the pairs' singlets " +
                         "failing to commute with H; " +
                         "the widened N = 4 rule (h, g, b0, b3 nonzero) falls to a far element even " +
                         "under the pair's swap with a nonzero singlet block at b3 != -b0. " +
                         "Other bonds at N = 3, whether the N = 4 family with a fifth spin attached can pair with neither a colouring nor " +
                         "a site symmetry carrying it, and " +
                         "every N beyond, outside the rows named here, are open (the proof's Open list).");
        }
    }
}
