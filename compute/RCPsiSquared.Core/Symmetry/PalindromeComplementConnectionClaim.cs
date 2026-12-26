using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>With every site dephased, the palindrome is a flat connection
/// (<c>docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md</c>). With exactly one single-site Pauli jump
/// on every site and H a real combination of Pauli strings, turn each jump to Z by a proper rotation of its
/// site's letters; then F158's near end is the diagonal matrices commuting with H and its far end is
/// X^⊗N times the diagonals D with
///
/// <code>
///     H_x̄ȳ · d_y = d_x · H_xy     for all bitstrings x, y     (x̄ the bitwise complement)
/// </code>
///
/// <para><b>Theorem 2.</b> dim ker L is the number of components of the hopping graph Γ_H (an edge x–y
/// where H_xy ≠ 0), dim ker(L + 2σ) the number of GOOD components of Γ = Γ_H joined with its image under
/// x ↦ x̄ (equal moduli on every edge, H_xx = H_x̄x̄, trivial holonomy of d_y/d_x = H_xy/H_x̄ȳ), and the
/// palindrome holds exactly when every component of Γ is good. Colourings are the flat sections that are
/// characters.</para>
///
/// <para><b>Theorem 1.</b> Hopping bonds J(XX + YY), every J ≠ 0, with any complement-invariant diagonal
/// part (Heisenberg, XXZ, XY), on a connected graph, Z on every site, letter fields of any magnitudes:
/// the palindrome holds exactly when no field lies along Z and the fields do not use both X and Y.</para>
///
/// <para><b>Theorem 8.</b> Hopping bonds J(XX + YY) + D(XY − YX) on any graph, a complement-invariant diagonal part,
/// one-site fields of any direction, Z on every site: the palindrome holds exactly when no field has a Z part and every
/// cycle of H's block on the states with at most one excitation has a real product of entries, the latter saying that one
/// rotation about Z per site makes the hopping and field terms real (<see cref="PlanarHoppingPalindrome"/>); without fields,
/// pure DM pairs exactly on bipartite graphs.
/// Live battery: <c>inspect --root planarhopping</c>.</para>
///
/// <para><b>Theorem 3.</b> Heisenberg bonds, every J ≠ 0, on a connected graph, every site dephased along
/// one letter with at least two letters among the axes, fields of any direction: the near end is
/// one-dimensional, and the palindrome holds exactly when two axes occur and every field lies along the
/// third letter c, carried by c^⊗N alone; on every broken row the far end is zero. Theorems 1, 3 and 5 are
/// three classes in which F138's converse holds exactly, at every N.</para>
///
/// <para><b>Theorem 4.</b> At least one site dephased, every dephased site with one single-site Pauli jump,
/// and every undephased site keeping a letter H conserves: turned to Z, H is block
/// diagonal in their bits, H = ⊕_σ H_σ, and near = Σ_{σ,τ} hom(H_τ, H_σ), far = Σ_{σ,τ} hom(H_τ, H̄_σ),
/// each hom(A, B) = dim{g : B_xy·g_y = g_x·A_xy} a count of good components.</para>
///
/// <para><b>Theorem 5.</b> Heisenberg bonds, every J ≠ 0, on a connected graph, letter fields, exactly one undephased site:
/// the palindrome holds exactly when a colouring exists, F138's converse a third time; with two undephased
/// sites it fails (F138 (b), the SWAP rows).</para>
///
/// <para><b>Theorem 6.</b> Undephased sites that keep no letter, wherever each component has a spanning tree of
/// invertible blocks H_xy of H over the dephased bits (for H and for its complement image, on the same support):
/// the connection is a local system; transported along a spanning tree to one base point per component, both ends are the commutant and
/// the intertwiners of finitely many generators of size 2^|F|, and the palindrome holds exactly when the
/// generator tuples of H and of its complement image are simultaneously similar, decided by traces of words,
/// of length at most 3 with one undephased site.</para>
///
/// <para><b>Theorem 7.</b> H conserving a nonconstant diagonal charge Q = Σ w_l Z_l of the frame, dephased and
/// undephased bits mixed or not (the total magnetization of XXZ bonds with Z jumps and Z fields): both ends are sums over pairs
/// of charge sectors, near = Σ dim Hom(ρ_q', ρ_q), far = Σ dim Hom(ρ_q', ρ̄_q), a count of good components where
/// every sector space is at most one-dimensional; Theorem 4 is a charge on the undephased sites alone whose weights separate their bitstrings.</para>
///
/// <para>The jump on one seat alone, the triangle's carriers and loci and the blind dephased seats, is
/// <see cref="OneDephasedSeatClaim"/>'s (<c>docs/proofs/PROOF_ONE_DEPHASED_SEAT.md</c>), a child of this claim.</para>
///
/// <para>Gate: <c>compute/MirrorWorld/EndCount.cs</c>'s <c>ComplementConnection</c> (Theorems 1 to 3) and
/// <c>SectorConnection</c> (Theorem 4) are held against exact end-count verdicts and certified counts;
/// <c>LocalSystem</c> (Theorem 6) and <c>ChargeSectors</c> (Theorem 7) compare modular upper counts.
/// These gates live in <c>compute/MirrorWorld.Tests/EndCountTests.cs</c>; Theorem 5 compares the exact verdict directly. Live lab: <c>inspect --root complement</c>
/// (<c>ComplementConnectionWitness</c>), which shares no code with the gate, reads Theorems 2 and 4 on its own
/// graph (with <c>--bonds ZZ</c> for undephased sites that keep a letter), prints Theorem 1's, 3's or 5's rule
/// beside the reading, and reads <c>twoendstrings</c> beside itself. The exact routine is
/// <see cref="ComplementConnectionGraph"/>, which <c>PalindromeSoftCertifier.DecideAtN</c> uses too, deciding
/// any real template set under Z dephasing at one N where the N-free strategies leave a row undetermined.</para></summary>
public sealed class PalindromeComplementConnectionClaim : Claim
{
    /// <summary>The typed parent: this claim is F158 read where every jump is a single-site letter, turned to
    /// Z: both ends become problems on the bitstrings of the dephased sites, scalar where every site is
    /// dephased or every undephased site keeps a letter.</summary>
    public PalindromeTwoEndCountClaim TwoEndCount { get; }

    /// <summary>Theorem 3's rule for Heisenberg bonds on a connected graph, every site dephased along
    /// mixed axes (at least two distinct letters among <paramref name="axes"/>): the palindrome holds
    /// exactly when two axes occur and every field letter is the third. Field letters are given as a
    /// set; a field of general direction enters as the letters of its nonzero components.</summary>
    public static bool MixedAxesPalindrome(IEnumerable<char> axes, IEnumerable<char> fieldLetters)
    {
        var a = axes.Select(char.ToUpperInvariant).Distinct().ToList();
        if (a.Count < 2 || a.Any(c => c is not ('X' or 'Y' or 'Z')))
            throw new ArgumentException("Theorem 3 needs at least two distinct axes among X, Y, Z.", nameof(axes));
        var free = "XYZ".Where(c => !a.Contains(c)).ToList();
        return free.Count == 1 && fieldLetters.Select(char.ToUpperInvariant).All(f => f == free[0]);
    }

    /// <summary>Theorem 5's rule for Heisenberg bonds on a connected graph with exactly one undephased site
    /// and letter fields: the palindrome holds exactly when some letter p is the axis of no dephased site
    /// and every field letter, the undephased site's included, is p. With every site dephased under one
    /// common axis it is Theorem 1's rule, and under mixed axes Theorem 3's.</summary>
    public static bool OneUndephasedSitePalindrome(IEnumerable<char> axes, IEnumerable<char> fieldLetters)
    {
        var a = axes.Select(char.ToUpperInvariant).Distinct().ToList();
        if (a.Count == 0 || a.Any(c => c is not ('X' or 'Y' or 'Z')))
            throw new ArgumentException("Theorem 5 needs at least one dephased site with a letter axis.", nameof(axes));
        var f = fieldLetters.Select(char.ToUpperInvariant).Distinct().ToList();
        return "XYZ".Any(p => !a.Contains(p) && f.All(l => l == p));
    }

    /// <summary>The readings <see cref="PlanarHoppingPalindrome"/> can be asked for: the rule itself, and three that must
    /// fail, for the battery's controls.</summary>
    public enum PlanarHoppingReading { Rule, FieldsIgnored, TwistsIgnored, FieldsConjugated }

    /// <summary>Theorem 8's rule: hopping bonds J(X_iX_j + Y_iY_j) + D(X_iY_j − Y_iX_j) on any graph (bonds with
    /// J = D = 0 carry nothing, repeated bonds add, (j, i) is the same bond read backwards), a diagonal part unchanged under
    /// flipping every bit (left out here: it does not enter), one-site fields a·X + b·Y + c·Z (repeated sites add), every
    /// site dephased along Z at a strictly positive rate. The palindrome holds exactly when every site's Z part sums to zero
    /// and every cycle of the block K of H on the states with at most one excitation has a real product of entries:
    /// K_(e_i, e_j) = 2(J − iD) on a bond (i, j), K_(∅, e_l) = a − ib on a field. Read on a spanning forest of K's graph,
    /// every chord's cycle checked exactly in Gaussian integers (a chord's cycles generate every cycle, and a product of
    /// real cycle products is real). The other <see cref="PlanarHoppingReading"/>s are controls that must fail: the fields
    /// left out of K, the D parts left out, or the fields' entries a + ib in place of a − ib.</summary>
    public static bool PlanarHoppingPalindrome(int n, IReadOnlyList<(int I, int J, long Hop, long Dm)> bonds,
        IReadOnlyList<(int Site, long X, long Y, long Z)> fields, PlanarHoppingReading reading = PlanarHoppingReading.Rule)
    {
        if (n < 1) throw new ArgumentOutOfRangeException(nameof(n), n, "at least one site");
        foreach (var (i, j, _, _) in bonds)
            if (i == j || i < 0 || j < 0 || i >= n || j >= n) throw new ArgumentException($"bond ({i}, {j}) on {n} sites");
        foreach (var f in fields)
            if (f.Site < 0 || f.Site >= n) throw new ArgumentException($"field on site {f.Site} of {n}");
        if (fields.GroupBy(f => f.Site).Any(g => g.Aggregate(BigInteger.Zero, (s, f) => s + f.Z) != 0)) return false;
        int vacuum = n;
        var entry = new Dictionary<(int, int), GaussianInteger>();
        void Add(int u, int v, GaussianInteger k)
        {
            entry[(u, v)] = entry.GetValueOrDefault((u, v)) + k;
            entry[(v, u)] = entry.GetValueOrDefault((v, u)) + new GaussianInteger(k.Re, -k.Im);
        }
        foreach (var (i, j, hop, dm) in bonds)
            Add(i, j, new GaussianInteger(2 * (BigInteger)hop, reading == PlanarHoppingReading.TwistsIgnored ? BigInteger.Zero : -2 * (BigInteger)dm));
        if (reading != PlanarHoppingReading.FieldsIgnored)
            foreach (var (site, x, y, _) in fields)
                Add(vacuum, site, new GaussianInteger(x, reading == PlanarHoppingReading.FieldsConjugated ? (BigInteger)y : -(BigInteger)y));
        var adjacent = new Dictionary<int, List<int>>();
        foreach (var ((u, v), k) in entry)
            if (k != GaussianInteger.Zero) { if (!adjacent.TryGetValue(u, out var list)) adjacent[u] = list = new List<int>(); list.Add(v); }
        // potentials: the product of K's entries along the forest from each root
        var potential = new Dictionary<int, GaussianInteger>();
        foreach (int root in adjacent.Keys.OrderBy(v => v))
        {
            if (potential.ContainsKey(root)) continue;
            potential[root] = GaussianInteger.One;
            var stack = new Stack<int>(new[] { root });
            while (stack.Count > 0)
            {
                int u = stack.Pop();
                foreach (int v in adjacent[u])
                    if (!potential.ContainsKey(v)) { potential[v] = potential[u] * entry[(u, v)]; stack.Push(v); }
            }
        }
        foreach (var ((u, v), k) in entry)
        {
            if (k == GaussianInteger.Zero || u > v) continue;
            var pv = potential[v];
            if ((potential[u] * k * new GaussianInteger(pv.Re, -pv.Im)).Im != 0) return false;   // a tree edge gives |p_v|², real
        }
        return true;
    }

    public PalindromeComplementConnectionClaim(PalindromeTwoEndCountClaim twoEndCount)
        : base("With every site dephased the palindrome is a flat connection: with one single-site Pauli jump on " +
               "every site, turned to Z, the far end of F158 is X^N times the flat sections of d_y/d_x = " +
               "H_xy/H_x̄ȳ on the hopping graph over bitstrings; near count = components of the hopping graph, " +
               "far count = good components of its union with the complement image, palindrome iff every " +
               "component is good (Theorem 2). Corollaries, two of three classes where F138's converse holds exactly, at every N: " +
               "hopping bonds J(XX + YY), every J nonzero, with a complement-invariant diagonal part, under uniform Z with letter " +
               "fields, palindrome iff no Z field and not both X and Y " +
               "(Theorem 1); Heisenberg bonds, every J nonzero, under mixed axes with fields of any direction, near end " +
               "one-dimensional, palindrome iff two axes occur and every field lies along the third letter " +
               "(Theorem 3). Both need a connected graph. Hopping bonds with Dzyaloshinskii-Moriya parts D(XY − YX) on any graph, " +
               "connected or not, a complement-invariant diagonal part, fields of any direction, Z on every site: palindrome iff no " +
               "site's Z part is nonzero and every cycle of H's block on at most one excitation has a real product of entries, the " +
               "latter saying that one turn about Z per site makes the hopping and field terms real (Theorem 8). With the dephased sites (at least one) each under one single-site " +
               "Pauli jump and every undephased site keeping a letter H conserves: H splits into " +
               "sectors of their bits, near = sum over sector pairs of hom(H_tau, H_sigma), far = the same against the complement " +
               "image, each hom a count of good components (Theorem 4). Heisenberg bonds, every J nonzero, on a connected graph " +
               "with exactly one " +
               "undephased site and letter fields: palindrome iff a colouring exists (Theorem 5); with two it fails (F138 (b)). " +
               "Undephased sites of any kind, wherever each component has a spanning tree of invertible blocks of H " +
               "and of its complement image over the dephased bits: the palindrome holds exactly when on every component the " +
               "supports agree and the tuples of transported generators of size 2^|F| of H and of its complement image are " +
               "simultaneously similar, decided by traces of words (Theorem 6). H conserving a " +
               "nonconstant diagonal charge of the frame: both ends are sums over pairs of charge sectors, a count of good " +
               "components where every sector space is at most one-dimensional (Theorem 7).",
               Tier.Tier1Derived,
               "docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md (Theorems 1-8) + " +
               "docs/ANALYTICAL_FORMULAS.md (F165, the index entry) + " +
               "docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md (F158, section (f10)) + " +
               "docs/ANALYTICAL_FORMULAS.md (F138, whose converse holds at every N in the classes of Theorems 1, 3 and 5) + " +
               "experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md (the colouring rule and the frame theorem)")
    {
        TwoEndCount = twoEndCount ?? throw new ArgumentNullException(nameof(twoEndCount));
    }

    public override string DisplayName =>
        "F165: with every site dephased, the palindrome is a flat connection (the complement connection)";

    public override string Summary =>
        "near = components of the hopping graph, far = its good components joined with the complement image; " +
        "F138's converse exact under one axis with hopping bonds (Theorem 1), under mixed axes with Heisenberg bonds (Theorem 3) " +
        "and with one undephased site " +
        $"under Heisenberg bonds (Theorem 5); undephased sites that keep a letter split into sectors (Theorem 4) ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("why every site dephased makes the ends diagonal",
                summary: "F158's second corollary to Lemma 1 puts the near end on the strings commuting with every " +
                         "jump and the far end on those anticommuting. With a Z on every site the first are the Z " +
                         "strings, which span the diagonal matrices, and the second are X^N times them. So both " +
                         "ends are equations on functions over the 2^N bitstrings: constancy along the edges of " +
                         "the hopping graph at the near end, the complement connection at the far end.");

            yield return new InspectableNode("Theorem 8, hopping with phases and planar fields",
                summary: "Every edge of the hopping graph is a hop or a field flip, present at x exactly when at its complement, and its " +
                         "ratio is k/k̄ for an entry k of H's block K on the empty string and the N one-excitation strings: K = 2(J − iD) " +
                         "on a bond, a − ib on a field. A gauge of phases making K real gives the flat section d_x = product of u_l² over " +
                         "the set bits, a carrier that is a product of one-site letters in the XY plane; a cycle of the graph walked by one " +
                         "excitation, and a field set, carried along a path and unset, are closed walks of holonomy P/P̄. Without fields, " +
                         "pure DM pairs on bipartite graphs only and the uniform twisted ring where N·arctan(D/J) is a multiple of π; " +
                         "live: inspect --root planarhopping.");

            yield return new InspectableNode("Lemma A, and why mixed axes leave one near element",
                summary: "Under mixed axes the turn to Z makes a bond between sites of different axes flip both " +
                         "bits on every basis state (its third-letter term alone) and flip single bits somewhere; " +
                         "same-axis bonds swap bits. Swaps and pair flips connect each popcount-parity class " +
                         "(a leaf induction over the clusters of same-axis bonds), a single flip joins the two, " +
                         "and the hopping graph is connected: dim ker L = 1, so dim ker(L + 2σ) is at most 1.");

            yield return new InspectableNode("from a flat section to a colouring (Theorem 3)",
                summary: "Pair flips and swaps make the section a character times one constant per parity; a " +
                         "single flip seen from both parities makes the constant a sign (at N = 2 the constant " +
                         "d_x·d_x̄ does it, and on the three-axis triangle the pair flips close a cycle of " +
                         "holonomy −1, the sign X^⊗3 gives A_1·A_2·A_3). A character is one lit string commuting " +
                         "with H, a colouring, and a colouring of a connected Heisenberg graph is c^⊗N with c no " +
                         "axis and every field along c.");

            yield return new InspectableNode("undephased sites that keep a letter (Theorem 4)",
                summary: "When every undephased site keeps a letter that H conserves, turning those letters to Z makes H " +
                         "block diagonal in their bits, H = sum over sectors of H_sigma. Both ends split into scalar " +
                         "problems read between two sectors: near = sum of hom(H_tau, H_sigma), far = sum of " +
                         "hom(H_tau, bar H_sigma), each hom the good components of the graph of the two blocks. The " +
                         "cross-sector terms are what an undephased site adds. A Heisenberg or XX + YY bond touching the " +
                         "site keeps no letter, and there the connection is matrix valued: Theorem 6 reads it where a " +
                         "spanning tree carries invertible blocks. Gate: " +
                         "EndCount.SectorConnection in MirrorWorld; live: inspect --root complement --bonds ZZ with " +
                         "undephased sites, which prints the cross-sector part apart.");

            yield return new InspectableNode("scope, and the counterexamples at its edges",
                summary: "Theorems 1 to 3: every site dephased by one single-site Pauli jump. Theorem 4: undephased " +
                         "sites where each keeps a letter H conserves; Theorem 5: one undephased site under Heisenberg bonds with " +
                         "letter fields, where no letter is kept; Theorem 6: any undephased sites, wherever every component has " +
                         "a spanning tree whose blocks of H and of its complement image are invertible. A component without " +
                         "such a tree lies outside Theorem 6; Theorem 7 counts every row whose conserved diagonal charge has " +
                         "sectors of dimension at most one, and only splits the others. Theorems 1, 3 and 5 need a connected graph: two " +
                         "disjoint Heisenberg bonds with axes X, Y and Y, Z and fields along each bond's third " +
                         "letter use three axes and pair, by ZZXX. Theorem 3 needs isotropic bonds; XXZ and XY " +
                         "under mixed axes are outside it.");

            yield return new InspectableNode("live lab (the witness)",
                summary: "ComplementConnectionWitness turns the jumps (and the letters undephased sites keep) on " +
                         "PauliMask, walks the 2^N bitstrings over the Gaussian integers, counts the hopping and good " +
                         "components (Theorem 2) or the sector sums of hom counts (Theorem 4), prints Theorem 1's, 3's " +
                         "or 5's rule beside the verdict (Theorem 5's beside the string route, since no graph reads a " +
                         "site that keeps no letter), and reads twoendstrings on the same row: inspect --root complement.");
        }
    }
}
