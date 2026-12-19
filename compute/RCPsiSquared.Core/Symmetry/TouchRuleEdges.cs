using RCPsiSquared.Core.Numerics;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>The triangle's edges on the seventh trace's time circle (docs/proofs/PROOF_TOUCH_RULE_EDGES.md, its §2): the
/// typed values the page reads. In the part s_l·δ_k of the seventh centred trace a bond walked there and back beside the
/// triangle's loop (l, k, j) splits its terms by the hops on each side, one against four (the transport proof's g₁ against
/// g₄) or two against three (g₂ against g₃), and each class gives the transport proof's §5 fraction; 120 times the sum of a bond's
/// two fractions is its weight in Theorem B (docs/proofs/PROOF_TRANSPORT_FORMULA_LOSS_AND_GAIN.md). On the edge l–k with one hop
/// against four, the terms whose lone hop is the bond's own k → l are the word with φ₂ (−4 in the weight) and the others are
/// the detour with the bond walked there and back, with φ₁; their excess over the touch count, +2 in the weight, is 120 times 1/8
/// times the integral over y of the two ends' joint term (x − y)²·(1 + 2xy)/3. Polynomials in the two arcs x and y of the transport proof's circle at τ = 1 (x + y = 1) are
/// keyed by the exponents (of x, of y). The live reading is <c>TouchRuleEdgesWitness</c> in the Diagnostics project
/// (<c>inspect --root touchedges</c>).</summary>
public static class TouchRuleEdges
{
    /// <summary>One hop on one side against four on the other, or two against three.</summary>
    public enum Split { OneAgainstFour, TwoAgainstThree }

    /// <summary>Where the bond walked there and back stands against the triangle (l, k, j), the pair l, k being the sites
    /// of the height and the arrow.</summary>
    public enum Place { OffTheTriangle, HangingAtLOrK, HangingAtJ, EdgeThroughJ, EdgeLk }

    /// <summary>φ₁ = (x⁴ + y⁴)/6 + (x³y + xy³)/2, the transport proof's §5: the detour with the bond l–k walked there and
    /// back, and the chance that both ends of the edge alternate.</summary>
    public static IReadOnlyDictionary<(int X, int Y), BigRational> Phi1 { get; } = new Dictionary<(int, int), BigRational>
    {
        [(4, 0)] = new(1, 6), [(0, 4)] = new(1, 6), [(3, 1)] = new(1, 2), [(1, 3)] = new(1, 2),
    };

    /// <summary>φ₂ = (x⁴ + y⁴)/12 + (x³y + xy³)/6 + x²y²/2, the transport proof's §5: the word with the direct hop twice
    /// and the triangle's other two edges walked back.</summary>
    public static IReadOnlyDictionary<(int X, int Y), BigRational> Phi2 { get; } = new Dictionary<(int, int), BigRational>
    {
        [(4, 0)] = new(1, 12), [(0, 4)] = new(1, 12), [(3, 1)] = new(1, 6), [(1, 3)] = new(1, 6), [(2, 2)] = new(1, 2),
    };

    /// <summary>The fraction of the class, the transport proof's §5 summed as in the paragraph below its table: one hop
    /// against four 1/8, 1/12, 1/12, 1/24, 1/40; two against three 1/8, 1/12, 1/8, 1/12, 1/24.</summary>
    public static BigRational Fraction(Split split, Place place) => (split, place) switch
    {
        (Split.OneAgainstFour, Place.OffTheTriangle) => new(1, 8),
        (Split.OneAgainstFour, Place.HangingAtLOrK) => new(1, 12),
        (Split.OneAgainstFour, Place.HangingAtJ) => new(1, 12),
        (Split.OneAgainstFour, Place.EdgeThroughJ) => new(1, 24),
        (Split.OneAgainstFour, Place.EdgeLk) => new(1, 40),
        (Split.TwoAgainstThree, Place.OffTheTriangle) => new(1, 8),
        (Split.TwoAgainstThree, Place.HangingAtLOrK) => new(1, 12),
        (Split.TwoAgainstThree, Place.HangingAtJ) => new(1, 8),
        (Split.TwoAgainstThree, Place.EdgeThroughJ) => new(1, 12),
        (Split.TwoAgainstThree, Place.EdgeLk) => new(1, 24),
        _ => throw new ArgumentOutOfRangeException(nameof(place)),
    };

    /// <summary>Theorem B's weight of |t_e|² for the bond: 30, 20, 25, 15, 8, 120 times the sum of its two fractions.</summary>
    public static int Weight(Place place) => place switch
    {
        Place.OffTheTriangle => 30,
        Place.HangingAtLOrK => 20,
        Place.HangingAtJ => 25,
        Place.EdgeThroughJ => 15,
        Place.EdgeLk => 8,
        _ => throw new ArgumentOutOfRangeException(nameof(place)),
    };

    /// <summary>The touch count of a class: the bond off the triangle's fraction less one decrement per end on the
    /// side's walk, the decrement being that fraction times 1/3 (the chance an end's four σ^± fail to alternate, less the
    /// chance they do, ⟨θ⟩ = 1/3).</summary>
    public static BigRational TouchCount(int endsOnTheWalk) => new BigRational(1, 8) * (1 - new BigRational(endsOnTheWalk, 3));

    /// <summary>The two ends' joint term ⟨θ_l·θ_k⟩ on the edge l–k with one hop against four, in the terms with φ₁:
    /// (x − y)²·(1 + 2xy)/3 at y, x = 1 − y.</summary>
    public static BigRational JointLkOneAgainstFour(BigRational y)
    {
        var x = 1 - y;
        return (x - y) * (x - y) * (1 + 2 * x * y) / 3;
    }

    /// <summary>The word with φ₂ on the edge l–k with one hop against four, in Theorem B's weight: −4, against the class's
    /// touch count 5 (120 times 1/24; the bond's two classes count 10).</summary>
    public const int WordPhi2InTheWeight = -4;

    /// <summary>The joint term of the two ends in the terms of the detour with the bond, on the edge l–k with one hop against
    /// four, in Theorem B's weight: +2, 120 times 1/8 times the integral of <see cref="JointLkOneAgainstFour"/>; with the
    /// word with φ₂ the class reads 5 − 4 + 2 = 3, 120 times 1/40.</summary>
    public const int JointTermInTheWeight = 2;
}
