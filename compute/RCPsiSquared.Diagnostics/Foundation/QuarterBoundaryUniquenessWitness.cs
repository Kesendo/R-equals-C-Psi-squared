using System.Globalization;
using System.Linq;
using RCPsiSquared.Core.Inspection;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The live witness for the UNIQUENESS_PROOF argument (2026-07-02): CΨ = ¼ is the only
/// fold of R = C(Ψ + R)², and in the coordinate CΨ, α = 2 is the only order of the assumed family
/// R = C(Ψ + R)^α whose fold does not depend on Ψ. The value ¼ is already typed
/// (QuarterAsBilinearMaxvalClaim, PolynomialDiscriminantAnchorClaim); this witness recomputes the two
/// arguments (typed as <see cref="RCPsiSquared.Core.Symmetry.QuarterBoundaryUniquenessClaim"/>).
///
/// <para>Argument 1 (Step 6). At the fold, f(R) = R and f′(R) = 1 give R* = Ψ/(α−1) and the coefficient
/// C*. Every order α &gt; 1 has a fixed threshold in its own product, C*·Ψ^(α−1) = (α−1)^(α−1) / α^α. In the
/// product CΨ the same fold reads CΨ*_α = (α−1)^(α−1) / (α^α · Ψ^(α−2)), and there the Ψ^(α−2) factor
/// drops out at α = 2 alone, where the value is exactly ¼. The witness sweeps α and reads the fold at two
/// distinct states Ψ in both products: the spread in CΨ is 0 only at α = 2, the spread in the order's own
/// product is 0 at every α.</para>
///
/// <para>Argument 2 (the discriminant boundary, Steps 1-3). Expanding R = C(Ψ + R)² gives
/// C·R² + (2CΨ − 1)·R + CΨ² = 0, whose discriminant is D = (2CΨ − 1)² − 4C²Ψ² = 1 − 4CΨ. So D = 0
/// (the fold tangency) iff CΨ = ¼; D &gt; 0 (two real fixed points) iff CΨ &lt; ¼; D &lt; 0 (none) iff
/// CΨ &gt; ¼. The witness takes D from the three coefficients and counts the real fixed points: 2, 1 and 0
/// below, at and above ¼.</para>
///
/// <para>Both cruxes are elementary arithmetic (no matrices), so the witness is exact and instant.
/// Anchors: <c>docs/proofs/UNIQUENESS_PROOF.md</c> + <c>simulations/foundations/review2_A3_renyi.py</c>.</para></summary>
public sealed class QuarterBoundaryUniquenessWitness : IInspectable
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    /// <summary>The fold of R = C(Ψ + R)²: CΨ = 1/4.</summary>
    public const double QuarterBoundary = 0.25;

    public double PsiLow { get; }
    public double PsiHigh { get; }

    /// <summary>Per-α reading of the fold at the two probe states, in the product CΨ and in the order's
    /// own product C·Ψ^(α−1).</summary>
    public sealed record AlphaRow(double Alpha, double ThresholdLow, double ThresholdHigh, double OwnLow, double OwnHigh)
    {
        /// <summary>Dependence on Ψ in the coordinate CΨ: |CΨ*_α(Ψ_lo) − CΨ*_α(Ψ_hi)|. 0 iff α = 2.</summary>
        public double Spread => System.Math.Abs(ThresholdLow - ThresholdHigh);

        /// <summary>Dependence on Ψ in the order's own product C·Ψ^(α−1): 0 at every α &gt; 1.</summary>
        public double OwnSpread => System.Math.Abs(OwnLow - OwnHigh);
    }

    public IReadOnlyList<AlphaRow> Rows { get; }

    /// <summary>The Rényi-α fold-bifurcation (tangency) threshold of R = C(Ψ + R)^α:
    /// CΨ*_α = (α−1)^(α−1) / (α^α · Ψ^(α−2)). State-independent iff α = 2 (where it equals 1/4).</summary>
    public static double CriticalThreshold(double alpha, double psi) =>
        System.Math.Pow(alpha - 1.0, alpha - 1.0) / (System.Math.Pow(alpha, alpha) * System.Math.Pow(psi, alpha - 2.0));

    /// <summary>The coefficient C at the fold of R = C(Ψ + R)^α, from the two tangency conditions
    /// f(R) = R and f′(R) = 1: R* = Ψ/(α−1), C* = R*/(Ψ + R*)^α.</summary>
    public static double FoldCoefficient(double alpha, double psi)
    {
        double r = psi / (alpha - 1.0);
        return r / System.Math.Pow(psi + r, alpha);
    }

    /// <summary>The fold read in the order's own product, C*·Ψ^(α−1).</summary>
    public static double OwnThreshold(double alpha, double psi) =>
        FoldCoefficient(alpha, psi) * System.Math.Pow(psi, alpha - 1.0);

    /// <summary>The coefficients of the α = 2 fixed-point quadratic: R = C(Ψ + R)² expanded is
    /// C·R² + (2CΨ − 1)·R + CΨ² = 0.</summary>
    private static (double A, double B, double C0) Quadratic(double c, double psi) =>
        (c, 2.0 * c * psi - 1.0, c * psi * psi);

    /// <summary>The discriminant b² − 4ac of that quadratic, from its coefficients. The algebra makes it
    /// 1 − 4CΨ, a number of the product alone: 0 iff CΨ = 1/4 (the fold tangency); &gt; 0 below, &lt; 0
    /// above.</summary>
    public static double Discriminant(double c, double psi)
    {
        var (a, b, c0) = Quadratic(c, psi);
        return b * b - 4.0 * a * c0;
    }

    /// <summary>The real fixed points of R = C(Ψ + R)², C &gt; 0: two below CΨ = 1/4, one at it, none
    /// above.</summary>
    public static IReadOnlyList<double> RealFixedPoints(double c, double psi)
    {
        double d = Discriminant(c, psi);
        if (d < 0.0) return Array.Empty<double>();
        var (a, b, _) = Quadratic(c, psi);
        if (d == 0.0) return new[] { -b / (2.0 * a) };
        double root = System.Math.Sqrt(d);
        return new[] { (-b - root) / (2.0 * a), (-b + root) / (2.0 * a) };
    }

    /// <summary>The C at which the discriminant is read; Ψ = CΨ/C.</summary>
    private const double ProbeC = 0.5;

    private static string ReadD(double cpsi) => F(Discriminant(ProbeC, cpsi / ProbeC));
    private static int CountAt(double cpsi) => RealFixedPoints(ProbeC, cpsi / ProbeC).Count;

    private static readonly double[] AlphaGrid = { 1.5, 1.75, 2.0, 2.25, 2.5, 3.0, 4.0 };

    public QuarterBoundaryUniquenessWitness(double psiLow = 0.3, double psiHigh = 0.7)
    {
        if (psiLow is <= 0.0 or >= 1.0)
            throw new ArgumentOutOfRangeException(nameof(psiLow), psiLow, "probe state Ψ must lie in (0, 1).");
        if (psiHigh is <= 0.0 or >= 1.0)
            throw new ArgumentOutOfRangeException(nameof(psiHigh), psiHigh, "probe state Ψ must lie in (0, 1).");
        if (System.Math.Abs(psiLow - psiHigh) < 1e-9)
            throw new ArgumentException("psiLow and psiHigh must be distinct so the state-dependence spread is meaningful.");

        PsiLow = psiLow;
        PsiHigh = psiHigh;
        Rows = AlphaGrid
            .Select(a => new AlphaRow(a, CriticalThreshold(a, psiLow), CriticalThreshold(a, psiHigh),
                                      OwnThreshold(a, psiLow), OwnThreshold(a, psiHigh)))
            .ToList();
    }

    /// <summary>The row at α = 2, the order whose own product is CΨ.</summary>
    public AlphaRow AtTwo => Rows.Single(r => r.Alpha == 2.0);

    private static string F(double v) => v.ToString("0.######", Inv);
    private static string E(double v) => v.ToString("E2", Inv);

    public string DisplayName =>
        $"QuarterBoundaryUniquenessWitness (α-sweep at Ψ={F(PsiLow)}, {F(PsiHigh)})";

    public string Summary
    {
        get
        {
            var two = AtTwo;
            int freeOfPsi = Rows.Count(r => r.Spread < 1e-12);
            int freeInOwn = Rows.Count(r => r.OwnSpread < 1e-12);
            return $"read in the product CΨ, the fold of R = C(Ψ+R)^α is free of Ψ for {freeOfPsi} of " +
                   $"{Rows.Count} swept orders, α=2, where it equals {F(two.ThresholdLow)} = 1/4 " +
                   $"(spread {E(two.Spread)}); every other α carries a Ψ^(α−2) factor. Read in the order's own " +
                   $"product C·Ψ^(α−1) it is a fixed number, (α−1)^(α−1)/α^α, for {freeInOwn} of {Rows.Count}: " +
                   $"α=2 is the order whose own product is CΨ. " +
                   $"The α=2 fixed-point discriminant D = 1−4CΨ has its single zero at CΨ = 1/4 " +
                   $"(D(0.2)={ReadD(0.2)}>0, D(0.25)={ReadD(0.25)}, D(0.3)={ReadD(0.3)}<0): " +
                   $"its only fold.";
        }
    }

    public IEnumerable<IInspectable> Children
    {
        get
        {
            // 1. In the coordinate CΨ: the dependence on Ψ per α (0 only at α=2).
            yield return new InspectableNode(
                displayName: "in the coordinate CΨ only α=2 has a fold free of Ψ",
                summary: $"CΨ*_α = (α−1)^(α−1)/(α^α·Ψ^(α−2)); the Ψ^(α−2) factor drops out at α=2 alone: " +
                         string.Join("; ", Rows.Select(r =>
                             $"α={F(r.Alpha)} spread={E(r.Spread)}{(r.Alpha == 2.0 ? " (=1/4)" : "")}")) + ".",
                provenance: NodeProvenance.Live);

            // 1b. In the order's own product C·Ψ^(α−1): a fixed number at every α > 1.
            yield return new InspectableNode(
                displayName: "every α > 1 has a fixed fold in its own product C·Ψ^(α−1)",
                summary: "C* from the two tangency conditions, times Ψ^(α−1), at both probe states: " +
                         string.Join("; ", Rows.Select(r =>
                             $"α={F(r.Alpha)} C·Ψ^(α−1)={F(r.OwnLow)}, spread={E(r.OwnSpread)}")) +
                         ". So the fixed threshold is not what sets α=2 apart; the choice of the product CΨ is.",
                provenance: NodeProvenance.Live);

            // 2. One node per swept α.
            foreach (var r in Rows)
                yield return new InspectableNode(
                    displayName: $"α={F(r.Alpha)}: CΨ*_α = {F(r.ThresholdLow)} @Ψ={F(PsiLow)}, {F(r.ThresholdHigh)} @Ψ={F(PsiHigh)}",
                    summary: $"fold threshold at the two states; spread = {E(r.Spread)} " +
                             $"({(r.Spread < 1e-12 ? "free of Ψ: this is α=2, CΨ*=1/4" : "depends on Ψ (Ψ^(α−2)≠1)")}); " +
                             $"in its own product C·Ψ^(α−1) = {F(r.OwnLow)} at both.",
                    provenance: NodeProvenance.Live);

            // 3. The discriminant boundary: D = 1−4CΨ, single sign change at 1/4.
            yield return new InspectableNode(
                displayName: "the discriminant boundary D = 1−4CΨ (unique zero at 1/4)",
                summary: $"R = C(Ψ+R)² expands to C·R² + (2CΨ−1)·R + CΨ² = 0, discriminant D = 1−4CΨ; from the " +
                         $"coefficients at C = {F(ProbeC)}: D(0.20)={ReadD(0.20)}, real fixed points {CountAt(0.20)}; " +
                         $"D(0.25)={ReadD(0.25)}, real fixed points {CountAt(0.25)} (the fold tangency); " +
                         $"D(0.30)={ReadD(0.30)}, real fixed points {CountAt(0.30)}. The single sign change at " +
                         "CΨ = 1/4 is the only fold of this recursion (Steps 1-3 of the proof).",
                provenance: NodeProvenance.Live);

            // 4. Payload curve: the state-dependence spread vs α (a V touching zero at α=2).
            var xs = Rows.Select(r => r.Alpha).ToArray();
            var ys = Rows.Select(r => r.Spread).ToArray();
            yield return new InspectableNode(
                displayName: "spread in the coordinate CΨ vs α (zero only at α=2)",
                summary: "the spread |CΨ*_α(Ψ_lo) − CΨ*_α(Ψ_hi)| across α: it touches 0 at α=2 alone, " +
                         "because CΨ is the own product of that order.",
                payload: new InspectablePayload.Curve("spread vs α", xs, ys, "α", "spread in CΨ"),
                provenance: NodeProvenance.Live);
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
