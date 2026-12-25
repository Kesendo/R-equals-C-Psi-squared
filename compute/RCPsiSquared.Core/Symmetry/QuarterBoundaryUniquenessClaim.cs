using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>The typed ARGUMENT of UNIQUENESS_PROOF (2026-07-02). The VALUE ¼ is already typed
/// (<see cref="QuarterAsBilinearMaxvalClaim"/>, PolynomialDiscriminantAnchorClaim); this claim types
/// what is exact about it inside the recursion family R = C(Ψ + R)^α, α &gt; 1. The family itself is
/// assumed, not derived from quantum dynamics.
///
/// <para>Argument 1 (Step 6): the fold of the family sits at C·Ψ^(α−1) = (α−1)^(α−1) / α^α, a fixed
/// number for every α. Written in the product CΨ it reads CΨ*_α = (α−1)^(α−1) / (α^α · Ψ^(α−2)), and
/// there the Ψ^(α−2) factor drops out at α = 2 alone, where the value is exactly ¼. So α = 2 is
/// singled out once CΨ is the coordinate one has chosen; the fixed threshold is not its own
/// privilege.</para>
///
/// <para>Argument 2 (the discriminant boundary, Steps 1-3): R = C(Ψ + R)² expands to
/// C·R² + (2CΨ − 1)·R + CΨ² = 0, discriminant D = 1 − 4CΨ; D = 0 (fold tangency) iff CΨ = ¼, with a
/// single sign change there: the only fold of this recursion.</para>
///
/// <para>Live witness (recomputes both, elementary arithmetic, no matrices):
/// <c>compute/RCPsiSquared.Diagnostics/Foundation/QuarterBoundaryUniquenessWitness.cs</c>,
/// <c>inspect --root quarter-uniqueness</c>.</para></summary>
public sealed class QuarterBoundaryUniquenessClaim : Claim
{
    /// <summary>The typed parent: ¼ as the bilinear maxval, the value this argument singles out.</summary>
    public QuarterAsBilinearMaxvalClaim Quarter { get; }

    public QuarterBoundaryUniquenessClaim(QuarterAsBilinearMaxvalClaim quarter)
        : base("Quarter-boundary uniqueness: CΨ = 1/4 is the only fold of R = C(Ψ+R)²; in the coordinate CΨ, α = 2 is the only order of R = C(Ψ+R)^α whose fold does not depend on Ψ",
               Tier.Tier1Derived,
               "docs/proofs/UNIQUENESS_PROOF.md")
    {
        Quarter = quarter ?? throw new ArgumentNullException(nameof(quarter));
    }

    public override string DisplayName =>
        "Quarter-boundary uniqueness: CΨ = 1/4 is the only fold of R = C(Ψ+R)²; in the coordinate CΨ only α = 2 has a fold free of Ψ";

    public override string Summary =>
        "Inside the assumed recursion family R = C(Ψ+R)^α, α > 1: (1) every order has a fixed fold threshold in its own " +
        "product, C·Ψ^(α−1) = (α−1)^(α−1)/α^α; written in the product CΨ it is CΨ*_α = (α−1)^(α−1)/(α^α·Ψ^(α−2)), " +
        "which is free of Ψ iff α = 2, where it equals 1/4. (2) The α=2 fixed-point quadratic " +
        "C·R²+(2CΨ−1)·R+CΨ²=0 has discriminant D = 1−4CΨ, whose single zero at CΨ = 1/4 is its only fold. " +
        "Value is the parent ¼ (QuarterAsBilinearMaxval); this node types the uniqueness argument " +
        "(live: QuarterBoundaryUniquenessWitness).";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return Quarter;
            yield return new InspectableNode("α = 2 in the coordinate CΨ",
                summary: "The fold of R = C(Ψ+R)^α sits at C·Ψ^(α−1) = (α−1)^(α−1)/α^α, a fixed number for every α > 1. " +
                         "In the product CΨ the same fold reads CΨ*_α = (α−1)^(α−1)/(α^α·Ψ^(α−2)); the Ψ^(α−2) factor " +
                         "drops out at α = 2 alone (exponent α−2 = 0), where the value is exactly 1/4 whatever Ψ is. " +
                         "So α = 2 is singled out by the choice of the coordinate CΨ (Step 6).");
            yield return new InspectableNode("the discriminant boundary (uniqueness of 1/4)",
                summary: "R = C(Ψ+R)² ⟹ C·R² + (2CΨ−1)·R + CΨ² = 0, discriminant D = (2CΨ−1)² − 4C²Ψ² = 1 − 4CΨ. " +
                         "D = 0 iff CΨ = 1/4 (fold tangency); D > 0 (two real fixed points) below; D < 0 (none) above. " +
                         "The single sign change at 1/4 is the only fold of this recursion (Steps 1-3).");
            yield return new InspectableNode("live witness",
                summary: "QuarterBoundaryUniquenessWitness (inspect --root quarter-uniqueness) sweeps α and reads the " +
                         "fold at two probe states Ψ, once in the product CΨ (spread 0 only at α = 2, = 1/4) and once " +
                         "in the order's own product C·Ψ^(α−1) (spread 0 at every swept α), and the discriminant " +
                         "of the α=2 quadratic from its coefficients, with the number of real fixed points: " +
                         "2, 1 and 0 below, at and above CΨ = 1/4. Elementary arithmetic, no matrices.");
        }
    }
}
