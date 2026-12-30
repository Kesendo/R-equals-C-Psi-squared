using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Resonance;

using RCPsiSquared.Core.Knowledge;
namespace RCPsiSquared.Core.F86;

/// <summary>F86 Statement 1: <c>t_peak = 1/(4γ₀)</c> — universal e-folding time at the
/// slowest channel pair of the 2-level reduction, independent of c, N, n, bond position.
///
/// <para>The response |K| of the full block peaks near it and not at it, 4 to 11 % later at Q_peak at
/// c = 2, N = 5 and 6 (<c>simulations/f86_envelope_second_route.py --continuous</c>). Construct from γ₀ and
/// the value falls out via <see cref="EpAlgebra.TPeak"/>.</para>
/// </summary>
public sealed class TPeakLaw : Claim
{
    public double GammaZero { get; }
    public double Value { get; }

    public TPeakLaw(double gammaZero)
        : base("t_peak law", Tier.Tier1Derived, "docs/ANALYTICAL_FORMULAS.md F86 Statement 1")
    {
        GammaZero = gammaZero;
        Value = EpAlgebra.TPeak(gammaZero);
    }

    public override string DisplayName => "t_peak = 1/(4γ₀)";
    public override string Summary => $"= {Value:G6} ({Tier.Label()}, universal across c, N, n, bond)";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return InspectableNode.RealScalar("γ₀", GammaZero, "G6");
            yield return InspectableNode.RealScalar("t_peak", Value, "G6");
        }
    }

    public override InspectablePayload Payload =>
        new InspectablePayload.Real("t_peak", Value, "G6");
}
