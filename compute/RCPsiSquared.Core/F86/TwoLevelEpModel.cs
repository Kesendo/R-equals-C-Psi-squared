using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Resonance;

using RCPsiSquared.Core.Knowledge;
namespace RCPsiSquared.Core.F86;

/// <summary>F86 Statement 1: the 2-level effective Liouvillian for the channel pair
/// (HD = 2k−1, HD = 2k+1), parametrised by the level index <see cref="K"/>. k=1 is the
/// slowest pair (the one F86 Statement 1's t_peak refers to); higher k decay faster.
///
/// <para>Eigenvalues: <c>λ_±(k) = −4γ₀·k ± √(4γ₀² − J²·g_eff²)</c>. The discriminant is
/// k-independent — the EP location <c>J·g_eff = 2γ₀</c> is the same for every level pair —
/// but the trace centre <c>−4γ₀·k</c> shifts to faster decay with k.</para>
///
/// <para>The decay time at the EP for level pair k is <c>1/(4γ₀·k)</c>: 1/(4γ₀) for the
/// slowest k=1, 1/(8γ₀) for k=2, 1/(12γ₀) for k=3, etc. The slowest k=1 dominates the
/// long-time response — this is the universality basis of <see cref="TPeakLaw"/>.</para>
///
/// <para>Algebraic note: the same-sign-imaginary off-diagonal form gives an EP at finite
/// J·g_eff = 2γ₀, with both eigenvalues coalescing on the real axis at Re=−4γ₀·k. This is
/// "PT-like phenomenology" (a separate object); it carries no λ↔−λ pairing in isolation, so
/// it is not a classification of the full generator. The full generator's palindrome pairs
/// λ ↔ −λ − 2Σγ, a plain λ ↔ −λ only at Σγ = 0: the gain-loss case of
/// <c>hypotheses/FRAGILE_BRIDGE.md</c>, whose threshold (two qubits per chain) is generically a different EP2 (two eigenvalues
/// meeting on the imaginary axis at a real γ_crit, not this coalescence at Re = −4γ₀·k). The
/// secured full-generator statement is the sectorwise phase-normalized P-type anticommutation
/// of the shifted Liouvillian; the complete irreducible SRP class remains open. See
/// <c>experiments/mirror/PT_SYMMETRY_ANALYSIS.md</c> and <see cref="ShiftedGeneratorSectorwisePClaim"/>.</para>
/// </summary>
public sealed class TwoLevelEpModel : Claim
{
    public int K { get; }
    public double GammaZero { get; }
    public double J { get; }
    public double GEff { get; }

    public double Discriminant => 4.0 * GammaZero * GammaZero - J * J * GEff * GEff;
    public double TraceCentre => -4.0 * GammaZero * K;
    public (double LamPlus, double LamMinus) Eigenvalues { get; }
    public EpRegime Regime { get; }

    /// <summary>The AtEp band in the scale-free variable x = J·g_eff/(2γ₀): |x − 1| ≤ 2ε. The error model: a point
    /// built on the EP as <see cref="AtQ"/>(γ₀, 2/g_eff, g_eff) passes three roundings (2/g_eff, Q·γ₀, J·g_eff), each at
    /// most ε/2 relative, so |x − 1| ≤ 1.5ε to first order, at every scale of γ₀ (the subtraction J·g_eff − 2γ₀ is exact
    /// there). Sampled over γ₀ from 10⁻⁹ to 10¹⁰ and g_eff in [0.1, 10], the worst |x − 1|/ε per decade lies between
    /// about 1.05 and 1.2, below the bound in every decade. A point passed directly with J·g_eff = 2γ₀ exact in doubles
    /// lands at x = 1 exactly; an AtQ point need not (g_eff = 49 at γ₀ = 1 misses).</summary>
    public const double AtEpRelativeTolerance = 2 * 2.220446049250313e-16;

    /// <summary>Decay time at the EP for this level pair: <c>1/(4γ₀·k)</c>.</summary>
    public double DecayTimeAtEp => 1.0 / (4.0 * GammaZero * K);

    /// <summary>|J·g_eff − 2γ₀| / (2γ₀) — relative distance to the EP, zero at coalescence.</summary>
    public double RelativeDistanceToEp { get; }

    /// <summary>Eigenvector rotation parameter <c>τ² = (Q − Q_EP)/(Q + Q_EP)</c>. Above the EP the two components
    /// of an eigenvector are equal in size, their ratio is i·e^{±iα}, and τ = tan(α/2). Below it τ² is negative and
    /// the ratio is i·tan(θ/2) or i·cot(θ/2) with sin θ = Q/Q_EP. Probe overlap depends only on Q/Q_EP.</summary>
    public double TauSquared
    {
        get
        {
            double sum = J * GEff + 2 * GammaZero;
            return sum == 0 ? 0 : (J * GEff - 2 * GammaZero) / sum;
        }
    }

    public TwoLevelEpModel(double gammaZero, double j, double gEff, int k = 1)
        : base($"2-level EP model (k={k})", Tier.Tier1Derived, "docs/proofs/PROOF_F86A_EP_MECHANISM.md Statement 1")
    {
        if (k < 1) throw new ArgumentOutOfRangeException(nameof(k), $"k must be ≥ 1; got {k}");
        if (!double.IsFinite(gammaZero) || gammaZero <= 0)
            throw new ArgumentOutOfRangeException(nameof(gammaZero), $"γ₀ must be finite and > 0; got {gammaZero}");
        K = k;
        GammaZero = gammaZero;
        J = j;
        GEff = gEff;
        // Slowest-pair eigenvalues are around centre -4γ₀; level-k eigenvalues are around -4γ₀·k.
        var slowest = EpAlgebra.SlowestPairEigenvalues(gammaZero, j, gEff);
        // Shift by -(k-1)·4γ₀ to land at level k's trace centre.
        double shift = -4.0 * gammaZero * (k - 1);
        Eigenvalues = (slowest.LamPlus + shift, slowest.LamMinus + shift);
        RelativeDistanceToEp = Math.Abs(j * gEff - 2 * gammaZero) / (2 * gammaZero);
        if (RelativeDistanceToEp <= AtEpRelativeTolerance) Regime = EpRegime.AtEp;
        else if (Discriminant > 0) Regime = EpRegime.PreEp;
        else Regime = EpRegime.PostEp;
    }

    /// <summary>Build at a chosen Q (uniform-J): <c>J = Q·γ₀</c>.</summary>
    public static TwoLevelEpModel AtQ(double gammaZero, double q, double gEff, int k = 1) =>
        new(gammaZero, q * gammaZero, gEff, k);

    public override string DisplayName => $"2-level EP k={K} @ J·g_eff/(2γ₀) = {(J * GEff) / (2 * GammaZero):F4}";
    public override string Summary =>
        $"regime = {Regime}, λ₊ = {Eigenvalues.LamPlus:F4}, λ₋ = {Eigenvalues.LamMinus:F4}, " +
        $"t_decay@EP = {DecayTimeAtEp:G4}, discriminant = {Discriminant:E2}";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return InspectableNode.RealScalar("k (level pair index)", K);
            yield return InspectableNode.RealScalar("γ₀", GammaZero, "G6");
            yield return InspectableNode.RealScalar("J", J, "G6");
            yield return InspectableNode.RealScalar("g_eff", GEff, "G6");
            yield return new InspectableNode("regime", summary: Regime.ToString());
            yield return InspectableNode.RealScalar("discriminant", Discriminant, "E3");
            yield return InspectableNode.RealScalar("trace centre (-4γ₀·k)", TraceCentre, "G6");
            yield return InspectableNode.RealScalar("decay time at EP (1/(4γ₀·k))", DecayTimeAtEp, "G6");
            yield return InspectableNode.RealScalar("λ₊", Eigenvalues.LamPlus, "G6");
            yield return InspectableNode.RealScalar("λ₋", Eigenvalues.LamMinus, "G6");
            yield return InspectableNode.RealScalar("relative distance to EP", RelativeDistanceToEp, "G6");
            yield return InspectableNode.RealScalar("τ² (eigenvector rotation)", TauSquared, "G6");
        }
    }
}

public enum EpRegime
{
    PreEp,
    AtEp,
    PostEp,
}
