using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Decomposition;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.F86;

/// <summary>F86, Tier 2 empirical: σ_0(c, N), the largest singular value of the inter-channel coupling, read against
/// 2√(2(c−1)), the edge of c − 1 free walks. The coupling moves the shared excitations one step at a time
/// (<see cref="InterChannelWalks"/>), and a free walk of finite length stays below its edge; σ_0 passes it, because one
/// walk is held at the extra excitation.
///
/// <para>σ_0 rises with N at every c. At c=2 it meets the edge at N=7 and ends at √(3 + 3√3) = 2.8629
/// (<see cref="SigmaZeroLimitClaim"/>); at c=3 it passes 4 between N=17 and 18, at c=4 it passes 2√6 between N=31 and 32
/// (<c>simulations/f86e_inter_channel_limit_gate.py</c>).</para>
///
/// <para>σ_0/√(2(c−1)), computed live via <see cref="InterChannelSvd.Build"/>: c=2 gives 1.955, 1.981, 2.000, 2.008, 2.014
/// at N = 5..9; c=3 reaches 1.92 at N=8 and c=4 reaches 1.84 at N=9, both below the edge.</para>
///
/// <para>Bridge to F86 c=2 g_eff_Endpoint: σ_0(c=2, N) · √(3/8) sits near the empirical
/// g_eff_E (= 4.39382/Q_peak_Endpoint via the C2HwhmRatio composition, on the envelope
/// Q_peak) without pinning it: Δ = −0.013, −0.016, −0.011 at N = 6, 7, 8 and +0.052 at N=5. Higher-c
/// bridge √(3/8) untestable without an empirical g_eff table at c=3, c=4. Open: the limit of σ_0(c, N) for c ≥ 3
/// (<see cref="F86OpenQuestions.Standard"/> Item 5).</para>
/// </summary>
public sealed class SigmaZeroChromaticityScaling : Claim
{
    public double GammaZero { get; }
    public IReadOnlyList<int> Chromaticities { get; }
    public IReadOnlyList<int> Ns { get; }

    private readonly Lazy<IReadOnlyList<SigmaZeroScalingWitness>> _witnesses;
    public IReadOnlyList<SigmaZeroScalingWitness> Witnesses => _witnesses.Value;

    public WitnessCache Cache { get; }

    public SigmaZeroChromaticityScaling(double gammaZero = 0.05,
        IReadOnlyList<int>? chromaticities = null,
        IReadOnlyList<int>? Ns = null,
        WitnessCache? cache = null)
        : base("σ_0(c, N) against 2√(2(c−1)), the edge of c − 1 free walks",
               Tier.Tier2Empirical,
               "docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md (Section 7) + docs/proofs/PROOF_F86_QPEAK.md")
    {
        GammaZero = gammaZero;
        Chromaticities = chromaticities ?? new[] { 2, 3, 4 };
        // N=9 is there because at c=2 it lies past the edge (ratio 2.014).
        this.Ns = Ns ?? new[] { 5, 6, 7, 8, 9 };
        Cache = cache ?? WitnessCache.Default;
        _witnesses = new Lazy<IReadOnlyList<SigmaZeroScalingWitness>>(BuildWitnesses);
    }

    private IReadOnlyList<SigmaZeroScalingWitness> BuildWitnesses()
    {
        var list = new List<SigmaZeroScalingWitness>();
        foreach (int c in Chromaticities)
            foreach (int N in Ns)
                if (N >= 2 * c - 1)
                    list.Add(new SigmaZeroScalingWitness(c, N, GammaZero, Cache));
        return list;
    }

    /// <summary>The edge of c − 1 free walks, <c>2√(2(c−1))</c>: no limit of σ_0, which passes it at every c.</summary>
    public static double FreeWalkEdge(int c) => 2.0 * Math.Sqrt(2.0 * (c - 1));

    /// <summary>The two-level Q_EP = 2/σ_0 where σ_0 stands at the edge: <c>1/√(2(c−1))</c>.</summary>
    public static double QEpAtFreeWalkEdge(int c) => 1.0 / Math.Sqrt(2.0 * (c - 1));

    /// <summary>σ_0(c=2, N=7) = 2√2 exactly: the middle piece of <see cref="InterChannelWalks"/> has the integer
    /// eigenvector (3, −5, 3, −1) on both walks, to the eigenvalue 8
    /// (<c>docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md</c>, Section 5). <see cref="VerifySweetSpotIdentity_C2N7"/> reads it
    /// off the block.</summary>
    public static readonly double SigmaZeroSweetSpotIdentity_C2N7 = 2.0 * Math.Sqrt(2.0);

    /// <summary>σ_0(c=2, N=7) computed via <see cref="InterChannelSvd"/> against
    /// <see cref="SigmaZeroSweetSpotIdentity_C2N7"/>. Returns <c>true</c> iff |σ_0 − 2√2| &lt;
    /// <paramref name="tolerance"/>.</summary>
    public static bool VerifySweetSpotIdentity_C2N7(double tolerance = 1e-14)
    {
        var block = new CoherenceBlock(N: 7, n: 1, gammaZero: 0.05);
        var svd = InterChannelSvd.Build(block, hd1: 1, hd2: 3);
        return Math.Abs(svd.Sigma0 - SigmaZeroSweetSpotIdentity_C2N7) < tolerance;
    }

    public override string DisplayName => "σ_0(c, N) passes 2√(2(c−1)), the edge of c − 1 free walks";

    public override string Summary =>
        $"edge per c: {string.Join(", ", Chromaticities.Select(c => $"c={c}→{FreeWalkEdge(c):F3}"))} ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            foreach (int c in Chromaticities)
                yield return new InspectableNode($"edge of the free walks, c={c}",
                    summary: $"2√(2·{c - 1}) = {FreeWalkEdge(c):F4}, where Q_EP = 1/√(2·{c - 1}) = {QEpAtFreeWalkEdge(c):F4}; " +
                             "σ_0 passes it at a finite N (7 at c=2, 18 at c=3, 32 at c=4 is the first at or above it).",
                    payload: new InspectablePayload.Real($"edge of the free walks (c={c})", FreeWalkEdge(c), "F4"));
            foreach (var w in Witnesses) yield return w;
        }
    }
}

/// <summary>Single (c, N) σ_0 witness; computes σ_0 from <see cref="InterChannelSvd.Build"/>
/// and exposes it together with the chromaticity-normalised value σ_0/√(2(c−1)).</summary>
public sealed class SigmaZeroScalingWitness : IInspectable
{
    public int Chromaticity { get; }
    public int N { get; }
    public double GammaZero { get; }
    public WitnessCache Cache { get; }

    private readonly Lazy<double> _sigma0;
    public double Sigma0 => _sigma0.Value;
    public double FreeWalkEdge => SigmaZeroChromaticityScaling.FreeWalkEdge(Chromaticity);
    public double NormalisedRatio => Sigma0 / Math.Sqrt(2.0 * (Chromaticity - 1));
    public double DeltaFromFreeWalkEdge => Sigma0 - FreeWalkEdge;

    public SigmaZeroScalingWitness(int chromaticity, int n, double gammaZero, WitnessCache? cache = null)
    {
        Chromaticity = chromaticity;
        N = n;
        GammaZero = gammaZero;
        Cache = cache ?? WitnessCache.Default;
        _sigma0 = new Lazy<double>(() => Cache.GetOrComputeSvd(Chromaticity, N, GammaZero).Sigma0);
    }

    public string DisplayName => $"σ_0 c={Chromaticity} N={N}";

    public string Summary =>
        $"σ_0 = {Sigma0:F4}, σ_0/√(2(c−1)) = {NormalisedRatio:F4} (2 is the edge of the free walks)";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return InspectableNode.RealScalar("c", Chromaticity);
            yield return InspectableNode.RealScalar("N", N);
            yield return InspectableNode.RealScalar("σ_0", Sigma0, "F6");
            yield return InspectableNode.RealScalar("σ_0 / √(2(c−1))", NormalisedRatio, "F6");
            yield return InspectableNode.RealScalar("Δ from the edge 2√(2(c−1))", DeltaFromFreeWalkEdge, "F6");
        }
    }

    public InspectablePayload Payload =>
        new InspectablePayload.Real($"σ_0(c={Chromaticity},N={N})", Sigma0, "F4");
}
