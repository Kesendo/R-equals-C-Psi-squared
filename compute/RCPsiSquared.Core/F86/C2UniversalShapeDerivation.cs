using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.F86.Item1Derivation;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Resonance;

namespace RCPsiSquared.Core.F86;

/// <summary>F86 Item 1 (c=2 stratum) top-level Claim: the c=2 universal-shape outcome
/// synthesised from Stage A–D primitives.
///
/// <para>This Claim wraps <see cref="C2HwhmRatio"/> (Stage D2) and registers the c=2
/// universal-shape statement in the F86 typed-knowledge graph. It is the canonical
/// integration point for everything Stages A–D produced about the c=2 stratum's
/// HWHM_left/Q_peak ratio per bond class.</para>
///
/// <para><b>Tier outcome (this session): Tier1Candidate.</b> The empirical pipeline
/// reproduces all 8 anchor cases (c=2 N=5..8 × {Endpoint, Interior}) on the envelope
/// max_t |K_b|, matching an independent Python route to 1e-10, and the directional Endpoint &gt; Interior split is
/// derived empirically across all tested N. The closed-form constant for HWHM_left/Q_peak
/// per bond class is NOT yet derived this session.</para>
///
/// <para><b>What is missing for Tier1Derived:</b> the closed form of the two class constants. The
/// four-mode model cannot give it: there the Endpoint's ratio lies below the Interior's (0.655
/// against 0.743 at N = 6), in the full block above it (0.782 against 0.757). The way left is the
/// full block through F89's closed forms (<see cref="PendingDerivationNote"/>). When the closed
/// form lands, <see cref="IsClosedFormDerived"/> flips to true and the Tier promotes.</para>
///
/// <para><b>Composition:</b></para>
/// <list type="bullet">
///   <item><see cref="HwhmRatio"/> is the load-bearing Stage D2 primitive holding the
///   per-bond witnesses + class-mean closed-form attempt.</item>
///   <item><see cref="Witnesses"/> exposes the per-bond <see cref="HwhmRatioWitness"/>
///   collection (16 witnesses pinned at N=5..8, BondClass-tagged, F71-orbit substructure
///   preserved).</item>
///   <item><see cref="InteriorMean"/>, <see cref="EndpointMean"/>, <see cref="DirectionalGap"/>
///   are the class-mean outcomes from D2's canonical-pipeline ratio computation.</item>
///   <item><see cref="PendingDerivationNote"/> carries the hand-off note of Stage D2.</item>
/// </list>
///
/// <para>Anchor: <c>docs/proofs/PROOF_F86B_UNIVERSAL_SHAPE.md</c> Statement 2
/// (HWHM_left/Q_peak universal per bond class; the F86 Item 1 (c=2) derivation).</para>
/// </summary>
public sealed class C2UniversalShapeDerivation : Claim
{
    public CoherenceBlock Block { get; }

    /// <summary>The Stage D2 primitive: per-bond HWHM_left/Q_peak witnesses + class-mean
    /// canonical-pipeline ratios. Held here as the composition access point — we reach
    /// the actual numerical content of the c=2 universal-shape derivation through this
    /// property.</summary>
    public C2HwhmRatio HwhmRatio { get; }

    /// <summary>Class-mean HWHM_left/Q_peak for Interior bonds (canonical-pipeline:
    /// average bond-class K(Q) curves first, then peak/HWHM). Empirical anchor across
    /// N=5..8 on the envelope: 0.7523, 0.7569, 0.7591, 0.7602.</summary>
    public double InteriorMean { get; }

    /// <summary>Class-mean HWHM_left/Q_peak for Endpoint bonds (canonical-pipeline).
    /// Empirical anchor across N=5..8 on the envelope: 0.7766, 0.7815, 0.7813, 0.7808.</summary>
    public double EndpointMean { get; }

    /// <summary>Endpoint − Interior gap: the directional structure derived empirically.
    /// Across N=5..8 the gap is 0.0242, 0.0246, 0.0222, 0.0206, narrowing to 0.0186 at N=12. This is the
    /// c=2 bond-class signature the closed form must reproduce.</summary>
    public double DirectionalGap { get; }

    /// <summary>Whether the closed-form HWHM_left/Q_peak constant per bond class has been
    /// derived analytically. False in current session — only the empirical anchor and the
    /// directional split are pinned. True means that a Tier1Derived promotion has landed; the open
    /// step is named in <see cref="PendingDerivationNote"/>.
    ///
    /// <para>When this becomes true the parent <see cref="Tier"/> promotes from
    /// <see cref="Tier.Tier1Candidate"/> to <see cref="Tier.Tier1Derived"/>.</para>
    /// </summary>
    public bool IsClosedFormDerived { get; }

    /// <summary>Per-bond <see cref="HwhmRatioWitness"/> collection from the Stage D2
    /// pipeline: <c>(Bond, BondClass, Q_peak, K_max, HWHM_left, HWHM_left/Q_peak)</c>
    /// tagged with bond index + <see cref="BondClass"/>. One entry per bond at this N
    /// (NumBonds = N − 1).</summary>
    public IReadOnlyList<HwhmRatioWitness> Witnesses { get; }

    /// <summary>Non-null while <see cref="IsClosedFormDerived"/> is false: the hand-off note that
    /// names the open step. Surfaced from <see cref="C2HwhmRatio"/>.</summary>
    public string? PendingDerivationNote { get; }

    /// <summary>Public factory: validates c=2, builds the Stage D2 primitive
    /// <see cref="C2HwhmRatio"/>, computes the directional gap, and resolves the Tier.
    ///
    /// <para>Currently returns <see cref="Tier.Tier1Candidate"/> (empirical anchor + directional
    /// split derived; closed form not yet pinned). When a future session lands the closed
    /// form, the returned Tier promotes to Tier1Derived; this method's contract does not
    /// change.</para>
    /// </summary>
    public static C2UniversalShapeDerivation Build(CoherenceBlock block, WitnessCache? cache = null)
    {
        if (block.C != 2)
            throw new ArgumentException(
                $"C2UniversalShapeDerivation applies only to the c=2 stratum; " +
                $"got c={block.C} (N={block.N}, n={block.LowerPopcount}).",
                nameof(block));

        var hwhmRatio = cache?.GetOrComputeC2HwhmRatio(block) ?? C2HwhmRatio.Build(block);
        return new C2UniversalShapeDerivation(block, hwhmRatio);
    }

    private C2UniversalShapeDerivation(CoherenceBlock block, C2HwhmRatio hwhmRatio)
        : base("c=2 universal-shape derivation (HWHM_left/Q_peak per bond class)",
               // Tier mirrors the Stage D2 primitive: Tier1Candidate when the directional
               // split is derived empirically + closed form open. The closed form will flip
               // both this and IsAnalyticallyDerived on the underlying primitive.
               hwhmRatio.IsAnalyticallyDerived ? Tier.Tier1Derived : Tier.Tier1Candidate,
               Item1Anchors.Statement2)
    {
        Block = block;
        HwhmRatio = hwhmRatio;
        Witnesses = hwhmRatio.Witnesses;

        // Class means via the canonical-pipeline contract from Stage D2 (curve-mean first,
        // then peak/HWHM). Defensive against degenerate-N cases where a class is empty;
        // at c=2 N=5..8 with NumBonds=N−1 ≥ 4 both classes are populated.
        EndpointMean = TryGetClassMean(hwhmRatio, BondClass.Endpoint);
        InteriorMean = TryGetClassMean(hwhmRatio, BondClass.Interior);
        DirectionalGap = EndpointMean - InteriorMean;

        IsClosedFormDerived = hwhmRatio.IsAnalyticallyDerived;
        PendingDerivationNote = hwhmRatio.PendingDerivationNote;
    }

    private static double TryGetClassMean(C2HwhmRatio hwhmRatio, BondClass cls)
    {
        try { return hwhmRatio.HwhmLeftOverQPeakMean(cls); }
        catch (InvalidOperationException) { return double.NaN; }
    }

    public override string DisplayName =>
        $"c=2 universal-shape derivation (N={Block.N})";

    public override string Summary =>
        $"Endpoint={EndpointMean:F4}, Interior={InteriorMean:F4}, " +
        $"directional gap={DirectionalGap:F4}, closed-form derived={IsClosedFormDerived} " +
        $"({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("N", summary: Block.N.ToString());
            yield return new InspectableNode("NumBonds", summary: Block.NumBonds.ToString());
            yield return InspectableNode.RealScalar("Endpoint mean HWHM_left/Q_peak", EndpointMean, "F4");
            yield return InspectableNode.RealScalar("Interior mean HWHM_left/Q_peak", InteriorMean, "F4");
            yield return InspectableNode.RealScalar("directional gap (Endpoint − Interior)", DirectionalGap, "F4");
            yield return new InspectableNode(
                "IsClosedFormDerived",
                summary: IsClosedFormDerived
                    ? "true (Tier1Derived: closed form pinned analytically)"
                    : "false (Tier1Candidate: empirical anchor + directional split derived; " +
                      "closed form open — see PendingDerivationNote for next directions)");
            yield return HwhmRatio;
            // Witnesses are exposed via HwhmRatio → witnesses (per bond); no need to
            // duplicate the group at the wrapper level.
            if (PendingDerivationNote is not null)
                yield return new InspectableNode("PendingDerivationNote", summary: PendingDerivationNote);
        }
    }
}
