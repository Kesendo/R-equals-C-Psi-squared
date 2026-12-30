using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.F86.Item1Derivation;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Resonance;

namespace RCPsiSquared.Core.F86.JordanWigner;

/// <summary>F86 Item 1' Direction (b'') JW track, T7 step C: per bond, two curves over Q side by side,
/// the norm ‖xB(Q)‖_F of the bond's matrix in the eigenbasis of L(Q) (<see cref="C2BondLQPeakScan"/>)
/// and the resonance curve max_t |K_b(Q, t)| (<see cref="C2HwhmRatio"/>, from
/// <see cref="ResonanceScan"/>).
///
/// <para>They read different things:</para>
/// <list type="bullet">
///   <item><b>EP-lens</b>: ‖R(Q)⁻¹·M_b·R(Q)‖_F is large where the eigenvector matrix R(Q) is badly
///   conditioned, beside the exceptional points of the block. These belong to the block and not to a
///   bond: on the default grid all bonds peak beside the same one (N = 5..8), and only the height
///   depends on the bond.</item>
///   <item><b>K-lens</b>: a broad curve (HWHM_left ≈ 0.75·Q_peak) whose Q_peak, height and width
///   depend on the bond's position.</item>
/// </list>
///
/// <para>So the ratio of the two Q_peaks compares a bond's resonance with an exceptional point of
/// the block.</para>
///
/// <para><b>Class-level Tier: Tier2Verified.</b> Both curves are computed on a grid.</para>
///
/// <para>Anchors: <c>docs/proofs/PROOF_F86_QPEAK.md</c> Item 1' Direction (b'') (JW track) +
/// <c>docs/proofs/PROOF_C1_MIRROR_SYMMETRY.md</c>.</para>
/// </summary>
public sealed class C2BondLensComparison : Claim
{
    public CoherenceBlock Block { get; }
    public C2BondLQPeakScan EpLens { get; }
    public C2HwhmRatio KLens { get; }
    public IReadOnlyList<BondLensComparisonWitness> Bonds { get; }

    public static C2BondLensComparison Build(CoherenceBlock block)
    {
        if (block.C != 2)
            throw new ArgumentException(
                $"C2BondLensComparison applies only to the c=2 stratum; got c={block.C} (N={block.N}, n={block.LowerPopcount}).",
                nameof(block));

        var ep = C2BondLQPeakScan.Build(block);
        var k = C2HwhmRatio.Build(block);

        if (ep.Bonds.Count != k.Witnesses.Count)
            throw new InvalidOperationException(
                $"Lens mismatch: EP-lens has {ep.Bonds.Count} bonds, K-lens has {k.Witnesses.Count}");

        var witnesses = new BondLensComparisonWitness[ep.Bonds.Count];
        for (int b = 0; b < ep.Bonds.Count; b++)
        {
            var epBond = ep.Bonds[b];
            var kBond = k.Witnesses[b];
            witnesses[b] = new BondLensComparisonWitness(
                Bond: b,
                BondClass: epBond.BondClass,
                EpQPeak: epBond.QPeak,
                EpKMax: epBond.XbNormAtPeak,
                EpHwhmLeftOverQPeak: epBond.HwhmLeftOverQPeak,
                KQPeak: kBond.QPeak,
                KKMax: kBond.KMax,
                KHwhmLeftOverQPeak: kBond.HwhmLeft is double hl ? hl / kBond.QPeak : (double?)null);
        }

        return new C2BondLensComparison(block, ep, k, witnesses);
    }

    private C2BondLensComparison(
        CoherenceBlock block,
        C2BondLQPeakScan ep,
        C2HwhmRatio k,
        IReadOnlyList<BondLensComparisonWitness> bonds)
        : base("c=2 per-bond cross-lens comparison (EP-resonance vs K-resonance)",
               Tier.Tier2Verified,
               "docs/proofs/PROOF_F86_QPEAK.md Item 1' Direction (b'') (JW track) + " +
               "docs/proofs/PROOF_C1_MIRROR_SYMMETRY.md")
    {
        Block = block;
        EpLens = ep;
        KLens = k;
        Bonds = bonds;
    }

    public override string DisplayName =>
        $"c=2 BondLensComparison (N={Block.N}, {Bonds.Count} bonds, EP vs K)";

    public override string Summary =>
        $"per bond, the peak of ‖xB(Q)‖_F beside the peak of the resonance curve, c=2 N={Block.N} ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("N", summary: Block.N.ToString());
            yield return new InspectableNode("NumBonds", summary: Bonds.Count.ToString());
            yield return EpLens;
            yield return KLens;
            yield return InspectableNode.Group("Bonds", Bonds.Cast<IInspectable>().ToArray());
        }
    }
}

/// <summary>One bond's row: the peak of ‖xB(Q)‖_F on the scan's grid beside the peak of
/// the bond's own resonance curve max_t |K_b(Q, t)|. Both are invariant under the F71
/// mirror.</summary>
public sealed record BondLensComparisonWitness(
    int Bond,
    BondClass BondClass,
    double EpQPeak,
    double EpKMax,
    double? EpHwhmLeftOverQPeak,
    double KQPeak,
    double KKMax,
    double? KHwhmLeftOverQPeak
) : IInspectable
{
    public double QPeakRatio_KOverEp => KQPeak / EpQPeak;
    public double? HwhmRatioGap =>
        EpHwhmLeftOverQPeak is double e && KHwhmLeftOverQPeak is double k ? k - e : null;

    public string DisplayName => $"bond {Bond} cross-lens ({BondClass})";

    public string Summary =>
        $"EP Q_peak = {EpQPeak:F4} ‖xB‖_max = {EpKMax:F4}; " +
        $"K Q_peak = {KQPeak:F4} K_max = {KKMax:F4}; ratio K/EP = {QPeakRatio_KOverEp:F4}";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return new InspectableNode("bond", summary: Bond.ToString());
            yield return new InspectableNode("bond class", summary: BondClass.ToString());
            yield return InspectableNode.RealScalar("EP Q_peak", EpQPeak, "F4");
            yield return InspectableNode.RealScalar("EP K_max (‖xB‖_max)", EpKMax, "F4");
            if (EpHwhmLeftOverQPeak is not null)
                yield return InspectableNode.RealScalar("EP HWHM_left/Q_peak", EpHwhmLeftOverQPeak.Value, "F4");
            yield return InspectableNode.RealScalar("K Q_peak", KQPeak, "F4");
            yield return InspectableNode.RealScalar("K K_max", KKMax, "F4");
            if (KHwhmLeftOverQPeak is not null)
                yield return InspectableNode.RealScalar("K HWHM_left/Q_peak", KHwhmLeftOverQPeak.Value, "F4");
            yield return InspectableNode.RealScalar("Q_peak ratio (K / EP)", QPeakRatio_KOverEp, "F4");
            if (HwhmRatioGap is not null)
                yield return InspectableNode.RealScalar("HWHM_left/Q_peak gap (K − EP)", HwhmRatioGap.Value, "F4");
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
