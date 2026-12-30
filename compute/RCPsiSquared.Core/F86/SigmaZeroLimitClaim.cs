using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.F86;

/// <summary>F86e, Tier 1 derived: in the block (1, 2) of the uniform XY chain the largest singular value σ_0 of the
/// inter-channel coupling rises with N and tends to √(3 + 3√3) = 2.8629 (J = 1), so the two-level Q_EP = 2/σ_0 falls to 0.6986.
///
/// <para>The coupling is a sum of small pieces, one per inner site, each of them two walks of the shared excitation joined
/// at their start (<see cref="InterChannelWalks"/>). The joint holds a state; its level is the limit. At N = 7 the level is
/// exactly 8, the edge of the free walks, so σ_0 = 2√2 there; from N = 8 on it lies above. At odd N the largest value of the
/// mirror-odd half lies below that of the mirror-even half, at even N the two halves have the same list.</para>
///
/// <para>For c ≥ 3 the class gives the two proved bounds of the limit; whether the lower one is the limit is open. While
/// 2n ≤ N, the block (n, n + 1) holds all the singular values of the block (n − 1, n), and from c = 3 on no bond joins the
/// uniform state |c_1⟩ to the top pair (the proof's Section 8).</para>
///
/// <para>Anchor: <c>docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md</c>, gate <c>simulations/f86e_inter_channel_limit_gate.py</c>.</para></summary>
public sealed class SigmaZeroLimitClaim : Claim
{
    public SigmaZeroLimitClaim()
        : base("σ_0(c = 2, N) → √(3 + 3√3): the inter-channel coupling as walks",
               Tier.Tier1Derived,
               "docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md + simulations/f86e_inter_channel_limit_gate.py")
    { }

    /// <summary>lim σ_0(c = 2, N) = √(3 + 3√3).</summary>
    public double Limit => InterChannelWalks.LimitC2;

    /// <summary>lim Q_EP(c = 2, N) = 2/√(3 + 3√3), in the two-level reduction.</summary>
    public double QEpLimit => 2.0 / Limit;

    public override string DisplayName => "σ_0(c = 2, N → ∞) = √(3 + 3√3)";

    public override string Summary => $"σ_0 → {Limit:F10}, Q_EP → {QEpLimit:F10} ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return InspectableNode.RealScalar("lim σ_0(c = 2)", Limit, "F10");
            yield return InspectableNode.RealScalar("lim Q_EP(c = 2)", QEpLimit, "F10");
            yield return InspectableNode.Group("σ_0(c = 2, N) from the middle piece",
                new[] { 3, 5, 7, 8, 9, 12, 20, 40 }
                    .Select(N => (IInspectable)InspectableNode.RealScalar($"N = {N}", InterChannelWalks.SigmaZero(N), "F10"))
                    .ToArray());
            yield return InspectableNode.Group("bounds of the limit for c ≥ 3 (which value it takes is open)",
                new[] { 3, 4, 5 }
                    .Select(c => (IInspectable)new InspectableNode($"c = {c}",
                        summary: $"between {InterChannelWalks.LimitAtLeast(c):F6} and {InterChannelWalks.LimitAtMost(c):F6}"))
                    .ToArray());
        }
    }

    public override InspectablePayload Payload => new InspectablePayload.Real("lim σ_0(c = 2)", Limit, "F10");
}
