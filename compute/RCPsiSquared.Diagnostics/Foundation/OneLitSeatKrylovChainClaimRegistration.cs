using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Runtime.ObjectManager;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>Wiring of <see cref="OneLitSeatKrylovChainClaim"/> (Tier1Derived). Three typed parents, resolved from the
/// builder: <see cref="SeatCutBlindnessClaim"/> (F157, the blind modes the reduction removes),
/// <see cref="GreyRoomLadderImagesClaim"/> (F171's transport of the boundary blocks, which uses no light) and
/// <see cref="ChiralKClaim"/> (the sublattice sign: the zero Lanczos diagonal and the half-sum's pairing). The builder
/// resolves topologically, so the order of the Register calls in <c>KnowledgeRegistryFactory</c> is free.</summary>
public static class OneLitSeatKrylovChainClaimRegistration
{
    public static ClaimRegistryBuilder RegisterOneLitSeatKrylovChainClaim(this ClaimRegistryBuilder builder) =>
        builder.Register<OneLitSeatKrylovChainClaim>(b =>
            new OneLitSeatKrylovChainClaim(
                b.Get<SeatCutBlindnessClaim>(),
                b.Get<GreyRoomLadderImagesClaim>(),
                b.Get<ChiralKClaim>()));
}
