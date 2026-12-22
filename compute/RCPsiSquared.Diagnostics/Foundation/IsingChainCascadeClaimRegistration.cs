using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Runtime.ObjectManager;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>Wiring of <see cref="IsingChainCascadeClaim"/> (Tier1Derived). One typed parent,
/// <see cref="PalindromeTwoEndCountClaim"/> (F158): an invertible element of the far end gives the palindrome, an empty
/// far end rules it out. F157 and F165 are adjacent, not parents. Resolution is topological.</summary>
public static class IsingChainCascadeClaimRegistration
{
    public static ClaimRegistryBuilder RegisterIsingChainCascadeClaim(this ClaimRegistryBuilder builder) =>
        builder.Register<IsingChainCascadeClaim>(b =>
            new IsingChainCascadeClaim(b.Get<PalindromeTwoEndCountClaim>()));
}
