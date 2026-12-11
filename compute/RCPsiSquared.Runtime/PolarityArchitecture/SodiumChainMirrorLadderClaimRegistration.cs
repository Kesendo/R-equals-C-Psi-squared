using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Runtime.ObjectManager;

namespace RCPsiSquared.Runtime.PolarityArchitecture;

/// <summary>Wiring of <see cref="SodiumChainMirrorLadderClaim"/> (F167, the chain). Three parent edges,
/// resolved topologically from <c>BuildDefault</c>:
///
/// <list type="bullet">
///   <item><see cref="Spin32QuadrupolarMirrorsClaim"/>: the single nucleus, the n = 1 case of the ladder.</item>
///   <item><see cref="PalindromeTwoEndCountClaim"/> (F158): the route of the full dipolar coupling's global break.</item>
///   <item><see cref="TwoByTwoExceptionalPointClaim"/>, for one part of its content: under couplings
///   a·I_zI_z + b(I₊I₋ + I₋I₊) on any graph, for nuclei that share one offset and the rates J₀ and J₁, the one hole at the
///   top coherence orders is one closed 2 × 2 on each eigenvector of K, a setting of the one closed block, its exceptional
///   point at |κ| = 3J₁ with J₁ &gt; 0, κ the eigenvalue.</item>
/// </list>
///
/// <para>Requires: RegisterSpin32QuadrupolarMirrorsClaim, RegisterPalindromeTwoEndCountClaim,
/// RegisterTwoByTwoExceptionalPointClaim.</para></summary>
public static class SodiumChainMirrorLadderClaimRegistration
{
    public static ClaimRegistryBuilder RegisterSodiumChainMirrorLadderClaim(
        this ClaimRegistryBuilder builder) =>
        builder.Register<SodiumChainMirrorLadderClaim>(b =>
        {
            _ = b.Get<TwoByTwoExceptionalPointClaim>();   // partial scope: only the one hole's 2 × 2 on each eigenvector of K is a setting of the one closed block
            return new SodiumChainMirrorLadderClaim(b.Get<Spin32QuadrupolarMirrorsClaim>(), b.Get<PalindromeTwoEndCountClaim>());
        });
}
