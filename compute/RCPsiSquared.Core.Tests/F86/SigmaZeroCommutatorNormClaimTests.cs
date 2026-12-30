using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Decomposition;
using RCPsiSquared.Core.F86;
using RCPsiSquared.Core.Knowledge;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Core.Tests.F86;

/// <summary>F86e Tier-1-derived identity: σ_0 = ‖[Π_HD1, M_H]‖, at every chromaticity.
/// The F86e inter-channel SVD-top singular value equals the operator norm of the commutator
/// of the Hamming-distance-1 projector with the block Hamiltonian super-operator, because one hop changes the
/// distance by 0 or ±2, plus the lemma ‖P·M·(1−P)‖ = ‖[P, M]‖. For the higher pairs the projector onto all
/// distances up to 2k − 1 takes its place. See <see cref="SigmaZeroCommutatorNormClaim"/>.</summary>
public class SigmaZeroCommutatorNormClaimTests
{
    private readonly ITestOutputHelper _out;
    public SigmaZeroCommutatorNormClaimTests(ITestOutputHelper output) => _out = output;

    /// <summary>The core identity: across N=5..8 the residual |σ_0 − ‖[Π_HD1, M_H]‖|
    /// vanishes to machine precision. The c=2 block is built with n=1 (popcount-1 ⊗
    /// popcount-2), the unique c=2 stratum.</summary>
    [Theory]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(7)]
    [InlineData(8)]
    public void Sigma0_EqualsCommutatorNorm_OnC2Block(int N)
    {
        var block = new CoherenceBlock(N, n: 1, gammaZero: 0.05);
        Assert.Equal(2, block.C); // sanity: n=1 is the c=2 stratum

        var claim = SigmaZeroCommutatorNormClaim.Build(block);

        _out.WriteLine($"N={N}: σ_0 = {claim.Sigma0:F12}, " +
                       $"‖[Π_HD1, M_H]‖ = {claim.CommutatorNorm:F12}, " +
                       $"residual = {claim.Residual:E3}, " +
                       $"projector-idempotency residual = {claim.ProjectorIdempotencyResidual:E3}");

        Assert.True(claim.Residual < 1e-10,
            $"σ_0 = ‖[Π_HD1, M_H]‖ identity broken at N={N}: " +
            $"σ_0={claim.Sigma0:F12}, ‖[Π_HD1, M_H]‖={claim.CommutatorNorm:F12}, residual={claim.Residual:E3}");

        // The square projector built as P·P† must be genuinely idempotent.
        Assert.True(claim.ProjectorIdempotencyResidual < 1e-10,
            $"Square HD=1 projector not idempotent at N={N}: ‖Π·Π − Π‖={claim.ProjectorIdempotencyResidual:E3}");
    }

    /// <summary>At N=7 the c=2 σ_0 is 2√2
    /// (<see cref="SigmaZeroChromaticityScaling.SigmaZeroSweetSpotIdentity_C2N7"/>).</summary>
    [Fact]
    public void Sigma0_AtN7_EqualsTwoSqrtTwo()
    {
        var block = new CoherenceBlock(N: 7, n: 1, gammaZero: 0.05);
        var claim = SigmaZeroCommutatorNormClaim.Build(block);

        double twoSqrt2 = 2.0 * Math.Sqrt(2.0);
        _out.WriteLine($"N=7: σ_0 = {claim.Sigma0:F12}, 2√2 = {twoSqrt2:F12}, " +
                       $"|σ_0 − 2√2| = {Math.Abs(claim.Sigma0 - twoSqrt2):E3}");

        Assert.Equal(twoSqrt2, claim.Sigma0, precision: 9);
    }

    /// <summary>The claim is registered as Tier1Derived (analytic proof, bit-exact verified).</summary>
    [Fact]
    public void Claim_IsTier1Derived()
    {
        var block = new CoherenceBlock(N: 5, n: 1, gammaZero: 0.05);
        var claim = SigmaZeroCommutatorNormClaim.Build(block);
        Assert.Equal(Tier.Tier1Derived, claim.Tier);
    }

    /// <summary>At c = 3 both pairs of neighbouring distances: k = 1 (HD 1 and 3) and k = 2 (HD 3 and 5).</summary>
    [Theory]
    [InlineData(5, 1, 3.4033183358)]
    [InlineData(5, 2, 3.4222134669)]
    [InlineData(6, 1, 3.6305389134)]
    [InlineData(6, 2, 3.6305389134)]
    public void Sigma0_EqualsCommutatorNorm_OnBothPairsOfAC3Block(int N, int k, double expected)
    {
        var block = new CoherenceBlock(N, n: 2, gammaZero: 0.05);
        Assert.Equal(3, block.C);
        var claim = SigmaZeroCommutatorNormClaim.Build(block, k);

        Assert.Equal(expected, claim.Sigma0, precision: 9);
        Assert.True(claim.Residual < 1e-10,
            $"N={N}, k={k}: σ_0={claim.Sigma0:F12}, commutator norm {claim.CommutatorNorm:F12}");
    }

    /// <summary>For the second pair the projector must hold all distances up to 3: hops leave the distance 3 on both sides,
    /// so the projector onto it alone gives a larger norm.</summary>
    [Fact]
    public void ForTheSecondPair_TheProjectorOntoTheOneDistance_IsNotEnough()
    {
        var block = new CoherenceBlock(N: 5, n: 2, gammaZero: 0.05);
        var p = HdSubspaceProjector.Build(block, hammingDistance: 3);
        var pi = p * p.ConjugateTranspose();
        var mh = block.Decomposition.MhTotal;

        Assert.Equal(4.7348183259, (pi * mh - mh * pi).L2Norm(), precision: 9);
        Assert.Equal(3.4222134669, SigmaZeroCommutatorNormClaim.Build(block, k: 2).CommutatorNorm, precision: 9);
    }

    /// <summary>A pair of distances the block does not hold is refused: at c = 1 there is one distance, at c = 3 two pairs.</summary>
    [Fact]
    public void Build_RejectsAPairTheBlockDoesNotHold()
    {
        var c1Block = new CoherenceBlock(N: 3, n: 0, gammaZero: 0.05);
        Assert.Equal(1, c1Block.C);
        Assert.Throws<ArgumentOutOfRangeException>(() => SigmaZeroCommutatorNormClaim.Build(c1Block));

        var c3Block = new CoherenceBlock(N: 5, n: 2, gammaZero: 0.05);
        Assert.Throws<ArgumentOutOfRangeException>(() => SigmaZeroCommutatorNormClaim.Build(c3Block, k: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => SigmaZeroCommutatorNormClaim.Build(c3Block, k: 3));
    }

    /// <summary>The F86 knowledge base surfaces the claim under Tier 1 (derived) for a c=2
    /// block and omits it (null) for a c=1 block.</summary>
    [Fact]
    public void F86KnowledgeBase_ExposesClaim_ForC2_OmitsForC1()
    {
        var c2Kb = new F86KnowledgeBase(new CoherenceBlock(N: 5, n: 1, gammaZero: 0.05));
        Assert.NotNull(c2Kb.SigmaZeroCommutatorNorm);
        Assert.Equal(Tier.Tier1Derived, c2Kb.SigmaZeroCommutatorNorm!.Tier);
        Assert.True(c2Kb.SigmaZeroCommutatorNorm.Residual < 1e-10);

        var c1Kb = new F86KnowledgeBase(new CoherenceBlock(N: 3, n: 0, gammaZero: 0.05));
        Assert.Null(c1Kb.SigmaZeroCommutatorNorm);
    }
}
