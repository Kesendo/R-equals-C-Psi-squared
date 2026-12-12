using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.Foundation;
using RCPsiSquared.Diagnostics.Knowledge;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>From-below gate for <see cref="OneLitSeatKrylovChainClaim"/> and
/// <see cref="OneLitSeatKrylovChainWitness"/>. The Lanczos, Krylov-length and self-partner literals are the committed
/// Python runs' (simulations/results/one_lit_seat_krylov_chain_full.txt, K1; one_lit_seat_centre_line.txt, the
/// self-partner table, there by sympy's real-root isolation and here by Sturm sequences over ℤ[i]), asserted beside the
/// closed forms. The derived-count literals are the closed form's own values (the run's derived column is the same
/// formula); their independent support is the run's R2 rows, the top component holding 2, 4, 8 modes per block in 4,
/// 9, 16 blocks. The exact line counts: 40 = 4 × 10 at N = 3, couplings 3 and 4, is the counter's own on both sides,
/// a second route to the reduction (the run reads 40 on the uniform chain of three); 76, 76, 72 for the Krylov chain
/// 5, 4, 5 at γ = 1, 2, 3, exact here, against the run's 304, 304, 288 for the chain 3, 4, 5, 4 at seat 1 (R1), four
/// times as many.</summary>
public sealed class OneLitSeatKrylovChainClaimTests
{
    private static BigRational R(long num, long den = 1) => new(num, den);

    [Fact]
    public void Lanczos_FromSeat1OfTheUniformChainOfFive_IsTheChainRootTwoRootHalfRootThreeHalves_WithZeroDiagonal()
    {
        var (beta2, alpha) = OneLitSeatKrylovChainWitness.Lanczos(new long[] { 1, 1, 1, 1 }, 1);
        Assert.Equal(new[] { R(2), R(1, 2), R(3, 2) }, beta2);
        Assert.All(alpha, a => Assert.True(a.IsZero));
    }

    [Theory]
    [InlineData(7, new[] { 7, 6, 7, 4, 7, 6, 7 })]
    [InlineData(8, new[] { 8, 8, 6, 8, 8, 6, 8, 8 })]
    [InlineData(9, new[] { 9, 8, 9, 8, 5, 8, 9, 8, 9 })]
    public void KrylovLength_ByEverySeat_IsTheRunsRow_AndF157sGcdLaw(int n, int[] expected)
    {
        var uniform = Enumerable.Repeat(1L, n - 1).ToArray();
        for (int s = 0; s < n; s++)
        {
            int m = OneLitSeatKrylovChainWitness.Lanczos(uniform, s).Beta2.Count + 1;
            Assert.Equal(expected[s], m);
            Assert.Equal(n - SeatCutBlindnessClaim.BlindXy(n, s), m);
        }
    }

    [Theory]
    [InlineData(3, 0, 1, 10, 1)]
    [InlineData(3, 1, 1, 10, 0)]
    [InlineData(5, 1, 7, 10, 0)]
    [InlineData(5, 2, 3, 10, 1)]
    [InlineData(6, 0, 3, 10, 0)]
    [InlineData(6, 0, 7, 10, 2)]
    public void SelfPartners_AreTheCompanionGatesTable(int n, int seat, int num, int den, int expected)
    {
        var uniform = Enumerable.Repeat(1L, n - 1).ToArray();
        Assert.Equal(expected, OneLitSeatKrylovChainWitness.SelfPartners(uniform, seat, num, den));
    }

    [Theory]
    [InlineData(2, 1, 0, 32)]
    [InlineData(4, 1, 0, 144)]
    [InlineData(4, 0, 0, 36)]
    [InlineData(6, 0, 0, 128)]
    [InlineData(6, 1, 0, 512)]
    [InlineData(4, 3, 0, 2304)]
    [InlineData(6, 0, 2, 0)]
    [InlineData(5, 0, 1, 0)]
    [InlineData(3, 2, 1, 0)]
    public void DerivedLineCount_IsTheClosedFormsValues(int m, int blind, int selfs, long expected) =>
        Assert.Equal(expected, OneLitSeatKrylovChainClaim.DerivedLineCount(m, blind, selfs));

    [Fact]
    public void TheHalfSumComponent_MeetsNineBlocksAtM4_AndSixteenAtM6() =>
        Assert.Equal(new[] { 4, 9, 16 }, new[] { 2, 4, 6 }.Select(OneLitSeatKrylovChainClaim.BlocksOfTheHalfSumComponent));

    [Fact]
    public void Ladders_CommuteWithLAtOneLitSeat_Exactly_AndAZzTermBreaksBoth()
    {
        for (int s = 0; s < 4; s++)
        {
            var (phi, sp) = OneLitSeatKrylovChainWitness.LadderResiduals(4, new[] { 1.0, 1.0, 1.0 }, s, 1.0);
            Assert.Equal(0.0, phi);
            Assert.Equal(0.0, sp);
        }
        var (pp, ps) = OneLitSeatKrylovChainWitness.LadderResiduals(5, new[] { 3.0, 4.0, 5.0, 4.0 }, 1, 2.0);
        Assert.Equal(0.0, pp);
        Assert.Equal(0.0, ps);
        var (rp, rs) = OneLitSeatKrylovChainWitness.LadderResiduals(4, new[] { 1.0, 1.0, 1.0 }, 1, 1.0, zz: true);
        Assert.True(rp > 0.0);
        Assert.True(rs > 0.0);
    }

    [Fact]
    public void TheReduction_IsExactAtNThree_FortyIsFourTimesTen()
    {
        foreach (double g in new[] { 1.0, 2.0 })
        {
            Assert.Equal(40, OneLitSeatKrylovChainWitness.ExactLineCount(new[] { 3.0, 4.0 }, 1, g));
            Assert.Equal(10, OneLitSeatKrylovChainWitness.ExactLineCount(new[] { 5.0 }, 0, g));
        }
        var (beta2, alpha) = OneLitSeatKrylovChainWitness.Lanczos(new long[] { 3, 4 }, 1);
        Assert.Equal(new[] { R(25) }, beta2);
        Assert.All(alpha, a => Assert.True(a.IsZero));
    }

    [Fact]
    public void TheKrylovChain_545_CountsExactly_76_76_72_AQuarterOfThePythonReadsOfTheChain3454()
    {
        var (beta2, _) = OneLitSeatKrylovChainWitness.Lanczos(new long[] { 3, 4, 5, 4 }, 1);
        Assert.Equal(new[] { R(25), R(16), R(25) }, beta2);
        Assert.Equal(76, OneLitSeatKrylovChainWitness.ExactLineCount(new[] { 5.0, 4.0, 5.0 }, 0, 1.0));
        Assert.Equal(76, OneLitSeatKrylovChainWitness.ExactLineCount(new[] { 5.0, 4.0, 5.0 }, 0, 2.0));
        Assert.Equal(72, OneLitSeatKrylovChainWitness.ExactLineCount(new[] { 5.0, 4.0, 5.0 }, 0, 3.0));
        Assert.Null(OneLitSeatKrylovChainWitness.ExactLineCount(new[] { 3.0, 4.0, 5.0, 4.0 }, 1, 1.0));
    }

    [Fact]
    public void TheSiteOrder_IsTheRunsOne_TheChain123CountsDifferentlyAtItsTwoEnds()
    {
        // The other exact settings here are reflection-isospectral, so a site order reversed between the Hamiltonian
        // and the light would pass them; this chain is not. At γ = 1 and at seat 0, γ = 2 the literals are the run's
        // double-precision R1 read of the chain 1, 2, 3, inside a clean window. At seat 3, γ = 2, a one-body exceptional
        // point (pure-loss polynomial (y − 1)²(y² − 2y + 9)), the run reads 60 with its nearest other mode 4·10⁻⁹ from
        // the line, and the exact count is 96: the literal there is this counter's own, the case where the
        // double-precision read must not be trusted.
        Assert.Equal(20, OneLitSeatKrylovChainWitness.ExactLineCount(new[] { 1.0, 2.0, 3.0 }, 0, 1.0));
        Assert.Equal(76, OneLitSeatKrylovChainWitness.ExactLineCount(new[] { 1.0, 2.0, 3.0 }, 3, 1.0));
        Assert.Equal(0, OneLitSeatKrylovChainWitness.ExactLineCount(new[] { 1.0, 2.0, 3.0 }, 0, 2.0));
        Assert.Equal(96, OneLitSeatKrylovChainWitness.ExactLineCount(new[] { 1.0, 2.0, 3.0 }, 3, 2.0));
    }

    [Fact]
    public void Witness_Holds_AtFive()
    {
        var w = new OneLitSeatKrylovChainWitness(5);
        Assert.True(w.Holds, w.Summary);
        Assert.Contains("40 = 4 × 10", w.Summary);
    }

    [Fact]
    public void Claim_Is_Registered_With_Its_Three_Typed_Parents()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<OneLitSeatKrylovChainClaim>();
        Assert.Same(registry.Get<SeatCutBlindnessClaim>(), claim.Blind);
        Assert.Same(registry.Get<GreyRoomLadderImagesClaim>(), claim.LadderImages);
        Assert.Same(registry.Get<ChiralKClaim>(), claim.ChiralK);
        Assert.Equal(Tier.Tier1Derived, claim.Tier);
        Assert.Contains("THE_CENTRE_LINE_AT_ONE_SEAT", claim.Anchor);
        Assert.Contains("read, not claimed", claim.Name);
    }
}
