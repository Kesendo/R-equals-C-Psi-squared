using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Decomposition;
using RCPsiSquared.Core.F86;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Tests.F86;

/// <summary><see cref="InterChannelWalks"/> against the coupling block itself (<see cref="InterChannelSvd"/>), and the
/// statements of <see cref="SigmaZeroLimitClaim"/>. The exact side is <c>simulations/f86e_inter_channel_limit_gate.py</c>.</summary>
public class InterChannelWalksTests
{
    private static double[] FromTheBlock(int N, int n) =>
        InterChannelSvd.Build(new CoherenceBlock(N, n, gammaZero: 0.05), hd1: 1, hd2: 3).SingularValues.ToArray();

    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(7)]
    [InlineData(8)]
    public void ThePieces_GiveEverySingularValue_AtC2(int N)
    {
        var block = FromTheBlock(N, n: 1);
        var walks = InterChannelWalks.SingularValues(N);

        Assert.Equal(N * (N - 1), walks.Length);
        Assert.Equal(N == 3 ? 3 : walks.Length, block.Length);          // at N = 3 only three coherences differ at three sites
        for (int k = 0; k < block.Length; k++) Assert.Equal(block[k] * block[k], walks[k] * walks[k], 11);
        Assert.Equal(block[0], InterChannelWalks.SigmaZero(N), 12);
    }

    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(7)]
    [InlineData(10)]
    public void TheWholeForm_IsThePiecesAndTwoZeros_EntryByEntry(int N)
    {
        // the order Form gives the states [s; e]: by the bit of s, then by e
        var index = new Dictionary<(int S, int E), int>();
        for (int s = 0; s < N; s++)
            for (int e = 0; e < N; e++)
                if (e != s) index[(s, e)] = index.Count;

        var sum = new int[index.Count, index.Count];
        for (int i = 1; i < N - 1; i++)
        {
            var at = Enumerable.Range(0, i + 1).Select(k => index[(i - k, i + 1)])
                .Concat(Enumerable.Range(0, N - i).Select(k => index[(i + k, i - 1)])).ToArray();
            var piece = InterChannelWalks.Piece(i, N - 1 - i);
            for (int a = 0; a < at.Length; a++)
                for (int b = 0; b < at.Length; b++)
                    sum[at[a], at[b]] += piece[a, b];
        }

        Assert.Equal(sum, InterChannelWalks.Form(N, 1));
    }

    [Theory]
    [InlineData(5, 2)]
    [InlineData(6, 2)]
    [InlineData(7, 3)]
    public void TheWalkerRule_GivesEverySingularValue_InLargerBlocks(int N, int n)
    {
        var block = FromTheBlock(N, n);
        var levels = InterChannelWalks.Levels(InterChannelWalks.Form(N, n)).OrderByDescending(x => x).ToArray();
        Assert.True(block.Length <= levels.Length);
        for (int k = 0; k < levels.Length; k++)
            Assert.Equal(k < block.Length ? block[k] * block[k] : 0.0, levels[k], 11);
    }

    [Fact]
    public void SigmaZero_RisesOnTheMiddlePiece_AndStaysBelowTheLimit()
    {
        double before = 0.0;
        for (int N = 3; N <= 40; N++)
        {
            double middle = InterChannelWalks.SigmaZero(N);
            Assert.True(middle > before, $"N = {N}: {middle:R} after {before:R}");
            Assert.True(middle < InterChannelWalks.LimitC2, $"N = {N}: {middle:R}");
            Assert.Equal(InterChannelWalks.SingularValues(N)[0], middle, 12);
            before = middle;
        }
        Assert.InRange(InterChannelWalks.LimitC2 - before, 1e-8, 1e-6);
    }

    [Fact]
    public void AtN7_TheMiddlePieceHasTheLevelEight_InIntegers()
    {
        var piece = InterChannelWalks.Piece(3, 3);
        int[] v = { 3, 5, 3, 1, 3, 5, 3, 1 };
        for (int i = 0; i < 8; i++)
            Assert.Equal(8 * v[i], Enumerable.Range(0, 8).Sum(j => piece[i, j] * v[j]));
        Assert.Equal(2.0 * Math.Sqrt(2.0), InterChannelWalks.SigmaZero(7), 14);
    }

    [Fact]
    public void FromN9On_NMinus4LevelsLieAboveTheFreeWalks_OnePerInnerPiece()
    {
        foreach (int N in new[] { 9, 12, 25 })
            for (int i = 1; i < N - 1; i++)
                Assert.Equal(i >= 2 && i <= N - 3 ? 1 : 0,
                    InterChannelWalks.Levels(InterChannelWalks.Piece(i, N - 1 - i)).Count(x => x > 8.0 + 1e-9));
    }

    [Theory]
    [InlineData(5, 3)]
    [InlineData(7, 3)]
    [InlineData(8, 3)]
    [InlineData(7, 4)]
    public void LargerBlocks_StayBelowTheBoundFromC2(int N, int c)
    {
        double sigma = FromTheBlock(N, c - 1)[0];
        Assert.True(sigma <= Math.Sqrt(c - 1) * InterChannelWalks.SigmaZero(N) + 1e-12, $"{sigma:R}");
    }

    [Fact]
    public void TheBounds_MeetAtC2_AndLieAboveTheEdgeOfTheFreeWalks()
    {
        Assert.Equal(InterChannelWalks.LimitC2, InterChannelWalks.LimitAtLeast(2), 14);
        Assert.Equal(InterChannelWalks.LimitC2, InterChannelWalks.LimitAtMost(2), 14);
        foreach (int c in new[] { 3, 4, 5, 9 })
        {
            Assert.True(SigmaZeroChromaticityScaling.FreeWalkEdge(c) < InterChannelWalks.LimitAtLeast(c));
            Assert.True(InterChannelWalks.LimitAtLeast(c) < InterChannelWalks.LimitAtMost(c));
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => InterChannelWalks.LimitAtLeast(1));
    }

    [Fact]
    public void SigmaZero_DoesNotReadTheLight()
    {
        double At(double gamma) =>
            InterChannelSvd.Build(new CoherenceBlock(N: 8, n: 1, gammaZero: gamma), 1, 3).Sigma0;
        Assert.Equal(At(0.01), At(0.5), 12);
        Assert.Equal(At(0.01), At(5.0), 12);
    }

    [Fact]
    public void TheClaim_IsTier1Derived_AndStandsInTheKnowledgeBase()
    {
        var claim = new SigmaZeroLimitClaim();
        Assert.Equal(Tier.Tier1Derived, claim.Tier);
        Assert.Equal(2.8628923177, claim.Limit, 10);
        Assert.Equal(0.6985942111, claim.QEpLimit, 10);

        var kb = new F86KnowledgeBase(new CoherenceBlock(N: 5, n: 1, gammaZero: 0.05));
        Assert.Contains(kb.Children.Single(g => g.DisplayName.StartsWith("Tier 1 (derived)")).Children, x => x is SigmaZeroLimitClaim);
    }
}
