using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Decomposition;
using RCPsiSquared.Core.F86;
using RCPsiSquared.Core.Resonance;

using RCPsiSquared.Core.Knowledge;
namespace RCPsiSquared.Core.Tests.F86;

/// <summary>Tests for the two new F86 findings discovered 2026-05-03 in the OOP-driven
/// exploration: σ_0 chromaticity scaling and F71 mirror invariance of per-bond Q_peak.
/// </summary>
public class F86NewIdeasTests
{
    [Fact]
    public void SigmaZeroChromaticityScaling_FreeWalkEdge_IsTwoSqrtTwoCMinusOne()
    {
        Assert.Equal(2.0 * Math.Sqrt(2.0), SigmaZeroChromaticityScaling.FreeWalkEdge(c: 2), 12);
        Assert.Equal(4.0, SigmaZeroChromaticityScaling.FreeWalkEdge(c: 3), 12);
        Assert.Equal(2.0 * Math.Sqrt(6.0), SigmaZeroChromaticityScaling.FreeWalkEdge(c: 4), 12);
        // Q_EP at the edge
        Assert.Equal(1.0 / Math.Sqrt(2.0), SigmaZeroChromaticityScaling.QEpAtFreeWalkEdge(c: 2), 12);
        Assert.Equal(0.5, SigmaZeroChromaticityScaling.QEpAtFreeWalkEdge(c: 3), 12);
        Assert.Equal(1.0 / Math.Sqrt(6.0), SigmaZeroChromaticityScaling.QEpAtFreeWalkEdge(c: 4), 12);
    }

    [Fact]
    public void SigmaZeroChromaticityScaling_C2N7_StandsAtTheEdge()
    {
        var w = new SigmaZeroScalingWitness(chromaticity: 2, n: 7, gammaZero: 0.05);
        Assert.Equal(2.0, w.NormalisedRatio, 12);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void SigmaZeroChromaticityScaling_NormalisedRatio_GrowsMonotonicallyWithN(int c)
    {
        // σ_0/√(2(c−1)) rises with N at every c and passes 2, the edge of the free walks: at c=2 it stands on it at
        // N=7, at c=3 and c=4 it is still below in this range.
        int[] Ns = c switch
        {
            2 => new[] { 5, 6, 7, 8, 9 },
            3 => new[] { 5, 6, 7, 8 },
            4 => new[] { 7, 8 },
            _ => throw new ArgumentException(),
        };

        var ratios = Ns
            .Select(N => new SigmaZeroScalingWitness(c, N, 0.05).NormalisedRatio)
            .ToArray();

        for (int i = 0; i < ratios.Length - 1; i++)
            Assert.True(ratios[i] < ratios[i + 1],
                $"σ_0/√(2(c−1)) should grow monotonically with N at c={c}: " +
                $"N={Ns[i]}→{ratios[i]:F4}, N={Ns[i + 1]}→{ratios[i + 1]:F4}");

        // c=2 at N=9 is past the edge (2.014).
        Assert.All(ratios, r => Assert.InRange(r, 1.65, 2.05));
    }

    [Theory]
    [InlineData(2, 5)]
    [InlineData(2, 6)]
    [InlineData(3, 5)]
    [InlineData(3, 6)]
    public void F71MirrorInvariance_PerBondQPeak_BitExactSymmetricUnderBondMirror(int c, int N)
    {
        // For every bond pair (b, N−2−b), Q_peak(b) = Q_peak(N−2−b) bit-exactly. This is
        // the F71 spatial-mirror algebraic identity applied to F86's per-bond observable.
        int n = c - 1;
        var block = new CoherenceBlock(N, n, gammaZero: 0.05);
        // Wide grid so Endpoint Q_peak (~2.5) lands inside.
        var qGrid = ResonanceScan.LinearQGrid(0.20, 6.00, 60);
        var curve = new ResonanceScan(block).ComputeKCurve(qGrid);

        double maxDev = F71MirrorInvariance.MaxMirrorDeviation(curve);
        Assert.True(maxDev < 1e-10,
            $"F71 mirror invariance violated at c={c} N={N}: max |Q_peak(b) − Q_peak(N−2−b)| = {maxDev:E3}");
    }

    [Fact]
    public void F86KnowledgeBase_HasNewSigma0ScalingAndF71MirrorClaims()
    {
        var block = new CoherenceBlock(N: 5, n: 1, gammaZero: 0.05);
        var kb = new F86KnowledgeBase(block);

        Assert.NotNull(kb.Sigma0Scaling);
        Assert.NotNull(kb.F71Mirror);
        // the values against the edge are read; the limit at c=2 is SigmaZeroLimitClaim's
        Assert.Equal(Tier.Tier2Empirical, kb.Sigma0Scaling.Tier);
        Assert.Equal(Tier.Tier1Derived, kb.F71Mirror.Tier);
    }

    [Fact]
    public void SigmaZero_C2_N7_EqualsTwoSqrtTwo_BitExact()
    {
        // σ_0(c=2, N=7) = 2√2, read off the block; the integer eigenvector is in InterChannelWalksTests.
        var block = new CoherenceBlock(N: 7, n: 1, gammaZero: 0.05);
        var svd = InterChannelSvd.Build(block, hd1: 1, hd2: 3);
        double delta = svd.Sigma0 - 2.0 * Math.Sqrt(2.0);
        Assert.True(Math.Abs(delta) < 1e-14,
            $"σ_0(c=2, N=7) should equal 2√2 bit-exactly; got Δ = {delta:E2}");

        // Also verify the public helper agrees.
        Assert.True(SigmaZeroChromaticityScaling.VerifySweetSpotIdentity_C2N7(),
            "VerifySweetSpotIdentity_C2N7 should return true at default tolerance.");
        Assert.Equal(2.0 * Math.Sqrt(2.0),
            SigmaZeroChromaticityScaling.SigmaZeroSweetSpotIdentity_C2N7, 15);
    }

    [Fact]
    public void SigmaZero_C3_N7_StaysBelowTheEdge()
    {
        // At c=3 the edge is 4, and σ_0 passes it only between N=17 and N=18.
        var block = new CoherenceBlock(N: 7, n: 2, gammaZero: 0.05);
        var svd = InterChannelSvd.Build(block, hd1: 1, hd2: 3);
        Assert.True(svd.Sigma0 < 4.0,
            $"σ_0(c=3, N=7) = {svd.Sigma0}");
    }

    [Fact]
    public void PerF71OrbitObservation_HasTenWitnessCases_AndFlagsCInversion()
    {
        var obs = new PerF71OrbitObservation();
        Assert.Equal(Tier.Tier2Empirical, obs.Tier);
        Assert.Equal(10, obs.Witnesses.Count);

        // c=2 N=6 has central < flanking
        var c2N6 = obs.Witnesses.First(w => w.Chromaticity == 2 && w.N == 6);
        Assert.Equal(2, c2N6.CentralIndex);
        Assert.True(c2N6.QPeakPerOrbit[2] < c2N6.QPeakPerOrbit[1],
            $"c=2 N=6: central {c2N6.QPeakPerOrbit[2]} should be < flanking {c2N6.QPeakPerOrbit[1]}");

        // c=3 N=6 has central > flanking — the inversion
        var c3N6 = obs.Witnesses.First(w => w.Chromaticity == 3 && w.N == 6);
        Assert.Equal(2, c3N6.CentralIndex);
        Assert.True(c3N6.QPeakPerOrbit[2] > c3N6.QPeakPerOrbit[1],
            $"c=3 N=6: central {c3N6.QPeakPerOrbit[2]} should be > flanking {c3N6.QPeakPerOrbit[1]}");
    }
}
