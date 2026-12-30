using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Resonance;

namespace RCPsiSquared.Core.Tests.Resonance;

/// <summary>F86 tests for the 4-mode minimal effective model.
///
/// <para>The structural tests verify that the 4-mode scan produces a well-formed K-curve. The
/// numerical ones pin what the four modes carry of the full block's class curves and what they
/// lose (PROOF_F86B_OBSTRUCTION "What's missing for full Tier 1"), read at the first maximum:</para>
/// <list type="bullet">
///   <item><b>Interior</b>: Q_peak 1.90, 1.48, 3.08, 1.71 at N = 5..8 against the full block's 1.48,
///         1.57, 1.60, 1.61; HWHM_left/Q_peak 0.740, 0.743, 0.762, 0.749 against 0.752 to 0.760.</item>
///   <item><b>Endpoint</b>: Q_peak 3.78 (N = 6) and 2.67 (N = 8) against 2.58 and 2.54;
///         HWHM_left/Q_peak 0.655 and 0.621, below the Interior's, where the full block has it above
///         (0.782 and 0.781).</item>
///   <item><b>Height</b>: at the Interior's first maximum the full block's |K| is 2.7, 4.0, 6.8, 8.6
///         times the model's.</item>
///   <item>Past its first maximum the model's curve can rise again: at Q = 4, the grid edge, the
///         Interior at N = 6 and 8 and the Endpoint at N = 5, 7 and 8 are higher than anywhere before.</item>
/// </list>
/// <para>The values are pinned against an independent route: the same four-mode construction in
/// Python (the R-even top pair at even N, see <see cref="RCPsiSquared.Core.Decomposition.FourModeBasis"/>),
/// maximised over t by a dense scan on [0.3, 40] plus bounded Brent:
/// simulations/f86_envelope_second_route.py --fourmode N.</para>
/// <para>Conclusion: the 4-mode minimal effective is a structural witness (probe lives in
/// channel-uniform 2D, EP partners in SVD-top 2D, with cross-coupling carrying bond-position
/// information) but NOT sufficient to reproduce the universal shape numerically. More modes
/// are needed for Tier 1 promotion of the K_class(Q) = f_class(Q/Q_EP) statement.</para>
/// </summary>
public class FourModeResonanceScanTests
{
    [Fact]
    public void KCurve_DefaultGrids_ProducesShapeCompatibleWithFullScan()
    {
        var block = new CoherenceBlock(N: 5, n: 1, gammaZero: 0.05);
        var curve = new FourModeResonanceScan(block).ComputeKCurve();

        Assert.Equal(block.NumBonds, curve.NumBonds);
        Assert.Equal(ResonanceScan.DefaultQGrid().Length, curve.QGrid.Count);
        Assert.Equal(0.20, curve.QGrid[0], 12);
        Assert.Equal(4.00, curve.QGrid[^1], 12);
    }

    [Theory]
    [InlineData(5, BondClass.Interior, 1.9005775355788428, 0.739558136499575)]
    [InlineData(6, BondClass.Interior, 1.4830502975326945, 0.7428423944311909)]
    [InlineData(7, BondClass.Interior, 3.078068625836869, 0.7615384762563832)]
    [InlineData(8, BondClass.Interior, 1.7056518071621507, 0.7488676442885338)]
    [InlineData(6, BondClass.Endpoint, 3.78126359582452, 0.6552834542425083)]
    [InlineData(8, BondClass.Endpoint, 2.674138873664254, 0.6210066490856021)]
    public void FirstMaximum_QPeakAndHwhmRatio(int N, BondClass cls, double qPeak, double hwhmRatio)
    {
        var block = new CoherenceBlock(N, n: 1, gammaZero: 0.05);
        var peak = new FourModeResonanceScan(block).ComputeKCurve().CanonicalPeak(cls);
        Assert.True(Math.Abs(peak.QPeak - qPeak) <= 1e-10, $"N={N} {cls} Q_peak {peak.QPeak:R}");
        Assert.NotNull(peak.HwhmLeftOverQPeak);
        Assert.True(Math.Abs(peak.HwhmLeftOverQPeak!.Value - hwhmRatio) <= 1e-10,
            $"N={N} {cls} HWHM_left/Q_peak {peak.HwhmLeftOverQPeak.Value:R}");
    }

    [Theory]
    [InlineData(6, BondClass.Interior)]
    [InlineData(8, BondClass.Interior)]
    [InlineData(5, BondClass.Endpoint)]
    [InlineData(7, BondClass.Endpoint)]
    [InlineData(8, BondClass.Endpoint)]
    public void FourMode_QPeakBeyondDefaultGrid(int N, BondClass cls)
    {
        var block = new CoherenceBlock(N, n: 1, gammaZero: 0.05);
        var peak = new FourModeResonanceScan(block).ComputeKCurve().Peak(cls);
        Assert.True(peak.QPeak >= 3.99, $"c=2 N={N} {cls} 4-mode peaks at Q={peak.QPeak:R} inside the grid");
    }

    [Fact]
    public void Endpoint_FourMode_N6_PeaksInsideTheGrid()
    {
        var block = new CoherenceBlock(6, n: 1, gammaZero: 0.05);
        var endpoint = new FourModeResonanceScan(block).ComputeKCurve().Peak(BondClass.Endpoint);
        Assert.True(Math.Abs(endpoint.QPeak - 3.7812635958294947) <= 1e-10, $"Q_peak {endpoint.QPeak:R}");
    }

    [Theory]
    [InlineData(5, 2.72)]
    [InlineData(6, 3.95)]
    [InlineData(7, 6.81)]
    [InlineData(8, 8.58)]
    public void Interior_FullBlockOverFourModes_AtTheFirstMaximum(int N, double expected)
    {
        var block = new CoherenceBlock(N, n: 1, gammaZero: 0.05);
        double full = new ResonanceScan(block).ComputeKCurve().CanonicalPeak(BondClass.Interior).KMax;
        double four = new FourModeResonanceScan(block).ComputeKCurve().CanonicalPeak(BondClass.Interior).KMax;
        Assert.Equal(expected, full / four, 2);
    }
}
