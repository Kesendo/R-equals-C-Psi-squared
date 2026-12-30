using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Decomposition;
using RCPsiSquared.Core.Resonance;
using Xunit.Abstractions;

namespace RCPsiSquared.Core.Tests.Resonance;

public class MultiKResonanceScanTests(ITestOutputHelper output)
{
    [Fact]
    public void MultiK_C2_N5_MatchesFourModeScan()
    {
        // Sanity check: for c=2, MultiK should give the same K-curve as FourMode (same span).
        var block = new CoherenceBlock(N: 5, n: 1, gammaZero: 0.05);
        var multiCurve = new MultiKResonanceScan(block).ComputeKCurve();
        var fourCurve = new FourModeResonanceScan(block).ComputeKCurve();

        var multiInt = multiCurve.Peak(BondClass.Interior);
        var fourInt = fourCurve.Peak(BondClass.Interior);
        Assert.True(Math.Abs(multiInt.QPeak - fourInt.QPeak) < 0.01,
            $"c=2 N=5 Interior: MultiK={multiInt.QPeak:F4}, Four={fourInt.QPeak:F4}");
    }

    [Theory]
    [InlineData(5, 2)]  // c=3 N=5
    [InlineData(6, 2)]  // c=3 N=6
    [InlineData(7, 2)]  // c=3 N=7
    public void MultiK_C3_KMaxIsExactlyZero_NaiveExtensionFails(int N, int n)
    {
        // PROOF_F86B_OBSTRUCTION Item 2: does the 7-mode multi-k effective reproduce the c=3
        // K-curve? No, K_max is 0; the reason is pinned in
        // MultiK_BondsCarryTheReadMode_OutOfTheModelAtC3.
        var block = new CoherenceBlock(N, n, gammaZero: 0.05);
        Assert.Equal(3, block.C);

        var multiCurve = new MultiKResonanceScan(block).ComputeKCurve();
        var multiInt = multiCurve.Peak(BondClass.Interior);
        var multiEnd = multiCurve.Peak(BondClass.Endpoint);

        output.WriteLine($"c=3 N={N}: multi-k Interior K_max={multiInt.KMax:E2}, Endpoint K_max={multiEnd.KMax:E2}");

        Assert.True(multiInt.KMax < 1e-10,
            $"c=3 N={N} Interior K_max should be ~0 (naive multi-k extension fails); got {multiInt.KMax:E3}");
        Assert.True(multiEnd.KMax < 1e-10,
            $"c=3 N={N} Endpoint K_max should be ~0 (naive multi-k extension fails); got {multiEnd.KMax:E3}");
    }

    /// <summary>Why the model is silent from c = 3 on. Of its modes the reading sees |c_1⟩ alone: the
    /// projected kernel is zero everywhere else. And every bond carries |c_1⟩ out of the model: the
    /// step M_H_per_bond[b]|c_1⟩ is not zero, but beyond |c_1⟩ itself it has no component on the other
    /// modes, so inside the model |c_1⟩ only turns its phase and K = 0. At c = 2, N = 5 the
    /// two inner bonds do reach another mode.</summary>
    [Theory]
    [InlineData(5, 1, 2)]
    [InlineData(5, 2, 0)]
    [InlineData(6, 2, 0)]
    [InlineData(7, 2, 0)]
    [InlineData(7, 3, 0)]
    public void MultiK_BondsCarryTheReadMode_OutOfTheModelAtC3(int N, int n, int bondsThatReachAnotherMode)
    {
        var block = new CoherenceBlock(N, n, gammaZero: 0.05);
        var model = MultiKEffective.Build(block);
        var c1 = model.Basis.BasisMatrix.Column(0);

        for (int i = 0; i < model.Dim; i++)
            for (int j = 0; j < model.Dim; j++)
                if (i != 0 || j != 0)
                    Assert.True(model.SKernelEff[i, j].Magnitude < 1e-12, $"S[{i},{j}] = {model.SKernelEff[i, j]}");
        Assert.True(model.SKernelEff[0, 0].Real > 1.0);

        int reaching = 0;
        for (int b = 0; b < block.NumBonds; b++)
        {
            var step = block.Decomposition.MhPerBond[b] * c1;
            double beyond = Math.Sqrt(Math.Pow(step.L2Norm(), 2) - Math.Pow(model.MhPerBondEff[b][0, 0].Magnitude, 2));
            double onOtherModes = Enumerable.Range(1, model.Dim - 1).Max(i => model.MhPerBondEff[b][i, 0].Magnitude);
            output.WriteLine($"N={N}, n={n}, bond {b}: step beyond |c_1⟩ {beyond:F4}, largest component on another mode {onOtherModes:E2}");
            Assert.True(beyond > 0.5, $"bond {b}: {beyond}");
            if (onOtherModes > 1e-3) reaching++;
            else Assert.True(onOtherModes < 1e-12, $"bond {b}: {onOtherModes:E2}");
        }
        Assert.Equal(bondsThatReachAnotherMode, reaching);
    }
}
