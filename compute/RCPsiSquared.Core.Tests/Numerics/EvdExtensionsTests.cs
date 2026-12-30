using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Numerics;

namespace RCPsiSquared.Core.Tests.Numerics;

public class EvdExtensionsTests
{
    // On this block the solver's own columns are far from length 1, so dividing by the length is a
    // step that does something here.
    [Theory]
    [InlineData(5)]
    [InlineData(6)]
    public void UnitEigenVectors_HaveLengthOne_AndAreStillEigenvectors(int N)
    {
        var decomp = new CoherenceBlock(N: N, n: 1, gammaZero: 1.0).Decomposition;
        Matrix<Complex> L = decomp.D + (Complex)2.0 * decomp.MhTotal;
        var evd = L.Evd();
        var unit = evd.UnitEigenVectors();

        for (int i = 0; i < unit.ColumnCount; i++)
        {
            Assert.True(evd.EigenVectors.Column(i).L2Norm() > 1.5, $"the solver's column {i} is short");
            Assert.Equal(1.0, unit.Column(i).L2Norm(), precision: 12);
            var residual = L * unit.Column(i) - evd.EigenValues[i] * unit.Column(i);
            Assert.True(residual.L2Norm() < 1e-11, $"column {i}: residual {residual.L2Norm():G3}");
        }
    }
}
