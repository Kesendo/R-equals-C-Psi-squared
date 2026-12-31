using System.Numerics;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Numerics;

namespace RCPsiSquared.Core.Tests.Numerics;

/// <summary>The band-stored matrix against the dense one: the same entries, the same product, and solutions of
/// (A − shift·1)·x = b and (A − shift·1)†·x = b that satisfy the equation in the dense matrix.</summary>
public class ComplexBandMatrixTests
{
    /// <summary>The band-stored L of a block is the dense L, entry by entry, read as its product with every unit
    /// vector; the comparison is exact, since each entry is the same sum in both.</summary>
    [Theory]
    [InlineData(4, 1, 6)]
    [InlineData(6, 1, 15)]
    [InlineData(5, 2, 30)]
    [InlineData(5, 3, 15)]
    public void TheBandOfABlock_HoldsEveryEntryOfTheDenseMatrix(int N, int n, int width)
    {
        var block = new CoherenceBlock(N, n, gammaZero: 0.05);
        var dense = BlockLDecomposition.BuildUniformLColumnMajorRaw(block, 0.075);
        var band = BlockLDecomposition.BuildUniformLBand(block, 0.075);
        int dim = block.Basis.MTotal;

        Assert.Equal((dim, width, width), (band.Size, band.Lower, band.Upper));
        for (int col = 0; col < dim; col++)
        {
            var unit = new Complex[dim];
            unit[col] = Complex.One;
            Assert.Equal(dense.AsSpan(col * dim, dim).ToArray(), band.Multiply(unit));
        }
    }

    /// <summary>A band with a weak diagonal, so that the factorisation has to exchange rows. LU with partial pivoting
    /// leaves a residual of the order of ε·‖A‖·‖x‖, and the gate is a few ε of that product.</summary>
    [Theory]
    [InlineData(40, 3, 5)]
    [InlineData(200, 12, 7)]
    [InlineData(200, 1, 0)]
    public void Solve_SatisfiesTheEquation_AlsoWhereRowsAreExchanged(int size, int lower, int upper)
    {
        var random = new Random(20261231);
        Complex Draw() => new(random.NextDouble() - 0.5, random.NextDouble() - 0.5);
        var a = new Complex[size, size];
        var band = new ComplexBandMatrix(size, lower, upper);
        for (int row = 0; row < size; row++)
            for (int col = Math.Max(0, row - lower); col <= Math.Min(size - 1, row + upper); col++)
                band.Add(row, col, a[row, col] = row == col && lower > 0 && upper > 0 ? 1e-9 * Draw() : Draw());

        var shift = new Complex(1e-10, -2e-10);
        var factors = band.FactorizeShifted(shift);
        foreach (bool dagger in new[] { false, true })
        {
            var b = Enumerable.Range(0, size).Select(_ => Draw()).ToArray();
            var x = (Complex[])b.Clone();
            factors.Solve(x, dagger);

            Complex Entry(int r, int c) => dagger ? Complex.Conjugate(a[c, r] - (r == c ? shift : 0)) : a[r, c] - (r == c ? shift : 0);
            double residual = 0, normA = 0;
            for (int r = 0; r < size; r++)
            {
                Complex sum = -b[r];
                double row = 0;
                for (int c = 0; c < size; c++) { sum += Entry(r, c) * x[c]; row += Entry(r, c).Magnitude; }
                (residual, normA) = (Math.Max(residual, sum.Magnitude), Math.Max(normA, row));
            }
            double scaled = residual / (normA * x.Max(z => z.Magnitude));
            Assert.True(scaled < 1e-15, $"size {size}, band {lower}+{upper}, dagger={dagger}: residual {scaled:E2} of ‖A‖·‖x‖");
        }
    }

    [Fact]
    public void Add_OutsideTheBand_Throws()
    {
        var band = new ComplexBandMatrix(size: 5, lower: 1, upper: 2);
        Assert.Throws<ArgumentOutOfRangeException>(() => band.Add(3, 1, Complex.One));
        Assert.Throws<ArgumentOutOfRangeException>(() => band.Add(0, 3, Complex.One));
    }
}
