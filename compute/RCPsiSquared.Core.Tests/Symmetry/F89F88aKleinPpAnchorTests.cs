using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Lindblad;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;

namespace RCPsiSquared.Core.Tests.Symmetry;

/// <summary>Verifies the F89 ↔ F88a/F88b bridge anchors: XX, YY bond terms in F88a-Pp,
/// ρ_cc initial state classified by F88bPopcountPairLens(N, 1, 2).</summary>
public class F89F88aKleinPpAnchorTests
{
    [Fact]
    public void F89XxEntry_KleinCell_IsPp()
    {
        Assert.Equal("Pp", F89F88aKleinPpAnchor.F89XxEntry.Cell);
        Assert.Equal(+1, F89F88aKleinPpAnchor.F89XxEntry.Pi2ZEigenvalue);
        Assert.Equal(+1, F89F88aKleinPpAnchor.F89XxEntry.Pi2XEigenvalue);
    }

    [Fact]
    public void F89YyEntry_KleinCell_IsPp()
    {
        Assert.Equal("Pp", F89F88aKleinPpAnchor.F89YyEntry.Cell);
        Assert.Equal(+1, F89F88aKleinPpAnchor.F89YyEntry.Pi2ZEigenvalue);
        Assert.Equal(+1, F89F88aKleinPpAnchor.F89YyEntry.Pi2XEigenvalue);
    }

    [Fact]
    public void Constants_MatchKleinPpEigenvalues()
    {
        Assert.Equal("Pp", F89F88aKleinPpAnchor.F89BondKleinCell);
        Assert.Equal(+1, F89F88aKleinPpAnchor.F89BondPi2ZEigenvalue);
        Assert.Equal(+1, F89F88aKleinPpAnchor.F89BondPi2XEigenvalue);
        Assert.Equal(1, F89F88aKleinPpAnchor.F89InitialStateNp);
        Assert.Equal(2, F89F88aKleinPpAnchor.F89InitialStateNq);
    }

    [Fact]
    public void InitialStateLens_AtN3_IsPopcountMirror()
    {
        var lens = F89F88aKleinPpAnchor.InitialStateLens(N: 3);
        Assert.Equal(ConfigurationKind.PopcountMirror, lens.Kind);
        Assert.Equal(0.0, lens.Alpha, precision: 12);
    }

    [Fact]
    public void InitialStateLens_AtN4_IsKIntermediate()
    {
        var lens = F89F88aKleinPpAnchor.InitialStateLens(N: 4);
        Assert.Equal(ConfigurationKind.KIntermediate, lens.Kind);
        // α = C(4,2) / (2·(C(4,1) + C(4,2))) = 6 / (2·(4+6)) = 6/20 = 0.3
        Assert.Equal(0.3, lens.Alpha, precision: 12);
    }

    [Theory]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(8)]
    public void InitialStateLens_AtNAtLeast5_IsGeneric(int N)
    {
        var lens = F89F88aKleinPpAnchor.InitialStateLens(N);
        Assert.Equal(ConfigurationKind.Generic, lens.Kind);
        Assert.Equal(0.5, lens.Alpha, precision: 12);
    }

    [Fact]
    public void Tier_IsTier1Derived()
    {
        var anchor = new F89F88aKleinPpAnchor(
            new KleinFourCellClaim(),
            new F89TopologyOrbitClosure(new Pi2DyadicLadderClaim()));
        Assert.Equal(Tier.Tier1Derived, anchor.Tier);
    }

    [Fact]
    public void Constructor_NullKleinFourCell_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => new F89F88aKleinPpAnchor(
            null!,
            new F89TopologyOrbitClosure(new Pi2DyadicLadderClaim())));
    }

    [Fact]
    public void Constructor_NullF89_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => new F89F88aKleinPpAnchor(
            new KleinFourCellClaim(),
            null!));
    }

    [Fact]
    public void OtherBondTerms_NonPp_AreCorrectlyDifferentCells()
    {
        // The F87-soft XY (Mp) and YZ (Pm) do not land in Pp.
        var xy = new KleinBilinearEntry(PauliLetter.X, PauliLetter.Y);
        var yz = new KleinBilinearEntry(PauliLetter.Y, PauliLetter.Z);
        Assert.NotEqual("Pp", xy.Cell);
        Assert.NotEqual("Pp", yz.Cell);
    }

    [Theory]
    [InlineData(3, 1.0, 0.0)]
    [InlineData(4, 0.5, 0.5)]
    [InlineData(5, 0.5, 0.5)]
    public void InitialState_LiesInPmAndMm_AndTheGeneratorKeepsEveryCell(int N, double inPm, double inMm)
    {
        var cc = Matrix<Complex>.Build.Dense(1 << N, 1 << N,
            (a, b) => BitOperations.PopCount((uint)a) + BitOperations.PopCount((uint)b) == 3
                      && BitOperations.PopCount((uint)(a ^ b)) % 2 == 1
                      && Math.Min(BitOperations.PopCount((uint)a), BitOperations.PopCount((uint)b)) == 1 ? 1 : 0);
        var cells = Pi2Projection.KleinSplit(cc, N);
        double[] shares = new[] { cells.Pp, cells.Pm, cells.Mp, cells.Mm }
            .Select(m => Math.Pow(m.FrobeniusNorm() / cc.FrobeniusNorm(), 2)).ToArray();
        foreach (var (expected, share) in new[] { 0.0, inPm, 0.0, inMm }.Zip(shares)) Assert.Equal(expected, share, 12);

        // one step of the generator on each cell of a matrix without symmetry stays in that cell
        var h = PauliHamiltonian.XYChain(N, J: 1.0).ToMatrix();
        double[] rates = Enumerable.Range(1, N).Select(l => l / 8.0).ToArray();
        var random = Matrix<Complex>.Build.Random(1 << N, 1 << N, seed: 89);
        var start = Pi2Projection.KleinSplit(random, N);
        foreach (int cell in Enumerable.Range(0, 4))
        {
            var moved = Pi2Projection.KleinSplit(Step(h, rates, Cell(start, cell)), N);
            foreach (int other in Enumerable.Range(0, 4))
                Assert.Equal(other == cell, Cell(moved, other).FrobeniusNorm() > 1e-9);
        }

        static Matrix<Complex> Cell(KleinDecomposition d, int cell) => cell switch { 0 => d.Pp, 1 => d.Pm, 2 => d.Mp, _ => d.Mm };
        static Matrix<Complex> Step(Matrix<Complex> h, double[] rates, Matrix<Complex> rho)
        {
            var step = -Complex.ImaginaryOne * (h * rho - rho * h);
            for (int l = 0; l < rates.Length; l++)
            {
                var z = PauliString.SiteOp(rates.Length, l, PauliLetter.Z);
                step += (Complex)rates[l] * (z * rho * z - rho);
            }
            return step;
        }
    }
}
