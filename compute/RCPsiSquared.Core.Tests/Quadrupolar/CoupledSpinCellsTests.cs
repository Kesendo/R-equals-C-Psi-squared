using System;
using System.Collections.Generic;
using System.Linq;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;
using Xunit;
using M = RCPsiSquared.Core.Numerics.GaussianRationalMatrix;

namespace RCPsiSquared.Core.Tests.Quadrupolar;

/// <summary>The cell action of coupled spins against the dense generator of two sites, built the other way:
/// the Kronecker sum of the one-site generators (<see cref="GeneratorComposition"/>) plus −i[H, ·] of the
/// gauged two-site Hamiltonian as one matrix (<see cref="QuadrupolarGenerator.CommutatorPart"/>), on every
/// cell, entry by entry, ==. The blocks the sodium witnesses read are symmetric and their ladder factors
/// equal, so they cannot see where a(m)² sits, a column taken for a row, or the side of a local generator;
/// this test can: at spin 3/2 the gauged ladders carry 3 and 4, at spin 2 the one-site generator itself is
/// not symmetric in the gauge, and the diagonal bond is not symmetric in its two sites.</summary>
public class CoupledSpinCellsTests
{
    private static BigRational R(long num, long den) => new(num, den);

    private static GaussianRational[,] Kron(GaussianRational[,] a, GaussianRational[,] b) => M.Sandwich(a, M.Transpose(b));

    private static GaussianRational[,] Site(int twoI, BigRational j0, BigRational j1, BigRational j2, BigRational q, BigRational w) =>
        new QuadrupolarGenerator(SpinSpace.Of(twoI), new QuadrupolarRates(j0, j1, j2), SecularHamiltonian.Of(q, w)).Gauged();

    /// <summary>The two-site setting: rates, splitting and offset per site, a diagonal term on site 0, an
    /// asymmetric diagonal bond read with site 1 first, an Ising term, and a flip-flop.</summary>
    private sealed record Setting(int TwoI, GaussianRational[,] L0, GaussianRational[,] L1, BigRational[] SiteEnergy,
        BigRational[,] BondTable, BigRational IsingA, BigRational FlipB, int[]? Transitions, BigRational[]? Shells);

    private static Setting Make(int twoI, int[]? transitions = null, BigRational[]? shells = null)
    {
        int d = twoI + 1;
        var siteEnergy = Enumerable.Range(0, d).Select(l => R(3 * l * l - 7 * l + 2, 5)).ToArray();
        var table = new BigRational[d, d];
        for (int a = 0; a < d; a++)
            for (int b = 0; b < d; b++) table[a, b] = R(5 * a - 2 * b * b + a * b + 1, 7);     // not symmetric
        return new Setting(twoI,
            Site(twoI, R(5, 3), R(-2, 7), R(11, 5), R(9, 7), R(-4, 3)),
            Site(twoI, R(2, 9), R(13, 6), R(-3, 11), R(-5, 2), R(7, 5)),
            siteEnergy, table, R(-17, 6), R(23, 9), transitions, shells);
    }

    private static CoupledSpinCells Cells(Setting s)
    {
        var space = SpinSpace.Of(s.TwoI);
        return new CoupledSpinCells(space, new[] { s.L0, s.L1 },
            siteTerms: new[] { new CoupledSpinCells.SiteTerm(0, s.SiteEnergy) },
            diagonalBonds: new[]
            {
                new CoupledSpinCells.DiagonalBond(1, 0, s.BondTable),
                CoupledSpinCells.DiagonalBond.Ising(space, 0, 1, s.IsingA),
            },
            flipFlops: new[] { new CoupledSpinCells.FlipFlop(0, 1, s.FlipB, s.Transitions) },
            secularSplittings: s.Shells);
    }

    /// <summary>The dense two-site generator of the same setting, built from matrices.</summary>
    private static GaussianRational[,] Dense(Setting s)
    {
        var space = SpinSpace.Of(s.TwoI);
        int d = space.Levels, dh = d * d;
        var one = M.Identity(d);
        var h = M.Zero(dh);
        for (int a = 0; a < d; a++)
            for (int b = 0; b < d; b++)
                h[d * a + b, d * a + b] = s.SiteEnergy[a] + s.BondTable[b, a] + s.IsingA * space.M(a) * space.M(b);
        var up = space.GaugedIplus();
        var down = space.GaugedIminus();
        if (s.Transitions is { } keep)
            for (int l = 1; l < d; l++)
                if (!keep.Contains(l)) { up[l - 1, l] = GaussianRational.Zero; down[l, l - 1] = GaussianRational.Zero; }
        var flip = M.Scale(M.Add(Kron(up, down), Kron(down, up)), s.FlipB);
        if (s.Shells is { } q)
        {
            BigRational Shell(int state) => q[0] * space.M(state / d) * space.M(state / d) + q[1] * space.M(state % d) * space.M(state % d);
            for (int i = 0; i < dh; i++)
                for (int j = 0; j < dh; j++)
                    if (Shell(i) != Shell(j)) flip[i, j] = GaussianRational.Zero;
        }
        h = M.Add(h, flip);
        return M.Add(GeneratorComposition.KroneckerSum(s.L0, d, s.L1, d), QuadrupolarGenerator.CommutatorPart(h));
    }

    private static int Mismatches(CoupledSpinCells cells, GaussianRational[,] dense)
    {
        int dh = cells.StateCount, bad = 0;
        for (int ket = 0; ket < dh; ket++)
            for (int bra = 0; bra < dh; bra++)
            {
                var image = cells.Apply(new CoupledSpinCells.Cell(ket, bra));
                for (int r = 0; r < dh * dh; r++)
                {
                    var want = dense[r, dh * ket + bra];
                    var got = image.TryGetValue(new CoupledSpinCells.Cell(r / dh, r % dh), out var v) ? v : GaussianRational.Zero;
                    if (got != want) bad++;
                }
                if (image.Values.Any(v => v.IsZero)) bad++;          // the image holds no stored zero
            }
        return bad;
    }

    [Theory]
    [InlineData(3)]    // spin 3/2: the gauged ladders carry 3 and 4, so H is not symmetric in the gauge
    [InlineData(4)]    // spin 2: the one-site generator itself is not symmetric in the gauge
    [InlineData(1)]    // spin 1/2: the trivial gauge
    public void Apply_IsTheDenseGenerator_OnEveryCell(int twoI)
    {
        var s = Make(twoI);
        var dense = Dense(s);
        Assert.Equal(0, Mismatches(Cells(s), dense));
        // from spin 3/2 on the setting is not symmetric, so a transposed convention cannot pass (at spin 1/2 the
        // quadrupolar dissipator vanishes and the gauge is trivial: L = −i[H, ·] with H real symmetric is symmetric)
        if (twoI >= 3) Assert.False(M.AreEqual(dense, M.Transpose(dense)));
    }

    [Fact]
    public void Apply_KeepsOnlyTheListedTransitions_AndTheSecularShells()
    {
        var central = Make(3, transitions: new[] { 2 });
        Assert.Equal(0, Mismatches(Cells(central), Dense(central)));
        var secular = Make(3, shells: new[] { R(5, 2), R(-3, 4) });
        Assert.Equal(0, Mismatches(Cells(secular), Dense(secular)));
        var equal = Make(3, shells: new[] { R(5, 2), R(5, 2) });
        Assert.Equal(0, Mismatches(Cells(equal), Dense(equal)));
        // the filters act: each differs from the full coupling somewhere
        var full = Dense(Make(3));
        Assert.False(M.AreEqual(Dense(central), full));
        Assert.False(M.AreEqual(Dense(secular), full));
        Assert.False(M.AreEqual(Dense(equal), full));
        Assert.False(M.AreEqual(Dense(equal), Dense(secular)));
    }

    [Fact]
    public void MisplacedLadderFactor_IsSeen()
    {
        // the control: the same setting with the ladders' roles swapped in the dense build fails the comparison
        var s = Make(3);
        var space = SpinSpace.Of(3);
        int d = 4, dh = 16;
        var wrongUp = M.Transpose(space.GaugedIminus());      // a(m)² placed on the raising ladder
        var wrongDown = M.Transpose(space.GaugedIplus());
        var h = M.Zero(dh);
        for (int a = 0; a < d; a++)
            for (int b = 0; b < d; b++)
                h[d * a + b, d * a + b] = s.SiteEnergy[a] + s.BondTable[b, a] + s.IsingA * space.M(a) * space.M(b);
        h = M.Add(h, M.Scale(M.Add(Kron(wrongUp, wrongDown), Kron(wrongDown, wrongUp)), s.FlipB));
        var wrong = M.Add(GeneratorComposition.KroneckerSum(s.L0, d, s.L1, d), QuadrupolarGenerator.CommutatorPart(h));
        Assert.True(Mismatches(Cells(s), wrong) > 0);
    }

    [Fact]
    public void Order_IsKept_AndCountsTheLevels()
    {
        var space = SpinSpace.Of(3);
        var gen = Site(3, 1, 2, 3, 5, 7);
        var cells = new CoupledSpinCells(space, new[] { gen, gen, gen },
            diagonalBonds: new[] { CoupledSpinCells.DiagonalBond.Ising(space, 0, 2, R(3, 2)) },
            flipFlops: new[] { new CoupledSpinCells.FlipFlop(0, 1, R(-1, 2)), new CoupledSpinCells.FlipFlop(1, 2, R(2, 3)) });
        Assert.Equal(64, cells.StateCount);
        // the top cell, 3/2 in every ket and −3/2 in every bra: order 3n = 9
        Assert.Equal(9, cells.Order(new CoupledSpinCells.Cell(cells.StateOf(new[] { 0, 0, 0 }), cells.StateOf(new[] { 3, 3, 3 }))));
        // m_ket = (1/2, −1/2, −3/2), m_bra = (3/2, −3/2, 1/2): −1 + 1 − 2
        Assert.Equal(-2, cells.Order(new CoupledSpinCells.Cell(cells.StateOf(new[] { 1, 2, 3 }), cells.StateOf(new[] { 0, 3, 1 }))));
        Assert.Equal(new[] { 1, 2, 3 }, Enumerable.Range(0, 3).Select(k => cells.LevelOf(cells.StateOf(new[] { 1, 2, 3 }), k)));
        int seen = 0;
        for (int ket = 0; ket < 64; ket += 5)
            for (int bra = 0; bra < 64; bra += 3)
            {
                var c = new CoupledSpinCells.Cell(ket, bra);
                foreach (var k in cells.Apply(c).Keys) { Assert.Equal(cells.Order(c), cells.Order(k)); seen++; }
            }
        Assert.True(seen > 1000);
    }

    [Fact]
    public void FlipFlopLadderSquares_SortTheSteps_AtSpinThreeHalves()
    {
        var space = SpinSpace.Of(3);
        var gen = Site(3, 1, 2, 3, 5, 7);
        var cells = new CoupledSpinCells(space, new[] { gen, gen },
            flipFlops: new[] { new CoupledSpinCells.FlipFlop(0, 1, R(1, 1)) });
        long[] Squares(int[] ket, int[] bra) =>
            cells.FlipFlopLadderSquares(new CoupledSpinCells.Cell(cells.StateOf(ket), cells.StateOf(bra)))
                 .Select(x => { Assert.True(x.IsInteger); return (long)x.Numerator; }).OrderBy(x => x).ToArray();
        // ket |1/2, 3/2⟩, bra |3/2, 3/2⟩: only the upper satellite flip-flop on the ket, √3·√3
        Assert.Equal(new long[] { 9 }, Squares(new[] { 1, 0 }, new[] { 0, 0 }));
        // ket |1/2, −1/2⟩: the upper and the lower satellite (√3·√3) and the central flip-flop (2·2)
        Assert.Equal(new long[] { 9, 16 }, Squares(new[] { 1, 2 }, new[] { 0, 0 }));
        // ket |1/2, 1/2⟩: a √3 step either way, satellite on one site and central on the other (√3·2)
        Assert.Equal(new long[] { 12, 12 }, Squares(new[] { 1, 1 }, new[] { 0, 0 }));
        // the bra side: bra |−1/2, −3/2⟩ steps to |−3/2, −1/2⟩ (lower satellites, √3·√3)
        Assert.Equal(new long[] { 9 }, Squares(new[] { 0, 0 }, new[] { 2, 3 }));
        // the top cell: nothing acts
        Assert.Empty(Squares(new[] { 0, 0 }, new[] { 3, 3 }));
    }

    [Fact]
    public void GaugeFactorSquared_IsTheRatioOfTheSquaredWeights_ByHandAtSpinThreeHalves()
    {
        // σ = (1, √3, 2√3, 6) at spin 3/2, written out by hand: σ² = (1, 3, 12, 36)
        var sigma2 = new long[] { 1, 3, 12, 36 };
        var space = SpinSpace.Of(3);
        var gen = Site(3, 1, 2, 3, 0, 0);
        var cells = new CoupledSpinCells(space, new[] { gen, gen });
        var seen = new HashSet<BigRational>();
        for (int ket = 0; ket < 16; ket++)
            for (int bra = 0; bra < 16; bra++)
            {
                var want = new BigRational(sigma2[ket / 4] * sigma2[ket % 4], sigma2[bra / 4] * sigma2[bra % 4]);
                var got = cells.GaugeFactorSquared(new CoupledSpinCells.Cell(ket, bra));
                Assert.Equal(want, got);
                seen.Add(got);
            }
        Assert.True(seen.Count > 10);     // not a constant: the gauge separates the cells
    }

    [Fact]
    public void Construction_RefusesWhatItCannotHold()
    {
        var space = SpinSpace.Of(3);
        var gen = Site(3, 1, 2, 3, 0, 0);
        Assert.Throws<ArgumentException>(() => new CoupledSpinCells(space, Array.Empty<GaussianRational[,]>()));
        Assert.Throws<ArgumentException>(() => new CoupledSpinCells(space, new[] { gen, M.Zero(9) }));
        Assert.Throws<ArgumentException>(() => new CoupledSpinCells(space, new[] { gen, gen },
            flipFlops: new[] { new CoupledSpinCells.FlipFlop(0, 0, R(1, 1)) }));
        Assert.Throws<ArgumentException>(() => new CoupledSpinCells(space, new[] { gen, gen },
            flipFlops: new[] { new CoupledSpinCells.FlipFlop(0, 1, R(1, 1), new[] { 4 }) }));
        Assert.Throws<ArgumentException>(() => new CoupledSpinCells(space, new[] { gen, gen },
            secularSplittings: new[] { R(1, 1) }));
    }
}
