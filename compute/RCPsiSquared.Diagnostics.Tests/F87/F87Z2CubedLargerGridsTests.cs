using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.F87;

namespace RCPsiSquared.Diagnostics.Tests.F87;

/// <summary>The whole F87 grid (Klein cell × dephasing letter × y-parity × class) beyond the three anchors: three-letter
/// pairs at N = 6, four-letter pairs at N = 5 and N = 6, each held against its grid at N = 4. A longer chain has
/// more hard pairs and fewer soft ones in the three diagonal cells alone, at k = 4 and not at k = 3. The hard counts under Z are the ones
/// <see cref="DiagonalCellComplementConnectionTests"/> reads exactly, without an eigenvalue.</summary>
public class F87Z2CubedLargerGridsTests
{
    [Fact]
    public void ThreeLetterPairs_AtSixSites_CountAsAtFour() => Assert.Equal(Grid(4, 3), Grid(6, 3));

    [Theory]
    [InlineData(5, 292, 128, 236, 400)]
    [InlineData(6, 356, 320, 172, 208)]
    public void FourLetterPairs_OnlyTheDiagonalCellsMove(int N, int hard0, int hard1, int soft0, int soft1)
    {
        var four = Grid(4, 4);
        var longer = Grid(N, 4);
        foreach (var letter in Letters)
        {
            var cell = HardCellYInversionPattern.DiagonalKleinCellForDephase(letter);
            int first = letter == PauliLetter.Y ? 1 : 0;        // the letter's own y-parity
            Assert.Equal((hard0, hard1, soft0, soft1),
                (longer[(cell, letter, first, TrichotomyClass.Hard)], longer[(cell, letter, 1 - first, TrichotomyClass.Hard)],
                 longer[(cell, letter, first, TrichotomyClass.Soft)], longer[(cell, letter, 1 - first, TrichotomyClass.Soft)]));
            foreach (var key in longer.Keys.Union(four.Keys).Where(k => k.Klein == cell && k.Letter == letter).ToList())
            {
                longer.Remove(key);
                four.Remove(key);
            }
        }
        Assert.Equal(four, longer);
    }

    private static readonly PauliLetter[] Letters = { PauliLetter.Z, PauliLetter.X, PauliLetter.Y };

    private static Dictionary<((int, int) Klein, PauliLetter Letter, int YPar, TrichotomyClass), int> Grid(int N, int k)
    {
        var chain = new ChainSystem(N, J: 1.0, GammaZero: 0.05);
        return Z2HomogeneousKBodyEnumeration.Enumerate(k)
            .SelectMany(pair => Letters.Select(letter => (pair, letter)))
            .AsParallel()
            .Select(x => (x.pair.Klein, x.letter, x.pair.YPar,
                PauliPairTrichotomy.Classify(chain, new[] { x.pair.Term1, x.pair.Term2 }, dephaseLetter: x.letter)))
            .GroupBy(key => key)
            .ToDictionary(g => g.Key, g => g.Count());
    }
}
