using System.Numerics;
using RCPsiSquared.Core.Lindblad;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;
using Xunit.Abstractions;

namespace RCPsiSquared.Core.Tests.Lindblad;

/// <summary>The generator on the Pauli strings against the matrix on ket and bra that
/// <see cref="PauliDephasingDissipator"/> builds, a route that sees no mask: the eigenvalues, and the norm
/// of the palindrome residual.</summary>
public class PauliStringGeneratorTests
{
    private readonly ITestOutputHelper _out;

    public PauliStringGeneratorTests(ITestOutputHelper output) => _out = output;

    /// <summary>Random strings with random coefficients, unequal rates, each letter; complex coefficients too, where H is
    /// not Hermitian. Both solvers' errors are of the order of ε·‖L‖ times a condition number; the largest distance is
    /// printed.</summary>
    [Theory]
    [InlineData(2, 2, false)]
    [InlineData(3, 3, false)]
    [InlineData(3, 4, true)]
    [InlineData(4, 4, false)]
    [InlineData(4, 5, true)]
    public void ReadsTheSameGeneratorAsTheMatrixOnKetAndBra(int N, int strings, bool complex)
    {
        var random = new Random(20261231 + 10 * N + strings);
        double worst = 0;
        foreach (var letter in new[] { PauliLetter.Z, PauliLetter.X, PauliLetter.Y })
        {
            var gammas = Enumerable.Range(0, N).Select(_ => 0.05 + 0.1 * random.NextDouble()).ToArray();
            var h = Enumerable.Range(0, strings).Select(_ => new PauliTerm(
                Enumerable.Range(0, N).Select(_ => (PauliLetter)random.Next(4)).ToArray(),
                new Complex(random.NextDouble() - 0.5, complex ? random.NextDouble() - 0.5 : 0))).ToArray();

            var dense = PauliDephasingDissipator.Build(new PauliHamiltonian(N, h).ToMatrix(), gammas, letter);
            var masks = new PauliStringGenerator(N, h.Select(t => (PauliMask.FromLetters(t.Letters), t.Coefficient)), gammas, letter);
            var left = dense.Evd().EigenValues.ToList();
            foreach (var value in masks.Eigenvalues())
            {
                var nearest = left.MinBy(z => (z - value).Magnitude);
                worst = Math.Max(worst, (nearest - value).Magnitude);
                left.Remove(nearest);
            }
            Assert.Empty(left);

            double sigma = gammas.Sum();
            double norm = PalindromeResidual.Build(dense, N, sigma, letter).FrobeniusNorm();
            Assert.Equal(norm, masks.PalindromeResidualNorm(sigma), 1e-13 * (1 + norm));
        }
        _out.WriteLine($"N={N}, {strings} strings: the eigenvalues differ by at most {worst:E1}");
        Assert.True(worst < 1e-11, $"an eigenvalue differs by {worst:E1}");
    }

    /// <summary>Two three-letter templates on five sites: six strings, no block above 2⁶ rows, and the blocks hold
    /// every string once.</summary>
    [Fact]
    public void TheStringsFallIntoSmallBlocks()
    {
        var templates = new[] { "XXZ", "ZYY" }.Select(s =>
            new PauliTerm(s.Select(PauliLetterExtensions.FromSymbol).ToArray(), Complex.One)).ToArray();
        var masks = new PauliStringGenerator(5, templates.ChainKBodyStrings(5), Enumerable.Repeat(0.05, 5).ToArray());
        Assert.Equal(Enumerable.Range(0, 1024), masks.Blocks.SelectMany(b => b).Order());
        Assert.InRange(masks.Blocks.Max(b => b.Count), 2, 64);
    }

    /// <summary>The strings of the templates add up to the matrix <see cref="PauliKBodyChainExtensions.ChainKBody"/>
    /// builds from site operators.</summary>
    [Fact]
    public void ChainKBodyStrings_AddUpToTheMatrix()
    {
        const int N = 4;
        var templates = new[] { ("XY", 1.0), ("ZIY", -0.5), ("Y", 0.25) }.Select(t =>
            new PauliTerm(t.Item1.Select(PauliLetterExtensions.FromSymbol).ToArray(), t.Item2)).ToArray();
        var strings = templates.ChainKBodyStrings(N).ToArray();
        Assert.Equal(3 + 2 + 4, strings.Length);
        var sum = new PauliHamiltonian(N, strings.Select(s => new PauliTerm(s.String.ToLetters(N), s.Coefficient)).ToArray());
        Assert.Equal(templates.ChainKBody(N), sum.ToMatrix());
        Assert.Throws<ArgumentException>(() => templates.ChainKBodyStrings(2));
    }
}
