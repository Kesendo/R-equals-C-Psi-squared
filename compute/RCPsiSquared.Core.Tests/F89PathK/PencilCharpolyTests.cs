using System;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.F89PathK;
using RCPsiSquared.Core.Numerics;
using Xunit;

namespace RCPsiSquared.Core.Tests.F89PathK;

/// <summary><see cref="PencilCharpoly.Bivariate"/>, read through primes, against the determinant of the matrix
/// A + q·C at single values of q, taken over ℤ[i] by Berkowitz (<see cref="GaussianMatrixCharpoly"/>), which shares no
/// step with it.</summary>
public class PencilCharpolyTests
{
    private const int FirstPrime = 1073741833;                                          // ≡ 1 (mod 4), the first above 2³⁰

    private static void AssertMatchesTheMatrixAtSingleValues(GaussianInteger[,] a, GaussianInteger[,] c)
    {
        int n = a.GetLength(0);
        var chi = PencilCharpoly.Bivariate(a, c);
        Assert.Equal(n + 1, chi.Length);
        Assert.Equal(new[] { GaussianInteger.One }, chi[n]);
        foreach (var q in new GaussianInteger[] { new(0, 0), new(1, 0), new(-1, 0), new(3, 0), new(2, -1), new(-5, 7), new(n + 3, 0) })
        {
            var m = new GaussianInteger[n, n];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) m[i, j] = a[i, j] + q * c[i, j];
            var expected = GaussianMatrixCharpoly.Characteristic(m);
            for (int l = 0; l <= n; l++)
                Assert.Equal(expected[l], chi[l].Reverse().Aggregate(GaussianInteger.Zero, (s, z) => s * q + z));
        }
    }

    private static GaussianInteger[,] Random(Random rng, int n, double fill, BigInteger scale)
    {
        var m = new GaussianInteger[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                m[i, j] = rng.NextDouble() < fill ? new GaussianInteger(rng.Next(-9, 10) * scale, rng.Next(-9, 10) * scale) : GaussianInteger.Zero;
        return m;
    }

    [Theory]
    [InlineData(1, 1.0)]
    [InlineData(2, 0.8)]
    [InlineData(5, 1.0)]
    [InlineData(6, 0.3)]
    [InlineData(9, 0.2)]
    [InlineData(14, 0.25)]
    [InlineData(20, 1.0)]
    public void RandomPencils(int n, double fill)
    {
        var rng = new Random(100 * n + 7);
        for (int trial = 0; trial < 5; trial++)
            AssertMatchesTheMatrixAtSingleValues(Random(rng, n, fill, 1), Random(rng, n, fill, 1));
    }

    [Fact]
    public void EntriesFarBeyondOnePrime()
    {
        var rng = new Random(11);
        AssertMatchesTheMatrixAtSingleValues(Random(rng, 6, 0.7, BigInteger.Pow(10, 30) + 3), Random(rng, 6, 0.7, BigInteger.Pow(10, 21) + 1));
    }

    /// <summary>Entries that are multiples of the first prime vanish there; the other primes carry them.</summary>
    [Fact]
    public void EntriesThatVanishAtAPrime()
    {
        var rng = new Random(12);
        AssertMatchesTheMatrixAtSingleValues(Random(rng, 5, 0.8, FirstPrime), Random(rng, 5, 0.8, 1));
    }

    /// <summary>One entry of ±6·10⁸, in A or in C, real or imaginary: the coefficient lies between half the first prime
    /// and the whole, so one prime gives its size and only a second one its sign.</summary>
    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    public void ACoefficientAtItsBound(int place)
    {
        foreach (int entry in new[] { 600_000_000, -600_000_000 })
        {
            var value = place % 2 == 0 ? new GaussianInteger(entry, 0) : new GaussianInteger(0, entry);
            var a = new[,] { { place < 2 ? value : GaussianInteger.Zero } };
            var c = new[,] { { place < 2 ? GaussianInteger.Zero : value } };
            Assert.Equal(place < 2 ? new[] { -value } : new[] { GaussianInteger.Zero, -value }, PencilCharpoly.Bivariate(a, c)[0]);
        }
    }

    /// <summary>Residues of −1 are the largest there are: every sum of products runs as high as it can.</summary>
    [Theory]
    [InlineData(FirstPrime)]
    [InlineData(1199999993)]
    public void TheLongestSums(int p)
    {
        const int n = 20;
        int[,] dense = new int[n, n], chain = new int[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
            {
                dense[i, j] = (i, j) == (1, 0) ? 1 : -1;
                chain[i, j] = j == n - 1 || i == j + 1 || (i, j) == (0, 0) ? 1 : i == j ? -1 : 0;
            }
        foreach (var m in new[] { dense, chain })
        {
            var exact = new GaussianInteger[n, n];
            var residues = new uint[n * n];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                {
                    exact[i, j] = new GaussianInteger(m[i, j], 0);
                    residues[i * n + j] = m[i, j] < 0 ? (uint)(p - 1) : (uint)m[i, j];
                }
            Assert.Equal(GaussianMatrixCharpoly.Characteristic(exact).Select(z => (int)(((z.Re % p) + p) % p)).ToArray(),
                PencilCharpoly.ModP(residues, n, (uint)p));
        }
    }

    /// <summary>q times a cycle of n sites has det(Λ − q·C) = Λⁿ − qⁿ; with the cycle opened it is nilpotent, Λⁿ. Both
    /// meet zeros on the subdiagonal and need the pivots exchanged.</summary>
    [Fact]
    public void ACycleAndAnOpenChain()
    {
        const int n = 7;
        GaussianInteger[,] zero = new GaussianInteger[n, n], cycle = new GaussianInteger[n, n], open = new GaussianInteger[n, n];
        int[] order = { 3, 0, 5, 1, 6, 2, 4 };
        for (int k = 0; k < n; k++)
        {
            cycle[order[k], order[(k + 1) % n]] = GaussianInteger.One;
            if (k + 1 < n) open[order[k], order[k + 1]] = GaussianInteger.One;
        }
        var chi = PencilCharpoly.Bivariate(zero, cycle);
        Assert.Equal(Enumerable.Repeat(GaussianInteger.Zero, n).Append(new GaussianInteger(-1, 0)).ToArray(), chi[0]);
        for (int l = 1; l < n; l++) Assert.Empty(chi[l]);
        Assert.All(PencilCharpoly.Bivariate(zero, open).Take(n), q => Assert.Empty(q));
        AssertMatchesTheMatrixAtSingleValues(zero, cycle);
        AssertMatchesTheMatrixAtSingleValues(zero, open);
    }
}
