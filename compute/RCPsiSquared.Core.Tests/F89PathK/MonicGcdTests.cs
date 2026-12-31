using System;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.F89PathK;
using RCPsiSquared.Core.Numerics;
using Xunit;

namespace RCPsiSquared.Core.Tests.F89PathK;

/// <summary><see cref="FoldResultantCertificate.MonicGcd"/> against polynomials written as products of known linear
/// factors, where the gcd is read off the factors.</summary>
public class MonicGcdTests
{
    private static GaussianInteger[] FromRoots(params GaussianInteger[] roots) => roots.Aggregate(
        new[] { GaussianInteger.One }, (f, z) => GaussianPolynomial.Multiply(f, new[] { -z, GaussianInteger.One }));

    [Fact]
    public void TheSharedFactorComesBack_WithCoefficientsFarBeyondOnePrime()
    {
        var big = BigInteger.Pow(10, 40);
        var shared = new GaussianInteger[] { new(big, -big / 3), new(-7, big), new(5, 0), new(5, 0), new(0, -11) };
        var f = FromRoots(shared.Concat(new GaussianInteger[] { new(1, 1), new(2, -9) }).ToArray());
        var g = GaussianPolynomial.Multiply(new GaussianInteger[] { new(3, 4) },
            FromRoots(shared.Concat(new GaussianInteger[] { new(1, -1), new(4, 4), new(8, 0) }).ToArray()));
        Assert.Equal(FromRoots(shared), FoldResultantCertificate.MonicGcd(f, g));
    }

    [Fact]
    public void CoprimePolynomials_HaveGcdOne()
    {
        var f = FromRoots(new(1, 2), new(3, 0));
        Assert.Equal(new[] { GaussianInteger.One }, FoldResultantCertificate.MonicGcd(f, FromRoots(new(1, -2), new(-3, 0))));
    }

    /// <summary>At the first prime p ≡ 1 (mod 4) above 2³⁰ the roots 0 and p fall together, so that prime alone reports
    /// a shared factor that is not there.</summary>
    [Fact]
    public void AFactorSharedOnlyModuloAPrime_IsNotReported()
    {
        const int firstPrime = 1073741833;
        var f = FromRoots(new(0, 0), new(2, 1));
        var g = FromRoots(new(firstPrime, 0), new(2, 1));
        Assert.Equal(FromRoots(new GaussianInteger(2, 1)), FoldResultantCertificate.MonicGcd(f, g));
    }

    /// <summary>The roots 0 and p₁·p₂ fall together at the first two primes alike, so their lifts agree on a shared
    /// factor x; only the division by it says no.</summary>
    [Fact]
    public void AFactorSharedModuloTwoPrimesInARow_IsNotReported()
    {
        var product = new BigInteger(1073741833) * 1073741857;
        var x = FromRoots(new GaussianInteger(0, 0));
        var shifted = FromRoots(new GaussianInteger(product, 0));
        Assert.Equal(new[] { GaussianInteger.One }, FoldResultantCertificate.MonicGcd(x, shifted));
        Assert.Equal(new[] { GaussianInteger.One }, FoldResultantCertificate.MonicGcd(shifted, x));
    }

    /// <summary>With r² ≡ −1 at the first prime the roots i and r fall together under i ↦ r and not under i ↦ −r.</summary>
    [Fact]
    public void AFactorSharedUnderOneEmbeddingOnly_IsNotReported()
    {
        const int firstPrime = 1073741833;
        long r = 0;
        for (long a = 2; r == 0; a++)
        {
            long s = (long)BigInteger.ModPow(a, (firstPrime - 1) / 4, firstPrime);
            if (s * s % firstPrime == firstPrime - 1) r = s;
        }
        var f = FromRoots(new(0, 1), new(5, 5));
        var g = FromRoots(new(r, 0), new(5, 5));
        Assert.Equal(FromRoots(new GaussianInteger(5, 5)), FoldResultantCertificate.MonicGcd(f, g));
    }

    [Fact]
    public void TheGcdWithZero_IsThePolynomialItself_AndAMultipleOfTheFirstPrimeIsNotZero()
    {
        var f = FromRoots(new(1, 2), new(3, 0));
        Assert.Equal(f, FoldResultantCertificate.MonicGcd(f, System.Array.Empty<GaussianInteger>()));
        var g = GaussianPolynomial.Multiply(new GaussianInteger[] { 1073741833 }, FromRoots(new(3, 0), new(4, 0)));
        Assert.Equal(FromRoots(new GaussianInteger(3, 0)), FoldResultantCertificate.MonicGcd(f, g));
    }

    [Fact]
    public void AFirstPolynomialThatIsNotMonic_IsRefused() => Assert.Throws<ArgumentException>(
        () => FoldResultantCertificate.MonicGcd(new GaussianInteger[] { 1, 2 }, new GaussianInteger[] { 1, 1 }));
}
