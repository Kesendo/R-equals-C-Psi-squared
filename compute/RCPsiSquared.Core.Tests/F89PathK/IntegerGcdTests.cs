using System;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.F89PathK;
using Xunit;

namespace RCPsiSquared.Core.Tests.F89PathK;

/// <summary><see cref="FoldResultantCertificate.GcdZ"/> against products of known linear factors a·x + b over ℤ, where
/// the gcd is read off the factors.</summary>
public class IntegerGcdTests
{
    private const int FirstPrime = 1073741827, SecondPrime = 1073741831;      // the first two above 2³⁰

    private static BigInteger[] Product(BigInteger content, params (BigInteger A, BigInteger B)[] factors) =>
        factors.Aggregate(new[] { content }, (f, l) =>
        {
            var r = new BigInteger[f.Length + 1];
            for (int i = 0; i < f.Length; i++) { r[i] += f[i] * l.B; r[i + 1] += f[i] * l.A; }
            return r;
        });

    [Fact]
    public void TheSharedFactorComesBack_PrimitiveAndPositive()
    {
        var big = BigInteger.Pow(10, 40);
        var shared = new (BigInteger, BigInteger)[] { (6, big), (6, big), (big + 1, -7), (35, 11) };
        var f = Product(-12, shared.Append((3, 1)).Append((10, 1)).ToArray());
        var g = Product(20, shared.Append((3, -1)).Append((14, big)).Append((-15, 2)).ToArray());
        var gcd = FoldResultantCertificate.GcdZ(f, g);
        var expected = Product(1, shared);                                    // (6x + 10⁴⁰) has content 2, twice
        Assert.Equal(expected.Select(z => z / 4).ToArray(), gcd);
    }

    [Fact]
    public void CoprimePolynomials_HaveGcdOne()
    {
        Assert.Equal(new[] { BigInteger.One }, FoldResultantCertificate.GcdZ(Product(6, (2, 1), (3, 5)), Product(4, (2, -1), (5, 3))));
        Assert.Equal(new[] { BigInteger.One }, FoldResultantCertificate.GcdZ(Product(6, (2, 1)), new BigInteger[] { 6 }));
    }

    /// <summary>The roots 0 and p₁·p₂ fall together at the first two primes, whose lifts agree on a shared factor x;
    /// the division by it says no.</summary>
    [Fact]
    public void AFactorSharedOnlyModuloTheFirstPrimes_IsNotReported()
    {
        var product = new BigInteger(FirstPrime) * SecondPrime;
        Assert.Equal(new[] { BigInteger.One }, FoldResultantCertificate.GcdZ(Product(1, (1, 0)), Product(1, (1, -product))));
        Assert.Equal(new[] { BigInteger.One }, FoldResultantCertificate.GcdZ(Product(1, (1, -product)), Product(1, (1, 0))));
        Assert.Equal(new BigInteger[] { 5, 2 }, FoldResultantCertificate.GcdZ(
            Product(1, (1, 0), (2, 5)), Product(1, (1, -product), (2, 5))));
    }

    /// <summary>A prime dividing both leading coefficients could hide a shared factor: at p₁ the factor p₁·x + 1 is a
    /// constant.</summary>
    [Fact]
    public void AFactorWhoseLeadingCoefficientIsThePrime_IsFound() =>
        Assert.Equal(new BigInteger[] { 1, FirstPrime }, FoldResultantCertificate.GcdZ(
            Product(1, (FirstPrime, 1), (1, 3)), Product(1, (FirstPrime, 1), (1, -3))));

    [Fact]
    public void WithZero_TheOtherComesBack()
    {
        var f = Product(-6, (2, 1), (3, 5));
        var expected = Product(1, (2, 1), (3, 5));
        Assert.Equal(expected, FoldResultantCertificate.GcdZ(f, Array.Empty<BigInteger>()));
        Assert.Equal(expected, FoldResultantCertificate.GcdZ(new[] { BigInteger.Zero }, f));
    }
}
