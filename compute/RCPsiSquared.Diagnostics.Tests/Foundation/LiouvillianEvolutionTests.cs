using System.Linq;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using ComplexVector = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary><see cref="LiouvillianEvolution"/> on a matrix whose exponential is written down by hand: a rotation, a
/// triangle and a lone rate, their rows interleaved.</summary>
public class LiouvillianEvolutionTests
{
    // rows 0 and 3: v' = (v₃, −v₀) (a rotation); rows 1 and 4: v₁' = −v₁, v₄' = v₁ − 3v₄; row 2: v₂' = −2v₂
    private static Matrix<Complex> L()
    {
        var l = Matrix<Complex>.Build.Dense(5, 5);
        l[0, 3] = 1; l[3, 0] = -1;
        l[1, 1] = -1; l[4, 1] = 1; l[4, 4] = -3;
        l[2, 2] = -2;
        return l;
    }

    [Fact]
    public void ThePartsAreTheOnesThatFeedEachOther()
    {
        var parts = LiouvillianEvolution.Parts(L()).Select(p => string.Join(",", p)).OrderBy(s => s);
        Assert.Equal(new[] { "0,3", "1,4", "2" }, parts);
    }

    [Theory]
    [InlineData(0.0)]
    [InlineData(0.7)]
    [InlineData(4.0)]
    public void TheStateIsTheExponential_AndAnUntouchedPartStaysZero(double t)
    {
        var start = ComplexVector.Build.Dense(new Complex[] { 2, 3, 0, 0, 0 });
        var v = new LiouvillianEvolution(L(), start).At(t);
        var expected = new[] { 2 * System.Math.Cos(t), 3 * System.Math.Exp(-t), 0, -2 * System.Math.Sin(t),
                               1.5 * (System.Math.Exp(-t) - System.Math.Exp(-3 * t)) };
        for (int i = 0; i < 5; i++) Assert.True((v[i] - expected[i]).Magnitude < 1e-14 * 8, $"entry {i}: {v[i]} vs {expected[i]}");
        Assert.Equal(Complex.Zero, v[2]);
    }

    [Fact]
    public void AllEigenvaluesAreThere_TouchedOrNot()
    {
        var found = new LiouvillianEvolution(L(), ComplexVector.Build.Dense(new Complex[] { 2, 0, 0, 0, 0 })).Eigenvalues();
        double distance = HolomorphicFoldIdentityTests.MultisetDist(found,
            new[] { Complex.ImaginaryOne, -Complex.ImaginaryOne, new(-1, 0), new(-3, 0), new(-2, 0) });
        Assert.True(distance < 1e-13, $"set distance {distance:E2}");
    }
}
