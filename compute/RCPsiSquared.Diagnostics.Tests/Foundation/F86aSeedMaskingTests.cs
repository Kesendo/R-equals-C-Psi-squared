using System;
using System.Linq;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.BlockSpectrum;
using RCPsiSquared.Core.F89PathK;
using RCPsiSquared.Core.Numerics;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>WHY A GRID OF Q PASSES AN EXCEPTIONAL POINT BY, SHOWN FROM BELOW. The (1,2) coherence block of the
/// uniform XY chain has defective exceptional points on the real axis (<see cref="RealDefectiveSeeds"/>), and a scan
/// that reads the block's eigenvalues at its own grid points finds them simple.
///
/// <para><b>The reason.</b> The coalescing pair parts as √|q − q*|. The F86 sweep reads Q ∈ [0.5, 4] at 121
/// points, a step of 0.0292 in Q, so its nearest point can lie half a step away, and half a step is 0.0073 in
/// q = Q/2 (GLOSSARY, "The coupling ratio q and Q"). There the pair is 0.43γ₀ apart at N = 5 and 0.50γ₀ at N = 9, and
/// another level of the block, one of the other reflection sector, lies nearer to each of the two than its partner
/// does. The eigenvalues at such a point show no pair; the phase rigidity is small there all the same, and the
/// sweep's tallest spikes stand beside these points (<c>docs/proofs/PROOF_F86A_EP_MECHANISM.md</c>, the table).</para>
///
/// <para><b>What finds them on a coarse grid.</b> <see cref="PathKMonodromyScout.FindRealDefectiveByCountChange"/>
/// counts REAL residual roots: across q* two real levels meet and leave the axis, so the integer count jumps by 2
/// however far from q* the two grid points lie, unless a second point in the same step undoes it. It then bisects
/// onto q* (~1e-7) and only there reads the character (RealSeedCensusTests).</para>
///
/// <para>Here one <see cref="EpCharacter"/> reading at the seed confirms the Jordan block, and the pair is followed
/// from there outwards. Run: <c>dotnet test "compute/RCPsiSquared.Diagnostics.Tests" --filter
/// "Category=F86A_MASKING" --logger "console;verbosity=detailed"</c>.</para></summary>
public sealed class F86aSeedMaskingTests
{
    private readonly ITestOutputHelper _out;
    public F86aSeedMaskingTests(ITestOutputHelper o) => _out = o;

    /// <summary>Half a step of the F86 sweep (Q from 0.5 to 4 at 121 points), read in q = Q/2.</summary>
    private const double HalfStep = 3.5 / 120 / 2 / 2;

    private static Matrix<Complex> Block(int n, double q) =>
        Matrix<Complex>.Build.DenseOfArray(SectorBlock.Build(n, 1, 2, new Complex(q, 0)));

    /// <summary>The coalescing pair at q* + offset, followed from the seed: each step takes the two levels nearest to
    /// where the square root carries the pair of the step before. Returned with the distance from each of the two to
    /// the nearest other level (the larger of the two distances).</summary>
    private static (double Gap, double Other) Follow(int n, double qStar, Complex center, double offset, int steps = 13)
    {
        double first = 2e-5, ratio = Math.Pow(offset / first, 1.0 / (steps - 1));
        Complex a = center, b = center;
        Complex[] w = Array.Empty<Complex>();
        int i = 0, j = 0;
        for (int k = 0; k < steps; k++)
        {
            w = Block(n, qStar + first * Math.Pow(ratio, k)).Evd().EigenValues.ToArray();
            Complex mid = 0.5 * (a + b), half = 0.5 * (a - b) * Math.Sqrt(ratio);
            Complex toA = mid + half, toB = mid - half;
            i = Enumerable.Range(0, w.Length).OrderBy(m => (w[m] - toA).Magnitude).First();
            j = Enumerable.Range(0, w.Length).Where(m => m != i).OrderBy(m => (w[m] - toB).Magnitude).First();
            a = w[i];
            b = w[j];
        }
        double Nearest(Complex z) => w.Where((_, m) => m != i && m != j).Min(x => (x - z).Magnitude);
        return ((a - b).Magnitude, Math.Max(Nearest(a), Nearest(b)));
    }

    [Theory]
    [Trait("Category", "F86A_MASKING")]
    [InlineData(5, 1.077615, 0.426, 0.279)]
    [InlineData(9, 0.849011, 0.499, 0.105)]
    public void HalfAGridStepFromTheSeed_ThePairIsPartedAndAnotherLevelLiesNearer(int n, double target, double gap, double other)
    {
        var seed = RealDefectiveSeeds.ForN(n).OrderBy(x => Math.Abs(x.QStar - target)).First();
        var m = Block(n, seed.QStar);
        var near = m.Evd().EigenValues.OrderBy(z => (z - new Complex(seed.LambdaA, 0)).Magnitude).Take(3).ToArray();
        Complex center = 0.5 * (near[0] + near[1]);
        double gap0 = (near[0] - near[1]).Magnitude;
        double radius = Math.Min(0.45 * (near[2] - center).Magnitude, Math.Max(5.0 * gap0, 0.02));
        var reading = EpCharacter.Characterize(m, center, radius, quadPoints: 200);
        _out.WriteLine($"N={n}, seed q* = {seed.QStar:F6}, level {center.Real:F4}: {reading.Kind} " +
                       $"(alg={reading.Algebraic}, geo={reading.Geometric})");
        Assert.Equal(EpCharacter.EpKind.Defective, reading.Kind);

        var (atQuarter, _) = Follow(n, seed.QStar, center, HalfStep / 4);
        var (atHalfStep, otherLevel) = Follow(n, seed.QStar, center, HalfStep);
        _out.WriteLine($"  half a grid step away ({HalfStep:F4} in q): the pair {atHalfStep:F3} apart, another level {otherLevel:F3} away; " +
                       $"at a quarter of that the pair {atQuarter:F3} apart");
        Assert.Equal(gap, atHalfStep, 3);
        Assert.Equal(other, otherLevel, 3);
        Assert.InRange(atHalfStep / atQuarter, 1.9, 2.1);   // a square root: four times the distance, twice the gap
    }
}
