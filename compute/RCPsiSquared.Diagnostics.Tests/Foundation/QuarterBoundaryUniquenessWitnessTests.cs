using System;
using System.Linq;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The live witness for UNIQUENESS_PROOF. The gate is two-sided so it cannot pass
/// trivially: read in the product CΨ, the fold at α=2 must be free of Ψ (spread 0) AND equal ¼, while
/// every OTHER swept order must depend on Ψ (spread &gt; 0); read in the order's own product C·Ψ^(α−1),
/// every order must have a fixed fold; and the discriminant of the α=2 quadratic, taken from its
/// coefficients, must be 1−4CΨ however the product is split into C and Ψ, with two, one and no real
/// fixed points below, at and above ¼.</summary>
public class QuarterBoundaryUniquenessWitnessTests
{
    [Fact]
    public void Constructor_RejectsBadArgs()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new QuarterBoundaryUniquenessWitness(psiLow: 0.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new QuarterBoundaryUniquenessWitness(psiHigh: 1.0));
        Assert.Throws<ArgumentException>(() => new QuarterBoundaryUniquenessWitness(psiLow: 0.5, psiHigh: 0.5));
    }

    [Fact]
    public void AlphaTwo_InTheCoordinateCPsi_IsFreeOfPsi_AndEqualsQuarter()   // Step 6
    {
        var w = new QuarterBoundaryUniquenessWitness(psiLow: 0.3, psiHigh: 0.7);
        var two = w.AtTwo;
        Assert.True(two.Spread < 1e-12, $"in CΨ the α=2 fold must be free of Ψ, spread {two.Spread:E3}");
        Assert.Equal(0.25, two.ThresholdLow, 12);
        Assert.Equal(0.25, two.ThresholdHigh, 12);
    }

    [Fact]
    public void AlphaTwo_IsTheOnlyOrderFreeOfPsi_InTheCoordinateCPsi()   // uniqueness, two-sided
    {
        var w = new QuarterBoundaryUniquenessWitness(psiLow: 0.3, psiHigh: 0.7);
        var freeOfPsi = w.Rows.Where(r => r.Spread < 1e-12).ToList();
        Assert.Single(freeOfPsi);
        Assert.Equal(2.0, freeOfPsi[0].Alpha);
        // every other swept order depends on Ψ there (the other side of the gate)
        foreach (var r in w.Rows.Where(r => r.Alpha != 2.0))
            Assert.True(r.Spread > 1e-3, $"in CΨ α={r.Alpha} must depend on Ψ, spread {r.Spread:E3}");
    }

    [Fact]
    public void EveryOrder_HasAFixedFold_InItsOwnProduct()   // why α=2 is singled out by the coordinate only
    {
        var w = new QuarterBoundaryUniquenessWitness(psiLow: 0.3, psiHigh: 0.7);
        Assert.True(w.Rows.Count > 1);
        foreach (var r in w.Rows)
        {
            Assert.True(r.OwnSpread < 1e-12, $"α={r.Alpha}: C·Ψ^(α−1) at the fold must not depend on Ψ, spread {r.OwnSpread:E3}");
            Assert.Equal(Math.Pow(r.Alpha - 1.0, r.Alpha - 1.0) / Math.Pow(r.Alpha, r.Alpha), r.OwnLow, 12);
            // the coefficient from the tangency conditions reproduces the closed form in CΨ
            foreach (var psi in new[] { 0.3, 0.7 })
            {
                double c = QuarterBoundaryUniquenessWitness.FoldCoefficient(r.Alpha, psi);
                Assert.Equal(QuarterBoundaryUniquenessWitness.CriticalThreshold(r.Alpha, psi), c * psi, 10);
                double rStar = psi / (r.Alpha - 1.0);
                Assert.Equal(1.0, r.Alpha * c * Math.Pow(psi + rStar, r.Alpha - 1.0), 12);   // f′(R*) = 1
            }
        }
    }

    [Theory]
    [InlineData(0.05, 2)]
    [InlineData(0.20, 2)]
    [InlineData(0.30, 0)]
    [InlineData(0.60, 0)]
    public void Discriminant_IsANumberOfTheProduct_AndCountsTheRealFixedPoints(double cpsi, int count)
    {
        foreach (var c in new[] { 1.0, 0.8, 0.65 })   // three splits of the same product
        {
            double psi = cpsi / c;
            Assert.Equal(1.0 - 4.0 * cpsi, QuarterBoundaryUniquenessWitness.Discriminant(c, psi), 12);
            var fixedPoints = QuarterBoundaryUniquenessWitness.RealFixedPoints(c, psi);
            Assert.Equal(count, fixedPoints.Count);
            foreach (var r in fixedPoints)            // each of them solves the recursion itself
                Assert.Equal(r, c * (psi + r) * (psi + r), 10);
        }
    }

    [Theory]
    [InlineData(1.0, 0.25)]
    [InlineData(0.5, 0.5)]
    [InlineData(0.25, 1.0)]
    public void AtTheQuarter_TheTwoFixedPointsAreOne(double c, double psi)   // powers of two, so D is exactly 0
    {
        Assert.Equal(0.0, QuarterBoundaryUniquenessWitness.Discriminant(c, psi));
        double r = Assert.Single(QuarterBoundaryUniquenessWitness.RealFixedPoints(c, psi));
        Assert.Equal(r, c * (psi + r) * (psi + r));
        Assert.Equal(1.0, 2.0 * c * (psi + r));       // the slope there: the fold tangency
    }

    [Fact]
    public void Witness_SurfacesUniquenessAndDiscriminantChildren()
    {
        var labels = ((IInspectable)new QuarterBoundaryUniquenessWitness()).Children.Select(c => c.DisplayName).ToList();
        Assert.Contains(labels, l => l.Contains("only α=2 has a fold free of Ψ"));
        Assert.Contains(labels, l => l.Contains("every α > 1 has a fixed fold in its own product"));
        Assert.Contains(labels, l => l.Contains("discriminant boundary"));
    }
}
