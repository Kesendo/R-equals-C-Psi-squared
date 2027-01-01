using System.Linq;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Drive = RCPsiSquared.Diagnostics.Foundation.OneRatioSteadyCurrentWitness.DriveKind;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The live witness of PROOF_ONE_RATIO_STEADY_CURRENT.md. Every assertion is exact (BigRational,
/// ==). The expected values of the page's example are literals; the theorem's checks are read off the
/// independent solve, and each kind of mutation must go red through the same solve.</summary>
public class OneRatioSteadyCurrentWitnessTests
{
    private static BigRational Q(long p, long q = 1) => new(p, q);

    private static BigRational[] Rates(int n) =>
        Enumerable.Range(0, n).Select(l => Q(l + 2, 3 * l + 7)).ToArray();     // 2/7, 3/10, 4/13, ... unequal

    [Fact]
    public void PageExample_ReturnJump_MeetsTheLiteralFractions()
    {
        var w = new OneRatioSteadyCurrentWitness();                           // N = 4, J = 1, γ = (¼, ½, ¼, ½), g = 1, τ = 1
        Assert.Equal(new[] { Q(3, 2), Q(3, 2), Q(2) }, w.Widths);
        Assert.Equal(new[] { Q(0), Q(3, 4), Q(3, 2), Q(5, 2) }, w.Fields);
        Assert.Equal(Q(8, 53), w.OneRatio.Current);
        Assert.Equal(Q(8, 53), w.OneRatio.HoppingValue);
        Assert.Equal(new[] { Q(18, 53), Q(15, 53), Q(12, 53), Q(8, 53) }, w.OneRatio.Occupations);
        Assert.All(w.OneRatio.NeighbourEntries, c => Assert.Equal(new GaussianRational(Q(2, 53), Q(2, 53)), c));
        Assert.Equal(0, w.OneRatio.FarEntriesNotZero);
        Assert.Equal(6, w.OneRatio.FarEntries);
        Assert.True(w.AllHold);
    }

    [Fact]
    public void PageExample_AtTenTimesTheCoupling_AndBetweenTwoBaths()
    {
        var strong = new OneRatioSteadyCurrentWitness(j: Q(10));
        Assert.Equal(Q(800, 3221), strong.OneRatio.Current);
        Assert.True(strong.AllHold);

        var baths = new OneRatioSteadyCurrentWitness(drive: Drive.TwoBaths);
        Assert.Equal(new[] { Q(2), Q(3, 2), Q(2) }, baths.Widths);
        Assert.Equal(Q(8, 27), baths.OneRatio.Current);
        Assert.Equal(new[] { Q(19, 27), Q(15, 27), Q(12, 27), Q(8, 27) }, baths.OneRatio.Occupations);
        Assert.True(baths.AllHold);
    }

    [Theory]
    [InlineData(3, Drive.ReturnJump, 0, 1)]
    [InlineData(3, Drive.TwoBaths, -7, 4)]
    [InlineData(4, Drive.ReturnJump, -7, 4)]
    [InlineData(4, Drive.TwoBaths, 9, 2)]
    [InlineData(5, Drive.ReturnJump, 9, 2)]
    [InlineData(5, Drive.TwoBaths, 0, 1)]
    [InlineData(6, Drive.ReturnJump, 2, 13)]
    [InlineData(6, Drive.TwoBaths, 5, 3)]
    public void OneRatio_GivesTheHoppingValue_NoFarEntry_AndTheClosedForm(int n, Drive drive, long tauNum, long tauDen)
    {
        var w = new OneRatioSteadyCurrentWitness(n, drive, tau: Q(tauNum, tauDen), j: Q(7, 13), gamma: Rates(n), rate: Q(4, 17));
        Assert.True(w.CurrentIsHoppingValue);
        Assert.True(w.NoFarEntry);
        Assert.True(w.NeighbourEntriesAreClosedForm);
        Assert.True(w.OccupationStepsAreClosedForm);
        Assert.True(w.OneRatio.Current.Sign > 0);
        // the control has two ratios: a far entry by part (a); between two baths the current above the value by (d)
        Assert.True(w.Control.FarEntriesNotZero > 0);
        if (drive == Drive.TwoBaths)
            Assert.True((w.Control.Current - w.Control.HoppingValue).Sign > 0);
        Assert.True(w.BridgeHolds);
        Assert.True(w.BridgeFailsWithWrongWidth);
    }

    [Fact]
    public void ReturnJump_TheControlsCurrentCanMeetTheHoppingValue_AndTheWitnessStillHolds()
    {
        // N = 3, τ = 0 at the default rates: the control has the steps (3/2, 0), ratios 1 and 0, a far entry,
        // and its current is its hopping value. The current has no converse with the return jump.
        var w = new OneRatioSteadyCurrentWitness(n: 3, tau: Q(0));
        Assert.Equal(Q(8, 31), w.Control.Current);
        Assert.Equal(Q(8, 31), w.Control.HoppingValue);
        Assert.False(w.ControlCurrentDiffers);
        Assert.True(w.Control.FarEntriesNotZero > 0);
        Assert.True(w.ControlBreaks);
        Assert.True(w.AllHold);
        Assert.Contains("read only", w.Summary);
        Assert.Contains("ALL HOLD", w.Summary);

        // between two baths the same mutation must lift the current above the hopping value
        var baths = new OneRatioSteadyCurrentWitness(n: 3, drive: Drive.TwoBaths, tau: Q(0));
        Assert.True((baths.Control.Current - baths.Control.HoppingValue).Sign > 0);
        Assert.True(baths.AllHold);
    }

    [Fact]
    public void ABondWithoutWidth_IsRejected()
    {
        // return jump, no light on the first two sites: the first bond has no width
        var gamma = new[] { Q(0), Q(0), Q(1, 3), Q(1, 5) };
        Assert.Throws<ArgumentException>(() => new OneRatioSteadyCurrentWitness(n: 4, gamma: gamma));
    }

    [Theory]
    [InlineData(Drive.ReturnJump)]
    [InlineData(Drive.TwoBaths)]
    public void AnotherCouplingOnOneBond_OrATurnedStep_OrTheDriveLeftOutOfTheWidth_Breaks(Drive drive)
    {
        const int n = 4;
        var gamma = Rates(n);
        var rate = Q(4, 17);
        var tau = Q(5, 3);
        var j = Q(7, 13);
        var widths = OneRatioSteadyCurrentWitness.PairWidths(gamma, drive, rate);
        var steps = widths.Select(x => tau * x).ToArray();
        var couplings = Enumerable.Repeat(j, n - 1).ToArray();

        // the chain itself is exact through this door
        var good = OneRatioSteadyCurrentWitness.Read(couplings, OneRatioSteadyCurrentWitness.FieldsFromSteps(steps), gamma, drive, rate);
        Assert.Equal(good.HoppingValue, good.Current);
        Assert.Equal(0, good.FarEntriesNotZero);

        var otherCoupling = (BigRational[])couplings.Clone();
        otherCoupling[1] = j * Q(4, 3);
        var r1 = OneRatioSteadyCurrentWitness.Read(otherCoupling, OneRatioSteadyCurrentWitness.FieldsFromSteps(steps), gamma, drive, rate);
        Assert.NotEqual(r1.HoppingValue, r1.Current);
        Assert.True(r1.FarEntriesNotZero > 0);

        var turned = (BigRational[])steps.Clone();
        turned[n - 2] = -turned[n - 2];
        var r2 = OneRatioSteadyCurrentWitness.Read(couplings, OneRatioSteadyCurrentWitness.FieldsFromSteps(turned), gamma, drive, rate);
        Assert.NotEqual(r2.HoppingValue, r2.Current);
        Assert.True(r2.FarEntriesNotZero > 0);

        var bare = Enumerable.Range(0, n - 1).Select(b => tau * 2 * (gamma[b] + gamma[b + 1])).ToArray();
        var r3 = OneRatioSteadyCurrentWitness.Read(couplings, OneRatioSteadyCurrentWitness.FieldsFromSteps(bare), gamma, drive, rate);
        Assert.NotEqual(r3.HoppingValue, r3.Current);
        Assert.True(r3.FarEntriesNotZero > 0);
    }

    [Theory]
    [InlineData(Drive.ReturnJump)]
    [InlineData(Drive.TwoBaths)]
    public void TheSignOfJOnOneBond_IsAGauge(Drive drive)
    {
        const int n = 4;
        var gamma = Rates(n);
        var rate = Q(4, 17);
        var tau = Q(-7, 4);
        var j = Q(7, 13);
        var widths = OneRatioSteadyCurrentWitness.PairWidths(gamma, drive, rate);
        var fields = OneRatioSteadyCurrentWitness.FieldsFromSteps(widths.Select(x => tau * x).ToArray());
        var couplings = new[] { j, -j, j };
        var r = OneRatioSteadyCurrentWitness.Read(couplings, fields, gamma, drive, rate);
        Assert.Equal(r.HoppingValue, r.Current);
        Assert.Equal(0, r.FarEntriesNotZero);
        Assert.Equal(-r.NeighbourEntries[0], r.NeighbourEntries[1]);
        Assert.Equal(r.NeighbourEntries[0], r.NeighbourEntries[2]);
    }

    [Theory]
    [InlineData(Drive.ReturnJump)]
    [InlineData(Drive.TwoBaths)]
    public void Bridge_TheFullLindbladianActsAsTheEquationsSay_AndNotWithAnotherWidth(Drive drive)
    {
        var w = new OneRatioSteadyCurrentWitness(drive: drive);
        Assert.True(w.BridgeHolds);
        Assert.True(w.BridgeFailsWithWrongWidth);

        // N = 4 as well, through the static door, with unequal everything
        var jb = new[] { Q(7, 13), Q(5, 11), Q(3, 7) };
        var h = new[] { Q(2, 7), Q(-3, 11), Q(9, 13), Q(1, 3) };
        var g = Rates(4);
        Assert.True(OneRatioSteadyCurrentWitness.BridgeMatches(jb, h, g, drive, Q(4, 17)));
        Assert.False(OneRatioSteadyCurrentWitness.BridgeMatches(jb, h, g, drive, Q(4, 17), widthFactor: 1));
    }

    [Fact]
    public void Children_AreLive_AndTheSummarySaysAllHold()
    {
        var w = new OneRatioSteadyCurrentWitness();
        var children = ((IInspectable)w).Children.ToList();
        Assert.Equal(7, children.Count);
        Assert.All(children, c => Assert.Equal(NodeProvenance.Live, c.Provenance));
        Assert.Contains("ALL HOLD", w.Summary);
        Assert.Contains("8/53", w.Summary);
    }

    [Fact]
    public void Constructor_RejectsBadArgs_AndParsesFractions()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new OneRatioSteadyCurrentWitness(n: 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new OneRatioSteadyCurrentWitness(n: 9));
        Assert.Throws<ArgumentOutOfRangeException>(() => new OneRatioSteadyCurrentWitness(j: Q(0)));
        Assert.Throws<ArgumentOutOfRangeException>(() => new OneRatioSteadyCurrentWitness(rate: Q(0)));
        Assert.Equal(Q(-7, 4), OneRatioSteadyCurrentWitness.ParseRational("-7/4"));
        Assert.Equal(Q(2), OneRatioSteadyCurrentWitness.ParseRational("2"));
    }
}
