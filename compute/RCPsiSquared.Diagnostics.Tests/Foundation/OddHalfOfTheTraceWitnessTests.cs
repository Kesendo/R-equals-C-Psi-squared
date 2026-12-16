using System.Linq;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The readings of <see cref="OddHalfOfTheTraceWitness"/> (F174, <c>docs/proofs/PROOF_ODD_HALF_OF_THE_TRACE.md</c>):
/// the first odd centred power sum that is not zero, positive in the class and negative in each counter-class.</summary>
public class OddHalfOfTheTraceWitnessTests
{
    private static readonly OddHalfOfTheTraceWitness W = new();
    private readonly ITestOutputHelper _out;

    public OddHalfOfTheTraceWitnessTests(ITestOutputHelper output) => _out = output;

    [Fact]
    public void TheFirstOddPowerSum_HasTheSignTheTheoremGives()
    {
        foreach (var r in W.Readings) _out.WriteLine($"{r.Label}: k = {r.K}, p_k = {r.Value}, expected sign {r.ExpectedSign}");
        Assert.All(W.Readings, r => Assert.True(r.Holds, r.Label));
        // both signs are read, so the reading can fail either way
        Assert.Contains(W.Readings, r => r.ExpectedSign > 0);
        Assert.Contains(W.Readings, r => r.ExpectedSign < 0);
        // orders beyond 3 are read in the class
        Assert.Contains(W.Readings, r => r.ExpectedSign > 0 && r.K == 9);
    }

    [Fact]
    public void ThePowerSum_DoesNotChangeUnderHToMinusH()
    {
        _out.WriteLine($"{W.Reversal.AtH} vs {W.Reversal.AtMinusH}");
        Assert.Equal(W.Reversal.AtH, W.Reversal.AtMinusH);
        Assert.False(W.Reversal.AtH.IsZero);
        Assert.True(W.Holds);
    }

    [Fact]
    public void P3UnderCoolingAndHeating_SplitsByJumpNumber_TheArrowTermIsTheHistoryWithoutAJump()
    {
        foreach (var x in W.Splits)
            _out.WriteLine($"{x.Label}: p3 = {x.P3} = {x.NoJump} + {x.OneJump} + {x.TwoJumps} + {x.ThreeJumps}; closed {x.ClosedNoJump}, arrow {x.Arrow}, field {x.Field}");
        Assert.All(W.Splits, x => Assert.True(x.Holds, x.Label));
        // the first setting: p3 = -48, all of it in the history without a jump
        var first = W.Splits[0];
        Assert.Equal(-48, (int)first.P3.Numerator);
        Assert.True(first.P3.Denominator.IsOne);
        Assert.Equal(first.P3, first.NoJump);
        // the second setting reads both closed forms away from zero, cooling alone on one qubit included
        Assert.False(W.Splits[1].Field.IsZero);
        Assert.False(W.Splits[1].Arrow.IsZero);
    }
}
