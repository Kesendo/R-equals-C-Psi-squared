using System.Linq;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>Turns about Z on single bits widen the sodium chain's two classes at unequal rates
/// (<c>experiments/nmr/THE_SODIUM_CHAIN_UNEQUAL_RATES.md</c>), live and exact over ℚ(i): the letter signs, the phases a turn puts on the
/// jumps, and each member with the elements that serve it and its parts, beside the controls.</summary>
public class SodiumZTurnsWitnessTests
{
    private static readonly SodiumZTurnsWitness W = new();
    private readonly ITestOutputHelper _out;

    public SodiumZTurnsWitnessTests(ITestOutputHelper output) => _out = output;

    [Fact]
    public void TheLetters_AndTheTurnsAsPhasesOnTheJumps()
    {
        Assert.True(W.LetterSigns);
        Assert.True(W.TurnPhases);
    }

    [Fact]
    public void EachMember_ServedByItsTurnsAndNoOther_TheControlsMiss()
    {
        foreach (var m in W.Members)
            _out.WriteLine($"{m.Name}: [{string.Join("; ", m.Serving)}] of {m.Elements.Count}, {m.PartsMissing} of {m.Parts} miss, closed {m.PartsClosed}");
        Assert.True(W.MembersHold);
        Assert.True(W.Holds);
    }
}
