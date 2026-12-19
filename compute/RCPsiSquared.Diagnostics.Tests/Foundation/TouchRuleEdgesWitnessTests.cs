using System.Linq;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Split = RCPsiSquared.Core.Symmetry.TouchRuleEdges.Split;
using Place = RCPsiSquared.Core.Symmetry.TouchRuleEdges.Place;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The live witness of <see cref="TouchRuleEdges"/> (docs/proofs/PROOF_TOUCH_RULE_EDGES.md, §2): every class of
/// the hopping bonds on and beside the triangle read with the transport proof's operators on five sites and by counting the
/// orders on the circle with the page's rule per end and halving, the two routes meeting word by word. Every comparison is
/// exact.</summary>
public class TouchRuleEdgesWitnessTests
{
    private static readonly TouchRuleEdgesWitness W = new();

    [Fact]
    public void Everything_Holds() => Assert.True(W.AllHold, W.Summary);

    /// <summary>The two routes meet as polynomials in y on each of the fifteen words (on the three with no end on the walk
    /// the counting of orders is the base 1/8).</summary>
    [Fact]
    public void Routes_MeetOnEveryWord()
    {
        Assert.Equal(15, W.ClassValues.Count);
        foreach (var x in W.ClassValues) Assert.True(x.RoutesMeet, $"{x.Case.Label}: {x.ByOperators} by the operators, {x.ByOrders} by the orders");
    }

    /// <summary>The fourteen instances (hanging at l and at k, the edges l–j and j–k read apart) against the transport
    /// proof's ten fractions, on both routes.</summary>
    [Fact]
    public void Classes_AreTheTransportProofsFractions()
    {
        Assert.Equal(14, W.Classes.Count);
        foreach (var x in W.Classes) Assert.True(x.Holds, $"{x.Place}, {x.Split} ({x.Instance}): {x.ByOperators}, {x.ByOrders} against {x.Expected}");
    }

    /// <summary>The edge l–k with one hop against four by hand: ½∫φ₁ = 7/120 for the detour with the bond, −½∫φ₂ = −1/30
    /// for the word with the direct hop twice, together 1/40, on both routes.</summary>
    [Fact]
    public void EdgeLk_OneAgainstFour_IsSevenOver120LessFourOver120()
    {
        var parts = W.ClassValues.Where(x => x.Case.Split == Split.OneAgainstFour && x.Case.Place == Place.EdgeLk).ToList();
        Assert.Equal(new[] { new BigRational(7, 120), new BigRational(-1, 30) }, parts.Select(x => x.ByOperators).ToArray());
        Assert.Equal(new[] { new BigRational(7, 120), new BigRational(-1, 30) }, parts.Select(x => x.ByOrders).ToArray());
    }

    [Fact]
    public void Operators_ArePhi1AndPhi2OverTwo()
    {
        Assert.Equal(2, W.Operators.Count);
        foreach (var x in W.Operators) Assert.True(x.Holds, $"{x.Label}: {x.Polynomial} against {x.Expected}");
    }

    [Fact]
    public void Weights_AreTheoremBs()
    {
        foreach (var x in W.Weights) Assert.True(x.Holds, $"{x.Place}: {x.Weight} against {x.Expected}");
        Assert.Equal(new[] { 30, 20, 25, 15, 8 }, W.Weights.Select(x => x.Expected).ToArray());
    }

    [Fact]
    public void JointTerms_AndTheHalving()
    {
        Assert.Equal(4, W.Joints.Count);
        foreach (var x in W.Joints) Assert.True(x.Holds, $"{x.Label}: {x.Joint} against {x.Expected}; {x.ValueAgainstTouch}");
        Assert.Equal(3, W.Joints.Count(x => x.Halving != TouchRuleEdgesWitness.Halving.None));
        Assert.True(W.JointZeroOnlyAtOppositeMarks);
    }

    /// <summary>The +2 and the −4 against the class's touch count: 120·(1/24) per class, 10 for the bond's two classes,
    /// 10 − 4 + 2 = 8, Theorem B's weight of the edge l–k.</summary>
    [Fact]
    public void PlusTwo_AndMinusFour()
    {
        Assert.Equal(new BigRational(TouchRuleEdges.JointTermInTheWeight), W.PlusTwo);
        Assert.Equal(new BigRational(TouchRuleEdges.WordPhi2InTheWeight), W.WordPhi2);
        Assert.Equal(new BigRational(TouchRuleEdges.Weight(Place.EdgeLk)),
            2 * 120 * TouchRuleEdges.TouchCount(2) + TouchRuleEdges.WordPhi2InTheWeight + TouchRuleEdges.JointTermInTheWeight);
    }

    /// <summary>Variants of the order route's rule that must miss the fractions: without its halving, without its factor
    /// per end, and halving wherever a hop stands twice in the whole term instead of on its own side, the last on the edge
    /// l–k with one hop against four, where it makes the detour with the bond 7/240.</summary>
    [Fact]
    public void Rule_Variants_Miss()
    {
        Assert.True(W.ControlNoHalvingMisses);
        Assert.True(W.ControlNoFactorPerEndMisses);
        Assert.True(W.ControlHalvingAnywhereMisses);
        Assert.Equal(new BigRational(7, 240), W.HalvingAnywhereDetourLk);
    }

    /// <summary>The joint term by hand: (x − y)²·(1 + 2xy)/3 is 1/3 where the marks coincide, 0 where they stand opposite,
    /// and at y = 1/3 (x − y = 1/3, xy = 2/9) it is (1/9)·(13/9)/3.</summary>
    [Fact]
    public void JointTerm_ByHand()
    {
        Assert.Equal(new BigRational(1, 3), TouchRuleEdges.JointLkOneAgainstFour(0));
        Assert.Equal(BigRational.Zero, TouchRuleEdges.JointLkOneAgainstFour(new BigRational(1, 2)));
        Assert.Equal(new BigRational(13, 243), TouchRuleEdges.JointLkOneAgainstFour(new BigRational(1, 3)));
    }

    /// <summary>The touch count per end: the bond off the triangle's 1/8 less 1/24 per end on the walk.</summary>
    [Fact]
    public void TouchCount_PerEnd()
    {
        Assert.Equal(new BigRational(1, 8), TouchRuleEdges.TouchCount(0));
        Assert.Equal(new BigRational(1, 12), TouchRuleEdges.TouchCount(1));
        Assert.Equal(new BigRational(1, 24), TouchRuleEdges.TouchCount(2));
    }
}
