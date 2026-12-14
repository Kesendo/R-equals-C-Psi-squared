using System.Linq;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The sodium chain's coherence order 3n − 2, two holes (<c>experiments/nmr/THE_SODIUM_CHAIN_TOP_ORDERS.md</c>, the top
/// coherence orders), live and exact over ℚ(i): the kinds, the whole block's horizontal mirror and its odd moments at J₀ = 0, the
/// staggered doublons and their graph condition, the doublons on their nucleus under the truncation, and the antisymmetric
/// mixed operator at −s₂.</summary>
public class SodiumTwoHolesWitnessTests
{
    private static readonly SodiumTwoHolesWitness W = new();
    private readonly ITestOutputHelper _out;

    public SodiumTwoHolesWitnessTests(ITestOutputHelper output) => _out = output;

    [Fact]
    public void TheKinds_Counted_KeptApartByH_JoinedByRelaxation_NoSqrtThreeOnTheMixedKind()
    {
        foreach (var k in W.Kinds) _out.WriteLine($"n = {k.N}: {k.Total} = {k.KetKet} + {k.Mixed} + {k.BraBra}");
        foreach (var s in W.Separations) _out.WriteLine($"{s.Name}: leak {s.Leak}, cross H {s.CrossUnderH}, cross L {s.CrossUnderL}, mixed √3 free {s.NoSqrtThreeOnMixed}, √3 on D {s.SqrtThreeOnEveryD}");
        Assert.All(W.Kinds, k => Assert.True(k.Holds));
        Assert.All(W.Separations, s => Assert.True(s.Holds));
    }

    [Fact]
    public void TheWholeBlock_ClosedUnderTheHorizontalMirror_AtJ0ZeroTheSqrtThreeStepsBreakTheOddMomentsWhereJ1AndJ2AreOn()
    {
        foreach (var w in W.Wholes)
            _out.WriteLine($"{w.Name} ({w.Dim}): leak {w.Leak}, mirror {w.HorizontalMirror}, broken at unequal rates {w.MirrorBrokenAtUnequalRates}, offsets {w.MirrorBrokenAtOffsetsPerNucleus}, p3 {w.P3}, Ising p3 {w.IsingP3}, Ising parts {w.IsingParts} closed {w.IsingPartsClosed} p3 zero {w.IsingPartsP3Zero}, J0 = 0: Ising {w.IsingOddZeroAtJ0Zero}, trunc {w.TruncationOddZeroAtJ0Zero}, full p3 {w.FullP3AtJ0Zero} p5 {w.FullP5AtJ0Zero}");
        Assert.All(W.Wholes, w => Assert.True(w.Holds));
    }

    [Fact]
    public void TheStaggeredDoublons_InvariantWhereTheFlipFlopBondsAreBipartiteAndKappaRatesOffsetAgree_BrokenWhereOneDiffers()
    {
        foreach (var s in W.StaggeredReadings)
            _out.WriteLine($"{s.Label}: expected {s.Expected}, invariant {s.Invariant}, gauge {s.OneGaugeFactor}, mean {s.MeanAsStated}, δ² {s.DeltaSquaredAsStated}");
        Assert.All(W.StaggeredReadings, s => Assert.True(s.Holds));
        Assert.True(W.StaggeredHold);
    }

    [Fact]
    public void TheDoublonsOnTheirNucleus_ClosedUnderTheTruncation_NotUnderTheFullCoupling()
    {
        foreach (var x in W.Nuclei)
            _out.WriteLine($"{x.Name}: closed {x.AllClosedUnderTruncation}, means {x.MeansAsStated}, δ² {x.DeltasAsStated}, none closed under full {x.NoneClosedUnderFullCoupling}");
        Assert.All(W.Nuclei, x => Assert.True(x.Holds));
    }

    [Fact]
    public void TheAntisymmetricMixedOperator_AnEigenoperatorAtMinusS2_WhereKHasARepeatedEigenvalue()
    {
        foreach (var a in W.Antisymmetrics) _out.WriteLine($"{a.Label}: expected {a.Expected}, eigen {a.Eigenoperator}, value {a.Value}, as stated {a.ValueAsStated}");
        Assert.All(W.Antisymmetrics, a => Assert.True(a.Holds));
        Assert.Equal(4, W.Antisymmetrics.Count(a => a.Eigenoperator));
    }

    [Fact]
    public void Holds() => Assert.True(W.Holds);
}
