using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

public class TwoByTwoExceptionalPointWitnessTests
{
    private static readonly TwoByTwoExceptionalPointWitness Default = new();

    [Fact]
    public void EveryRow_JordanOnItsPoint_NoneOneStepOff()
    {
        Assert.Equal(14, Default.Rows.Count);
        Assert.Equal(10, Default.DistinctOnPointMatrices);   // three companions alike, ring = proton, edge = toy
        Assert.All(Default.Rows, r => Assert.True(r.Holds, r.Setting));
        Assert.Equal(3, Default.Rows.Count(r => r.Companion));
    }

    [Fact]
    public void SelfOrthogonality_FollowsTheWriting_AndDiagOneICarriesIt()
    {
        Assert.True(Default.SelfOrthogonalityFollowsTheWriting);
        Assert.True(Default.WritingCarriesSelfOrthogonality);   // (1, −1), vᵀv = 2 → (1, i), vᵀv = 0
        Assert.Contains(Default.Rows, r => r.SelfOrthogonal == false);
        Assert.Contains(Default.Rows, r => r.SelfOrthogonal == true);
    }

    [Fact]
    public void Dimer_SingleExcitationJordan_NoJumpGeneratorSizeThree()
    {
        Assert.True(Default.DimerBlockIsJordan);
        Assert.Equal(new[] { 10, 15, 16, 16 }, Default.DimerNoJumpNullities);
        Assert.True(Default.DimerNoJumpSizeThree);
        Assert.True(Default.Holds);
    }

    [Fact]
    public void Owners_TheToyModelAndQEpLaw_AgreeExactly()
    {
        Assert.True(Default.OwnerToyAgrees);    // TwoLevelEpModel at γ₀ = 1, J = 2, g_eff = 1: discriminant 0.0, centre −4
        Assert.True(Default.QEpLawSitsOnTheToyPoint);   // QEpLaw's 2/g_eff as J: d = 0, a quarter step off not
        Assert.Contains(Default.Rows, r => r.Setting.Contains("owner's point"));
    }

    [Fact]
    public void SodiumChainRow_IsReadOffTheOwnersCells_AndIsThePagesTwoByTwoThere()
    {
        var chain = Assert.Single(Default.Rows, r => r.Setting.StartsWith("the sodium chain's one hole"));
        Assert.True(chain.Holds);
        Assert.True(chain.Closed);   // the plane u ⊗ ℂ² kept by L, at the point and one step off
        Assert.Equal(true, chain.SelfOrthogonal);
        // at the owner's point C₀ − 3J₁ = −51 − 12 = −63, (3n − 1)ω = 35, κ = 3J₁ = 12, by hand from the page's form
        var (kept, pair) = SodiumTopOrdersWitness.HolePair(SodiumTopOrdersWitness.ExceptionalPointModel, new BigRational[] { 1, -1 });
        Assert.True(kept);
        Assert.Equal(new GaussianRational(-63, -47), pair[0, 0]);
        Assert.Equal(new GaussianRational(-12, 0), pair[0, 1]);
        Assert.Equal(new GaussianRational(-12, 0), pair[1, 0]);
        Assert.Equal(new GaussianRational(-63, -23), pair[1, 1]);
        // one step off, J₁ = 5: C₀ − 3J₁ = −54 − 15 = −69, the join −15, d = 225 − 144 ≠ 0
        var (keptOff, off) = SodiumTopOrdersWitness.HolePair(SodiumTopOrdersWitness.OffExceptionalPointModel, new BigRational[] { 1, -1 });
        Assert.True(keptOff);
        Assert.Equal(new GaussianRational(-69, -47), off[0, 0]);
        Assert.Equal(new GaussianRational(-15, 0), off[0, 1]);
        Assert.Equal(new GaussianRational(-15, 0), off[1, 0]);
        Assert.Equal(new GaussianRational(-69, -23), off[1, 1]);
        Assert.Equal(new GaussianRational(81, 0), TwoByTwoExceptionalPointClaim.D(off));
    }

    [Fact]
    public void Law_ScalarAtTheDoubleRoot_IsNoJordanBlock()
    {
        // a scalar 2 × 2 has d = 0 and M₀ = 0: semisimple, the control for the M₀ ≠ 0 half of the rule
        var scalar = new GaussianRational[,] { { new(3, 0), GaussianRational.Zero }, { GaussianRational.Zero, new(3, 0) } };
        Assert.True(TwoByTwoExceptionalPointClaim.D(scalar).IsZero);
        Assert.False(TwoByTwoExceptionalPointClaim.IsJordanBlock(scalar));
    }

    [Fact]
    public void HorizonKappa_IsTheOwners_AtNTwoAndThree_AndNoneBeyond()
    {
        Assert.Equal(4, CoherenceHorizonClaim.CleanTwoByTwoKappa(2));   // Q*(2) = 2/√4 = 1
        Assert.Equal(2, CoherenceHorizonClaim.CleanTwoByTwoKappa(3));   // Q*(3) = 2/√2 = √2
        Assert.Throws<ArgumentOutOfRangeException>(() => CoherenceHorizonClaim.CleanTwoByTwoKappa(4));
    }
}
