using System;
using System.Linq;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The live witness for the chain part of F167 (<c>experiments/nmr/THE_SODIUM_CHAIN.md</c> and its pages) at
/// two nuclei: the 256 × 256 generator exact over ℚ(i), the coupling read from the spin-3/2
/// matrices, the √3 of the full dipolar coupling carried by a diagonal similarity that makes the
/// generator rational. Every gate is two-sided: the statement holds and its control breaks. The
/// sharp-subspace dimensions are readings at the witness's parameters, pinned against the page's
/// bounds over two primes.</summary>
public class SodiumChainWitnessTests
{
    private static readonly SodiumChainWitness Default = new();

    [Fact]
    public void SharedGradient_PriceIsAnOperator_PatternConservedWithoutH_BrokenByEachTerm()
    {
        Assert.True(Default.SharedPriceIdentityHolds);   // S L S⁻¹ = −L + 2 L_J₀ − {K, ·} at three (J, c), with and without H
        Assert.True(Default.SqrtThreeBreaksSharedIdentity); // the control: a √3 string (IXXX) in H breaks it
        Assert.True(Default.SharedPriceIsAnOperator);    // K a number at c = 0, Σ g_a(2 + 2c Γ_a⊗Γ_a) at c = 1/2
        Assert.True(Default.SignOperatorsCommute);       // the four Γ_a⊗Γ_a commute, with Q too; their product is Q
        Assert.True(Default.PatternConserved);           // X ↦ Γ_a⊗Γ_a X Γ_a⊗Γ_a commutes with L without a Hamiltonian
        Assert.True(Default.HamiltonianBreaksPattern);   // offset, splitting, Ising, central XX+YY part each break it
        Assert.True(Default.SharedGradientHolds);
    }

    [Fact]
    public void Dictionary_SpinOperatorsAreTheStringForms_ReadFromTheSpinMatrices()
    {
        Assert.True(Default.IzMatches);      // I_z = ZI + ½·IZ
        Assert.True(Default.IxMatches);      // I_x = (√3/2)·IX + ½(XX + YY)
        Assert.True(Default.IyMatches);      // I_y = (√3/2)·IY + ½(YX − XY)
        Assert.True(Default.T20Matches);     // T₂₀ = (3/√6)·ZZ
        Assert.True(Default.SqrtThreePartNeeded);
    }

    [Fact]
    public void DipolarCoupling_22Strings_TheEightSqrtThreeOnesExactlyThoseAnticommutingWithQ()
    {
        Assert.Equal(22, Default.DipolarStringCount);
        Assert.Equal(new[] { "IXXX", "IXYY", "IYXY", "IYYX", "XXIX", "XYIY", "YXIY", "YYIX" }, Default.SqrtThreeStrings);
        Assert.True(Default.PartsDisjoint);
        Assert.True(Default.SqrtThreeAreTheQAnticommuting);  // and NOT those anticommuting with ZZ₁ alone
        Assert.Equal(new[] { "IXIX", "IYIY" }, Default.SatelliteSatelliteStrings);
        Assert.True(Default.SatelliteSatelliteAnticommuteWithEach);
        Assert.True(Default.CouplingsReal);
    }

    [Fact]
    public void Truncations_AreTheShellProjections_AndDiffer()
    {
        Assert.True(Default.UnequalTruncationIsShellProjection);
        Assert.True(Default.EqualTruncationIsShellProjection);
        Assert.True(Default.TruncationsDiffer);
        Assert.True(Default.DictionaryHolds);
    }

    [Fact]
    public void Lemma_HoldsEntryByEntry_ForIsingAndBothTruncations()
    {
        Assert.True(Default.LemmaIsingPerNucleus);
        Assert.True(Default.LemmaIsingIdentical);
        Assert.True(Default.LemmaUnequal);
        Assert.True(Default.LemmaEqual);
        Assert.True(Default.LemmaHolds);
    }

    [Fact]
    public void Lemma_TheSqrtThreeStringsBreakIt()
    {
        Assert.True(Default.SqrtThreeStringsBreakLemma);
    }

    [Fact]
    public void Ladder_IsingAndUnequalKeepBrightness_TheEqualTruncationMovesIt()
    {
        Assert.True(Default.IsingKeepsBrightness);
        Assert.True(Default.UnequalKeepsBrightness);
        Assert.False(Default.EqualKeepsBrightness);
    }

    [Fact]
    public void Ladder_EveryBrightSetBlockPairsAboutItsOwnRung_AndAboutNoNeighbour()
    {
        var perNucleus = new[] { (Default.J0, Default.J1, Default.J2), SodiumChainWitness.SecondNucleusRates };
        var identical = new[] { (Default.J0, Default.J1, Default.J2), (Default.J0, Default.J1, Default.J2) };
        foreach (var (blocks, rates) in new[] { (Default.IsingBlocks, perNucleus), (Default.UnequalBlocks, identical) })
        {
            Assert.Equal(4, blocks.Count);
            Assert.All(blocks, b =>
            {
                Assert.Equal(64, b.Size);
                Assert.Equal(SodiumChainMirrorLadderClaim.TwiceCentre(rates, b.BrightMask), b.TwoS);
                Assert.True(b.Pairs, $"block {b.Label} does not pair about its rung");
                Assert.All(b.Neighbours, n => Assert.False(n.Pairs, $"block {b.Label} pairs about the neighbour 2s = {n.TwoS}"));
            });
        }
        // rates per nucleus: four distinct rungs, up to 2ⁿ
        Assert.Equal(4, Default.IsingBlocks.Select(b => b.TwoS).Distinct().Count());
        Assert.True(Default.LadderHolds);
    }

    [Fact]
    public void FullCoupling_FarSpanAtJ0Zero_IsQAlone_AndEmptyWithTheJ0Jumps()
    {
        Assert.Equal(new[] { "ZZZZ" }, Default.FarSpanAtJ0Zero);
        Assert.Equal(0, Default.FarSpanWithJ0Jumps);
        Assert.True(Default.RestCommutesWithQ);
        Assert.True(Default.SqrtThreeAnticommutesWithQ);
    }

    [Fact]
    public void FullCoupling_GlobalMirrorBreaks_ByBothRoutes_AtSqrtThreeAndAtTheStandIn()
    {
        Assert.True(Default.SimilarityIsRational);
        Assert.Equal(72, Default.TwoSigma);
        Assert.Equal(1, Default.NearKernel);
        Assert.Equal(0, Default.FarKernel);
        Assert.Equal(1, Default.NearKernelAtC);
        Assert.Equal(0, Default.FarKernelAtC);
        Assert.False(Default.CharpolyPairsAboutSigma);
    }

    [Fact]
    public void FullCoupling_Control_TheEqualTruncationAtJ0Zero_PairsByBothRoutes()
    {
        Assert.Equal(Default.ControlNearKernel, Default.ControlFarKernel);
        Assert.True(Default.ControlCharpolyPairs);
        Assert.True(Default.GlobalBreakHolds);
    }

    [Fact]
    public void Readings_SharpSubspaces_MeetThePagesBounds_AndPairAsThePageReads()
    {
        Assert.Equal(new[] { 24, 128, 24 }, Default.EqualSharp.Select(h => h.Dimension));
        Assert.All(Default.EqualSharp, h => Assert.True(h.Pairs));
        Assert.Equal(new[] { 10, 12, 1 }, Default.FullSharp.Select(h => h.Dimension));
        Assert.Equal(new bool?[] { false, true, true }, Default.FullSharp.Select(h => h.Pairs));   // K₀ fails, proved on the page
        Assert.Equal(4, Default.SqrtThreeRank);
        Assert.Equal(new[] { 5, 12, 1 }, Default.FullKernelHull.Select(h => h.Dimension));
        Assert.All(Default.FullKernelHull, h => Assert.True(h.Pairs));                             // the proposition, every rung
        Assert.Equal(new[] { 64, 128, 64 }, Default.EqualSharp.Select(h => h.CellCount));
        Assert.Equal(new long[] { 72, 108, 144 }, Default.EqualSharp.Select(h => h.TwoS));
        Assert.True(Default.K0BeyondU0MatchesPage);
        Assert.True(Default.HullsInvariant);
    }

    [Fact]
    public void AnotherPoint_TheGatesHold_TheStandInBreaksForAnyCoefficient_TheReadingsRepeat()
    {
        // the page's second rate point (8, 6, 2); another coupling sign and size; a negative stand-in
        var w = new SodiumChainWitness(8, 6, 2, -3, -2);
        Assert.True(w.DictionaryHolds);
        Assert.True(w.LemmaHolds);
        Assert.True(w.SqrtThreeStringsBreakLemma);
        Assert.True(w.LadderHolds);
        Assert.True(w.GlobalBreakHolds);
        Assert.Equal(w.TwoSigma, SodiumChainMirrorLadderClaim.TwiceRung(2, 0, 0, 6, 2));
        Assert.Equal(new[] { 24, 128, 24 }, w.EqualSharp.Select(h => h.Dimension));
        Assert.Null(w.K0BeyondU0MatchesPage);   // the page states the quotient at its own point only
        Assert.True(w.HullsInvariant);
        Assert.True(w.CellRouteHolds);
    }

    [Fact]
    public void CellRoute_EachChildsBuilderMeetsThisGeneratorInEveryEntry_AndTheCouplingAtDPlusOneDoesNot()
    {
        // the 256 × 256 generator at the Ising coupling, both truncations and the full coupling (√3 in the frame Φ), built a
        // second way through Core's CoupledSpinCells by the top-orders child's builder, and the Ising coupling once more by the
        // Ising child's from Z strings, compared entry by entry after the rational similarity
        Assert.Equal(5, Default.CellRoute.Count);
        Assert.Contains("Z strings", Default.CellRoute[4].Coupling);
        Assert.All(Default.CellRoute, r => Assert.Equal(0, r.EntriesThatDiffer));
        Assert.All(Default.CellRoute, r => Assert.True(r.ControlEntriesThatDiffer > 0));
        Assert.True(Default.CellRouteHolds);
    }

    [Fact]
    public void Explicit_E1AndE2_LieInUmAtEveryParameter_AndAreTheSharpSpacesHere()
    {
        Assert.Equal(12, Default.E1Dimension);
        Assert.Equal(1, Default.E2Dimension);
        Assert.True(Default.E1InOneBrightCells);
        Assert.True(Default.E2InTwoBrightCells);
        Assert.True(Default.E1InvariantUnderEveryPiece);   // each parameter piece alone, so at every parameter
        Assert.True(Default.E2InvariantUnderEveryPiece);
        Assert.True(Default.E1InSqrtThreeKernel);
        Assert.True(Default.E2InSqrtThreeKernel);
        Assert.True(Default.E2OnItsRung);                  // L·E₂ = −6(J₀ + J₁ + J₂)·E₂
        Assert.True(Default.ExplicitAreTheSharpSpacesHere);
        Assert.True(Default.ExplicitHolds);
    }

    [Fact]
    public void Explicit_Controls_RatesPerNucleusBreakBoth_TheExchangeSymmetricPartnersLeaveTheKernel()
    {
        Assert.True(Default.E1BreaksWithRatesPerNucleus);
        Assert.True(Default.E2BreaksWithRatesPerNucleus);
        Assert.True(Default.E1TopBlockKeepsRatesPerNucleus);
        Assert.True(Default.SymmetricPartnersKeepRationalCoupling);   // the kernel check bites: same coupling leg, outside V
        Assert.True(Default.SymmetricPartnersLeaveSqrtThreeKernel);
        Assert.True(Default.BareColumnBreaksRationalCoupling);        // the invariance check bites on a Hamiltonian piece
        Assert.True(Default.UnequalSplittingBreaksBoth);              // the scope: identical nuclei, one offset, equal splittings
        Assert.True(Default.UnequalOffsetBreaksBoth);
    }

    [Fact]
    public void Resonance_AtQEqualsD_TheSqrtThreeCouplingItselfIsAModeOfK1OutsideV_PairedAboutTheRungButNotByS()
    {
        Assert.True(Default.SqrtThreePartCommutesAtResonance);
        Assert.True(Default.SplittingAloneDoesNotCommute);        // so the plane q = d and nothing else
        Assert.True(Default.ResonantModesInOneBrightCells);
        Assert.True(Default.ResonantModesAreEigenoperators);      // includes the control: the splitting alone moves them
        Assert.Equal((GaussianRational)(BigRational)(-3 * (6 + 2 * 4 + 2)), Default.ResonantRateT);
        Assert.Equal((GaussianRational)(BigRational)(-3 * (6 + 2 * 4 + 3 * 2)), Default.ResonantRateB);
        Assert.True(Default.ResonantModesPairAboutRung);
        Assert.True(Default.ResonantModesOutsideKernel);
        Assert.True(Default.SDoesNotKeepResonantPair);
        Assert.True(Default.ResonanceHolds);
        // readings at q = d: K₁ = E₁ ⊕ ⟨T, B⟩ is two larger than U₁ = E₁, K₂ = U₂ = E₂, and K₁ still pairs about −s₁
        Assert.Equal(new[] { 14, 1 }, Default.ResonantSharp.Skip(1).Select(h => h.Dimension));
        Assert.Equal(new[] { 12, 1 }, Default.ResonantKernelHull.Skip(1).Select(h => h.Dimension));
        Assert.Equal(new bool?[] { true, true }, Default.ResonantSharp.Skip(1).Select(h => h.Pairs));
        Assert.True(Default.HullsInvariant);
    }

    [Fact]
    public void TwoBrightHullIsTheKernels_AndOnQEqualsDK1PairsAtJ1ZeroAndAtJ1J2Zero()
    {
        Assert.True(Default.RestNeverTakesTwoBrightToOne);
        Assert.True(Default.SqrtThreeTakesTwoBrightToOne);           // the control
        Assert.True(Default.SqrtThreeTakesTwoBrightOnlyToOne);
        Assert.True(Default.SqrtThreeImagesDisjointOnTwoBright);
        Assert.True(Default.SqrtThreeImagesMeetOnOneBright);          // the control: the one-bright door T comes through
        Assert.True(Default.TwoBrightHullIsTheKernels);
        Assert.True(Default.J0RatesAreTheRungOnEveryCell);
        Assert.True(Default.J1RatesAreNotScalarOnCells);              // the control
        Assert.True(Default.TwoBrightControlsFire);
        Assert.True(Default.TwoBrightAndRungGateHolds);
        // q = d with J₁ = 0: K₁ = U₁ ⊕ ⟨T, B⟩ (two larger, ⟨T, B⟩ ∩ V = 0 by gate 7), K₂ = U₂, and K₁ pairs about −s₁
        Assert.Equal(new[] { 46, 5 }, Default.ResonantSharpAtJ1Zero.Skip(1).Select(h => h.Dimension));
        Assert.Equal(new[] { 44, 5 }, Default.ResonantKernelHullAtJ1Zero.Skip(1).Select(h => h.Dimension));
        Assert.Equal(new bool?[] { true, true }, Default.ResonantSharpAtJ1Zero.Skip(1).Select(h => h.Pairs));
        // q = d with J₁ = J₂ = 0: the gap is four, and every K_m pairs because the rates are the rung on each cell
        Assert.Equal(new[] { 76, 6 }, Default.ResonantSharpAtJ1J2Zero.Skip(1).Select(h => h.Dimension));
        Assert.Equal(new[] { 72, 6 }, Default.ResonantKernelHullAtJ1J2Zero.Skip(1).Select(h => h.Dimension));
        Assert.Equal(new bool?[] { true, true, true }, Default.ResonantSharpAtJ1J2Zero.Select(h => h.Pairs));
        Assert.True(Default.HullsInvariant);
        Assert.True(Default.SimilarityIsRational);
    }

    [Theory]
    [InlineData(1, 1, 4, 1)]
    [InlineData(7, 5, 1, 10)]
    [InlineData(11, 13, 17, 19)]
    [InlineData(1, 1, 1, 1000)]
    [InlineData(5, 3, 3, 7)]
    [InlineData(1000, 1, 1, 1)]
    public void AwayFromThePagePoint_UmEqualsKm_J1EqualsJ2RaisesK0AndU0_AndTheResonanceSeparatesK1(long j0, long j1, long j2, long d)
    {
        var w = new SodiumChainWitness(j0, j1, j2, d);
        Assert.True(w.ExplicitHolds);
        Assert.True(w.ExplicitAreTheSharpSpacesHere);
        bool level = j1 == j2;
        Assert.Equal(level, w.IzTotalIsEigenoperator);
        Assert.False(w.IzTotalInSqrtThreeKernel);
        Assert.Equal(level ? new[] { 12, 12, 1 } : new[] { 10, 12, 1 }, w.FullSharp.Select(h => h.Dimension));
        Assert.Equal(level ? new[] { 6, 12, 1 } : new[] { 5, 12, 1 }, w.FullKernelHull.Select(h => h.Dimension));
        Assert.Equal(new bool?[] { false, true, true }, w.FullSharp.Select(h => h.Pairs));
        Assert.True(w.ResonanceHolds);
        Assert.Equal((GaussianRational)(BigRational)(-3 * (j0 + 2 * j1 + j2)), w.ResonantRateT);       // the channel shares, each J
        Assert.Equal((GaussianRational)(BigRational)(-3 * (j0 + 2 * j1 + 3 * j2)), w.ResonantRateB);
        Assert.Equal(new[] { 14, 1 }, w.ResonantSharp.Skip(1).Select(h => h.Dimension));        // E₁ ⊕ ⟨T, B⟩, and E₂
        Assert.Equal(new[] { 12, 1 }, w.ResonantKernelHull.Skip(1).Select(h => h.Dimension));
        Assert.Equal(new bool?[] { true, true }, w.ResonantSharp.Skip(1).Select(h => h.Pairs));
        Assert.Equal(new[] { 2, 0 }, w.ResonantSharpAtJ1Zero.Skip(1).Zip(w.ResonantKernelHullAtJ1Zero.Skip(1), (k, u) => k.Dimension - u.Dimension));
        Assert.Equal(new bool?[] { true, true }, w.ResonantSharpAtJ1Zero.Skip(1).Select(h => h.Pairs));
        Assert.True(w.HullsInvariant);
        Assert.True(w.CellRouteHolds);
    }

    [Fact]
    public void Summary_AndFirstChild_ShowTheGate()
    {
        Assert.Contains("holds", Default.Summary);
        Assert.DoesNotContain("FAIL", Default.Summary);
        Assert.DoesNotContain("NOT", Default.Summary);
        Assert.DoesNotContain("DIFFERS", Default.Summary);
        var first = Default.Children.First();
        Assert.Contains("gate", first.DisplayName);
        Assert.Equal(16, Default.Children.Count());
        Assert.StartsWith("the cell route", Default.Children.ElementAt(8).DisplayName);   // gate 9, before the readings
        Assert.StartsWith("readings", Default.Children.ElementAt(9).DisplayName);
        Assert.IsType<SodiumIsingChainWitness>(Default.Children.ElementAt(10));
        Assert.IsType<SodiumTopOrdersWitness>(Default.Children.ElementAt(11));
        Assert.IsType<SodiumTwoHolesWitness>(Default.Children.ElementAt(12));
        Assert.IsType<SodiumTurnMirrorWitness>(Default.Children.ElementAt(13));
        Assert.IsType<SodiumMomentWordsWitness>(Default.Children.ElementAt(14));
        Assert.IsType<SodiumUnequalRatesWitness>(Default.Children.Last());
    }

    [Fact]
    public void Ctor_RejectsInputsOutsideItsScope()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new SodiumChainWitness(SodiumChainWitness.MaxMagnitude + 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SodiumChainWitness(0));          // J₀ = 0 is gate 4's own point
        Assert.Throws<ArgumentOutOfRangeException>(() => new SodiumChainWitness(6, 0, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SodiumChainWitness(6, 4, 2, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SodiumChainWitness(6, 4, 2, 4, 0));
    }
}
