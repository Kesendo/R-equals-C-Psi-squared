using RCPsiSquared.Cli;
using RCPsiSquared.Cli.Commands;
using RCPsiSquared.Diagnostics.Foundation;

namespace RCPsiSquared.Cli.Tests.Commands;

public class InspectRootCatalogTests
{
    [Fact]
    public void Catalog_NivenFrontDoorScopesExactnessToTheFirstOrderCoefficientComb()
    {
        var entry = Assert.Single(InspectCommand.Catalog, e => e.Name == "niven");
        Assert.Contains("no exact finite-γ₀/J full-L rationality is claimed", entry.Description);
    }

    [Fact]
    public void Catalog_AddsFixedN6UnfoldingRootWithLocalComplexScope()
    {
        var entry = Assert.Single(InspectCommand.Catalog, e => e.Name == "n6unfolding");
        Assert.False(entry.RequiresN);
        Assert.False(entry.HonorsOptionalN);
        Assert.Contains("F163", entry.Description);
        Assert.Contains("266", entry.Description);
        Assert.Contains("epsilon/epsilon/epsilon^2", entry.Description);
        Assert.Contains("complex-q", entry.Description);
        Assert.Contains("not an all-N", entry.Description);
        var context = new InspectRootContext(new ArgParser(new[] { "--N", "9" }), N: 9,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(context);
        Assert.Equal("RouteBN6A2UnfoldingWitness", root.GetType().Name);
        Assert.Contains("N=6", root.Summary);
        Assert.DoesNotContain("N=9", root.Summary);
    }

    [Fact]
    public void Catalog_FermionFloorRoot_BuildsTheWitnessAtTheRequestedN()
    {
        var entry = Assert.Single(InspectCommand.Catalog, e => e.Name == "fermionfloor");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("PROOF_CHAIN_GAP_DOMINANCE", entry.Description);
        var context = new InspectRootContext(new ArgParser(new[] { "--N", "4" }), N: 4,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = Assert.IsType<FreeFermionFloorWitness>(entry.Factory(context));
        Assert.Equal(4, root.N);
        Assert.True(root.AllCertified);
    }

    [Fact]
    public void Catalog_FloorSplitRoot_BuildsTheWitnessAtTheRequestedN()
    {
        var entry = Assert.Single(InspectCommand.Catalog, e => e.Name == "floorsplit");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("interference", entry.Description);
        var context = new InspectRootContext(new ArgParser(new[] { "--N", "5" }), N: 5,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = Assert.IsType<FloorSplitWitness>(entry.Factory(context));
        Assert.Equal(5, root.N);
        Assert.True(root.AllRoutesMeet);
    }

    // The roots that were hardcoded in the InspectCommand switch before the catalog refactor.
    private static readonly string[] PreviouslyHardcodedRoots =
    {
        "f71", "f1", "f87", "pi2", "mirror", "flow", "between",
        "fourmode", "f86", "c2hwhm", "c2cpsi", "c2cpsi-scan",
    };

    [Fact]
    public void Catalog_ContainsEveryPreviouslyHardcodedRoot()
    {
        var names = InspectCommand.Catalog.Select(e => e.Name).ToHashSet();
        foreach (var root in PreviouslyHardcodedRoots)
            Assert.Contains(root, names);
    }

    [Fact]
    public void Catalog_AddsTheWorldRoot()
    {
        var names = InspectCommand.Catalog.Select(e => e.Name).ToHashSet();
        Assert.Contains("world", names);
    }

    [Fact]
    public void Catalog_DefaultRootIsFourmode_WithDepthFour()
    {
        var fourmode = InspectCommand.Catalog.Single(e => e.Name == "fourmode");
        Assert.Equal(4, fourmode.DefaultDepth);
    }

    [Fact]
    public void Catalog_F86KeepsDefaultDepthOne()
    {
        var f86 = InspectCommand.Catalog.Single(e => e.Name == "f86");
        Assert.Equal(1, f86.DefaultDepth);
    }

    [Fact]
    public void Catalog_WorldDefaultDepthIsTwo()
    {
        var world = InspectCommand.Catalog.Single(e => e.Name == "world");
        Assert.Equal(2, world.DefaultDepth);
    }

    [Fact]
    public void Catalog_NamesAreUnique()
    {
        var names = InspectCommand.Catalog.Select(e => e.Name).ToList();
        Assert.Equal(names.Count, names.Distinct().Count());
    }

    [Fact]
    public void Catalog_EveryEntryHasADescription()
    {
        Assert.All(InspectCommand.Catalog, e => Assert.False(string.IsNullOrWhiteSpace(e.Description)));
    }

    [Fact]
    public void Catalog_AddsTheQuditRoot_WhichDoesNotRequireN()
    {
        var qudit = InspectCommand.Catalog.Single(e => e.Name == "qudit");
        Assert.Equal("F121 qudit partial palindrome, recomputed live", qudit.Description);
        Assert.False(qudit.RequiresN);
    }

    [Fact]
    public void Catalog_QuditFactory_BuildsTheLiveWitness_DefaultD3N2()
    {
        var qudit = InspectCommand.Catalog.Single(e => e.Name == "qudit");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = qudit.Factory(ctx);
        Assert.Contains("d=3", root.Summary);
        Assert.Contains("ceiling met", root.Summary);
    }

    [Fact]
    public void Catalog_OneRatioFactory_BuildsTheLiveWitness_ThePageExampleAndTheArguments()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "oneratio");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("PROOF_ONE_RATIO_STEADY_CURRENT", entry.Description);
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = Assert.IsType<OneRatioSteadyCurrentWitness>(entry.Factory(ctx));
        Assert.Equal(4, root.N);                                        // the default, not the context's N
        Assert.Contains("8/53", root.Summary);
        Assert.Contains("ALL HOLD", root.Summary);

        var args = new ArgParser(new[] { "--N", "5", "--drive", "B", "--tau", "-7/4", "--J", "7/13", "--rate", "4/17" });
        var ctx2 = new InspectRootContext(args, N: 5, WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root2 = Assert.IsType<OneRatioSteadyCurrentWitness>(entry.Factory(ctx2));
        Assert.Equal(5, root2.N);
        Assert.Equal(OneRatioSteadyCurrentWitness.DriveKind.TwoBaths, root2.Drive);
        Assert.Equal(OneRatioSteadyCurrentWitness.ParseRational("-7/4"), root2.Tau);
        Assert.True(root2.AllHold);
    }

    [Fact]
    public void Catalog_WorldAndQudit_DoNotRequireN()
    {
        Assert.False(InspectCommand.Catalog.Single(e => e.Name == "world").RequiresN);
        Assert.False(InspectCommand.Catalog.Single(e => e.Name == "qudit").RequiresN);
        Assert.True(InspectCommand.Catalog.Single(e => e.Name == "fourmode").RequiresN);
    }

    [Fact]
    public void Catalog_AddsTheGlossaryRoot_WhichDoesNotRequireN()
    {
        var glossary = InspectCommand.Catalog.Single(e => e.Name == "glossary");
        Assert.False(glossary.RequiresN);
        Assert.False(string.IsNullOrWhiteSpace(glossary.Description));
    }

    // The load-bearing house terms the glossary root must define for a stranger.
    private static readonly string[] ExpectedGlossaryTerms =
    {
        "claim", "tier", "confirmation", "witness", "arc", "F-number",
        "palindrome / Π", "light / lens", "truly / soft / hard", "Q and γ", "--N and --n",
    };

    [Fact]
    public void Glossary_DefinesEveryLoadBearingTerm_WithNonEmptyDefinitions()
    {
        var glossary = InspectCommand.Catalog.Single(e => e.Name == "glossary");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = glossary.Factory(ctx);

        var children = root.Children.ToList();
        var names = children.Select(c => c.DisplayName).ToList();
        foreach (var term in ExpectedGlossaryTerms)
            Assert.Contains(term, names);

        // Every term carries a real, non-trivial definition (a stranger must be able to read it).
        Assert.All(children, c => Assert.False(string.IsNullOrWhiteSpace(c.Summary)));
        Assert.All(children, c => Assert.True(c.Summary.Length >= 40));
    }

    [Fact]
    public void Glossary_RootSummary_PointsAStrangerOnward()
    {
        var glossary = InspectCommand.Catalog.Single(e => e.Name == "glossary");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = glossary.Factory(ctx);
        Assert.Contains("--root world", root.Summary);
    }

    [Fact]
    public void Catalog_HasEnvelopeRoot_WithDescription()
    {
        var envelope = InspectCommand.Catalog.Single(e => e.Name == "envelope");
        Assert.False(string.IsNullOrWhiteSpace(envelope.Description));
    }

    [Fact]
    public void Catalog_EnvelopeFactory_BuildsTheLiveWitness()
    {
        var envelope = InspectCommand.Catalog.Single(e => e.Name == "envelope");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 3,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = envelope.Factory(ctx);
        Assert.IsType<EnvelopeTheoremWitness>(root);
        Assert.Contains("finite CΨ rise atlas", root.Summary);
        Assert.Contains("neither proves absence", root.Summary);
        Assert.DoesNotContain("CONFIRMS", root.Summary);
        Assert.DoesNotContain("REFUTES", root.Summary);
    }

    [Fact]
    public void Catalog_HasEpCharacterRoot_NFree()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "epcharacter");
        Assert.False(entry.RequiresN);
        Assert.Contains("artifact-free", entry.Description);
        Assert.Contains("DEFECTIVE", entry.Description);
    }

    [Fact]
    public void Catalog_EpCharacterFactory_BuildsTheLiveWitness_GatePassesDefectiveHorizon()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "epcharacter");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);
        Assert.IsType<EpCharacterWitness>(root);
        Assert.Contains("GATE PASSED", root.Summary);
        Assert.Contains("Defective", root.Summary);
    }

    [Fact]
    public void Catalog_HasF89OcticRoot_NFree()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "f89octic");
        Assert.False(entry.RequiresN);
        Assert.Contains("DIABOLIC", entry.Description);
        Assert.Contains("epcharacter", entry.Description);
    }

    [Fact]
    public void Catalog_F89OcticFactory_BuildsTheLiveWitness_ReadsDiabolic()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "f89octic");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);
        Assert.IsType<F89OcticCharacterWitness>(root);
        Assert.Contains("Diabolic", root.Summary);
    }

    [Fact]
    public void Catalog_FillCsr_UsesGinUeComparisonWithoutClassAssignment()
    {
        var description = InspectCommand.Catalog.Single(e => e.Name == "fillcsr").Description;
        Assert.Contains("GinUE comparison only", description);
        Assert.Contains("full sector", description, StringComparison.OrdinalIgnoreCase);
        Assert.Contains("open", description, StringComparison.OrdinalIgnoreCase);
        Assert.DoesNotContain("Class A reference", description, StringComparison.OrdinalIgnoreCase);
    }

    [Fact]
    public void Catalog_HasF89GaloisRoot_NFree()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "f89galois");
        Assert.False(entry.RequiresN);
        Assert.Contains("S_d", entry.Description);
    }

    [Fact]
    public void Catalog_F89GaloisFactory_BuildsThePathKWitness_ReadsSd()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "f89galois");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);
        // f89galois is now the path-3..6 composite F89PathKGaloisWitness (F89OcticGaloisWitness is its path-3 child).
        Assert.IsType<F89PathKGaloisWitness>(root);
        Assert.Contains("S_d", root.Summary);
    }

    [Fact]
    public void Catalog_HasMonodromyMirrorRoot_NFree()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "monodromymirror");
        Assert.False(entry.RequiresN);
        Assert.Contains("Z(S_8)=1", entry.Description);
        Assert.Contains("galoismonodromy", entry.Description);
    }

    [Fact]
    public void Catalog_MonodromyMirrorFactory_BuildsTheLiveWitness()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "monodromymirror");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);
        Assert.IsType<RCPsiSquared.Diagnostics.Foundation.MonodromyMirrorWitness>(root);
    }

    [Fact]
    public void Catalog_HasDiabolicParityRoot_NFree()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "diabolicparity");
        Assert.False(entry.RequiresN);
        Assert.Contains("sector-swap", entry.Description);
    }

    [Fact]
    public void Catalog_DiabolicParityFactory_BuildsTheLiveWitness_StatesParityVerdict()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "diabolicparity");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);
        Assert.IsType<DiabolicReflectionParityWitness>(root);
        Assert.Contains("odd", root.Summary, StringComparison.OrdinalIgnoreCase);
    }

    [Fact]
    public void Catalog_HasDecoderRoot_NFree()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "decoder");
        Assert.False(entry.RequiresN);
        Assert.Contains("Q-factor", entry.Description);
        Assert.Contains("seven-point", entry.Description);
        Assert.Contains("Q=1", entry.Description);
        Assert.Contains("lowest sampled endpoint", entry.Description);
        Assert.Contains("Q*=1.87874", entry.Description);
        Assert.Contains("unsampled", entry.Description);
        Assert.Contains("no EP verdict", entry.Description);
    }

    [Fact]
    public void Catalog_N5DiabolicRootCarriesTheExactCurrentEvidenceSplit()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "n5diabolic");
        Assert.Contains("only real-q points in the N=5/N=6 A2 inventories", entry.Description);
        Assert.Contains("q is the settable parameter", entry.Description);
        Assert.Contains("lambda is the resulting spectral eigenvalue", entry.Description);
        Assert.Contains("coupling book pinned by spectrum/operator reconstruction", entry.Description);
        Assert.DoesNotContain("observed eigenvalue", entry.Description);
        Assert.DoesNotContain("pinned by measurement", entry.Description);
        Assert.Contains("24 imaginary-q", entry.Description);
        Assert.Contains("2 real-q", entry.Description);
        Assert.Contains("32 nonreal-q", entry.Description);
        Assert.Contains("classifier-local provenance", entry.Description);
        Assert.Contains("exact rational tBox.real intervals", entry.Description);
        Assert.Contains("independent of the base point", entry.Description);
        Assert.Contains("invariant subspaces", entry.Description);
    }

    [Fact]
    public void DecoderRoot_HonorsOptionalN()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "decoder");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
    }

    [Fact]
    public void QuditRoot_IgnoresOptionalN_WarningStaysCorrect()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "qudit");
        Assert.False(entry.RequiresN);
        Assert.False(entry.HonorsOptionalN);
    }

    [Fact]
    public void Catalog_HasBlockSpectrumRoot_NFree_HonorsOptionalN()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "blockspectrum");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("block_spectrum_n9", entry.Description);
    }

    [Fact]
    public void Catalog_BlockSpectrumFactory_BuildsTheLiveWitness_DefaultN6()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "blockspectrum");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);
        Assert.IsType<BlockSpectrumWitness>(root);
        Assert.Contains("N=6", root.DisplayName);
    }

    [Fact]
    public void Catalog_HasSectorBraidRoot_NFree_HonorsOptionalN()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "sectorbraid");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("Multi-Sector Monodromy", entry.Description);
        Assert.Contains("N-DEPENDENT", entry.Description);
    }

    [Fact]
    public void Catalog_SectorBraidFactory_BuildsTheLiveWitness_DefaultN4()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "sectorbraid");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);   // no --N flag ⟹ the witness defaults to N=4 (the fast anchor)
        Assert.IsType<SectorBraidWitness>(root);
        Assert.Contains("N=4", root.DisplayName);
        Assert.Contains("CONFINED", root.Summary);   // the Summary states the full N-dependent verdict (static, no census run)
        Assert.Contains("SPREAD", root.Summary);
    }

    [Fact]
    public void Catalog_HasSidewaysRoot_NFree_HonorsOptionalN()
    {
        // Entry pin only; the factory is not invoked here (it would run the N=5 chain walk).
        var entry = InspectCommand.Catalog.Single(e => e.Name == "sideways");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("sideways spin ladder", entry.Description);
        Assert.Contains("Clebsch-Gordan", entry.Description);
        Assert.Contains("SidewaysSpinLadderClaim", entry.Description);
    }

    [Fact]
    public void Catalog_HasF155Root_NFree_HonorsOptionalN()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "f155");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("PhysicalGeneratorPolarityBreak", entry.Description);
        Assert.Contains("no-jump", entry.Description);
        Assert.Contains("DIAGONAL", entry.Description);
        // The scope sentence a reader most needs: this is not the commutator and not the full
        // Lindbladian, which is the conflation the caught-errors ledger records twice.
        Assert.Contains("NOT the commutator", entry.Description);
    }

    [Fact]
    public void Catalog_F155Root_BuildsTheLiveWitness()
    {
        // Cheap: the N=2 configurations are all 16x16 generators.
        var entry = InspectCommand.Catalog.Single(e => e.Name == "f155");
        var root = entry.Factory(new InspectRootContext(new ArgParser(Array.Empty<string>()), 2, false, false, null));

        Assert.IsType<PhysicalGeneratorPolarityBreakWitness>(root);
        Assert.Contains("N=2", root.Summary);
    }

    [Fact]
    public void Catalog_HasPinnedRoot_NFree_HonorsOptionalN()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "pinned");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("F153", entry.Description);
        Assert.Contains("ENTRY-WISE", entry.Description);
        Assert.Contains("4N", entry.Description);
    }

    [Fact]
    public void Catalog_HasSeedRungRoot_NFree_HonorsOptionalN()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "seedrung");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("F143", entry.Description);
        Assert.Contains("INTEGER matrix", entry.Description);
        Assert.Contains("chiral-ODD", entry.Description);
    }

    [Fact]
    public void Catalog_HasRingBandRoot_NFree_HonorsOptionalN_AndNamesItsProofAndClaim()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "ringband");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("F170", entry.Description);
        Assert.Contains("PROOF_RING_FROZEN_BAND", entry.Description);
        Assert.Contains("RingFrozenBandClaim", entry.Description);
        Assert.Contains("generic", entry.Description);
        Assert.Contains("all but finitely many J", entry.Description);
    }

    [Fact]
    public void Catalog_HasGreyRoomRoot_NFree_HonorsOptionalN_TakesTheRingFlag_AndNamesItsProofAndClaim()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "greyroom");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("F171", entry.Description);
        Assert.Contains("PROOF_GREY_GLASS_LADDER_IMAGES", entry.Description);
        Assert.Contains("GreyRoomLadderImagesClaim", entry.Description);
        Assert.Contains("UPPER bound", entry.Description);
        Assert.Contains("--bonds", entry.Description);
        var chain = new InspectRootContext(new ArgParser(new[] { "--N", "4" }), N: 4,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = Assert.IsType<GreyRoomLadderImagesWitness>(entry.Factory(chain));
        Assert.Equal(4, root.N);
        Assert.False(root.Ring);
        Assert.True(root.Holds, root.Summary);
        var ring = new InspectRootContext(new ArgParser(new[] { "--N", "4", "--ring" }), N: 4,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var ringRoot = Assert.IsType<GreyRoomLadderImagesWitness>(entry.Factory(ring));
        Assert.True(ringRoot.Ring);
        Assert.True(ringRoot.Holds, ringRoot.Summary);
        var profiled = new InspectRootContext(new ArgParser(new[] { "--N", "4", "--bonds", "0.75,0.25,1.25" }), N: 4,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var profiledRoot = Assert.IsType<GreyRoomLadderImagesWitness>(entry.Factory(profiled));
        Assert.False(profiledRoot.Uniform);
        Assert.Equal(new[] { 0.75, 0.25, 1.25 }, profiledRoot.Bonds);
    }

    [Fact]
    public void Catalog_HasLitSeatRoot_NFree_HonorsOptionalN_AndNamesItsPageAndClaim()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "litseat");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("THE_CENTRE_LINE_AT_ONE_SEAT", entry.Description);
        Assert.Contains("OneLitSeatKrylovChainClaim", entry.Description);
        var ctx = new InspectRootContext(new ArgParser(new[] { "--N", "4" }), N: 4,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = Assert.IsType<OneLitSeatKrylovChainWitness>(entry.Factory(ctx));
        Assert.Equal(4, root.N);
    }

    [Fact]
    public void Catalog_HasIsingCascadeRoot_NFree_HonorsOptionalN_AndNamesItsPageAndClaim()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "isingcascade");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("THE_CASCADE_ON_THE_ISING_CHAIN", entry.Description);
        Assert.Contains("IsingChainCascadeClaim", entry.Description);
        foreach (var (args, n) in new[] { (new[] { "--N", "3" }, 3), (Array.Empty<string>(), 4) })
        {
            var ctx = new InspectRootContext(new ArgParser(args), N: 3, WithQSweep: false, WithMeasured: false, QGridPoints: null);
            Assert.Equal(n, Assert.IsType<IsingChainCascadeWitness>(entry.Factory(ctx)).N);
        }
    }

    [Fact]
    public void Catalog_HasBlindSeatRoot_NFree_HonorsOptionalN()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "blind");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("F157", entry.Description);
        Assert.Contains("Krylov", entry.Description);
        Assert.Contains("commutant", entry.Description);
    }

    [Fact]
    public void Catalog_HasBlindLocusRoot_NFree_HonorsOptionalN_AndNamesItsProofAndClaim()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "blindlocus");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("F157", entry.Description);
        // Every sibling root names where the law is proved and where it is typed; this one must
        // too, or a reader meets a formula with no owner.
        Assert.Contains("PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA", entry.Description);
        Assert.Contains("SeatCutBlindnessClaim", entry.Description);
        // and it must carry the scope a newcomer needs: the chain, the poles, the end seat.
        Assert.Contains("UNIFORM OPEN CHAIN", entry.Description);
        Assert.Contains("POLE", entry.Description);
        Assert.Contains("END seat", entry.Description);
    }

    [Fact]
    public void Catalog_BlindLocusFactory_BuildsTheLiveWitness_AndBothRoutesAgree()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "blindlocus");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);
        var w = Assert.IsType<SeatBlindnessDeltaLocusWitness>(root);
        Assert.Equal(9, w.N);                                   // the default when --N is absent
        Assert.Equal(new[] { 8, 6, 4, 2, 0, 2, 4, 6, 8 },
            Enumerable.Range(0, 9).Select(w.NodeModulus).ToArray());
        // the two independent polynomial routes meet at the seat the registry writes out
        Assert.Equal(w.LocusPolynomial(1), w.DefinitionPolynomial(1));
    }

    [Fact]
    public void Catalog_BlindSeatFactory_BuildsTheLiveWitness_CountMeetsTheClosedForm()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "blind");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);
        var w = Assert.IsType<SeatCutBlindnessWitness>(root);
        Assert.Equal(7, w.N);                       // the default when --N is absent
        Assert.Equal(7, w.ClosedFormAgreements());  // two independent computations meet
        Assert.Equal(new[] { 3 }, w.BlindSeats());
    }

    [Fact]
    public void Catalog_BlindSeatFactory_ReadsTheBookAndTheBondProfile()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "blind");
        var ctx = new InspectRootContext(
            new ArgParser(new[] { "--chain", "xy", "--bonds", "1,1,0,1,1", "--N", "6" }), N: 6,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var w = Assert.IsType<SeatCutBlindnessWitness>(entry.Factory(ctx));
        Assert.Equal(6, w.N);
        Assert.False(w.IsUniform);
        Assert.Equal(new long[] { 1, 1, 0, 1, 1 }, w.Bonds);
    }

    [Fact]
    public void Catalog_BlindSeatFactory_RefusesANonIntegerCoupling()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "blind");
        var ctx = new InspectRootContext(
            new ArgParser(new[] { "--bonds", "1,0.5,1,1,1,1" }), N: 7,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        Assert.Throws<ArgumentException>(() => entry.Factory(ctx));
    }

    [Fact]
    public void Catalog_HasRenewalRoot_NFree_HonorsOptionalN()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "renewal");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("RENEWAL", entry.Description);
        Assert.Contains("walk in the light", entry.Description);
    }

    [Fact]
    public void Catalog_RenewalFactory_BuildsTheLiveWitness_BatteryPasses()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "renewal");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);
        Assert.IsType<DephasingFrontRenewalWitness>(root);
        Assert.Contains("renewal", root.Summary, StringComparison.OrdinalIgnoreCase);
        var w = (DephasingFrontRenewalWitness)root;
        Assert.Equal(w.Cases.Count, w.Cases.Count(c => c.Passes));   // all six from-below checks pass
    }

    [Fact]
    public void Catalog_HasMissingPhaseRoot_NFree()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "missingphase");
        Assert.False(entry.RequiresN);
        Assert.Contains("THE_MOTION_AND_THE_MISSING_PHASE", entry.Description);
        Assert.Contains("ℚ(i)", entry.Description);
        // The description promises the reduction gate; the factory test below is what makes that true.
        Assert.Contains("reduction", entry.Description);
    }

    [Fact]
    public void Catalog_MissingPhaseFactory_BuildsTheLiveWitness_AndMeetsThePageAtEveryChainLength()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "missingphase");
        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = entry.Factory(ctx);
        Assert.IsType<MissingPhaseOnsetWitness>(root);

        var w = (MissingPhaseOnsetWitness)root;
        foreach (var n in MissingPhaseOnsetWitness.PageSites)
            Assert.True(MissingPhaseOnsetWitness.Agrees(MissingPhaseOnsetWitness.Read(n, w.Epsilon, w.Gamma),
                                                        w.Epsilon, w.Gamma),
                $"the root's own couplings do not meet the page at N = {n}.");

        // The description's second promise: the tree, not only the test project, carries the reduction.
        var labels = root.Children.Select(c => c.DisplayName).ToList();
        Assert.Contains(labels, l => l.Contains("reduction against the full Lindbladian"));
        Assert.Equal(0, MissingPhaseOnsetWitness.ReductionMismatchCount(
            MissingPhaseOnsetWitness.ReductionSites, w.Epsilon, w.Gamma, 6));
    }

    [Fact]
    public void Catalog_HasMissingPhaseScaleImmediatelyAfterOnset_WithRigidN7Scope()
    {
        var entries = InspectCommand.Catalog.ToList();
        int onsetIndex = entries.FindIndex(entry => entry.Name == "missingphase");
        int scaleIndex = entries.FindIndex(entry => entry.Name == "missingphasescale");
        var entry = entries[scaleIndex];

        Assert.Equal(onsetIndex + 1, scaleIndex);
        Assert.False(entry.RequiresN);
        Assert.False(entry.HonorsOptionalN);
        Assert.Contains("fixed N=7", entry.Description);
        Assert.Contains("live spectral/geometry companion", entry.Description);
        Assert.Contains("not the short-time onset", entry.Description);
        Assert.Contains("not an all-N theorem", entry.Description);
        Assert.Contains("not the full Liouvillian gap", entry.Description);
        Assert.Contains("not an observable lifetime", entry.Description);
    }

    [Fact]
    public void Catalog_MissingPhaseReadoutOffersTheLivePhysicalSignal()
    {
        var entry = InspectCommand.Catalog.SingleOrDefault(e => e.Name == "missingphasereadout");
        Assert.NotNull(entry);
        Assert.False(entry.RequiresN);
        var context = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 11,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var witness = entry.Factory(context);
        Assert.Equal("MissingPhaseSlowReadoutWitness", witness.GetType().Name);
        Assert.Contains("ZZ=-1/2", witness.Summary);
        Assert.Contains("N=7", witness.DisplayName);
    }

    [Fact]
    public void Catalog_MissingPhaseScaleFactoryBuildsTheFixedWitnessAndItsFourViews()
    {
        var entry = InspectCommand.Catalog.Single(e => e.Name == "missingphasescale");
        var context = new InspectRootContext(
            new ArgParser(new[] { "--epsilon", "0.01", "--gamma", "0.3" }), N: 11,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);

        var witness = Assert.IsType<MissingPhaseRelaxationScaleWitness>(entry.Factory(context));

        Assert.Equal(7, MissingPhaseRelaxationScaleWitness.SiteCount);
        Assert.Equal(0.01, witness.Epsilon);
        Assert.Equal(0.3, witness.Gamma);
        Assert.Equal(2, witness.Clusters.Count);
        Assert.Equal(3, witness.HilbertModes.Count);
        Assert.Equal(5, witness.DyadCoefficients.Count);
        Assert.Contains("N=7", witness.DisplayName);
        Assert.DoesNotContain("N=11", witness.Summary);
    }

    [Fact]
    public void SymphonyFactory_TempoRatio_GrowsTheClockMovement()
    {
        var symphony = InspectCommand.Catalog.Single(e => e.Name == "symphony");
        var ctx = new InspectRootContext(new ArgParser(new[] { "--N", "3", "--tempo-ratio", "20" }), N: 3,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = symphony.Factory(ctx);
        var labels = root.Children.Select(c => c.DisplayName).ToList();
        Assert.Contains("movement: the clock", labels);
    }

    [Fact]
    public void SymphonyFactory_Calibrate_GrowsTheSeamMovement()
    {
        var symphony = InspectCommand.Catalog.Single(e => e.Name == "symphony");

        // With --calibrate, the seam movement appears (N=3 defaults J=1, γ=0.1 ⟹ Q=10, in the protected regime).
        var ctxWith = new InspectRootContext(new ArgParser(new[] { "--N", "3", "--calibrate" }), N: 3,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var rootWith = symphony.Factory(ctxWith);
        var labelsWith = rootWith.Children.Select(c => c.DisplayName).ToList();
        Assert.Contains("movement: the seam", labelsWith);

        // Without --calibrate, no seam movement is grown.
        var ctxWithout = new InspectRootContext(new ArgParser(new[] { "--N", "3" }), N: 3,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var rootWithout = symphony.Factory(ctxWithout);
        var labelsWithout = rootWithout.Children.Select(c => c.DisplayName).ToList();
        Assert.DoesNotContain("movement: the seam", labelsWithout);
    }

    [Fact]
    public void Catalog_SodiumFactory_BuildsTheLiveWitness_DefaultsAndOptionalIntegers()
    {
        var sodium = InspectCommand.Catalog.Single(e => e.Name == "sodium");
        Assert.False(sodium.RequiresN);
        Assert.Contains("Spin32QuadrupolarMirrorsClaim", sodium.Description);
        var names = InspectCommand.Catalog.Select(e => e.Name).ToList();
        Assert.True(names.IndexOf("sodium") < names.IndexOf("world"));

        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var w = Assert.IsType<SodiumTwoMirrorsWitness>(sodium.Factory(ctx));
        Assert.Equal((1L, 2L, 3L, 1L, 1L), (w.J0, w.J1, w.J2, w.Q, w.Omega));

        var ctxArgs = new InspectRootContext(new ArgParser(new[] { "--J0", "0", "--J1", "4", "--J2", "-1", "--q", "2", "--omega", "5" }), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var w2 = Assert.IsType<SodiumTwoMirrorsWitness>(sodium.Factory(ctxArgs));
        Assert.Equal((0L, 4L, -1L, 2L, 5L), (w2.J0, w2.J1, w2.J2, w2.Q, w2.Omega));
        Assert.True(w2.UserPoint.Rule);
        Assert.True(w2.UserPoint.CharpolySymmetric);
    }

    [Fact]
    public void Catalog_SodiumChainFactory_BuildsTheLiveWitness_DefaultsAndOptionalIntegers()
    {
        var chain = InspectCommand.Catalog.Single(e => e.Name == "sodiumchain");
        Assert.False(chain.RequiresN);
        Assert.Contains("SodiumChainMirrorLadderClaim", chain.Description);
        var names = InspectCommand.Catalog.Select(e => e.Name).ToList();
        Assert.True(names.IndexOf("sodiumchain") < names.IndexOf("world"));

        var ctx = new InspectRootContext(new ArgParser(Array.Empty<string>()), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var w = Assert.IsType<SodiumChainWitness>(chain.Factory(ctx));
        Assert.Equal((6L, 4L, 2L, 4L, 1L), (w.J0, w.J1, w.J2, w.D, w.C));
        Assert.True(w.GlobalBreakHolds);

        var ctxArgs = new InspectRootContext(new ArgParser(new[] { "--J0", "3", "--J1", "2", "--J2", "1", "--d", "-2", "--c", "5" }), N: 1,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var w2 = Assert.IsType<SodiumChainWitness>(chain.Factory(ctxArgs));
        Assert.Equal((3L, 2L, 1L, -2L, 5L), (w2.J0, w2.J1, w2.J2, w2.D, w2.C));
        Assert.True(w2.LemmaHolds);
        Assert.True(w2.LadderHolds);
    }

    [Fact]
    public void Catalog_LocalityRoot_BuildsTheLiveWitness_AndRejectsNonIntegerCouplings()
    {
        var entry = Assert.Single(InspectCommand.Catalog, e => e.Name == "locality");
        Assert.False(entry.RequiresN);
        Assert.True(entry.HonorsOptionalN);
        Assert.Contains("MirrorLocalityBoundClaim", entry.Description);
        var context = new InspectRootContext(new ArgParser(new[] { "--N", "3", "--down", "3,2,1", "--up", "1,1,1", "--delta", "1", "--cut", "2" }), N: 3,
            WithQSweep: false, WithMeasured: false, QGridPoints: null);
        var root = Assert.IsType<MirrorLocalityBoundWitness>(entry.Factory(context));
        Assert.Equal(3, root.N);
        Assert.Equal(2, root.Cut);
        Assert.Equal(1, root.Delta);
        Assert.Equal(4, root.SchmidtRank);
        var bad = new InspectRootContext(new ArgParser(new[] { "--J", "0.5" }), N: 2, WithQSweep: false, WithMeasured: false, QGridPoints: null);
        Assert.Throws<ArgumentException>(() => entry.Factory(bad));
    }

    [Fact]
    public void Catalog_LeastRankRoot_IsRegisteredBeforeTheWorld_AndNamesItsClaim()
    {
        // the factory itself runs the exact decision (minutes); its numbers are pinned in ThermalElementLeastRankWitnessTests
        var entry = Assert.Single(InspectCommand.Catalog, e => e.Name == "leastrank");
        Assert.False(entry.RequiresN);
        Assert.Contains("MirrorLocalityBoundClaim", entry.Description);
        var names = InspectCommand.Catalog.Select(e => e.Name).ToList();
        Assert.True(names.IndexOf("leastrank") < names.IndexOf("world"));
    }
}
