using System.Linq;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.OpenArcs;

namespace RCPsiSquared.Core.Tests.Inspection;

public class OpenArcsInspectableNodeTests
{
    [Fact]
    public void Registry_HasSixtySevenEntries()
    {
        // The literal was STALE BY TWO before 2026-08-23: 29d09d2 took the registry to 51 and
        // 0144649 to 52, neither updating this line, so this test was RED across two commits.
        // It only runs under a filter here, which is how it stayed unseen. If you add an arc,
        // this number moves in the SAME commit.
        Assert.Equal(67, OpenArcsRegistry.All.Count);   // +centre_line_at_one_seat (2026-12-12)
                                                        // +f86b_obstruction_core_overreach
                                                        //   (2026-11-03: the obstruction's core, separated
                                                        //   from the t-grid repair)
                                                        // +jw_qpeak_prediction_tie_break,
                                                        // +f86_fixed_tau_peak_lands_nearer
                                                        //   (2026-11-02: the F86 envelope re-read)
                                                        // +frobenius_label_on_the_cross_term
                                                        //   (2026-11-01: the anticommutator called a
                                                        //   Frobenius orthogonality)
                                                        // +zeno_end_live_witness
                                                        //   (2026-10-09, retired the same day: Theorem
                                                        //   E's evidence lives in ZenoEndWitness)
                                                        // +fragile_bridge_live_witness
                                                        //   (2026-09-25: the threshold certificate
                                                        //   lives in a producer and an xUnit test,
                                                        //   not yet in a live witness)
                                                        // +darkness_names_the_light
                                                        //   (2026-09-11, retired the same day:
                                                        //   the quantity is the light content,
                                                        //   and dark keeps the mode)
                                                        // +adjacency_has_no_instrument
                                                        //   (2026-09-11: the repo-side home for
                                                        //   Tom's 2026-08-07 rule, plus the one
                                                        //   measured half, the Claim graph is a
                                                        //   derivation graph while the registries
                                                        //   about ourselves carry no walked edge)
                                                        // +relaxation_scale_as_the_defect_vanishes
                                                        //   (opened 2026-09-05; retired 2026-09-11 by
                                                        //   the N = 7 local A-sector theorem; broader
                                                        //   all-odd-N and observable-coupling questions
                                                        //   remain)
                                                        // +mirrorworld_owns_no_time (2026-09-05: no
                                                        //   GameObject owns a duration, the two
                                                        //   time readings are static classes, and
                                                        //   Clock owns arctan(Q) without the N its
                                                        //   own Tier-1 claim gears it by)
                                                        // +mirrorworld_what_is_missing (2026-09-05,
                                                        //   MirrorWorld's extension backlog: thirteen
                                                        //   registry entries that fit the genre and are
                                                        //   not home, each with its typed-carrier status;
                                                        //   the 2026-09-03 F152/F153 lesson with its
                                                        //   N = 35 overflow verified; 19 Formulas.cs
                                                        //   members with no test reference; four private
                                                        //   copies of the GF(p) arithmetic; the engine
                                                        //   survey; inherits item (6) of
                                                        //   f_registry_meets_the_typed_layer).
                                                        // +the_forced_and_the_met (2026-08-30,
                                                        //   F157's gcd seats survive only on a
                                                        //   codimension-1 Delta locus while the
                                                        //   mirror-forced centre survives every
                                                        //   Delta by a proof; which of our
                                                        //   arithmetic laws are forced and which
                                                        //   are met is now a sweep with a queue).
                                                        // +noise_origin_after_candidate_two
                                                        //   (2026-08-29, INCOMPLETENESS_PROOF's
                                                        //   five-candidate elimination lost the two
                                                        //   candidates that carried it; what is left
                                                        //   is the trace identity, which says OPEN
                                                        //   and not EXTERNAL).
                                                        // +one_word_two_objects (2026-08-23, one
                                                        //   word for two objects: the V-shape
                                                        //   orientation inverted between GLOSSARY
                                                        //   and GAMMA_CONTROL, the noise/light
                                                        //   vocabulary split, the 21.5x
                                                        //   attribution; no numeric gate can see
                                                        //   any of them),
                                                        // +polarity_break_dephase_siblings
                                                        //   (2026-08-19, the X- and Y-dephase
                                                        //   siblings of F155; RETIRED the same day,
                                                        //   resolved by PROOF_F155 section (g)),
                                                        // +corner_beat (2026-08-19, PARKED by Tom
                                                        //   before submission; the arc records the
                                                        //   wake-up condition, not a closure),
                                                        // +gamma_book_enforcement_boundary (2026-08-18),
                                                        // +compressed_density_laws (2026-08-15),
                                                        // +f_registry_meets_the_typed_layer (2026-08-13,
                                                        //   a0feaba opened the arc and did not move this
                                                        //   count, so the gate was RED from that commit
                                                        //   until 2026-08-14),
                                                        // +gamma_is_the_sender_not_the_watching (2026-08-08),
                                                        // +sideways_spin_ladder (2026-08-07),
                                                        // +bit_exact_vocabulary (2026-08-06),
                                                        // +f138_converse_failures (2026-08-03),
                                                        // +f138_clause_two_sweep (2026-08-03),
                                                        // +benzene_center_tier_upgrade (2026-08-03),
                                                        // +two_coast_classifier_repair,
                                                        // +ninety_degree_family_bookkeeping,
                                                        // +f91_scope_fences,
                                                        // +f115_valuation_gate_width,
                                                        // +concentrator_amplitude_signs,
                                                        // +f55_cavity_tier_chain (2026-08-01),
                                                        // +site_resolved_vacuum_block (2026-08-02),
                                                        // +unfalsifiable_verification_gates (2026-08-02)
    }

    [Fact]
    public void Registry_OpenAndRetiredCountsPartitionTheRegistry()
    {
        int retired = OpenArcsRegistry.All.Count(a => a.Status == OpenArcStatus.Retired);
        Assert.Equal(OpenArcsRegistry.All.Count, OpenArcsRegistry.OpenCount + retired);
    }

    [Fact]
    public void Registry_ArcsParkedInProseCarryTheTypedParkedReason()
    {
        // The defect this guards: "parked" used to live ONLY as prose inside arcs whose status is
        // Open, so OpenCount reported them as work there is to do. It fails if a future session
        // parks an arc in its prose and leaves the typed field null, which is exactly what had
        // happened to both of the arcs it currently finds.
        var parkedInProse = OpenArcsRegistry.All
            .Where(a => (a.ParkedAt + a.NextStep + a.Origin).Contains("PARKED BY TOM")
                     || (a.ParkedAt + a.NextStep + a.Origin).Contains("ARC PARKED"));

        Assert.NotEmpty(parkedInProse);
        Assert.All(parkedInProse, a =>
        {
            Assert.Equal(OpenArcStatus.Open, a.Status);
            Assert.False(string.IsNullOrWhiteSpace(a.ParkedReason));
        });
    }

    [Fact]
    public void Registry_LiveCountIsOpenMinusParked_AndIsStrictlySmaller()
    {
        Assert.Equal(OpenArcsRegistry.OpenCount - OpenArcsRegistry.ParkedCount,
                     OpenArcsRegistry.LiveCount);
        // Anti-vacuity: if nothing were parked the identity above would hold trivially and this
        // whole distinction would be dead weight.
        Assert.True(OpenArcsRegistry.ParkedCount > 0);
        Assert.True(OpenArcsRegistry.LiveCount < OpenArcsRegistry.OpenCount);
    }

    [Fact]
    public void Registry_OnlyOpenArcsCarryAParkedReason()
    {
        Assert.All(
            OpenArcsRegistry.All.Where(a => a.ParkedReason is not null),
            a => Assert.Equal(OpenArcStatus.Open, a.Status));
    }

    [Fact]
    public void ArcsNode_RendersTheParkedReasonForAParkedArc()
    {
        var parked = OpenArcsRegistry.All.First(a => a.ParkedReason is not null);
        var child = OpenArcsInspectableNode.Build().Children
            .Single(c => c.DisplayName == parked.Name);
        Assert.Contains("PARKED:", child.Summary);
        // The reason must actually reach the reader, not just exist on the record.
        Assert.Contains(parked.ParkedReason!.Substring(0, 40), child.Summary);
    }

    [Fact]
    public void Registry_RetiredArcsCarryAReason()
    {
        Assert.All(
            OpenArcsRegistry.All.Where(a => a.Status == OpenArcStatus.Retired),
            a => Assert.False(string.IsNullOrWhiteSpace(a.RetiredReason)));
    }

    [Fact]
    public void RelaxationScaleArc_IsRetiredByTheN7LocalTheorem()
    {
        var arc = OpenArcsRegistry.All.Single(
            a => a.Name == "relaxation_scale_as_the_defect_vanishes");
        Assert.Equal(OpenArcStatus.Retired, arc.Status);
        Assert.Contains("PROOF_MISSING_PHASE_RELAXATION_SCALE", arc.ParkedAt);
        Assert.Contains("N = 7", arc.ParkedAt);
        // the linear readout is owned by its own proof; what stays open is nonlinear
        Assert.Contains("PROOF_MISSING_PHASE_SLOW_READOUT", arc.ParkedAt);
        Assert.Contains("PROOF_MISSING_PHASE_SLOW_READOUT", arc.NextStep);
        Assert.Contains("nonlinear d_out and d_2 distance scales", arc.NextStep);
        Assert.Contains("not a finite-defect distance lifetime", arc.NextStep);
        Assert.False(string.IsNullOrWhiteSpace(arc.RetiredReason));
        Assert.Contains("completed", arc.RetiredReason!, StringComparison.OrdinalIgnoreCase);
        Assert.Contains("PROOF_MISSING_PHASE_SLOW_READOUT", arc.RetiredReason!);
    }

    [Fact]
    public void ForcedAndMetArc_ClosesTheSameEnergyBondIff_AndKeepsNewEnergiesAndEqualityBranchOpen()
    {
        var arc = OpenArcsRegistry.All.Single(a => a.Name == "the_forced_and_the_met");

        Assert.Equal(OpenArcStatus.Open, arc.Status);
        Assert.Contains("PROOF_NODE_PAIR_RESOLVENT", arc.NextStep);
        Assert.Contains("SUFFICIENT direction", arc.NextStep);
        // Corollary C: the same-baseline-energy iff on any zero-free fixed-diagonal path
        Assert.Contains("same-baseline-energy iff", arc.NextStep);
        Assert.Contains("r != 0,+1,-1", arc.NextStep);
        Assert.Contains("any zero-free Jacobi path", arc.NextStep);
        // Corollary D: the total count only on the uniform centre-watched family
        Assert.Contains("total-count equality", arc.NextStep);
        Assert.Contains("uniform centre-watched", arc.NextStep, StringComparison.OrdinalIgnoreCase);
        // open: blind energies absent at baseline, with the exact off-centre N=6 example
        Assert.Contains("NEW BLIND ENERGIES", arc.NextStep);
        Assert.Contains("off-centre", arc.NextStep, StringComparison.OrdinalIgnoreCase);
        Assert.Contains("all-knob fixed-energy derivative test has a different", arc.NextStep);
        Assert.Contains("does not determine the total count", arc.NextStep);
        Assert.Contains("EQUALITY branch", arc.NextStep);
        Assert.Contains("STRADDLING failures", arc.NextStep);
        Assert.Contains("epsilon = -2", arc.NextStep);
        Assert.DoesNotContain("a proof of the bond face", arc.NextStep);
        Assert.DoesNotContain("criterion is a READING and not a theorem", arc.NextStep);
    }

    [Fact]
    public void RelaxationScaleArc_AllOddNSuccessorSplitsModFourAndRequiresAFreshN9Route()
    {
        var arc = OpenArcsRegistry.All.Single(
            a => a.Name == "relaxation_scale_as_the_defect_vanishes");

        AssertMissingPhaseContinuation(arc.NextStep);
        Assert.Contains(
            "hard-coded to N = 7 and its 49-dimensional A block; it cannot be run at N = 9",
            arc.NextStep);
        Assert.Contains("new general-N 81-dimensional", arc.NextStep);
        Assert.DoesNotContain("use the exact routines", arc.NextStep, StringComparison.OrdinalIgnoreCase);
    }

    [Fact]
    public void RelaxationScaleArc_HandoffGateRejectsEachLoadBearingDeletion()
    {
        string current = OpenArcsRegistry.All.Single(
            a => a.Name == "relaxation_scale_as_the_defect_vanishes").NextStep;

        string[] loadBearingPhrases =
        {
            "r != 0",
            "r^2 != 1",
            "N ≡ 1 (mod 4) the one-end defect leaves no punctured blind ray",
            "N ≡ 3 (mod 4) one zero-energy blind ray survives",
            "P_0 = 1, P_1 = x, P_k = x P_(k-1) - 4 P_(k-2)",
            "det(x I - h_r) = x P_(N-1) - 4 r^2 P_(N-2)",
            "P_k(x) = 2^k U_k(x/4)",
            "experiments/seats/THE_BLIND_SITE.md Section 5",
            "simulations/seat_pencil.py",
            "adjugate/cofactor",
            "K_r carries an embedded A branch only for N ≡ 3 (mod 4), not at N = 9",
            "does not establish a quadratic discriminant",
            "must be computed separately",
        };

        Assert.All(loadBearingPhrases, phrase =>
        {
            string mutation = current.Replace(phrase, "", StringComparison.Ordinal);
            Assert.NotEqual(current, mutation);
            Assert.ThrowsAny<Exception>(() => AssertMissingPhaseContinuation(mutation));
        });
    }

    private static void AssertMissingPhaseContinuation(string nextStep)
    {
        Assert.Contains("r != 0", nextStep);
        Assert.Contains("r^2 != 1", nextStep);
        Assert.Contains(
            "N ≡ 1 (mod 4) the one-end defect leaves no punctured blind ray",
            nextStep);
        Assert.Contains(
            "N ≡ 3 (mod 4) one zero-energy blind ray survives",
            nextStep);
        Assert.Contains(
            "P_0 = 1, P_1 = x, P_k = x P_(k-1) - 4 P_(k-2)",
            nextStep);
        Assert.Contains(
            "det(x I - h_r) = x P_(N-1) - 4 r^2 P_(N-2)",
            nextStep);
        Assert.Contains("P_k(x) = 2^k U_k(x/4)", nextStep);
        Assert.Contains("experiments/seats/THE_BLIND_SITE.md Section 5", nextStep);
        Assert.Contains("simulations/seat_pencil.py", nextStep);
        Assert.Contains("adjugate/cofactor", nextStep);
        Assert.Contains(
            "K_r carries an embedded A branch only for N ≡ 3 (mod 4), not at N = 9",
            nextStep);
        Assert.Contains("does not establish a quadratic discriminant", nextStep);
        Assert.Contains("must be computed separately", nextStep);
    }

    [Fact]
    public void OneDiagonalMirrorGroup_IsRetired_SpunOutToLinearS3()
    {
        var entry = OpenArcsRegistry.Lookup("one_diagonal_mirror_group");
        Assert.NotNull(entry);
        Assert.Equal(OpenArcStatus.Retired, entry!.Status);
        Assert.Contains("linear_s3_mirror_completion", entry.RetiredReason!);
    }

    [Fact]
    public void StrangerDoor_IsRetired_FifthDoorHung()
    {
        var entry = OpenArcsRegistry.Lookup("stranger_door");
        Assert.NotNull(entry);
        Assert.Equal(OpenArcStatus.Retired, entry!.Status);
        Assert.Contains("provenance badge", entry.RetiredReason!);
    }

    [Fact]
    public void Lookup_RoundtripsByName()
    {
        var entry = OpenArcsRegistry.Lookup("witness_coverage");
        Assert.NotNull(entry);
        Assert.Equal("witness_coverage", entry!.Name);
        Assert.Equal("2026-06-11", entry.Opened);
    }

    [Fact]
    public void Lookup_UnknownReturnsNull()
    {
        Assert.Null(OpenArcsRegistry.Lookup("no_such_arc"));
    }

    [Fact]
    public void Build_HasExactlyOneChildPerRegistryEntry()
    {
        var node = OpenArcsInspectableNode.Build();
        Assert.Equal(OpenArcsRegistry.All.Count, node.Children.Count());
    }

    [Fact]
    public void Build_ChildSummaryCarriesParkedAndNextStep()
    {
        var node = OpenArcsInspectableNode.Build();
        // Decoupled from any specific arc name: the exemplar is whichever arc is still Open,
        // so retiring an arc (e.g. birth_canal_surface, 2026-06-29) cannot re-break this test.
        var entry = OpenArcsRegistry.All.First(a => a.Status == OpenArcStatus.Open);
        var child = node.Children.Single(c => c.DisplayName == entry.Name);
        Assert.Equal($"{entry.Opened} parked: {entry.ParkedAt} -> next: {entry.NextStep}", child.Summary);
    }

    [Fact]
    public void Build_RootSummaryReportsOpenAndRetiredCounts()
    {
        var node = OpenArcsInspectableNode.Build();
        int retired = OpenArcsRegistry.All.Count(a => a.Status == OpenArcStatus.Retired);
        Assert.Contains($"{OpenArcsRegistry.OpenCount} open arc(s)", node.Summary);
        Assert.Contains($"{retired} retired", node.Summary);
    }
}
