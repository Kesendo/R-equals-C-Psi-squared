using System.Globalization;
using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Symmetry;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The survival law and the V-Effect/incompleteness are INVERSION-MIRROR PARTNERS on the
/// Pi2 dyadic ladder, and the longest-lived dissipative mode dynamically lives in the incompleteness
/// region on the dispersive ring at even N, the XY chain and the odd ring (read) tying every filling (Tier1Candidate: the algebra is derived + live, the dynamic enactment
/// is verified at N&lt;=7, not proven). The thread (a)+(b) result of the
/// <c>survival_incompleteness_mirror</c> arc; the C# witness is
/// <see cref="IncompletenessSurvivorWitness"/> (<c>inspect --root survivor</c>).
///
/// <para><b>(a) THE ALGEBRA (derived, live).</b> On the Pi2 dyadic ladder a_n = 2^(1-n): the survival
/// law's quantum is <c>a_0 = 2</c> (<see cref="AbsorptionTheoremClaim"/>; Re(lambda) = -2*gamma*&lt;n_XY&gt;,
/// the 2 == the qubit dimension d), and the V-Effect/incompleteness baseline is <c>a_2 = 1/2</c>
/// (<see cref="HalfAsStructuralFixedPointClaim"/> Face 1, C=1/2 == 1/d). They are inversion-mirror
/// partners: <c>MirrorPartnerIndex(0)=2</c>, <c>a_0*a_2 = d*(1/d) = 1</c>, with the self-mirror a_1=1
/// sitting exactly between them, all forced by d^2-2d=0. So "the V-Effect inherits algebraically" is
/// literally typed: it shares the one ladder with the survival law, as its reciprocal mirror. Survival
/// obeys the same law model-independently (the Absorption Theorem; the XY-vs-Heisenberg reconciliation).</para>
///
/// <para><b>(b) THE DYNAMIC ENACTMENT (verified).</b> Below the handover Q the longest-lived mode lives
/// in the incompleteness region (interior filling) on the even ring, and the open XY chain and the odd ring (read) tie every
/// filling - the labels are
/// physical: the open XY CHAIN = conjugated polyene chains / spin chains / the Grotthuss proton wire (filling-
/// degenerate, no unique sector; the half filling, the central pair at odd N, is the Heisenberg/ZZ result, PROOF_WEIGHT1_DEGENERACY Theorem E (d)); RING = aromatic rings / light-harvesting macrocycles (at even N the
/// even fillings, (2,2)/(N-2,N-2) at N = 6, the half filling among them when 4 divides N; at odd N every filling tied, read, a pi flux through the ring changing no diagonal block's spectrum). The HUB-LOCALIZED central-spin STAR (NV centre / quantum dot / the mediator) is the
/// COUNTEREXAMPLE: its survivor is the boundary hub coherence (1,1)/(N-1,N-1); with a ZZ term a hop between
/// the hub and an arm is detuned by the other arms' imbalance (the detuning form of PROOF_WEIGHT1_DEGENERACY's
/// Zeno end, the hops' own share read on the stars N = 4..7, not proved there), in XY the boundary wins only at
/// order (J/gamma)^6 at the Zeno end, consistent with the spins' exchange statistics (free fermions on the star tie). Lifetime &lt;n_XY&gt; ~ c*Q^2/N^2, ring/chain -&gt; 4
/// (the cyclic-vs-open k_min^2 ratio, model-independent, the SAME 4x CHAIN_GAP reports for Heisenberg) -
/// a SEPARATE 1/N^2 magnon-admixture inheritance from the Pi2 dyadic CONSTANT ladder, the two meeting at
/// the per-mode Absorption Theorem (a_0).</para>
///
/// <para><b>RESOLVED (2026-06-14).</b> (from <see cref="VacuumBlockReductionClaim"/>) the V-Effect
/// (Pauli-string weight w=N/2 self-pair) is NOT the {0,2}-coherence (n_diff) survivor: it is a different
/// decomposition (weight vs bra-ket disagreement count); this claim is the constant-mirror + the
/// light-survivor, AND the finer verdict: a different grading
/// (w = n_diff + Z-shadow; dark, peaks at w=N-1 rather than w=N/2). The grading is not derived
/// from F94; as a reading, reflections/THE_VIEW_ONTO_THE_MEMORY.md puts its carbon painter system's
/// slow/fast storage split on the same axis as the Born-rule mirror's 97/3, whose dominant |00⟩
/// row F94 closes to leading order (the other rows' leading slopes are F96).</para>
///
/// <para>Typed parents: <see cref="AbsorptionTheoremClaim"/> (a_0, the survival law) +
/// <see cref="HalfAsStructuralFixedPointClaim"/> (a_2, the incompleteness baseline).
/// Anchors: <c>compute/RCPsiSquared.Core/Symmetry/Pi2DyadicLadderClaim.cs</c> (the a_0&lt;-&gt;a_2 mirror) +
/// <c>simulations/carbon/incompleteness_survivor.py</c> + <c>simulations/carbon/_xy_vs_heisenberg_slowmode.py</c> +
/// <c>compute/RCPsiSquared.Diagnostics/Foundation/IncompletenessSurvivorWitness.cs</c>.</para></summary>
public sealed class SurvivalIncompletenessMirrorClaim : Claim
{
    /// <summary>Typed parent a_0: the survival law (Absorption Theorem), the n=0 ladder anchor.</summary>
    public AbsorptionTheoremClaim Survival { get; }

    /// <summary>Typed parent a_2: the V-Effect/incompleteness baseline (C=1/2), the n=2 ladder anchor.</summary>
    public HalfAsStructuralFixedPointClaim Incompleteness { get; }

    public readonly record struct BatteryCase(string Name, string Detail, string Expected, string Actual)
    {
        public bool Passes => string.Equals(Expected, Actual, StringComparison.Ordinal);
    }

    // Lazy: the battery solves the N = 6 survivor sectors, and the registry build constructs every claim.
    private readonly Lazy<IReadOnlyList<BatteryCase>> _cases;
    public IReadOnlyList<BatteryCase> Cases => _cases.Value;
    public int PassCount => Cases.Count(c => c.Passes);

    public SurvivalIncompletenessMirrorClaim(AbsorptionTheoremClaim survival, HalfAsStructuralFixedPointClaim incompleteness)
        : base("Survival mirrors incompleteness: the survival law (a_0=2=AbsorptionTheorem, the 2gamma quantum = qubit dim d) " +
               "and the V-Effect/incompleteness (a_2=1/2=Half, C=1/2 = 1/d) are inversion-mirror partners on the Pi2 dyadic " +
               "ladder (a_0*a_2 = d*(1/d) = 1, self-mirror a_1=1 between, forced by d^2-2d=0) - the algebra of 'der V-Effekt " +
               "vererbt sich', DERIVED+live. Dynamically VERIFIED (N<=7): below the handover Q the longest-lived mode lives in " +
               "the incompleteness region on the DISPERSIVE RING at even N (its even fillings, (2,2)/(N-2,N-2) at N = 6), while " +
               "the open XY CHAIN and the odd ring (read) are filling-degenerate, the half filling (the central pair at odd N) being " +
               "the Heisenberg/ZZ result; " +
               "the hub-localized central-spin STAR is the boundary counterexample. Lifetime <n_XY> ~ Q^2/N^2, ring/chain->4 " +
               "(model-independent), a separate 1/N^2 inheritance from the dyadic constants. RESOLVED (2026-06-14): the " +
               "Pauli-weight w=N/2 V-Effect is DISTINCT from the {0,2}-coherence (w = n_diff + Z-shadow, two gradings).",
               Tier.Tier1Candidate,
               "compute/RCPsiSquared.Core/Symmetry/Pi2DyadicLadderClaim.cs + " +
               "simulations/carbon/incompleteness_survivor.py + " +
               "simulations/carbon/_xy_vs_heisenberg_slowmode.py + " +
               "compute/RCPsiSquared.Diagnostics/Foundation/IncompletenessSurvivorWitness.cs")
    {
        Survival = survival ?? throw new ArgumentNullException(nameof(survival));
        Incompleteness = incompleteness ?? throw new ArgumentNullException(nameof(incompleteness));
        _cases = new(() => BuildBattery(survival));
    }

    /// <summary>a_0 = 2 (the survival quantum, == the qubit dimension d), live from the ladder.</summary>
    public double A0 => Survival.Ladder.Term(0);

    /// <summary>a_2 = 1/2 (the incompleteness baseline, == 1/d), live from the ladder.</summary>
    public double A2 => Survival.Ladder.Term(2);

    /// <summary>The mirror partner index of a_0: 2 (so a_0's partner IS a_2).</summary>
    public int MirrorPartnerOfSurvival => Survival.Ladder.MirrorPartnerIndex(0);

    /// <summary>a_0 * a_2 = d*(1/d) = 1 (the inversion-mirror identity), live.</summary>
    public double MirrorProduct => Survival.Ladder.ProductWithMirrorPartner(0);

    // Culture-invariant renderings for the prose summaries (so a_2 prints "0.5", not "0,5" on a
    // German locale), matching the InvariantCulture formatting the sibling claims use.
    private static string Fmt(double v) => v.ToString("0.#", CultureInfo.InvariantCulture);
    private string A0Text => Fmt(A0);
    private string A2Text => Fmt(A2);
    private string MirrorProductText => Fmt(MirrorProduct);
    private string MirrorPartnerText => MirrorPartnerOfSurvival.ToString(CultureInfo.InvariantCulture);

    public override string DisplayName =>
        "Survival mirrors incompleteness: a_0 (2gamma) and a_2 (C=1/2) are Pi2-ladder mirror partners (Tier1Candidate)";

    public override string Summary =>
        $"the survival law (a_0={A0Text}) and the V-Effect/incompleteness (a_2={A2Text}) are inversion-mirror partners " +
        $"(a_0*a_2={MirrorProductText}=d*1/d); dynamically the longest-lived mode is the interior incompleteness coherence on " +
        $"the dispersive ring at even N, the odd ring (read) and the XY chain filling-degenerate, the central-spin star the boundary counterexample; {PassCount}/{Cases.Count} PASS ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("(a) the algebra: a_0 <-> a_2 mirror",
                summary: $"a_0={A0Text} (survival quantum 2gamma == qubit dim d) and a_2={A2Text} (incompleteness C=1/2 == 1/d) " +
                         $"are Pi2-ladder inversion-mirror partners: MirrorPartnerIndex(0)={MirrorPartnerText}, " +
                         $"a_0*a_2={MirrorProductText}=d*(1/d), self-mirror a_1=1 between, forced by d^2-2d=0.");
            yield return new InspectableNode("(b) the dynamic enactment (the incomplete survives on the even ring)",
                summary: "below the handover Q the longest-lived mode is the interior incompleteness coherence on the dispersive " +
                         "RING at even N (its even fillings, (2,2)/(N-2,N-2) at N = 6); the odd ring (read) and the open XY CHAIN are " +
                         "filling-degenerate (no unique sector - the half filling, the central pair at odd N, is " +
                         "the Heisenberg/ZZ result, CHAIN_GAP); the hub-localized central-spin star is the boundary counterexample. " +
                         "Lifetime <n_XY> ~ Q^2/N^2, ring/chain -> 4 (model-independent). Live: inspect --root survivor.");
            foreach (var c in Cases)
                yield return new InspectableNode(c.Name,
                    summary: $"{c.Detail}; expected {c.Expected}, got {c.Actual}, " + (c.Passes ? "PASS" : "FAIL"));
            yield return Survival;          // typed parent a_0
            yield return Incompleteness;    // typed parent a_2
        }
    }

    private static string Classify(int n, int pc, int pr)
    {
        if (pc != pr) return "band-edge";
        if (n % 2 == 0 && pc == n / 2) return "centre";
        if (pc >= 2 && pc <= n - 2) return "off-centre interior";
        if (pc == 1 || pc == n - 1) return "boundary";
        return "?";
    }

    private static IReadOnlyList<BatteryCase> BuildBattery(AbsorptionTheoremClaim survival)
    {
        string R(double v) => v.ToString("0.######", CultureInfo.InvariantCulture);
        var L = survival.Ladder;
        var cases = new List<BatteryCase>();

        // (a) the algebra, live from the ladder.
        cases.Add(new BatteryCase("a_0 = 2 (survival quantum = qubit dim d)",
            "Pi2 ladder Term(0)", "2", R(L.Term(0))));
        cases.Add(new BatteryCase("a_2 = 1/2 (incompleteness baseline = 1/d)",
            "Pi2 ladder Term(2)", "0.5", R(L.Term(2))));
        cases.Add(new BatteryCase("a_0's mirror partner IS a_2 (index 2)",
            "MirrorPartnerIndex(0)", "2", L.MirrorPartnerIndex(0).ToString(CultureInfo.InvariantCulture)));
        cases.Add(new BatteryCase("a_0 * a_2 = d*(1/d) = 1 (the inversion mirror)",
            "ProductWithMirrorPartner(0)", "1", R(L.ProductWithMirrorPartner(0))));

        // (b) the dynamic enactment via the witness (carbon XY, N=6, Q=1.5, below the handover).
        // chain: for the rate-based ring/chain ratio (the rate is well-defined though its sector is degenerate).
        var chain = IncompletenessSurvivorWitness.Survivor(6, 1.5, TopologyKind.Chain);
        var ring = IncompletenessSurvivorWitness.Survivor(6, 1.5, TopologyKind.Ring);
        var star = IncompletenessSurvivorWitness.Survivor(6, 1.5, TopologyKind.Star);
        bool chainDegen = IncompletenessSurvivorWitness.IsFillingDegenerate(6, 1.5, TopologyKind.Chain);
        bool ringSplit = !IncompletenessSurvivorWitness.IsFillingDegenerate(6, 1.5, TopologyKind.Ring);
        cases.Add(new BatteryCase("chain = filling-degenerate (XY free-fermion, no unique survivor sector)",
            "N=6 Q=1.5: every (p,p) sector shares the slowest rate (the dead-centre is the Heisenberg/ZZ result)",
            "filling-degenerate", chainDegen ? "filling-degenerate" : "split"));
        cases.Add(new BatteryCase("ring survivor = off-centre interior (dispersive, even filling)",
            $"N=6 Q=1.5 -> sector ({ring.PCol},{ring.PRow}), filling split {ringSplit}", "off-centre interior",
            ringSplit ? Classify(6, ring.PCol, ring.PRow) : "degenerate"));
        // the odd ring ties every filling, read here at finite Q; K = prod_{l odd} Z_l flips every bond of an odd ring but
        // the wrapped one, so, with the transpose, a pi flux through it changes no diagonal block's spectrum at any Q, and at the
        // Zeno end the ladder carries the tie (PROOF_WEIGHT1_DEGENERACY, gate row Z14)
        bool oddRingDegen = IncompletenessSurvivorWitness.IsFillingDegenerate(5, 1.5, TopologyKind.Ring);
        cases.Add(new BatteryCase("odd ring = filling-degenerate (read; a pi flux through it changes no diagonal block's spectrum)",
            "N=5 Q=1.5: every (p,p) sector shares the slowest rate", "filling-degenerate",
            oddRingDegen ? "filling-degenerate" : "split"));
        cases.Add(new BatteryCase("star survivor = boundary (central-spin counterexample)",
            $"N=6 Q=1.5 -> sector ({star.PCol},{star.PRow})", "boundary", Classify(6, star.PCol, star.PRow)));
        double ratio = chain.NXy > 1e-9 ? ring.NXy / chain.NXy : 0.0;
        bool ratioOk = ratio >= 3.5 && ratio <= 4.5;
        cases.Add(new BatteryCase("ring/chain lifetime ratio ~ 4 (cyclic-vs-open k_min^2)",
            $"ring <n_XY>/chain <n_XY> = {R(ratio)}", "~4", ratioOk ? "~4" : R(ratio)));

        return cases;
    }

    /// <summary>The shared instance with its parents built from the Pi2-Foundation root, mirroring
    /// <see cref="VacuumBlockReductionClaim.Shared"/>: lets metadata be read without the full registry.</summary>
    public static SurvivalIncompletenessMirrorClaim Shared { get; } =
        new SurvivalIncompletenessMirrorClaim(
            new AbsorptionTheoremClaim(new Pi2DyadicLadderClaim()),
            new HalfAsStructuralFixedPointClaim());
}
