using System.Globalization;
using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Symmetry;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The HANDOVER Q has a closed condition: the diagonal incompleteness survivor meets the
/// F50 floor (Tier1Candidate). Resolves the open loose end of the <c>survival_incompleteness_mirror</c>
/// and <c>clock_hand_ladder</c> arcs and the F2b corollary "Open remainder". The live witness is
/// <see cref="IncompletenessSurvivorWitness"/> (<c>inspect --root survivor</c>, the handover node).
///
/// <para><b>THE CONDITION (closed, F50-grounded).</b> The diagonal (p,p) "incompleteness survivor"
/// decays at −2γ·⟨n_XY⟩ with fractional ⟨n_XY⟩ &lt; 1 (the Absorption Theorem, parent
/// <see cref="AbsorptionTheoremClaim"/>), out-surviving the bare band edge - until, as Q rises, its
/// light content reaches the F50-pinned OFF-diagonal floor ⟨n_XY⟩ = 1 (the (0,1) band edge / Uhr 1, Re = −2γ
/// exactly; parent <see cref="F50WeightOneDegeneracyPi2Inheritance"/>). That meeting is the handover.
/// Spectral (state-independent), depends only on Q = J/γ.</para>
///
/// <para><b>THE CHAIN SOLUTION = the coherence horizon's floor crossing.</b> The open XY chain is filling-
/// degenerate (free-fermion/OBC), so the crossing is where the single-excitation {0,2}-coherence pair of
/// <see cref="CoherenceHorizonClaim"/> meets the floor. It coincides with the EP Q*(N) exactly at N=2,3,
/// where the pair is a clean 2×2 and the EP itself sits on the floor (coherence share w2 = ½, Absorption
/// Theorem), and sits below it from N=4 by ((2w2−1)/c)² to leading order (the excess light: the EP is below
/// the floor by 2γ(2w2−1), the pair splits into two real branches below Q*, the darker one reaches the floor
/// at Q_h): 1.97e-4 / 1.50e-3 / 4.97e-3 at N=4/5/6 (live: inspect --root horizon, the excess-light node).</para>
///
/// <para><b>THE RING SOLUTION (even N) = a distinct 2-excitation level crossing; slope √3/(2π) DERIVED.</b>
/// At even N the wrap bond parts the fillings by parity; the survivor is the 2-EXCITATION doublet (2,2)/(N−2,N−2)
/// (particle-hole partners, isospectral; NOT half-filling at N=6, full-Liouvillian-verified there; every even
/// filling carries its level, the half filling too when 4 divides N), in pure XY a
/// free-fermion dephasing mode; at odd N every filling ties instead (read; a pi flux through the ring changes no
/// block's spectrum, PROOF_WEIGHT1_DEGENERACY), the (2,2) block holding the common level. Its handover is a frozen LEVEL CROSSING
/// (a different sector than the SE-EP), growing linearly with asymptotic slope √3/(2π) ≈ 0.276 (DERIVED
/// 2026-06-20, docs/proofs/PROOF_RING_HANDOVER_SLOPE.md, reviewed 2026-07-19: the (2,2) slow mode obeys the SE
/// coherence-ladder dispersion λ²+8γλ+4J²q², light content = 2−√(4−(Qq)²), handover at Qq=√3, the ⟨n_XY⟩ = 1
/// sibling of the SE coherence horizon's EP at Qq=2; ratio Q_h/Q* = √3/2). c_eff = (N/Q_h)² climbs toward
/// 4π²/3 = 13.16, so the Q_h/N of about 0.29 at moderate N is finite-N. Handover and
/// ring SE-EP are mechanistically distinct, their finite-N values crossing near N≈10.</para>
///
/// <para><b>A point of F50's exceptional set (typed as <see cref="ExceptionalCouplingSetClaim"/>).</b> The handover is a point at which the real count on −2γ
/// (the model's weight-1 commutant; F50's 2N for Heisenberg) is exceeded: a real mode of a diagonal block (p,p) sits on the line there, so its γ/J lies in
/// the finite set E(N, G) of docs/proofs/PROOF_WEIGHT1_DEGENERACY.md (the count at exceptional couplings).
/// The Heisenberg chain's corresponding point is 1/Q*_gap(N) at N = 2..5, the smallest point of its E.</para>
///
/// <para>Anchors: <c>simulations/carbon/handover_q.py</c> (self-validating) +
/// <c>docs/ANALYTICAL_FORMULAS.md</c> F2b corollary + <c>IncompletenessSurvivorWitness.cs</c>
/// (the live handover node).</para></summary>
public sealed class HandoverFloorClaim : Claim
{
    /// <summary>Typed parent: the survival law Re = −2γ·⟨n_XY⟩ that sets the survivor's
    /// light content.</summary>
    public AbsorptionTheoremClaim Survival { get; }

    /// <summary>Typed parent: the F50 off-diagonal floor (Re = −2γ, ⟨n_XY⟩ = 1) the survivor rises to.</summary>
    public F50WeightOneDegeneracyPi2Inheritance Floor { get; }

    /// <summary>Typed parent: the chain solution - the handover is the coherence horizon's floor crossing (= Q*(N)
    /// at N=2,3, below it from N=4 by the trace dressing).</summary>
    public CoherenceHorizonClaim ChainSolution { get; }

    public readonly record struct BatteryCase(string Name, string Detail, string Expected, string Actual)
    {
        public bool Passes => string.Equals(Expected, Actual, StringComparison.Ordinal);
    }

    // Lazy: the battery runs several eigendecomposition bisections (incl. an N=8 ring block), and the
    // registry build (KnowledgeRegistryFactory.BuildDefault) constructs every claim eagerly - so without
    // this, every `inspect`/`knowledge` command pays the battery up front. Deferred to first access.
    private readonly Lazy<IReadOnlyList<BatteryCase>> _cases;
    public IReadOnlyList<BatteryCase> Cases => _cases.Value;
    public int PassCount => Cases.Count(c => c.Passes);

    public HandoverFloorClaim(
        AbsorptionTheoremClaim survival,
        F50WeightOneDegeneracyPi2Inheritance floor,
        CoherenceHorizonClaim chainSolution)
        : base("The handover Q (where the incompleteness survivor stops winning and the band edge takes over) has a CLOSED, " +
               "F50-grounded condition: the diagonal (p,p) survivor decays at -2g<n_XY> (Absorption Theorem, <n_XY><1, the " +
               "incomplete out-survives) and brightens with Q until <n_XY> reaches the F50 off-diagonal floor =1 (the (0,1) band " +
               "edge, Re=-2g exactly). CHAIN: filling-degenerate (F125's spectator W, injective there, carries the (1,1) block's spectrum into every (p,p), 1 <= p <= N-1; that no block holds a slower mode is read), so the handover is where the coherence horizon's {0,2} pair meets the floor: " +
               "= the EP Q*(N) exactly at the clean-2x2 N=2,3 (the EP sits on the floor, w2 = 1/2), below it from N>=4 by " +
               "((2w2-1)/c)^2, the trace dressing (1.97e-4 / 1.50e-3 / 4.97e-3 at N=4/5/6). RING at even N: a DISTINCT " +
               "2-excitation (2,2)/(N-2,N-2) doublet (NOT half-filling at N=6; every even filling carries its level, the half filling " +
               "too when 4 divides N; at odd N every filling ties, read) free-fermion LEVEL CROSSING, asymptotic slope " +
               "sqrt3/(2pi)~0.276 DERIVED (PROOF_RING_HANDOVER_SLOPE, reviewed 2026-07-19; the <n_XY> = 1 sibling of Q*, ratio sqrt3/2; " +
               "c_eff climbs toward 4pi^2/3=13.16); " +
               "NOT co-located with the ring SE-EP (their values cross near N~10, benzene's 2.0-vs-1.609 is small-N). " +
               "Tier1Candidate: the chain identity and the mechanism are derived+live (witness bit-for-bit vs Python), and the " +
               "ring asymptotic slope is derived+reviewed (2026-07-19); the finite-N handover values and the Delta-axis " +
               "hump/limit stay verified (N<=10), not proven.",
               Tier.Tier1Candidate,
               "simulations/carbon/handover_q.py (self-validating) + " +
               "docs/ANALYTICAL_FORMULAS.md F2b corollary + " +
               "compute/RCPsiSquared.Diagnostics/Foundation/IncompletenessSurvivorWitness.cs (the handover node, inspect --root survivor)")
    {
        Survival = survival ?? throw new ArgumentNullException(nameof(survival));
        Floor = floor ?? throw new ArgumentNullException(nameof(floor));
        ChainSolution = chainSolution ?? throw new ArgumentNullException(nameof(chainSolution));
        _cases = new Lazy<IReadOnlyList<BatteryCase>>(BuildBattery);
    }

    private static string Fmt(double v) => v.ToString("0.####", CultureInfo.InvariantCulture);

    public override string DisplayName =>
        "The handover Q = the F50-floor condition: chain = the coherence horizon's floor crossing (= Q*(N) at N=2,3 only), even ring = a distinct (2,2) level crossing (Tier1Candidate)";

    public override string Summary =>
        "the handover (the incompleteness survivor's light rises to the F50 floor <n_XY>=1) is closed: the CHAIN handover is " +
        "where the coherence horizon's {0,2} pair meets the floor (= the EP Q*(N) at N=2,3, below it from N=4 by the trace " +
        "dressing ((2w2-1)/c)^2, the square of the EP's excess light over the split coefficient), the even RING is a distinct 2-excitation (2,2) doublet level crossing (the odd ring ties every filling, read), asymptotic slope " +
        "sqrt3/(2pi)~0.276 derived (PROOF_RING_HANDOVER_SLOPE, reviewed 2026-07-19); " +
        $"the same band-edge floor governs the XXZ Delta-axis too (cross-axis universal): the CHAIN Delta*(N) descends to " +
        $"the SU(2) point Delta=1, the RING Delta*(N) HUMPS (peak ~1.31-1.33 near N=9-10, then descends; limit open) - one " +
        $"floor, many climbs; " +
        $"{PassCount}/{Cases.Count} PASS ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("the condition: the survivor meets the F50 floor",
                summary: "the diagonal (p,p) survivor decays at -2g<n_XY> (Absorption Theorem, a_0) with fractional <n_XY><1, " +
                         "out-surviving the bare band edge; the handover is where it brightens to the F50 OFF-diagonal floor " +
                         "<n_XY>=1 (the (0,1) band edge, Re=-2g). Closed, spectral, depends only on Q=J/g.");
            yield return new InspectableNode("chain = the coherence horizon's floor crossing (= Q*(N) at N=2,3 only)",
                summary: "the open XY chain is filling-degenerate, so the handover is where the single-excitation {0,2} pair meets " +
                         "the floor Re=-2g: = the EP Q*(N) exactly at the clean-2x2 N=2,3 (the EP sits on the floor, w2 = 1/2), " +
                         "below it from N>=4 by ((2w2-1)/c)^2, the trace dressing.");
            yield return new InspectableNode("even ring = a distinct (2,2) level crossing, growing",
                summary: "at even N the wrap bond parts the fillings by parity (at odd N every filling ties, read; " +
                         "a pi flux through the ring changes no diagonal block's spectrum); the 2-excitation (2,2)/(N-2,N-2) doublet (NOT " +
                         "half-filling at N=6, the half filling joining its level when 4 divides N; a " +
                         "free-fermion dephasing mode) hands over by a frozen level crossing, asymptotic slope sqrt3/(2pi)~0.276 " +
                         "DERIVED (PROOF_RING_HANDOVER_SLOPE, reviewed 2026-07-19; the <n_XY> = 1 sibling of Q*, ratio sqrt3/2); " +
                         "its values cross the ring SE-EP near N~10. " +
                         "Live: inspect --root survivor (the handover node).");
            yield return new InspectableNode("cross-axis universality: the same floor governs the XXZ Delta-axis",
                summary: "CONFIRMED 2026-06-14 (simulations/xxz_handover_unification.py; arc xxz_axis_handover): the band-edge " +
                         "floor (<n_XY> = 1, the Absorption-Theorem rate 2*gamma) is the handover threshold on BOTH the dephasing (Q) " +
                         "axis AND the Hamiltonian-anisotropy (Delta) axis. Walking H=J(XX+YY)+Delta*ZZ, the Lebensader (the " +
                         "centre's I/Z survivor, the central pair at odd N) overtakes the band edge exactly where its light content crosses 1, a LEVEL CROSSING " +
                         "(frozen Lebensader meets oscillating band edge, the ring family). RESOLVED to N=14 (gamma->0 reduction " +
                         "Delta*<=>gap(R)=2, simulations/xxz_delta_star_descent.py; R = 4 W_p - 4p I for the compression W_p of F50's " +
                         "Hamiltonian end, so gap(R) = 2 is the threshold mu_2 = p - 1/2 of F50's open statement along Delta, ExceptionalCouplingSetClaim): Delta*(N) descends MONOTONICALLY to the " +
                         "SU(2)/Heisenberg point Delta=1 (the closed-system critical point), consistent with EXACTLY 1 (free-exponent " +
                         "fits just above 1, fixed-1/N just below, bracketing it; no finite-N crossing); no clean closed form (phi a " +
                         "1.6e-3 N=4-only accident in the gamma->0 regime). The " +
                         "band edge stays at 2*gamma for ALL Delta - model-independent, since |vac><magnon| is an eigenoperator of " +
                         "[H,.] (the ZZ shifts only Im); F50's 2N count need not hold at Delta!=1 but the FLOOR does.");
            yield return new InspectableNode("cross-topology: the ring Delta-axis humps, it does NOT descend like the chain",
                summary: "RING Delta*(N) RESOLVED 2026-06-14 (simulations/ring_xxz_delta_star_descent.py, " +
                         "self-validating; same gamma->0 reduction, one wrap bond added): the periodic ring is " +
                         "QUALITATIVELY UNLIKE the open chain. Ring Delta*(N) is NON-MONOTONE - both parities rise to a " +
                         "peak ~1.31-1.33 near N=9-10 (odd 1.331@9, even 1.308@10) then DESCEND through N=14; the ring " +
                         "crosses ABOVE the chain near N=7-8 (the chain keeps descending to Delta=1, the ring humps up); " +
                         "and ring N=4 has NO handover (the full half-filling block is tangent to the floor at the XY " +
                         "point Delta=0, peak 0.99998*2g - the K2,2 special case; the reduction is ~1.5% off there). The " +
                         "N->inf limit is OPEN at N<=14 (a power-law fit to the hump degenerates, alpha~33). THE FRAME " +
                         "(reflections/ON_THE_ONE_DIAGONAL.md): the floor 2*gamma is the FIRST RUNG OF THE ONE DIAGONAL " +
                         "popcount(i^j) the light touches - universal, topology-free (the light's question); Delta*(N) is " +
                         "the HAMILTONIAN'S ARGUMENT about that fixed floor, hence topology-dependent. The diagonal is one; " +
                         "the climb is many. So premise 3 (the dissipative handover tracks the closed Delta=1 critical " +
                         "point) is refuted: on the ring the Delta-handover is a dynamical, topology-sensitive scale, not " +
                         "the equilibrium critical point.");
            foreach (var c in Cases)
                yield return new InspectableNode(c.Name,
                    summary: $"{c.Detail}; expected {c.Expected}, got {c.Actual}, " + (c.Passes ? "PASS" : "FAIL"));
            yield return Survival;       // typed parent: the -2g<n_XY> rate
            yield return Floor;          // typed parent: the F50 floor =1
            yield return ChainSolution;  // typed parent: the chain's horizon Q*(N), its handover there at N = 2, 3 and just below from N = 4
        }
    }

    private static IReadOnlyList<BatteryCase> BuildBattery()
    {
        var cases = new List<BatteryCase>();

        // 1. THE FLOOR: the (0,1) band edge sits at <n_XY> = 1 (Re=-2g) exactly (the F50 floor the survivor meets).
        double gamma = 1.0 / 2.0;
        double floor = SectorReductionWitness.SectorSlowest(6, 1.0, Enumerable.Repeat(gamma, 6).ToArray(), 0, 1, TopologyKind.Chain) / (2.0 * gamma);
        cases.Add(new BatteryCase("the F50 floor: the (0,1) band edge <n_XY> = 1 (Re=-2g)",
            $"N=6, Q=2: (0,1) band-edge <n_XY> = {Fmt(floor)}", "1", Math.Abs(floor - 1.0) < 1e-6 ? "1" : Fmt(floor)));

        // 2. CHAIN below Q*(4) by the trace dressing: the (2,2) handover (bisected at 1e-4 in Q) agrees with the
        //    SE-block handover Q_h(4) within that tolerance, and the EP Q*(4) sits above the SE-block Q_h by 1.97e-4
        //    (above the (2,2) reading by 1.56e-4), more than the tolerance. (This case once read "= Q*(4)" at
        //    |diff| < 0.01, fifty times the N=4 gap it was hiding.)
        double qStar4 = IncompletenessSurvivorWitness.CoherenceHorizonQStar[4];
        double qhChain4 = IncompletenessSurvivorWitness.HandoverQ(4, TopologyKind.Chain);
        double qhSe4 = new CoherenceHorizonWitness().HandoverQ(4);
        bool case2 = Math.Abs(qhChain4 - qhSe4) <= 1e-4 && qStar4 - qhSe4 > 1e-4;
        cases.Add(new BatteryCase("chain handover = the floor crossing Q_h(4), below the EP Q*(4)",
            $"HandoverQ(4, chain) = {Fmt(qhChain4)} vs SE-block Q_h(4) = {Fmt(qhSe4)} (tol 1e-4), Q*(4) = {Fmt(qStar4)}",
            "= Q_h(4), < Q*(4)", case2 ? "= Q_h(4), < Q*(4)" : Fmt(qhChain4)));

        // 3. CHAIN below Q* by the trace dressing (N=6): 0 < Q*(6) - handover < 0.02.
        double qhChain6 = IncompletenessSurvivorWitness.HandoverQ(6, TopologyKind.Chain);
        double gap6 = IncompletenessSurvivorWitness.CoherenceHorizonQStar[6] - qhChain6;
        cases.Add(new BatteryCase("chain handover just below Q*(6) (the trace dressing)",
            $"Q*(6) - HandoverQ(6, chain) = {Fmt(gap6)}", "in (0, 0.02)",
            gap6 > 0 && gap6 < 0.02 ? "in (0, 0.02)" : Fmt(gap6)));

        // 4. RING is DISTINCT (the (2,2) V-Effect seam): benzene ring handover != chain handover.
        double qhRing6 = IncompletenessSurvivorWitness.HandoverQ(6, TopologyKind.Ring);
        double sep = Math.Abs(qhRing6 - qhChain6);
        cases.Add(new BatteryCase("ring handover is the distinct (2,2) V-Effect seam (benzene)",
            $"|HandoverQ(6, ring) {Fmt(qhRing6)} - HandoverQ(6, chain) {Fmt(qhChain6)}| = {Fmt(sep)}", "> 0.5",
            sep > 0.5 ? "> 0.5" : Fmt(sep)));

        // 5. RING GROWS (not saturating): HandoverQ(8, ring) - HandoverQ(6, ring) > 0.2.
        double qhRing8 = IncompletenessSurvivorWitness.HandoverQ(8, TopologyKind.Ring);
        double grow = qhRing8 - qhRing6;
        cases.Add(new BatteryCase("ring handover GROWS with N (not saturating)",
            $"HandoverQ(8, ring) {Fmt(qhRing8)} - HandoverQ(6, ring) {Fmt(qhRing6)} = {Fmt(grow)}", "> 0.2",
            grow > 0.2 ? "> 0.2" : Fmt(grow)));

        return cases;
    }

    /// <summary>The shared instance with its three parents built fresh from the Pi2-Foundation roots,
    /// mirroring <see cref="SurvivalIncompletenessMirrorClaim.Shared"/>: lets metadata be read without
    /// the full registry.</summary>
    public static HandoverFloorClaim Shared { get; } =
        new HandoverFloorClaim(
            new AbsorptionTheoremClaim(new Pi2DyadicLadderClaim()),
            new F50WeightOneDegeneracyPi2Inheritance(new Pi2DyadicLadderClaim()),
            CoherenceHorizonClaim.Build());
}
