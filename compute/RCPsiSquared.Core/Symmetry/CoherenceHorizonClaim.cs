using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>The coherence horizon Q*(N) (Tier 1 derived).
///
/// <para><b>Where this sits</b> (returning-reader compass, so the EP-character seams stop tripping us):
/// this is the <b>(1,1) SE-SE coherence block</b>'s real-axis <b>DEFECTIVE</b> √-EP — a single-particle
/// ε-pair driven together by γ (a Jordan block, at Re = −2γ for N = 2, 3 and below it from N = 4 on). It is a DIFFERENT pair
/// from the same block's <b>−4γ DIABOLIC</b> point (a sum-coincidence ε_a−ε_b = ε_c−ε_d, semisimple,
/// present already at γ=0). One free-fermion-kernel rule covers both: <i>defective</i> = a γ-driven
/// single-particle coalescence (Jordan, √-branch); <i>diabolic</i> = a
/// frequency-difference coincidence (semisimple, number-theoretic, at γ=0). The artifact-free test is
/// <c>EpCharacterWitness</c> / <c>inspect --root epcharacter</c>. Convention: Q = J/γ in the carrier /
/// (J/2)(XX+YY) normalization (the F89 octic's q = Q/2; see <c>docs/GLOSSARY.md</c> "The coupling ratio
/// q and Q"). Siblings on the same EP-character seam: <c>F89Path3OcticEpClaim</c> (the (1,2) octic's
/// on-axis diabolic), <c>experiments/spectral/F89_MONODROMY_MIRROR.md</c> (the (1,2) octic's off-axis defective
/// branch points), <c>F86/LocalGlobalEpLink</c> (the (1,2) block's own points).</para>
///
/// Q*(N) is the single-excitation EP, where the slowest mode of the (1,1) block coalesces:
/// Q*(2)=1, Q*(3)=√2, Q*(4)=1.87874, Q*(5)=2.37367. Sweeping Q = J/γ downward, the slowest
/// non-zero mode of the FULL Liouvillian stops oscillating (the coherence hand freezes) at a
/// slightly smaller Q, the handover Q_h = 1 / √2 / 1.87854 / 2.37217, the same pair's floor
/// crossing; the two are one event at N=2,3 and separate from N=4. N=2 (Q*=1) is the exceptional point
/// itself, where the ±J band mode ceases to be the gap mode. That coalescence on the line is F50's
/// exceptional point at N=2, γ/J = 2 in the Pauli convention (carrier Q = 1), and at N=3 the XY EP at
/// Q*(3) = √2 is a point of the XY chain's exceptional set (docs/proofs/PROOF_WEIGHT1_DEGENERACY.md, the
/// count at exceptional couplings).
///
/// <para>What the Hückel side supplies, and where it stops. The single-excitation block of H in the site
/// basis IS the Hückel matrix at α=0, β=J: Jordan-Wigner sends (J/2)Σ(X_lX_{l+1} + Y_lY_{l+1}) onto the
/// tridiagonal hopping matrix itself, so <c>CoherenceHorizonWitness.HuckelResidual</c> is exactly 0.0 at
/// N=2..6, with the Heisenberg chain rejected as its control. That inheritance is a statement about the
/// HAMILTONIAN and it ends there. Both Q*(N) and Q_h(N) are readings of the DEPHASING side, and a Hückel
/// or Frost construction is a STATIC spectrum with no γ, no bath and no time in it, so it holds no
/// threshold for a ladder to agree with, and no independent chemistry computation was ever on the other
/// side of that comparison (a threshold read off the Hückel side's own dephasing extension is untested
/// here, not non-existent). The three decimals √2 / 1.879 / 2.372 that
/// <c>docs/carbon/FROST_CIRCLE_AS_THE_CLOCK_FACE.md</c> tabulates are Q_h's, computed by that note's own
/// script from this same XY/Z-dephasing Liouvillian under the labels β ↔ J; at N=5 the EP would print
/// 2.374 instead. Nothing from a carbon material enters that ladder at any point.</para>
///
/// <para>What is VERIFIED N=2..5: the ladder Q*(N), the band-edge
/// coincidence Q*(N) = 2cos(π/(N+1)) at N=2,3 only, and (corrected 2026-06-13, phase-rigidity
/// review) the freezing mechanism. The mode that COALESCES at Q*(N) is the {0,2}-coherence
/// (population / antisymmetric-coherence block: all of its weight on n_diff ∈ {0, 2}) at ALL N=2..5, a
/// genuine square-root EP (phase rigidity r → 0, Im ∝ √(Q−Q*)); there is NO sector bifurcation at N=4.
/// Its weights are ½/½ (⟨n_diff⟩ = 1, the floor Re = −2γ) at N=2,3 ONLY, where the pair is a clean 2×2;
/// from N=4 its coherence share w2 exceeds ½ (0.5072 / 0.5177 at N=4/5) and, by the Absorption Theorem
/// Re λ = −2γ⟨n_diff⟩ = −4γ·w2, the coalescer sits BELOW the floor by 2γ(2w2−1) at every Q ≥ Q*. The band
/// edge 2cos(π/(N+1)) is the co-located SURVIVOR (the |vac⟩⟨ψ_k| coherence hand, Uhr 1, γ-protected,
/// r ≈ 1, ⟨n_diff⟩ = 1 exactly); the two share the floor at N=2,3 only, and exactly there for a reason: at an
/// EP the pair's light is its Jordan plane's mean light (the trace-midpoint 2×2 of PROOF_F86B_UNIVERSAL_SHAPE),
/// and a plane of one population direction (light 0) and one coherence direction (light 2) has mean 1.
/// Consequence: the takeover of the FULL Liouvillian's clock is a second event, the handover Q_h where the
/// split pair's darker real branch reaches the floor (an exact crossing between blocks of opposite (−1)^{n_XY}
/// parity, never avoided), Q_h = Q* − ((2w2−1)/c)² to leading order (1.87854 / 2.37217 at N=4/5 against the
/// EP's 1.87874 / 2.37367; equal at N=2,3), live at inspect --root horizon. So Q*(N) is a
/// {0,2}-coherence EP (the erasure point, which climbs the ladder), and the band edge (Uhr 1, which survives)
/// takes the clock over there at N = 2, 3 and at Q_h, just below it, from N = 4 on. The closed form
/// (resolved 2026-06-13, single-excitation reduction): Q*(N) reduces 4^N → N² (the coalescing mode
/// is single-excitation, so Q*(N) is the EP of the Haken-Strobl Liouvillian); at N=2,3 the pair are
/// roots of λ²+4γλ+c·J²=0 (c=4, 2), giving Q* = 2/√c = 1, √2 exactly; at N≥4 the pair is collectively
/// dressed (no clean 2×2), the exact condition transcendental, Q* a diffusive ~linear growth with asymptotic
/// slope DERIVED = 2/π (2026-06-15, PROOF_COHERENCE_HORIZON_SLOPE: the resummed coherence-range ladder gives
/// λ²+8γλ+4J²q², EP at Q*=2/q_min → 2N/π; the ring sibling is exactly half, 1/π).
/// Tier1Derived (2026-07-19): the two pieces that kept it a candidate are both closed. The gap-dominance is
/// PROVEN (docs/proofs/PROOF_CHAIN_GAP_DOMINANCE.md, which already graduated the parent
/// <see cref="ClockHandLadderClaim"/>), and the ring 2-excitation (2,2)/(N−2,N−2) doublet V-Effect seam
/// (at N = 6 not the half filling: there the (2,2) block's handover Q_h matches the full-L survivor and the
/// half-filling (3,3) block's does not; every even filling carries the (2,2) level, the half filling among them when
/// 4 divides N) is resolved by docs/proofs/PROOF_RING_HANDOVER_SLOPE.md: slope Q_h → N·√3/(2π),
/// the ⟨n_XY⟩ = 1 sibling of Q*, adversarially reviewed 2026-07-19 (two refute-first lenses, independent
/// rebuilds; the proof's Review section holds the record). Concrete ring instance:
/// the N=6 ring's own Q* = 1.609 (simulations/carbon/benzene_two_clocks.py).</para>
///
/// <para>Live witnesses: <c>inspect --root horizon</c>
/// (<c>compute/RCPsiSquared.Diagnostics/Foundation/CoherenceHorizonWitness.cs</c>, the ladder + the eig
/// phase-rigidity reading) and <c>inspect --root epcharacter</c>
/// (<c>compute/RCPsiSquared.Diagnostics/Foundation/EpCharacterWitness.cs</c>, the ARTIFACT-FREE EP-
/// character verdict: the non-eig sibling of <see cref="Numerics.PhaseRigidity"/> that shows the
/// EP to be DEFECTIVE: as Q → Q* the pair's split closes while the departure from normality of its 2×2
/// compression stays near 4; gate-first on a known defective + diabolic toy).</para>
///
/// <para>Typed parents: <see cref="ClockHandLadderClaim"/> (the horizon IS the clock's Q-floor made
/// exact: where the coherence hand finally freezes) and <see cref="F2bXyChainSpectrumPi2Inheritance"/>
/// (the band edge 2cos(π/(N+1)) the horizon coincides with at N=2,3).</para>
///
/// <para>Anchors: <c>docs/ANALYTICAL_FORMULAS.md</c> F2b corollary "Coherence horizon Q*(N)" +
/// <c>docs/carbon/FROST_CIRCLE_AS_THE_CLOCK_FACE.md</c> (the Hückel-side companion) +
/// <c>compute/RCPsiSquared.Diagnostics/Foundation/CoherenceHorizonWitness.cs</c> (the live lab,
/// <c>inspect --root horizon</c>).</para></summary>
public sealed class CoherenceHorizonClaim : Claim
{
    /// <summary>Parent: the two clocks. The coherence horizon is the clock's Q-floor made exact,
    /// the Q below which the coherence hand finally freezes.</summary>
    public ClockHandLadderClaim Horizon { get; }

    /// <summary>Parent: the F2b band edge 2J·cos(π/(N+1)) the horizon coincides with at N=2,3.</summary>
    public F2bXyChainSpectrumPi2Inheritance BandEdge { get; }

    public CoherenceHorizonClaim(
        ClockHandLadderClaim horizon,
        F2bXyChainSpectrumPi2Inheritance bandEdge)
        : base("The coherence horizon Q*(N) = 1 / √2 / 1.87874 / 2.37367 for N=2..5 (the single-excitation EP); the " +
               "full Liouvillian's clock is handed over at Q_h = 1 / √2 / 1.87854 / 2.37217, equal to the EP at N=2,3 " +
               "and below it from N=4 by the trace dressing ((2w2−1)/c)². Both are readings of the dephasing side. What " +
               "the Hückel matrix supplies is the HAMILTONIAN, exactly: the single-excitation block of H is that matrix at " +
               "α=0, β=J, entry for entry (residual 0.0, the ZZ diagonal weight as control), and a STATIC Frost or " +
               "Hückel spectrum holds no threshold for the ladder to agree with; that is a fact about the " +
               "construction and not about a molecule, the load-bearing statement being that no independent " +
               "chemistry computation was ever on the other side of that comparison. N=2 (Q*=1) is the exceptional point itself. " +
               "The mode that coalesces at Q*(N) is the {0,2}-coherence " +
               "at ALL N=2..5, a genuine √-EP, on the floor Re = −2γ (weights ½/½) at N=2,3 only and below it from N=4; " +
               "the band edge is the co-located γ-protected survivor (no bifurcation at N=4). Closed form (2026-06-13): Q*(N) reduces to the single-excitation (Haken-Strobl) Liouvillian; " +
               "N=2,3 the pair are roots of λ²+4γλ+c·J²=0 (c=4,2) so Q*=2/√c=1,√2 exactly; N≥4 collectively dressed, " +
               "the exact condition transcendental; the asymptotic slope is DERIVED = 2/π " +
               "(PROOF_COHERENCE_HORIZON_SLOPE: the resummed coherence-ladder dispersion λ²+8γλ+4J²q², EP at Q*=2/q_min → 2N/π).",
               Tier.Tier1Derived,
               "docs/ANALYTICAL_FORMULAS.md F2b corollary \"Coherence horizon Q*(N)\" + " +
               "docs/carbon/FROST_CIRCLE_AS_THE_CLOCK_FACE.md (the Hückel-side companion) + " +
               "compute/RCPsiSquared.Diagnostics/Foundation/CoherenceHorizonWitness.cs (CoherenceHorizonWitness, inspect --root horizon) + " +
               "docs/proofs/PROOF_COHERENCE_HORIZON_SLOPE.md (the asymptotic slope 2/π) + simulations/coherence_horizon_slope.py")
    {
        Horizon = horizon ?? throw new ArgumentNullException(nameof(horizon));
        BandEdge = bandEdge ?? throw new ArgumentNullException(nameof(bandEdge));
    }

    public override string DisplayName => "The coherence horizon Q*(N): the EP and the clock's handover";

    public override string Summary =>
        $"Q*(N) = 1/√2/1.87874/2.37367 (N=2..5), the EP; the clock's takeover is the handover Q_h = 1/√2/1.87854/2.37217 " +
        $"(= Q* at N=2,3, below it from N=4 by the trace dressing). Both are readings of the dephasing side; what the Hückel matrix supplies is the Hamiltonian, exactly (the single-excitation block IS that matrix at α=0, β=J, residual 0.0). " +
        $"N=2 (Q*=1) is the EP itself; the {{0,2}}-coherence coalesces (√-EP) at every N, on the floor at N=2,3 only. Closed form (2026-06-13): Q*(N) is " +
        $"the single-excitation (Haken-Strobl) EP, λ²+4γλ+c·J²=0 at N=2,3 (Q*=2/√c=1,√2), transcendental N≥4; " +
        $"asymptotic slope 2/π (derived) ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("the ladder (verified N=2..5)",
                summary: "Q*(N) = 1 / √2 / 1.87874 / 2.37367 for N=2..5, the EP read on the single-excitation block; the " +
                         "handover Q_h = 1 / √2 / 1.87854 / 2.37217 is the second event, and it is Q_h that " +
                         "inspect --root horizon bisects on Symphony.Clock.Omega at J=1. The three " +
                         "decimals √2 / 1.879 / 2.372 that docs/carbon/FROST_CIRCLE_AS_THE_CLOCK_FACE.md tabulates are the " +
                         "HANDOVER's, computed by that note's own script from this same Liouvillian under the labels β ↔ J; " +
                         "at N=5 the EP would print 2.374. Live: inspect --root horizon.");
            yield return new InspectableNode("what the Hückel matrix supplies (exact)",
                summary: "the single-excitation block of H in the site basis IS the Hückel matrix at α=0, β=J, entry for entry: " +
                         "(J/2)(X_lX_{l+1} + Y_lY_{l+1}) = J(σ⁺σ⁻ + h.c.), so restricting this number-conserving chain to the " +
                         "one-excitation sector leaves the tridiagonal hopping matrix, and CoherenceHorizonWitness.HuckelResidual " +
                         "is exactly 0.0 at N=2..6 and at couplings that are not dyadic. That is the whole of the inheritance and " +
                         "it is a statement about the HAMILTONIAN, and about the XY chain rather than spin chains in general: the " +
                         "ZZ term puts weight on the single-excitation diagonal where the Hückel matrix carries none, which is the " +
                         "control. Both thresholds are readings of the DEPHASING side, and a STATIC Frost or Hückel spectrum has " +
                         "no term for it, so it carries no threshold for the ladder to agree with. The narrower statement this " +
                         "repair actually rests on: no independent chemistry computation was ever on the other side of that " +
                         "comparison. Whether a threshold read off the Hückel side's OWN dephasing extension agrees is untested " +
                         "here, not non-existent.");
            yield return new InspectableNode("the EP base (N=2)",
                summary: "Q*(2) = 1 is the exceptional point itself (γ=J), where the ±J band mode ceases to be the gap mode.");
            yield return new InspectableNode("the band-edge coincidence (N=2,3)",
                summary: "Q*(N) = 2cos(π/(N+1)) at N=2,3 ONLY: 1 = 2cos60°, √2 = 2cos45°. A low-N accident, departing at " +
                         "N≥4 (Q*(4)=1.8787 ≠ φ=1.618); this is why the √2 looked exact at N=3 (the clean 2×2) and the rest is transcendental.");
            yield return new InspectableNode("the EP mechanism: the {0,2}-coherence coalesces at every N",
                summary: "corrected 2026-06-13 (phase-rigidity review, superseding an earlier \"sector bifurcation at N=4\" " +
                         "reading that was an argmax-Re / Im-tracking artifact). The mode that coalesces at Q*(N) is the " +
                         "{0,2}-coherence (population/antisymmetric block, all weight on n_diff ∈ {0,2}; the split ½/½ and " +
                         "⟨n_diff⟩=1 at N=2,3 only, w2 = 0.5072/0.5177 at N=4/5) at ALL N=2..5, a genuine square-root EP, READ AS A LIMIT (gate-first on known defective + diabolic " +
                         "toys, diabolic control at γ=0): as Q → Q* the pair's split closes as √(Q−Q*) while the departure from " +
                         "normality of its 2×2 compression stays, 4 at N=2,3 and 3.89/3.76 at N=4/5 in units of γ, so at Q* two " +
                         "equal eigenvalues share one eigenvector. The eig-phase-rigidity r → 0 (the older read; r at Q* ≈ 0.0/0.015/0.026 " +
                         "at N=3/4/5) is grid-sensitive (Kmax swings orders of magnitude under ΔQ=1e-3, sitting on the coalescence) " +
                         "and small beside an exceptional point as well as at it, so it CORROBORATES the EP here but is not load-bearing; the " +
                         "limit above is. NO bifurcation at N=4. The band edge 2cos(π/(N+1)) " +
                         "(Im = φ at N=4, √3 at N=5) is the " +
                         "co-located SURVIVOR, the γ-protected |vac⟩⟨ψ_k| coherence hand (Uhr 1, r ≈ 1, ⟨n_diff⟩=1 exactly), " +
                         "sharing the floor Re = −2γ with the coalescer at N=2,3 only: by the Absorption Theorem Re λ = −2γ⟨n_diff⟩, " +
                         "and from N=4 the coalescer's ⟨n_diff⟩ = 2w2 > 1 puts it below the floor; the clock's takeover is then the " +
                         "handover Q_h = Q* − ((2w2−1)/c)², a second event (inspect --root horizon). So Q*(N) is a " +
                         "{0,2}-coherence EP (the erasure point, climbs the ladder), and the band edge (Uhr 1, which survives) " +
                         "takes the clock over there at N=2,3 and at Q_h, just below it, from N=4 on. " +
                         "Probe: simulations/coherence_horizon_se_block.py + simulations/review_coherence_horizon_ep.py. " +
                         "Live artifact-free witness (the non-eig sibling of PhaseRigidity, gate-first): " +
                         "inspect --root epcharacter (EpCharacterWitness), which recomputes split and departure at " +
                         "inspect time and reads DEFECTIVE at every N=2..5.");
            yield return new InspectableNode("the closed form: the single-excitation (Haken-Strobl) reduction",
                summary: "resolved 2026-06-13 (Approach A). Q*(N) reduces 4^N → N²: the coalescing mode is single-" +
                         "excitation, so Q*(N) is the EP of the single-excitation (Haken-Strobl) Liouvillian, the N-site " +
                         "dephased tight-binding chain (an EXACT sub-spectrum by block invariance, the two eigensolvers " +
                         "agreeing to 7e-15 at N=2..4 with no eigenvalue equal bit for bit). At N=2,3 the " +
                         "coalescing pair are the roots of λ²+4γλ+c·J²=0 with c constant (sum=−4γ, product=c·J² are γ-" +
                         "independent identities; c=4, 2), so Q*=2/√c = 1, √2 EXACTLY — the structural form of the low-N " +
                         "accident (the whole clean 2×2, not just the value, exists only at N=2,3). At N≥4 the pair is " +
                         "collectively dressed (the trace departs from −4γ), no clean 2×2, the exact condition transcendental: " +
                         "a diffusive long-wavelength critical damping with asymptotic slope DERIVED = 2/π (the resummed coherence-" +
                         "range ladder dispersion λ²+8γλ+4J²q², EP at Q*=2/q_min → 2N/π; the nearest-neighbour telegrapher truncation " +
                         "gives the wrong √2/π; canonical Q*(4)=1.87874, Q*(5)=2.37367). Verifiers coherence_horizon_se_block.py + " +
                         "coherence_horizon_slope.py (self-validating); proof PROOF_COHERENCE_HORIZON_SLOPE.md.");
            yield return new InspectableNode("the N=6 ring + the V-Effect seam (ring-specific)",
                summary: "the N=6 XX+YY ring with all-site dephasing (2026-06-13, verifier simulations/carbon/benzene_two_clocks.py). " +
                         "Its coherence horizon (Uhr 2, the single-excitation {0,2}-EP via the same " +
                         "Haken-Strobl reduction) is Q* = 1.609, transcendental like N≥4 and below the open N=6 chain's 2.889: the closed " +
                         "ring beats at the full 2J band edge and so holds its coherence to a lower Q. On the even-N ring the " +
                         "2-excitation V-Effect seam opens: the mode that " +
                         "overtakes the band-edge beat in the FULL 4^6 Liouvillian is a DOUBLE-excitation coherence " +
                         "(filling sector (2,2)/(4,4)), so the full-L handover Q_h = 2.0000000 (the (2,2)-sector root solve on the " +
                         "<n_XY> = 1 criterion, simulations/ring_handover_qh.py; 2 is this ring's value and not a law, the " +
                         "same solve giving 2.35038584 at N=8 and 2.83519426 at N=10 against the derived slope √3/(2π)) " +
                         "SPLITS from the clean SE-EP Uhr 2 " +
                         "(1.609). For the open chains the Absorption Theorem co-locates the two at Re = −2γ at N = 2, 3, the handover falling " +
                         "just below the EP from N = 4 (that IS the " +
                         "ladder); the closed ring does not. The split is RING-SPECIFIC: the open even-N chain N=6 overtaker " +
                         "spreads across all fillings at its own SE-EP, so the double-excitation seam is a feature of the " +
                         "closed ring's interior 2-excitation doublet, not even N alone. The 4n+2 / 4n labels " +
                         "do not decide whether the seam appears across the N=4 and N=8 ring scans (simulations/carbon/aromatic_ring_v_effect.py): on " +
                         "the even rings the seam is universal, the (2,2)/(N−2,N−2) doublet, off the centre at N = 6 and joined by the " +
                         "half filling when 4 divides N, the one thing the 4n / 4n+2 labels do decide (at odd N every " +
                         "filling ties, read; the " +
                         "sector gate in PROOF_RING_HANDOVER_SLOPE.md), a sibling of the " +
                         "incompleteness V-Effect (docs/HIERARCHY_OF_INCOMPLETENESS.md). The N=4 and N=8 rings " +
                         "do NOT group (N=4 is a small-ring anomaly, its seam dominates even at weak dephasing). Hückel-side " +
                         "companion: FROST_CIRCLE_AS_THE_CLOCK_FACE.md.");
            yield return Horizon;   // typed parent edge
            yield return BandEdge;  // typed parent edge
        }
    }

    /// <summary>κ_N of the clean 2 × 2 at N = 2, 3: the coalescing pair are the roots of λ² + 4γλ + κ_N·J², κ_N = 4, 2,
    /// so Q*(N) = 2/√κ_N = 1, √2. From N = 4 the pair is collectively dressed and no such 2 × 2 exists; throws there.</summary>
    public static int CleanTwoByTwoKappa(int n) => n switch
    {
        2 => 4,
        3 => 2,
        _ => throw new ArgumentOutOfRangeException(nameof(n), $"the horizon is a clean 2 × 2 at N = 2, 3 only; got {n}"),
    };

    public static CoherenceHorizonClaim Build()
    {
        // Reuse one ladder within the F2b band-edge subtree; the ClockHandLadder subtree builds its
        // own (standalone Build()/Shared only; the live registry shares both by type via b.Get).
        var ladder = new Pi2DyadicLadderClaim();
        var qubit = new QubitDimensionalAnchorClaim();

        // F2b band-edge parent: F2b(ladder, f65); f65(ladder, f66); f66(ladder, qubit). Same wiring
        // as ClockHandLadderClaim.Build(), reusing the one shared ladder.
        var f66 = new F66PoleModesPi2Inheritance(ladder, qubit);
        var f65 = new F65XxChainSpectrumPi2Inheritance(ladder, f66);
        var bandEdge = new F2bXyChainSpectrumPi2Inheritance(ladder, f65);

        // The two-clocks parent is a fully wired sibling claim; reuse its own Build().
        var horizon = ClockHandLadderClaim.Build();

        return new CoherenceHorizonClaim(horizon, bandEdge);
    }

    public static CoherenceHorizonClaim Shared { get; } = Build();
}
