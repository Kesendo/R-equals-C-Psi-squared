using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.F86;

/// <summary>F86 open question: how the exceptional points of the full Σγ = N·γ₀
/// (n,n+1)-coherence block are related to the genuine EP of the toy 2×2
/// reduction, and to the SEPARATE Σγ = 0 gain-loss system. For that system at two qubits per
/// chain, at generic couplings its own threshold is a defective EP2 on the real γ axis at
/// γ_crit: in the first popcount block of its Liouvillian to go unstable, two imaginary
/// eigenvalues meet in a Krein collision, form a 2×2 Jordan block and leave the axis as a
/// mirror pair with Re λ ∝ √(γ/γ_crit − 1). At J_bridge = 1.0 and 1.9 that block is its own
/// spin-flip image and the full L has nullity 1 at algebraic multiplicity 2; in general the full
/// L carries the collision once per block of the first block's orbit under the spin flip and
/// S = G∘R (G the chain reflection on both sides of ρ, R the one-sided flip ρ ↦ ρ·X^⊗N of F118),
/// one, two or four times at the sampled couplings. At five exact couplings (J_bridge = 3/4, √5/2,
/// 4/3 and the real roots of 12x³ − 37x² + 72x − 48 and 4x³ − 21x² + 40x − 48 in x = J_bridge/J)
/// an even and an odd level of one block already coincide at γ = 0, so γ_crit = 0 there, with a
/// linear onset and no EP. K=403 is one finite-offset reading of that EP's K ∝ 1/δ.
///
/// <para><b>The block has exceptional points of its own, at values of Q that are not the toy's
/// 2/σ₀.</b> At c = 2 they lie on the real Q axis at N = 4 (<c>ReferenceDefectiveLoci</c>), 5, 7, 9 and
/// 11; at N = 6 and 8 no real Q carries one, and they lie beside the axis
/// (<c>experiments/spectral/F89_PATH_K_DIABOLIC.md</c>, in q = Q/2, which counts them in a strip along
/// it, N = 4..9). At N = 5, 7, 9 the points where
/// two real levels meet and leave the axis are certified defective EP2 with Puiseux exponent 1/2; at
/// N = 11 the number of real levels is measured to drop from 27 to 17 along the axis, and the nine
/// points F89's census lists are classified without a certificate. F89's exact result at every odd N is the nullity surplus r(0+) - r(inf) = N - 1, not
/// by itself a transition at finite q, so a defective point at every larger odd N stays open. See
/// <c>SeedHolonomyClaim</c>, <c>RealSeedCensusTests</c> and PROOF_F86A_EP_MECHANISM section The
/// real-axis EP.</para>
///
/// <para><b>What the Petermann sweep sees of them.</b> On its 121 points over Q ∈ [0.5, 4] the
/// tallest maxima of K stand beside these points: at N = 5 and 7 the three and six tallest are the
/// grid points next to the three and six real ones in the range, the tallest at N = 6 stands beside
/// Q* = 0.9337 + 0.0009i, and the two tallest at N = 8 beside 2.0533 − 0.0113i and 1.9935 + 0.0024i.
/// K grows as 1/|Q − Q*| towards such a point, so the height of a maximum says how near a grid point
/// lies: no growth with N, no difference between odd and even N and no comparison with
/// FRAGILE_BRIDGE's K follows from it. The four <see cref="PetermannSpikeWitness"/> rows are that
/// sweep (<c>simulations/f86_two_rates_are_not_two_levels_gate.py</c>, section 7).</para>
///
/// <para><b>Why every grid point shows simple levels.</b> Two levels that meet at Q* part as
/// √|Q − Q*|. Half a grid step away they are already 0.43γ₀ apart at the N = 5 point Q* = 2.1552 and
/// 0.50γ₀ at the N = 9 point Q* = 1.6980, farther than the next level, which has nothing to do with
/// them (<c>F86aSeedMaskingTests</c>). A search for close neighbours on the grid passes them by; F89's
/// count of real levels finds them.</para>
///
/// <para><b>Not every meeting of levels is an exceptional point.</b> The block also has many diabolic
/// ones, the free-fermion sum-coincidences (codim-1 by additivity), where two levels cross with
/// independent vectors. The N = 4 octic factor of the (1,2) block shows both side by side: the
/// squarefree P₁₀ zeros of the λ-discriminant are defective √-branch transpositions generating S₈,
/// while the real-axis q ≈ 0.659 is the diabolic (3q⁴+q²−1) double-zero (silent), see
/// <c>F89OcticMonodromyClaim</c> / <c>inspect --root galoismonodromy</c>. Discriminant multiplicity and
/// eigenvalue monodromy locate and classify branch structure but do not by themselves decide
/// semisimplicity; the character route uses pair isolation plus <c>EpCharacter</c>/twin-scalar
/// compression. The cross-block seam lives in <c>EpCharacterWitness</c> (siblings:
/// <c>CoherenceHorizonClaim</c>, <c>F89Path3OcticEpClaim</c>).</para>
///
/// <para><b>What is open</b> is the link itself: whether one of the block's points is where the toy's
/// EP goes when the coupling of its two modes to the rest of the block is switched on, and what any
/// of them has to do with the FRAGILE_BRIDGE threshold.</para>
///
/// <para>Block-independent meta-claim: registered at the F86 KB root for any block, not
/// just c=2 (similar to <see cref="ShiftedGeneratorSectorwisePClaim"/>). The witnesses pin the
/// concrete c=2 sweep that motivated the original connection; the open question itself is
/// shared across all c.</para>
///
/// <para>Anchors: <c>docs/proofs/PROOF_F86A_EP_MECHANISM.md</c> (F86 local instance, Statement 1),
/// <c>hypotheses/FRAGILE_BRIDGE.md</c> (separate Σγ=0 gain-loss system at two qubits per chain, its threshold generically a defective EP2 on the real γ axis, K=403), and
/// <c>experiments/mirror/PT_SYMMETRY_ANALYSIS.md</c> (shifted-generator P-type relation, the shared
/// algebraic substrate; the full irreducible SRP class remains open).</para>
/// </summary>
public sealed class LocalGlobalEpLink : Claim
{
    /// <summary>Reference parameters for the empirical Petermann-K sweep. The
    /// <see cref="Witnesses"/> below are pinned to these values; a future refresh
    /// of the witnesses requires re-running
    /// <c>F86PetermannProbe.Probe_PetermannFineGrid_C2_VsN</c> at these settings.
    /// γ₀=0.05, c=2 block (1,2), Q-grid <see cref="SweepQPoints"/> points uniform
    /// on [<see cref="SweepQMin"/>, <see cref="SweepQMax"/>].</summary>
    public const double SweepGammaZero = 0.05;
    /// <inheritdoc cref="SweepGammaZero"/>
    public const double SweepQMin = 0.50;
    /// <inheritdoc cref="SweepGammaZero"/>
    public const double SweepQMax = 4.00;
    /// <inheritdoc cref="SweepGammaZero"/>
    public const int SweepQPoints = 121;

    /// <summary>FRAGILE_BRIDGE Petermann K=403 ballpark: one finite-offset reading (δ = 10⁻³ above
    /// γ_crit) of the SEPARATE Σγ = 0 gain-loss system, from <c>hypotheses/FRAGILE_BRIDGE.md</c>.
    /// That system's threshold (two qubits per chain) is generically a defective EP2 on the real γ axis, where K diverges as 1/δ, so
    /// 403 is the scan's own distance from γ_crit rather than a property of the threshold. The
    /// heights of the real-axis K-sweep belong to its grid in the same way, so the two are not
    /// compared (see the class summary).</summary>
    public const double FragileBridgeKReference = 403.0;

    /// <summary>F40's value: the FRAGILE_BRIDGE threshold at J_bridge = 1 (two 2-qubit Heisenberg chains,
    /// J = 1, chain A dephasing at +γ, chain B at −γ): the real γ* at which the colliding pair of
    /// imaginary eigenvalues, in the spin-flip-even half of the (2,2) popcount block, forms a 2×2
    /// Jordan block. The pair's squared gap is real for real γ, negative below the collision and
    /// positive above, so its zero is real; located on that sign change in
    /// <c>simulations/fragile_bridge_ep_signature.py</c>, section 1, and recomputed from the C#
    /// builders by <c>FragileBridgeThresholdTests</c>.</summary>
    public const double FragileBridgeThresholdGamma = 0.187310108345;

    /// <summary>|Im λ*| of that collision: λ* = −2.651477232·i, on the imaginary axis (Σγ = 0
    /// centres the palindrome at 0). Its conjugate twin at +2.651477232·i collides at the same γ*,
    /// so at J_bridge = 1 the threshold releases one off-axis quartet.</summary>
    public const double FragileBridgeThresholdOmega = 2.651477232;

    /// <summary>Same-sign-imaginary 2×2 algebra, the shared algebraic object:
    /// L_eff − (trace/2)·I = [[+Δ/2, +iJ·g_eff], [+iJ·g_eff, −Δ/2]] (PROOF_F86A_EP_MECHANISM
    /// Statement 1). Separately, the shifted full generator has the exact sectorwise
    /// phase-normalized P-type anticommutation; this does not classify the toy model or
    /// assign the full generator an irreducible SRP class.</summary>
    public string SharedAlgebra =>
        "same-sign-imaginary 2×2; shifted-generator sectorwise P-type anticommutation; full SRP class open";

    /// <summary>F86 local instance (Σγ = N·γ₀ ≠ 0, real Q_EP = 2/g_eff).</summary>
    public string LocalInstanceAnchor => "F86 Statement 1, PROOF_F86A_EP_MECHANISM.md";

    /// <summary>FRAGILE_BRIDGE comparison system: Σγ = 0, two qubits per chain, its threshold generically a defective
    /// EP2 on the real γ axis at γ_crit and zero at five exact couplings; K=403 is a finite-offset
    /// reading of that EP's K ∝ 1/δ.</summary>
    public string GlobalInstanceAnchor =>
        "hypotheses/FRAGILE_BRIDGE.md: with two qubits per chain, at generic couplings the threshold is a defective EP2 on the real γ axis at γ_crit " +
        "(Krein collision of two imaginary eigenvalues in the first popcount block to go unstable, " +
        "Re λ ∝ √(γ/γ_crit − 1) above; at J_bridge = 1.0 and 1.9 the full L has nullity 1 at " +
        "algebraic multiplicity 2 there); at five exact couplings γ_crit = 0, with a linear onset and no EP";

    /// <summary>The c=2 N=5..8 Petermann-K sweep
    /// (pinned to <see cref="SweepGammaZero"/>, <see cref="SweepQMin"/>,
    /// <see cref="SweepQMax"/>, <see cref="SweepQPoints"/>; c=2 block (1,2)). One row per N: the
    /// tallest value of K on the grid and where it stands. A height says how near a grid point lies
    /// to an exceptional point of the block (see the class summary). Hard-coded as a
    /// static pinned table, not a live-recomputed Claim.</summary>
    public IReadOnlyList<PetermannSpikeWitness> Witnesses => _petermannWitnesses;

    /// <summary>What is known of the block's exceptional points, what is open about their link to
    /// the toy 2×2 and to FRAGILE_BRIDGE, and the first move.</summary>
    public string PendingDerivationNote =>
        "The full Σγ=N·γ₀ block has defective exceptional points of its own, and none of the known ones sits " +
        "at the toy's Q_EP = 2/σ₀: at c=2 on the real Q axis at N=4, 5, 7, 9 and 11 (certified at N=5,7,9; at " +
        "N=11 classified, uncertified), and beside the axis at N=6 and 8, where no real Q carries one. The " +
        "tallest spikes of the Petermann sweep stand beside them, and their heights belong to the grid. " +
        "F89's all-odd-N theorem is only the endpoint-nullity surplus r(0⁺)−r(∞)=N−1; a defective point at " +
        "every larger odd N stays open. Open here: how these points are related to the genuine toy " +
        "2x2 EP and to the separate Σγ=0 FRAGILE_BRIDGE threshold (two qubits per chain), itself generically a defective EP2 on " +
        "the real γ axis. First move: switch on the coupling of the toy's two modes to the rest of the " +
        "block step by step and follow its EP.";

    private LocalGlobalEpLink()
        : base("local–global EP link (F86 ↔ FRAGILE_BRIDGE): OPEN",
               Tier.OpenQuestion,
               "docs/proofs/PROOF_F86A_EP_MECHANISM.md (F86 Statement 1, toy 2×2 EP) + " +
               "hypotheses/FRAGILE_BRIDGE.md (separate Σγ=0 gain-loss system, two qubits per chain; threshold generically a defective EP2 on the real γ axis; K=403 finite-offset) + " +
               "experiments/mirror/PT_SYMMETRY_ANALYSIS.md (shifted-generator sectorwise P-type relation; full SRP class open) + " +
               "docs/superpowers/syntheses/2026-05-06-petermann-sweep-c2.md (the sweep)")
    { }

    /// <summary>Public factory: builds the meta-claim with the four pinned Petermann
    /// spike witnesses. No <see cref="CoherenceBlocks.CoherenceBlock"/> required — the
    /// claim is block-independent (the witnesses pin the concrete c=2 sweep, but the
    /// algebraic statement is shared across all c).</summary>
    public static LocalGlobalEpLink Build() => new();

    public override string DisplayName =>
        "F86 EP ↔ FRAGILE_BRIDGE threshold EP2: classification link OPEN";

    public override string Summary =>
        "OpenQuestion: the full Σγ=N·γ₀ block has defective exceptional points of its own, at c=2 on the real Q " +
        "axis at N=4, 5, 7, 9 and 11 (certified at N=5,7,9) and beside it at N=6 and 8; the tallest spikes of the " +
        "Petermann sweep stand beside them, and their heights belong to the grid. How these points are related " +
        "to the genuine toy 2x2 EP, and to the Σγ=0 FRAGILE_BRIDGE threshold, is open. That threshold is at generic couplings and two qubits per chain a defective " +
        "EP2 on the real γ axis at γ_crit (a Krein collision in the first popcount block to go unstable, √-law " +
        "departure; nullity 1 at algebraic multiplicity 2 in the full L at J_bridge = 1.0 and 1.9), " +
        "whose K=403 is one finite-offset reading of K ∝ 1/δ; at five exact couplings γ_crit = 0 with no EP.";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("shared algebra", summary: SharedAlgebra);
            yield return new InspectableNode("local instance anchor",
                summary: LocalInstanceAnchor);
            yield return new InspectableNode("global instance anchor",
                summary: GlobalInstanceAnchor);
            yield return InspectableNode.Group(
                "Petermann-K sweep (c=2 N=5..8, 121 points over Q = 0.5..4; the tallest spikes stand beside the block's exceptional points)",
                _petermannWitnesses.Cast<IInspectable>().ToArray());
            yield return new InspectableNode("what is known, what is open, first move",
                summary: PendingDerivationNote);
        }
    }

    /// <summary>Pinned table of the c=2 N=5..8 Petermann-K sweep, printed by
    /// F86PetermannProbe.Probe_PetermannFineGrid_C2_VsN and recomputed by
    /// simulations/f86_two_rates_are_not_two_levels_gate.py, section 7.
    /// Pinned to <see cref="SweepGammaZero"/>, <see cref="SweepQMin"/>,
    /// <see cref="SweepQMax"/>, <see cref="SweepQPoints"/>; c=2 block (1,2).
    /// Order: N=5, 6, 7, 8.</summary>
    private static readonly PetermannSpikeWitness[] _petermannWitnesses = new[]
    {
        new PetermannSpikeWitness(N: 5, BlockDim: 50,
            MaxKGlobal: 1333.6, ArgMaxQ: 1.288,
            MaxKBelowQ2: 1333.6, MaxKFromQ2:  252.5),
        new PetermannSpikeWitness(N: 6, BlockDim: 90,
            MaxKGlobal:  337.9, ArgMaxQ: 0.938,
            MaxKBelowQ2:  337.9, MaxKFromQ2:  131.7),
        new PetermannSpikeWitness(N: 7, BlockDim: 147,
            MaxKGlobal: 2384.7, ArgMaxQ: 1.842,
            MaxKBelowQ2: 2384.7, MaxKFromQ2: 1341.2),
        new PetermannSpikeWitness(N: 8, BlockDim: 224,
            MaxKGlobal:  795.4, ArgMaxQ: 2.046,
            MaxKBelowQ2:  580.0, MaxKFromQ2:  795.4),
    };
}

/// <summary>One row of the c=2 Petermann-K sweep: the largest Petermann factor over all levels and
/// all grid points, the Q at which it stands, and the largest values on the two parts of the grid,
/// below Q = 2 and from Q = 2 on. The heights belong to the grid
/// (see <see cref="LocalGlobalEpLink"/>).
///
/// <para>Block dimension is the dimension of the c=2 block (n=1 → n=2 coherence
/// subspace): it says that the sweep ran on the right block.</para>
/// </summary>
/// <param name="N">Chain length.</param>
/// <param name="BlockDim">Dimension of the c=2 block at this N.</param>
/// <param name="MaxKGlobal">max Petermann K across the Q-grid.</param>
/// <param name="ArgMaxQ">Q value at which <paramref name="MaxKGlobal"/> stands.</param>
/// <param name="MaxKBelowQ2">max Petermann K on the grid points with Q &lt; 2.</param>
/// <param name="MaxKFromQ2">max Petermann K on the grid points with Q ≥ 2.</param>
public sealed record PetermannSpikeWitness(
    int N,
    int BlockDim,
    double MaxKGlobal,
    double ArgMaxQ,
    double MaxKBelowQ2,
    double MaxKFromQ2
) : IInspectable
{
    /// <summary>Parity of <see cref="N"/>: "odd" (exceptional points on the real axis) or "even"
    /// (at N = 6 and 8 beside it).</summary>
    public string Parity => N % 2 == 0 ? "even" : "odd";

    public string DisplayName => $"Petermann-K spike at c=2 N={N} ({Parity})";

    public string Summary => $"max K = {MaxKGlobal:F1} at Q = {ArgMaxQ:F3}";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return InspectableNode.RealScalar("N", N);
            yield return new InspectableNode("parity", summary: Parity);
            yield return InspectableNode.RealScalar("block dim (c=2)", BlockDim);
            yield return InspectableNode.RealScalar("max K (global)", MaxKGlobal, "F1");
            yield return InspectableNode.RealScalar("argmax Q", ArgMaxQ, "F3");
            yield return InspectableNode.RealScalar("max K (Q < 2)", MaxKBelowQ2, "F1");
            yield return InspectableNode.RealScalar("max K (Q ≥ 2)", MaxKFromQ2, "F1");
        }
    }

    public InspectablePayload Payload =>
        new InspectablePayload.Real($"max K (N={N}, {Parity})", MaxKGlobal, "F1");
}
