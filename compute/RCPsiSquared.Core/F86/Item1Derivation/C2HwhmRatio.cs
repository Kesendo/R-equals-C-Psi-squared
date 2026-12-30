using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Resonance;

namespace RCPsiSquared.Core.F86.Item1Derivation;

/// <summary>F86 Item 1' (c=2) HWHM_left/Q_peak per-bond-class empirical pipeline.
///
/// <para>Tier1Candidate: the class values on the envelope max_t |K_b| (Interior 0.7523, 0.7569,
/// 0.7591, 0.7602 and Endpoint 0.7766, 0.7815, 0.7813, 0.7808 at N = 5..8) match an independent
/// Python route to 1e-10 (<c>C2HwhmRatioTests</c>); two universal constants from the bare
/// doubled-PTF model derived (Tier 1 sub-results, exposed as
/// <see cref="BareDoubledPtfXPeak"/> and <see cref="BareDoubledPtfHwhmRatio"/>, both readings
/// of the fixed-τ = 1 slice); on the envelope the bare floor is
/// <see cref="C2BareDoubledPtfClosedForm.EnvelopeHwhmLeftOverXPeak"/> = 0.7265, and the class
/// values sit above it by +0.026 to +0.036 (Interior) and +0.050 to +0.055 (Endpoint) over
/// N = 5..12, a contribution the bare model does not carry.</para>
///
/// <para>Class-level Tier stays Tier1Candidate; closed-form constants per bond class
/// are open. Auto-promotes to Tier1Derived when <see cref="IsAnalyticallyDerived"/>
/// flips to true.</para>
///
/// <para>See <see cref="BuildPendingDerivationNote"/> for the active surviving
/// derivation path (the intra-channel dispersion above the 2×2 model's floor, per
/// <see cref="F86HwhmClosedFormClaim"/> and PROOF_F90_F86C2_BRIDGE.md). The 2026-05-06
/// (a''-e'') letter-direction taxonomy is preserved as historical context in this docstring
/// but was superseded 2026-05-11: (a''), (c''), (e'') retired (see
/// <see cref="C2DirectionAFalsificationProbe"/> and
/// <see cref="C2DirectionCFalsificationProbe"/>), (b'') survived and was numerically
/// closed via F90. Empirical pipeline uses the full-block <see cref="ResonanceScan"/>
/// (the 4-mode <see cref="C2KShape"/> orders the two classes the other way round, see F86KB's
/// "4-mode minimal effective insufficient" note). Anchor:
/// <c>docs/proofs/PROOF_F86_QPEAK.md</c> Item 1 (c=2), Stage D2.</para>
/// </summary>
public sealed class C2HwhmRatio : Claim
{
    /// <summary>Tier 1 derived constant of the bare doubled-PTF model at c=2: where the model's
    /// response peaks, past its exceptional point, in x = Q/Q_EP; the same for every g_eff and every
    /// probe-mixing angle. It is the peak of the fixed-τ = 1 slice (τ = t/t_peak); the bare envelope
    /// peaks at <see cref="C2BareDoubledPtfClosedForm.EnvelopeXPeak"/> = 1.7141. The full block does
    /// not peak there: a block has one Q_EP = 2/σ_0 (0.70 to 0.72 at N = 5..8), and its two bond
    /// classes peak at 2.05 to 2.29 (Interior) and 3.48 to 3.62 (Endpoint) times it. The per-bond
    /// g_eff := 2·x_peak/Q_peak is defined on this value.
    ///
    /// <para>This is a Tier1Derived sub-result inside the class-level Tier1Candidate verdict,
    /// same pattern as <c>C2BondCoupling</c>'s D_eff (structurally Tier1Derived inside a
    /// Tier2Verified class). Source: <c>docs/superpowers/syntheses/2026-05-06-direction-b-attempt.md</c>.</para></summary>
    public const double BareDoubledPtfXPeak = 2.196910;

    /// <summary>Tier 1 derived universal constant from the 2026-05-06 doubled-PTF Ansatz at c=2:
    /// the HWHM_left/Q_peak ratio of the K-resonance in dimensionless x = Q/Q_EP coordinates.
    /// Universal across g_eff. This is the floor of the SVD-block 2-level EP rotation alone,
    /// read on the fixed-τ = 1 slice; the full-block class values are envelope values and are
    /// compared with the envelope floor <see cref="C2BareDoubledPtfClosedForm.EnvelopeHwhmLeftOverXPeak"/>
    /// = 0.7265, above which they sit by +0.026 to +0.055; closed-form constants per bond class
    /// are open. The 2026-05-06 (a''-e'') letter directions were superseded
    /// 2026-05-11 by the F90 bridge path; the surviving derivation route lives in
    /// <see cref="F86HwhmClosedFormClaim"/> and the active
    /// <see cref="PendingDerivationNote"/> built by <see cref="BuildPendingDerivationNote"/>.
    ///
    /// <para>This is a Tier1Derived sub-result inside the class-level Tier1Candidate verdict.
    /// Source: <c>docs/superpowers/syntheses/2026-05-06-direction-b-attempt.md</c>.</para></summary>
    public const double BareDoubledPtfHwhmRatio = 0.671535;

    public CoherenceBlock Block { get; }

    /// <summary>The composed C2KShape primitive (Stage D1). NOT used by the empirical
    /// pipeline that builds the witnesses (which goes via the full-block
    /// <see cref="ResonanceScan"/> for bond-class fidelity). Originally held here as the
    /// composition access point for the historical next-direction (a) work (first-order
    /// perturbation in the cross-block; demoted 2026-05-06 evening, see ANALYTICAL_FORMULAS
    /// F86b dated entries). Retained as a composition access point for any future direct-K
    /// callers; lazily built on first access; the empirical-pipeline path skips it entirely.</summary>
    public C2KShape KShape => _kShape.Value;

    private readonly Lazy<C2KShape> _kShape;

    /// <summary>Per-bond witnesses: <c>(Bond, BondClass, Q_peak, K_max, HWHM_left,
    /// HWHM_left/Q_peak)</c>. One entry per bond, populated lazily on Build via the
    /// full-block <see cref="ResonanceScan"/> path.</summary>
    public IReadOnlyList<HwhmRatioWitness> Witnesses => _witnesses;

    /// <summary>Tier from the resolved outcome: <see cref="Tier.Tier1Derived"/> if a closed
    /// form lands, <see cref="Tier.Tier1Candidate"/> if an analytical lower bound or
    /// directional structure is proven, <see cref="Tier.Tier2Verified"/> if neither but
    /// the 8 witnesses are pinned.</summary>
    public bool IsAnalyticallyDerived { get; }

    /// <summary>Non-null iff <see cref="Tier"/> is <see cref="Tier.Tier1Candidate"/> or
    /// <see cref="Tier.Tier2Verified"/>: what is derived, what is a fit, and which step is
    /// open.</summary>
    public string? PendingDerivationNote { get; }

    private readonly IReadOnlyList<HwhmRatioWitness> _witnesses;
    private readonly IReadOnlyDictionary<BondClass, double> _classAveragedRatios;

    /// <summary>Public factory: validates c=2, computes the per-bond witnesses via the
    /// full-block <see cref="ResonanceScan"/> fine-grid Q-scan, then resolves the Tier. The
    /// composed <see cref="C2KShape"/> primitive is lazily built on first <see cref="KShape"/>
    /// access and is not exercised by this factory. <paramref name="qGrid"/> defaults to
    /// <see cref="ResonanceScan.DefaultQGrid"/> ([0.20, 4.00], 153 points), the anchor for
    /// N=5..8. Per bond the witness is the canonical peak (the first local maximum,
    /// <see cref="ParabolicPeakFinder.FindFirstLocalMaximum"/>), which does not move when the
    /// grid is extended; the far maxima some inner bonds reach past Q = 4 are the global reading
    /// recorded in <see cref="PerF71OrbitObservation"/>.
    ///
    /// <para><paramref name="throwOnGridEdgeSnap"/>: opt-in strict mode that raises
    /// <see cref="GridEdgeEscapeException"/> when any bond's Q_peak sits within one dQ
    /// of the grid upper edge.</para></summary>
    /// <seealso cref="GridEdgeEscapeException"/>
    public static C2HwhmRatio Build(
        CoherenceBlock block,
        IReadOnlyList<double>? qGrid = null,
        bool throwOnGridEdgeSnap = false)
    {
        if (block.C != 2)
            throw new ArgumentException(
                $"C2HwhmRatio applies only to the c=2 stratum; got c={block.C} (N={block.N}, n={block.LowerPopcount}).",
                nameof(block));

        var grid = qGrid?.ToArray() ?? ResonanceScan.DefaultQGrid();
        var (witnesses, classRatios) = ComputeWitnessesAndClassRatios(block, grid);
        if (throwOnGridEdgeSnap)
            ValidateNoGridEdgeSnaps(witnesses, grid);
        return new C2HwhmRatio(block, witnesses, classRatios, Resolve(block, classRatios));
    }

    /// <summary>Throws <see cref="GridEdgeEscapeException"/> if any bond's Q_peak lands within
    /// one grid spacing of the upper Q-grid edge. The within-one-dQ tolerance matches
    /// <c>OrbitKWitness.IsEscaped</c> so the two checks agree.</summary>
    private static void ValidateNoGridEdgeSnaps(IReadOnlyList<HwhmRatioWitness> witnesses, double[] grid)
    {
        if (grid.Length < 2) return;
        double dQ = grid[^1] - grid[^2];
        double qMax = grid[^1];
        double threshold = qMax - dQ;
        for (int i = 0; i < witnesses.Count; i++)
        {
            var w = witnesses[i];
            if (w.QPeak >= threshold)
            {
                throw new GridEdgeEscapeException(
                    bond: w.Bond,
                    qPeak: w.QPeak,
                    gridUpper: qMax,
                    dQ: dQ,
                    message: $"C2HwhmRatio bond b={w.Bond} ({w.BondClass}) Q_peak={w.QPeak:F4} sits within one dQ={dQ:F4} of grid upper edge {qMax:F4}; the reported Q_peak/HWHM is a grid-snap artefact, not physical resonance data. Extend qGrid (pass a wider upper bound to C2HwhmRatio.Build / PerF71OrbitKTable.Build) or pass throwOnGridEdgeSnap: false if escape is the intended subject of study.");
            }
        }
    }

    private C2HwhmRatio(
        CoherenceBlock block,
        IReadOnlyList<HwhmRatioWitness> witnesses,
        IReadOnlyDictionary<BondClass, double> classRatios,
        Resolution resolved)
        : base("c=2 HWHM_left/Q_peak ratio per bond class",
               resolved.Tier,
               Item1Anchors.StageD2)
    {
        Block = block;
        _kShape = new Lazy<C2KShape>(() => C2KShape.Build(block));
        _witnesses = witnesses;
        _classAveragedRatios = classRatios;
        IsAnalyticallyDerived = resolved.IsAnalyticallyDerived;
        PendingDerivationNote = resolved.PendingDerivationNote;
    }

    /// <summary>Resolution record carrying the Tier verdict + the strategy flag. Returned
    /// by <see cref="Resolve"/> so the constructor can populate properties from a single
    /// decision point.</summary>
    private readonly record struct Resolution(
        Tier Tier,
        bool IsAnalyticallyDerived,
        string? PendingDerivationNote);

    private static Resolution Resolve(
        CoherenceBlock block,
        IReadOnlyDictionary<BondClass, double> classRatios)
    {
        // Tier1Derived would need a closed form for the class constants, and none is held. The observable is
        //   K_b(Q, t) = 2·Re⟨ρ(t) | S_kernel | ∂ρ/∂J_b⟩,
        // with ∂ρ/∂J_b over the Duhamel kernel I_jk = (e^(λ_c·t) - e^(λ_r·t))/(λ_c - λ_r). The four-mode
        // model offers none either: its 4×4 characteristic polynomial does not factor on the
        // reflection-even pair (C2EffectiveSpectrum's PendingDerivationNote), and it puts the two classes
        // in the other order.
        //
        // Tier1Candidate: Endpoint > Interior is read at every N = 5..8, and the eight class values match an
        // independent Python envelope route to 1e-10. Where that order is not found, Tier2Verified.
        var note = BuildPendingDerivationNote(block, classRatios);
        return TryDeriveDirectionalSplit(classRatios)
            ? new Resolution(Tier.Tier1Candidate, IsAnalyticallyDerived: false, note)
            : new Resolution(Tier.Tier2Verified, IsAnalyticallyDerived: false, note);
    }

    /// <summary>Empirical-pinned directional structure: at the class-mean level (the
    /// canonical Python pipeline contract), Endpoint &gt; Interior is the c=2 bond-class
    /// signature in HWHM_left/Q_peak (Endpoint 0.7766 to 0.7815, Interior 0.7523 to 0.7602).
    /// Across N=5..8 the gap is 0.021 to 0.025. The four-mode model has the opposite order (Endpoint
    /// 0.655 below Interior 0.743 at N=6), so a derivation has to start from the full block.</summary>
    private static bool TryDeriveDirectionalSplit(IReadOnlyDictionary<BondClass, double> classRatios)
    {
        if (!classRatios.TryGetValue(BondClass.Endpoint, out double endpointRatio)) return false;
        if (!classRatios.TryGetValue(BondClass.Interior, out double interiorRatio)) return false;
        // The directional structure is established iff Endpoint > Interior at the
        // class-mean level (the canonical-pipeline-contract).
        return endpointRatio > interiorRatio;
    }

    /// <summary>For a single bond: find Q_peak (the Q at which the envelope max_t |K_b(Q, t)|
    /// peaks on a fine Q-grid), |K|max, and HWHM_left (half-width-at-half max on the LEFT side
    /// of Q_peak).
    ///
    /// <para>Implementation:
    /// 1) Run a full-block <see cref="ResonanceScan"/> on the fine Q-grid (dQ = 0.025 over
    ///    [0.20, 4.00], 153 points).
    /// 2) Read out the per-bond envelope K_b(Q) = max_t |K(Q, t, b)| from the resulting K-curve.
    /// 3) Find the first local maximum of K_b(Q) on the grid (the canonical peak).
    /// 4) Apply parabolic interpolation around it (3-point fit) to refine Q_peak.
    /// 5) Half-max threshold: |K|max / 2.
    /// 6) HWHM_left: scan from that grid point backwards until K(Q_i) &lt; half; linearly
    ///    interpolate the crossing point Q_half_left between Q_i and Q_{i+1}.
    /// 7) Return (Q_peak, |K|max, Q_peak − Q_half_left).</para>
    ///
    /// <para>Note: this method runs a fresh full-block scan each call — call
    /// <see cref="Witnesses"/> for the cached pre-computed values across all bonds.</para>
    /// </summary>
    public (double QPeak, double KMax, double HwhmLeft) ComputePerBond(int bond)
    {
        if (bond < 0 || bond >= Block.NumBonds)
            throw new ArgumentOutOfRangeException(nameof(bond),
                $"bond must be in [0, {Block.NumBonds - 1}]; got {bond}.");

        // Already cached: use the witness-bond entry directly.
        var w = _witnesses[bond];
        return (w.QPeak, w.KMax, w.HwhmLeft);
    }

    /// <summary>Returns HWHM_left/Q_peak for the class, computed via the canonical Python
    /// pipeline contract: bond-class K-curves are averaged first, then peak Q* and HWHM_left
    /// are extracted from the class-averaged K(Q) curve. This is the directly comparable
    /// quantity to the PROOF_F86B_UNIVERSAL_SHAPE Statement 2 anchor table.
    ///
    /// <para>Note: per-bond witness ratios (visible via <see cref="Witnesses"/>) can differ
    /// from this class-mean within a class because mid-chain Interior bonds and flanking-
    /// Interior bonds belong to different F71 orbits with different Q_peak values
    /// (PROOF_F86_QPEAK note "Per-F71-orbit substructure"). The class-averaged curve smooths
    /// over this and is the reproducible Tier-2 anchor; the per-bond witnesses preserve the
    /// finer-grained F71-orbit structure for the next session.</para>
    /// </summary>
    public double HwhmLeftOverQPeakMean(BondClass cls)
    {
        // Lookup the precomputed class-averaged HWHM_left/Q_peak (computed in
        // ComputeWitnessesAndClassRatios via canonical Python pipeline: average K(Q)
        // curves first, then peak/HWHM).
        if (!_classAveragedRatios.TryGetValue(cls, out double ratio))
            throw new InvalidOperationException(
                $"No bonds in class {cls} for N={Block.N}; NumBonds={Block.NumBonds}.");
        return ratio;
    }

    /// <summary>Compute the per-bond witnesses + class-averaged HWHM/Q ratios via the
    /// full-block <see cref="ResonanceScan"/> fine-grid Q-scan pipeline. The scan runs once
    /// and returns a (numBonds × numQ) K-curve matrix, from which:
    /// <list type="bullet">
    ///   <item>per-bond witnesses are the canonical peak (first local maximum) of each bond's
    ///   K(Q) row; these preserve the F71-orbit substructure,</item>
    ///   <item>class-averaged ratios are extracted by averaging K(Q) curves over bonds in the
    ///   class first, then running the peak finder once on the averaged curve — these match
    ///   the canonical Python pipeline output (PROOF_F86B_UNIVERSAL_SHAPE Statement 2 anchor table).</item>
    /// </list>
    /// </summary>
    private static (IReadOnlyList<HwhmRatioWitness> Witnesses,
                    IReadOnlyDictionary<BondClass, double> ClassRatios)
        ComputeWitnessesAndClassRatios(CoherenceBlock block, double[] qGrid)
    {
        var scan = new ResonanceScan(block);
        // Full-block K_b(Q, t) Q-scan, peak-over-t per (b, Q). Same Duhamel routine as Python.
        var kCurve = scan.ComputeKCurve(qGrid);

        int numBonds = block.NumBonds;
        var witnesses = new HwhmRatioWitness[numBonds];

        // Per-bond witnesses — finer-grained than class-mean (preserves F71-orbit substructure).
        for (int b = 0; b < numBonds; b++)
        {
            var kRow = new double[qGrid.Length];
            for (int i = 0; i < qGrid.Length; i++)
                kRow[i] = kCurve.KByBond[b, i];

            var (qPeak, kMax, hwhmLeft) = FindPeakAndHwhmLeft(qGrid, kRow, canonical: true);
            var bondClass = BondClassExtensions.OfBond(b, numBonds);
            witnesses[b] = new HwhmRatioWitness(
                Bond: b,
                BondClass: bondClass,
                QPeak: qPeak,
                KMax: kMax,
                HwhmLeft: hwhmLeft,
                HwhmLeftOverQPeak: hwhmLeft / qPeak);
        }

        // Class-averaged ratios — average curves first, THEN find peak/HWHM. This matches
        // the canonical Python pipeline (`eq022_b1_step_e_resonance_shape.py`) which is the
        // anchor for PROOF_F86B_UNIVERSAL_SHAPE Statement 2's table.
        var classRatios = new Dictionary<BondClass, double>();
        foreach (BondClass cls in Enum.GetValues<BondClass>())
        {
            var bondsInClass = cls.BondsOf(numBonds);
            if (bondsInClass.Count == 0) continue;
            var classCurve = kCurve.BondClassAverage(cls);
            var (qPeak, _, hwhmLeft) = FindPeakAndHwhmLeft(qGrid, classCurve);
            if (qPeak > 0)
                classRatios[cls] = hwhmLeft / qPeak;
        }

        return (witnesses, classRatios);
    }

    /// <summary>Find peak Q* and |K|max with parabolic interpolation around the chosen grid
    /// point (the argmax, or with <paramref name="canonical"/> the first local maximum), then
    /// HWHM_left via linear interpolation of the half-max crossing on the left side. Delegates
    /// to <see cref="ParabolicPeakFinder"/>; returns the HWHM_left or a fallback when the grid
    /// does not extend low enough to reach half-max (which does not happen at c=2 N=5..8 over
    /// [0.20, 4.00]).</summary>
    private static (double QPeak, double KMax, double HwhmLeft) FindPeakAndHwhmLeft(
        double[] qGrid, double[] kCurve, bool canonical = false)
    {
        var info = canonical
            ? ParabolicPeakFinder.FindFirstLocalMaximum(qGrid, kCurve)
            : ParabolicPeakFinder.Find(qGrid, kCurve);
        // Fallback: if HwhmLeft is null (grid does not bracket the half-max), use the lowest
        // grid point. In practice (c=2 N=5..8 on [0.20, 4.00]) this never triggers — the
        // half-max crossing is always inside the scan range.
        double hwhmLeft = info.HwhmLeft ?? (info.QPeak - qGrid[0]);
        return (info.QPeak, info.KMax, hwhmLeft);
    }

    private static string BuildPendingDerivationNote(
        CoherenceBlock block,
        IReadOnlyDictionary<BondClass, double> classRatios)
    {
        int N = block.N;
        double endpointMean = classRatios.TryGetValue(BondClass.Endpoint, out double e) ? e : double.NaN;
        double interiorMean = classRatios.TryGetValue(BondClass.Interior, out double i) ? i : double.NaN;
        double directionalGap = endpointMean - interiorMean;

        return $"Per-bond HWHM_left/Q_peak prediction lives in `F86HwhmClosedFormClaim` " +
               $"(Tier 2 empirical: bare floor derived via `C2BareDoubledPtfClosedForm`, 0.7265 on the envelope, 0.671535 on the fixed-τ slice; " +
               $"per-sub-class (alpha, beta) a line through the N=5..8 anchors, which four-point sub-classes miss). " +
               $"Open analytical step: derive the lift from the rank-1-bridge + intra-dispersion " +
               $"structure (the 2×2 model's floor + the intra-channel dispersion lift; the inter-coupling " +
               $"octic-residual lift suspicion is refuted, two-dial scout 2026-06-11) per " +
               $"`docs/proofs/PROOF_F90_F86C2_BRIDGE.md`.\n" +
               $"\n" +
               $"N={N}, NumBonds={block.NumBonds}; {ResonanceScan.DefaultQGrid().Length}-point Q-grid at γ₀=0.05. " +
               $"Endpoint={endpointMean:F4}, Interior={interiorMean:F4}, gap={directionalGap:F4} " +
               $"(0.021 to 0.025 at N = 5..8).";
    }

    public override string DisplayName =>
        $"c=2 HWHM_left/Q_peak ratio per bond class (N={Block.N}, NumBonds={Block.NumBonds})";

    public override string Summary
    {
        get
        {
            // Defensive: at small N some classes can be empty. Guard the means.
            string endpointPart;
            string interiorPart;
            try { endpointPart = $"Endpoint={HwhmLeftOverQPeakMean(BondClass.Endpoint):F4}"; }
            catch { endpointPart = "Endpoint=n/a"; }
            try { interiorPart = $"Interior={HwhmLeftOverQPeakMean(BondClass.Interior):F4}"; }
            catch { interiorPart = "Interior=n/a"; }
            return $"HWHM_left/Q_peak class means: {endpointPart}, {interiorPart} ({Tier.Label()})";
        }
    }

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("N", summary: Block.N.ToString());
            yield return new InspectableNode("NumBonds", summary: Block.NumBonds.ToString());
            yield return new InspectableNode(
                "IsAnalyticallyDerived",
                summary: IsAnalyticallyDerived
                    ? "true (Tier1Derived)"
                    : Tier == Tier.Tier1Candidate
                        ? "false (Tier1Candidate; directional split derived empirically, closed form open)"
                        : "false (Tier2Verified; 8 witnesses pinned, no algebra)");
            yield return KShape;
            yield return InspectableNode.Group("witnesses (per bond)",
                _witnesses.Cast<IInspectable>().ToArray());
            // Class-mean summaries for ergonomic inspection (defensive against empty classes).
            var endpointMeanNode = TryBuildClassMeanNode(BondClass.Endpoint);
            if (endpointMeanNode is not null) yield return endpointMeanNode;
            var interiorMeanNode = TryBuildClassMeanNode(BondClass.Interior);
            if (interiorMeanNode is not null) yield return interiorMeanNode;
            if (PendingDerivationNote is not null)
                yield return new InspectableNode("PendingDerivationNote", summary: PendingDerivationNote);
        }
    }

    private InspectableNode? TryBuildClassMeanNode(BondClass cls)
    {
        try
        {
            return InspectableNode.RealScalar(
                $"{cls} class mean HWHM_left/Q_peak",
                HwhmLeftOverQPeakMean(cls), "F4");
        }
        catch
        {
            // Class empty at this N (e.g. interior is empty for N=2). Drop the node.
            return null;
        }
    }
}

/// <summary>F86 Item 1 (c=2 stratum), Stage D2 per-bond witness: <c>(Q_peak, |K|max,
/// HWHM_left, HWHM_left/Q_peak)</c> tagged with bond index + <see cref="BondClass"/>.
/// One entry per bond; Tier-2 carry-forward when the closed form does not pin.</summary>
public sealed record HwhmRatioWitness(
    int Bond,
    BondClass BondClass,
    double QPeak,
    double KMax,
    double HwhmLeft,
    double HwhmLeftOverQPeak
) : IInspectable
{
    public string DisplayName => $"HWHM ratio witness b={Bond} ({BondClass})";

    public string Summary =>
        $"Q_peak={QPeak:F4}, |K|max={KMax:G4}, HWHM-={HwhmLeft:F4}, HWHM-/Q*={HwhmLeftOverQPeak:F4}";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return new InspectableNode("bond", summary: Bond.ToString());
            yield return new InspectableNode("bond class", summary: BondClass.ToString());
            yield return InspectableNode.RealScalar("Q_peak", QPeak, "F4");
            yield return InspectableNode.RealScalar("|K|max", KMax, "G4");
            yield return InspectableNode.RealScalar("HWHM_left", HwhmLeft, "F4");
            yield return InspectableNode.RealScalar("HWHM_left/Q_peak", HwhmLeftOverQPeak, "F4");
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
