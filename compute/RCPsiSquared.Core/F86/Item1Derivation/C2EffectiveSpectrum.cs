using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Decomposition;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Probes;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;
using ComplexVector = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>;

namespace RCPsiSquared.Core.F86.Item1Derivation;

/// <summary>F86 Item 1 (c=2 stratum): the four eigenvalues of the 4-mode effective Liouvillian
/// L_eff(Q) = D_eff + Q·γ₀·M_h_total_eff in the basis B = [|c_1⟩, |c_3⟩, |u_0⟩, |v_0⟩]
/// (PROOF_F86_QPEAK Item 1), plus per-(Q, bond) identification of the K-driving eigenvalue
/// pair (Stage C3).
///
/// <para><b>API note on the bond parameter.</b> <see cref="Eigenvalues"/> takes (Q, bond) for
/// API uniformity with downstream Stage C/D consumers (C3 K-driving pair identification,
/// D-Duhamel evaluation per-bond). However at c=2 the L_eff *spectrum* is bond-independent
/// because the bond enters only via the per-bond V_b assembly, and the *uniform-J* hypothesis
/// in Item 1 means the spectrum-relevant matrix is the bond-summed M_h_total_eff = Σ_b V_b
/// (= L_eff(Q) per FourModeEffective.LEffAtQ). The bond index validates against
/// <see cref="CoherenceBlock.NumBonds"/> but does not change the returned eigenvalues. This
/// keeps the signature aligned with C3/D, where bond-distinguishing structure (probe
/// projection, Duhamel weighting per bond) does enter — but the eigenstructure itself is
/// global at c=2 by construction.</para>
///
/// <para><b>Stage C3: K-driving eigenvalue pair.</b> The K_CC_pr observable is built from
/// Duhamel-evaluating the probe state's overlap with each eigenvector of L_eff(Q); the
/// 2-of-4 eigenvectors with largest probe overlap are what this class calls the
/// "K-driving pair". It is not the pair of PROOF_F86A_EP_MECHANISM Statement 1: the probe lies in
/// span{|c_1⟩, |c_3⟩}, which couples to the top pair (|u_0⟩, |v_0⟩) by 0.06 to 0.45 J only, so the
/// two real parts stay near the rates −2γ₀ and −6γ₀ (within 0.15γ₀ for Q = 0.5 to 2.5,
/// N = 5..8). The pair near −4γ₀ is the other one; it meets beside the real Q axis and not on it
/// (<see cref="Decomposition.Views.LEffSpectralAtQ"/>).</para>
///
/// <list type="bullet">
///   <item><b>Structural Tier 1 sub-fact:</b> the probe vector projected to the 4-mode
///   basis is exactly <c>(probeC1, probeC3, 0, 0)</c> — the |u_0⟩, |v_0⟩ components are zero
///   by basis orthogonality (probe ⊥ {|u_0⟩, |v_0⟩} per
///   <see cref="InterChannelSvd"/>'s structural finding). Verified at machine precision by
///   <see cref="ProbeProjection"/>: the Im‖component‖ on indices 2, 3 is &lt; 1e-14 across
///   N=5..8. This means the probe lives entirely in span{|c_1⟩, |c_3⟩}.</item>
///   <item><b>Numerical Tier 2 readout:</b> identifying which 2-of-4 eigenvectors of
///   L_eff(Q, b) lie closest to span{|c_1⟩, |c_3⟩} is (Q, b)-dependent because the
///   eigenvector rotation depends on the (γ₀, J)-balance. <see cref="KDrivingPair"/> and
///   <see cref="KDrivingPairIndices"/> compute this numerically per (Q, bond) via the
///   probe-overlap |⟨probe | w_i⟩|² ranking. The class-level <see cref="Tier"/> remains
///   <c>Tier2Verified</c> (the eigenvalues are read numerically); the Tier 1
///   structural sub-fact is documented here and pinned by the
///   <c>ProbeProjection_HasZeroSvdTopComponents</c> test.</item>
/// </list>
///
/// <para><b>Tier outcome: Tier2Verified.</b> The eigenvalues are computed numerically, by
/// <c>Matrix&lt;Complex&gt;.Evd()</c> on L_eff(Q), and match
/// <c>FourModeEffective.LEffAtQ(Q).Evd().EigenValues</c> at 1e-10. A split of the 4×4
/// characteristic polynomial into two quadratics would make them Tier1Derived; on the
/// reflection-even top pair there is none (below).</para>
///
/// <para><b>No split of the four basis vectors commutes with L_eff(Q).</b> Residuals
/// ‖[P, L_eff]‖_F at γ₀ = 0.05, Q = 1, N = 5..8, with P = +1 on one group and −1 on the other;
/// the first two grow in proportion to Q:</para>
/// <list type="bullet">
///   <item>HD-parity split (group {c_1, u_0} = HD=1 vs {c_3, v_0} = HD=3): 0.39 to 0.40. The
///   HD=1 ↔ HD=3 coupling at the [u_0, v_0] entry of M_h_total_eff (σ_0, 2.77 to 2.84) is the
///   largest entry of M_h_total_eff at c=2.</item>
///   <item>Probe vs top pair (group {c_1, c_3} vs {u_0, v_0}): 0.03 to 0.08, from the entries
///   V_b[α, j] of <see cref="C2BondCoupling.CrossBlockEntry"/>, small but not zero.</item>
///   <item>Permutations of the four: none of the 23 commutes, the smallest residual is 0.28.</item>
///   <item>Chain-mirror R: all four basis vectors are R-symmetric at every N (R_eff = +I; at even N
///   the pair taken is the reflection-even one), so R splits nothing.</item>
/// </list>
///
/// <para><b>The characteristic polynomial.</b> The coefficients
/// c_k(Q) of λ^(4−k) in det(λI − L_eff(Q)), sampled across N=5..8:</para>
/// <list type="bullet">
///   <item>c_k(Q) is γ₀^k times a polynomial of degree k in Q, every lower power present, the even
///   ones real and the odd ones imaginary.</item>
///   <item>At N = 5 and γ₀ = 1: c_1 = 16 − 1.6iQ, c_2 = 88 − 19.2iQ + 7.32Q²,
///   c_3 = 192 − 70.4iQ + 58.16Q² − 12.48iQ³,
///   c_4 = 144 − 76.8iQ + 88.78Q² − 49.78iQ³ − 4.87Q⁴.</item>
/// </list>
/// <para>On the reflection-even top pair this polynomial has no factor with coefficients rational
/// in Q at N = 5..8: it has eight branch points, and as Q runs around them the four roots are
/// carried into one another (<c>simulations/f86_two_rates_are_not_two_levels_gate.py</c>). On the
/// reflection-odd pair, which has the same σ_0 at even N, it splits. Statement 1's 2×2
/// <c>[[−2γ₀, +iJ·g_eff], [+iJ·g_eff, −6γ₀]]</c> (with J·g_eff = 2γ₀ at the EP) is not a factor of
/// it: at odd N two of the four eigenvalues lie beside its two (0.5 and 1.0 % off at N = 5, Q = 1),
/// at N = 6 and 8 the diagonal of the even pair, −0.91 to −0.93 iJ, shifts them.</para>
///
/// <para>Anchor: <c>docs/proofs/PROOF_F86A_EP_MECHANISM.md</c> Statement 1 (EP mechanism; the F86 Item 1 (c=2) derivation).</para>
/// </summary>
public sealed class C2EffectiveSpectrum : Claim
{
    public CoherenceBlock Block { get; }

    /// <summary>Composition: the per-bond coupling that owns V_b assembly + D_eff. Used to
    /// reconstruct L_eff(Q) for any Q via L_eff(Q) = D_eff + Q·γ₀·Σ_b V_b. Reusing
    /// <see cref="C2BondCoupling"/> keeps the spectrum computation honest — every entry of
    /// L_eff flows through the same anti-Hermiticity-guarded assembly path.</summary>
    public C2BondCoupling BondCoupling { get; }

    /// <summary>False: the eigenvalues are computed numerically. True would need a closed form for
    /// them.</summary>
    public bool IsAnalyticallyDerived { get; }

    /// <summary>Non-null iff <see cref="Tier"/> is <c>Tier2Verified</c>: the coefficients of the
    /// characteristic polynomial, and the splits of the basis looked at with their
    /// residuals.</summary>
    public string? PendingDerivationNote { get; }

    /// <summary>Public factory: validates c=2, runs <see cref="Resolve"/>, then constructs
    /// the instance with the Tier and (where applicable) closed-form ingredients that
    /// <see cref="Resolve"/> returned. Use this instead of a public constructor so that
    /// <see cref="Resolution.Tier"/> is the single source of truth for the Claim's Tier —
    /// there is no second hard-coded value to keep in sync. A future session promoting to
    /// Tier1Derived only needs to return a different Resolution from <see cref="Resolve"/>;
    /// the base() call below picks it up automatically.</summary>
    public static C2EffectiveSpectrum Build(CoherenceBlock block)
    {
        if (block.C != 2)
            throw new ArgumentException(
                $"C2EffectiveSpectrum applies only to the c=2 stratum; got c={block.C} (N={block.N}, n={block.LowerPopcount}).",
                nameof(block));

        var bondCoupling = C2BondCoupling.Build(block);
        // FourModeBasis used here purely as the projection helper for the Dicke probe; we do
        // not need to retain the basis instance because L_eff(Q, b) is reassembled from
        // BondCoupling for every Eigenvalues/ProbeOverlapsSquared call (single source of
        // truth for the matrix entries, anti-Hermiticity-guarded).
        var fourModeBasis = FourModeBasis.Build(block);
        var probeFull = DickeBlockProbe.Build(block);
        var probeProjection = fourModeBasis.Project(probeFull);
        var resolved = Resolve(block, bondCoupling);
        return new C2EffectiveSpectrum(block, bondCoupling, probeProjection, resolved);
    }

    /// <summary>Private constructor: <see cref="Resolution.Tier"/> is the single source of
    /// truth for the Claim's Tier. All Tier/eigenvalue-strategy data flows from one
    /// Resolution instance, so Tier and IsAnalyticallyDerived cannot drift internally.</summary>
    private C2EffectiveSpectrum(
        CoherenceBlock block,
        C2BondCoupling bondCoupling,
        ComplexVector probeProjection,
        Resolution resolved)
        : base("c=2 4-mode effective spectrum",
               resolved.Tier,
               Item1Anchors.Root)
    {
        Block = block;
        BondCoupling = bondCoupling;
        _probeProjection = probeProjection;
        IsAnalyticallyDerived = resolved.IsAnalyticallyDerived;
        PendingDerivationNote = resolved.PendingDerivationNote;
    }

    /// <summary>Resolution record carrying the Tier verdict + the strategy flag. Returned by
    /// <see cref="Resolve"/> so the constructor can populate properties from a single decision
    /// point; if a future session promotes to Tier1Derived, the new ansatz code returns a
    /// Resolution with <c>Tier.Tier1Derived</c> and a closed-form path enabled.</summary>
    private readonly record struct Resolution(
        Tier Tier,
        bool IsAnalyticallyDerived,
        string? PendingDerivationNote);

    private static Resolution Resolve(CoherenceBlock block, C2BondCoupling bondCoupling)
    {
        // The eigenvalues come from Evd() on L_eff(Q). A split of the characteristic polynomial would return
        // Tier.Tier1Derived here; on the reflection-even pair it has no factor with coefficients rational in Q.
        return new Resolution(
            Tier: Tier.Tier2Verified,
            IsAnalyticallyDerived: false,
            PendingDerivationNote: BuildPendingDerivationNote(block));
    }

    /// <summary>The four eigenvalues of L_eff(Q) at the given bond, sorted by descending real
    /// part (then ascending imaginary part as tiebreaker for numerical stability). At c=2 the
    /// returned spectrum is bond-independent — see the class-level XML doc on the bond
    /// parameter convention. The bond index is validated for API uniformity and downstream
    /// composability with C3 (K-driving pair identification).
    ///
    /// <para>Currently <c>Tier2Verified</c>: builds <c>L_eff(Q) = D_eff + Q·γ₀·Σ_b V_b</c> from
    /// <see cref="C2BondCoupling"/> (so every entry is anti-Hermiticity-guarded and matches
    /// FourModeEffective at 1e-12) and calls <c>Matrix&lt;Complex&gt;.Evd().EigenValues</c>.
    /// Future Tier1Derived path would replace this with two closed-form quadratics yielding
    /// the same four numbers.</para>
    /// </summary>
    public Complex[] Eigenvalues(double Q, int bond)
    {
        if (bond < 0 || bond >= Block.NumBonds)
            throw new ArgumentOutOfRangeException(nameof(bond),
                $"bond must be in [0, {Block.NumBonds - 1}]; got {bond}.");

        var lEff = LEffAtQ(Q);
        var eigs = lEff.Evd().EigenValues.ToArray();
        // Stable sort: descending real, then ascending imaginary (matches the test contract).
        Array.Sort(eigs, CompareByRealDescThenImagAsc);
        return eigs;
    }

    /// <summary>Build L_eff(Q) = D_eff + Q·γ₀·Σ_b V_b in the 4-mode basis. At c=2 the uniform-J
    /// assumption means the spectrum-relevant matrix is the bond-summed M_h_total_eff; this
    /// helper is shared between <see cref="Eigenvalues"/> and any future Tier1Derived path.
    /// Composes <see cref="C2BondCoupling.AsMatrix"/> for V_b assembly and
    /// <see cref="C2BondCoupling.DEffDiagonal"/> for D_eff — single source of truth for both
    /// pieces.</summary>
    public ComplexMatrix LEffAtQ(double Q)
    {
        double j = Q * Block.GammaZero;
        var dEff = BondCoupling.DEffDiagonal();
        // Σ_b V_b — uniform-J assembly. Mirrors FourModeEffective.LEffAtQ but flows through
        // the C2BondCoupling.AsMatrix path, which is anti-Hermiticity-guarded entry-by-entry.
        var vSum = ComplexMatrix.Build.Dense(4, 4);
        for (int b = 0; b < Block.NumBonds; b++)
            vSum = vSum + BondCoupling.AsMatrix(b);
        return dEff + (Complex)j * vSum;
    }

    /// <summary>The Dicke-state probe projected onto the 4-mode basis B = [|c_1⟩, |c_3⟩,
    /// |u_0⟩, |v_0⟩]. Computed as <c>B† · DickeBlockProbe</c> via
    /// <see cref="FourModeBasis.Project(ComplexVector)"/>.
    ///
    /// <para><b>Structural Tier 1 sub-fact:</b> components 2, 3 (onto |u_0⟩, |v_0⟩) are zero
    /// at machine precision. The probe lives entirely in the channel-uniform 2D subspace
    /// span{|c_1⟩, |c_3⟩} per A2 + the structural orthogonality fact in
    /// <see cref="InterChannelSvd"/> ("the probe (Dicke state) is orthogonal to |u_0⟩, |v_0⟩").
    /// This is the structural seed for the Tier-1 sub-claim that the probe ⊥ SVD-top
    /// directions independent of the (Q, b)-rotation; it is the input to the per-(Q, b)
    /// numerical K-driving pair identification in <see cref="KDrivingPair"/>.</para>
    ///
    /// <para>Cached on construction (single Dicke probe per CoherenceBlock).</para>
    /// </summary>
    public ComplexVector ProbeProjection => _probeProjection;

    private readonly ComplexVector _probeProjection;

    /// <summary>The K-driving eigenvalue pair: the 2 of 4 eigenvalues of L_eff(Q, b) whose
    /// eigenvectors have largest squared overlap with the projected probe vector
    /// <see cref="ProbeProjection"/> (which lives entirely in span{|c_1⟩, |c_3⟩}, see XML doc
    /// of <see cref="ProbeProjection"/>).
    ///
    /// <para>Their real parts stay near the two rates −2γ₀ and −6γ₀; the pair near −4γ₀ is the
    /// other one (class doc).</para>
    ///
    /// <para>The first component <c>LamPlus</c> is the K-driving eigenvalue with the larger
    /// real part (slower-decaying mode); <c>LamMinus</c> is the smaller-real-part one. Both
    /// indices are returned in matching order by <see cref="KDrivingPairIndices"/>.</para>
    ///
    /// <para><b>Tier 2 verified (numerical):</b> per-(Q, bond) Evd() of L_eff(Q, bond) and
    /// |⟨probe | w_i⟩|² ranking. The structural Tier 1 sub-fact (probe ⊥ {|u_0⟩, |v_0⟩})
    /// is verified at machine precision separately; the eigenvector rotation that mixes
    /// span{|c_1⟩, |c_3⟩} with span{|u_0⟩, |v_0⟩} is what makes this numerical.</para>
    /// </summary>
    public (Complex LamPlus, Complex LamMinus) KDrivingPair(double Q, int bond)
    {
        var (idxPlus, idxMinus) = KDrivingPairIndices(Q, bond);
        var eigs = Eigenvalues(Q, bond);
        return (eigs[idxPlus], eigs[idxMinus]);
    }

    /// <summary>Indices i, j ∈ {0, 1, 2, 3} of the K-driving eigenvectors in the order that
    /// <see cref="Eigenvalues"/> returns them (sorted Re desc / Im asc). The indices are
    /// distinct: <c>IndexPlus</c> corresponds to the larger-real-part eigenvalue of the
    /// K-driving pair, <c>IndexMinus</c> to the smaller-real-part one.
    ///
    /// <para>Computed via <see cref="ProbeOverlapsSquared"/>: top 2 entries of the squared
    /// overlap |⟨probe | w_i⟩|² over the four eigenvectors are the K-driving pair.</para>
    /// </summary>
    public (int IndexPlus, int IndexMinus) KDrivingPairIndices(double Q, int bond)
    {
        var overlaps = ProbeOverlapsSquared(Q, bond);
        var eigs = Eigenvalues(Q, bond);

        // Top-2 indices by overlap (descending).
        // Use a simple argsort over 4 elements with a stable tiebreaker (larger Re wins).
        int[] order = { 0, 1, 2, 3 };
        Array.Sort(order, (a, b) =>
        {
            int cmp = overlaps[b].CompareTo(overlaps[a]); // descending overlap
            if (cmp != 0) return cmp;
            return eigs[b].Real.CompareTo(eigs[a].Real); // tiebreaker: descending Re(λ)
        });

        int idx0 = order[0];
        int idx1 = order[1];

        // Order the pair so IndexPlus corresponds to the larger-Re eigenvalue.
        if (eigs[idx0].Real >= eigs[idx1].Real)
            return (idx0, idx1);
        return (idx1, idx0);
    }

    /// <summary>Per-eigenvector squared probe overlap |⟨probe | w_i⟩|² for i ∈ {0..3} in the
    /// order that <see cref="Eigenvalues"/> returns. Indexed identically to
    /// <see cref="KDrivingPairIndices"/>: <c>overlaps[KDrivingPairIndices.IndexPlus]</c> and
    /// <c>overlaps[KDrivingPairIndices.IndexMinus]</c> are the two largest entries.
    ///
    /// <para>The eigenvectors w_i of L_eff(Q, b) are taken at length 1
    /// (<see cref="EvdExtensions.UnitEigenVectors"/>; column i is w_i in the order of the unsorted
    /// MathNet eigenvalue list); we then reorder to match the (Re desc / Im asc) eigenvalue ordering of
    /// <see cref="Eigenvalues"/>. The probe is the 4-mode-basis projection (see
    /// <see cref="ProbeProjection"/>); only its first two components are nonzero, so the
    /// overlap reduces to <c>|probe[0]·w_i[0]^* + probe[1]·w_i[1]^*|²</c> in practice — but
    /// we compute the full 4-vector inner product for clarity and to keep the code path
    /// independent of the ProbeProjection structural fact (which is verified separately by
    /// the <c>ProbeProjection_HasZeroSvdTopComponents</c> test).</para>
    /// </summary>
    public double[] ProbeOverlapsSquared(double Q, int bond)
    {
        if (bond < 0 || bond >= Block.NumBonds)
            throw new ArgumentOutOfRangeException(nameof(bond),
                $"bond must be in [0, {Block.NumBonds - 1}]; got {bond}.");

        var lEff = LEffAtQ(Q);
        var evd = lEff.Evd();
        var rawEigs = evd.EigenValues.ToArray();
        var rawVecs = evd.UnitEigenVectors();  // 4×4, each column an eigenvector of length 1

        // Build (eigenvalue, column-index) pairs and sort by Re desc / Im asc, matching the
        // ordering used by Eigenvalues(Q, bond). This makes the returned overlap array
        // index-aligned with KDrivingPairIndices.
        int[] sortedIndices = { 0, 1, 2, 3 };
        Array.Sort(sortedIndices, (a, b) => CompareByRealDescThenImagAsc(rawEigs[a], rawEigs[b]));

        var overlaps = new double[4];
        for (int i = 0; i < 4; i++)
        {
            int rawCol = sortedIndices[i];
            // ⟨probe | w_i⟩ = probe.Conjugate() · w_i = Σ_k conj(probe[k]) · w_i[k]
            Complex inner = Complex.Zero;
            for (int k = 0; k < 4; k++)
                inner += Complex.Conjugate(_probeProjection[k]) * rawVecs[k, rawCol];
            overlaps[i] = inner.Magnitude * inner.Magnitude;
        }
        return overlaps;
    }

    private static int CompareByRealDescThenImagAsc(Complex a, Complex b)
    {
        int cmpReal = b.Real.CompareTo(a.Real); // descending
        if (cmpReal != 0) return cmpReal;
        return a.Imaginary.CompareTo(b.Imaginary); // ascending
    }

    private static string BuildPendingDerivationNote(CoherenceBlock block)
    {
        int N = block.N;
        return $"Tier2Verified at N={N}; eigenvalues numerical via Evd().\n" +
               "The 4×4 char poly det(λI − L_eff(Q)) has no factor with coefficients rational\n" +
               "in Q on the reflection-even top pair (N = 5..8: its four roots are carried into\n" +
               "one another around eight branch points,\n" +
               "simulations/f86_two_rates_are_not_two_levels_gate.py); on the reflection-odd pair,\n" +
               "with the same σ_0 at even N, it splits. Its coefficients:\n" +
               "  c_k(Q), of degree k in Q, every lower power present; at N = 5 and γ₀ = 1\n" +
               "  c_1 = 16 − 1.6iQ, c_2 = 88 − 19.2iQ + 7.32Q²,\n" +
               "  c_3 = 192 − 70.4iQ + 58.16Q² − 12.48iQ³,\n" +
               "  c_4 = 144 − 76.8iQ + 88.78Q² − 49.78iQ³ − 4.87Q⁴\n" +
               "\n" +
               "Splits of the four basis vectors, residual ‖[P, L_eff]‖_F at γ₀ = 0.05, Q = 1, N = 5..8\n" +
               "(P = +1 on one group, −1 on the other; zero would be a split of L_eff):\n" +
               "  - HD parity ({c_1, u_0} | {c_3, v_0}): 0.39 to 0.40. The HD=1 ↔ HD=3 coupling at the\n" +
               "    [u_0, v_0] entry of M_h_total_eff (σ_0, 2.77 to 2.84) is its largest entry.\n" +
               "  - Probe | top pair ({c_1, c_3} | {u_0, v_0}): 0.03 to 0.08; the cross-block V_b[α, j]\n" +
               "    is small but not zero.\n" +
               "  - Permutations of the four: none of the 23 commutes, the smallest residual is 0.28.\n" +
               "  - Chain mirror R: +1 on all four at every N (at even N the pair taken is the\n" +
               "    reflection-even one), so it splits nothing.\n" +
               "\n" +
               "What is left is approximate: the coupling between the probe's two modes and the top pair\n" +
               "(bond-summed 0.06 to 0.45 J at N = 5..8, against σ_0 ≈ 2.8 J) as a perturbation. At zeroth\n" +
               "order the probe block is diagonal and the block of the pair is Statement 1's [[−2γ₀, +iJ·σ_0],\n" +
               "[+iJ·σ_0, −6γ₀]] at odd N; at N = 6 and 8 the reflection-even pair carries −0.91 to −0.93 iJ on\n" +
               "its diagonal besides the rates.";
    }

    public override string DisplayName =>
        $"c=2 4-mode effective spectrum (N={Block.N})";

    public override string Summary =>
        $"L_eff(Q) eigenvalues, IsAnalyticallyDerived={IsAnalyticallyDerived} ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("N", summary: Block.N.ToString());
            yield return new InspectableNode("NumBonds", summary: Block.NumBonds.ToString());
            yield return new InspectableNode(
                "IsAnalyticallyDerived",
                summary: IsAnalyticallyDerived ? "true (Tier1Derived)" : "false (Tier2Verified, numerical Evd)");
            yield return BondCoupling;
            // C3: probe-projection structural sub-fact + per-(Q, b) numerical readout note.
            double svdComponentMag = Math.Max(_probeProjection[2].Magnitude, _probeProjection[3].Magnitude);
            yield return new InspectableNode(
                "ProbeProjection",
                summary: $"4-mode-basis projection of Dicke probe; |c|⊥SVD-top (max |w_2|, |w_3|) = {svdComponentMag:E2} (Tier1 structural)");
            yield return new InspectableNode(
                "KDrivingPair",
                summary: "per-(Q, bond) numerical Tier2 readout: top-2 eigenvectors by |⟨probe | w_i⟩|² → KDrivingPair(Q, b), KDrivingPairIndices(Q, b), ProbeOverlapsSquared(Q, b)");
            if (PendingDerivationNote is not null)
                yield return new InspectableNode("PendingDerivationNote", summary: PendingDerivationNote);
        }
    }
}
