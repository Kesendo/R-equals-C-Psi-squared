using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Decomposition;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using ComplexVector = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>;

namespace RCPsiSquared.Core.F86.Item1Derivation;

/// <summary>F86 Item 1 (c=2 stratum): SVD-top inter-channel vectors |u_0⟩ ∈ HD=1 subspace
/// and |v_0⟩ ∈ HD=3 subspace of <c>V_inter = P_HD1† · M_H_total · P_HD3</c>. These are
/// the EP-partner modes of the 4-mode picture (PROOF_F86_QPEAK Item 1).
///
/// <para><b>Tier outcome: Tier2Verified.</b> U0 and V0 are the numerical singular vectors of
/// <see cref="InterChannelSvd"/>. The space they span is known in closed form (next paragraph); a
/// class that took them from there would be Tier1Derived.
/// <see cref="PendingDerivationNote"/> lists the ansätze tried before it was known.</para>
///
/// <para><b>The space, and the vectors in it.</b> The top singular value
/// σ_0 of V_inter is <i>exactly degenerate</i> at even N (degeneracy = 2 at N=6 and N=8,
/// degeneracy = 1 at N=5 and N=7). The chain-mirror R splits the 2D top eigenspace into
/// one R-even and one R-odd direction with the SAME σ_0: V_inter never mixes coherences whose
/// flipped site is even with those whose flipped site is odd, and at even N the mirror exchanges
/// the two kinds (<c>experiments/spectral/SLOW_MODE_R_PARITY.md</c>, Step 6). <see cref="InterChannelSvd"/>
/// takes the reflection-even one, so a closed-form ansatz has to be compared with that direction, or
/// with the projector onto both. The projector is known: the top vectors are those of the middle pieces of
/// <see cref="InterChannelWalks"/>, one piece at odd N and two mirror images at even N. This class does not take them
/// from there yet.</para>
///
/// <para>Anchor: <c>docs/proofs/PROOF_F86_QPEAK.md</c> Item 1 (c=2), Item 5
/// (σ_0).</para>
/// </summary>
public sealed class C2InterChannelAnalytical : Claim
{
    public CoherenceBlock Block { get; }

    /// <summary>Top singular vector |u_0⟩ in the HD=1 subspace, lifted to the full block basis
    /// (length = Mtot = |P_n| · |P_{n+1}|, unit-normalised).</summary>
    public ComplexVector U0 { get; }

    /// <summary>Top singular vector |v_0⟩ in the HD=3 subspace, lifted to the full block basis
    /// (unit-normalised).</summary>
    public ComplexVector V0 { get; }

    /// <summary>Top singular value σ_0 of V_inter: 2√2 at N=7, above it from N=8 on, with the
    /// limit √(3 + 3√3) = 2.8629 (<see cref="SigmaZeroLimitClaim"/>).</summary>
    public double Sigma0 { get; }

    /// <summary>False: U0 and V0 are the numerical vectors of <see cref="InterChannelSvd"/>.</summary>
    public bool IsAnalyticallyDerived { get; }

    /// <summary>Non-null iff <see cref="Tier"/> is <c>Tier2Verified</c>: the ansätze that were tried,
    /// and where the closed form stands.</summary>
    public string? PendingDerivationNote { get; }

    /// <summary>Public factory: validates c=2, runs <see cref="Resolve"/>, then constructs
    /// the instance with the Tier and vectors that <see cref="Resolve"/> returned. Use this
    /// instead of a public constructor so that <see cref="Resolution.Tier"/> is the single
    /// source of truth for the Claim's Tier — there is no second hard-coded value to keep
    /// in sync. A future session promoting to Tier1Derived only needs to return a different
    /// Resolution from <see cref="Resolve"/>; the base() call below picks it up automatically.</summary>
    public static C2InterChannelAnalytical Build(CoherenceBlock block)
    {
        if (block.C != 2)
            throw new ArgumentException(
                $"C2InterChannelAnalytical applies only to the c=2 stratum; got c={block.C} (N={block.N}, n={block.LowerPopcount}).",
                nameof(block));

        var resolved = Resolve(block);
        return new C2InterChannelAnalytical(block, resolved);
    }

    /// <summary>Private constructor: <see cref="Resolution.Tier"/> is the single source of
    /// truth for the Claim's Tier. All Tier/vector data flows from one Resolution instance,
    /// so Tier and IsAnalyticallyDerived cannot drift internally.</summary>
    private C2InterChannelAnalytical(CoherenceBlock block, Resolution resolved)
        : base("c=2 inter-channel SVD-top analytical",
               resolved.Tier,
               Item1Anchors.Root)
    {
        Block = block;
        U0 = resolved.U0;
        V0 = resolved.V0;
        Sigma0 = resolved.Sigma0;
        IsAnalyticallyDerived = resolved.IsAnalyticallyDerived;
        PendingDerivationNote = resolved.PendingDerivationNote;
    }

    /// <summary>Resolution record carrying both the Tier verdict and the resolved vectors.
    /// Returned by <see cref="Resolve"/> so the constructor can populate properties from a
    /// single SVD call; if a future session promotes to Tier1Derived, the new ansatz code
    /// returns a Resolution with <c>Tier.Tier1Derived</c> and analytical U0/V0.</summary>
    private readonly record struct Resolution(
        Tier Tier,
        ComplexVector U0,
        ComplexVector V0,
        double Sigma0,
        bool IsAnalyticallyDerived,
        string? PendingDerivationNote);

    private static Resolution Resolve(CoherenceBlock block)
    {
        var numerical = InterChannelSvd.Build(block, hd1: 1, hd2: 3);

        // The numerical SVD vectors are taken as U0/V0. Taking them from InterChannelWalks instead would
        // return Tier.Tier1Derived here (see the end of the note).
        return new Resolution(
            Tier: Tier.Tier2Verified,
            U0: numerical.U0InFullBlock,
            V0: numerical.V0InFullBlock,
            Sigma0: numerical.Sigma0,
            IsAnalyticallyDerived: false,
            PendingDerivationNote: BuildPendingDerivationNote(block, numerical));
    }

    private static string BuildPendingDerivationNote(CoherenceBlock block, InterChannelSvd numerical)
    {
        int N = block.N;
        // Inspect top-eigenvalue degeneracy of V V† (governs whether |u_0⟩ direction is unique).
        var pHd1 = HdSubspaceProjector.Build(block, hammingDistance: 1);
        var pHd3 = HdSubspaceProjector.Build(block, hammingDistance: 3);
        var vInter = pHd1.ConjugateTranspose() * block.Decomposition.MhTotal * pHd3;
        var vvh = vInter * vInter.ConjugateTranspose();
        var evd = vvh.Evd();
        // Eigenvalues are real and non-negative; sort descending.
        var sorted = evd.EigenValues.Select(z => z.Real).OrderByDescending(x => x).ToArray();
        double top = sorted[0];
        int degen = sorted.Count(x => Math.Abs(x - top) / Math.Max(top, 1e-15) < 1e-8);

        return $"Tier2Verified at N={N}; σ_0={numerical.Sigma0:G6}, " +
               $"top-eigenvalue degeneracy of V V† = {degen}.\n" +
               "σ_0 is exactly degenerate at even N (deg=2 at N=6, N=8). The\n" +
               "chain-mirror R splits the 2D top eigenspace into one R-even and one R-odd direction\n" +
               "with the same σ_0; `numerical.U0InFullBlock` is the R-even one.\n" +
               "\n" +
               "Ansätze tried (overlaps at N=5, 6, 7, 8):\n" +
               "  - ψ_1(s)·ψ_1(e) symmetric: |overlap| ~ 0.016, 0.0007, 0.007, 0.001\n" +
               "  - ψ_k(s)·ψ_k(e) for k=1..5: best k=4 at N=7 → 0.246; not converging.\n" +
               "  - ψ_a(s)·ψ_b(e) cross-modes for (a,b) in 1..3 squared: peak 0.21 at (2,2) N=5; no scaling.\n" +
               "  - separable rank-1 of u_matrix u[s,e]: u_matrix is rank >= 2 across N (rank 2 at\n" +
               "    N=5, 7; rank 3 at N=6, 8). Single rank-1 ansatz cannot match.\n" +
               "\n" +
               "The pair itself is known (docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md): V V† falls into one small matrix per\n" +
               "inner site (InterChannelWalks.Piece), |u_0⟩ is the top vector of the middle one at odd N and lies in the span of\n" +
               "the two middle ones, mirror images of each other, at even N. Taking it into Resolve is the step left: compare\n" +
               "the PROJECTOR onto the top eigenspace, which does not depend on the library.";
    }

    public override string DisplayName =>
        $"c=2 SVD-top inter-channel analytical (N={Block.N})";

    public override string Summary =>
        $"σ_0={Sigma0:G6}, IsAnalyticallyDerived={IsAnalyticallyDerived} ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("N", summary: Block.N.ToString());
            yield return InspectableNode.RealScalar("σ_0", Sigma0);
            yield return InspectableNode.RealScalar("σ_0 / (2√2)", Sigma0 / (2.0 * Math.Sqrt(2.0)));
            yield return new InspectableNode(
                "IsAnalyticallyDerived",
                summary: IsAnalyticallyDerived ? "true (Tier1Derived)" : "false (Tier2Verified, numerical fallback)");
            yield return InspectableNode.RealScalar("|U0| L2 norm", U0.L2Norm());
            yield return InspectableNode.RealScalar("|V0| L2 norm", V0.L2Norm());
            if (PendingDerivationNote is not null)
                yield return new InspectableNode("PendingDerivationNote", summary: PendingDerivationNote);
        }
    }
}
