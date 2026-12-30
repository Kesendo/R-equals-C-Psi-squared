using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Decomposition;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Core.F86.Item1Derivation;

/// <summary>F86 Item 1 (c=2 stratum), <b>projector lift of A3</b>: Riesz spectral projection
/// onto the σ_0-degenerate top eigenspace of <c>V V†</c> (HD=1 side) and <c>V† V</c> (HD=3
/// side), where <c>V_inter = P_{HD₁}^† · M_H_total · P_{HD₂}</c>. This is the typed answer to
/// the A3 obstruction documented in <see cref="C2InterChannelAnalytical"/>: at even N the
/// top singular value σ_0 of V_inter is exactly degenerate (twofold for c=2),
/// so a single SVD column is whatever mixture the library returns. The orthogonal projector
/// <c>P_top := Σ_{k : σ_k = σ_0} |u_k⟩⟨u_k|</c> over the entire degenerate subspace is, by
/// the Riesz spectral projection theorem, basis-invariant: any orthonormal basis of the same
/// eigenspace produces the same outer-product sum.
///
/// <para><b>Tier1Derived at c = 2 between the distances 1 and 3.</b> The projector onto an eigenspace does
/// not depend on the basis the library returns for it; what has to be right is the dimension of the
/// space. There it is proved: σ_0 is simple at odd N and twofold at even N, at every N
/// (<c>docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md</c>, Sections 4 and 6). The constructor counts the
/// dimension from the numerical spectrum, and the tier stands when the count is the proved one. For any
/// other block or pair of distances the count is all there is: Tier2Verified.</para>
///
/// <para><b>Why this is the foundational lift.</b> Direction (a'') (per-bond SVD-block
/// resonance via <c>V_b[2,3]</c>; later retired with the rest of the 2026-05-06 (a''-e'')
/// letter taxonomy when the F90 bridge identity superseded that approach 2026-05-11) inherits
/// the A3 single-vector obstruction at even N because the
/// <c>⟨u_0 | M_H_per_bond[b] | v_0⟩</c> matrix element depends on which direction of the top space is taken.
/// Lifting to <c>Tr(P_top^{(L)} · M_H_per_bond[b] · P_top^{(R)} · M_H_per_bond[b]^†)</c> is
/// library-invariant by construction, removing the obstruction without solving the
/// closed-form-singular-vector problem. This same lift unblocks any cross-block-based
/// derivation (a''/c'', both retired) that fails to converge against the A3 single-vector
/// reference; the lift itself remains valid as a primitive independent of the retired
/// letter directions.</para>
///
/// <para>Anchors: <c>docs/proofs/PROOF_F86_QPEAK.md</c> Item 1 (A3 obstruction) and
/// <c>compute/RCPsiSquared.Core/F86/Item1Derivation/C2InterChannelAnalytical.cs</c>
/// PendingDerivationNote direction (a) "Lift the test contract: compare PROJECTOR onto top-2D
/// eigenspace".</para>
/// </summary>
public sealed class C2InterChannelProjector : Claim
{
    public CoherenceBlock Block { get; }
    public int HammingDistance1 { get; }
    public int HammingDistance2 { get; }

    /// <summary>Top singular value σ_0 of <c>V_inter = P_{HD₁}^† · M_H_total · P_{HD₂}</c>.</summary>
    public double Sigma0 { get; }

    /// <summary>Number of singular values that <see cref="DegeneracyTolerance"/> does not tell from σ_0.
    /// At c=2 this is 1 for odd N and 2 for even N.</summary>
    public int RankTop { get; }

    /// <summary>Orthogonal projector onto the σ_0-degenerate top eigenspace of <c>V V†</c>
    /// (HD=1 side), lifted to the full block basis (Mtot × Mtot Hermitian, rank
    /// <see cref="RankTop"/>).</summary>
    public ComplexMatrix PTopL { get; }

    /// <summary>Orthogonal projector onto the σ_0-degenerate top eigenspace of <c>V† V</c>
    /// (HD=3 side), lifted to the full block basis.</summary>
    public ComplexMatrix PTopR { get; }

    /// <summary>The gap <c>(σ_0² − σ_next²) / σ_0²</c> between the top eigenvalue of <c>V V†</c> and the next
    /// one below it. The count <see cref="RankTop"/> is safe while this is well above
    /// <see cref="DegeneracyTolerance"/>.</summary>
    public double SpectralGapBelowTop { get; }

    /// <summary>Relative tolerance on the eigenvalues of <c>V V†</c>: σ_k counts as degenerate with σ_0 iff
    /// <c>|σ_k² − σ_0²| / σ_0² &lt; DegeneracyTolerance</c>.</summary>
    public const double DegeneracyTolerance = 1e-8;

    /// <summary>True iff the dimension counted is the one proved for this block (Tier1Derived).</summary>
    public bool IsAnalyticallyDerived => Tier == Tier.Tier1Derived;

    /// <summary>Public factory: validates c=2 (or matching c), counts the dimension of the top space,
    /// builds the projectors and constructs the Claim with the resolved Tier.</summary>
    public static C2InterChannelProjector Build(CoherenceBlock block, int hd1 = 1, int hd2 = 3)
    {
        if (block.C != 2 && hd1 == 1 && hd2 == 3)
            throw new ArgumentException(
                $"C2InterChannelProjector with default (hd1=1, hd2=3) applies to the c=2 stratum; got c={block.C}.",
                nameof(block));

        var resolved = Resolve(block, hd1, hd2);
        return new C2InterChannelProjector(block, hd1, hd2, resolved);
    }

    private C2InterChannelProjector(CoherenceBlock block, int hd1, int hd2, Resolution resolved)
        : base("c=2 inter-channel SVD-top projector (Riesz lift of A3)",
               resolved.Tier,
               Item1Anchors.Root)
    {
        Block = block;
        HammingDistance1 = hd1;
        HammingDistance2 = hd2;
        Sigma0 = resolved.Sigma0;
        RankTop = resolved.RankTop;
        PTopL = resolved.PTopL;
        PTopR = resolved.PTopR;
        SpectralGapBelowTop = resolved.SpectralGapBelowTop;
    }

    private readonly record struct Resolution(
        Tier Tier,
        double Sigma0,
        int RankTop,
        ComplexMatrix PTopL,
        ComplexMatrix PTopR,
        double SpectralGapBelowTop);

    private static Resolution Resolve(CoherenceBlock block, int hd1, int hd2)
    {
        var pHd1 = HdSubspaceProjector.Build(block, hd1);
        var pHd2 = HdSubspaceProjector.Build(block, hd2);
        var vInter = pHd1.ConjugateTranspose() * block.Decomposition.MhTotal * pHd2;

        // Eigendecomposition of V V† (HD1 side). Eigenvalues are σ_k².
        var vvh = vInter * vInter.ConjugateTranspose();
        var evdL = vvh.Evd();
        var (eigsL, vecsL) = SortDescending(evdL);

        var vhv = vInter.ConjugateTranspose() * vInter;
        var evdR = vhv.Evd();
        var (eigsR, vecsR) = SortDescending(evdR);

        double sigma0Sq = Math.Max(0.0, eigsL[0]);
        double sigma0 = Math.Sqrt(sigma0Sq);

        int rankTop = CountDegenerate(eigsL, sigma0Sq);
        int rankTopRight = CountDegenerate(eigsR, sigma0Sq);
        if (rankTop != rankTopRight)
        {
            // Numerical asymmetry: report the larger rank (the projector spans both sides
            // consistently because V V† and V† V have identical non-zero eigenvalues).
            rankTop = Math.Max(rankTop, rankTopRight);
        }

        // Spectral gap below the top eigenspace.
        double spectralGap = rankTop < eigsL.Length
            ? (sigma0Sq - Math.Max(0.0, eigsL[rankTop])) / Math.Max(sigma0Sq, 1e-15)
            : 1.0;

        // Build P_top from the top RankTop eigenvectors of V V† and V† V, lifted to full block.
        var pTopLReduced = ProjectorFromTopVectors(vecsL, rankTop);
        var pTopRReduced = ProjectorFromTopVectors(vecsR, rankTop);
        var pTopL = pHd1 * pTopLReduced * pHd1.ConjugateTranspose();
        var pTopR = pHd2 * pTopRReduced * pHd2.ConjugateTranspose();

        // The dimension proved for this block, where there is a proof: c = 2, distances 1 and 3.
        int? proved = block.C == 2 && hd1 == 1 && hd2 == 3 ? 2 - block.N % 2 : null;
        Tier tier = rankTop == proved ? Tier.Tier1Derived : Tier.Tier2Verified;

        return new Resolution(
            Tier: tier,
            Sigma0: sigma0,
            RankTop: rankTop,
            PTopL: pTopL,
            PTopR: pTopR,
            SpectralGapBelowTop: spectralGap);
    }

    private static (double[] EigsDesc, ComplexMatrix VecsDesc) SortDescending(
        MathNet.Numerics.LinearAlgebra.Factorization.Evd<Complex> evd)
    {
        int n = evd.EigenValues.Count;
        var eigs = new double[n];
        for (int i = 0; i < n; i++) eigs[i] = evd.EigenValues[i].Real;
        var order = Enumerable.Range(0, n).OrderByDescending(i => eigs[i]).ToArray();
        var sortedEigs = order.Select(i => eigs[i]).ToArray();
        var sortedVecs = ComplexMatrix.Build.Dense(n, n);
        for (int col = 0; col < n; col++)
            sortedVecs.SetColumn(col, evd.EigenVectors.Column(order[col]));
        return (sortedEigs, sortedVecs);
    }

    private static int CountDegenerate(double[] eigsDesc, double topSquared)
    {
        if (eigsDesc.Length == 0) return 0;
        double scale = Math.Max(topSquared, 1e-15);
        int count = 1;
        for (int k = 1; k < eigsDesc.Length; k++)
        {
            if (Math.Abs(eigsDesc[k] - topSquared) / scale < DegeneracyTolerance)
                count++;
            else
                break;
        }
        return count;
    }

    /// <summary>Build <c>P = Σ_{k=0..rank-1} v_k v_k^†</c> from the leading <paramref name="rank"/>
    /// columns of <paramref name="vecsDesc"/>. The result is a Hermitian rank-<paramref name="rank"/>
    /// projector in the reduced (HD-subspace) basis.</summary>
    private static ComplexMatrix ProjectorFromTopVectors(ComplexMatrix vecsDesc, int rank)
    {
        int n = vecsDesc.RowCount;
        var p = ComplexMatrix.Build.Dense(n, n);
        for (int k = 0; k < rank; k++)
        {
            var v = vecsDesc.Column(k);
            p += v.OuterProduct(v.Conjugate());
        }
        return p;
    }

    public override string DisplayName =>
        $"c=2 SVD-top inter-channel projector (Riesz lift; N={Block.N})";

    public override string Summary =>
        $"σ_0={Sigma0:G6}, rank={RankTop}, gap below it in σ²={SpectralGapBelowTop:G3} ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("N", summary: Block.N.ToString());
            yield return InspectableNode.RealScalar("σ_0", Sigma0);
            yield return new InspectableNode("RankTop",
                summary: $"{RankTop} ({(RankTop == 1 ? "non-degenerate top" : $"degenerate top eigenspace, dim {RankTop}")})");
            yield return InspectableNode.RealScalar("SpectralGapBelowTop", SpectralGapBelowTop, "F4");
            yield return new InspectableNode("IsAnalyticallyDerived",
                summary: IsAnalyticallyDerived
                    ? "true (Tier1Derived: the dimension counted is the proved one)"
                    : "false (Tier2Verified: the dimension is counted, not proved)");
            yield return new InspectableNode("PTopL trace (= RankTop on full block)",
                summary: $"{PTopL.Trace().Real:F6}");
            yield return new InspectableNode("PTopR trace (= RankTop on full block)",
                summary: $"{PTopR.Trace().Real:F6}");
        }
    }
}
