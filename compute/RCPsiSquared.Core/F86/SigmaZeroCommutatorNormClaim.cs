using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Decomposition;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.F86;

/// <summary>F86 Tier-1-derived: the F86e inter-channel σ_0 IS a commutator operator norm.
///
/// <para><b>Identity:</b> in the coherence block (n, n+1) of an N-qubit XY chain under Z-dephasing, at every
/// chromaticity c ≥ 2 and for every pair of neighbouring Hamming distances 2k − 1 and 2k + 1, k = 1..c − 1,</para>
/// <code>σ_0^(k) = ‖[P_k, M_H]‖,   P_k = the projector onto the Hamming distances up to 2k − 1</code>
/// <para>where σ_0^(k) is the top singular value of the coupling between the two distances
/// (<see cref="InterChannelSvd"/>), M_H is the block Hamiltonian super-operator
/// (<c>block.Decomposition.MhTotal</c>), and ‖·‖ is the operator (top-singular-value) norm. The F86e σ_0 is the pair
/// k = 1, where P_1 = Π_HD1 (<see cref="SigmaZeroChromaticityScaling"/> has its values).</para>
///
/// <para><b>Why Tier1Derived.</b> One hop flips two bits of one side of |p⟩⟨q|, so it changes HD(p, q) by 0 or ±2. From
/// the distances up to 2k − 1 it leads out at one place only, from 2k − 1 to 2k + 1:</para>
/// <code>P_k · M_H · (I − P_k) = Π_{2k−1} · M_H · Π_{2k+1} = V_inter^(k).</code>
/// <para>For any orthogonal projector P and Hermitian M, ‖P·M·(1−P)‖ = ‖[P, M]‖ (M_H is i times
/// a Hermitian matrix, which changes neither norm): the
/// commutator [P, M] = P·M·(1−P) − (1−P)·M·P is anti-Hermitian, block-anti-diagonal in the
/// P / (1−P) split, and its two off-diagonal blocks P·M·(1−P) and (1−P)·M·P = (P·M·(1−P))†
/// are adjoints, so [P, M] has the nonzero singular values of P·M·(1−P), each twice, and the
/// operator norms coincide. For k ≥ 2 the projector onto the one distance 2k − 1 does not do: hops leave it on both sides.
/// The witness here computes both sides (<see cref="Residual"/> &lt; 1e-10).</para>
///
/// <para><b>Bloch-basis Hadamard form, c = 2.</b> In the F89 (SE, DE) Bloch / OBC-sine operator
/// basis M_H is diagonal (multiplication by Δ = E_k − E_{k₁} − E_{k₂}), so the commutator
/// is the Hadamard (Schur) product [Π_HD1, M_H] = Π̃_HD1 ⊙ ΔDiff with ΔDiff[a, b] = Δ_b − Δ_a.
/// In that basis the matrix is neither Toeplitz nor Hankel; on
/// the sites it falls into small pieces, and its norm tends to √(3 + 3√3) (<see cref="SigmaZeroLimitClaim"/>).</para>
///
/// <para>Values at c = 2 (γ-independent, V_inter uses only M_H, not the dissipator D):
/// σ_0(N=5) = 2.7650951722, σ_0(N=7) = 2.8284271247 (= 2√2,
/// <see cref="SigmaZeroChromaticityScaling.SigmaZeroSweetSpotIdentity_C2N7"/>), σ_0(N=8) = 2.8393460323.</para>
///
/// <para>Anchor: <c>docs/proofs/PROOF_F86_QPEAK.md</c> (F86e), <c>docs/ANALYTICAL_FORMULAS.md</c> F86e.</para>
/// </summary>
public sealed class SigmaZeroCommutatorNormClaim : Claim
{
    /// <summary>The coherence block this claim is computed on.</summary>
    public CoherenceBlock Block { get; }

    /// <summary>The pair of neighbouring distances 2k − 1 and 2k + 1; k = 1 is the F86e pair.</summary>
    public int K { get; }

    /// <summary>The top singular value σ_0^(k) = ‖Π_{2k−1}·M_H·Π_{2k+1}‖ from <see cref="InterChannelSvd.Build"/>.</summary>
    public double Sigma0 { get; }

    /// <summary>The operator norm ‖[P_k, M_H]‖ of the commutator of the (square) projector onto the distances up to 2k − 1
    /// with the block Hamiltonian super-operator. Equal to <see cref="Sigma0"/>.</summary>
    public double CommutatorNorm { get; }

    /// <summary>|σ_0^(k) − ‖[P_k, M_H]‖|. The identity predicts 0; the live witness lands at
    /// ~1e-15 (machine precision).</summary>
    public double Residual { get; }

    /// <summary>Idempotency residual ‖Π·Π − Π‖ of the square projector built as P·P† from
    /// the rectangular indicator matrix returned by <see cref="HdSubspaceProjector.Build"/>.
    /// Sanity check that the square projector is genuinely a projector; predicts 0.</summary>
    public double ProjectorIdempotencyResidual { get; }

    /// <summary>Computes σ_0^(k) and the commutator norm. A factory rather than a public constructor so the guards run
    /// before any field is set.</summary>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when the block has no such pair of distances: k must lie in
    /// 1..c − 1, so a block with c = 1 has none.</exception>
    public static SigmaZeroCommutatorNormClaim Build(CoherenceBlock block, int k = 1)
    {
        if (block is null) throw new ArgumentNullException(nameof(block));
        if (k < 1 || k > block.C - 1)
            throw new ArgumentOutOfRangeException(nameof(k), k,
                $"no pair of Hamming distances {2 * k - 1} and {2 * k + 1} in a block with c={block.C} " +
                $"(N={block.N}, n={block.LowerPopcount}): k runs from 1 to c − 1.");

        double sigma0 = InterChannelSvd.Build(block, hd1: 2 * k - 1, hd2: 2 * k + 1).Sigma0;

        // HdSubspaceProjector.Build returns a RECTANGULAR Mtot × n_HD indicator matrix
        // (one nonzero per column), NOT the square projector. The square projector onto one
        // HD-subspace is P · P†; P_k is the sum over the distances 1, 3, …, 2k − 1.
        var piSquare = Enumerable.Range(1, k)
            .Select(j => HdSubspaceProjector.Build(block, hammingDistance: 2 * j - 1))
            .Select(p => p * p.ConjugateTranspose())
            .Aggregate((a, b) => a + b);                     // Mtot × Mtot
        var mh = block.Decomposition.MhTotal;

        var comm = piSquare * mh - mh * piSquare;            // [P_k, M_H]
        double commutatorNorm = comm.L2Norm();               // top singular value = operator norm

        // Sanity check: Π must be idempotent. Computed and exposed, not asserted, so the
        // value is visible in the inspection tree; the test class asserts it is ~0.
        var idemResidual = (piSquare * piSquare - piSquare).L2Norm();

        return new SigmaZeroCommutatorNormClaim(block, k, sigma0, commutatorNorm, idemResidual);
    }

    private SigmaZeroCommutatorNormClaim(
        CoherenceBlock block, int k, double sigma0, double commutatorNorm, double projectorIdempotencyResidual)
        : base("σ_0 = ‖[Π_HD1, M_H]‖: F86e inter-channel singular value as a commutator norm",
               Tier.Tier1Derived,
               "docs/proofs/PROOF_F86_QPEAK.md (F86e): one hop changes the Hamming distance by 0 or ±2, so " +
               "‖Π_HD1·M_H·Π_HD3‖ = ‖Π_HD1·M_H·(I−Π_HD1)‖ = ‖[Π_HD1, M_H]‖ at every chromaticity c")
    {
        Block = block;
        K = k;
        Sigma0 = sigma0;
        CommutatorNorm = commutatorNorm;
        Residual = Math.Abs(sigma0 - commutatorNorm);
        ProjectorIdempotencyResidual = projectorIdempotencyResidual;
    }

    private string Projector => K == 1 ? "Π_HD1" : $"Π_HD≤{2 * K - 1}";

    public override string DisplayName =>
        $"σ_0 = ‖[{Projector}, M_H]‖ (c={Block.C}, N={Block.N})";

    public override string Summary =>
        $"σ_0={Sigma0:G8}, ‖[{Projector}, M_H]‖={CommutatorNorm:G8}, residual={Residual:G3} ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("N", summary: Block.N.ToString());
            yield return new InspectableNode("c", summary: Block.C.ToString());
            yield return InspectableNode.RealScalar($"σ_0 (InterChannelSvd, HD {2 * K - 1}↔{2 * K + 1})", Sigma0, "F10");
            yield return InspectableNode.RealScalar($"‖[{Projector}, M_H]‖ (commutator operator norm)", CommutatorNorm, "F10");
            yield return InspectableNode.RealScalar($"residual |σ_0 − ‖[{Projector}, M_H]‖|", Residual, "G3");
            yield return InspectableNode.RealScalar("projector idempotency residual ‖Π·Π − Π‖",
                ProjectorIdempotencyResidual, "G3");
        }
    }
}
