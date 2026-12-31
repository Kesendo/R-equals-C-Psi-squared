using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;
using ComplexVector = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>;

namespace RCPsiSquared.Core.F86;

/// <summary>F86 (popcount-n, popcount-(n+1)) block CΨ trajectory — empirical test of
/// Question B from <c>project_rcpsi_to_f86_open_questions</c>: does the c-stratum
/// coherence block of an N-qubit chain inherit the 1/4 Mandelbrot-cardioid boundary
/// of R=CΨ²? Generalised to any chromaticity c ≥ 2 (lifted from c=2-only on 2026-05-07).
///
/// <para><b>Initial state (algebraic anchor):</b> the maximally-coherent pure
/// superposition |ψ⟩ = (|D_n⟩ + |D_{n+1}⟩)/√2, with |D_k⟩ the popcount-k Dicke state.
/// Its (popcount-n, popcount-(n+1)) coherence block has uniform amplitudes
/// 1/(2·√(C(N,n)·C(N,n+1))) at every entry (Cauchy-Schwarz saturating). By direct
/// counting: C_block(0) = Σ |ρ_ab|² = M_block/(4·M_block) = 1/4 EXACTLY for any N
/// AND any chromaticity c. **Chromaticity-universal.** With the max-coherence-
/// saturation normalization Ψ_block = ℓ₁ / ℓ₁_max, Ψ_block(0) = 1. Hence CΨ_block(0)
/// = 1/4 by algebraic identity, sitting exactly on the R=CΨ² Mandelbrot boundary at
/// any c.</para>
///
/// <para><b>Closed-form trajectory under Z-dephasing alone:</b>
/// <code>
/// C_block(t) = (1/4) · Σ_{k=0..c-1} (M_{HD=2k+1} / M_block) · exp(−4γ·(2k+1)·t)
/// </code>
/// where M_{HD=2k+1} = C(N, n−k)·C(N−n+k, k)·C(N−n, k+1) is the count of basis pairs
/// at Hamming distance 2k+1, and M_block = C(N,n)·C(N,n+1). For c=2, n=1: yields
/// (1/(2N))·exp(−4γt) + ((N−2)/(4N))·exp(−12γt). For c=3, n=2: three exponentials.</para>
///
/// <para><b>With the bonds of this class</b>, (J_b/2)·(XX+YY), the curve leaves that closed
/// form where two of them share a site (<c>docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md</c>
/// Theorem 3). Such a bond is an exchange of its two qubits without the exchange's ZZ. The ZZ
/// of the one bond turns the phases of equal cells apart, the swap of the other then carries
/// weight between the Hamming distances, and the light charges it another price. The
/// difference starts at fourth order in J; what these bonds cannot carry away,
/// and where the curve ends on it, is <see cref="BlockCpsiClosedForm.LateShareUnderXyBonds"/>.
/// Exchange (Heisenberg) bonds would leave the closed form alone.</para>
///
/// <para><b>Computational form.</b> The block-Liouvillian L_block ∈ ℂ^(M×M) with
/// M = M_block is built once via <c>BlockLDecomposition.AssembleAt</c>. The
/// initial Liouville-space vector ρ_0 ∈ ℂ^M has every entry equal to 1/(2·√M).
/// Time evolution uses eigendecomposition of L_block (computed once); each time step
/// is a matrix-vector product. A grid that holds t = 0 alone reads ρ_0 and builds no L_block.</para>
///
/// <para><b>Tier:</b> Tier1Derived for the algebraic identity CΨ_block(0) = 1/4 at any
/// (N, c, n). Tier2Verified for the trajectory, a numerical evolution.
/// Anchor: <c>docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md</c> Theorems 1 and 3.</para>
/// </summary>
public sealed class BlockCpsiTrajectory : Claim
{
    public CoherenceBlock Block { get; }
    public double Q { get; }
    public IReadOnlyList<double> TimeGrid { get; }
    public IReadOnlyList<double> CBlockTrajectory { get; }
    public IReadOnlyList<double> PsiBlockTrajectory { get; }
    public IReadOnlyList<double> CPsiBlockTrajectory { get; }

    public double CPsiInitial => CPsiBlockTrajectory[0];
    public double CPsiFinal => CPsiBlockTrajectory[^1];

    public BlockCpsiTrajectory(
        CoherenceBlock block, double q,
        IReadOnlyList<double> timeGrid,
        IReadOnlyList<double> cTrajectory,
        IReadOnlyList<double> psiTrajectory,
        IReadOnlyList<double> cPsiTrajectory)
        : base("block CΨ trajectory of the (popcount-n, popcount-(n+1)) coherence block",
               Tier.Tier2Verified,
               "docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md Theorems 1 and 3")
    {
        Block = block;
        Q = q;
        TimeGrid = timeGrid;
        CBlockTrajectory = cTrajectory;
        PsiBlockTrajectory = psiTrajectory;
        CPsiBlockTrajectory = cPsiTrajectory;
    }

    /// <summary>Builds the trajectory at fixed uniform Q across the given time grid.
    /// Equivalent to <see cref="BuildPerBond"/> with <c>perBondCouplings = [Q·γ₀, Q·γ₀, ...]</c>.
    /// The block must have c ≥ 2.</summary>
    public static BlockCpsiTrajectory Build(
        CoherenceBlock block, double q, IReadOnlyList<double> timeGrid)
    {
        var bondCouplings = Enumerable.Repeat(q * block.GammaZero, block.NumBonds).ToArray();
        return BuildPerBond(block, q, bondCouplings, timeGrid);
    }

    /// <summary>Builds the trajectory from a custom initial Liouville-space vector
    /// (length M = block.Basis.MTotal) under uniform J = q·γ₀. Use case: testing
    /// Theorem 2 of <c>docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md</c> by constructing
    /// other initial states and verifying CΨ_block(0) ≤ 1/4 with equality only where all
    /// entries of the block have the modulus 1/(2√M).</summary>
    public static BlockCpsiTrajectory BuildFromInitial(
        CoherenceBlock block, double q,
        ComplexVector initialBlockVector,
        IReadOnlyList<double> timeGrid)
    {
        if (initialBlockVector is null) throw new ArgumentNullException(nameof(initialBlockVector));
        if (initialBlockVector.Count != block.Basis.MTotal)
            throw new ArgumentException(
                $"initialBlockVector dim {initialBlockVector.Count} does not match block dim {block.Basis.MTotal}.",
                nameof(initialBlockVector));
        var bondCouplings = Enumerable.Repeat(q * block.GammaZero, block.NumBonds).ToArray();
        return BuildCore(block, q, bondCouplings, initialBlockVector, timeGrid);
    }

    /// <summary>Builds the trajectory at per-bond couplings J_b, equal or not. The
    /// reference Q is recorded in <see cref="Q"/> (the uniform-J value the per-bond
    /// configuration is closest to).</summary>
    public static BlockCpsiTrajectory BuildPerBond(
        CoherenceBlock block, double q,
        IReadOnlyList<double> bondCouplings,
        IReadOnlyList<double> timeGrid)
    {
        if (block.C < 2)
            throw new ArgumentException(
                $"BlockCpsiTrajectory requires chromaticity c ≥ 2; got c={block.C} (N={block.N}, n={block.LowerPopcount}). " +
                "c=1 stratum has only HD=1 channel (no inter-channel coupling) — trivial single-exponential decay.",
                nameof(block));
        if (timeGrid is null) throw new ArgumentNullException(nameof(timeGrid));
        if (timeGrid.Count == 0)
            throw new ArgumentException("timeGrid must be non-empty", nameof(timeGrid));

        int M = block.Basis.MTotal;
        // Default initial: uniform value 1/(2·√M) at every block entry — the
        // (|D_n⟩+|D_{n+1}⟩)/√2 maximally-coherent canonical state. Theorem 1 of
        // PROOF_BLOCK_CPSI_QUARTER pins CΨ_block(0) = 1/4 here.
        double initVal = 1.0 / (2.0 * Math.Sqrt(M));
        var rho0 = ComplexVector.Build.Dense(M, _ => new Complex(initVal, 0.0));
        return BuildCore(block, q, bondCouplings, rho0, timeGrid);
    }

    private static BlockCpsiTrajectory BuildCore(
        CoherenceBlock block, double q,
        IReadOnlyList<double> bondCouplings,
        ComplexVector rho0,
        IReadOnlyList<double> timeGrid)
    {
        if (timeGrid is null) throw new ArgumentNullException(nameof(timeGrid));
        if (timeGrid.Count == 0)
            throw new ArgumentException("timeGrid must be non-empty", nameof(timeGrid));

        if (bondCouplings.Count != block.NumBonds)
            throw new ArgumentException($"expected {block.NumBonds} bond couplings, got {bondCouplings.Count}.", nameof(bondCouplings));

        int M = block.Basis.MTotal;
        double sqrtM = Math.Sqrt(M);

        // At t = 0 the state is ρ0 itself, so a grid that never leaves t = 0 needs no generator.
        var stateAt = timeGrid.All(t => t == 0.0) ? _ => rho0 : Evolution(block, bondCouplings, rho0);

        // Ψ_block normalisation: ℓ₁_max = √M/2 calibrated to the canonical Dicke
        // symmetric superposition (saturates Cauchy-Schwarz at ℓ₁ = M·1/(2√M) = √M/2).
        // For other initial states, Ψ_block ≤ 2·|αβ| ≤ 1 (Theorem 2).
        double ell1Max = sqrtM / 2.0;

        var cTraj = new List<double>(timeGrid.Count);
        var psiTraj = new List<double>(timeGrid.Count);
        var cPsiTraj = new List<double>(timeGrid.Count);

        foreach (double t in timeGrid)
        {
            var rhoT = stateAt(t);

            double C = 0.0;
            double ell1 = 0.0;
            for (int i = 0; i < M; i++)
            {
                double mag = rhoT[i].Magnitude;
                C += mag * mag;
                ell1 += mag;
            }
            double psi = ell1 / ell1Max;
            cTraj.Add(C);
            psiTraj.Add(psi);
            cPsiTraj.Add(C * psi);
        }

        return new BlockCpsiTrajectory(block, q, timeGrid.ToArray(),
            cTraj, psiTraj, cPsiTraj);
    }

    /// <summary>ρ(t) = exp(L·t)·ρ0 = R·diag(e^(λ_i·t))·R⁻¹·ρ0, with L_block assembled from the per-bond couplings, equal
    /// or not, and decomposed once.</summary>
    private static Func<double, ComplexVector> Evolution(
        CoherenceBlock block, IReadOnlyList<double> bondCouplings, ComplexVector rho0)
    {
        var evd = block.Decomposition.AssembleAt(bondCouplings).Evd();
        var (R, lambda) = (evd.EigenVectors, evd.EigenValues);
        var c0 = R.Inverse() * rho0;
        return t => R * ComplexVector.Build.Dense(c0.Count, i => Complex.Exp(lambda[i] * t) * c0[i]);
    }

    /// <summary>First time at which CΨ_block falls strictly below the given threshold.
    /// Returns <c>null</c> if it never does within the time grid.</summary>
    public double? FirstCrossingTime(double threshold = 0.25)
    {
        for (int i = 0; i < CPsiBlockTrajectory.Count; i++)
            if (CPsiBlockTrajectory[i] < threshold)
                return TimeGrid[i];
        return null;
    }

    public override string DisplayName =>
        $"BlockCpsiTrajectory (N={Block.N}, Q={Q:F3}, M={Block.Basis.MTotal})";

    public override string Summary =>
        $"CΨ_block: {CPsiInitial:F4} → {CPsiFinal:F4} at Q={Q:F3}, " +
        $"first cross 1/4 at t={FirstCrossingTime():F3} ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return InspectableNode.RealScalar("N", Block.N);
            yield return InspectableNode.RealScalar("M (block dim)", Block.Basis.MTotal);
            yield return InspectableNode.RealScalar("Q", Q, "F4");
            yield return InspectableNode.RealScalar("γ₀", Block.GammaZero, "F4");
            yield return InspectableNode.RealScalar("CΨ_block(t=0)", CPsiInitial, "F6");
            yield return InspectableNode.RealScalar("CΨ_block(t=last)", CPsiFinal, "F6");
            yield return InspectableNode.RealScalar("t_peak (= 1/(4γ₀))", 1.0 / (4.0 * Block.GammaZero), "F4");
            double? tCross = FirstCrossingTime();
            yield return new InspectableNode("first crossing 1/4",
                summary: tCross.HasValue ? $"t={tCross.Value:F4}" : "never (within grid)");

            // Trajectory points as flat children so the inspect tree shows the data.
            var rows = new List<IInspectable>();
            for (int i = 0; i < TimeGrid.Count; i++)
            {
                rows.Add(new InspectableNode(
                    $"t={TimeGrid[i]:F3}",
                    summary: $"C={CBlockTrajectory[i]:F4}, Ψ={PsiBlockTrajectory[i]:F4}, CΨ={CPsiBlockTrajectory[i]:F4}"));
            }
            yield return InspectableNode.Group("trajectory (t, C, Ψ, CΨ)", rows.ToArray());
        }
    }
}
