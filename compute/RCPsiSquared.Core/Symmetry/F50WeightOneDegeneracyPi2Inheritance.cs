using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>F50 closed form, on every connected graph with equal isotropic Heisenberg
/// bonds but the triangle, which has 2N + 2, at every γ/J outside a finite exceptional
/// set E(N, G) (see Breaks for):
///
/// <code>
///   d_real(Re = −2γ) = 2N                    pure-real Liouvillian eigenvalue count
///                                            on the k = 1 rung of the −2kγ grid,
///                                            off E
///
///   T_c^{(a)} = Σⱼ Σ_{S ⊂ complement(j), |S|=c} σ_a^{(j)} ⊗ Z_S ⊗ I_rest
///   for a ∈ {X, Y} and c = 0, 1, ..., N−1
/// </code>
///
/// <para>F50 is the structural counting result for SWAP-invariant conserved
/// operators under isotropic Heisenberg + uniform Z-dephasing. At XY-weight 1
/// there are exactly 2N of them: 2 active Pauli types (X, Y) times N chromatic
/// grades (c = 0..N−1). Each T_c^{(a)} commutes with H because Heisenberg is
/// a sum of SWAPs and SWAP preserves both the active Pauli type and the
/// Z-count c. The 2N operators are linearly independent (disjoint Pauli string
/// support). They give Liouvillian eigenvalues at Re = −2γ, the k = 1 rung of
/// the −2kγ grid of basis-cell rates. The rung
/// is not the slowest non-zero rate of the spectrum: H-mixed eigenmodes can
/// decay slower than 2γ (chain, H = J·Σ(XX+YY+ZZ) at J = γ: the slowest
/// non-zero rate is 0.978γ at N=4 and 0.617γ at N=5).</para>
///
/// <para>Special cases: T_0^{(X)} = 2·S_x and T_0^{(Y)} = 2·S_y (global SU(2)
/// generators); T_{N−1}^{(a)} = Σⱼ σ_a^{(j)} ⊗ Z_{all others} (Jordan-Wigner-type
/// global Pauli string).</para>
///
/// <para>Two Pi2-Foundation anchors (both "2" via <c>a_0</c>):</para>
/// <list type="bullet">
///   <item><b>DegeneracyFactor = 2 = a_0</b>: count multiplier in 2N. Two active
///         Pauli letters (X, Y) per chromatic grade c.</item>
///   <item><b>DecayRateFactor = 2 = a_0</b>: in Re = −2γ. Same anchor as F1's
///         TwoFactor (Π·L·Π⁻¹ = −L − 2σ·I) at the eigenvalue level for the w=1
///         single-site sector.</item>
/// </list>
///
/// <para>Both "2"s come from <see cref="Pi2DyadicLadderClaim.Term"/>(0): the
/// polynomial root d. The total count 2N and the eigenvalue position −2γ share
/// the same Pi2-Foundation anchor; F50 typifies them via two separate properties.</para>
///
/// <para><b>The count does not show the graph, but for the triangle.</b> The 2N sums commute with
/// every SWAP, so they commute with H on every graph, for bonds of any strength. On a
/// connected graph with equal bonds nothing else of XY-weight 1 does
/// (<c>docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md</c>), with one exception, the triangle
/// (N = 3, all three bonds): <c>d_real = 8 = 2N + 2</c>. Its two extra operators are the
/// antisymmetrised words of X, Z, I and of Y, Z, I, two copies of the sign representation
/// of S_3; they commute with the sum of the three bonds and with none of the three.
/// <see cref="TotalDegeneracy"/> returns 2N; the triangle's count is
/// <see cref="K3TripleN3ActualCount"/>. On a connected graph in which some two sites are not
/// joined the bonds need not be equal: it holds 2N + 4(z − 1), z the zero modes of the Laplacian
/// weighted with the strengths, so 2N on every tree and wherever all strengths have one sign.
/// Complete graphs can hold more: four sites with strength 2 on the sides of a square and 1 on its diagonals hold 12
/// instead of 8.</para>
///
/// <para>For 2 ≤ k ≤ N − 2, d_real(k) is topology-dependent
/// (cf. WEIGHT2_KERNEL) above the universal lower bound
/// (k+1)(N−k+1) of the symmetrised Pauli multisets (DEGENERACY_PALINDROME).</para>
///
/// <para><b>Breaks for:</b> anisotropic XXZ (Δ ≠ 1), where a bond is 2·SWAP − 1 +
/// (Δ − 1)·ZZ and the 2N sums do not commute with the ZZ part. And, as an equality, at a
/// finite exceptional set E(N, G) of ratios γ/J: there a diagonal joint-popcount
/// block (p, p) has an eigenvalue exactly −2γ, a real mode mixing XY-weight 0 with
/// weight ≥ 2, and the count exceeds 2N (the lower bound still holds). The
/// converse "real λ = −2γ ⟹ weight-1 commutant" holds off E only. On the chain at
/// N = 2..5 the smallest point of E is 1/Q*_gap(N) (γ/J = 2 at N = 2), and wherever the 2γ regime
/// exists a consequence of the theorem with Theorems A and D of the plane-crossing section: every
/// complex and every defective mode lies on or below the line, so a gap below 2γ is a real mode of
/// a diagonal block, which leaves the half-plane only at a point of E. See
/// <c>PROOF_WEIGHT1_DEGENERACY § The count at exceptional couplings</c> and
/// <c>§ The count as a plane crossing</c>.</para>
///
/// <para>Tier consistency: at least 2N by the SWAP-invariant construction, at most 2N (8 on
/// the triangle) by PROOF_WEIGHT1_UPPER_BOUND, and off E the real modes at −2γ are these
/// operators by the Absorption Theorem (PROOF_WEIGHT1_DEGENERACY), all Tier 1 derived.</para>
///
/// <para>Anchors: <c>docs/ANALYTICAL_FORMULAS.md</c> F50 +
/// <c>docs/proofs/PROOF_WEIGHT1_DEGENERACY.md</c> +
/// <c>docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md</c> +
/// <c>experiments/spectral/WEIGHT2_KERNEL.md</c> (the weights k ≥ 2) +
/// <c>compute/RCPsiSquared.Core/Symmetry/Pi2DyadicLadderClaim.cs</c>.</para></summary>
public sealed class F50WeightOneDegeneracyPi2Inheritance : Claim, IZ2AxisClaim
{

    /// <summary>The F1² / Π²_Z axis (bit_b parity, n_Y + n_Z mod 2). The
    /// canonical Pi²-Inheritance axis. The bit_a-twin (Π²_X / F61 axis) is
    /// currently not typed for this Claim.</summary>
    public Z2Axis Z2Axis => Z2Axis.BitB;

    /// <summary>The typed bit_a-twin sibling, if one exists. Currently null
    /// (no bit_a twin is typed for this Claim; this is an open slot in the
    /// cubic-architecture coverage).</summary>
    public Claim? BitATwin => null;

    // Absorption-Theorem descendant; bit_a twin holds by the Hadamard X↔Z duality (PROOF_BIT_A_TWIN_VIA_HADAMARD.md).
    public BitATwinClassification BitATwinStatus => BitATwinClassification.CoveredByHadamardDuality;
    public Pi2DyadicLadderClaim Ladder { get; }
    /// <summary>The "2" count multiplier in 2N. Live from Pi2DyadicLadder a_0.
    /// Counts the two active Pauli letters X and Y per chromatic grade c.</summary>
    public double DegeneracyFactor => Ladder.Term(0);

    /// <summary>The "2" decay rate factor in Re = −2γ. Live from Pi2DyadicLadder a_0.
    /// Same anchor as F1's TwoFactor at the eigenvalue level.</summary>
    public double DecayRateFactor => Ladder.Term(0);

    /// <summary>The count <c>d_real(Re = −2γ) = 2N</c> on the k = 1 rung of the −2kγ grid, on
    /// every connected graph with equal bonds but the triangle, at every γ/J outside the finite
    /// exceptional set E(N, G); on every graph it is the least count. The triangle has 8:
    /// <see cref="K3TripleN3ActualCount"/>.</summary>
    public int TotalDegeneracy(int N)
    {
        if (N < 2) throw new ArgumentOutOfRangeException(nameof(N), N, "F50 requires N ≥ 2.");
        return (int)(DegeneracyFactor * N);
    }

    /// <summary>The triangle's count (N = 3, all three bonds; ring and complete graph on three
    /// sites at once): 8 = 2N + 2, off E. The two extra operators are the antisymmetrised words
    /// of X, Z, I and of Y, Z, I. Read from the spectrum in
    /// <c>F50NativeEigenvalueCountTests.NativeSpectrum_K3N3_Anomaly_Has8PureRealAtMinusTwoGamma</c>.</summary>
    public const int K3TripleN3ActualCount = 8;

    /// <summary>The eigenvalue real-part position of the F50 conserved operators:
    /// Re = −2γ, the k = 1 rung of the −2kγ grid (not the slowest non-zero rate of
    /// the spectrum, which H-mixed modes can undercut).</summary>
    public double EigenvaluePosition(double gammaZero)
    {
        if (gammaZero < 0) throw new ArgumentOutOfRangeException(nameof(gammaZero), gammaZero, "γ₀ must be ≥ 0.");
        return -DecayRateFactor * gammaZero;
    }

    /// <summary>Number of operators of type T_c^{(a)} per chromatic grade c. Always 2
    /// (one for a=X, one for a=Y).</summary>
    public int OperatorsPerChromaticGrade => (int)DegeneracyFactor;

    /// <summary>The chromatic grades c range over [0, N−1], giving N grades.</summary>
    public int ChromaticGradeCount(int N)
    {
        if (N < 2) throw new ArgumentOutOfRangeException(nameof(N), N, "F50 requires N ≥ 2.");
        return N;
    }

    /// <summary>True iff the coupling is isotropic (anisotropy parameter Δ = 1), the case F50 states.</summary>
    public bool AppliesToIsotropicHeisenberg(double anisotropyDelta)
    {
        return Math.Abs(anisotropyDelta - 1.0) < 1e-12;
    }

    public F50WeightOneDegeneracyPi2Inheritance(Pi2DyadicLadderClaim ladder)
        : base("F50 weight-1 degeneracy: d_real(Re = −2γ) = 2N (SWAP-invariant T_c^{(a)} for a ∈ {X, Y}, c = 0..N−1); both 2's = a_0. On every connected graph with equal isotropic Heisenberg bonds but the triangle (8 = 2N+2), at every γ/J outside a finite exceptional set where (p,p)-block modes exceed it; at least 2N for bonds of any strength; not carried to XXZ Δ≠1",
               Tier.Tier1Derived,
               "docs/ANALYTICAL_FORMULAS.md F50 + " +
               "docs/proofs/PROOF_WEIGHT1_DEGENERACY.md + " +
               "docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md + " +
               "experiments/spectral/WEIGHT2_KERNEL.md + " +
               "compute/RCPsiSquared.Core/Symmetry/Pi2DyadicLadderClaim.cs")
    {
        Ladder = ladder ?? throw new ArgumentNullException(nameof(ladder));
    }

    public override string DisplayName =>
        "F50 weight-1 degeneracy 2N as Pi2-Foundation a_0 inheritance (twice)";

    public override string Summary =>
        $"d_real(Re = −2γ) = 2N: 2 = a_0 (count multiplier and decay rate); SWAP-invariant T_c^{{(a)}} for a ∈ {{X, Y}}, c = 0..N−1, and nothing else of weight 1 commutes with H on a connected graph with equal isotropic Heisenberg bonds, the triangle apart (8 = 2N+2); at every γ/J outside a finite exceptional set ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("F50 closed form",
                summary: "d_real(Re = −2γ) = 2N on every connected graph with equal isotropic Heisenberg bonds but the triangle (8), at every γ/J outside a finite exceptional set E(N, G); SWAP-invariant T_c^{(a)} = Σⱼ σ_a^{(j)} ⊗ Z_S ⊗ I for a ∈ {X, Y}, |S|=c, c=0..N−1");
            yield return InspectableNode.RealScalar("DegeneracyFactor (= a_0 = 2)", DegeneracyFactor);
            yield return InspectableNode.RealScalar("DecayRateFactor (= a_0 = 2)", DecayRateFactor);
            yield return new InspectableNode("two Pi2 anchors share a_0",
                summary: "the same a_0 = 2 appears twice: as count multiplier (2 active Pauli letters X, Y) and as decay rate (Re = −2γ); both inherit from Pi2DyadicLadder.Term(0)");
            yield return new InspectableNode("special cases",
                summary: "T_0^{(X)} = 2·S_x, T_0^{(Y)} = 2·S_y (global SU(2) generators); T_{N−1}^{(a)} = Σⱼ σ_a^{(j)} ⊗ Z_{all others} (Jordan-Wigner-type)");
            yield return new InspectableNode("topology universality",
                summary: "The 2N operators commute with H on every graph, for bonds of any strength. On a connected graph with equal bonds nothing else of weight 1 does, but on the triangle (N = 3, all three bonds; = ring = complete), which has 8 = 2N+2 (PROOF_WEIGHT1_UPPER_BOUND). Unequal bonds can add more on a connected graph: on a complete one even at strengths of one sign, 12 at N = 4 with 2 on the sides of a square and 1 on its diagonals; where some two sites are not joined only at strengths of both signs, and never on a tree. With equal bonds the counts at k = 0, N − 1 and N do not depend on the connected graph either, the triangle's k = 2 apart; for 2 ≤ k ≤ N − 2 the count does (WEIGHT2_KERNEL), above the universal lower bound (k+1)(N−k+1) (DEGENERACY_PALINDROME).");
            yield return new InspectableNode("breaks for anisotropic XXZ",
                summary: "Δ ≠ 1: a bond is 2·SWAP − 1 + (Δ − 1)·ZZ, and the 2N sums do not commute with the ZZ part. " +
                         "With equal bonds the open chain keeps one weight-1 commutant mode per block (p, p+1) and transpose where " +
                         "(1 − Δ²)·U_{|N−1−2p|−1}(Δ) = 0 or p = (N−1)/2, and nothing else of weight 1 (proved; " +
                         "PROOF_WEIGHT1_DEGENERACY, gate XxzWeightOneCommutantGateTests)");
            yield return new InspectableNode("exceeded at exceptional couplings",
                summary: "at a finite set E(N, G) of γ/J (Pauli J, the spin book's J being four times it) a diagonal joint-popcount block (p, p) has an eigenvalue exactly −2γ (a real mode mixing XY-weight 0 with weight ≥ 2) and the count exceeds 2N; real λ = −2γ implies a weight-1 commutant only off E; on the chain min E = 1/Q*_gap(N) at N = 2..5, a consequence of the theorem wherever the 2γ regime exists, every mode slower than 2γ being a real mode of a diagonal block (PROOF_WEIGHT1_DEGENERACY § The count at exceptional couplings and § The count as a plane crossing; typed as ExceptionalCouplingSetClaim, live witness ExceptionalCouplingWitness at inspect --root exceptional)");
            yield return new InspectableNode("the formula at N = 3",
                summary: $"TotalDegeneracy(3) = {TotalDegeneracy(3)}; EigenvaluePosition(γ=0.05) = {EigenvaluePosition(0.05):G6}");
            yield return new InspectableNode("the formula at N = 7",
                summary: $"TotalDegeneracy(7) = {TotalDegeneracy(7)}; EigenvaluePosition(γ=0.05) = {EigenvaluePosition(0.05):G6}");
        }
    }
}
