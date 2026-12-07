using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>F50 closed form (≥2N lower bound Tier 1 proven; the =2N equality Tier 2
/// verified N=2..7, with the K_3 N=3 exception at 2N+2, at every γ/J outside a
/// finite exceptional set E(N, G), see Breaks for):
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
/// operators under isotropic Heisenberg + uniform Z-dephasing. There are
/// exactly 2N such operators: 2 active Pauli types (X, Y) times N chromatic
/// grades (c = 0..N−1). Each T_c^{(a)} commutes with H because Heisenberg is
/// a sum of SWAPs and SWAP preserves both the active Pauli type and the
/// Z-count c. The 2N operators are linearly independent (disjoint Pauli string
/// support). They give Liouvillian eigenvalues at Re = −2γ, the k = 1 rung of
/// the −2kγ grid of basis-cell rates (bit-exact verification N=2..7). The rung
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
/// <para><b>Topology universality (with K_3 N=3 caveat, 2026-05-17):</b> F50
/// holds, off E, for the chain at all tested N (= 2..7), for ring/star/complete at
/// N ≥ 4, and for graphs containing triangles inside larger structure (paw at
/// N=4, bowtie + book at N=5). The single empirically-known anomaly is
/// <b>N = 3 K_3 (= ring = triangle = complete on 3 vertices)</b>: this case
/// gives <c>d_real = 8 = 2N + 2</c> instead of <c>2N = 6</c>. The 2 extras
/// are weight-1 operators in the standard 2-dim irrep of S_3 = Aut(K_3)
/// acting on the c=1 sector; they commute with H_K_3 because the three bond
/// commutators cancel pairwise but do NOT commute with any individual bond.
/// The proof's Step 5 derivation has a matrix-commutator vs conjugation-
/// action gap that explains the missed K_3 case; see
/// <c>PROOF_WEIGHT1_DEGENERACY § Appendix (2026-05-17)</c> for the
/// structural reading and the topology sweep that established the anomaly is
/// K_3-specific. <see cref="TotalDegeneracy"/> still returns the 2N lower
/// bound (always correct, rigorously proven); the K_3 N=3 actual count is
/// exposed via <see cref="K3TripleN3ActualCount"/>.</para>
///
/// <para>For k ≥ 2, d_real(k) becomes topology-dependent
/// (chain smallest, complete largest; cf. WEIGHT2_KERNEL) above the universal lower bound
/// (k+1)(N−k+1) of the symmetrised Pauli multisets (DEGENERACY_PALINDROME).</para>
///
/// <para><b>Breaks for:</b> anisotropic XXZ (Δ ≠ 1), where the ZZ term mixes
/// X/Y types and the SWAP-invariance argument fails. And, as an equality, at a
/// finite exceptional set E(N, G) of ratios γ/J: there a diagonal joint-popcount
/// block (p, p) has an eigenvalue exactly −2γ, a real mode mixing XY-weight 0 with
/// weight ≥ 2, and the count exceeds 2N (the lower bound still holds). The
/// converse "real λ = −2γ ⟹ weight-1 commutant" holds off E only. On the chain at
/// N = 2..5 the smallest point of E is 1/Q*_gap(N) (γ/J = 2 at N = 2), and wherever the 2γ regime
/// exists a consequence of the theorem with Theorems A and C of the plane-crossing section: every
/// complex and every defective mode lies on or below the line, so a gap below 2γ is a real mode of
/// a diagonal block, which leaves the half-plane only at a point of E. See
/// <c>PROOF_WEIGHT1_DEGENERACY § The count at exceptional couplings</c> and
/// <c>§ The count as a plane crossing</c>.</para>
///
/// <para>Tier consistency: lower bound (≥ 2N) Tier 1 derived via SWAP
/// invariance constructing 2N kernel vectors. Upper bound (≤ 2N) was claimed
/// Tier 1 derived via triangle inequality, but the 2026-05-17 review found a
/// derivation gap (matrix-commutator vs conjugation-action confusion in
/// Step 5). The upper bound is now Tier 2 verified empirically for chain
/// N=2..7 and for most other connected graphs at N ≥ 4; the empirical
/// exception is K_3 N=3 (count = 2N+2 = 8). See PROOF_WEIGHT1_DEGENERACY
/// § Appendix (2026-05-17).</para>
///
/// <para>Anchors: <c>docs/ANALYTICAL_FORMULAS.md</c> F50 +
/// <c>docs/proofs/PROOF_WEIGHT1_DEGENERACY.md</c> (incl. § Appendix 2026-05-17:
/// K_3 N=3 anomaly + Step-5 derivation gap + Trivial/Sign/Standard weight-1
/// irrep table) + <c>experiments/spectral/WEIGHT2_KERNEL.md</c> (Apr 2026; k≥2
/// topology dependence + the Trivial/Alternating/Mixed S_N-irrep table
/// format that today's weight-1 K_3 finding extends) +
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

    /// <summary>Total degeneracy count <c>d_real(Re = −2γ) = 2N</c> on the k = 1
    /// rung of the −2kγ grid. The 2N value is the F50 lower bound (always
    /// correct, rigorously proven). For chain at all tested N + most connected
    /// graphs at N ≥ 4 it is also the actual count (equality holds) at every γ/J
    /// outside the finite exceptional set E(N, G). The one
    /// known empirical exception is N=3 K_3 (= ring = triangle = complete on
    /// 3 vertices), which actually gives 2N+2 = 8; see
    /// <see cref="K3TripleN3ActualCount"/>.</summary>
    public int TotalDegeneracy(int N)
    {
        if (N < 2) throw new ArgumentOutOfRangeException(nameof(N), N, "F50 requires N ≥ 2.");
        return (int)(DegeneracyFactor * N);
    }

    /// <summary>The empirically-observed actual count of pure-real Liouvillian
    /// eigenvalues at Re = −2γ for the K_3 N=3 graph (= ring = triangle =
    /// complete on 3 vertices). Returns 8 = 2N + 2, exceeding the F50 lower
    /// bound by 2. The 2 extras are weight-1 operators in the standard 2-dim
    /// irrep of S_3 = Aut(K_3); they exist only on K_3 (any external bond
    /// breaks the S_3 symmetry and restores the count to 2N, off E). See
    /// <c>F50NativeEigenvalueCountTests.NativeSpectrum_K3N3_Anomaly_Has8PureRealAtMinusTwoGamma</c>
    /// for the native verification.</summary>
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

    /// <summary>True iff the topology universality applies. F50 holds on every tested
    /// connected graph (off its finite exceptional set E, K_3 at N = 3 aside) with
    /// isotropic Heisenberg + uniform Z-dephasing
    /// (anisotropy parameter Δ = 1). False for anisotropic XXZ (Δ ≠ 1).</summary>
    public bool AppliesToIsotropicHeisenberg(double anisotropyDelta)
    {
        return Math.Abs(anisotropyDelta - 1.0) < 1e-12;
    }

    public F50WeightOneDegeneracyPi2Inheritance(Pi2DyadicLadderClaim ladder)
        : base("F50 weight-1 degeneracy: d_real(Re = −2γ) = 2N (SWAP-invariant T_c^{(a)} for a ∈ {X, Y}, c = 0..N−1); both 2's = a_0. Lower bound ≥2N rigorous (Tier1Derived); at every γ/J outside a finite exceptional set where (p,p)-block modes exceed it, the =2N equality holds for the chain (all N) and connected graphs at N≥4 (upper bound Tier2-verified, Step-5 gap), with the documented K_3 N=3 exception (=2N+2). Isotropic Heisenberg only (breaks for XXZ Δ≠1)",
               Tier.Tier1Derived,
               "docs/ANALYTICAL_FORMULAS.md F50 + " +
               "docs/proofs/PROOF_WEIGHT1_DEGENERACY.md + " +
               "experiments/spectral/WEIGHT2_KERNEL.md + " +
               "compute/RCPsiSquared.Core/Symmetry/Pi2DyadicLadderClaim.cs")
    {
        Ladder = ladder ?? throw new ArgumentNullException(nameof(ladder));
    }

    public override string DisplayName =>
        "F50 weight-1 degeneracy 2N as Pi2-Foundation a_0 inheritance (twice)";

    public override string Summary =>
        $"d_real(Re = −2γ) = 2N: 2 = a_0 (count multiplier and decay rate); SWAP-invariant T_c^{{(a)}} for a ∈ {{X, Y}}, c = 0..N−1. The ≥2N lower bound is topology-universal for isotropic Heisenberg; the =2N equality is Tier-2 verified, chain at all N and other connected graphs at N≥4, with the K_3 N=3 exception (=2N+2), at every γ/J outside a finite exceptional set ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("F50 closed form",
                summary: "d_real(Re = −2γ) = 2N exactly at every γ/J outside a finite exceptional set E(N, G); verified bit-exact N=2..7; SWAP-invariant T_c^{(a)} = Σⱼ σ_a^{(j)} ⊗ Z_S ⊗ I for a ∈ {X, Y}, |S|=c, c=0..N−1");
            yield return InspectableNode.RealScalar("DegeneracyFactor (= a_0 = 2)", DegeneracyFactor);
            yield return InspectableNode.RealScalar("DecayRateFactor (= a_0 = 2)", DecayRateFactor);
            yield return new InspectableNode("two Pi2 anchors share a_0",
                summary: "the same a_0 = 2 appears twice: as count multiplier (2 active Pauli letters X, Y) and as decay rate (Re = −2γ); both inherit from Pi2DyadicLadder.Term(0)");
            yield return new InspectableNode("special cases",
                summary: "T_0^{(X)} = 2·S_x, T_0^{(Y)} = 2·S_y (global SU(2) generators); T_{N−1}^{(a)} = Σⱼ σ_a^{(j)} ⊗ Z_{all others} (Jordan-Wigner-type)");
            yield return new InspectableNode("topology universality",
                summary: "The ≥2N lower bound holds for any connected graph with isotropic Heisenberg + uniform Z-dephasing. The =2N equality holds, off the finite exceptional set E(N, G) of γ/J, for the chain at all N and for ring/star/complete/tree at N ≥ 4 (upper bound Tier2-verified), with the documented K_3 exception at N = 3, where the triangle (= ring = complete on 3 vertices) gives d_real = 8 = 2N+2. Unique to k=0 and k=1 sectors. For k ≥ 2 the count becomes topology-dependent (chain smallest, complete largest; WEIGHT2_KERNEL) above the universal lower bound (k+1)(N−k+1) (DEGENERACY_PALINDROME).");
            yield return new InspectableNode("breaks for anisotropic XXZ",
                summary: "Δ ≠ 1: the ZZ term mixes X/Y types, breaking the SWAP-invariance argument; F50 closure fails. " +
                         "The open chain keeps a weight-1 commutant mode per block (p, p+1) and transpose where " +
                         "(1 − Δ²)·U_{|N−1−2p|−1}(Δ) = 0 or p = (N−1)/2 (derived; that there are no others is read to N = 8): " +
                         "the middle block alone for Δ = cos θ with θ irrational in π and for |Δ| > 1 " +
                         "(PROOF_WEIGHT1_DEGENERACY, gate XxzWeightOneCommutantGateTests)");
            yield return new InspectableNode("exceeded at exceptional couplings",
                summary: "at a finite set E(N, G) of γ/J (Pauli J, the spin book's J being four times it) a diagonal joint-popcount block (p, p) has an eigenvalue exactly −2γ (a real mode mixing XY-weight 0 with weight ≥ 2) and the count exceeds 2N; real λ = −2γ implies a weight-1 commutant only off E; on the chain min E = 1/Q*_gap(N) at N = 2..5, a consequence of the theorem wherever the 2γ regime exists, every mode slower than 2γ being a real mode of a diagonal block (PROOF_WEIGHT1_DEGENERACY § The count at exceptional couplings and § The count as a plane crossing; typed as ExceptionalCouplingSetClaim, live witness ExceptionalCouplingWitness at inspect --root exceptional)");
            yield return new InspectableNode("N=3 verified",
                summary: $"TotalDegeneracy(3) = {TotalDegeneracy(3)}; EigenvaluePosition(γ=0.05) = {EigenvaluePosition(0.05):G6}");
            yield return new InspectableNode("N=7 verified",
                summary: $"TotalDegeneracy(7) = {TotalDegeneracy(7)}; EigenvaluePosition(γ=0.05) = {EigenvaluePosition(0.05):G6}");
        }
    }
}
