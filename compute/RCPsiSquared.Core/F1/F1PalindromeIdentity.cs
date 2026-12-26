using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.F1;

/// <summary>F1 (Tier 1, proven): the Liouvillian palindrome identity.
///
/// <code>
///     Π · L · Π⁻¹  =  −L − 2Σγ · I
/// </code>
///
/// Equivalently, the per-Pauli-string residual <c>M = Π·L·Π⁻¹ + L + 2Σγ·I</c> vanishes
/// identically for every Heisenberg/XY/Ising/XXZ Hamiltonian under local Z-dephasing, uniform
/// or site-dependent.
/// Every Liouvillian eigenvalue λ pairs with −λ − 2Σγ; every decay rate d pairs with
/// 2Σγ − d.
///
/// <para>Verified analytically (<c>docs/proofs/MIRROR_SYMMETRY_PROOF.md</c>) and replaces
/// the brute-force palindrome verification at N=8 (all 65,536 eigenvalues paired, zero
/// exceptions on every topology tested at that size: chain, star, ring, and K₄ plus a
/// disjoint 4-chain (disconnected, 9 bonds, run at γ=0.5); the binary tree is covered at
/// N=4 and N=5).</para>
///
/// <para>Validity: Heisenberg, XY, Ising, XXZ Hamiltonians on any graph, bond terms, PLUS any
/// TRANSVERSE on-site field (any direction in the XY plane against Z-dephasing), so the identity
/// covers strictly more than the bond-only statement. The field's DIRECTION must be the same
/// on every site OF A CONNECTED COMPONENT (F138 clause 2 is per component, so two components may
/// carry different directions; magnitudes are free); let it vary within one, and the palindrome
/// itself goes, 4/64 at N=3. Under this fixed Π an X-field reads
/// residual 0 and a Y-field reads 2·max|h|, but that is a gauge artifact: R_z(π/2) per site maps
/// one to the other and is a symmetry of the dephasing, the two Liouvillians are unitarily
/// equivalent with identical spectra, and the correspondingly rotated Π satisfies the identity
/// exactly. The residual under a fixed Π grades the ANGLE to that mirror's preferred axis. A
/// LONGITUDINAL h·ΣZ_i field is the genuine exception and breaks both the identity and the
/// pairing. Local Z-dephasing,
/// uniform or site-dependent; any N. Under Z dephasing with correlated site fields and a real H
/// commuting with X^⊗N (Π_Z(ρ) = ρᵀ·X^⊗N being this claim's Π; a Y-directed field lies outside this fixed Π but inside the rotated one above,
/// R_z(π/2) commuting with every Z_k), the identity
/// becomes Π_Z·L·Π_Z⁻¹ = −L − {Σc†c, ·}, Σc†c the jumps' decay operator (<c>CorrelatedZDephasingPriceClaim</c>,
/// <c>experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md</c>). Mixed dephasing axes across sites also stay palindromic
/// as long as at most two distinct axes appear in any one connected component of the graph.
/// Two Π families exist (P1, P4). The DM bond is palindromic too, but
/// under a site-alternating Π, not this uniform one, so it is NOT in this claim's validity
/// set (see <c>experiments/mirror/NON_HEISENBERG_PALINDROME.md</c>). Breaks for depolarizing
/// noise: with the standard convention (total rate γ per site = γ/3 per axis) the residual
/// is (2/3)Σγ, linear in γ and N, measured as the max entry of M IN THE PAULI-STRING BASIS
/// (a max entry is not a norm; the same operator reads (2/9)Σγ in the computational basis,
/// so the basis is part of the constant). Reading depolarizing as rate γ on each of the
/// three axes gives 6Σγ instead. As a function of the per-axis scale s the max residual is
/// piecewise, |−8Nγs + 2Nγ| for s ≥ 1/3 and |−4Nγs + 2Nγ| below; the registered constant sits
/// exactly on the crossing at s = 1/3, so do not extrapolate the first branch downward. Either way the palindrome fails outright, it does not
/// degrade gracefully: the eigenvalue pairing is 0/64 at N=3 in both conventions.</para>
/// </summary>
public sealed class F1PalindromeIdentity : Claim
{
    public F1PalindromeIdentity()
        : base("F1 Liouvillian palindrome: Π·L·Π⁻¹ = −L − 2Σγ·I",
               Tier.Tier1Derived,
               "docs/ANALYTICAL_FORMULAS.md F1 + docs/proofs/MIRROR_SYMMETRY_PROOF.md")
    { }

    public override string DisplayName => "F1: Π·L·Π⁻¹ = −L − 2Σγ·I (Liouvillian palindrome)";

    public override string Summary =>
        "every Liouvillian eigenvalue λ pairs with −λ − 2Σγ; every decay rate d pairs with 2Σγ − d";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("residual",
                summary: "M = Π·L·Π⁻¹ + L + 2Σγ·I vanishes identically for valid (H, D) classes");
            yield return new InspectableNode("Π operator",
                summary: "RCPsiSquared.Core.Symmetry.PiOperator: unitary order-4, signed permutation in Pauli basis");
            yield return new InspectableNode("validity",
                summary: "Heisenberg/XY/Ising/XXZ on any graph, bond terms plus a transverse on-site field directed uniformly WITHIN EACH CONNECTED COMPONENT (F138 clause 2 is per component; two components may differ, magnitudes are free); local Z-dephasing, uniform or site-dependent");
            yield return new InspectableNode("breaks for",
                summary: "Z dephasing with correlated site fields (a real symmetric Kossakowski matrix over the Z_k with nonzero off-diagonal entries), where for a real X^⊗N-even H this claim's Π (Π_Z(ρ) = ρᵀ·X^⊗N) gives Π L Π⁻¹ = −L − {K, ·}, K = Σ a_kl Z_l Z_k (Σc†c for a ⪰ 0), and no single centre serves the spectrum once the covariances of a positive semidefinite matrix sum to a positive number, for an H keeping the all-0 and all-1 states as eigenstates, none for such a matrix and a popcount-conserving X^⊗N-even H wherever Σc†c takes one value above tr a on some popcount (a far-end mode decaying faster than 2·tr a, which, for one covariance shared by every pair, holds at every allowed κ ≠ 0 and every N), none for such a matrix with a covariance and any H at weak enough coupling, and, for such a matrix with a covariance and a traceless X^⊗N-even H, none either wherever Σ_{k≠l} a_kl·Tr(H²Z_kZ_l) ≤ 0, whatever the sign of the sum (the third moment of the spectrum about −tr a, ruling out the pairing of the complex eigenvalues) (CorrelatedZDephasingPriceClaim); depolarizing noise (γ/3 per axis) → max residual (2/3)Σγ in the Pauli basis, linear in γ and N; an on-site field failing either half of F138's clause 2 (not on a single common axis within the component, or on one not orthogonal to every dephasing axis in play) ON THE FULL THREE-LETTER BOND AT THE ONE MAGNITUDE TUPLE SWEPT -- drop a bond letter, or let two sites the GRAPH CAN EXCHANGE carry the same field magnitude, and clause-2 violations exist whose spectrum pairs anyway (which two sites decides it: on the 3-path the two ends do it and an end with the middle does not), so this half fails outside that scope; where the converse holds exactly is PROOF_PALINDROME_COMPLEMENT_CONNECTION's (Theorems 1, 3 and 5) and, under Heisenberg bonds with letter fields on up to four connected sites, one of them dephased and not blind in F157's sense, PROOF_ONE_DEPHASED_SEAT_FOUR_SITES's; on the N = 3 triangle with one dephased site and letter fields PROOF_ONE_DEPHASED_SEAT's locus says exactly where it fails. Note the genre: F138's sweep decides the SPECTRUM (the char-poly identity, multiplicities included), while this claim is the OPERATOR identity, which also sees the Jordan structure. A row where the spectrum pairs anyway falsifies the spectral converse and says nothing about whether Π conjugates L there; T1 alongside CO-AXIAL dephasing (transverse dephasing composes with T1 exactly) or T1 with any on-site field");
            yield return new InspectableNode("verification",
                summary: "replaces brute-force palindrome scan at N=8 (all 65,536 eigenvalues paired, zero exceptions; chain, star, ring, K₄ plus disjoint 4-chain)");
        }
    }
}
