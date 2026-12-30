using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Pauli;

namespace RCPsiSquared.Diagnostics.F87;

/// <summary>F89 ↔ F87 bridge: F87 classifies F89's bond Hamiltonian
/// H_B = J·Σ_{(p,q)∈B}(X_pX_q + Y_pY_q) as <see cref="TrichotomyClass.Truly"/>, so its whole
/// spectrum pairs λ with −λ − 2σ. F89's AT-lock, Re(λ_n) = −2γ₀ on the overlap-subspace F_a
/// modes, stands beside that and does not rest on the class.
///
/// <para>What gives which:</para>
/// <list type="number">
///   <item>F89's per-bond term is the canonical XX+YY Pauli pair — the first
///   <see cref="F87CanonicalWitness"/> in <see cref="F87CanonicalWitness.StandardSet"/>,
///   expected and verified <see cref="TrichotomyClass.Truly"/>.</item>
///   <item>F87-Truly is the operator equation <c>Π·L·Π⁻¹ + L + 2σ·I = 0</c>
///   holding bit-exactly on the full Liouvillian (<see cref="PauliPairTrichotomy"/>
///   palindrome residual M = 0). It pairs every λ with −λ − 2σ across the entire spectrum.</item>
///   <item>The Absorption Theorem, <c>Re(λ) = −2γ₀·⟨n_XY⟩</c> for every Liouvillian eigenmode
///   under Z-dephasing γ_l = γ₀ on every site, holds for every Hermitian H, whatever its class (cf.
///   <see cref="Core.Symmetry.AbsorptionTheoremClaim.HammingComplementCellCostSum"/>).</item>
///   <item>F89's F_a modes live in the overlap subspace of the (SE, DE) sub-block —
///   coherences |i⟩⟨{j, l_pair}| where the SE index i coincides with one DE index.
///   These coherences have Hamming distance <c>n_diff = 1</c> in the computational
///   basis (one site differs in the bit pattern), and the XX+YY hopping has eigenmodes that
///   stay among them. By point 3, Re(λ_n) = −2γ₀·1 = −2γ₀ exactly: the F89 AT-lock as
///   documented in <see cref="Core.Symmetry.F89PathKAtLockMechanismClaim"/>.</item>
/// </list>
///
/// <para><b>The class does not decide the lock.</b> The soft XY+YX is XX+YY in another frame: the
/// half-turn that exchanges X and Y and turns Z, on every second site, carries one into the other
/// on every chain and leaves the light as it is, so the lock is the same. The truly XX+YY+ZZ has
/// fewer modes at Re(λ) = −2γ₀, on the N = 4 chain 20 against the 32 of the other two (gated in
/// <c>F89F87TrulyInheritanceTests</c>): the ZZ term, diagonal, keeps the overlap subspace
/// but mixes the F_a modes with the rest of it, which the hopping carries out, and the
/// pairing of the spectrum does not hold them.</para>
///
/// <para>Anchors:
/// <c>docs/ANALYTICAL_FORMULAS.md</c> F87 entry,
/// <c>docs/proofs/PROOF_F89_PATH_D_CLOSED_FORM.md</c> § "AT-lock",
/// <see cref="F87CanonicalWitness"/> XX+YY witness (Truly),
/// <see cref="Core.Symmetry.F89PathKAtLockMechanismClaim"/> (AT-lock typed claim),
/// <see cref="Core.Symmetry.AbsorptionTheoremClaim"/>.</para></summary>
public sealed class F89F87TrulyInheritance : Claim
{
    /// <summary>The two-bond Pauli-pair specification matching the F89 Hamiltonian
    /// H_b = J·(X_pX_q + Y_pY_q) per bond. Stable across N and across the bond
    /// graph B (orbit-closure invariance).</summary>
    public static readonly IReadOnlyList<PauliPairBondTerm> F89BondTerms = new[]
    {
        new PauliPairBondTerm(PauliLetter.X, PauliLetter.X),
        new PauliPairBondTerm(PauliLetter.Y, PauliLetter.Y),
    };

    // Parent-edge markers for Schicht-1 wiring.
    private readonly F87TrichotomyClassification _trichotomy;

    /// <summary>Classify the F89 bond Hamiltonian via F87 on a given chain. Returns
    /// <see cref="TrichotomyClass.Truly"/> for every well-formed N ≥ 2 and uniform γ;
    /// deviation from Truly would indicate
    /// either a chain configuration that breaks F87's classifier or a code regression.</summary>
    public static TrichotomyClass ClassifyF89Hamiltonian(ChainSystem chain) =>
        PauliPairTrichotomy.Classify(chain, F89BondTerms);

    public F89F87TrulyInheritance(F87TrichotomyClassification trichotomy)
        : base("F89 ↔ F87 bridge: F89 bond Hamiltonian H_b = J·(XX+YY) is F87-Truly (Π·L·Π⁻¹ + L + 2σ·I = 0), so its spectrum pairs λ with −λ − 2σ; the AT-lock Re(λ_n) = −2γ₀ on F_a modes is the Absorption Theorem at n_diff=1, which holds for every Hermitian H",
               Tier.Tier1Derived,
               "docs/ANALYTICAL_FORMULAS.md F87 + F89 + docs/proofs/PROOF_F89_PATH_D_CLOSED_FORM.md")
    {
        _trichotomy = trichotomy ?? throw new ArgumentNullException(nameof(trichotomy));
    }

    public override string DisplayName => "F89 bond Hamiltonian is F87-Truly (bridge)";

    public override string Summary =>
        $"F89 H_b = J·(XX+YY) classifies as F87-Truly, so its spectrum pairs λ with −λ − 2σ; the AT-lock " +
        $"Re(λ_n) = −2γ₀ on F_a modes is the Absorption Theorem at n_diff=1, whatever the class ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("F89 bond term",
                summary: "H_b = J·(X_pX_q + Y_pY_q) per bond (p, q) ∈ B");
            yield return new InspectableNode("F87 classification",
                summary: "TrichotomyClass.Truly (palindrome residual M = 0 bit-exactly; F87CanonicalWitness 'XX+YY' anchor)");
            yield return new InspectableNode("What the class gives",
                summary: "F87-Truly ⇒ Π·L·Π⁻¹ + L + 2σ·I = 0 bit-exact ⇒ every λ pairs with −λ − 2σ");
            yield return new InspectableNode("What gives the lock",
                summary: "Absorption Theorem, every Hermitian H: Re(λ) = −2γ₀·⟨n_XY⟩; the hopping has eigenmodes that stay where one site differs ⇒ F_a modes have Re(λ_n) = −2γ₀");
            yield return new InspectableNode("AT-lock formula",
                summary: "λ_n = −2γ₀ + i·J·y_n with y_n = 4·cos(πn/(N_block+1)); typed in F89PathKAtLockMechanismClaim");
            yield return new InspectableNode("The class does not decide the lock",
                summary: "N = 4 chain, modes at Re(λ) = −2γ₀: 32 for XX+YY (truly) and for XY+YX (soft, the same operator in a turned frame), 20 for XX+YY+ZZ (truly)");
        }
    }
}
