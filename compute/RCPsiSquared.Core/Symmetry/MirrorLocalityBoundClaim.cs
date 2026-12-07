using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>The mirror's locality bound (experiments/mirror/THE_CUBE_SITE_BY_SITE.md, finding 1, the Z corner;
/// 2026-10-30). For a Lindbladian L = −i[H, ·] + Σ_l D_l with on every site a thermal bath (cooling σ⁻ at γ↓_l,
/// heating σ⁺ at γ↑_l) and an H commuting with Z⊗N, the string Z⊗N, the letter cube's vertex at (0, N, N) and the
/// deepest string under the baths, is an eigenvector of L at −c, c = Σ_l (γ↓_l + γ↑_l). Any element E with
/// E·L·E⁻¹ = −L − c carries the −c mode onto the 0 mode, so E(Z⊗N) ∝ ρ_ss when the steady state is unique; and a
/// map of operator Schmidt rank r across a cut turns a product across that cut into an operator of rank at most r.
/// Hence, across every cut,
///
/// <para>Schmidt-rank(E) ≥ Schmidt-rank(ρ_ss).</para>
///
/// <para>For a number-conserving H at one cooling-to-heating ratio on every site the steady state is the Gibbs product and the bound is 1, which the site-local M_β of
/// KMS Question 4 attains within its scope (XXZ bonds with axial DM, no fields, a finite nonzero ratio). For XXZ
/// bonds (two-body hopping) whose cooling-to-heating ratio differs across a hopping bond the steady state is no
/// product over the sites, exactly: a product steady state would be diagonal site by site by U(1) covariance, the
/// dissipator keeps it diagonal and the hopping takes it off the diagonal, so each factor is the site's own thermal
/// state, and the hopping commutes with that product only at equal ratios. So no invertible product map over the
/// sites, sandwich or not, is an element of the shape −L − c there: finding 1's site-local NONE on a second route.
/// Across a single cut the bound is the steady state's rank across that cut, witnessed full on the chains computed
/// (including a cut crossing only an equal-ratio bond, (3, 3, 2) at N = 3) and not derived. Existence of some element is free wherever a
/// reflection carries the pairing, as S_XY does for XXZ bonds without fields at any rates, by <see cref="PalindromeTwoEndCountClaim"/>
/// §(f8)'s similarity argument (L real in the Pauli basis, every matrix similar to its transpose); where the
/// spectrum pairs and no reflection is known, existence stays open where L has Jordan blocks (where L is
/// diagonalizable, a spectrum that pairs with multiplicities already gives one; under cooling alone (no heating, so no gradient), a triangle of XY bonds cooled at unequal rates, with a flux π/2 and fields, has points where none exists, THE_PALINDROME_WITHOUT_A_CARRIER, numerical). What the bound measures is how far from a product
/// an element must sit. Where S_XY (F137) reflects, each element defines a similarity Γ = E·S_XY⁻¹·T of L onto its
/// transpose, Lᵀ = Γ⁻¹LΓ (T the transpose in the computational basis), with Γ(I) ∝ ρ_ss; for M_β it is
/// the thermal weight Γ_β, up to (−1)^N. At the one rate point γ↓ = (3, 2), γ↑ = (1, 1), J = 1 on two sites, without
/// ZZ, no weight by ρ_ss is one (from the left or the right, exact; split symmetrically, numerical); for a map that keeps the
/// coherence order d = n_ket − n_bra the Schmidt rank is the sum of block ranks by the order shift δ of a factor on the
/// first site, the bound reads 2 + 1 + 1, and rank 4 is excluded exactly (Gröbner over ℚ(i)) for the elements that keep d, without ZZ
/// and with ZZ at Δ = 1, and for those that reverse d, without ZZ; with ZZ none reverses d (L on the order-1 sector
/// shares no eigenvalue with its conjugate); rank 5 is reached numerically by one that keeps d, without
/// ZZ (block ranks 0, 1, 3, 1, 0, held to 80 digits). Why five is not known in words; where rank 4 is refused is:
/// the equations decouple by d, and the rank-4 shape is admitted by the sector d = 0 alone, by d ≥ 0 alone and by
/// d ≤ 0 alone, refused by d ∈ {0, +1, −1}, the one-lit sectors together with d = 0, in both classes without ZZ and for
/// the elements keeping d with ZZ at Δ = 1 (the plane k_Z = 1, one site lit, read as σ⁺ or σ⁻; d is dual to the lit
/// site's choice between X and Y); the refusals are proofs (replayed units), the admissions of d = 0 and d ≥ 0 exact
/// through the stage-A route over ℚ(i), that of d ≤ 0 the witness's evidence at two primes; the classical two-bit chain with the same baths and the hop as a symmetric rate has a transposer of Schmidt
/// rank 2, its steady state's rank, so classically the cycle forces nothing beyond the state. The exclusion,
/// the localisation and the no-reversal reason are live in the witness <c>ThermalElementLeastRankWitness</c>
/// (Diagnostics, <c>inspect --root leastrank</c>: for the exclusion and the localisation's refusals each chart's
/// Gröbner run over GF(p) replayed exactly over ℚ(i) to a nonzero constant); the rank-5 point and the reading stay in simulations/kms_element_least_rank.py, which is also
/// the exclusion's second route (sympy's Gröbner over ℚ(i)), and the localisation's second route with the classical
/// shadow is simulations/mirror/kms_element_why_five_localised.py. The tier is the bound's; the two-site least rank is an exact
/// exclusion and a numerical point.</para>
///
/// <para>Parents: <see cref="PalindromeTwoEndCountClaim"/> (the existence by similarity the bound presupposes)
/// and <see cref="F84ThermalAmplitudeDampingPi2Inheritance"/> (the thermal channel σ⁻/σ⁺ at unequal rates as a
/// typed object; the heights the Z corner adds up are read off that channel here, F84 types its I → Z arrow). Live:
/// the witness <c>MirrorLocalityBoundWitness</c> (Diagnostics), <c>inspect --root locality</c>, which builds the
/// integer generator in the Pauli-string basis, recovers the steady state exactly over ℚ and reads its Schmidt
/// rank as an exact rank, no eigensolver.</para></summary>
public sealed class MirrorLocalityBoundClaim : Claim
{
    public PalindromeTwoEndCountClaim TwoEndCount { get; }
    public F84ThermalAmplitudeDampingPi2Inheritance ThermalChannel { get; }

    public MirrorLocalityBoundClaim(PalindromeTwoEndCountClaim twoEndCount, F84ThermalAmplitudeDampingPi2Inheritance thermalChannel)
        : base("The mirror's locality bound: under thermal baths on every site and an H commuting with Z^N, Z^N is an " +
               "eigenvector of L at -c, every element E with E L E^-1 = -L - c maps it onto the unique steady state's " +
               "line, so the operator Schmidt rank of E across any cut is at least that of rho_ss; at one ratio on every site " +
               "and for a number-conserving H rho_ss is a product (bound 1, attained by M_beta within its scope), across a temperature gradient along a " +
               "hopping bond of XXZ bonds it is no product over the sites, so no invertible product map over the sites is an " +
               "element there",
               Tier.Tier1Derived,
               "experiments/mirror/THE_CUBE_SITE_BY_SITE.md")
    {
        TwoEndCount = twoEndCount ?? throw new ArgumentNullException(nameof(twoEndCount));
        ThermalChannel = thermalChannel ?? throw new ArgumentNullException(nameof(thermalChannel));
    }

    public override string DisplayName =>
        "The mirror's locality bound (Schmidt-rank(E) ≥ Schmidt-rank(ρ_ss), the Z corner Z⊗N)";

    public override string Summary =>
        "Z⊗N sits at −c = −Σ(γ↓ + γ↑) for every H commuting with Z⊗N; an element of the shape −L − c carries it onto " +
        "the steady state's line; so the element is at least as far from a product (operator Schmidt rank) as the bath's state across every cut. One " +
        "ratio on every site, number-conserving H: a product, bound 1. A gradient along a hopping bond (XXZ): no product over the sites, no site-local " +
        $"element ({Tier.Label()}; the two-site least rank is a child node)";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode(
                "the three steps",
                "1. L(Z⊗N) = −c·Z⊗N (heights add, [H, Z⊗N] = 0). 2. E L = (−L − c) E sends an eigenvector at λ to one at " +
                "−λ − c, so E(Z⊗N) ∈ ker L = span(ρ_ss). 3. E = Σ_{k≤r} A_k ⊗ B_k across a cut gives rank(E(P ⊗ Q)) ≤ r.");
            yield return new InspectableNode(
                "where the bound bites",
                "A product steady state is diagonal site by site (U(1) covariance), hence ⊗ of the one-site thermal states, " +
                "and the hopping commutes with it only at equal ratios: a gradient along a hop leaves no product over the " +
                "sites, so no invertible product map over the sites is an element. Exact ranks at the witness: N=2 (3,2 | 1,1) " +
                "rank 4 of 4; N=3 (3,2,1 | 1,1,1, Δ=1) rank 4 across both cuts, (3,3,2 | 1,1,1) rank 4 across the cut crossing " +
                "only the equal-ratio bond; N=4 (6,5,4,3 | 2,2,2,2) rank 16 of 16 at the middle; across single cuts witnessed, not derived.");
            yield return new InspectableNode(
                "the least rank at two sites",
                "One rate point, γ↓ = (3, 2), γ↑ = (1, 1), J = 1: maps keeping the coherence order d = n_ket − n_bra split " +
                "their Schmidt rank into block ranks by the order shift δ of the first site (blocks 1, 4, 6, 4, 1); ρ_ss splits " +
                "1 + 2 + 1. Rank 4 (R_±2 = 0, rank R_±1 = 1, rank R_0 = 2) has no invertible solution: Gröbner over ℚ(i), " +
                "every chart over the two scalings that are symmetries, for elements keeping d (without ZZ and with ZZ at Δ = 1) and " +
                "reversing d (without ZZ); with ZZ none reverses d, L on the order-1 sector sharing no eigenvalue with its conjugate. Rank 5 reached numerically, without ZZ, by an element keeping d, block ranks 0, 1, 3, " +
                "1, 0, its tails following the digits kept (20, 40, 80); there R_0 has the rank 3 of its population block. " +
                "Where rank 4 is refused: the equations decouple by d; the rank-4 shape is admitted on d = 0 alone, on d ≥ 0 alone and on d ≤ 0 alone " +
                "(a point's evidence; d = 0 and d ≥ 0 exact through the stage-A route over ℚ(i)), refused on d ∈ {0, +1, −1}, the one-lit sectors together with d = 0 (replayed units), " +
                "in both classes without ZZ and for elements keeping d with ZZ at Δ = 1; the classical two-bit chain with " +
                "the same baths and the hop as a symmetric rate has a transposer of Schmidt rank 2, its steady state's rank, so classically the cycle forces nothing beyond the state. " +
                "Live: ThermalElementLeastRankWitness (inspect --root leastrank), every chart of the exclusion and of the localisation's refusals a modular trace replayed exactly; " +
                "the rank-5 point and a second route of the exclusion in simulations/kms_element_least_rank.py, the localisation's second route " +
                "and the classical shadow in simulations/mirror/kms_element_why_five_localised.py.");
            yield return new InspectableNode(
                "what stays open",
                "At that rate point, the least Schmidt rank of an element that mixes the coherence orders; whether one that " +
                "reverses them reaches 5 without ZZ; whether one that keeps them reaches 5 with ZZ; " +
                "the least rank at ZZ strengths other than Δ = 1, at other rates and beyond two sites; an exact rank-5 element; why five in words " +
                "(where it is forced is known: the one-lit sectors d = ±1 together with d = 0); " +
                "whether a sandwich A·ρᵀ·B is an element across a temperature gradient (its A or B then no product over the sites); whether an element exists where " +
                "the spectrum pairs and no reflection is known (where S_XY reflects, existence is free: parent F158 §(f8); where L is " +
                "diagonalizable, a spectrum that pairs with multiplicities already gives one; " +
                "under cooling alone (no heating, so no gradient), a triangle of XY bonds cooled at unequal rates, with a flux π/2 and fields, has points where none exists, THE_PALINDROME_WITHOUT_A_CARRIER, numerical).");
        }
    }
}
