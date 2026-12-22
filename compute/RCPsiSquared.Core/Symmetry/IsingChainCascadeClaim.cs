using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>The cascade on the Ising chain (<c>experiments/mirror/THE_CASCADE_ON_THE_ISING_CHAIN.md</c>): the far
/// element of F158 for a transverse-field Ising chain with light along Y on its first site, at every length.
///
/// <code>
///     H = Σ_{k≤N−2} J_k Z_k Z_{k+1} + Σ_k h_k X_k + a·Z_{N−1},     L(ρ) = −i[H, ρ] + γ(Y₀ρY₀ − ρ),  γ > 0,
///     S_k = X₀…X_{k−1} Z_k,  S_N = X₀…X_{N−1},  T_k = X₀…X_{k−1} Y_k,     b_k = J_k (k ≤ N − 2),  b_{N−1} = a.
/// </code>
///
/// <para><b>Theorem 1.</b> With q the first site where h_q = 0, or q = N if there is none,
/// W = Σ_{k≤q} c_k S_k, c_k = h₀⋯h_{k−1}·b_k⋯b_{q−1}, commutes with H, anticommutes with Y₀ and squares to Σ c_k²,
/// for all real couplings, and Σ c_k² > 0 because c_q is a product of nonzero fields. So the spectrum of L is a
/// palindrome at every N (<see cref="Coefficients"/>). For q &lt; N the element touches site q through Z_q alone and the
/// sites after it not at all, so anything built of Z_q and of operators on those sites may be added to H.</para>
///
/// <para><b>The even sums.</b> The 2N + 1 strings S_k, T_k anticommute pairwise and the commutator with H moves each
/// only to its neighbours, one particle hopping on 2N + 1 places. Every operator is a combination of products of an even
/// number of them, and on those L is the one-particle matrix C (the hopping, with −2γ on the place T₀) acting on each
/// factor. So the 4^N eigenvalues of L are the sums over an even number of the eigenvalues of C, counted with multiplicity. The mirror is the
/// complement of a set of modes; the complement of an even set is odd, and W, the mode at zero, makes it even.</para>
///
/// <para><b>Theorem 2.</b> Let N ≥ 2 and every J_k and h_k be nonzero, a zero or not. Z fields on sites before the last
/// empty the far end, and the spectrum is not a palindrome. One weak field ε·Z_s there moves W's eigenvalue from
/// −2γ to −2γ + δ, δ = ε²·4w_s·∫₀^∞ det[Eᵀe^{Ct}E]dt + O(ε³), w_s = Σ_{k>s}c_k²/Σc_k², E an orthonormal basis of the
/// places from T_s to S_N across W; the coefficient of ε² is positive.</para>
///
/// <para><b>Where the light has to stand.</b> With every coupling nonzero, a included, light along Z on the first site,
/// and for N ≥ 2 light along Y on every site, leave the far end empty, which is −2Nγ with light on every site; at a = 0 both keep the
/// palindrome, through X⊗N.</para>
///
/// <para>Parent: <see cref="PalindromeTwoEndCountClaim"/> (F158), which turns an invertible element of the far end into
/// the palindrome and an empty far end into its loss. Adjacent, not parents: F157 (<see cref="SeatCutBlindnessClaim"/>),
/// whose parity law gives a chain with an odd number of places and nothing on its diagonal a zero mode with a node on
/// every second place; here the places are strings, that mode is W, and the light stands on a node. <c>OneLitSeatKrylovChainClaim</c> (<c>inspect --root litseat</c>), one lit site and sets of modes too, on XY bonds:
/// there the light's Z is quadratic in the fermions, so the chain it reaches stays an interacting problem, while here the
/// light Y₀ is one of the strings and L is one-particle on every even product. F165
/// (<see cref="PalindromeComplementConnectionClaim"/>), whose complement is that of a bitstring and not of a set of modes,
/// and whose Theorem 6 decides this chain from N = 2 on by another criterion. In the glossary's words S_k and T_k
/// for k &lt; N are Majorana operators with X and Z exchanged, and S_N is their parity string; <c>experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md</c> calls this way of
/// building a sum a defect cascade.</para>
///
/// <para>Live: <c>IsingChainCascadeWitness</c> (Diagnostics), <c>inspect --root isingcascade</c>. The page's gate,
/// <c>simulations/ising_cascade_one_lit_end.py</c>, also reads what is measured and not claimed here: how the shift goes
/// with the distance from the light and with the length, and the pairing distance of the whole spectrum. That the second-order shift over w_s
/// goes to zero as the light moves away from a field at a fixed distance from the last site is proved, for equal couplings and under conditions on h/J and a, in <c>experiments/mirror/THE_THRESHOLD_ON_THE_CASCADE.md</c>
/// (gate <c>simulations/ising_cascade_threshold.py</c>) and not typed here.</para></summary>
public sealed class IsingChainCascadeClaim : Claim
{
    public PalindromeTwoEndCountClaim TwoEndCount { get; }

    public IsingChainCascadeClaim(PalindromeTwoEndCountClaim twoEndCount)
        : base("The cascade on the Ising chain: for H = sum_{k<=N-2} J_k Z_k Z_{k+1} + sum_k h_k X_k + a Z_{N-1}, all " +
               "couplings real, and one jump Y_0 at a rate gamma > 0, W = sum_{k=0}^{q} c_k S_k with S_k = X_0..X_{k-1} Z_k, " +
               "S_N = X_0..X_{N-1}, c_k = h_0..h_{k-1} b_k..b_{q-1}, b_k = J_k, b_{N-1} = a, q the first site with h_q = 0 or " +
               "N if there is none, commutes with H, anticommutes with Y_0 and squares to sum c_k^2 > 0, so the spectrum is a " +
               "palindrome at every N. On the products of an even number of the 2N + 1 strings S_k and T_k = X_0..X_{k-1} Y_k " +
               "the generator acts on each factor as the one-particle matrix C, the hopping of these strings under -i[H, .] with " +
               "-2 gamma on the place T_0, so its 4^N eigenvalues are the sums over an even number of the eigenvalues of C, counted with " +
               "multiplicity. For N >= 2 and every J_k and h_k nonzero, a zero or not: Z fields on sites before the last empty the far end and " +
               "break the palindrome, and one weak field eps Z_s there moves W's eigenvalue by " +
               "eps^2 4 w_s int_0^inf det[E^T e^{Ct} E] dt + O(eps^3), w_s = sum_{k>s} c_k^2 / sum_k c_k^2, E an orthonormal basis " +
               "of the places from T_s to S_N across W, the coefficient positive. With every coupling nonzero, a included, light " +
               "along Z on the first site, and for N >= 2 light along Y on every site, leaves the far end empty",
               Tier.Tier1Derived,
               "experiments/mirror/THE_CASCADE_ON_THE_ISING_CHAIN.md + " +
               "docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md (F158, the criterion)")
    {
        TwoEndCount = twoEndCount ?? throw new ArgumentNullException(nameof(twoEndCount));
    }

    /// <summary>q of Theorem 1: the first site without a transverse field, or N if every site has one.</summary>
    public static int Cut(IReadOnlyList<BigInteger> h)
    {
        for (int k = 0; k < h.Count; k++) if (h[k].IsZero) return k;
        return h.Count;
    }

    /// <summary>The coefficients c_0..c_N of W in the strings S_0..S_N (formula (2) of the page), zero after the cut.</summary>
    /// <param name="j">the N − 1 bonds J_k.</param>
    /// <param name="h">the N transverse fields h_k.</param>
    /// <param name="a">the Z field on the last site.</param>
    public static BigInteger[] Coefficients(IReadOnlyList<BigInteger> j, IReadOnlyList<BigInteger> h, BigInteger a)
    {
        int n = h.Count;
        if (n < 1) throw new ArgumentException("the chain has at least one site", nameof(h));
        if (j.Count != n - 1) throw new ArgumentException($"{n} sites have {n - 1} bonds; got {j.Count}", nameof(j));
        int q = Cut(h);
        var c = new BigInteger[n + 1];
        for (int k = 0; k <= q; k++)
        {
            c[k] = BigInteger.One;
            for (int i = 0; i < k; i++) c[k] *= h[i];
            for (int i = k; i < q; i++) c[k] *= i < n - 1 ? j[i] : a;
        }
        return c;
    }

    public override string DisplayName =>
        "The cascade on the Ising chain: a palindrome held from the lit end, at every length";

    public override string Summary =>
        "a transverse-field Ising chain, a Z field allowed on its last site, with light along Y on its first alone is a palindrome at every N, carried by a sum of up " +
        "to N + 1 strings; with every bond and transverse field on, a Z field on any site before the last breaks it, and a weak " +
        $"one moves the eigenvalue of that sum toward slower fading, in second order and never by zero ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("the setting",
                summary: "H = Σ J_k Z_k Z_{k+1} + Σ h_k X_k + a·Z_{N−1} on the sites 0 to N − 1, light along Y on site 0, " +
                         "L(ρ) = −i[H, ρ] + γ(Y₀ρY₀ − ρ). Near end: what L sends to 0; far end: what it sends to −2γ times " +
                         "itself. The spectrum is a palindrome, every λ beside one at −2γ − λ, exactly when the two ends have the same " +
                         "dimension (F158), and an invertible operator at the far end is enough for that. With light on every site −2Nγ " +
                         "stands in place of −2γ. " +
                         "The strings S_k = X₀…X_{k−1} Z_k, S_N = X₀…X_{N−1}, T_k = X₀…X_{k−1} Y_k; b_k = J_k and b_{N−1} = a");
            yield return new InspectableNode("the element",
                summary: "W = Σ_{k≤q} c_k S_k, c_k = h₀⋯h_{k−1}·b_k⋯b_{q−1}, q the first site without a transverse field, or N: it commutes " +
                         "with H, anticommutes with Y₀ and squares to Σ c_k² > 0: an invertible operator at the far end");
            yield return new InspectableNode("why the sum closes",
                summary: "−i[H, S_k] = −2h_k T_k + 2b_{k−1} T_{k−1}: what the transverse field makes of one string, the bond makes " +
                         "of the next, with the other sign, so T_k is hit by h_k c_k and by b_k c_{k+1}, which are one product. The Z " +
                         "field on the last site closes the sum because it counts as one more bond, to S_N. A site without a " +
                         "transverse field cuts the sum off there, and W does not feel what stands behind the cut");
            yield return new InspectableNode("the mirror as a complement",
                summary: "on a product of an even number of the 2N + 1 strings L acts on each factor as C, the hopping of these strings with −2γ on " +
                         "the place T₀ = Y₀, where the light stands; so the 4^N eigenvalues of L are the sums over an even number of C's " +
                         "eigenvalues, counted with multiplicity; C's eigenvectors are the chain's modes. All 2N + 1 add up to −2γ, so a set of modes and its complement pair about −γ. The spectrum of L " +
                         "holds the even sets only and 2N + 1 is odd, so the complement of an even set is odd; adding or removing the " +
                         "mode at zero, W, repairs that and costs nothing. With every coupling on, a included, light along Z on the " +
                         "first site stands on W's own first string: then every mode decays, and the far end, reached only by all 2N + 1 " +
                         "together, is not in the spectrum. At a = 0, the other couplings on, W is X on every site, the " +
                         "light does not stand on it, and the palindrome stays. Light along Y on every site ends " +
                         "the same way for N ≥ 2: with every coupling on, a included, W holds Z₀, which commutes with Y₁, and the far end is empty; at a = 0 X on " +
                         "every site carries the palindrome");
            yield return new InspectableNode("why a field before the last site breaks it",
                summary: "with every J_k and h_k nonzero and a field ε_k Z_k added, the bond and the field at site k come together as Z_k(J_k Z_{k+1} + ε_k), and the cascade can answer the " +
                         "letter Z_{k+1} but not the bare number beside it. The last site has no next site: there the number alone is " +
                         "what Z multiplies, and it is one more bond");
            yield return new InspectableNode("what one weak field does",
                summary: "with every J_k and h_k nonzero, a zero or not, ε·Z_s before the last site moves W's eigenvalue from −2γ to −2γ + δ with δ = ε²·4w_s·∫₀^∞ det[Eᵀe^{Ct}E]dt + O(ε³), " +
                         "w_s = Σ_{k>s}c_k²/Σc_k², E an orthonormal basis of the places from T_s to S_N orthogonal to W; the coefficient is positive, " +
                         "a square up to a positive factor");
            yield return new InspectableNode("measured, not claimed here",
                summary: "how δ goes with the distance from the light and with the length, at equal couplings; stronger fields; how far the whole " +
                         "spectrum is from pairing. Proved on the page and not typed here: for which sites the sign of the field cannot matter. " +
                         "experiments/mirror/THE_CASCADE_ON_THE_ISING_CHAIN.md, gate simulations/ising_cascade_one_lit_end.py. Proved, for equal " +
                         "couplings, on a page of its own and not typed here: under conditions on h/J and a, the coefficient of ε² over w_s goes to zero as the light moves away from a field at a " +
                         "fixed distance from the last site, " +
                         "experiments/mirror/THE_THRESHOLD_ON_THE_CASCADE.md, gate simulations/ising_cascade_threshold.py");
            yield return new InspectableNode("live witness",
                summary: "IsingChainCascadeWitness, inspect --root isingcascade, in integers and fractions: W up to 64 sites on strings; " +
                         "the hopping matrix read off the commutators and its null vector; the one-particle form on all 4^N strings; both " +
                         "ends counted with and without the breaking field; the coefficient of ε² by two linear systems over ℚ, the " +
                         "integral beside them in floats");
        }
    }
}
