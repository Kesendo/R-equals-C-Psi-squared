using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Symmetry;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The centre line at one lit seat: on the open XY chain H = Σ_b (J_b/2)(X_b X_(b+1) + Y_b Y_(b+1)) with
/// real couplings and Z light of rate γ at ONE seat B, the light sees only the seat's Krylov chain, and the modes on
/// the palindrome's centre line Re λ = −σ = −γ follow from that chain.
///
/// <para><b>The reduction.</b> A one-body eigenvector u of h with u_B = 0, a blind mode of F157
/// (<see cref="SeatCutBlindnessClaim"/>), has a creation operator b_u† that anticommutes with c_B and c_B†, so it
/// commutes with n_B, and H moves it only by its energy. Its number b_u†b_u therefore commutes with H and with n_B,
/// and multiplying a coherence by it from the left or from the right commutes with L, which is built from those
/// two products alone (γ(Z_B ρ Z_B − ρ) = −2γ(n_B ρ + ρ n_B) + 4γ n_B ρ n_B). The blind space is the orthogonal
/// complement of the seat's Krylov space, of dimension blind(B) = N − m with m the Krylov dimension; its blind(B)
/// numbers on each side cut L into 4^blind sectors, and on each L acts as the generator L_m of the m modes that reach
/// the seat, shifted by −i(E·s − E·t), a real frequency. So the spectrum of L is 4^blind copies of the spectrum of L_m
/// moved only in frequency, and its count on the centre line is 4^blind times that of L_m. In the Lanczos basis started
/// at e_B the hopping on the Krylov space is tridiagonal with zero diagonal (the chain's sublattice sign,
/// <see cref="ChiralKClaim"/>), so L_m is an XY chain of m sites with the Lanczos couplings, lit at its first
/// site.</para>
///
/// <para><b>The half-sum and its ladder images.</b> On the Krylov chain at even m the four pinned blocks with index
/// m/2 hold 2^(m/2) modes each exactly on the line while no pair of one-body modes of h − 2iγP_B has met at an
/// exceptional point (the sublattice sign pairs them with equal loss, the losses sum to 2γ, a set of one from each
/// pair loses γ; <c>simulations/seats/one_lit_seat_centre_line.py</c>). The four blocks are the one component
/// (m/4, m/4) of the two ladders: a boundary block (k, 0) is a highest weight of the spin ladder and a lowest weight
/// of the η ladder, and the ladders carry it one-to-one into every block whose window holds k
/// (<see cref="GreyRoomLadderImagesClaim"/>, PROOF_GREY_GLASS_LADDER_IMAGES §3, a transport that uses no light). Both
/// ladders commute with the dissipator at any rate profile (PROOF_FROZEN_BAND_SO4 Lemma 2.1) and with the hopping on
/// the open chain at real couplings (Lemmas 2.2 and 2.3), so the component has one spectrum in each of the
/// (m/2 + 1)² blocks it meets: <see cref="DerivedLineCount"/> = 4^blind·2^(m/2)·(m/2 + 1)² modes on the line.</para>
///
/// <para><b>What is not typed here.</b> The rest of the line: at the rates read every further mode on it lies in a
/// component with equal spins of the Krylov chain, which the antilinear fold of
/// experiments/spectral/THE_CENTRE_LINE_ACROSS_THE_LIGHT.md keeps on the line while it is a simple eigenvalue of
/// the component, and its number moves with γ; that is read, not derived. So is the absence of modes on the line
/// when m is odd, at the rates read: at isolated rates modes of components with unequal spins cross the line (seat 2
/// of five at γ = J, where a one-body loss of the Krylov chain equals γ). The spin ladder's Lemma 2.3 carries no
/// typed Tier-1-derived claim (<see cref="SidewaysSpinLadderClaim"/> is tiered Candidate for its measured half), and
/// neither has S⁺ commuting with a one-seat dissipator (Lemma 2.1 at a rate profile; the typed scope of
/// <see cref="GreyRoomLadderImagesClaim"/> is equal light), so both are carried here as arguments, as
/// <see cref="GreyRoomLadderImagesClaim"/> carries Lemma 2.3. The page also derives the count at the rate 0, 4^blind·(m + 1)
/// (a mode at rate 0 commutes with the light at every time, whose Lie algebra is all of u(m) on the Krylov chain, so
/// by Schur it is a function of the particle number there); its premise, that Lie algebra's dimension m², is gated
/// exactly in the Python gate (K3) and is not recomputed by the witness. The reduction needs
/// free fermions: on a branching graph it does not apply (the star hub of five sites, m = 2 and blind 3, holds 792
/// modes on the line at γ = 0.1, not a multiple of 4³).</para>
///
/// <para>Recomputed live by <see cref="OneLitSeatKrylovChainWitness"/> (<c>inspect --root litseat</c>).</para>
/// </summary>
public sealed class OneLitSeatKrylovChainClaim : Claim
{
    /// <summary>F157: blind(B) = N − dim Krylov(e_B), the modes the seat cannot see.</summary>
    public SeatCutBlindnessClaim Blind { get; }

    /// <summary>The ladder images of the boundary blocks, F171's transport (S⁻^s Φ^r one-to-one on (k, 0)).</summary>
    public GreyRoomLadderImagesClaim LadderImages { get; }

    /// <summary>The chain's sublattice sign: the zero Lanczos diagonal and the pairing E ↔ −conj(E).</summary>
    public ChiralKClaim ChiralK { get; }

    /// <summary>The modes on the centre line the half-sum and the ladders give, on the whole chain:
    /// 4^blind·2^(m/2)·(m/2 + 1)² where m is even and no Krylov mode is its own partner, else 0.</summary>
    public static long DerivedLineCount(int m, int blind, int selfPartners)
    {
        if (m < 1) throw new ArgumentOutOfRangeException(nameof(m), m, "the Krylov dimension is at least 1");
        if (blind < 0) throw new ArgumentOutOfRangeException(nameof(blind), blind, "blind ≥ 0");
        if (m % 2 != 0 || selfPartners != 0) return 0;
        long half = m / 2;
        return checked((1L << (2 * blind)) * (1L << (int)half) * (half + 1) * (half + 1));
    }

    /// <summary>The blocks the component (j, j) meets on a chain of m sites, j = m/4: (2j + 1)² = (m/2 + 1)².</summary>
    public static int BlocksOfTheHalfSumComponent(int m) =>
        m % 2 == 0 && m >= 2 ? (m / 2 + 1) * (m / 2 + 1)
            : throw new ArgumentOutOfRangeException(nameof(m), m, "an even Krylov chain");

    public OneLitSeatKrylovChainClaim(SeatCutBlindnessClaim blind, GreyRoomLadderImagesClaim ladderImages, ChiralKClaim chiralK)
        : base(
            "The centre line at one lit seat: on the open XY chain with real couplings and Z light at one seat B, the " +
            "occupations of the blind modes (F157) on the ket and on the bra commute with L, so the spectrum is " +
            "4^blind copies, shifted only in frequency, of the spectrum of the seat's Krylov chain (m = N − blind sites, " +
            "the Lanczos couplings, zero diagonal with no fields, lit at its first site), and its count on the line Re λ = −γ is " +
            "4^blind times that chain's. On the Krylov chain at even m, while no one-body pair has broken, the half-sum " +
            "puts 2^(m/2) modes on the line in each of the four pinned blocks with index m/2; they form the one " +
            "component (m/4, m/4) of F142's ladders, which commute with L at any rate profile and carry it into its " +
            "(m/2 + 1)² blocks: 4^blind·2^(m/2)·(m/2 + 1)² modes on the line. SCOPE: XY couplings, real, open chain, " +
            "one lit seat (the reduction alone also holds with Z fields, the Krylov chain then carrying them on its " +
            "diagonal); the rest of the line (at the rates read on the " +
            "uniform chains' Krylov chains in components with equal spins, where the antilinear fold holds a simple " +
            "eigenvalue) and the absence at odd m (at the rates read; modes " +
            "cross the line at isolated rates) are read, not claimed.",
            Tier.Tier1Derived,
            "experiments/seats/THE_CENTRE_LINE_AT_ONE_SEAT.md (the reduction, the half-sum's ladder images, the reads) + " +
            "simulations/seats/one_lit_seat_krylov_chain.py + simulations/seats/one_lit_seat_centre_line.py + " +
            "docs/proofs/PROOF_FROZEN_BAND_SO4.md (Lemmas 2.1 to 2.3) + docs/proofs/PROOF_GREY_GLASS_LADDER_IMAGES.md (§3) + " +
            "compute/RCPsiSquared.Diagnostics/Foundation/OneLitSeatKrylovChainWitness.cs (inspect --root litseat)")
    {
        Blind = blind ?? throw new ArgumentNullException(nameof(blind));
        LadderImages = ladderImages ?? throw new ArgumentNullException(nameof(ladderImages));
        ChiralK = chiralK ?? throw new ArgumentNullException(nameof(chiralK));
    }

    public override string DisplayName =>
        "The centre line at one lit seat: the light sees only the seat's Krylov chain";

    public override string Summary =>
        "spectrum = 4^blind copies of the Krylov chain's (lit at its end), shifted in frequency only; " +
        $"half-sum × ladders: 4^blind·2^(m/2)·(m/2+1)² modes on Re λ = −γ at even m below the first broken pair ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("why the blind modes take no part",
                summary: "b_u† = Σ_l u_l c_l† with u_B = 0 has no term at B (its strings carry I or Z at B, the quiet " +
                         "edge of the letter cube); it anticommutes with c_B, c_B†, so it commutes with n_B, and H moves " +
                         "it by E_u only: left and right multiplication by its number commute with L.");
            yield return new InspectableNode("the derived count on the uniform chain",
                summary: "N = 3 seat 1: 32 of 40; N = 5 seats 1, 3: 144 of 304; N = 7 seat 1: 512 of 2760, 3048, " +
                         "2208 (γ = 0.1, 0.3, 0.7); N = 7 seat 3: 2304 of 4864, 4864, 4608; every odd-m seat: 0 of 0 at those " +
                         "rates (at isolated rates modes cross the line there, 192 at seat 2 of five at γ = 1). Below the " +
                         "first broken pair only; at seat 1 of three the pair breaks at γ = √2.");
        }
    }
}
