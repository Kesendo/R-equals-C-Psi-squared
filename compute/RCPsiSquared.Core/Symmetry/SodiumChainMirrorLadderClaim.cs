using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>F167, the sodium chain (Tier 1 derived, <c>experiments/nmr/THE_SODIUM_CHAIN.md</c>): n spins
/// 3/2, each a qubit pair (|3/2⟩, |1/2⟩, |−1/2⟩, |−3/2⟩ = |00⟩, |01⟩, |10⟩, |11⟩) relaxing by its
/// own field gradient, per nucleus H_k = ω_Q,k·T₂₀ + ω_k·I_z and the jumps ZZ at 3J₀,k/2, ZX and ZY
/// at 3J₁,k/2, XI and YI at 3J₂,k/2 (<see cref="Spin32QuadrupolarMirrorsClaim"/>), coupled by a real
/// two-body Hamiltonian on any graph. Q = ⊗_k ZZ_k, S(ρ) = Q·ρᵀ; P_k the projector on the cells
/// bright for nucleus k.
///
/// <para>What the page proves, for any n and any graph. The lemma: if H is real and [H, Q] = 0,
/// S·L(J₀)·S⁻¹ = −L(−J₀) − 6·Σ_k(J₁,k + J₂,k), equivalently −L + 2·L_{J₀} − 6Σ_k(J₁,k + J₂,k) with
/// L_{J₀} = −3·Σ_k J₀,k·P_k: the mirror image is the chain with its J₀ rates reversed, a negative
/// density. The ladder: if H commutes with every ZZ_k, the part whose bright nuclei form the set B
/// is palindromic about −s_B, s_B = 3·Σ_k(J₁,k + J₂,k) + 3·Σ_{k∈B} J₀,k (<see cref="TwiceCentre"/>),
/// for identical rates s_m = 3n(J₁ + J₂) + 3m·J₀ (<see cref="TwiceRung"/>); the Ising coupling qualifies,
/// and so does the secular dipolar coupling truncated by unequal splittings, |ω_Q,1| ≠ |ω_Q,2|, both
/// non-zero, at equal offsets. Equal
/// splittings: the coupling keeps Q but moves brightness, and K_m, the largest L-invariant subspace
/// inside the cells with m bright nuclei (identical rates), is palindromic about −s_m. The full
/// secular dipolar coupling: its eight √3 strings anticommute with Q and break S; at J₀ = 0,
/// J₁, J₂ > 0 the global mirror about −σ breaks (F158: the far span is Q alone and Q does not
/// commute with H, for any non-zero coefficient of the √3 strings); U_m, the largest L-invariant
/// subspace inside V = {x : H₃x = 0 = xH₃} and the m-bright cells, is palindromic about −s_m for any
/// real H₃ anticommuting with Q; K₀ is not palindromic about −s₀ when J₁, J₂ > 0 and the coupling is on (the identity has no partner). Under a gradient
/// shared with one real correlation c_q per coherence order (two nuclei, equal rates, a real H commuting with Q) the price
/// becomes the operator {K, ·},
/// K = g₁(4 + 2c₁(ZXZX + ZYZY)) + g₂(4 + 2c₂(XIXI + YIYI)) with g_q = 3J_q/2; with the
/// satellite or double-quantum correlation on, the rungs with no and with two bright nuclei mix, the rung with one loses
/// its centre and at J₀ = 0 the spectrum has none (the verifier's, exact at points), and without a
/// Hamiltonian a conserved sign pattern holds one sector of sixteen modes where the two nuclei's jumps of the channels
/// a ≥ 1 cancel, at J₀ = 0 an eigenspace at −6(J₁ + J₂) whatever the correlation (the verifier's).</para>
///
/// <para>Proved at two nuclei: K₂ = U₂ at every parameter, rates, splittings and offsets per nucleus included
/// (only H₃ carries the two-bright cells into the one-bright ones, and there H₃x and xH₃ lie on different cells, so
/// [H₃, x] = 0 forces H₃x = 0 = xH₃). With identical rates, one offset and an equal splitting: K₁ = U₁, both
/// spaces written down (E₂ = (Z₁ + Z₃)·(X₂X₄ + Y₂Y₄), E₁ the order ±5 block and four
/// exchange-antisymmetric order ±4 operators), at every parameter off a proper algebraic set, since
/// E_m lies in U_m at every parameter and one exact point has dim K_m = dim E_m; the set contains
/// d = 0 and the plane q = d ≠ 0 (q the coefficient of ZZ_k, d the coupling's), where U₁ ≠ K₁: there the √3
/// part commutes with the rest of H, and it and ½{Z₁ + Z₃, H₃} are eigenoperators of L at −s₁ ± 3J₂, outside the kernel,
/// a pair about the rung that S does not carry; K₁ still pairs about −s₁ wherever it exceeds U₁ by exactly that pair, and where J₁ = J₂ = 0 every K_m pairs about −s_m at every length and for any coupling (the dissipator is then the number −s_m on
/// the m-bright cells, every mode on the rung, and conjugation alone pairs −s_m ± iω); over GF(p) the gap is two on every other stratum of the plane read. Its other components of codimension one (J₁ = 0, J₂ = 0, 2q = d,
/// 2q = 3d, 28(q − d)² = 25d²) are a reading over GF(p), evidence, not proved. What the page reads modulo two
/// primes, not proved: the dimensions of K_m (at most 24, 128, 24 at two nuclei for the equal
/// truncation, 64, 140, 84, 16 at three) and, for the full coupling, of K₀ (10) and U₀ (5); float
/// spectra of the U_m are a further reading. The live witness reads the two-nucleus dimensions
/// exactly at its parameters and on the plane q = d, gates E₁, E₂ against every parameter piece of L, gates the resonant pair
/// (gate 7) and the steps of K₂ = U₂ and of the pairing at J₁ = J₂ = 0 (gate 8).</para>
///
/// <para>Adjacency the page names and leaves open: the lemma's kept part is the dark remainder of
/// the corner-shift row of <c>docs/THE_ONE_SQUARE.md</c> §9, F137's kept jump, and MirrorWorld's
/// GammaFold gain turn read on the J₀ channel alone; the ladder and the sharp/blurred split are the
/// blockwise centres of <c>experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md</c> in another
/// dissipator; the hulls K_m and U_m are the construction of F157's blind subspace. Whether one
/// statement holds them is not decided, and no typed edge joins them here.</para>
///
/// <para>Typed parents: <see cref="Spin32QuadrupolarMirrorsClaim"/>, the n = 1 case (its dark and
/// bright centres are s_∅ and s_{1}); <see cref="PalindromeTwoEndCountClaim"/> (F158), the route of
/// the full coupling's global break.</para>
///
/// <para>Live witness: <c>inspect --root sodiumchain</c>
/// (<c>compute/RCPsiSquared.Diagnostics/Foundation/SodiumChainWitness.cs</c>), two nuclei, exact over
/// ℚ(i), the coupling read from the spin matrices, the √3 of the full coupling carried by a diagonal
/// similarity that makes the generator rational; a different road from the page's verifier
/// <c>simulations/sodium_chain_mirrors.py</c>.</para></summary>
public sealed class SodiumChainMirrorLadderClaim : Claim
{
    public Spin32QuadrupolarMirrorsClaim Nucleus { get; }
    public PalindromeTwoEndCountClaim TwoEndCount { get; }

    /// <summary>6·Σ_k(J₁,k + J₂,k), the constant of the lemma: twice the reflected rate, each of the four
    /// reflected jumps of nucleus k paying −2·(3J/2).</summary>
    public static long LemmaConstant(IReadOnlyList<(long J0, long J1, long J2)> rates) =>
        checked(6 * rates.Sum(r => r.J1 + r.J2));

    /// <summary>2s_B = 6·Σ_k(J₁,k + J₂,k) + 6·Σ_{k∈B} J₀,k, bit k of <paramref name="brightMask"/> set
    /// when nucleus k is in B: the part with bright set B pairs about −s_B.</summary>
    public static long TwiceCentre(IReadOnlyList<(long J0, long J1, long J2)> rates, int brightMask)
    {
        long s = LemmaConstant(rates);
        for (int k = 0; k < rates.Count; k++)
            if ((brightMask >> k & 1) != 0) s = checked(s + 6 * rates[k].J0);
        return s;
    }

    /// <summary>2s_m = 6n(J₁ + J₂) + 6m·J₀ for n nuclei with identical rates, m of them bright.</summary>
    public static long TwiceRung(int n, int m, long j0, long j1, long j2) => checked(6 * n * (j1 + j2) + 6 * m * j0);

    public SodiumChainMirrorLadderClaim(Spin32QuadrupolarMirrorsClaim nucleus, PalindromeTwoEndCountClaim twoEndCount)
        : base(
            "Coupled spin-3/2 nuclei, each a qubit pair with its own quadrupolar relaxation (in the Redfield picture at infinite " +
            "temperature, secular in the Larmor frequency with each nucleus's splitting kept whole): for a real H commuting with " +
            "Q = ⊗ZZ_k, S(ρ) = Q·ρᵀ gives S·L(J₀)·S⁻¹ = −L(−J₀) − 6Σ_k(J₁,k + J₂,k); if H commutes with every ZZ_k, the part " +
            "with bright set B pairs about −s_B, s_B = 3Σ_k(J₁,k + J₂,k) + 3Σ_{k∈B} J₀,k; with equal splittings and identical rates the ladder holds " +
            "on the sharp subspaces K_m; the full secular dipolar coupling breaks S at its √3 strings and, at J₀ = 0 with J₁, J₂ > 0, the " +
            "global mirror, while the invariant part of the √3 coupling's two-sided kernel inside each rung's cells pairs about that rung",
            Tier.Tier1Derived,
            "experiments/nmr/THE_SODIUM_CHAIN.md + docs/ANALYTICAL_FORMULAS.md (F167, the index entry)")
    {
        Nucleus = nucleus ?? throw new ArgumentNullException(nameof(nucleus));
        TwoEndCount = twoEndCount ?? throw new ArgumentNullException(nameof(twoEndCount));
    }

    public override string DisplayName =>
        "F167: the sodium chain, a ladder of mirrors one rung per set of bright nuclei";

    public override string Summary =>
        "S(ρ) = (⊗ZZ_k)·ρᵀ maps the chain onto its J₀-reversed image whenever H is real and commutes with ⊗ZZ_k, S·L(J₀)·S⁻¹ = −L(−J₀) − 6Σ(J₁ + J₂); brightness-keeping " +
        "couplings give one centre −s_B per bright set, the equal-splitting flip-flop leaves it on K_m for identical rates, the full dipolar " +
        $"coupling breaks the map at its √3 strings ({Tier.Label()}; live witness: inspect --root sodiumchain)";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("the lemma",
                summary: "H real, [H, Q] = 0: S·L(J₀)·S⁻¹ = −L(−J₀) − 6Σ_k(J₁,k + J₂,k); the transpose reverses −i[H, ·], Q keeps it; " +
                         "a string jump P commuting with Q (ZZ_k) is kept, one anticommuting (ZX, ZY, XI, YI) is reflected at −2γ; any n, any graph");
            yield return new InspectableNode("the ladder",
                summary: "[H, ZZ_k] = 0 for every k: P_k commutes with L, and the part with bright set B pairs about −s_B, " +
                         "s_B = 3Σ_k(J₁,k + J₂,k) + 3Σ_{k∈B} J₀,k; identical rates: n + 1 rungs 3J₀ apart, the parent's two at n = 1; " +
                         "the Ising coupling and the dipolar coupling truncated by unequal splittings (|ω_Q,1| ≠ |ω_Q,2|, both non-zero, equal offsets) qualify");
            yield return new InspectableNode("equal splittings and the full coupling",
                summary: "equal splittings: the satellite flip-flop keeps Q, moves m by 0 or ±2, and, for identical rates, K_m pairs about −s_m; the full " +
                         "secular dipolar coupling: eight √3 strings anticommuting with Q break S, the global mirror about −σ breaks at " +
                         "J₀ = 0 with J₁, J₂ > 0 (F158), for identical rates U_m inside the √3 coupling's two-sided kernel and the m-bright cells pairs about −s_m, K₀ does not pair about −s₀ when J₁, J₂ > 0 and the coupling is on");
        }
    }
}
