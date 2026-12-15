using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>F167, the sodium chain (Tier 1 derived, <c>experiments/nmr/THE_SODIUM_CHAIN.md</c>): n spins
/// 3/2, each a qubit pair (|3/2⟩, |1/2⟩, |−1/2⟩, |−3/2⟩ = |00⟩, |01⟩, |10⟩, |11⟩) relaxing by its
/// own field gradient, per nucleus H_k = ω_Q,k·T₂₀ + ω_k·I_z and the jumps ZZ at 3J₀,k/2, ZX and ZY
/// at 3J₁,k/2, XI and YI at 3J₂,k/2 (<see cref="Spin32QuadrupolarMirrorsClaim"/>), coupled by a real
/// two-body Hamiltonian on any graph. Q = ⊗_k ZZ_k, S(ρ) = Q·ρᵀ; P_k the projector on the cells
/// bright for nucleus k.
///
/// <para>What the pages prove, for any n and any graph. The lemma: if H is real and [H, Q] = 0,
/// S·L(J₀)·S⁻¹ = −L(−J₀) − 6·Σ_k(J₁,k + J₂,k), equivalently −L + 2·L_{J₀} − 6Σ_k(J₁,k + J₂,k) with
/// L_{J₀} = −3·Σ_k J₀,k·P_k: the mirror image is the chain with its J₀ rates reversed, a negative
/// density. The ladder: if H commutes with every ZZ_k, the part whose bright nuclei form the set B
/// is palindromic about −s_B, s_B = 3·Σ_k(J₁,k + J₂,k) + 3·Σ_{k∈B} J₀,k (<see cref="TwiceCentre(IReadOnlyList{ValueTuple{long, long, long}}, int)"/>),
/// for identical rates s_m = 3n(J₁ + J₂) + 3m·J₀ (<see cref="TwiceRung"/>); the Ising coupling qualifies,
/// and so does the secular dipolar coupling truncated by unequal splittings, |ω_Q,1| ≠ |ω_Q,2|, both
/// non-zero, at equal offsets. Equal
/// splittings: the coupling keeps Q but moves brightness, and K_m, the largest L-invariant subspace
/// inside the cells with m bright nuclei (identical rates, each pair's two jumps at one rate), is palindromic about −s_m. The full
/// secular dipolar coupling: its eight √3 strings anticommute with Q and break S; at J₀ = 0,
/// J₁, J₂ > 0 on every nucleus the global mirror about −σ breaks (F158: the far span is Q alone and Q does not
/// commute with H, for any non-zero coefficient of the √3 strings), and at J₀ = 0 with J₁ = 0 on every nucleus or J₂ = 0 on every
/// nucleus, each pair at one rate, a turn about the total I_z in the place of Q brings it back for any real H keeping the
/// total magnetic number; at J₀ = 0 under a·I_zI_z + b·(I₊I₋ + I₋I₊), each pair at one rate, a product of one factor per nucleus, e^{iθ_k·I_z,k} (π where J₁ is
/// on, ±π/2 where J₂ is, one angle per component of the flip-flop graph) or ZZ_k on a nucleus no flip-flop touches, does wherever
/// every component of two or more nuclei of the flip-flop graph has J₁ off throughout or J₂ off throughout; with each pair's two jumps at one rate, U_m, the largest
/// L-invariant subspace inside V = {x : H₃x = 0 = xH₃} and the m-bright cells, is palindromic about −s_m for any
/// real H₃ anticommuting with Q, and K₀ is not palindromic about −s₀ when J₁, J₂ > 0 and the coupling is on (the identity has no partner). Under a gradient
/// shared with one real correlation c_q per coherence order (two nuclei, equal rates, a real H commuting with Q) the price
/// becomes the operator {K, ·},
/// K = g₁(4 + 2c₁(ZXZX + ZYZY)) + g₂(4 + 2c₂(XIXI + YIYI)) with g_q = 3J_q/2; with the
/// satellite or double-quantum correlation on, the rungs with no and with two bright nuclei mix, the rung with one loses
/// its centre and at J₀ = 0 the spectrum has none (the verifier's, exact at points), and without a
/// Hamiltonian a conserved sign pattern holds one sector of sixteen modes where the two nuclei's jumps of the channels
/// a ≥ 1 cancel, at J₀ = 0 an eigenspace at −6(J₁ + J₂) whatever the correlation (the verifier's).</para>
///
/// <para>Where the generator factors, any n and any graph. In Souza et al.'s labelling the relaxation keeps every bit's
/// coherence order, and with H made of Z strings on one or two bits (offsets, splittings, second-order shifts, the Ising
/// coupling d·I_z ⊗ I_z) L on each block of fixed bit orders is a constant plus one 2 × 2 for each bit in a population letter, in its
/// letters I and Z M_b = −diag(h_I, h_Z) − i·c_b·[[0, 1], [1, 0]] with its two heights and the conditional shift
/// c_b = 2·Σ_a β_ab·s_a of the bits in a coherence letter. At the
/// top coherence orders, under the couplings a_jk·I_z^j I_z^k + b_jk·(I₊^j I₋^k + I₋^j I₊^k), the full dipolar one
/// included, and splittings q_k·ZZ_k of any value: the cell of order 3n is an eigenoperator, and with one offset ω and
/// J₀, J₁ the same on every nucleus the 2n cells of order 3n − 1, one hole, are one 2 × 2 for each vector of an eigenbasis of
/// K = diag(2q_k) + (3/2)·diag(Σ_j a_jk) − 3·(b_jk), κ its eigenvalue, with the eigenvalues −s_B − i(3n − 1)ω ± √(9J₁² − κ²) for one bright
/// nucleus B and an exceptional point at |κ| = 3J₁ (J₁ &gt; 0, the J₁ pair's two jumps at one rate). Spins ½ under XXZ couplings, one field, X and Y jumps at one
/// rate γ and Z jumps at one rate, the same on every site, carry the same form one step from the corner cell |0…0⟩⟨1…1|,
/// joined by +2γ.</para>
///
/// <para>Proved at two nuclei: K₂ = U₂ at every parameter, rates, splittings and offsets per nucleus included
/// (only H₃ carries the two-bright cells into the one-bright ones, and there H₃x and xH₃ lie on different cells, so
/// [H₃, x] = 0 forces H₃x = 0 = xH₃). With identical rates, each pair's two jumps at one rate, one offset and an equal splitting: K₁ = U₁, both
/// spaces written down (E₂ = (Z₁ + Z₃)·(X₂X₄ + Y₂Y₄), E₁ the order ±5 block and four
/// exchange-antisymmetric order ±4 operators), at every parameter off a proper algebraic set, since
/// E_m lies in U_m at every parameter and one exact point has dim K_m = dim E_m; the set contains
/// d = 0 and the plane q = d ≠ 0 (q the coefficient of ZZ_k, d the coupling's), where U₁ ≠ K₁: there the √3
/// part commutes with the rest of H, and it and ½{Z₁ + Z₃, H₃} are eigenoperators of L at −s₁ ± 3J₂, outside the kernel,
/// a pair about the rung that S does not carry; K₁ still pairs about −s₁ wherever it exceeds U₁ by exactly that pair, and where J₁ = J₂ = 0 every K_m pairs about −s_m at every length and for any coupling (the dissipator is then the number −s_m on
/// the m-bright cells, every mode on the rung, and conjugation alone pairs −s_m ± iω); over GF(p) the gap is two on every other stratum of the plane read. Its other components of codimension one (J₁ = 0, J₂ = 0, 2q = d,
/// 2q = 3d, 28(q − d)² = 25d²) are a reading over GF(p), evidence, not proved. What the pages read modulo two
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
/// the full coupling's global break; <see cref="TwoByTwoExceptionalPointClaim"/>, for one part of the content: the
/// one hole's 2 × 2 on each eigenvector of K is a setting of the one closed block (<c>docs/THE_DOUBLE_ROOT.md</c>,
/// One 2 × 2 in many settings).</para>
///
/// <para>Unequal up and down rates (the section of that name on its own page, any n, any graph): with every pair's raising and lowering
/// jump at rates of their own, for a real H commuting with Q, S·L·S⁻¹ = −L + 2·L_{J₀} − {K, ·}, K = Σ_k
/// <see cref="EscapeRates"/> diagonal; read on the
/// bits S is F137's shift S_IZ followed by the transpose, S_IZ(ρ) = ρ·Q giving −L′† − c for any H commuting with Q (L′ with every jump
/// replaced by its adjoint and J₀ reversed); the spin flip F, m ↦ −m (X on every bit),
/// brings the rates back and reverses every term of H odd under the flip (the offsets, the second-order shifts), so F137's S_XY
/// gives −L(−J₀; F·H·F)† − c, and where H commutes with Q, with every ZZ_k and with F every bright-set part pairs about −s_B
/// (<see cref="TwiceCentre(IReadOnlyList{QuadrupolarRates}, int)"/>), the ladder at any rates, and where H also keeps the
/// coherence order every piece of one order and one bright set pairs too; one common offset ω added there moves each piece's centre to −s_B − iωP, P the piece's coherence order; for an H that commutes with Q and every ZZ_k
/// with F·Hᵀ·F = −H, a real H odd under F among them, the transpose after S_XY gives −L(−J₀; H)† − c, the parts pairing as
/// well and, where H keeps the order, every piece in the parent's form; turns Θ about Z on single bits widen both classes,
/// to Θ·F·H·F·Θ† = H and Θ†·F·Hᵀ·F·Θ = −H. Both
/// factorizations survive, each
/// population bit's 2 × 2 with an arrow 3(r₊q − r₋q) (the one hole for nuclei sharing one offset, J₀ and both J₁ rates); where
/// a conditional shift meets an arrow that 2 × 2 loses its exceptional point, and its two eigenvalues their mirror across the
/// vertical line. Live in <c>SodiumUnequalRatesWitness</c> (the price form, the exchanged form through S,
/// S_XY with the offsets reversed, and the transpose after S_XY with H kept for Z strings of odd length, at one and two
/// nuclei), the turns about Z in its child <c>SodiumZTurnsWitness</c>, and at unequal rates in <c>SodiumIsingChainWitness</c> and
/// <c>SodiumTopOrdersWitness</c> (the factorizations, the latter also the hole's δ² where its exceptional point was).</para>
///
/// <para>Live witness: <c>inspect --root sodiumchain</c>
/// (<c>compute/RCPsiSquared.Diagnostics/Foundation/SodiumChainWitness.cs</c>), two nuclei, exact over
/// ℚ(i), the coupling read from the spin matrices, the √3 of the full coupling carried by a diagonal
/// similarity that makes the generator rational; a different road from the page's verifier
/// <c>simulations/sodium_chain_mirrors.py</c>. Its six children do not depend on the user point and act on the cells one
/// at a time through Core's <c>CoupledSpinCells</c> (the moment child also on Pauli strings in the string basis), a route apart from the verifiers' hand-written matrices where a verifier exists:
/// <c>SodiumIsingChainWitness</c>, the one-bit form on every cell at one to three nuclei (<c>simulations/sodium_ising_chain.py</c>),
/// <c>SodiumTopOrdersWitness</c>, the one-hole block on seven graphs from two to six nuclei and the spins ½ on three
/// (<c>simulations/sodium_top_orders.py</c>), both also at unequal up and down rates (the one-bit form at one to three
/// nuclei, the hole on three graphs, no spins ½ there), <c>SodiumTwoHolesWitness</c>, the block of order 3n − 2, two
/// holes, read in C# alone, <c>SodiumTurnMirrorWitness</c>, the whole generator at J₀ = 0 under one factor per nucleus, a turn about I_z or
/// ZZ, <c>SodiumMomentWordsWitness</c>, the odd centred moments as sums over closed walks (its child
/// <c>SodiumMomentDistanceWitness</c> at three nuclei, <c>simulations/sodium_chain_odd_moments_by_distance.py</c>), and
/// <c>SodiumUnequalRatesWitness</c>, the
/// mirror at unequal rates (<c>simulations/sodium_chain_unequal_rates.py</c>), with its children <c>SodiumZTurnsWitness</c>
/// and <c>SodiumSharpSubspacesWitness</c> (the turns about Z on single bits, and the sharp subspaces under the full coupling at
/// zero splitting at two nuclei, exactly over ℚ(i)). The root gates the first two children's builders
/// against the root's generator, entry by entry after a diagonal similarity (the root's gate 9).</para></summary>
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

    /// <summary>The rate at which each level of one nucleus is left, Σ_{q = ±1, ±2} r_q·|⟨m + q|T₂q|m⟩|², in the order 3/2, 1/2,
    /// −1/2, −3/2: 3(r₋₁ + r₋₂), 3(r₊₁ + r₋₂), 3(r₋₁ + r₊₂), 3(r₊₁ + r₊₂), r₊q and r₋q the rates of the raising and
    /// the lowering jump. Each level has one exit by each pair, T₂,±₁ being zero on the central transition, so at equal
    /// rates every level is left at 3(J₁ + J₂). Summed over the nuclei it is the diagonal K of the lemma at any rates,
    /// S·L·S⁻¹ = −L + 2·L_{J₀} − {K, ·} for a real H commuting with Q (<c>experiments/nmr/THE_SODIUM_CHAIN_UNEQUAL_RATES.md</c>, "Unequal up and down rates").</summary>
    public static BigRational[] EscapeRates(QuadrupolarRates r)
    {
        ArgumentNullException.ThrowIfNull(r);
        BigRational R(int q) => r.ByOrder(q);
        return new[] { 3 * (R(-1) + R(-2)), 3 * (R(1) + R(-2)), 3 * (R(-1) + R(2)), 3 * (R(1) + R(2)) };
    }

    /// <summary>2s_B at any rates, 3·Σ_k Σ_{q = 1, 2}(r₊q,k + r₋q,k) + 6·Σ_{k∈B} J₀,k, twice the distance of the centre −s_B,
    /// each jump pair at the mean of its two rates. For an H that commutes with Q and every ZZ_k and keeps the coherence order, each
    /// piece with bright set B (one coherence order) has, through S_IZ, the spectrum λ ↦ −λ̄ − 2s_B of its image in the chain
    /// with every pair's two rates exchanged and J₀ kept, and pairs with itself, λ ↦ −λ − 2s_B, through S_XY and ρ ↦ ρ† when H
    /// is even under the spin flip F; at equal
    /// rates the value of the overload on (J₀, J₁, J₂) tuples.</summary>
    public static BigRational TwiceCentre(IReadOnlyList<QuadrupolarRates> rates, int brightMask)
    {
        ArgumentNullException.ThrowIfNull(rates);
        var s = BigRational.Zero;
        for (int k = 0; k < rates.Count; k++)
        {
            foreach (int q in new[] { 1, -1, 2, -2 }) s += 3 * rates[k].ByOrder(q);
            if ((brightMask >> k & 1) != 0) s += 6 * rates[k].J0;
        }
        return s;
    }

    public SodiumChainMirrorLadderClaim(Spin32QuadrupolarMirrorsClaim nucleus, PalindromeTwoEndCountClaim twoEndCount)
        : base(
            "Coupled spin-3/2 nuclei, each a qubit pair with its own quadrupolar relaxation (in the Redfield picture with each pair's " +
            "two jumps at one rate except where stated, secular in the Larmor frequency with each nucleus's splitting kept whole): for a real H commuting with " +
            "Q = ⊗ZZ_k, S(ρ) = Q·ρᵀ gives S·L(J₀)·S⁻¹ = −L(−J₀) − 6Σ_k(J₁,k + J₂,k); if H commutes with every ZZ_k, the part " +
            "with bright set B pairs about −s_B, s_B = 3Σ_k(J₁,k + J₂,k) + 3Σ_{k∈B} J₀,k; with equal splittings and identical rates the ladder holds " +
            "on the sharp subspaces K_m; the full secular dipolar coupling breaks S at its √3 strings and, at J₀ = 0 with J₁, J₂ > 0 on every nucleus, the " +
            "global mirror, which at J₀ = 0, each pair at one rate, comes back by a turn about the total I_z with J₁ = 0 on every nucleus or J₂ = 0 on every nucleus and, under a·I_zI_z + b·(I₊I₋ + I₋I₊), by one factor per nucleus (a turn, or ZZ on a nucleus no flip-flop touches) wherever every component of two or more nuclei of the flip-flop graph has J₁ off throughout or J₂ off throughout; while the invariant part of the √3 coupling's two-sided kernel inside each rung's cells pairs about that rung; " +
            "Z strings on one or two bits give, in Souza et al.'s labelling and on each block of the bits' coherence orders, a " +
            "constant plus one 2 × 2 per bit in a population letter; and under couplings a·I_zI_z + b(I₊I₋ + I₋I₊), the full dipolar one " +
            "included, the 2n cells of order 3n − 1, one hole, are, for nuclei that share one offset and the rates J₀ and J₁, one " +
            "2 × 2 per vector of an eigenbasis of a matrix K over the nuclei; at unequal up and down rates S·L·S⁻¹ = −L + 2L_J₀ − {K, ·}, K the " +
            "levels' escape rates (H real, commuting with Q), S being F137's shift S_IZ on the bits, which carries L, for any H commuting with Q, onto −L′† − c with L′ the chain at the exchanged rates and J₀ reversed, followed by the transpose, and the spin flip brings " +
            "the rates back, so for an H commuting with Q and every ZZ_k and even under the flip m ↦ −m or odd under the flip and the transpose together, the ladder holds at any rates, " +
            "each jump pair at the mean of its two rates; " +
            "both factorizations survive with an " +
            "arrow in each population bit's 2 × 2 (the hole for nuclei that share one offset, J₀ and both J₁ rates), and where a " +
            "conditional shift meets an arrow that 2 × 2 loses its exceptional point",
            Tier.Tier1Derived,
            "experiments/nmr/THE_SODIUM_CHAIN.md + docs/ANALYTICAL_FORMULAS.md (F167, the index entry)")
    {
        Nucleus = nucleus ?? throw new ArgumentNullException(nameof(nucleus));
        TwoEndCount = twoEndCount ?? throw new ArgumentNullException(nameof(twoEndCount));
    }

    public override string DisplayName =>
        "F167: the sodium chain, a ladder of mirrors one rung per set of bright nuclei";

    public override string Summary =>
        "S(ρ) = (⊗ZZ_k)·ρᵀ maps the chain onto its J₀-reversed image whenever H is real and commutes with ⊗ZZ_k, each pair's two jumps at one rate, S·L(J₀)·S⁻¹ = −L(−J₀) − 6Σ(J₁ + J₂); brightness-keeping " +
        "couplings give one centre −s_B per bright set, the equal-splitting flip-flop leaves it on K_m for identical rates with each pair's two jumps at one rate, the full dipolar " +
        $"coupling breaks the map at its √3 strings; under Z strings on one or two bits L is, in Souza et al.'s labelling, a constant " +
        $"plus one 2 × 2 per bit in a population letter on each block of the bits' coherence orders; and under couplings " +
        $"a·I_zI_z + b(I₊I₋ + I₋I₊) with one offset " +
        $"and J₀, J₁ the same on every nucleus the cells of order 3n − 1 are one 2 × 2 per vector of an eigenbasis of K; at unequal up and " +
        $"down rates the price for a real H commuting with ⊗ZZ_k is the anticommutator {{K, ·}} with K now the levels' escape rates, F137's S_IZ " +
        $"carries the chain, for any H commuting with ⊗ZZ_k, onto the reflection of the chain at the exchanged rates " +
        $"with J₀ reversed, read in the Heisenberg picture, and the spin flip brings the rates back, " +
        $"the ladder holding at any rates, each jump pair at the mean of its two rates, for an H commuting with every ZZ_k and even under the flip or odd under the flip and the transpose together " +
        $"({Tier.Label()}; live witness: inspect --root sodiumchain)";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("the lemma",
                summary: "each pair's two jumps at one rate, H real, [H, Q] = 0: S·L(J₀)·S⁻¹ = −L(−J₀) − 6Σ_k(J₁,k + J₂,k); the transpose reverses −i[H, ·], Q keeps it; " +
                         "a string jump P commuting with Q (ZZ_k) is kept, one anticommuting (ZX, ZY, XI, YI) is reflected at −2γ; any n, any graph");
            yield return new InspectableNode("the ladder",
                summary: "each pair's two jumps at one rate, [H, ZZ_k] = 0 for every k: P_k commutes with L, and the part with bright set B pairs about −s_B, " +
                         "s_B = 3Σ_k(J₁,k + J₂,k) + 3Σ_{k∈B} J₀,k; identical rates: n + 1 rungs 3J₀ apart, the parent's two at n = 1; " +
                         "the Ising coupling and the dipolar coupling truncated by unequal splittings (|ω_Q,1| ≠ |ω_Q,2|, both non-zero, equal offsets) qualify");
            yield return new InspectableNode("equal splittings and the full coupling",
                summary: "equal splittings: the satellite flip-flop keeps Q, moves m by 0 or ±2, and, for identical rates with each pair's two jumps at one rate, K_m pairs about −s_m; the full " +
                         "secular dipolar coupling: eight √3 strings anticommuting with Q break S, the global mirror about −σ breaks at " +
                         "J₀ = 0 with J₁, J₂ > 0 on every nucleus (F158), and holds again at J₀ = 0 where J₁ = 0 on every nucleus or J₂ = 0 on every nucleus, each pair at one rate, by S(ρ) = U·ρᵀ with U = e^{iθ·I_z,tot} " +
                         "(θ = π, ⊗IZ up to a phase, at J₂ = 0; θ = π/2 at J₁ = 0) carrying L onto −L − 2s, s = 3Σ_k(J₁,k + J₂,k), for any real H keeping the total magnetic " +
                         "number; and at J₀ = 0 under a·I_zI_z + b·(I₊I₋ + I₋I₊), each pair at one rate, by U = ∏_k U_k, U_k = e^{iθ_k·I_z,k} (π where J₁ is on, ±π/2 where J₂ is, one angle per component) or ZZ_k on a nucleus no flip-flop touches, wherever every component of two or more nuclei of the flip-flop graph has J₁ off throughout or J₂ off throughout " +
                         "(on the pair with J₂ alone on one nucleus, J₁ alone on the other and b ≠ 0, Tr(L − μ)⁷ ≠ 0 about the mean at the point read, so no element pairs that spectrum there), live in SodiumTurnMirrorWitness; " +
                         "the odd centred moments are sums over closed walks, with each pair of jumps at one rate p₃ = 9·16ⁿ·Σ_k J₀,k·q_k² (q_k the coefficient of ZZ_k) for couplings whose strings act on two nuclei and, at J₀ = 0 on that pair, p₃ = p₅ = 0 and p₇ = 7838208·b⁴·J₂·J₁² ≠ 0 (7838208 = 7·12·4·(3/2)³·(48√3)², a sum over 336 words of seven terms, all of one value), so that spectrum is palindromic about no centre at any point of the case, live in SodiumMomentWordsWitness; at J₀ = 0 under a·I_zI_z + b·(I₊I₋ + I₋I₊) on any graph, every nucleus carrying the J₁ jumps alone, the J₂ jumps alone or none, every odd p_k below p_{4d+3} vanishes, d the smallest length of a path from a J₂ nucleus to a J₁ nucleus over the bonds with b ≠ 0, and p_{4d+3} is never negative at positive rates, and positive where a single shortest path joins some pair at that distance; at three nuclei p₁₁ = 12209121239040·b₀₁⁴·b₁₂⁴·J₂·J₁² on the chain with J₂ on nucleus 0, J₁ on nucleus 2 and no rate on nucleus 1 (the three-nuclei readings live in its child SodiumMomentDistanceWitness, modulo a prime at one point, and 12209121239040 exactly as a count of walks); for identical rates with each pair's two jumps at one rate, U_m inside the √3 coupling's two-sided kernel and the m-bright cells pairs about −s_m, and K₀ does not pair about −s₀ when J₁, J₂ > 0 and the coupling is on");
            yield return new InspectableNode("the Ising coupling: one 2 × 2 for each bit",
                summary: "in Souza et al.'s labelling the relaxation keeps every bit's coherence order; with H of Z strings on one or two " +
                         "bits L on each block of fixed bit orders is a constant plus one 2 × 2 per bit in a population letter, in its letters I and Z " +
                         "M_b = −diag(h_I, h_Z) − i·c_b·[[0, 1], [1, 0]], c_b = 2·Σ_a β_ab·s_a the conditional shift of the bits in a " +
                         "coherence letter; derived for any n and any graph, live at one to three nuclei in SodiumIsingChainWitness");
            yield return new InspectableNode("the top coherence orders: one hole",
                summary: "under couplings a_jk·I_zI_z + b_jk(I₊I₋ + I₋I₊), the full dipolar one included, and splittings q_k·ZZ_k: the cell " +
                         "of order 3n is an eigenoperator; with one offset ω and J₀, J₁ the same on every nucleus the 2n cells of order " +
                         "3n − 1 are one 2 × 2 per vector of an eigenbasis of K = diag(2q_k) + (3/2)diag(Σ_j a_jk) − 3(b_jk), κ its eigenvalue, eigenvalues " +
                         "−s_B − i(3n − 1)ω ± √(9J₁² − κ²) for one bright nucleus, an exceptional point at |κ| = 3J₁ (J₁ > 0, the J₁ pair at one rate); spins ½ " +
                         "under XXZ couplings, one field, X and Y jumps at one rate and Z jumps at one rate, the same on every site, carry " +
                         "the same form one step from the corner cell |0…0⟩⟨1…1|; derived " +
                         "for any n and any graph, live on seven graphs from two to six nuclei and three of spins ½ in SodiumTopOrdersWitness; " +
                         "one order lower, n(2n + 1) cells of two holes: with each pair of jumps at one rate and one offset the block's spectrum " +
                         "is closed under a horizontal mirror (through X ↦ (FXF)†, F the flip), and at J₀ = 0 the block pairs about its mean under " +
                         "the Ising coupling and the equal-splitting truncation while under the full coupling with J₁, J₂ > 0 its fifth centred " +
                         "moment does not vanish at the points read and with J₁ = 0 on every nucleus or J₂ = 0 on every nucleus it pairs, by the turn about the total I_z; with each pair of jumps at one rate three pieces stay closed: the staggered " +
                         "doublons (two holes on one nucleus and one side, signs alternating along the bonds with b ≠ 0), a 2 × 2 at " +
                         "−s_B − i(3n − 2)ω for one nucleus B with (λ − mean)² = 9J₂² − c², c_j = 2q_j + 3Σ_l a_jl, where the bonds with b ≠ 0 " +
                         "form a bipartite graph and c_j, J₀, J₂ and the offset agree on every nucleus; each nucleus's doublons under the " +
                         "equal-splitting truncation, at any couplings per bond and rates per nucleus; and, with J₀, J₁ and the offset the same on every nucleus, Σ X_jl·|ket hole j⟩⟨bra hole l| " +
                         "with X antisymmetric and commuting with K, at −s_B − i(3n − 2)ω for two nuclei B, which exists where K has a repeated eigenvalue; " +
                         "live in SodiumTwoHolesWitness");
            yield return new InspectableNode("unequal up and down rates",
                summary: "every pair's raising and lowering jump at rates r₊q, r₋q of their own: for a real H commuting with Q, " +
                         "S·L·S⁻¹ = −L + 2L_J₀ − {K, ·}, K diagonal, the rate at which each level is left (EscapeRates: 3(r₋₁ + r₋₂), 3(r₊₁ + r₋₂), " +
                         "3(r₋₁ + r₊₂), 3(r₊₁ + r₊₂) at 3/2, 1/2, −1/2, −3/2), a number at equal rates; read on the bits S is F137's shift S_IZ " +
                         "followed by the transpose, S_IZ(ρ) = ρ·Q giving −L′† − c for any H commuting with Q, L′ with every jump replaced by its adjoint and J₀ " +
                         "reversed; the spin flip F, m ↦ −m, brings the rates back and reverses every term " +
                         "of H odd under the flip, so F137's S_XY gives −L(−J₀; F·H·F)† − c, and where H commutes with Q, with every ZZ_k and with F each " +
                         "bright-set part pairs about −s_B (TwiceCentre on the rates), each jump pair at the mean of its rates, and where H also keeps " +
                         "the coherence order each piece of one order and one bright set pairs too, under one common offset ω about −s_B − iωP, P the piece's coherence order; for an H that commutes with Q and every ZZ_k with F·Hᵀ·F = −H, a real H odd under F among them, the transpose after S_XY gives −L(−J₀; H)† − c, the parts pairing as well and, where H keeps the order, every piece in the parent's form; turns Θ about Z on single bits widen both classes, to Θ·F·H·F·Θ† = H and Θ†·F·Hᵀ·F·Θ = −H; the Kronecker sum survives under Z strings on one or two bits, and " +
                         "the one hole under its couplings (R = −3[[r₋₁, r₊₁], [r₋₁, r₊₁]] in the order bra hole, ket hole, for nuclei sharing one offset, J₀ and both J₁ rates), an arrow " +
                         "3(r₊q − r₋q) in each population bit's 2 × 2; where a conditional shift meets an arrow that 2 × 2 loses its exceptional " +
                         "point, and its two eigenvalues their mirror across the vertical line; live: the price form, the " +
                         "exchanged form through S, S_XY and, for Z strings of odd length, the transpose after S_XY, in SodiumUnequalRatesWitness, the turns about Z in its child SodiumZTurnsWitness, the factorizations in SodiumIsingChainWitness and " +
                         "SodiumTopOrdersWitness, the latter also the hole's δ² where its exceptional point was");
        }
    }
}
