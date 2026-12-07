using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;
using K = RCPsiSquared.Core.Numerics.Cyclotomic24;
using KM = RCPsiSquared.Core.Numerics.Cyclotomic24Matrix;
using GM = RCPsiSquared.Core.Numerics.GaussianRationalMatrix;
using Mat = RCPsiSquared.Core.Numerics.Cyclotomic24[,];

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The experiment in strings, live: the section of that name in
/// <c>experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md</c> (F167), read for one spin 3/2 in Souza et al.'s labelling
/// |3/2⟩, |1/2⟩, |−1/2⟩, |−3/2⟩ = |00⟩, |01⟩, |10⟩, |11⟩ (the first bit high), exactly over ℚ(ζ₂₄)
/// (<see cref="Cyclotomic24"/>: i, √2, √3 and every phase that is a multiple of 15°), the spin operators built from the
/// spin formula first (the turn about z from I_z) and the generator taken from the shared builder in Core. A child of
/// <see cref="SodiumTwoMirrorsWitness"/>; the page's verifier (<c>simulations/sodium_two_mirrors.py experiment</c>)
/// holds the twelve statements the first twelve gates read, in sympy (φ a symbol, time functions, the Theodolite's echo),
/// the statement the fourteenth reads, and the fifteenth's with its symbolic maps, characteristic polynomials and
/// fast-exchange series beside it.
///
/// <para>How "every φ" is read without a symbol: each identity in a pulse's phase φ is a Laurent polynomial in
/// e^{iφ} (the turn about z alone in e^{iφ/2}, read in ψ = φ/2) whose exponents span at most 13 values, and the
/// witness checks it at 24 points of the circle (φ at the multiples of 15°, for the turn about z ψ there and so φ at the
/// multiples of 30°), more points than the span, so it holds at every φ.
/// The turn's global phase e^{−3iφ/2} is dropped where only a conjugation by it enters. How "every splitting and
/// offset" is read: the shared builder is linear in (J₀, J₁, J₂, q, ω) by construction (H = q·ZZ + ω·I_z, each jump's
/// dissipator scaled by its J), guarded at two generic points, so a linear statement read at the five unit points holds
/// at every point. Those statements involve only the diagonal H and the jumps, so they do not test the builder's vec
/// order or the sign of H; the parent witness and Core's tests do. Time-dependent forms are read as amplitudes on the rates, not as
/// functions of t. Ranks over the field are read through the regular representation (<see cref="Cyclotomic24Matrix.Rank"/>).</para>
///
/// <para>The first twelve gates, as the verifier's twelve claims: the labelling, the coherence order, unitality and the thermal
/// source, the inversion recovery, the turn about z, the phase cycle, the 180° pulse, the echo, the 180° pulse in the
/// page's bits, the 90° pulse, the receiver, the pools. One of the verifier's readings stays there: the Theodolite's
/// letter layer reading the echo (its Python twin, <c>cube_letters.py</c>; Diagnostics reaches neither MirrorWorld nor the
/// Python cube tools), which this witness replaces by superoperator identities on the strings. The pools' heights and arrow are named as
/// <c>LetterCube</c>'s reading of a one-site jump on the page and run by neither. The verifier's phases π/5 and π/7 lie
/// in no field here; the witness reads the 24 phases instead.</para>
///
/// <para>A thirteenth gate is <c>experiments/nmr/SODIUM_ONE_POOL_OR_MORE.md</c>'s: one pool's ratio 4/3 of the longitudinal to
/// the transverse triple-quantum amplitude, each over its own single quantum, read as that page's coefficient count, one
/// pathway each, through squared norms compared in the field (at 90° they are rational, where the norms are not), at 90°
/// (the factors also at 60°, as their control) and, for the ratio, at 30°, 60°, 120° and 150°; that page's Part 8 holds each count at 90° and their ratio at every angle strictly between 0°
/// and 180° in sympy, and simulates the two sequences.</para>
///
/// <para>A fourteenth gate reads the page's two scans: One Sodium Pool or More's cycle PC2, the first 90° pulse at ±135°
/// about its phase step with the receiver fixed, as one common turn times the mean over {1, the turn at 270°}, a map on
/// what the pulse makes of the quiet edge; its weights on the strings, the far edge's combinations and the factor's own
/// weights (1 ± i)/2 on the orders 1 and 3; the 180° factor keeping the strings whose second letter is I or Z; why it is no
/// projector (among the 24 turns the mean over {1, h} is idempotent exactly where Ad(h)² = 1, and a Hadamard, no Pauli
/// string, is one too); and what a step of 150° leaves. The verifier holds the same, the turns with Ad(h)² = 1 solved for
/// and the step error a symbol.</para>
///
/// <para>A fifteenth gate reads a spin whose densities, splitting and offset depend on which of two exchanging pools it
/// sits in, on the cells a pool label carries: the label's Z times S carrying L to −L minus a shift that is one number on
/// each pool and sector, one shift on a whole sector exactly where the pools' numbers agree, the two-state reflection
/// times S on a sector where the pools act alike, the label-summed state, one dark coherence's 2 × 2 and, at eleven points,
/// the bright order blocks' and the populations' verdicts against the classification, read off the block
/// ⊕L_c + W ⊗ 1 assembled from Core's one-pool generators, exact over ℚ(i) at points. The verifier derives the block from the full generator of
/// label and spin, reads both conditions (the second also up to a constant), the two pairings neither map carries and the
/// classification with every parameter a symbol (the dark sector's last step an inequality the page proves), the dark sector's eight
/// closed 2 × 2s, the 2 × 2's exceptional point and the fast-exchange series; these stay there.</para>
///
/// <para>Typed home <see cref="Core.Symmetry.Spin32QuadrupolarMirrorsClaim"/>.</para></summary>
public sealed class SodiumExperimentInStringsWitness : IInspectable
{
    private const int Levels = 4;
    private const int Phases = K.Order;                      // the 24 phases k·15°

    private static readonly string[] Labels =
        "IXYZ".SelectMany(a => "IXYZ".Select(b => $"{a}{b}")).ToArray();

    // ===== gate 1: the labelling =====
    /// <summary>The page's bits a (outer/inner) and b (the sign of m) are Souza et al.'s through a CNOT and a swap,
    /// b = bit 1, a = bit 1 XOR bit 2, a written first: I_z = Z_b + Z_a·Z_b/2 and ZZ (∝ T₂₀) goes to Z_a.</summary>
    public bool LabellingReproducesIz { get; }
    /// <summary>Every string goes to one string with a sign ±1 (as under any relabelling of the four levels), the seven
    /// images the page lists among them.</summary>
    public bool LabellingSignedImages { get; }
    /// <summary>How many of the 15 strings besides II land on another k_Z (8).</summary>
    public int StringsMovedInKz { get; }
    /// <summary>The control: with a and b assigned the other way round I_z is not reproduced.</summary>
    public bool WrongAssignmentFails { get; }
    public bool LabellingHolds => LabellingReproducesIz && LabellingSignedImages && StringsMovedInKz == 8 && WrongAssignmentFails;

    // ===== gate 2: the coherence order =====
    /// <summary>On all sixteen cells |m⟩⟨m′|: p = 2v₁ + v₂ (p read off I_z), every string of the cell at the letter cube's
    /// k_Z = |v₁| + |v₂|, and the bits' popcount difference (bra minus ket) v₁ + v₂ (an identity of z = 1 − 2·bit), with
    /// v_i = (z_i − z_i′)/2.</summary>
    public bool OrderIsWeightedBitOrders { get; }
    /// <summary>The control: the weights the other way round, p = v₁ + 2v₂, fail.</summary>
    public bool SwappedWeightsFail { get; }
    /// <summary>In the page's bits the bits' orders do not fix p: the v carrying two orders are exactly (±1, 0) and (0, ±1).</summary>
    public bool PageBitsDoNotFixOrder { get; }
    public bool CoherenceOrderHolds => OrderIsWeightedBitOrders && SwappedWeightsFail && PageBitsDoNotFixOrder;

    // ===== gate 3: unitality and the thermal source =====
    /// <summary>The generator is linear in (J₀, J₁, J₂, q, ω): at two generic points it is the sum of the unit points' (a
    /// guard on the builder, which is linear by construction).</summary>
    public bool GeneratorLinear { get; }
    /// <summary>L(II) = 0 and Tr L(S) = 0 for every string, at the five unit points, so at every point.</summary>
    public bool UnitalAndTracePreserving { get; }
    /// <summary>The control: amplitude damping on bit 1, read through the same superoperator route, keeps every string's
    /// trace and moves the identity.</summary>
    public bool AmplitudeDampingMovesIdentity { get; }
    /// <summary>−L(I_z) = 6J₂·ZI + 3J₁·IZ at every point, so a relaxation toward (1 + ε·I_z)/4 has the source
    /// (ε/4)(6J₂·ZI + 3J₁·IZ), F120's form.</summary>
    public bool ThermalSourceHolds { get; }
    public bool UnitalityHolds => GeneratorLinear && UnitalAndTracePreserving && AmplitudeDampingMovesIdentity && ThermalSourceHolds;

    // ===== gate 4: the inversion recovery =====
    /// <summary>ZI and IZ are eigenoperators at −6J₂ and −6J₁ at every point.</summary>
    public bool LongitudinalEigenoperators { get; }
    /// <summary>The rank-3 population T₃₀ ∝ 2·IZ − ZI in units of the equilibrium magnetization's rank-1 amplitude, as
    /// amplitudes on (1, e^{−6J₂t}, e^{−6J₁t}): from −I_z toward +I_z, and for the deviation −I_z (a saturation
    /// recovery, or the same inverted start at the model's infinite temperature).</summary>
    public IReadOnlyList<BigRational> InversionAmplitudes { get; }
    public IReadOnlyList<BigRational> SaturationAmplitudes { get; }
    public bool InversionRecoveryHolds { get; }

    // ===== gate 5: the turn about z =====
    /// <summary>e^{−iφI_z} = e^{−iφZ} ⊗ e^{−iφZ/2} at every φ, the cell |m⟩⟨m′| turned by e^{−i(2v₁ + v₂)φ}, and at 90°
    /// the Weyl clock matrix Z ⊗ diag(1, i) times e^{−3iπ/4}; the control (weights swapped) fails.</summary>
    public bool TurnFactorsInSouzaBits { get; }
    /// <summary>In the page's bits the turn is e^{−iφZ_b}·(cos(φ/2) − i·sin(φ/2)·Z_a·Z_b) at every φ.</summary>
    public bool TurnFormInPageBits { get; }
    /// <summary>Its operator Schmidt rank in the page's bits at φ = 30°·k, k = 0 … 23.</summary>
    public IReadOnlyList<int> TurnRanksInPageBits { get; }
    public bool TurnHolds => TurnFactorsInSouzaBits && TurnFormInPageBits
        && TurnRanksInPageBits.Select((r, k) => r == (k % 6 == 0 ? 1 : 2)).All(b => b);

    // ===== gate 6: the phase cycle =====
    /// <summary>n uniform steps 2πk/n weighted by e^{ip₀φ_k} keep the pathways with p′ − p ≡ p₀ (mod n) and remove the
    /// rest, n = 1 … 8, read in ℤ[ζ_n] (<see cref="CyclotomicRing"/>).</summary>
    public bool CycleKeepsResidue { get; }
    /// <summary>A pulse's phase turned by φ multiplies each pathway p → p′ by e^{−i(p′ − p)φ} (the 90° pulse, every φ, an
    /// identity of the conjugation by a diagonal turn; the control with the opposite sign fails), and the turned pulse is
    /// the pulse built about its own axis by Sylvester's formula, at all 24 phases.</summary>
    public bool PathwayPhase { get; }
    /// <summary>Run on the spin: eight steps of the 90° pulse on T₃₀ keep exactly the part at p₀ = 3, 1 or 2, an equality
    /// any pulse obeys by the selection rule; what the spin adds is which parts are there, none at order 2 and some at 3
    /// and 1. The control, two steps, keeps more than the order 1.</summary>
    public bool EightStepsOnTheSpin { get; }
    public bool PhaseCycleHolds => CycleKeepsResidue && PathwayPhase && EightStepsOnTheSpin;

    // ===== gate 7: the 180° pulse =====
    /// <summary>The ideal 180° pulse at phase φ is i·(X·e^{2iφZ}) ⊗ (X·e^{iφZ}) at every φ, and at all 24 phases the pulse
    /// built about its own axis; anti-diagonal with entries of modulus 1, so |m⟩⟨m′| goes to |−m⟩⟨−m′| at every φ.</summary>
    public bool Pulse180IsAProduct { get; }
    /// <summary>It keeps every string on its k_Z at every φ.</summary>
    public bool Pulse180KeepsKz { get; }
    /// <summary>At 0° and 90° every string goes to ± itself; the control, 45°, moves strings onto other strings.</summary>
    public bool Pulse180SignedAtQuarterTurns { get; }
    /// <summary>The 90° pulse does not keep k_Z: IZ goes to XY.</summary>
    public bool Pulse90MovesKz { get; }
    public bool Pulse180Holds => Pulse180IsAProduct && Pulse180KeepsKz && Pulse180SignedAtQuarterTurns && Pulse90MovesKz;

    // ===== gate 8: the echo =====
    /// <summary>The 180° pulse at 0°, as the sandwich ρ ↦ RρR†, reverses the offset ZI + IZ/2 and keeps the splitting ZZ
    /// (both read from Core's <see cref="Spin32Strings.Hamiltonian"/>).</summary>
    public bool EchoReversesOffsetKeepsSplitting { get; }
    /// <summary>None of the sixteen plain sandwiches ρ ↦ AρB with A, B products of one-site invertible diagonal or
    /// anti-diagonal factors reverses offset and splitting together (on a diagonal H such a factor acts by its kind alone, so I and X
    /// represent every kind).</summary>
    public bool NoPlainSandwichReversesBoth { get; }
    /// <summary>ρ ↦ ρᵀ reverses the offset and the splitting, each and together (as it reverses every real symmetric H,
    /// (−i[H, ρᵀ])ᵀ = i[Hᵀ, ρ]), and is no pulse: its Choi matrix, built from it, has the eigenvalue −1 (a pulse's is
    /// positive).</summary>
    public bool TransposeReversesBothAndIsNoPulse { get; }
    public bool EchoHolds => EchoReversesOffsetKeepsSplitting && NoPlainSandwichReversesBoth && TransposeReversesBothAndIsNoPulse;

    // ===== gate 9: the 180° pulse in the page's bits =====
    /// <summary>Operator Schmidt ranks in the page's bits at 0°, 90°, 30°, 45°; the gate also reads the pulse there as
    /// i·IX at 0° and −i·ZY at 90°.</summary>
    public IReadOnlyList<int> Pulse180RanksInPageBits { get; }
    public bool Pulse180PageBitsHolds { get; }

    // ===== gate 10: the 90° pulse =====
    /// <summary>I_z → −I_y, ZI → −(√3/2)·IY − YX/2, and T₃₀ onto the orders +3 and −3 with the squared fraction 5/16 at each;
    /// with them the turn without its phase factoring in Souza et al.'s bits at the 24 phases, which carries the pulse's
    /// operator Schmidt rank to every phase.</summary>
    public bool Pulse90Images { get; }
    /// <summary>Operator Schmidt rank in Souza et al.'s bits, at 0° and 15° (every phase by the factoring turn).</summary>
    public IReadOnlyList<int> Pulse90RanksInSouzaBits { get; }
    /// <summary>In the page's bits at 0°, 30°, 45°, 90°.</summary>
    public IReadOnlyList<int> Pulse90RanksInPageBits { get; }
    public bool Pulse90Holds => Pulse90Images && Pulse90RanksInSouzaBits.SequenceEqual(new[] { 4, 4 })
        && Pulse90RanksInPageBits.SequenceEqual(new[] { 2, 4, 4, 4 });

    // ===== gate 11: the receiver =====
    /// <summary>I₊ = √3·(I ⊗ |0⟩⟨1|) + 2·(|0⟩⟨1| ⊗ |1⟩⟨0|), its cells at v = (0, 1) (entry √3) and (1, −1) (entry 2),
    /// squared norms 6 : 4.</summary>
    public bool ReceiverCells { get; }
    /// <summary>Tr(I₊·ρ) sees I₋ and the rank-1 part a 90° pulse makes of I_z; T₂,₋₁ and T₃,₋₁ (rank and order read
    /// here), and all a 90° pulse carries from T₃₀, are invisible.</summary>
    public bool ReceiverReadsRankOne { get; }
    /// <summary>At zero splitting and offset the satellite and central parts of T₃,₋₁ are eigenoperators at
    /// −3(J₀ + J₁) and −3(J₁ + J₂) at every density, with the amplitudes ±√6/5 on T₁,₋₁ (both unit norm), cancelling
    /// where the rates meet, J₀ = J₂.</summary>
    public bool RelaxationCarriesRankThree { get; }
    /// <summary>The splitting ZZ carries T₃,₋₁ into ZX, ZY at first order (invisible) and into view at second; the dynamic
    /// shift −3K₂·ZI − 3K₁·IZ (Core's <see cref="Spin32Strings.Hamiltonian"/>) into view at first order,
    /// 48√3·(2K₁ − K₂).</summary>
    public bool SplittingAndShiftInView { get; }
    /// <summary>Operator Schmidt rank of I₊: in Souza et al.'s bits, in the page's bits.</summary>
    public IReadOnlyList<int> ReceiverRanks { get; }
    public bool ReceiverHolds => ReceiverCells && ReceiverReadsRankOne && RelaxationCarriesRankThree && SplittingAndShiftInView
        && ReceiverRanks.SequenceEqual(new[] { 2, 3 });

    // ===== gate 12: the pools =====
    /// <summary>The label's Pauli-transfer matrix under |1⟩⟨0| at (1 − f₀)·k and |0⟩⟨1| at f₀·k: X and Y at −k/2, Z at
    /// −k, the arrow from I to Z k·(2f₀ − 1), at every f₀ and k (linear in the two rates, read at unit rates).</summary>
    public bool PoolTransferMatrix { get; }
    /// <summary>The fractions are the steady state (read at five f₀, a quadratic in f₀), so ⟨Z_label⟩ = 2f₀ − 1; the rates
    /// swapped do not keep them.</summary>
    public bool PoolSteadyState { get; }
    public bool PoolsHold => PoolTransferMatrix && PoolSteadyState;

    // ===== gate 13: the two triple quanta (One Sodium Pool or More's 4/3) =====
    /// <summary>The longitudinal triple quantum over its single quantum, one pathway each as that page's count reads them:
    /// an inversion's deviation from equilibrium along ZI (−2·ZI, decaying at the rate 6J₂; gate 4, conjoined here) turned by a 90° pulse to the order
    /// +3 and by a second to −1, against the equilibrium I_z turned to +1 and to −1, both leaving non-zero as T₃,₋₁ and T₁,₋₁.
    /// The order +3 keeps only the rank-3 part, gate 4's 4/5 per unit of the difference of the two exponentials; the factor
    /// alone does not tell ZI's part from IZ's, gate 4 does (the source's own eigenvalue −6J₂, read here, guards the source as built from ZI). Squared, per
    /// |d|²: 3/8, so √6/4·|d|; with both pulses at 60° another value.</summary>
    public bool LongitudinalTripleQuantum { get; }
    /// <summary>The transverse one, from the start of the decay: I₊'s satellite part (its two satellite cells together), an
    /// eigenoperator at −3(J₀ + J₁) beside its central cell at −3(J₁ + J₂) at zero splitting and offset, turned to +3 and to
    /// −1, against I₊ turned to +1 and to −1 (the factor alone does not tell the satellite part from the central cell, the
    /// eigenoperator check does); the order +3 keeps only the rank-3 part, the page's √6/5 per unit of the
    /// difference of the two exponentials. Squared, per |d|²: 27/128, so 3√6/16·|d|; with both pulses at 60° another value.
    /// The sequence's refocusing pulse is left out: an ideal one turns the order +1 to −1, which leaves the triple over the
    /// single quantum unchanged at every angle β of the two pulses (|d³₃,₋₁/d¹₁,₋₁| = |d³₃,₁/d¹₁,₁|, not read here; One Sodium Pool or More's script reads it, with sign) and with
    /// them at 90° changes neither squared norm.</summary>
    public bool TransverseTripleQuantum { get; }
    /// <summary>The ratio of the two ratios, 4/3. Whatever the acquisition makes of T₃,₋₁ against T₁,₋₁ (the page's d)
    /// divides out, both triple quanta leaving as T₃,₋₁ and both single quanta as T₁,₋₁, one dimension each at spin 3/2; and so
    /// does the angle β the two pulses share in both sequences: at 30°, 60°, 90°, 120° and 150° (three values, each factor
    /// depending on sin β alone; the 90° reading follows from the two factor gates) the quotient of the two squared factors is 16/9, while each factor moves with β (the factor
    /// gates read that at 60°); with the longitudinal pulses at 30° and the transverse ones at 60° it is not 16/9. The first pulse turns each sequence's rank-3 order and its single quantum with d³₃,ₘ and d¹₁,ₘ (m = 0 and +1
    /// here), whose quotient goes as sin²β in each, and the last pulse is shared, so β cancels between the two sequences,
    /// not within either. That page's script reads the ratio at every β strictly between 0° and 180° in sympy.</summary>
    public bool TripleQuantumRatio { get; }
    /// <summary>The squared factors at 90°, per |d|²: longitudinal, transverse, their quotient.</summary>
    public IReadOnlyList<BigRational> TripleQuantumSquares { get; }
    public bool TripleQuantaHold => LongitudinalTripleQuantum && TransverseTripleQuantum && TripleQuantumRatio;

    // ===== gate 14: two scans (One Sodium Pool or More's PC2) =====
    /// <summary>The mean of the conjugations by the turns about z at +135° and −135° is, on all sixteen strings, the
    /// conjugation by the turn at −135° after the mean over {1, the turn at 270°}: one turn common to both scans times
    /// the mean over two elements. The control: with the turn at 90° in place of 270° it is not.</summary>
    public bool TwoScanFactorization { get; }
    /// <summary>With the 90° pulse itself turned in each scan (the receiver fixed), the two scans on II, ZI, IZ and ZZ (the
    /// quiet edge, what the first 90° pulse starts from) equal that mean applied after the unturned pulse; on none of the
    /// twelve other strings do they, so the mean is a map on what the pulse makes of the quiet edge and not on any start.</summary>
    public bool TwoScanOnTheQuietEdge { get; }
    /// <summary>On the strings: the quiet edge at 1, v = (0, ±1) at −1/√2, v = (±1, 0) at 0; on the far edge XX + YY and
    /// XY − YX at −1/√2, XX − YY and XY + YX at +1/√2, while XX alone is no eigenstring; the factor alone, the common turn
    /// left out, weights the order 1 by (1 + i)/2 and the order 3 by (1 − i)/2.</summary>
    public bool TwoScanStringWeights { get; }
    /// <summary>Among the 24 turns about z at k·15° the mean over {1, the turn} is idempotent exactly where the turn's
    /// conjugation squares to the identity, and both happen exactly at k = 0 and 12; at 180° the mean keeps exactly the strings
    /// whose second letter is I or Z (Z dephasing of bit 2 run to its end); the turn at 180° is IZ and the turn
    /// at 270° is Z ⊗ diag(1, −i), each up to the phase the conjugation drops. The control on the reason: the mean over
    /// {1, a Hadamard on bit 2}, an involution proportional to no Pauli string, is idempotent too.</summary>
    public bool TwoScanInvolutionCriterion { get; }
    /// <summary>The k at which the mean over {1, the turn at k·15°} is idempotent, read over k = 0 … 23.</summary>
    public IReadOnlyList<int> TwoScanProjectorTurns { get; }
    /// <summary>A step of 150° in place of 135° leaves 1/2 = sin 30° on the cell |3/2⟩⟨−1/2| (v = (1, 0)), which 135°
    /// sends to 0.</summary>
    public bool TwoScanStepResidual { get; }
    public bool TwoScansHold => TwoScanFactorization && TwoScanOnTheQuietEdge && TwoScanStringWeights
        && TwoScanInvolutionCriterion && TwoScanProjectorTurns.SequenceEqual(new[] { 0, 12 }) && TwoScanStepResidual;

    // ===== gate 15: a spin whose surroundings depend on the pool =====
    /// <summary>On the cells a pool label carries, |c⟩⟨c| ⊗ |m⟩⟨m′| (index 16·c + 4·m + m′), the generator is each pool's
    /// own L_c (its densities, splitting and offset, Core's builder) plus the exchange on the label's populations, W ⊗ 1;
    /// Z ⊗ S, the label's Z (diag(1, −1)) times S(X) = Γ₀·Xᵀ on the spin, carries it to −L minus a shift that is one
    /// number on each pool and sector, 2·(e_c + c₁(c)) on the dark cells of pool c and 2·(e_c + c₂(c)) on its bright cells
    /// (e_c the rate out of pool c, c₁ = 3(J₁ + J₂), c₂ = c₁ + 3J₀), exactly at four points; it fails without the label's
    /// Z and with the bright cells' shift set to the dark one.</summary>
    public bool PoolLabelPriceIdentity { get; }
    /// <summary>One shift on a whole sector carries it under Z ⊗ S exactly where the exit rate plus the pool's own centre on
    /// the sector is the same in both pools, e_c + c₁(c) on the dark sector and e_c + c₂(c) on the bright: both sectors, the dark alone, the bright alone and
    /// neither at the four points.</summary>
    public bool PoolLabelSectorNumbers { get; }
    /// <summary>A second map, at an unequal fraction: where the two pools act alike on a sector, M_W ⊗ S carries it to
    /// −L − (2c + e₀ + e₁), M_W the exact swap of the exchange's steady state and its decaying difference, from the fractions
    /// alone (M_W·W = (−W − (e₀ + e₁))·M_W); it carries both
    /// sectors of identical pools, the dark sector alone where only the splitting differs (the dark cells commute with Γ₀
    /// and do not see it), and neither where the offset differs.</summary>
    public bool PoolLabelAlikeAtAnyFraction { get; }
    /// <summary>For identical pools, at two fractions, the label-summed state evolves as one pool does, and M_W (det −1)
    /// carries the exchange's steady state (e₁, e₀) to a vector whose sum over the label is zero; one dark coherence across
    /// the pools, the central transition and the triple quantum, is a closed 2 × 2 [[d₀, e₁], [e₀, d₁]] of the assembled block,
    /// and its s² = ((d₀ − d₁)/2)² + e₀e₁, read off the block at three points, is e₀e₁ − (p·Δw/2)² where the two cells' total
    /// decay rates agree (Δw the offsets' difference), real where the offsets agree, and not real where both differ, and the
    /// characteristic polynomial keeps the word fence's mirror at the first two points and not at the third. The
    /// rest of the verifier's reading stays there.</summary>
    public bool PoolLabelReceiverAndCoherence { get; }
    /// <summary>The two sectors' classification, read on the bright order blocks and the populations at eleven points (the
    /// dark sector where the offsets differ is the coherence 2 × 2 above; that the two named maps fail at the family points
    /// is the verifier's): the word fence's mirror of each bright order block (the
    /// satellites and the double quantum, two cells per pool) and of the populations' block, read by the characteristic
    /// polynomial over ℚ(i) (Faddeev-LeVerrier) about the block's own centre, agrees at every point and block with the
    /// prediction from the parameters alone: the first condition (exit rate plus own centre the same in both pools), or, for
    /// a bright block, equal offsets and an equal 9J₂² − 4q² (satellites) or 9J₁² − 4q² (double quantum), or, for the
    /// populations, the pools' J₁ and J₂ equal or swapped; the points hold both verdicts, pairs the two named maps do not
    /// carry among them (balanced splittings, both pools at their own exceptional points), a point where one bright block
    /// pairs and the other does not, and three points that tell apart rules a careless prediction could put in place: the
    /// populations' first condition alone, equal dark centres with J₁ and J₂ neither equal nor swapped (no pairing), and
    /// the satellites' Ω² equal in size and opposite in sign (no pairing).</summary>
    public bool PoolLabelClassified { get; }
    /// <summary>A third map, M_sw ⊗ (V⁻¹·S) with M_sw = X·diag(e₀, e₁)·Z on the label: where an order-keeping V carries the two pools' blocks, each
    /// shifted by its own centre, onto each other both ways, it carries the sector to −L − (c(0) + c(1) + k), read at four
    /// points: opposite splittings at equal offsets with each pool its own J₀, V(ρ) = P·ρᵀ·P (P reversing m), both sectors; J₁ and J₂
    /// swapped at equal offsets with their own J₀ and splittings, V the swap of the populations of m = 1/2 and −1/2, the dark
    /// sector; pools that differ only in J₀, V = 1, both sectors; balanced splittings (the first classified point), V the sum
    /// of the pools' bright 2 × 2s each less its mean, its square a nonzero multiple of 1 on each bright order block; it fails
    /// where the second pool's J₂ is moved and where the swapped pools' offsets differ. The general statement is the page's
    /// proof; the cases with every parameter a symbol and the stratum it does not reach (both pools at their own exceptional
    /// point, splittings of one sign, centred blocks that differ) are the verifier's.</summary>
    public bool PoolLabelThirdMap { get; }
    public bool PoolLabelHolds => PoolLabelPriceIdentity && PoolLabelSectorNumbers && PoolLabelAlikeAtAnyFraction
        && PoolLabelReceiverAndCoherence && PoolLabelClassified && PoolLabelThirdMap;

    /// <summary>The field's own control: [[1, √2], [√2, 2]] and [[√3, 3], [1, √3]] have rank 1 over ℚ(ζ₂₄), [[1, √2],
    /// [√2, 3]] rank 2.</summary>
    public bool FieldRankControl { get; }

    public bool AllHold => LabellingHolds && CoherenceOrderHolds && UnitalityHolds && InversionRecoveryHolds && TurnHolds
        && PhaseCycleHolds && Pulse180Holds && EchoHolds && Pulse180PageBitsHolds && Pulse90Holds && ReceiverHolds && PoolsHold
        && TripleQuantaHold && TwoScansHold && PoolLabelHolds && FieldRankControl;

    private readonly Dictionary<string, Mat> _s = new();
    private readonly Mat _iz, _ip, _im, _ix, _iy, _pab, _pwrong;

    public SodiumExperimentInStringsWitness()
    {
        foreach (var l in Labels) _s[l] = KM.FromGaussian(Spin32Strings.Matrix(l));

        // ---- spin 3/2 from the spin formula, I₊|m_k⟩ = a(m_k)·|m_{k−1}⟩, a² = I(I + 1) − m(m + 1)
        var space = SpinSpace.Of(3);
        _iz = KM.Zero(Levels);
        _ip = KM.Zero(Levels);
        for (int k = 0; k < Levels; k++)
        {
            _iz[k, k] = K.FromRational(space.M(k));
            if (k > 0) _ip[k - 1, k] = SqrtOf(space.RaiseSquared(k));
        }
        _im = KM.Transpose(_ip);
        _ix = KM.Scale(KM.Add(_ip, _im), new BigRational(1, 2));
        _iy = KM.Scale(KM.Subtract(_ip, _im), K.I * new BigRational(-1, 2));         // (I₊ − I₋)/(2i)

        _pab = Relabel((b1, b2) => b1 ^ b2, (b1, _) => b1);
        _pwrong = Relabel((b1, _) => b1, (b1, b2) => b1 ^ b2);

        FieldRankControl = KM.Rank(Mat2(K.One, K.Sqrt2, K.Sqrt2, R(2))) == 1
                           && KM.Rank(Mat2(K.Sqrt3, R(3), K.One, K.Sqrt3)) == 1
                           && KM.Rank(Mat2(K.One, K.Sqrt2, K.Sqrt2, R(3))) == 2;

        (LabellingReproducesIz, LabellingSignedImages, StringsMovedInKz, WrongAssignmentFails) = ReadLabelling();
        (OrderIsWeightedBitOrders, SwappedWeightsFail, PageBitsDoNotFixOrder) = ReadOrder();
        (GeneratorLinear, UnitalAndTracePreserving, AmplitudeDampingMovesIdentity, ThermalSourceHolds) = ReadUnitality();
        (LongitudinalEigenoperators, InversionAmplitudes, SaturationAmplitudes, InversionRecoveryHolds) = ReadInversion();
        (TurnFactorsInSouzaBits, TurnFormInPageBits, TurnRanksInPageBits) = ReadTurn();
        (CycleKeepsResidue, PathwayPhase, EightStepsOnTheSpin) = ReadPhaseCycle();
        (Pulse180IsAProduct, Pulse180KeepsKz, Pulse180SignedAtQuarterTurns, Pulse90MovesKz) = ReadPulse180();
        (EchoReversesOffsetKeepsSplitting, NoPlainSandwichReversesBoth, TransposeReversesBothAndIsNoPulse) = ReadEcho();
        (Pulse180RanksInPageBits, Pulse180PageBitsHolds) = ReadPulse180InPageBits();
        (Pulse90Images, Pulse90RanksInSouzaBits, Pulse90RanksInPageBits) = ReadPulse90();
        (ReceiverCells, ReceiverReadsRankOne, RelaxationCarriesRankThree, SplittingAndShiftInView, ReceiverRanks) = ReadReceiver();
        (PoolTransferMatrix, PoolSteadyState) = ReadPools();
        (LongitudinalTripleQuantum, TransverseTripleQuantum, TripleQuantumRatio, TripleQuantumSquares) = ReadTripleQuanta();
        (TwoScanFactorization, TwoScanOnTheQuietEdge, TwoScanStringWeights, TwoScanInvolutionCriterion, TwoScanProjectorTurns,
            TwoScanStepResidual) = ReadTwoScans();
        (PoolLabelPriceIdentity, PoolLabelSectorNumbers, PoolLabelAlikeAtAnyFraction, PoolLabelReceiverAndCoherence,
            PoolLabelClassified, PoolLabelThirdMap) = ReadPoolLabel();
    }

    // ===== gate 14 =====

    private static readonly string[] Quiet = { "II", "ZI", "IZ", "ZZ" };

    private (bool, bool, bool, bool, IReadOnlyList<int>, bool) ReadTwoScans()
    {
        Func<Mat, Mat> AdTurn(int kPhi) => m => Conj(TurnUpToPhase(kPhi), m, unitary: true);
        Func<Mat, Mat> Mean(Func<Mat, Mat> f, Func<Mat, Mat> g) => m => KM.Scale(KM.Add(f(m), g(m)), new BigRational(1, 2));
        Func<Mat, Mat> Id = m => m;
        bool Same(Func<Mat, Mat> f, Func<Mat, Mat> g) => Labels.All(l => KM.AreEqual(f(_s[l]), g(_s[l])));

        var pc2 = Mean(AdTurn(9), AdTurn(-9));                                          // ±135°
        Func<Mat, Mat> Factored(int kH) => m => AdTurn(-9)(Mean(Id, AdTurn(kH))(m));
        bool factor = Same(pc2, Factored(18)) && !Same(pc2, Factored(6));

        var r = R90;
        Func<Mat, Mat> scans = Mean(m => Conj(Phased(r, 9), m, unitary: true), m => Conj(Phased(r, -9), m, unitary: true));
        Mat AfterPulse(Mat m) => pc2(Conj(r, m, unitary: true));
        bool quiet = Quiet.All(l => KM.AreEqual(scans(_s[l]), AfterPulse(_s[l])))
                     && Labels.Where(l => !Quiet.Contains(l)).All(l => !KM.AreEqual(scans(_s[l]), AfterPulse(_s[l])));

        var half = K.Sqrt2 * new BigRational(1, 2);
        var eigen = new Dictionary<string, K>
        {
            ["II"] = K.One, ["ZI"] = K.One, ["IZ"] = K.One, ["ZZ"] = K.One,
            ["IX"] = -half, ["IY"] = -half, ["ZX"] = -half, ["ZY"] = -half,
            ["XI"] = K.Zero, ["YI"] = K.Zero, ["XZ"] = K.Zero, ["YZ"] = K.Zero,
        };
        Mat Comb(string a, int sa, string b, int sb) => KM.Add(KM.Scale(_s[a], new BigRational(sa)), KM.Scale(_s[b], new BigRational(sb)));
        var far = new (Mat Op, K Weight)[]
        {
            (Comb("XX", 1, "YY", 1), -half), (Comb("XY", -1, "YX", 1), -half),
            (Comb("XX", 1, "YY", -1), half), (Comb("XY", 1, "YX", 1), half),
        };
        // the factor alone, measured from the scan at −135°: (1 + i)/2 on the order 1, (1 − i)/2 on the order 3
        var factorOnly = Mean(Id, AdTurn(18));
        bool OneCell(int a, int b, K w)
        {
            var c = KM.Zero(Levels);
            c[a, b] = K.One;
            return KM.AreEqual(factorOnly(c), KM.Scale(c, w));
        }
        var onePlusI = (K.One + K.I) * new BigRational(1, 2);
        var oneMinusI = (K.One - K.I) * new BigRational(1, 2);
        bool weights = OneCell(0, 1, onePlusI) && OneCell(0, 3, oneMinusI) && OneCell(1, 0, oneMinusI) && OneCell(3, 0, onePlusI)
                       && eigen.All(kv => KM.AreEqual(pc2(_s[kv.Key]), KM.Scale(_s[kv.Key], kv.Value)))
                       && far.All(f => KM.AreEqual(pc2(f.Op), KM.Scale(f.Op, f.Weight)))
                       && !KM.AreEqual(pc2(_s["XX"]), KM.Scale(_s["XX"], half))
                       && !KM.AreEqual(pc2(_s["XX"]), KM.Scale(_s["XX"], -half));

        var projectorTurns = new List<int>();
        bool criterion = true;
        for (int k = 0; k < Phases; k++)
        {
            var mean = Mean(Id, AdTurn(k));
            bool idempotent = Same(m => mean(mean(m)), mean);
            bool involution = Same(m => AdTurn(k)(AdTurn(k)(m)), Id);
            criterion &= idempotent == involution;
            if (idempotent) projectorTurns.Add(k);
        }
        // at 180° the factor is (ρ + IZ·ρ·IZ)/2: it keeps exactly the strings whose second letter is I or Z
        var atHalf = Mean(Id, AdTurn(12));
        criterion &= Labels.All(l => KM.AreEqual(atHalf(_s[l]), l[1] is 'I' or 'Z' ? _s[l] : KM.Zero(Levels)));
        criterion &= KM.AreEqual(TurnUpToPhase(12), _s["IZ"])
                     && KM.AreEqual(TurnUpToPhase(18), KM.Kron(Diag(K.One, -K.One), Diag(K.One, -K.I)));
        var hadamard = KM.Kron(KM.Identity(2), KM.Scale(Mat2(K.One, K.One, K.One, -K.One), half));
        var hadMean = Mean(Id, m => Conj(hadamard, m, unitary: true));
        bool hadamardStringFree = StringsOf(hadamard).Count > 1;                         // proportional to no string
        criterion &= Same(m => hadMean(hadMean(m)), hadMean) && hadamardStringFree;

        var cell = KM.Zero(Levels);
        cell[0, 2] = K.One;                                                             // |3/2⟩⟨−1/2|, v = (1, 0)
        var stepped = Mean(AdTurn(10), AdTurn(-10))(cell);                              // ±150°
        bool step = stepped[0, 2] == K.FromRational(new BigRational(1, 2)) && pc2(cell)[0, 2].IsZero;
        return (factor, quiet, weights, criterion, projectorTurns, step);
    }

    // ===== gate 1 =====

    private (bool, bool, int, bool) ReadLabelling()
    {
        var za = _s["ZI"];                                          // in the page's order a is the high bit
        var zb = _s["IZ"];
        var izTarget = KM.Add(zb, KM.Scale(_s["ZZ"], new BigRational(1, 2)));    // Z_b + Z_a·Z_b/2
        bool iz = KM.AreEqual(Conj(_pab, _iz), izTarget) && KM.AreEqual(Conj(_pab, _s["ZZ"]), za);
        var images = Labels.ToDictionary(l => l, l => StringsOf(Conj(_pab, _s[l])));
        bool signed = images.Values.All(v => v.Count == 1 && (v.Values.Single() == K.One || v.Values.Single() == -K.One));
        var listed = new (string From, string To, int Sign)[]
        {
            ("ZI", "IZ", 1), ("IZ", "ZZ", 1), ("ZZ", "ZI", 1), ("IX", "XI", 1), ("XX", "IX", 1), ("XY", "ZY", 1), ("YY", "ZX", -1),
        };
        signed &= listed.All(t => images[t.From].Count == 1 && images[t.From].TryGetValue(t.To, out var c) && c == R(t.Sign));
        int moved = Labels.Count(l => signed && Kz(images[l].Keys.Single()) != Kz(l));
        bool wrong = !KM.AreEqual(Conj(_pwrong, _iz), izTarget);
        return (iz, signed, moved, wrong);
    }

    // ===== gate 2 =====

    private (bool, bool, bool) ReadOrder()
    {
        static int Z(int bit) => 1 - 2 * bit;
        static (int B1, int B2) Souza(int k) => (k >> 1, k & 1);
        (int A, int B) Page(int k)                                   // read off the relabelling of gate 1
        {
            int row = Enumerable.Range(0, Levels).Single(r => _pab[r, k] == K.One);
            return (row >> 1, row & 1);
        }
        (int, int) V((int, int) x, (int, int) y) => ((Z(x.Item1) - Z(y.Item1)) / 2, (Z(x.Item2) - Z(y.Item2)) / 2);
        bool weighted = true, swapped = true;
        for (int a = 0; a < Levels; a++)
            for (int b = 0; b < Levels; b++)
            {
                int p = Order(a, b);
                var (v1, v2) = V(Souza(a), Souza(b));
                int popDiff = (Souza(b).B1 + Souza(b).B2) - (Souza(a).B1 + Souza(a).B2);
                var cell = KM.Zero(Levels);
                cell[a, b] = K.One;
                weighted &= p == 2 * v1 + v2 && popDiff == v1 + v2
                            && StringsOf(cell).Keys.All(u => Kz(u) == Math.Abs(v1) + Math.Abs(v2));
                swapped &= p == v1 + 2 * v2;
            }
        var orders = new Dictionary<(int, int), HashSet<int>>();
        for (int a = 0; a < Levels; a++)
            for (int b = 0; b < Levels; b++)
            {
                var v = V(Page(a), Page(b));
                if (!orders.TryGetValue(v, out var set)) orders[v] = set = new HashSet<int>();
                set.Add(Order(a, b));
            }
        var clash = orders.Where(kv => kv.Value.Count > 1).Select(kv => kv.Key).ToHashSet();
        bool page = clash.SetEquals(new[] { (1, 0), (-1, 0), (0, 1), (0, -1) });
        return (weighted, !swapped, page);
    }

    // ===== gates 3 and 4: the generator =====

    private static readonly (long J0, long J1, long J2, long Q, long Omega)[] UnitPoints =
        { (1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1) };

    /// <summary>The generic points for the linearity guard.</summary>
    public static readonly IReadOnlyList<(long J0, long J1, long J2, long Q, long Omega)> GenericPoints = new[] { (2L, 3L, 5L, 7L, 11L), (-3L, 4L, -1L, 2L, 9L) };

    private static Mat Generator((long J0, long J1, long J2, long Q, long Omega) p) =>
        KM.FromGaussian(new QuadrupolarGenerator(SpinSpace.Of(3), new QuadrupolarRates(p.J0, p.J1, p.J2),
            SecularHamiltonian.Of(p.Q, p.Omega)).Physical());

    private (bool, bool, bool, bool) ReadUnitality()
    {
        var units = UnitPoints.Select(Generator).ToArray();
        bool linear = GenericPoints.All(pt =>
        {
            long[] g = { pt.J0, pt.J1, pt.J2, pt.Q, pt.Omega };
            var sum = KM.Zero(16);
            for (int e = 0; e < 5; e++) sum = KM.Add(sum, KM.Scale(units[e], new BigRational(g[e])));
            return KM.AreEqual(Generator(pt), sum);
        });
        bool unital = units.All(l => KM.IsZero(Apply(l, _s["II"])) && Labels.All(s => KM.Trace(Apply(l, _s[s])).IsZero));
        // amplitude damping toward bit value 1 on bit 1 as a superoperator, Sandwich(J, J†) − ½(J†J ⊗ 1 + 1 ⊗ J†J),
        // J = |1⟩⟨0| ⊗ I, read through the same Apply as the generator
        var jump = GM.Zero(4);
        jump[2, 0] = GaussianRational.One;
        jump[3, 1] = GaussianRational.One;
        var jdj = GM.Multiply(GM.Adjoint(jump), jump);
        var one = GM.Identity(4);
        var damp = KM.FromGaussian(GM.Subtract(GM.Sandwich(jump, GM.Adjoint(jump)),
            GM.Scale(GM.Add(GM.Sandwich(jdj, one), GM.Sandwich(one, jdj)), new BigRational(1, 2))));
        bool damping = Labels.All(s => KM.Trace(Apply(damp, _s[s])).IsZero) && !KM.IsZero(Apply(damp, _s["II"]));
        // −L_e(I_z) for the five unit points: (0, 3·IZ, 6·ZI, 0, 0)
        var expected = new[] { KM.Zero(4), KM.Scale(_s["IZ"], new BigRational(3)), KM.Scale(_s["ZI"], new BigRational(6)), KM.Zero(4), KM.Zero(4) };
        bool source = Enumerable.Range(0, 5).All(e => KM.AreEqual(KM.Scale(Apply(units[e], _iz), new BigRational(-1)), expected[e]));
        return (linear, unital, damping, source);
    }

    private (bool, IReadOnlyList<BigRational>, IReadOnlyList<BigRational>, bool) ReadInversion()
    {
        var units = UnitPoints.Select(Generator).ToArray();
        long[] lamZi = { 0, 0, -6, 0, 0 }, lamIz = { 0, -6, 0, 0, 0 };
        bool eigen = Enumerable.Range(0, 5).All(e =>
            KM.AreEqual(Apply(units[e], _s["ZI"]), KM.Scale(_s["ZI"], new BigRational(lamZi[e])))
            && KM.AreEqual(Apply(units[e], _s["IZ"]), KM.Scale(_s["IZ"], new BigRational(lamIz[e]))));
        var t10 = KM.Add(KM.Scale(_s["ZI"], new BigRational(2)), _s["IZ"]);
        var t30 = KM.Subtract(KM.Scale(_s["IZ"], new BigRational(2)), _s["ZI"]);
        bool equalNorms = Ip(t10, t10) == Ip(t30, t30);
        // the rank-1 amplitude of the start −I_z, |⟨T₁₀, −I_z⟩|/|T₁₀|; with |T₁₀| = |T₃₀| the norms cancel
        var rank1 = Rational(Ip(t10, KM.Scale(_iz, new BigRational(-1))));
        BigRational Unit(Mat m) => Rational(Ip(t30, m)) / (rank1.Sign < 0 ? -rank1 : rank1);
        Mat Along(string s, Mat m) => KM.Scale(_s[s], Ip(_s[s], m) * new BigRational(1, 4));
        // the deviation from equilibrium on span(ZI, IZ), which it lies in entirely
        IReadOnlyList<BigRational> Amplitudes(Mat equilibrium, Mat deviation) => new[]
        {
            Unit(equilibrium), Unit(Along("ZI", deviation)), Unit(Along("IZ", deviation)),
        };
        var minus2Iz = KM.Scale(_iz, new BigRational(-2));
        bool spans = KM.AreEqual(KM.Add(Along("ZI", minus2Iz), Along("IZ", minus2Iz)), minus2Iz);
        var inversion = Amplitudes(_iz, minus2Iz);                                     // −I_z relaxing toward +I_z
        var saturation = Amplitudes(KM.Zero(4), KM.Scale(_iz, new BigRational(-1)));   // the deviation −I_z
        bool holds = eigen && equalNorms && spans && Carries(t30, 3, 0) && Carries(t10, 1, 0)
                     && inversion.SequenceEqual(new[] { BigRational.Zero, new BigRational(4, 5), new BigRational(-4, 5) })
                     && saturation.SequenceEqual(new[] { BigRational.Zero, new BigRational(2, 5), new BigRational(-2, 5) });
        return (eigen, inversion, saturation, holds);
    }

    // ===== gate 5 =====

    private (bool, bool, IReadOnlyList<int>) ReadTurn()
    {
        bool factors = true, page = true;
        var ranks = new int[Phases];
        static K W(int k, int power) => K.RootPower(-k * power);                  // w^power, w = e^{−iψ}, ψ = 15°·k
        for (int k = 0; k < Phases; k++)
        {
            var turn = TurnHalfAngle(k);                                           // e^{−imφ} = w^{2m}, φ = 2ψ
            factors &= KM.AreEqual(turn, KM.Kron(Diag(W(k, 2), W(k, -2)), Diag(W(k, 1), W(k, -1))));
            for (int a = 0; a < Levels; a++)
                for (int b = 0; b < Levels; b++)
                {
                    var (v1, v2) = SouzaV(a, b);
                    factors &= turn[a, a] * turn[b, b].Conjugate == W(k, 2 * (2 * v1 + v2));
                }
            var cos = K.Cos(k);
            var sin = K.Sin(k);
            var form = KM.Multiply(KM.Kron(KM.Identity(2), Diag(W(k, 2), W(k, -2))),
                KM.Subtract(KM.Scale(KM.Identity(4), cos), KM.Scale(_s["ZZ"], K.I * sin)));
            var inPage = Conj(_pab, turn);
            page &= KM.AreEqual(inPage, form);
            ranks[k] = SchmidtRank(inPage);
        }
        // at φ = 90° (ψ = 45°, k = 3): the clock matrix Z ⊗ diag(1, i) times e^{−3iπ/4}
        var clock = KM.Scale(KM.Kron(Diag(K.One, -K.One), Diag(K.One, K.I)), K.RootPower(-9));
        factors &= KM.AreEqual(TurnHalfAngle(3), clock);
        // the control: the cell phase with the weights swapped fails at φ = 30° (half-angle 15°)
        var t1 = TurnHalfAngle(1);
        bool control = Enumerable.Range(0, Levels).Any(a => Enumerable.Range(0, Levels).Any(b =>
        {
            var (v1, v2) = SouzaV(a, b);
            return t1[a, a] * t1[b, b].Conjugate != W(1, 2 * (v1 + 2 * v2));
        }));
        return (factors && control, page, ranks);
    }

    // ===== gate 6 =====

    /// <summary>e^{−iθA} for θ = tTheta·π/12 (tTheta even) and A with the four eigenvalues ±1/2, ±3/2, by Sylvester's
    /// formula on the spectral projectors; null where Π(A − λ) ≠ 0, where the formula would not apply.</summary>
    private static Mat? Expo(Mat a, int tTheta)
    {
        if (tTheta % 2 != 0) throw new ArgumentException("θ must be an even multiple of 15°.", nameof(tTheta));
        int[] twice = { 3, 1, -1, -3 };
        var one = KM.Identity(Levels);
        Mat Shifted(int l) => KM.Subtract(a, KM.Scale(one, new BigRational(l, 2)));
        if (!KM.IsZero(twice.Select(Shifted).Aggregate(KM.Multiply))) return null;
        var r = KM.Zero(Levels);
        foreach (int l in twice)
        {
            var proj = one;
            foreach (int lp in twice.Where(x => x != l))
                proj = KM.Scale(KM.Multiply(proj, Shifted(lp)), new BigRational(2, l - lp));
            r = KM.Add(r, KM.Scale(proj, K.RootPower(-tTheta * l / 2)));
        }
        return r;
    }

    /// <summary>cos φ·I_x + sin φ·I_y at φ = 15°·kPhi.</summary>
    private Mat Axis(int kPhi) => KM.Add(KM.Scale(_ix, K.Cos(kPhi)), KM.Scale(_iy, K.Sin(kPhi)));

    /// <summary>The turn about z by φ = 15°·kPhi without its global phase, diag(1, e^{iφ}, e^{2iφ}, e^{3iφ}); a conjugation
    /// by it is a conjugation by e^{−iφI_z}.</summary>
    private Mat TurnUpToPhase(int kPhi) => Diag(Enumerable.Range(0, Levels).Select(l => K.RootPower(kPhi * Order(0, l))).ToArray());

    /// <summary>e^{−iφI_z} at φ = 2ψ, ψ = 15°·k: the entries w^{2m} with w = e^{−iψ} = ζ^{−k}, 2m read off I_z.</summary>
    private Mat TurnHalfAngle(int k) => Diag(Enumerable.Range(0, Levels).Select(l => K.RootPower(-k * TwiceM(l))).ToArray());

    /// <summary>2m at level l, read off I_z (an integer at spin 3/2).</summary>
    private int TwiceM(int level) => Rational(_iz[level, level] * new BigRational(2)) is { IsInteger: true } t
        ? (int)t.Numerator : throw new InvalidOperationException("2m is not an integer.");

    /// <summary>m_a − m_b, the coherence order of the cell |a⟩⟨b|, read off I_z.</summary>
    private int Order(int a, int b) => (TwiceM(a) - TwiceM(b)) is var d && d % 2 == 0
        ? d / 2 : throw new InvalidOperationException("m_a − m_b is not an integer.");

    private Mat Phased(Mat pulse, int kPhi) => Conj(TurnUpToPhase(kPhi), pulse, unitary: true);

    private Mat? _r90, _r180;
    private Mat R90 => _r90 ??= Expo(_ix, 6) ?? throw new InvalidOperationException("I_x has not the minimal polynomial of spin 3/2.");
    private Mat R180 => _r180 ??= Expo(_ix, 12) ?? throw new InvalidOperationException("I_x has not the minimal polynomial of spin 3/2.");

    private Mat Part(Mat m, int p0)
    {
        var r = KM.Zero(Levels);
        for (int a = 0; a < Levels; a++)
            for (int b = 0; b < Levels; b++)
                if (Order(a, b) == p0) r[a, b] = m[a, b];
        return r;
    }

    private Mat T30 => KM.Subtract(KM.Scale(_s["IZ"], new BigRational(2)), _s["ZI"]);

    private (bool, bool, bool) ReadPhaseCycle()
    {
        bool keep = true;
        for (int n = 1; n <= 8; n++)
            for (int p = -6; p <= 6; p++)
                for (int p0 = -3; p0 <= 3; p0++)
                {
                    var acc = CyclotomicRing.Zero(n);
                    for (int k = 0; k < n; k++) CyclotomicRing.AddRootPower(acc, n, (long)(p0 - p) * k, 1);
                    var expected = CyclotomicRing.Zero(n);
                    if (((p - p0) % n + n) % n == 0) CyclotomicRing.AddRootPower(expected, n, 0, n);
                    keep &= CyclotomicRing.AreEqual(acc, expected);
                }

        var r = R90;
        bool path = true;
        for (int kPhi = 0; kPhi < Phases; kPhi++)
        {
            var rph = Phased(r, kPhi);
            for (int a = 0; a < Levels; a++)
                for (int c = 0; c < Levels; c++)
                    for (int b = 0; b < Levels; b++)
                        for (int e = 0; e < Levels; e++)
                            path &= rph[a, c] * rph[b, e].Conjugate
                                    == r[a, c] * r[b, e].Conjugate * K.RootPower(-(Order(a, b) - Order(c, e)) * kPhi);
        }
        var rph1 = Phased(r, 1);
        bool wrongSign = Enumerable.Range(0, Levels).Any(a => Enumerable.Range(0, Levels).Any(c =>
            Enumerable.Range(0, Levels).Any(b => Enumerable.Range(0, Levels).Any(e =>
                rph1[a, c] * rph1[b, e].Conjugate != r[a, c] * r[b, e].Conjugate * K.RootPower(Order(a, b) - Order(c, e))))));
        bool indep = Enumerable.Range(0, Phases).All(k => Expo(Axis(k), 6) is { } direct && KM.AreEqual(direct, Phased(r, k)));

        var t30 = T30;
        var after = Conj(r, t30, unitary: true);
        Mat Cycle(int steps, int p0)
        {
            if (Phases % steps != 0) throw new ArgumentException($"{steps} steps do not divide the {Phases} phases.");
            var acc = KM.Zero(Levels);
            for (int k = 0; k < steps; k++)
            {
                int kPhi = Phases / steps * k;                     // φ_k = 2πk/steps
                acc = KM.Add(acc, KM.Scale(Conj(Phased(r, kPhi), t30, unitary: true), K.RootPower(p0 * kPhi)));
            }
            return KM.Scale(acc, new BigRational(1, steps));
        }
        bool physical = new[] { 3, 1, 2 }.All(p0 => KM.AreEqual(Cycle(8, p0), Part(after, p0)))
                        && KM.IsZero(Part(after, 2)) && !KM.IsZero(Part(after, 3)) && !KM.IsZero(Part(after, 1))
                        && !KM.AreEqual(Cycle(2, 1), Part(after, 1));
        return (keep, path && wrongSign && indep, physical);
    }

    // ===== gate 7 =====

    private static Mat Product180(int kPhi)
    {
        var x = Mat2(K.Zero, K.One, K.One, K.Zero);
        var left = KM.Multiply(x, Diag(K.RootPower(2 * kPhi), K.RootPower(-2 * kPhi)));
        var right = KM.Multiply(x, Diag(K.RootPower(kPhi), K.RootPower(-kPhi)));
        return KM.Scale(KM.Kron(left, right), K.I);
    }

    private (bool, bool, bool, bool) ReadPulse180()
    {
        var r = R180;
        bool product = true, kz = true;
        for (int kPhi = 0; kPhi < Phases; kPhi++)
        {
            var rph = Phased(r, kPhi);
            product &= KM.AreEqual(rph, Product180(kPhi));
            for (int a = 0; a < Levels; a++)
                for (int b = 0; b < Levels; b++)
                    product &= b == Levels - 1 - a ? rph[a, b] * rph[a, b].Conjugate == K.One : rph[a, b].IsZero;
            foreach (var l in Labels)
            {
                var img = StringsOf(Conj(rph, _s[l], unitary: true));
                kz &= img.Count > 0 && img.Keys.All(u => Kz(u) == Kz(l));
            }
        }
        product &= Enumerable.Range(0, Phases).All(k => Expo(Axis(k), 12) is { } direct && KM.AreEqual(direct, Product180(k)));
        bool ToItself(int kPhi) => Labels.All(l =>
        {
            var img = StringsOf(Conj(Phased(r, kPhi), _s[l], unitary: true));
            return img.Count == 1 && img.TryGetValue(l, out var c) && (c == K.One || c == -K.One);
        });
        bool signed = ToItself(0) && ToItself(6) && !ToItself(3);
        var iz90 = StringsOf(Conj(R90, _s["IZ"], unitary: true));
        bool moves = iz90.Count == 1 && iz90.TryGetValue("XY", out var cx) && cx == K.One;
        return (product, kz, signed, moves);
    }

    // ===== gate 8 =====

    private (bool, bool, bool) ReadEcho()
    {
        GaussianRational[,] S(string l) => Spin32Strings.Matrix(l);
        var hOff = FromStrings(SecularHamiltonian.Of(0, 1));                         // ω·I_z at ω = 1: ZI + IZ/2
        var hSplit = FromStrings(SecularHamiltonian.Of(1, 0));                       // q·ZZ at q = 1
        var hBoth = GM.Add(hOff, hSplit);
        GaussianRational[,] L(GaussianRational[,] h) => QuadrupolarGenerator.CommutatorPart(h);
        bool Reverses(GaussianRational[,] s, GaussianRational[,] sInv, GaussianRational[,] h) =>
            GM.AreEqual(GM.Multiply(GM.Multiply(s, L(h)), sInv), GM.Scale(L(h), -1));
        bool Keeps(GaussianRational[,] s, GaussianRational[,] sInv, GaussianRational[,] h) =>
            GM.AreEqual(GM.Multiply(GM.Multiply(s, L(h)), sInv), L(h));
        var pulse = ToGaussian(Phased(R180, 0));                                    // the 180° pulse at 0°, i·XX by gate 7
        var echo = GM.Sandwich(pulse, GM.Adjoint(pulse));
        var echoInv = GM.Sandwich(GM.Adjoint(pulse), pulse);
        bool offsetSplit = GM.AreEqual(hOff, GM.Add(S("ZI"), GM.Scale(S("IZ"), new BigRational(1, 2)))) && GM.AreEqual(hSplit, S("ZZ"))
                           && Reverses(echo, echoInv, hOff) && Keeps(echo, echoInv, hSplit);

        string[] letters = { "I", "X" };                                        // one representative per kind of site factor
        bool none = true;
        foreach (var a1 in letters) foreach (var a2 in letters) foreach (var b1 in letters) foreach (var b2 in letters)
        {
            var a = S(a1 + a2);
            var b = S(b1 + b2);
            none &= !Reverses(GM.Sandwich(a, b), GM.Sandwich(a, b), hBoth);   // I and X are their own inverses
        }

        // the transpose as a superoperator, and its Choi matrix Σ|i⟩⟨j| ⊗ T(|i⟩⟨j|) = Σ|i⟩⟨j| ⊗ |j⟩⟨i|, the swap
        var t = GM.Zero(16);
        for (int x = 0; x < Levels; x++)
            for (int y = 0; y < Levels; y++) t[Levels * y + x, Levels * x + y] = GaussianRational.One;
        bool transposed = Reverses(t, t, hBoth) && Reverses(t, t, hOff) && Reverses(t, t, hSplit);
        // the Choi matrix Σ|i⟩⟨j| ⊗ T(|i⟩⟨j|) read off the superoperator t: entry [4i + a, 4j + b] = T(|i⟩⟨j|)[a, b]
        var choi = GM.Zero(16);
        for (int i = 0; i < Levels; i++)
            for (int j = 0; j < Levels; j++)
                for (int a = 0; a < Levels; a++)
                    for (int b = 0; b < Levels; b++) choi[Levels * i + a, Levels * j + b] = t[Levels * a + b, Levels * i + j];
        var v = GM.Zero(16, 1);
        v[Levels * 0 + 1, 0] = GaussianRational.One;
        v[Levels * 1 + 0, 0] = -GaussianRational.One;
        bool noPulse = GM.AreEqual(GM.Multiply(choi, v), GM.Scale(v, -1));
        return (offsetSplit, none, transposed && noPulse);
    }

    // ===== gate 9 =====

    private (IReadOnlyList<int>, bool) ReadPulse180InPageBits()
    {
        var ranks = new[] { 0, 6, 2, 3 }.Select(kPhi => SchmidtRank(Conj(_pab, Phased(R180, kPhi)))).ToArray();
        // the pulse itself in the page's bits: at 0° i·IX, a flip of b alone; at 90° −i·ZY
        var at0 = StringsOf(Conj(_pab, Phased(R180, 0)));
        var at90 = StringsOf(Conj(_pab, Phased(R180, 6)));
        bool holds = ranks.SequenceEqual(new[] { 1, 1, 2, 2 })
                     && at0.Count == 1 && at0.TryGetValue("IX", out var c1) && c1 == K.I
                     && at90.Count == 1 && at90.TryGetValue("ZY", out var c2) && c2 == -K.I;
        return (ranks, holds);
    }

    // ===== gate 10 =====

    private (bool, IReadOnlyList<int>, IReadOnlyList<int>) ReadPulse90()
    {
        var r = R90;
        bool iz = KM.AreEqual(Conj(r, _iz, unitary: true), KM.Scale(_iy, new BigRational(-1)));
        var zi = StringsOf(Conj(r, _s["ZI"], unitary: true));
        bool ziImage = zi.Count == 2 && zi.TryGetValue("IY", out var cy) && cy == K.Sqrt3 * new BigRational(-1, 2)
                       && zi.TryGetValue("YX", out var cyx) && cyx == K.FromRational(new BigRational(-1, 2));
        var t30 = T30;
        var b30 = Conj(r, t30, unitary: true);
        BigRational Fraction(int p0)
        {
            var s = K.Zero;
            for (int a = 0; a < Levels; a++)
                for (int b = 0; b < Levels; b++)
                    if (Order(a, b) == p0) s += b30[a, b] * b30[a, b].Conjugate;
            return Rational(s) / Rational(Ip(t30, t30));
        }
        bool orders = Fraction(3) == new BigRational(5, 16) && Fraction(-3) == new BigRational(5, 16);
        // the turn without its phase is a product in Souza et al.'s bits at every sampled phase, so a pulse's operator
        // Schmidt rank there does not depend on its phase
        bool turnProduct = Enumerable.Range(0, Phases).All(k =>
            KM.AreEqual(TurnUpToPhase(k), KM.Kron(Diag(K.One, K.RootPower(2 * k)), Diag(K.One, K.RootPower(k)))));
        var souza = new[] { 0, 1 }.Select(k => SchmidtRank(Phased(r, k))).ToArray();
        var page = new[] { 0, 2, 3, 6 }.Select(k => SchmidtRank(Conj(_pab, Phased(r, k)))).ToArray();
        return (iz && ziImage && orders && turnProduct, souza, page);
    }

    // ===== gate 11 =====

    private (bool, bool, bool, bool, IReadOnlyList<int>) ReadReceiver()
    {
        var raise = Mat2(K.Zero, K.One, K.Zero, K.Zero);           // |0⟩⟨1|
        var lower = Mat2(K.Zero, K.Zero, K.One, K.Zero);           // |1⟩⟨0|
        bool form = KM.AreEqual(_ip, KM.Add(KM.Scale(KM.Kron(KM.Identity(2), raise), K.Sqrt3),
            KM.Scale(KM.Kron(raise, lower), R(2))));
        var byV = new Dictionary<(int, int), List<K>>();
        for (int a = 0; a < Levels; a++)
            for (int b = 0; b < Levels; b++)
                if (!_ip[a, b].IsZero)
                {
                    var v = SouzaV(a, b);
                    if (!byV.TryGetValue(v, out var list)) byV[v] = list = new List<K>();
                    list.Add(_ip[a, b]);
                }
        BigRational NormAt((int, int) v) => Rational(byV[v].Aggregate(K.Zero, (s, z) => s + z * z.Conjugate));
        bool cells = form && byV.Count == 2 && byV.ContainsKey((0, 1)) && byV.ContainsKey((1, -1))
                     && byV[(0, 1)].All(z => z == K.Sqrt3) && byV[(1, -1)].All(z => z == R(2))
                     && NormAt((0, 1)) == 6 && NormAt((1, -1)) == 4;

        Mat Lin(params (K C, string S)[] terms) => terms.Aggregate(KM.Zero(Levels), (acc, t) => KM.Add(acc, KM.Scale(_s[t.S], t.C)));
        var minusI = -K.I;
        var satDir = Lin((K.One, "IX"), (minusI, "IY"));                                        // IX − i·IY
        var t3m1 = KM.Subtract(KM.Scale(satDir, R(2)),
            KM.Scale(Lin((K.One, "XX"), (K.One, "YY"), (minusI, "YX"), (K.I, "XY")), K.Sqrt3));  // ∝ T₃,₋₁
        var t2m1 = Lin((K.One, "ZX"), (minusI, "ZY"));                                           // ∝ T₂,₋₁
        Mat Comm(Mat x, Mat y) => KM.Subtract(KM.Multiply(x, y), KM.Multiply(y, x));
        K Read(Mat m) => KM.Trace(KM.Multiply(_ip, m));
        var r90 = R90;
        bool rankOne = Carries(t3m1, 3, -1) && Carries(t2m1, 2, -1) && Carries(_im, 1, -1) && !Carries(t3m1, 1, -1)
                       && Read(t3m1).IsZero && !Read(_im).IsZero && Read(t2m1).IsZero
                       && !Read(Conj(r90, _iz, unitary: true)).IsZero && Read(Conj(r90, T30, unitary: true)).IsZero;

        // relaxation at zero splitting and offset: the satellite part (along IX − i·IY) and the central part
        var satPart = KM.Scale(satDir, Ip(satDir, t3m1) * Inverse(Ip(satDir, satDir)));
        var ctPart = KM.Subtract(t3m1, satPart);
        var densities = new (long, long, long, long, long)[] { (1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0) };
        long[] lamSat = { -3, -3, 0 }, lamCt = { 0, -3, -3 };
        bool eigen = Enumerable.Range(0, 3).All(e =>
        {
            var l = Generator(densities[e]);
            return KM.AreEqual(Apply(l, satPart), KM.Scale(satPart, new BigRational(lamSat[e])))
                   && KM.AreEqual(Apply(l, ctPart), KM.Scale(ctPart, new BigRational(lamCt[e])));
        });
        var norm = K.Sqrt2 * new BigRational(20);                                               // |I₋|·|T₃,₋₁| = √10·√80
        bool normRight = Ip(_im, _im) == R(10) && Ip(t3m1, t3m1) == R(80) && norm * norm == R(800);
        // the amplitudes Tr(I₊·part)/norm against ±√6/5, compared with the norm multiplied through
        var sqrt6Over5 = K.Sqrt2 * K.Sqrt3 * new BigRational(1, 5);
        bool relax = eigen && normRight && Read(satPart) == sqrt6Over5 * norm && Read(ctPart) == -sqrt6Over5 * norm;

        // the splitting at first and second order, the dynamic shift's two coefficients
        var once = Comm(_s["ZZ"], t3m1);
        var onceStrings = StringsOf(once);
        var hK1 = KM.FromGaussian(FromStrings(SecularHamiltonian.None.WithLambShift(1, 0)));    // the K₁ term, −3K₁·IZ
        var hK2 = KM.FromGaussian(FromStrings(SecularHamiltonian.None.WithLambShift(0, 1)));    // the K₂ term, −3K₂·ZI
        var shiftK1 = Read(Comm(hK1, t3m1));
        var shiftK2 = Read(Comm(hK2, t3m1));
        bool view = Read(once).IsZero && onceStrings.Count > 0 && onceStrings.Keys.All(s => s is "ZX" or "ZY")
                    && !Read(Comm(_s["ZZ"], once)).IsZero
                    && KM.AreEqual(hK1, KM.Scale(_s["IZ"], R(-3))) && KM.AreEqual(hK2, KM.Scale(_s["ZI"], R(-3)))
                    && shiftK1 == K.Sqrt3 * new BigRational(96) && shiftK2 == K.Sqrt3 * new BigRational(-48);
        var ranks = new[] { SchmidtRank(_ip), SchmidtRank(Conj(_pab, _ip)) };
        return (cells, rankOne, relax, view, ranks);
    }

    // ===== gate 12 =====

    private static (bool, bool) ReadPools()
    {
        GaussianRational[,] P(char c) => c switch
        {
            'I' => new GaussianRational[,] { { 1, 0 }, { 0, 1 } },
            'X' => new GaussianRational[,] { { 0, 1 }, { 1, 0 } },
            'Y' => new GaussianRational[,] { { 0, -GaussianRational.I }, { GaussianRational.I, 0 } },
            _ => new GaussianRational[,] { { 1, 0 }, { 0, -1 } },
        };
        var lower = new GaussianRational[,] { { 0, 0 }, { 1, 0 } };                // |1⟩⟨0|: out of pool 0
        var raise = new GaussianRational[,] { { 0, 1 }, { 0, 0 } };                // |0⟩⟨1|: back
        GaussianRational[,] D(GaussianRational[,] j, BigRational rate, GaussianRational[,] x)
        {
            var jdj = GM.Multiply(GM.Adjoint(j), j);
            var body = GM.Subtract(GM.Multiply(GM.Multiply(j, x), GM.Adjoint(j)),
                GM.Scale(GM.Add(GM.Multiply(jdj, x), GM.Multiply(x, jdj)), new BigRational(1, 2)));
            return GM.Scale(body, rate);
        }
        GaussianRational Tr(GaussianRational[,] a) => a[0, 0] + a[1, 1];
        GaussianRational[,] Ptm(Func<GaussianRational[,], GaussianRational[,]> map)
        {
            var m = GM.Zero(4);
            for (int r = 0; r < 4; r++)
                for (int c = 0; c < 4; c++)
                    m[r, c] = Tr(GM.Multiply(P("IXYZ"[r]), map(P("IXYZ"[c])))) / 2;
            return m;
        }
        GaussianRational[,] Expected(BigRational heightScale, BigRational arrow)
        {
            var m = GM.Zero(4);
            m[1, 1] = -heightScale / 2;
            m[2, 2] = -heightScale / 2;
            m[3, 3] = -heightScale;
            m[3, 0] = arrow;
            return m;
        }
        bool ptm = GM.AreEqual(Ptm(x => D(lower, 1, x)), Expected(1, -1)) && GM.AreEqual(Ptm(x => D(raise, 1, x)), Expected(1, 1));
        // with the rates (1 − f₀)k and f₀k the sum is Expected(k, k(2f₀ − 1)): read at two points of (f₀, k)
        bool atPoints = new[] { (new BigRational(1, 3), new BigRational(2)), (new BigRational(3, 4), new BigRational(5)) }.All(pt =>
            GM.AreEqual(Ptm(x => GM.Add(D(lower, (1 - pt.Item1) * pt.Item2, x), D(raise, pt.Item1 * pt.Item2, x))),
                Expected(pt.Item2, pt.Item2 * (2 * pt.Item1 - 1))));
        var fs = new[] { BigRational.Zero, new BigRational(1, 4), new BigRational(1, 2), new BigRational(2, 3), BigRational.One };
        GaussianRational[,] Fractions(BigRational f0) => new GaussianRational[,] { { f0, 0 }, { 0, 1 - f0 } };
        bool steady = fs.All(f0 =>
            GM.AreEqual(GM.Add(D(lower, 1 - f0, Fractions(f0)), D(raise, f0, Fractions(f0))), GM.Zero(2)));
        var quarter = new BigRational(1, 4);
        bool swappedFails = !GM.AreEqual(GM.Add(D(lower, quarter, Fractions(quarter)), D(raise, 1 - quarter, Fractions(quarter))), GM.Zero(2));
        return (ptm && atPoints, steady && swappedFails);
    }

    // ===== gate 15 =====

    private static (bool, bool, bool, bool, bool, bool) ReadPoolLabel()
    {
        const int cells = Levels * Levels;                                           // 16 cells of the spin
        int[] g0 = { 1, -1, -1, 1 };                                                  // Γ₀ on m = 3/2, 1/2, −1/2, −3/2
        bool Dark(int m, int n) => g0[m] == g0[n];
        bool DarkCell(int i) => Dark(i % cells / Levels, i % Levels);
        BigRational Q(long p, long q) => new(p, q);
        GaussianRational[,] Pool((BigRational J0, BigRational J1, BigRational J2) j, BigRational q, BigRational w) =>
            new QuadrupolarGenerator(SpinSpace.Of(3), new QuadrupolarRates(j.J0, j.J1, j.J2), SecularHamiltonian.Of(q, w)).Physical();
        // the label-diagonal block: each pool's generator on its 16 cells, the exchange W ⊗ 1 between them
        GaussianRational[,] Block(GaussianRational[,] la, GaussianRational[,] lb, BigRational ea, BigRational eb)
        {
            var l = GM.Zero(2 * cells);
            for (int r = 0; r < cells; r++)
                for (int c = 0; c < cells; c++)
                {
                    l[r, c] = la[r, c];
                    l[cells + r, cells + c] = lb[r, c];
                }
            for (int k = 0; k < cells; k++)
            {
                l[k, k] -= ea;                                                       // out of pool 0
                l[cells + k, k] += ea;                                               // into pool 1
                l[cells + k, cells + k] -= eb;                                       // out of pool 1
                l[k, cells + k] += eb;                                               // back into pool 0
            }
            return l;
        }
        // (label factor) ⊗ S on the 32 cells: S sends the cell (m′, m) to Γ₀(m) times the cell (m, m′)
        GaussianRational[,] Map(GaussianRational[,] label)
        {
            var map = GM.Zero(2 * cells);
            for (int a = 0; a < 2; a++)
                for (int b = 0; b < 2; b++)
                    for (int m = 0; m < Levels; m++)
                        for (int n = 0; n < Levels; n++)
                            map[cells * a + Levels * m + n, cells * b + Levels * n + m] = label[a, b] * new BigRational(g0[m]);
            return map;
        }
        (BigRational C1, BigRational C2) Centres((BigRational J0, BigRational J1, BigRational J2) j)
        {
            var c1 = 3 * (j.J1 + j.J2);
            return (c1, c1 + 3 * j.J0);
        }
        // the shift: 2·(e_c + c₁(c)) on the dark cells of pool c, 2·(e_c + c₂(c)) on its bright cells
        GaussianRational[,] Shift((BigRational J0, BigRational J1, BigRational J2)[] js, BigRational[] exits, bool brightAsDark)
        {
            var shift = GM.Zero(2 * cells);
            for (int i = 0; i < 2 * cells; i++)
            {
                var (c1, c2) = Centres(js[i / cells]);
                shift[i, i] = 2 * (exits[i / cells] + (DarkCell(i) || brightAsDark ? c1 : c2));
            }
            return shift;
        }
        bool CarriesOn(GaussianRational[,] map, GaussianRational[,] l, GaussianRational[,] shift, bool darkSector)
        {
            var lhs = GM.Multiply(map, l);
            var rhs = GM.Multiply(GM.Subtract(GM.Scale(l, -GaussianRational.One), shift), map);
            for (int i = 0; i < 2 * cells; i++)
                for (int j = 0; j < 2 * cells; j++)
                    if (DarkCell(i) == darkSector && DarkCell(j) == darkSector && lhs[i, j] != rhs[i, j])
                        return false;
            return true;
        }
        GaussianRational[,] Constant(GaussianRational v) => GM.Scale(GM.Identity(2 * cells), v);

        var ja = (J0: Q(9, 10), J1: Q(1, 2), J2: Q(3, 10));
        var jb = (J0: Q(9, 10), J1: Q(1, 5), J2: Q(3, 20));
        var jb2 = (J0: Q(2, 5), J1: Q(1, 5), J2: Q(3, 20));
        BigRational qa = Q(7, 10), wa = Q(2, 5), qb = Q(-3, 10), wb = Q(11, 10);
        var ea = Q(3, 5);
        var (ca1, ca2) = Centres(ja);
        var points = new[]
        {
            (Js: new[] { ja, jb }, Exits: new[] { ea, ea + ca1 - Centres(jb).C1 }, Expected: (true, true)),
            (Js: new[] { ja, jb2 }, Exits: new[] { ea, ea + ca1 - Centres(jb2).C1 }, Expected: (true, false)),
            (Js: new[] { ja, jb2 }, Exits: new[] { ea, ea + ca2 - Centres(jb2).C2 }, Expected: (false, true)),
            (Js: new[] { ja, jb }, Exits: new[] { ea, ea + ca1 - Centres(jb).C1 + Q(37, 100) }, Expected: (false, false)),
        };
        var zs = Map(new GaussianRational[,] { { 1, 0 }, { 0, -1 } });
        var plain = Map(new GaussianRational[,] { { 1, 0 }, { 0, 1 } });
        bool identity = true, controls = true, sectors = true;
        foreach (var pt in points)
        {
            var l = Block(Pool(pt.Js[0], qa, wa), Pool(pt.Js[1], qb, wb), pt.Exits[0], pt.Exits[1]);
            var shift = Shift(pt.Js, pt.Exits, false);
            var minus = GM.Subtract(GM.Scale(l, -GaussianRational.One), shift);
            identity &= GM.AreEqual(GM.Multiply(zs, l), GM.Multiply(minus, zs));
            controls &= !GM.AreEqual(GM.Multiply(plain, l), GM.Multiply(minus, plain));
            var flat = GM.Subtract(GM.Scale(l, -GaussianRational.One), Shift(pt.Js, pt.Exits, true));
            controls &= !GM.AreEqual(GM.Multiply(zs, l), GM.Multiply(flat, zs));
            int firstDark = Enumerable.Range(0, 2 * cells).First(DarkCell);
            int firstBright = Enumerable.Range(0, 2 * cells).First(i => !DarkCell(i));
            sectors &= (CarriesOn(zs, l, Constant(shift[firstDark, firstDark]), true),
                        CarriesOn(zs, l, Constant(shift[firstBright, firstBright]), false)) == pt.Expected;
        }

        // the second map: M_W = [[1 + f₀f₁, 1 − f₀²], [f₁² − 1, −1 − f₀f₁]], the fractions f₀ = e₁/k, f₁ = e₀/k: it sends the
        // steady state (f₀, f₁) to (1, −1) and back, dimensionless, diagonal at no fraction; read at unequal fractions
        BigRational e0 = Q(3, 5), e1 = Q(17, 10), kk = e0 + e1;
        BigRational fr0 = e1 / kk, fr1 = e0 / kk;
        var mw = new GaussianRational[,] { { 1 + fr0 * fr1, 1 - fr0 * fr0 }, { fr1 * fr1 - 1, -1 - fr0 * fr1 } };
        var w2 = new GaussianRational[,] { { -e0, e1 }, { e0, -e1 } };
        bool kron = GM.AreEqual(GM.Multiply(mw, w2), GM.Multiply(GM.Subtract(GM.Scale(w2, -GaussianRational.One),
            GM.Scale(GM.Identity(2), kk)), mw));
        var big = Map(mw);
        var alike = new[]
        {
            (Qb: qa, Wb: wa, Expected: (true, true)),                                // identical pools
            (Qb: qb, Wb: wa, Expected: (true, false)),                               // the splitting alone differs
            (Qb: qa, Wb: wb, Expected: (false, false)),                              // the offset alone differs
        };
        foreach (var al in alike)
        {
            var l = Block(Pool(ja, qa, wa), Pool(ja, al.Qb, al.Wb), e0, e1);
            kron &= (CarriesOn(big, l, Constant(2 * ca1 + kk), true), CarriesOn(big, l, Constant(2 * ca2 + kk), false)) == al.Expected;
        }

        // the label-summed state: for identical pools it evolves as one pool does (at two fractions); M_W is invertible
        // (det −1) and sends the exchange's steady state (e₁, e₀) to a vector whose sum over the label is zero
        var lpool = Pool(ja, qa, wa);
        var summing = GM.Zero(cells, 2 * cells);
        for (int k = 0; k < cells; k++)
        {
            summing[k, k] = GaussianRational.One;
            summing[k, cells + k] = GaussianRational.One;
        }
        bool receiver = new[] { (e0, e1), (Q(1, 2), Q(1, 2)) }.All(ex =>
            GM.AreEqual(GM.Multiply(summing, Block(lpool, lpool, ex.Item1, ex.Item2)), GM.Multiply(lpool, summing)));
        var image0 = mw[0, 0] * fr0 + mw[0, 1] * fr1;
        var image1 = mw[1, 0] * fr0 + mw[1, 1] * fr1;
        receiver &= image0 == GaussianRational.One && image1 == -GaussianRational.One
                    && (mw[0, 0] * mw[1, 1] - mw[0, 1] * mw[1, 0]) == -GaussianRational.One && !mw[0, 1].IsZero && !mw[1, 0].IsZero;
        // one dark coherence across the pools, read off the assembled block: the central transition (order 1, cells 1/2 → −1/2)
        // and the triple quantum (order 3, cells 3/2 → −3/2) are closed 2 × 2s [[d₀, e₁], [e₀, d₁]], d_c = −a_c − i·p·w_c with
        // a_c = c₁(c) + e_c the cell's total decay rate; s² = ((d₀ − d₁)/2)² + e₀e₁ read off the block has Im s² =
        // p·(a₀ − a₁)·(w₀ − w₁)/2: it equals e₀e₁ − (p·Δw/2)² where the total rates agree (the compensated point), is real where
        // the offsets agree (the swapped pools), and is not real where both differ (the point neither compensated)
        bool coherence = true;
        var readings = new[]
        {
            (Pt: points[0], Swapped: false, Kind: 0),
            (Pt: (Js: new[] { ja, (J0: ja.J0, J1: ja.J2, J2: ja.J1) }, Exits: new[] { e0, e1 }, Expected: (true, false)), Swapped: true, Kind: 1),
            (Pt: points[3], Swapped: false, Kind: 2),
        };
        foreach (var rd in readings)
        {
            var pt = rd.Pt;
            BigRational wB = rd.Swapped ? wa : wb;                                   // the swapped pools are alike but for J₁, J₂
            BigRational qB = rd.Swapped ? qa : qb;
            var l = Block(Pool(pt.Js[0], qa, wa), Pool(pt.Js[1], qB, wB), pt.Exits[0], pt.Exits[1]);
            foreach (var (row, col, p) in new[] { (1, 2, 1), (0, 3, 3) })
            {
                int c0 = Levels * row + col, c1 = cells + Levels * row + col;
                var a0 = Centres(pt.Js[0]).C1 + pt.Exits[0];
                var a1 = Centres(pt.Js[1]).C1 + pt.Exits[1];
                bool entries = l[c0, c0] == -(GaussianRational)a0 - GaussianRational.I * (p * wa)
                               && l[c1, c1] == -(GaussianRational)a1 - GaussianRational.I * (p * wB)
                               && l[c0, c1] == (GaussianRational)pt.Exits[1] && l[c1, c0] == (GaussianRational)pt.Exits[0];
                bool closedBlock = Enumerable.Range(0, 2 * cells).All(j => j == c0 || j == c1
                    || (l[c0, j].IsZero && l[c1, j].IsZero && l[j, c0].IsZero && l[j, c1].IsZero));
                var half = (l[c0, c0] - l[c1, c1]) / 2;
                var ssq = half * half + l[c0, c1] * l[c1, c0];
                // the mirror read in the characteristic polynomial x² − t·x + δ, the definition for a 2 × 2: it keeps
                // λ ↦ −λ̄ − 2c with c = −Re t/2 exactly where Im δ = Re t·Im t/2, which is s² real in other letters
                // (s² = t²/4 − δ), so it is a reading of the page's sentence in its own terms, not a second route
                var trace = l[c0, c0] + l[c1, c1];
                var det = l[c0, c0] * l[c1, c1] - l[c0, c1] * l[c1, c0];
                bool mirror = det.Im == trace.Re * trace.Im / 2;
                bool imaginaryPart = ssq.Im == p * (a0 - a1) * (wa - wB) / 2;
                var dwHalf = p * (wB - wa) / 2;
                bool kind = rd.Kind switch
                {
                    0 => ssq == (GaussianRational)(pt.Exits[0] * pt.Exits[1] - dwHalf * dwHalf),
                    1 => ssq.Im.IsZero,
                    _ => !ssq.Im.IsZero,
                };
                coherence &= entries && closedBlock && imaginaryPart && kind && mirror == (rd.Kind != 2);
            }
        }

        // the two sectors classified: the mirror of each bright order block (cells (0,1), (2,3) the satellites; (0,2), (1,3)
        // the double quantum; two per pool) and of the populations' block, read by the characteristic polynomial about the
        // block's own centre, against the prediction from the parameters alone
        var classified = new[]
        {
            (A: (J: (J0: Q(1, 1), J1: Q(5, 2), J2: Q(13, 6)), q: Q(3, 1), w: Q(7, 10)),
             B: (J: (J0: Q(3, 1), J1: Q(3, 2), J2: Q(5, 6)), q: Q(0, 1), w: Q(7, 10)), Ea: Q(1, 1), Eb: Q(5, 2)),   // balanced splittings
            (A: (J: (J0: Q(1, 1), J1: Q(2, 1), J2: Q(2, 1)), q: Q(3, 1), w: Q(7, 10)),
             B: (J: (J0: Q(5, 2), J1: Q(1, 1), J2: Q(1, 1)), q: Q(3, 2), w: Q(7, 10)), Ea: Q(1, 1), Eb: Q(3, 1)),   // both at their EPs
            (A: (J: (J0: Q(1, 1), J1: Q(5, 2), J2: Q(13, 6)), q: Q(3, 1), w: Q(7, 10)),
             B: (J: (J0: Q(3, 1), J1: Q(3, 2), J2: Q(5, 6)), q: Q(1, 10), w: Q(7, 10)), Ea: Q(1, 1), Eb: Q(5, 2)),  // splitting moved
            (A: (J: (J0: Q(1, 1), J1: Q(5, 2), J2: Q(13, 6)), q: Q(3, 1), w: Q(7, 10)),
             B: (J: (J0: Q(3, 1), J1: Q(3, 2), J2: Q(5, 6)), q: Q(0, 1), w: Q(4, 5)), Ea: Q(1, 1), Eb: Q(5, 2)),    // offset moved
            (A: (J: ja, q: qa, w: wa), B: (J: (J0: Q(2, 5), J1: ja.J2, J2: ja.J1), q: qb, w: wa), Ea: e0, Eb: e1),     // J₁, J₂ swapped
            (A: (J: ja, q: qa, w: wa), B: (J: (J0: ja.J0, J1: ja.J1, J2: Q(1, 5)), q: qa, w: wa), Ea: e0, Eb: e1),    // J₁ alone equal
            (A: (J: ja, q: qa, w: wa), B: (J: jb2, q: qb, w: wb), Ea: ea, Eb: ea + ca2 - Centres(jb2).C2),          // first condition, bright
            (A: (J: ja, q: qa, w: wa), B: (J: ja, q: -qa, w: wa), Ea: e0, Eb: e1),                                    // opposite splittings
            (A: (J: (J0: Q(1, 1), J1: Q(1, 2), J2: Q(1, 2)), q: Q(1, 1), w: Q(7, 10)),
             B: (J: (J0: Q(2, 1), J1: Q(1, 1), J2: Q(1, 2)), q: Q(2, 1), w: Q(7, 10)), Ea: Q(2, 1), Eb: Q(1, 2)),   // dark first condition alone
            (A: (J: (J0: Q(1, 1), J1: Q(1, 2), J2: Q(1, 2)), q: Q(1, 1), w: Q(7, 10)),
             B: (J: (J0: Q(1, 1), J1: Q(3, 4), J2: Q(1, 4)), q: Q(1, 1), w: Q(7, 10)), Ea: Q(1, 1), Eb: Q(2, 1)),   // equal c₁, neither equal nor swapped
            (A: (J: (J0: Q(1, 1), J1: Q(1, 1), J2: Q(5, 3)), q: Q(2, 1), w: Q(7, 10)),
             B: (J: (J0: Q(1, 1), J1: Q(1, 1), J2: Q(4, 3)), q: Q(5, 2), w: Q(7, 10)), Ea: Q(1, 1), Eb: Q(3, 1)),   // satellites' Ω² = 9 against −9
        };
        bool classifiedOk = true;
        int yes = 0, no = 0;
        bool mixed = false;
        foreach (var pt in classified)
        {
            var l = Block(Pool(pt.A.J, pt.A.q, pt.A.w), Pool(pt.B.J, pt.B.q, pt.B.w), pt.Ea, pt.Eb);
            var (a1, a2) = Centres(pt.A.J);
            var (b1, b2) = Centres(pt.B.J);
            BigRational SSq(BigRational j, BigRational q) => 9 * j * j - 4 * q * q;
            bool brightFirst = a2 + pt.Ea == b2 + pt.Eb, sameOffset = pt.A.w == pt.B.w;
            var blocks = new[]
            {
                (Cells: new[] { (0, 1), (2, 3) }, Predicted: brightFirst || (sameOffset && SSq(pt.A.J.J2, pt.A.q) == SSq(pt.B.J.J2, pt.B.q))),
                (Cells: new[] { (0, 2), (1, 3) }, Predicted: brightFirst || (sameOffset && SSq(pt.A.J.J1, pt.A.q) == SSq(pt.B.J.J1, pt.B.q))),
                (Cells: new[] { (0, 0), (1, 1), (2, 2), (3, 3) },
                 Predicted: a1 + pt.Ea == b1 + pt.Eb || (pt.A.J.J1 == pt.B.J.J1 && pt.A.J.J2 == pt.B.J.J2)
                            || (pt.A.J.J1 == pt.B.J.J2 && pt.A.J.J2 == pt.B.J.J1)),
            };
            var verdicts = new List<bool>();
            foreach (var bl in blocks)
            {
                var idx = new List<int>();
                for (int c = 0; c < 2; c++)
                    foreach (var (m, n) in bl.Cells) idx.Add(c * cells + Levels * m + n);
                bool closedBlock = idx.All(i => Enumerable.Range(0, 2 * cells).All(j => idx.Contains(j) || (l[i, j].IsZero && l[j, i].IsZero)));
                var sub = GM.Zero(idx.Count);
                for (int r = 0; r < idx.Count; r++)
                    for (int c = 0; c < idx.Count; c++) sub[r, c] = l[idx[r], idx[c]];
                bool mirrors = KeepsWordFenceMirror(sub);
                classifiedOk &= closedBlock && mirrors == bl.Predicted;
                if (mirrors) yes++; else no++;
                verdicts.Add(mirrors);
            }
            mixed |= verdicts[0] != verdicts[1];
        }
        classifiedOk &= yes > 0 && no > 0 && mixed;

        // a third map, M_sw ⊗ (V⁻¹·S) with M_sw = X·diag(e₀, e₁)·Z = [[0, −e₁], [e₀, 0]]: where V carries the two pools' blocks, each
        // shifted by its own centre, onto each other both ways, it carries the sector to −L − (c(0) + c(1) + k)
        GaussianRational[,] Third(BigRational ex0, BigRational ex1, GaussianRational[,] vInv)
        {
            var k3 = new GaussianRational[,] { { GaussianRational.Zero, -(GaussianRational)ex1 }, { (GaussianRational)ex0, GaussianRational.Zero } };
            var lift = GM.Zero(2 * cells);
            for (int c = 0; c < 2; c++)
                for (int r = 0; r < cells; r++)
                    for (int s = 0; s < cells; s++)
                        lift[c * cells + r, c * cells + s] = vInv[r, s];
            return GM.Multiply(lift, Map(k3));
        }
        var vRev = GM.Zero(cells);                                                    // V(ρ) = P·ρᵀ·P: the cell (m, n) to (3 − n, 3 − m)
        for (int m = 0; m < Levels; m++)
            for (int n = 0; n < Levels; n++)
                vRev[Levels * (Levels - 1 - n) + (Levels - 1 - m), Levels * m + n] = GaussianRational.One;
        var vSwap = GM.Identity(cells);                                               // the populations of m = 1/2 and −1/2 swapped
        vSwap[5, 5] = vSwap[10, 10] = GaussianRational.Zero;
        vSwap[5, 10] = vSwap[10, 5] = GaussianRational.One;
        var jOwn = (J0: Q(2, 5), J1: ja.J1, J2: ja.J2);
        var jOwnMoved = (J0: Q(2, 5), J1: ja.J1, J2: ja.J2 + Q(1, 3));
        var jSwapped = (J0: Q(2, 5), J1: ja.J2, J2: ja.J1);
        BigRational Sum3(BigRational a, BigRational b) => a + b + kk;
        var lOpp = Block(Pool(ja, qa, wa), Pool(jOwn, -qa, wa), e0, e1);
        bool third = CarriesOn(Third(e0, e1, vRev), lOpp, Constant(Sum3(ca2, Centres(jOwn).C2)), false)
                     && CarriesOn(Third(e0, e1, vRev), lOpp, Constant(Sum3(ca1, ca1)), true);
        bool thirdControls = !CarriesOn(Third(e0, e1, vRev), Block(Pool(ja, qa, wa), Pool(jOwnMoved, -qa, wa), e0, e1),
                                        Constant(Sum3(ca2, Centres(jOwnMoved).C2)), false);
        third &= CarriesOn(Third(e0, e1, vSwap), Block(Pool(ja, qa, wa), Pool(jSwapped, qb, wa), e0, e1), Constant(Sum3(ca1, ca1)), true);
        thirdControls &= !CarriesOn(Third(e0, e1, vSwap), Block(Pool(ja, qa, wa), Pool(jSwapped, qb, wb), e0, e1), Constant(Sum3(ca1, ca1)), true);
        var lJ0 = Block(Pool(ja, qa, wa), Pool(jOwn, qa, wa), e0, e1);
        third &= CarriesOn(Third(e0, e1, GM.Identity(cells)), lJ0, Constant(Sum3(ca2, Centres(jOwn).C2)), false)
                 && CarriesOn(Third(e0, e1, GM.Identity(cells)), lJ0, Constant(Sum3(ca1, ca1)), true);
        // balanced splittings (the first classified point): V the sum of the pools' centred 2 × 2s on each bright order block,
        // V² a nonzero multiple of 1 there, so V⁻¹ = V / V²
        var balA = classified[0].A; var balB = classified[0].B;
        var poolA = Pool(balA.J, balA.q, balA.w); var poolB = Pool(balB.J, balB.q, balB.w);
        var vBal = GM.Identity(cells);
        foreach (var (m0, n0, m1, n1) in new[] { (0, 1, 2, 3), (1, 0, 3, 2), (0, 2, 1, 3), (2, 0, 3, 1) })
        {
            int i0 = Levels * m0 + n0, i1 = Levels * m1 + n1;
            int[] ix = { i0, i1 };
            var v = GM.Zero(2);
            foreach (var pool in new[] { poolA, poolB })
            {
                var half = (pool[i0, i0] + pool[i1, i1]) / 2;
                for (int r = 0; r < 2; r++)
                    for (int s = 0; s < 2; s++)
                        v[r, s] = v[r, s] + pool[ix[r], ix[s]] - (r == s ? half : GaussianRational.Zero);
            }
            var sq = GM.Multiply(v, v);
            third &= sq[0, 1].IsZero && sq[1, 0].IsZero && sq[0, 0] == sq[1, 1] && !sq[0, 0].IsZero;
            for (int r = 0; r < 2; r++)
                for (int s = 0; s < 2; s++)
                    vBal[ix[r], ix[s]] = v[r, s] / sq[0, 0];
        }
        third &= CarriesOn(Third(classified[0].Ea, classified[0].Eb, vBal),
                           Block(poolA, poolB, classified[0].Ea, classified[0].Eb),
                           Constant(Centres(balA.J).C2 + Centres(balB.J).C2 + classified[0].Ea + classified[0].Eb), false);
        return (identity && controls, sectors, kron, receiver && coherence, classifiedOk, third && thirdControls);
    }

    /// <summary>Whether the spectrum of a block is unchanged under λ ↦ −λ̄ − 2c, c = −Re tr/n the block's own centre: the
    /// characteristic polynomial P (Faddeev-LeVerrier over ℚ(i), monic) equals (−1)ⁿ·conj(P)(−x − 2c) coefficient by
    /// coefficient.</summary>
    private static bool KeepsWordFenceMirror(GaussianRational[,] a)
    {
        int n = a.GetLength(0);
        var p = new GaussianRational[n + 1];
        p[n] = GaussianRational.One;
        var m = GM.Zero(n);
        for (int k = 1; k <= n; k++)
        {
            var next = GM.Multiply(a, m);
            for (int i = 0; i < n; i++) next[i, i] += p[n - k + 1];
            m = next;
            var am = GM.Multiply(a, m);
            GaussianRational tr = GaussianRational.Zero;
            for (int i = 0; i < n; i++) tr += am[i, i];
            p[n - k] = -tr / (GaussianRational)new BigRational(k);
        }
        GaussianRational trace = GaussianRational.Zero;
        for (int i = 0; i < n; i++) trace += a[i, i];
        BigRational twoC = -2 * trace.Re / n;
        // (−1)ⁿ·Σ_k conj(p_k)·(−1)^k·(x + 2c)^k
        var q = new GaussianRational[n + 1];
        for (int j = 0; j <= n; j++) q[j] = GaussianRational.Zero;
        for (int k = 0; k <= n; k++)
        {
            var coef = p[k].Conjugate * (k % 2 == 0 ? 1 : -1) * (n % 2 == 0 ? 1 : -1);
            BigRational binom = 1;
            for (int j = 0; j <= k; j++)
            {
                if (j > 0) binom = binom * (k - j + 1) / j;
                BigRational pow = 1;
                for (int t = 0; t < k - j; t++) pow *= twoC;
                q[j] += coef * (GaussianRational)(binom * pow);
            }
        }
        for (int j = 0; j <= n; j++)
            if (p[j] != q[j]) return false;
        return true;
    }

    // ===== gate 13 =====

    private (bool, bool, bool, IReadOnlyList<BigRational>) ReadTripleQuanta()
    {
        // the sources: an inversion's deviation along ZI, which decays at the rate 6J₂ (gate 4), and I₊'s satellite part (its cells
        // with m + m′ = ±2), an eigenoperator at zero splitting and offset beside its central cell (m + m′ = 0); the order
        // +3 the first pulse selects keeps only their rank-3 parts, gate 4's 4/5 and the page's √6/5
        var longSource = KM.Scale(_s["ZI"], Ip(_s["ZI"], KM.Scale(_iz, new BigRational(-2))) * new BigRational(1, 4));
        var sat = KM.Zero(Levels);
        var cen = KM.Zero(Levels);
        for (int a = 0; a < Levels; a++)
            for (int b = 0; b < Levels; b++)
                if (!_ip[a, b].IsZero)
                {
                    if (TwiceM(a) + TwiceM(b) == 0) cen[a, b] = _ip[a, b];
                    else sat[a, b] = _ip[a, b];
                }
        var densities = new (long, long, long, long, long)[] { (1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0) };
        long[] lamSat = { -3, -3, 0 }, lamCen = { 0, -3, -3 };
        long[] lamLong = { 0, 0, -6 };
        bool longEigen = Enumerable.Range(0, 3).All(e =>
            KM.AreEqual(Apply(Generator(densities[e]), longSource), KM.Scale(longSource, new BigRational(lamLong[e]))));
        bool transEigen = !KM.IsZero(sat) && !KM.IsZero(cen) && Enumerable.Range(0, 3).All(e =>
        {
            var l = Generator(densities[e]);
            return KM.AreEqual(Apply(l, sat), KM.Scale(sat, new BigRational(lamSat[e])))
                   && KM.AreEqual(Apply(l, cen), KM.Scale(cen, new BigRational(lamCen[e])));
        });

        // one pathway each, as the page's count: the first pulse to the order mid, the second to −1
        Mat Path(Mat pulse, Mat source, int mid) =>
            Part(Conj(pulse, Part(Conj(pulse, source, unitary: true), mid), unitary: true), -1);
        (Mat TqL, Mat SqL, Mat TqT, Mat SqT) Paths(Mat pulse) =>
            (Path(pulse, longSource, 3), Path(pulse, _iz, 1), Path(pulse, sat, 3), Path(pulse, _ip, 1));
        K N2(Mat m) => Ip(m, m);
        bool Leaves(Mat tq, Mat sq) => !KM.IsZero(tq) && !KM.IsZero(sq) && Carries(tq, 3, -1) && Carries(sq, 1, -1);
        bool Factor(Mat tq, Mat sq, long num, long den) => N2(tq) * new BigRational(den) == N2(sq) * new BigRational(num);

        var p = Paths(R90);
        var r60 = Expo(_ix, 4);                                  // the factors' control: both pulses at 60°
        var q = r60 is null ? p : Paths(r60);
        bool longFactor = InversionRecoveryHolds && longEigen && Leaves(p.TqL, p.SqL) && Factor(p.TqL, p.SqL, 3, 8)
                          && r60 is not null && Leaves(q.TqL, q.SqL) && !Factor(q.TqL, q.SqL, 3, 8);
        bool transFactor = transEigen && Carries(_ip, 1, 1) && Leaves(p.TqT, p.SqT) && Factor(p.TqT, p.SqT, 27, 128)
                           && r60 is not null && Leaves(q.TqT, q.SqT) && !Factor(q.TqT, q.SqT, 27, 128);
        // the ratio of the two ratios at the common angles of the two pulses from 30° to 150°: each factor
        // moves with the angle, the quotient of the two squared factors stays 16/9
        bool ratio = new[] { 2, 4, 6, 8, 10 }.All(t => Expo(_ix, t) is { } rot && Paths(rot) is var a
            && Leaves(a.TqL, a.SqL) && Leaves(a.TqT, a.SqT)
            && N2(a.TqL) * N2(a.SqT) * new BigRational(9) == N2(a.TqT) * N2(a.SqL) * new BigRational(16))
            // the control: the longitudinal pulses at 30°, the transverse ones at 60°, a pair no factor gate reads, and the
            // quotient is no longer 16/9
            && r60 is not null && Expo(_ix, 2) is { } r30 && Paths(r30) is var w
            && N2(w.TqL) * N2(q.SqT) * new BigRational(9) != N2(q.TqT) * N2(w.SqL) * new BigRational(16);

        BigRational? Rat(K z) => z.TryRational(out var v) ? v : null;
        var squares = new List<BigRational>();
        if (Rat(N2(p.TqL)) is { } a1 && Rat(N2(p.SqL)) is { } b1 && Rat(N2(p.TqT)) is { } a2 && Rat(N2(p.SqT)) is { } b2
            && !b1.IsZero && !b2.IsZero && !a2.IsZero)
            squares.AddRange(new[] { a1 / b1, a2 / b2, a1 / b1 / (a2 / b2) });
        return (longFactor, transFactor, ratio, squares);
    }

    // ===== helpers =====

    private static K R(long n) => K.FromRational(new BigRational(n));

    /// <summary>Σₐ[Iₐ, [Iₐ, M]] = l(l + 1)·M and [I_z, M] = p·M: M carries rank l and order p.</summary>
    private bool Carries(Mat m, int l, int p)
    {
        Mat Comm(Mat x, Mat y) => KM.Subtract(KM.Multiply(x, y), KM.Multiply(y, x));
        var cas = KM.Add(KM.Add(Comm(_ix, Comm(_ix, m)), Comm(_iy, Comm(_iy, m))), Comm(_iz, Comm(_iz, m)));
        return KM.AreEqual(cas, KM.Scale(m, new BigRational(l * (l + 1)))) && KM.AreEqual(Comm(_iz, m), KM.Scale(m, new BigRational(p)));
    }

    /// <summary>A Hamiltonian as Core writes it in Souza et al.'s strings.</summary>
    private static GaussianRational[,] FromStrings(SecularHamiltonian h) => Spin32Strings.Hamiltonian(h)
        .Aggregate(GM.Zero(4), (acc, t) => GM.Add(acc, GM.Scale(Spin32Strings.Matrix(t.Label), t.Coefficient)));

    /// <summary>A matrix whose entries lie in ℚ(i), as Gaussian rationals; anything else throws.</summary>
    private static GaussianRational[,] ToGaussian(Mat m)
    {
        var r = GM.Zero(m.GetLength(0), m.GetLength(1));
        for (int i = 0; i < m.GetLength(0); i++)
            for (int j = 0; j < m.GetLength(1); j++)
            {
                var z = m[i, j];
                if (Enumerable.Range(1, K.Degree - 1).Any(e => e != 6 && !z[e].IsZero))
                    throw new InvalidOperationException($"{z} is not in ℚ(i).");
                r[i, j] = new GaussianRational(z[0], z[6]);                         // i = ζ⁶
            }
        return r;
    }

    /// <summary>The value of a number the gate requires to be rational; anything else throws rather than being truncated.</summary>
    private static BigRational Rational(K z) =>
        z.TryRational(out var q) ? q : throw new InvalidOperationException($"{z} is not rational.");

    private static K Inverse(K z)
    {
        if (!z.TryRational(out var q) || q.IsZero) throw new InvalidOperationException($"{z} is not a non-zero rational.");
        return K.FromRational(BigRational.One / q);
    }

    /// <summary>√r for a rational r ≥ 0 whose root lies in ℚ(√2, √3): r, r/2, r/3 or r/6 a rational square.</summary>
    private static K SqrtOf(BigRational r)
    {
        foreach (var (div, root) in new[] { (1, K.One), (2, K.Sqrt2), (3, K.Sqrt3), (6, K.Sqrt2 * K.Sqrt3) })
            if (RationalSqrt(r / div) is { } q) return root * q;
        throw new InvalidOperationException($"√{r} is not in ℚ(√2, √3).");
    }

    private static BigRational? RationalSqrt(BigRational r)
    {
        if (r.Sign < 0) return null;
        var n = ISqrt(r.Numerator);
        var d = ISqrt(r.Denominator);
        return n * n == r.Numerator && d * d == r.Denominator ? new BigRational(n, d) : null;
    }

    private static System.Numerics.BigInteger ISqrt(System.Numerics.BigInteger v)
    {
        if (v.IsZero) return v;
        var x = v;
        var y = (x + 1) / 2;
        while (y < x) { x = y; y = (x + v / x) / 2; }
        return x;
    }

    private static Mat Diag(params K[] entries)
    {
        var m = KM.Zero(entries.Length);
        for (int i = 0; i < entries.Length; i++) m[i, i] = entries[i];
        return m;
    }

    private static Mat Mat2(K a, K b, K c, K d)
    {
        var m = KM.Zero(2);
        (m[0, 0], m[0, 1], m[1, 0], m[1, 1]) = (a, b, c, d);
        return m;
    }

    /// <summary>U·M·U⁻¹ for a permutation (U⁻¹ = Uᵀ) or, with <paramref name="unitary"/>, a unitary (U⁻¹ = U†).</summary>
    private static Mat Conj(Mat u, Mat m, bool unitary = false) =>
        KM.Multiply(u, m, unitary ? KM.Adjoint(u) : KM.Transpose(u));

    /// <summary>The permutation from Souza et al.'s index 2·bit₁ + bit₂ to the page's 2a + b.</summary>
    private static Mat Relabel(Func<int, int, int> a, Func<int, int, int> b)
    {
        var p = KM.Zero(Levels);
        for (int k = 0; k < Levels; k++)
        {
            int b1 = k >> 1, b2 = k & 1;
            p[2 * a(b1, b2) + b(b1, b2), k] = K.One;
        }
        return p;
    }

    private static (int V1, int V2) SouzaV(int a, int b)
    {
        static int Z(int bit) => 1 - 2 * bit;
        return ((Z(a >> 1) - Z(b >> 1)) / 2, (Z(a & 1) - Z(b & 1)) / 2);
    }

    private static int Kz(string label) => label.Count(c => c is 'X' or 'Y');

    /// <summary>⟨A, B⟩ = Tr(A†B).</summary>
    private static K Ip(Mat a, Mat b) => KM.Trace(KM.Multiply(KM.Adjoint(a), b));

    /// <summary>The string coefficients Tr(S·M)/4 that are not zero.</summary>
    private Dictionary<string, K> StringsOf(Mat m)
    {
        var r = new Dictionary<string, K>();
        foreach (var l in Labels)
        {
            var s = _s[l];
            var t = K.Zero;
            for (int i = 0; i < Levels; i++)
                for (int j = 0; j < Levels; j++)
                    if (!s[i, j].IsZero && !m[j, i].IsZero) t += s[i, j] * m[j, i];
            if (!t.IsZero) r[l] = t * new BigRational(1, 4);
        }
        return r;
    }

    /// <summary>The superoperator applied to a 4 × 4 operator, vec index 4i + j.</summary>
    private static Mat Apply(Mat super, Mat op)
    {
        var r = KM.Zero(Levels);
        for (int a = 0; a < Levels; a++)
            for (int b = 0; b < Levels; b++)
                for (int i = 0; i < Levels; i++)
                    for (int j = 0; j < Levels; j++)
                        if (!op[i, j].IsZero && !super[Levels * a + b, Levels * i + j].IsZero)
                            r[a, b] += super[Levels * a + b, Levels * i + j] * op[i, j];
        return r;
    }

    /// <summary>The operator Schmidt rank of a two-qubit operator across its two bits: the rank of the realigned
    /// matrix R[(i₁, j₁), (i₂, j₂)] = U[(i₁, i₂), (j₁, j₂)] over ℚ(ζ₂₄).</summary>
    private static int SchmidtRank(Mat u)
    {
        var r = KM.Zero(Levels);
        for (int row = 0; row < Levels; row++)
            for (int col = 0; col < Levels; col++)
                r[row, col] = u[2 * (row / 2) + col / 2, 2 * (row % 2) + col % 2];
        return KM.Rank(r);
    }

    // ===== IInspectable =====

    public string DisplayName => "the experiment in strings (spin 3/2, Souza et al.'s bits, exact over ℚ(ζ₂₄))";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    public string Summary =>
        $"fifteen gates on preparation, pulses, phase cycle, receiver and pools in strings, one pool's two triple quanta, two scans, a spin whose surroundings depend on the pool and the field's own control, {(AllHold ? "all holding" : "NOT all holding")}: " +
        $"the labelling {Verdict(LabellingHolds, "holds", "FAILS")}, the coherence order {Verdict(CoherenceOrderHolds, "holds", "FAILS")}, " +
        $"unitality and the thermal source {Verdict(UnitalityHolds, "hold", "FAIL")}, the inversion recovery {Verdict(InversionRecoveryHolds, "holds", "FAILS")}, " +
        $"the turn about z {Verdict(TurnHolds, "holds", "FAILS")}, the phase cycle {Verdict(PhaseCycleHolds, "holds", "FAILS")}, " +
        $"the 180° pulse {Verdict(Pulse180Holds, "holds", "FAILS")}, the echo {Verdict(EchoHolds, "holds", "FAILS")}, " +
        $"the 180° pulse in the page's bits {Verdict(Pulse180PageBitsHolds, "holds", "FAILS")}, the 90° pulse {Verdict(Pulse90Holds, "holds", "FAILS")}, " +
        $"the receiver {Verdict(ReceiverHolds, "holds", "FAILS")}, the pools {Verdict(PoolsHold, "hold", "FAIL")}, " +
        $"the two triple quanta {Verdict(TripleQuantaHold, "hold", "FAIL")}, two scans {Verdict(TwoScansHold, "hold", "FAIL")}, " +
        $"a spin whose surroundings depend on the pool {Verdict(PoolLabelHolds, "holds", "FAILS")}; " +
        $"every φ of a pulse read at the 24 phases k·15° (the turn about z at k·30°, its half-angle at k·15°), every point at the five unit points (the triple quanta at three of them, zero splitting and offset); a spin whose surroundings depend on the pool at its own points.";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return Node("the labelling",
                $"the page's bits through a CNOT and a swap (b = bit 1, a = bit 1 XOR bit 2): I_z = Z_b + Z_a·Z_b/2 and ZZ → Z_a " +
                $"{Verdict(LabellingReproducesIz, "hold", "FAIL")}; every string to ± one string, the page's seven images among them, " +
                $"{Verdict(LabellingSignedImages, "holds", "FAILS")}; {StringsMovedInKz} of the 15 strings besides II land on another k_Z; " +
                $"a and b the other way round {Verdict(WrongAssignmentFails, "do not reproduce I_z", "DO reproduce I_z (FAILS)")}.");
            yield return Node("the coherence order",
                $"p = 2v₁ + v₂, k_Z = |v₁| + |v₂| and the popcount difference v₁ + v₂ on all sixteen cells " +
                $"{Verdict(OrderIsWeightedBitOrders, "hold", "FAIL")}; p = v₁ + 2v₂ {Verdict(SwappedWeightsFail, "fails", "does NOT fail")}; " +
                $"in the page's bits v = (±1, 0), (0, ±1) {Verdict(PageBitsDoNotFixOrder, "each carry two orders", "do NOT each carry two orders")}.");
            yield return Node("unitality and the thermal source",
                $"the generator {Verdict(GeneratorLinear, "is linear in (J₀, J₁, J₂, q, ω)", "is NOT linear")} (guarded at {string.Join(" and ", GenericPoints)}); " +
                $"L(II) = 0 and Tr L(S) = 0 {Verdict(UnitalAndTracePreserving, "at every point", "FAIL")}; amplitude damping on bit 1 " +
                $"{Verdict(AmplitudeDampingMovesIdentity, "keeps the traces and moves the identity", "does NOT behave as the control")}; " +
                $"−L(I_z) = 6J₂·ZI + 3J₁·IZ {Verdict(ThermalSourceHolds, "at every point, so the thermal source is (ε/4)(6J₂·ZI + 3J₁·IZ)", "FAILS")}.");
            yield return Node("the inversion recovery",
                $"ZI at −6J₂ and IZ at −6J₁ {Verdict(LongitudinalEigenoperators, "at every point", "FAIL")}; " +
                $"the rank-3 population in units of the equilibrium's rank-1 amplitude, on (1, e^(−6J₂t), e^(−6J₁t)): " +
                $"inversion {string.Join(", ", InversionAmplitudes)}, saturation {string.Join(", ", SaturationAmplitudes)} " +
                $"{Verdict(InversionRecoveryHolds, "(4/5 against 2/5, zero when J₁ = J₂)", "(NOT as stated)")}.");
            yield return Node("the turn about z",
                $"e^(−iφI_z) = e^(−iφZ) ⊗ e^(−iφZ/2), the cells turned by e^(−i(2v₁ + v₂)φ), and Z ⊗ diag(1, i)·e^(−3iπ/4) at 90° " +
                $"{Verdict(TurnFactorsInSouzaBits, "hold", "FAIL")}; in the page's bits e^(−iφZ_b)(cos(φ/2) − i·sin(φ/2)·Z_aZ_b) " +
                $"{Verdict(TurnFormInPageBits, "holds", "FAILS")}, operator Schmidt ranks at φ = 30°·k: {string.Join(", ", TurnRanksInPageBits)} " +
                $"{Verdict(TurnHolds, "(a product exactly at the multiples of 180° among them)", "(NOT as stated)")}.");
            yield return Node("the phase cycle",
                $"n steps keep p′ − p ≡ p₀ (mod n), n = 1 … 8, {Verdict(CycleKeepsResidue, "exactly", "FAIL")}; a pulse's phase on a pathway " +
                $"{Verdict(PathwayPhase, "is e^(−i(p′ − p)φ) at every φ, the turned pulse the pulse about its own axis at the 24 phases", "is NOT as stated")}; " +
                $"eight steps of the 90° pulse on T₃₀ {Verdict(EightStepsOnTheSpin, "keep exactly the order 3, 1 or 2, of which the spin has none at 2; two steps keep more", "do NOT keep one order")}.");
            yield return Node("the 180° pulse",
                $"i·(X·e^(2iφZ)) ⊗ (X·e^(iφZ)) {Verdict(Pulse180IsAProduct, "at every φ, |m⟩⟨m′| → |−m⟩⟨−m′|", "FAILS")}; every string on its k_Z " +
                $"{Verdict(Pulse180KeepsKz, "at every φ", "NOT kept")}; ± itself at 0° and 90° {Verdict(Pulse180SignedAtQuarterTurns, "(not at 45°)", "FAILS")}; " +
                $"the 90° pulse {Verdict(Pulse90MovesKz, "sends IZ to XY", "does NOT send IZ to XY")}.");
            yield return Node("the echo",
                $"the 180° pulse at 0° (ρ ↦ RρR†, R = i·XX) reverses ZI + IZ/2 and keeps ZZ{Verdict(EchoReversesOffsetKeepsSplitting, "", " (FAILS)")}; no plain one-site monomial " +
                $"sandwich reverses both {Verdict(NoPlainSandwichReversesBoth, "(all sixteen kinds read)", "(one DOES: FAILS)")}; ρ ↦ ρᵀ " +
                $"{Verdict(TransposeReversesBothAndIsNoPulse, "reverses each and both and is no pulse (its Choi matrix, read off it, has −1)", "FAILS")}; " +
                $"the Theodolite's reading of the same is the verifier's.");
            yield return Node("the 180° pulse in the page's bits",
                $"operator Schmidt ranks at 0°, 90°, 30°, 45°: {string.Join(", ", Pulse180RanksInPageBits)}, the pulse i·IX at 0° (a flip of b alone) and −i·ZY at 90°" +
                $"{Verdict(Pulse180PageBitsHolds, "", " (NOT as stated)")}.");
            yield return Node("the 90° pulse",
                $"I_z → −I_y, ZI → −(√3/2)·IY − YX/2, T₃₀ onto ±3 with 5/16 at each, and the turn's factoring{Verdict(Pulse90Images, "", " (FAILS)")}; operator Schmidt " +
                $"rank in Souza et al.'s bits {string.Join(", ", Pulse90RanksInSouzaBits)} at 0° and 15° (every phase by the factoring turn), " +
                $"in the page's bits {string.Join(", ", Pulse90RanksInPageBits)} at 0°, 30°, 45°, 90° {Verdict(Pulse90Holds, "(as stated)", "(NOT as stated)")}.");
            yield return Node("the receiver",
                $"I₊'s cells at v = (0, 1) (√3) and (1, −1) (2), squared norms 6 : 4{Verdict(ReceiverCells, "", " (FAIL)")}; Tr(I₊·ρ) " +
                $"{Verdict(ReceiverReadsRankOne, "reads only rank 1 at order −1 (T₂,₋₁, T₃,₋₁ and a 90° pulse's image of T₃₀ invisible)", "does NOT read as stated")}; " +
                $"relaxation at zero splitting and offset {Verdict(RelaxationCarriesRankThree, "carries a unit T₃,₋₁ into T₁,₋₁ with ±√6/5 on e^(−3(J₀ + J₁)t) and e^(−3(J₁ + J₂)t)", "does NOT carry as stated")}; " +
                $"the splitting and the dynamic shift {Verdict(SplittingAndShiftInView, "bring it into view at second and at first order, Tr(I₊·[H_LS, T]) = 48√3·(2K₁ − K₂) for T = 2(IX − i·IY) − √3(XX + YY − i(YX − XY)) ∝ T₃,₋₁", "do NOT as stated")}; " +
                $"operator Schmidt rank {ReceiverRanks[0]} in Souza et al.'s bits, {ReceiverRanks[1]} in the page's {Verdict(ReceiverRanks.SequenceEqual(new[] { 2, 3 }), "(as stated)", "(NOT as stated)")}.");
            yield return Node("the pools",
                $"|1⟩⟨0| at (1 − f₀)k and |0⟩⟨1| at f₀k on a label bit: X, Y at −k/2, Z at −k, the arrow k(2f₀ − 1) " +
                $"{Verdict(PoolTransferMatrix, "at every f₀ and k", "FAIL")}; the fractions {Verdict(PoolSteadyState, "are the steady state, the swapped rates not", "are NOT the steady state")}; " +
                $"the heights and the arrow are what LetterCube reads for a one-site jump (named, not run).");
            yield return Node("the two triple quanta",
                $"one pathway each, as One Sodium Pool or More's count reads them: the longitudinal triple quantum over its single quantum " +
                $"√6/4·|d| (squared 3/8) with the two pulses at 90° and another value at 60°{Verdict(LongitudinalTripleQuantum, "", $" (FAILS, squared read {SquareRead(0)})")}; " +
                $"the transverse one 3√6/16·|d| (squared 27/128), another at 60°{Verdict(TransverseTripleQuantum, "", $" (FAILS, squared read {SquareRead(1)})")}; the ratio of the two " +
                $"ratios 4/3 whatever d is, both triple quanta leaving as T₃,₋₁ and both single quanta as T₁,₋₁, and at each angle read, 30°, 60°, " +
                $"90°, 120° and 150°, the two pulses sharing it in both sequences{Verdict(TripleQuantumRatio, "", " (FAILS)")}.");
            yield return Node("two scans",
                $"the first 90° pulse at ±135° about its phase step, the receiver fixed (One Sodium Pool or More's PC2): one common turn " +
                $"times the mean over {{1, the turn at 270°}} {Verdict(TwoScanFactorization, "on all sixteen strings, not with the turn at 90° in its place", "FAILS")}; " +
                $"a map on what the pulse makes of the quiet edge {Verdict(TwoScanOnTheQuietEdge, "(II, ZI, IZ, ZZ; on none of the twelve other strings)", "(FAILS)")}; " +
                $"the quiet edge at 1, v = (0, ±1) at −1/√2, v = (±1, 0) at 0, XX + YY and XY − YX at −1/√2, XX − YY and XY + YX at +1/√2 " +
                $"{Verdict(TwoScanStringWeights, "(XX alone no eigenstring; the factor alone (1 + i)/2 on the order 1, (1 − i)/2 on the order 3)", "(FAIL)")}; the mean over {{1, a turn at k·15°}} idempotent at k = " +
                $"{string.Join(", ", TwoScanProjectorTurns)}, exactly where the conjugation squares to 1{Verdict(TwoScanInvolutionCriterion, ", the turn at 180° IZ keeping the strings whose second letter is I or Z, and over a Hadamard on bit 2, no Pauli string, idempotent too", " (FAILS)")}; " +
                $"a step of 150° leaves {Verdict(TwoScanStepResidual, "1/2 = sin 30° at v = (1, 0)", "NOT sin 30° (FAILS)")}.");
            yield return Node("a spin whose surroundings depend on the pool",
                $"on the cells a pool label carries, Z ⊗ S (the label's Z times S(X) = Γ₀·Xᵀ) carries L to −L minus a shift, one number on each " +
                $"pool and sector, 2·(e + c₁) dark and 2·(e + c₂) bright, {Verdict(PoolLabelPriceIdentity, "exactly at four points of each pool's own densities, splitting and offset, and neither without the label's Z nor with the bright shift set to the dark one", "FAILS")}; " +
                $"one shift on a sector {Verdict(PoolLabelSectorNumbers, "carries it where e + c₁ (dark) or e + c₂ (bright) is the same in both pools: both, the dark alone, the bright alone, neither at the four points", "does NOT carry as stated")}; " +
                $"where the pools act alike on a sector, M_W ⊗ S {Verdict(PoolLabelAlikeAtAnyFraction, "carries it at an unequal fraction: both sectors of identical pools, the dark alone where only the splitting differs, neither where the offset differs", "does NOT carry as stated")}; " +
                $"the label-summed state and one dark coherence's 2 × 2 {Verdict(PoolLabelReceiverAndCoherence, "as stated (identical pools evolve as one in the sum, M_W invertible, from the fractions alone, and sending the steady state to its decaying difference, the 2 × 2 closed in the assembled block, s² real where the two cells' total decay rates or their frequencies agree, not where both differ, and the characteristic polynomial's mirror with it)", "NOT as stated")}; " +
                $"the bright order blocks' and the populations' verdicts {Verdict(PoolLabelClassified, "as stated at eleven points (each bright order block's and the populations' mirror, read by the characteristic polynomial, agrees with the prediction from the parameters: the first condition, or equal offsets and an equal 9J₂² − 4q² or 9J₁² − 4q², or the pools' J₁ and J₂ equal or swapped)", "NOT as stated")}; " +
                $"a third map, M_sw ⊗ (V⁻¹·S) with M_sw = X·diag(e₀, e₁)·Z, {Verdict(PoolLabelThirdMap, "carries the sector to −L − (c(0) + c(1) + k) at four points (opposite splittings at equal offsets, both sectors, V = ρ transposed and conjugated by the reversal of m; J₁ and J₂ swapped at equal offsets, the dark sector, V the swap of the populations of m = ±1/2; pools differing only in J₀, V = 1; balanced splittings, the bright sector, V the sum of the centred 2 × 2s), and not at two controls", "NOT as stated")}; " +
                $"the rest of the verifier's reading (the block's derivation, every symbolic reading, the whole-sector readings at points, the fast-exchange series, the third map's cases with every parameter a symbol and the stratum it does not reach, the qubit) is the verifier's.");
            yield return Node("the field",
                $"ranks over ℚ(ζ₂₄) through the regular representation: the controls {Verdict(FieldRankControl, "read 1, 1, 2", "FAIL")}.");
        }
    }

    private string SquareRead(int i) => TripleQuantumSquares.Count > i ? TripleQuantumSquares[i].ToString() : "nothing";

    private static IInspectable Node(string name, string summary) =>
        new InspectableNode(displayName: name, summary: summary, provenance: NodeProvenance.Live);

    public InspectablePayload Payload => InspectablePayload.Empty;
}
