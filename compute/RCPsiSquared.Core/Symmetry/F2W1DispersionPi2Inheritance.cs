using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Spectrum;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>F2 closed form (Tier 1, proven D10; ANALYTICAL_FORMULAS F2):
///
/// <code>
///   ω_k = 4·J · (1 − cos(π·k / N)),      k = 1, ..., N−1
///
///   N−1 distinct frequencies on the Heisenberg chain's (0,1) coherence block
///   (D10 Step 6: the block, not the larger Pauli w=1 sector, which is not L-invariant)
///   Tight-binding hopping 2·J
/// </code>
///
/// <para>F2 is the registry-formal entry for this dispersion.
/// The IDENTICAL closed form is exposed through
/// <see cref="W1Dispersion"/> as a typed Spectrum primitive (Tier1Derived in
/// D10). F2 inherits the dispersion from W1Dispersion and adds the Pi2-Foundation
/// anchoring readings.</para>
///
/// <para><b>Distinction from F2b:</b> F2 is the (0,1) LIOUVILLIAN coherence
/// block (the |0><j| between the ferromagnet and the single excitations) for the
/// HEISENBERG Hamiltonian, dimension N with N−1 oscillating modes, argument
/// π·k/N. F2b is the single-excitation HAMILTONIAN sector for the XY
/// Hamiltonian, dimension N, argument π·k/(N+1). Different mathematical
/// objects in different Hamiltonians.</para>
///
/// <para>The eigenvalue match is &lt; 10⁻¹². Separately, the raw-SFF producer
/// reports an FFT candidate within 1% of ω_1 at N=2-4 and N=6; it does not
/// identify that candidate at N=5 or N=7.</para>
///
/// <para>Pi2-Foundation anchors:</para>
/// <list type="bullet">
///   <item><b>BandwidthPrefactor = 4 = a_{−1}</b>: in ω_k = 4·J·(1−cos(...)).
///         Live from <see cref="Pi2DyadicLadderClaim.Term"/>(−1). It is the
///         hopping 2 times the 2 of the path Laplacian's 2 − 2cos(πk/N):
///         ω_k = 2J·(2 − 2cos(πk/N)) (D10 Steps 3 and 4).</item>
///   <item><b>HoppingFactor = 2 = a_0</b>: in tight-binding hopping 2·J.
///         Live from <see cref="Pi2DyadicLadderClaim.Term"/>(0). Same anchor
///         as F1 TwoFactor, F50 DecayRateFactor, F44 SumCoefficient.</item>
/// </list>
///
/// <para>The (N−1) mode count comes from the N-dimensional (0,1) block under the
/// Heisenberg commutator action (D10 step 4): the zero-frequency decaying mode
/// at λ = −2γ is excluded, leaving N−1 oscillation modes. It is non-oscillatory,
/// not stationary, for γ &gt; 0. The π/N argument is the open
/// chain's NEUMANN boundary condition (D10 steps 3 and 5), not a dimension
/// count.</para>
///
/// <para>Tier1Derived: F2 is Tier 1 proven in D10 via reduction to nearest-
/// neighbour tight-binding on N sites. Pi2-Foundation anchoring
/// is composition through W1Dispersion + Pi2DyadicLadder.</para>
///
/// <para>Anchors: <c>docs/ANALYTICAL_FORMULAS.md</c> F2 +
/// <c>experiments/spectral/ANALYTICAL_SPECTRUM.md</c> +
/// <c>docs/proofs/derivations/D10_W1_DISPERSION.md</c> +
/// <c>compute/RCPsiSquared.Core/Spectrum/W1Dispersion.cs</c> (typed primitive
/// with same closed form) +
/// <c>compute/RCPsiSquared.Core/Symmetry/Pi2DyadicLadderClaim.cs</c>.</para></summary>
public sealed class F2W1DispersionPi2Inheritance : Claim, IZ2AxisClaim
{

    /// <summary>The F1² / Π²_Z axis (bit_b parity, n_Y + n_Z mod 2). The
    /// canonical Pi²-Inheritance axis. The bit_a-twin (Π²_X / F61 axis) is
    /// currently not typed for this Claim.</summary>
    public Z2Axis Z2Axis => Z2Axis.BitB;

    /// <summary>The typed bit_a-twin sibling, if one exists. Currently null
    /// (no bit_a twin is typed for this Claim; this is an open slot in the
    /// cubic-architecture coverage).</summary>
    public Claim? BitATwin => null;
    public Pi2DyadicLadderClaim Ladder { get; }
    public W1Dispersion W1 { get; }

    /// <summary>The "4" prefactor in ω_k = 4J·(1−cos(πk/N)). Live from
    /// Pi2DyadicLadder a_{−1}: the hopping 2 times the path Laplacian's 2.</summary>
    public double BandwidthPrefactor => Ladder.Term(-1);

    /// <summary>The "2" in tight-binding hopping 2J. Live from Pi2DyadicLadder
    /// a_0. Same anchor as F1 TwoFactor, F50 DecayRateFactor.</summary>
    public double HoppingFactor => Ladder.Term(0);

    /// <summary>Live closed form: ω_k = 4·J·(1 − cos(π·k/N)) for k = 1..N−1.</summary>
    public double Frequency(int N, double J, int k)
    {
        if (N < 2) throw new ArgumentOutOfRangeException(nameof(N), N, "F2 requires N ≥ 2.");
        if (k < 1 || k > N - 1) throw new ArgumentOutOfRangeException(nameof(k), k, $"k must be in [1, {N - 1}]; got {k}.");
        if (J < 0) throw new ArgumentOutOfRangeException(nameof(J), J, "J must be ≥ 0.");
        return BandwidthPrefactor * J * (1.0 - Math.Cos(Math.PI * k / N));
    }

    /// <summary>The mode count for F2's dispersion: N − 1.</summary>
    public int ModeCount(int N)
    {
        if (N < 2) throw new ArgumentOutOfRangeException(nameof(N), N, "F2 requires N ≥ 2.");
        return N - 1;
    }

    /// <summary>Drift check: F2's Frequency(N, J, k) matches W1Dispersion's
    /// stored Frequencies[k − 1] for the parent W1Dispersion's (N, J).</summary>
    public bool MatchesW1DispersionParent(double tolerance = 1e-12)
    {
        for (int k = 1; k <= W1.N - 1; k++)
        {
            double f = Frequency(W1.N, W1.J, k);
            double w1f = W1.Frequencies[k - 1];
            if (Math.Abs(f - w1f) > tolerance) return false;
        }
        return true;
    }

    public F2W1DispersionPi2Inheritance(Pi2DyadicLadderClaim ladder, W1Dispersion w1)
        : base("F2 (0,1) coherence block dispersion ω_k = 4J·(1−cos(πk/N)), k=1..N−1; 4 = a_{-1}, 2J hopping = a_0; N−1 distinct frequencies",
               Tier.Tier1Derived,
               "docs/ANALYTICAL_FORMULAS.md F2 + " +
               "experiments/spectral/ANALYTICAL_SPECTRUM.md + " +
               "docs/proofs/derivations/D10_W1_DISPERSION.md + " +
               "compute/RCPsiSquared.Core/Spectrum/W1Dispersion.cs + " +
               "compute/RCPsiSquared.Core/Symmetry/Pi2DyadicLadderClaim.cs")
    {
        Ladder = ladder ?? throw new ArgumentNullException(nameof(ladder));
        W1 = w1 ?? throw new ArgumentNullException(nameof(w1));
    }

    public override string DisplayName =>
        "F2 (0,1) coherence block dispersion as Pi2-Foundation a_{-1} + a_0 + W1Dispersion inheritance";

    public override string Summary =>
        $"ω_k = 4J·(1−cos(πk/N)), k=1..N−1; 4 = a_{{-1}} (= {BandwidthPrefactor}); 2J hopping = a_0 (= {HoppingFactor}); N−1 distinct frequencies; Heisenberg (0,1) LIOUVILLIAN coherence block ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("F2 closed form",
                summary: "ω_k = 4J·(1−cos(πk/N)) for k=1..N−1; Heisenberg (0,1) coherence block; tight-binding hopping 2J on N sites; D10 derivation");
            yield return InspectableNode.RealScalar("BandwidthPrefactor (= a_{-1} = 4)", BandwidthPrefactor);
            yield return InspectableNode.RealScalar("HoppingFactor (= a_0 = 2)", HoppingFactor);
            yield return new InspectableNode("W1Dispersion source-claim edge",
                summary: $"F2 IS W1Dispersion's content at the F-formula registry level. W1Dispersion at (N={W1.N}, J={W1.J}, γ={W1.GammaZero}) gives ω_1 = {W1.Frequencies[0]:G6}; F2.Frequency(N, J, 1) = {Frequency(W1.N, W1.J, 1):G6}; drift check: MatchesW1DispersionParent = {MatchesW1DispersionParent()}");
            yield return new InspectableNode("F2 vs F2b distinction",
                summary: "F2: the (0,1) LIOUVILLIAN coherence block, Heisenberg, dim N, argument πk/N. F2b: single-excitation HAMILTONIAN, XY, dim N, argument πk/(N+1). Different operators, different sectors, different boundary conditions.");
            yield return new InspectableNode("exact and sampled checks",
                summary: "the block eigenvalues match D10 below 10⁻¹²; the raw-SFF producer separately reports an FFT candidate within 1% of ω_1 at N=2..4 and N=6, but not at N=5 or N=7");
            yield return new InspectableNode("verified frequencies",
                summary: $"N=4: ω_1 = {Frequency(4, 1.0, 1):G6}, ω_2 = {Frequency(4, 1.0, 2):G6}, ω_3 = {Frequency(4, 1.0, 3):G6}; mode count = {ModeCount(4)}");
        }
    }
}
