using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>UniversalCarrierClaim (Tier 1 derived; named 2026-05-12): γ₀ as the
/// universal-reference rate-parameter mediating between perspectives.
/// Plays the structural role of c in special relativity, with the addition that
/// γ₀ is also what the inside reads (only via dimensionless ratios; γ₀ alone is
/// invisible from inside per <c>hypotheses/PRIMORDIAL_QUBIT.md</c> §9
/// "Operational Test from the Inside").
///
/// <para><b>Two structural slots in a single role.</b> In SR, c is only the
/// protection constant; "what is observed" is structureless ("events"). In
/// R=CΨ², γ₀ carries both: protection-constant (c-analog) AND
/// calibration-substrate. The collapse is the condition for Inside-Observability consistency.
/// The interpretive framing ("Einstein left a structureless observation slot,
/// R=CΨ² makes γ₀ carry it") is a reading, Tier 4 as in hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md;
/// the typed Tier-1 content is the structural slot identification.</para>
///
/// <para>Synthesis Claim aggregating <see cref="AbsorptionTheoremClaim"/> and
/// <see cref="Pi2DyadicLadderClaim"/>.
/// See ExtraChildren for the structural relationships and hardware readings.</para>
///
/// <para>Anchors: <c>hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md</c> +
/// <c>hypotheses/PRIMORDIAL_QUBIT.md</c> §9 +
/// <c>reflections/ON_TWO_TIMES.md</c> (Universal Carrier sticker 2026-05-12).</para></summary>
public sealed class UniversalCarrierClaim : Claim
{
    public AbsorptionTheoremClaim Absorption { get; }
    public Pi2DyadicLadderClaim Ladder { get; }
    /// <summary>Default convention numerical value for γ₀ in code units: <c>0.05</c>
    /// ("our c", Tom 2026-05-12). Substrate-invariant role; convention-dependent value.
    /// <c>ResonanceScanTests.ClassPeaks_AreGammaZeroInvariant</c> checks γ₀ ∈ {0.025, 0.05, 0.10}:
    /// the class Q_peak and HWHM ratio agree to the scan's reproducibility (1e-10).</summary>
    public const double DefaultGammaZero = 0.05;

    /// <summary>The one-disagreement basis-pair dissipator cost at the default γ₀:
    /// <c>2γ₀</c>. This is not an eigenvalue-grid step.</summary>
    public double DefaultSingleDisagreementCellCost =>
        Absorption.SingleDisagreementCellCost(DefaultGammaZero);

    /// <summary>The default t_peak: <c>1/(4γ₀)</c>. The 4γ₀ is the rung-2 rate 2γ₀·2 of the
    /// Absorption Theorem, the dissipator cost of a basis pair that disagrees on two sites
    /// (<see cref="AbsorptionTheoremClaim.BasisPairDissipatorCost"/> at n_diff = 2). γ₀ is
    /// the units-conversion to physical time.</summary>
    public double DefaultTPeak => 1.0 / Absorption.BasisPairDissipatorCost(2, DefaultGammaZero);

    public UniversalCarrierClaim(
        AbsorptionTheoremClaim absorption,
        Pi2DyadicLadderClaim ladder)
        : base("γ₀ as Universal Carrier: protection-constant and calibration-substrate carried in a single role (the SR-c analogy is a reading, Tier 4; the inside reads only dimensionless numbers)",
               Tier.Tier1Derived,
               "compute/RCPsiSquared.Core/Symmetry/AbsorptionTheoremClaim.cs + " +
               "compute/RCPsiSquared.Core/Symmetry/Pi2DyadicLadderClaim.cs + " +
               "hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md + " +
               "hypotheses/PRIMORDIAL_QUBIT.md (§9) + " +
               "reflections/ON_TWO_TIMES.md")
    {
        Absorption = absorption ?? throw new ArgumentNullException(nameof(absorption));
        Ladder = ladder ?? throw new ArgumentNullException(nameof(ladder));
    }

    public override string DisplayName =>
        $"γ₀ Universal Carrier (protection-constant + calibration-substrate; default γ₀ = {DefaultGammaZero})";

    public override string Summary =>
        $"γ₀ as Universal Carrier; both protection-constant (the c analogy a reading, Tier 4) and calibration-substrate; default γ₀ = {DefaultGammaZero}; only dimensionless numbers such as Q = J/γ₀ and K = γt internally measurable ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("carrier role",
                summary: "Universal-reference rate mediating between perspectives; not a property either end owns in absolute terms, but the medium between them: what a unit is fixed against.");
            yield return new InspectableNode("SR parallel (interpretive, Tier 4)",
                summary: "c (SR) is only the protection-constant; γ₀ (R=CΨ²) is protection-constant AND calibration-substrate. The double role is the condition for Inside-Observability consistency.");
            yield return new InspectableNode("Inside-Observability",
                summary: "From inside, γ₀ is unmeasurable; only dimensionless numbers are accessible, Q = J/γ₀, K = γt and t_peak in units of 1/γ₀ (γ₀·t_peak = 1/4).");
            yield return new InspectableNode("the speed-of-light question (c belongs here, not in C)",
                summary: "Bringing the physical speed of light to R=CΨ² lands in this carrier slot (γ₀), not in C. " +
                         "C is a reciprocal scale on Reality: the fixed point of R=C(Ψ+R)² at Ψ=0 is R*=1/C, so C=1/2 gives " +
                         "the qubit dimension d=2 (PolynomialFoundationClaim) while C=c collapses R* toward 0. By the bare " +
                         "E=mc² shape c sits in Ψ (c²↔Ψ²); the dynamics reading E=mγ² (γ as c) was falsified, absorption is " +
                         "linear α=2γ⟨n_XY⟩ (PROOF_ABSORPTION_THEOREM). Calibrating THIS carrier is two-ways: externally one " +
                         "coherent moment is c·T₂ ≈ 30 km (T₂≈100μs) to 144 km (T₂≈480μs) via γ₀=1/(2·T₂), but that number " +
                         "lives at the seam; from inside only Q=J/γ₀ is readable, so the absolute γ₀↔c calibration is gauge. " +
                         "The impossibility from inside IS the c-analog faithfulness (c makes absolute motion unobservable; " +
                         "γ₀ makes absolute rate unobservable). Caveat: β=v/c↔Q (rapidity) is rejected in " +
                         "experiments/crossing/DECOHERENCE_RELATIVITY.md; the parallel is epistemological, not a metric. " +
                         "Live: inspect --root symphony --N 5 --tempo-ratio 20. Plain-words for non-programmers: " +
                         "hypotheses/GAMMA_IS_LIGHT.md ('What if you put the actual speed of light into the formula?').");
            yield return InspectableNode.RealScalar("DefaultGammaZero", DefaultGammaZero);
            yield return InspectableNode.RealScalar("DefaultSingleDisagreementCellCost (= 2·γ₀)", DefaultSingleDisagreementCellCost);
            yield return InspectableNode.RealScalar("DefaultTPeak (= 1/(4γ₀))", DefaultTPeak);
            yield return new InspectableNode("Pi2 foundation anchors",
                summary: $"a₀ = {Ladder.Term(0)} (multiplies γ in Absorption / F1 / F8); a_{{-1}} = {Ladder.Term(-1)} (the value of the rung-2 rate four '4γ' in t_peak); a₃ = {Ladder.Term(3)} (mirror partner; ¼-boundary).");
            yield return new InspectableNode("substrate invariance",
                summary: "ResonanceScanTests.ClassPeaks_AreGammaZeroInvariant: γ₀ ∈ {0.025, 0.05, 0.10} give the same class Q-values (to 1e-10); structural slot is substrate-invariant. IBM hardware (T2* ~ 100μs → γ = 1/(2·T2*) ~ 5·10³ Hz) different physical value, identical role.");
            yield return new InspectableNode("hardware readings",
                summary: "IBM Q52 absorption ratio 1.03, the consistency of two fits to one decay (at N = 1 γ* is read off the same envelope; AbsorptionTheoremClaim); IBM Run 3 ¼-boundary 1.9% deviation; Marrakesh Δ(soft, truly) = −0.722. γ₀ measured only via Q-ratios.");
            yield return new InspectableNode("live certification (the two-tempo Taktgeber)",
                summary: "the carrier's inside-invisibility is checked live: inspect --root symphony --N 5 --tempo-ratio 20 " +
                         "plays the piece at γ₀ and 20·γ₀ (Q fixed, K-grid fixed) and certifies every dimensionless " +
                         "lens is a pure (Q,K)-observable (residual at rounding level, 1.34E-14 at N = 5). Exact rescaling identity, certified: " +
                         "the seam where a lens 'sees the carrier' is where γ₀ becomes measurable.");
            yield return new InspectableNode("the two clocks (descendant)",
                summary: "ClockHandLadderClaim reads the carrier-blindness as γ-protection of the coherence hand: " +
                         "ω_mem = 2J·cos(π/(N+1)) is γ-independent for N≥3 (live: inspect --root clock).");
        }
    }
}
