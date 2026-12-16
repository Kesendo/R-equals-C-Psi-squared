using System.Collections.Generic;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>F174, the odd half of the trace: for H Hermitian and a jump part 𝒥 = Σγ J·J† at positive rates with
/// (i) Σγ J†J a multiple of 1, (ii) 𝒥 self-adjoint in the Hilbert-Schmidt product and (iii) Tr 𝒥 = Σγ|Tr J|² = 0 (Pauli
/// strings, traceless Hermitian involutions, traceless unitary jumps with their adjoints at equal summed rates, F172's clock pair),
/// Tr e^{t(L−μ)} − Tr e^{−t(L−μ)} = 2·Σ_{m odd} S_m(t) ≥ 0 at every t ≥ 0, S_m the part of the forward trace with m jumps,
/// a sum of squared moduli of traces (the Dyson series; the backward trace is the complex conjugate of the forward trace of
/// L₀ − 𝒥, which carries (−1)^m). So the first odd centred power sum that is not zero is positive. Each premise broken
/// alone can turn it negative. Without the premises the histories with an odd number of jumps still never take the odd half
/// below zero; under cooling and heating F137's third-moment arrow term is the contribution of the history without a jump
/// (the proof's §2 and §3; the witness's Splits read §3's split of p₃).
///
/// <para>Anchor: <c>docs/proofs/PROOF_ODD_HALF_OF_THE_TRACE.md</c>; live in <see cref="OddHalfOfTheTraceWitness"/>
/// (<c>inspect --root oddhalf</c>). The sign in F117 (<see cref="RCPsiSquared.Diagnostics.F87.WindowedConverseAllGammaClaim"/>)
/// and in the sodium chain's p_{4d+3} is its case at the first odd order.</para></summary>
public sealed class OddHalfOfTheTraceClaim : Claim
{
    public OddHalfOfTheTraceClaim()
        : base("F174 the odd half of the trace: for H Hermitian and a jump part with Σγ J†J ∝ 1, self-adjoint and traceless, Tr e^{t(L−μ)} − Tr e^{−t(L−μ)} ≥ 0 at every t ≥ 0, so the first odd centred power sum that is not zero is positive",
               Tier.Tier1Derived,
               "docs/proofs/PROOF_ODD_HALF_OF_THE_TRACE.md + " +
               "compute/RCPsiSquared.Diagnostics/Foundation/OddHalfOfTheTraceWitness.cs (live, inspect --root oddhalf)")
    {
    }

    /// <summary>Where this theorem gives a sign the registry holds by another route: the first odd order of both.</summary>
    public string CasesAtTheFirstOddOrder =>
        "F117 (WindowedConverseAllGammaClaim): Z dephasing on every site with a lit chiral, its non-negativity at the first odd " +
        "order (its classes, selection rule and strict positivity are its own); the sodium chain (SodiumChainMirrorLadderClaim, " +
        "SodiumMomentDistanceWitness): p_{4d+3} at least zero, its jump part Pauli-string dephasing. No typed edge joins them: " +
        "both were derived on routes of their own, and a parent edge would say they rest on this theorem.";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("cases at the first odd order (no typed edge)", summary: CasesAtTheFirstOddOrder);
            yield return new InspectableNode("live witness (inspect --root oddhalf)", summary: "OddHalfOfTheTraceWitness");
        }
    }

    public override string DisplayName =>
        "F174: the odd half of the trace is not negative at t ≥ 0 where Σγ J†J ∝ 1 and the jump part is self-adjoint and traceless";

    public override string Summary =>
        "g(t) = Tr e^{t(L−μ)} − Tr e^{−t(L−μ)} = 2·Σ_{m odd} S_m(t) ≥ 0 at t ≥ 0, S_m a sum over histories of m jumps of |Tr(V J ⋯ J V)|²; " +
        $"the first odd p_k that is not zero is positive; each premise broken alone can turn it negative ({Tier.Label()})";
}
