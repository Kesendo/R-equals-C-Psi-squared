using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.F86;

/// <summary>The substantive open theoretical items remaining for F86: the "what's missing
/// for full Tier 1 promotion" list from <c>docs/proofs/PROOF_F86_QPEAK.md</c>.</summary>
public static class F86OpenQuestions
{
    public static IReadOnlyList<OpenQuestion> Standard { get; } = new[]
    {
        new OpenQuestion(
            "Item 1' (c=2): analytical (α_subclass, β_subclass) for HWHM_left/Q_peak",
            "F86HwhmClosedFormClaim (Tier2Empirical, c=2) reads HWHM_left/Q_peak as " +
            "`floor + α_subclass · g_eff + β_subclass` over 22 N=5..8 envelope anchors. The floor " +
            "0.72648928 IS derived (C2BareDoubledPtfClosedForm, the bare envelope ratio); the " +
            "(α, β) are a line through the anchors, and the anchors do not support a linear law: " +
            "Endpoint and Flanking (four chain lengths each, canonical peaks) miss a line by up to " +
            "1.3e-3 and 4.2e-4, Mid and CentralSelfPaired have two points. Tier 1 derivation requires " +
            "the lift analytically from the " +
            "rank-1-bridge + intra-dispersion structure (the 2×2 model's floor + the " +
            "intra-channel dispersion lift; the inter-coupling octic-residual lift suspicion " +
            "is refuted, two-dial scout 2026-06-11) per PROOF_F90_F86C2_BRIDGE.md.",
            "Direction (b''): full block-L analytical lift via F89 cyclotomic Φ_{N+1}. The " +
            "single-cluster-pair internal-mixing hypothesis (single 10×10 JW cluster-pair " +
            "sub-block, ‖xB(Q)‖_F observable) is refuted (no Lorentzian shape); the two-dial " +
            "scout (2026-06-11) further located the lift in the intra-channel dispersion (the " +
            "inter-channel coupling only renormalizes Q_peak/g_eff), refuting the " +
            "cross-cluster-pair guess too.",
            "docs/proofs/PROOF_F86_QPEAK.md Item 1 (c=2); " +
            "docs/proofs/PROOF_F90_F86C2_BRIDGE.md (numerical Tier-1 via F90 bridge)"),
        new OpenQuestion(
            "Item 4': extend 4-mode construction to c≥3",
            "Which modes a reduced model at c≥3 needs. One quartet (|c_{2k−1}⟩, |c_{2k+1}⟩, |u_0^{(k)}⟩, " +
            "|v_0^{(k)}⟩) per adjacent-channel pair (HD=2k−1, HD=2k+1), k ∈ {1, …, c−1}, gives 3c−2 modes " +
            "and no answer at any c≥3: K_b ≡ 0, because of these modes the reading sees |c_1⟩ " +
            "alone, and every bond carries |c_1⟩ out of their span (MultiKResonanceScanTests; PROOF_F86E_INTER_CHANNEL_LIMIT, Section 8).",
            "Take in the directions M_H_per_bond[b]·|c_1⟩ that the quartets leave out, or go by F89's " +
            "path-k machinery (PROOF_F90_F86C2_BRIDGE.md, Item 4'); check against the full block-L at " +
            "c=3, c=4 first.",
            "docs/proofs/PROOF_F86_QPEAK.md Item 4'; docs/proofs/PROOF_F86B_OBSTRUCTION.md Item 2"),
        new OpenQuestion(
            "Item 5: the limit of σ_0(c ≥ 3, N) for N → ∞ (at c=2 it is √(3 + 3√3), F86e)",
            "At c=2 the limit is √(3 + 3√3) = 2.8629 (F86e, `SigmaZeroLimitClaim`): the inter-channel coupling moves the " +
            "shared excitation one step at a time, and one operator joins the two walks that start at a site, which holds a " +
            "state there. For c ≥ 3 the same rule holds with c − 1 shared excitations (`InterChannelWalks.Form`), and two " +
            "bounds are proved: 8(c − 2) + 3 + 3√3 ≤ lim σ_0² ≤ (c − 1)(3 + 3√3), that is 4.0244 to 4.0487 at c=3. What " +
            "remains OPEN is c ≥ 3: whether the lower bound is the limit. The computed values rise towards it and stay below it " +
            "(c=3: 4.0214 at N=40, 4.0233 at N=60).",
            "Show that no state holds two shared excitations at the extra one: an upper bound for c − 1 walkers that exclude " +
            "each other beside one extra excitation. A product of the c=2 vectors does not give it; a bound state of two " +
            "would lift the limit above the lower bound.",
            "docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md (Sections 7 and \"What stays open\"); " +
            "simulations/f86e_inter_channel_limit_gate.py"),
    };
}
