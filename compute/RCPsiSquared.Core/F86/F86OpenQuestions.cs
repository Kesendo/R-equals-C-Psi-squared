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
            "rank-1-bridge + intra-dispersion structure (F89 AT-locked F_a/F_b floor + " +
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
            "and no answer: at c=3, N=5..7, K_b ≡ 0, because of these modes the reading sees |c_1⟩ " +
            "alone, and every bond carries |c_1⟩ out of their span (MultiKResonanceScanTests).",
            "Take in the directions M_H_per_bond[b]·|c_1⟩ that the quartets leave out, or go by F89's " +
            "path-k machinery (PROOF_F90_F86C2_BRIDGE.md, Item 4'); check against the full block-L at " +
            "c=3, c=4 first.",
            "docs/proofs/PROOF_F86_QPEAK.md Item 4'; docs/proofs/PROOF_F86B_OBSTRUCTION.md Item 2"),
        new OpenQuestion(
            "Item 5: derive the σ_0(c ≥ 3, N → ∞) asymptote (the c=2 case is closed by F86e)",
            "F86e closed the c=2 case. σ_0(c=2) = ‖[Π_HD1, M_H]‖ is a commutator operator norm " +
            "(typed `SigmaZeroCommutatorNormClaim`, Tier1Derived, bit-exact N=5..8); in the F89 " +
            "Bloch / OBC-sine basis it is the Schur-multiplier norm ‖Π̃_HD1 ⊙ ΔDiff‖. Its asymptote " +
            "σ_0(c=2, N → ∞) ≈ 2.8629 ± 1e-4 (parity-split Aitken over even-N / odd-N subsequences, " +
            "γ-independent) is non-elementary by characterisation, not by gap: the Δ-ordered " +
            "commutator is neither Toeplitz (diagonal CV ≈ 0.37) nor Hankel (anti-diagonal CV grows " +
            "with N), so the asymptote is neither a Fourier-symbol supremum nor a Nehari symbol " +
            "distance, but a genuine Schur-multiplier-norm constant. Closed-form candidates stay " +
            "ruled out at 1e-4 precision: 2√2 (the N=7 finite-size crossing, not the limit), " +
            "√(41/5) ≈ 2.86356, √(8 + π/16) ≈ 2.86292. What remains OPEN is c ≥ 3, where the " +
            "commutator identity does not hold (the HD spectrum has more than two values, so " +
            "Π_HD1 + Π_HD3 ≠ I): the higher-c sweet-spot N_c* where σ_0/√(2(c−1)) crosses 2.0 is " +
            "unknown (c=3 N=11 ratio 1.973, c=4 N=8 ratio 0.890), and the cross-c ratios are NOT " +
            "c-independent (1.012, 0.987, 0.890 at current max N), so any c ≥ 3 closed form is " +
            "structurally per-c, not multiplicative.",
            "For c ≥ 3 the two-channel (HD ∈ {1, 3}) commutator reduction no longer applies; the " +
            "multi-HD-channel coupling structure (cf. Item 4') is the prerequisite. The c=2 " +
            "Schur-multiplier-norm characterisation is the template: the open question is whether " +
            "the c ≥ 3 σ_0 is a multi-band Schur-multiplier norm carrying the same non-elementary " +
            "verdict, or admits a per-c OBC band-edge closed form.",
            "docs/proofs/PROOF_F86_QPEAK.md (F86e resolved 2026-05-20: c=2 closed, c ≥ 3 open); " +
            "compute/RCPsiSquared.Core/F86/SigmaZeroChromaticityScaling.cs (c ≥ 3 empirical σ_0 scaling)"),
    };
}
