using RCPsiSquared.Core.Inspection;

using RCPsiSquared.Core.Knowledge;
namespace RCPsiSquared.Core.F86;

/// <summary>A formerly-claimed F86 closed form that was refuted by extended-N data. Kept
/// as a typed object — the OOP form of "intellectual honesty about the research process".
///
/// <para>Per the PTF retraction lesson (memory: <c>project_retraction_lesson_ptf_to_f86</c>):
/// closed-form conjectures from one (c, N) anchor can be trajectory crossings, not
/// asymptotes. What survives retraction is the symmetry, not the number. Encoding the
/// retracted claims here surfaces them in the OM tree so future investigations cannot
/// silently re-introduce them.</para>
/// </summary>
public sealed class RetractedClaim : Claim
{
    public string PreviousFormula { get; }
    public string Refutation { get; }

    public RetractedClaim(string name, string previousFormula, string refutation, string anchor)
        : base(name, Tier.Retracted, anchor)
    {
        PreviousFormula = previousFormula;
        Refutation = refutation;
    }

    public override string DisplayName => $"[RETRACTED] {Name}";
    public override string Summary => $"was: {PreviousFormula} → {Refutation}";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("previous formula", summary: PreviousFormula);
            yield return new InspectableNode("refutation", summary: Refutation);
        }
    }

    /// <summary>The retracted F86 closed forms / mechanisms: the two 2026-05-02 Q_peak
    /// csc(...) conjectures, and the F86a mechanism that placed an exceptional point of the
    /// full block at the toy's Q_EP = 2/g_eff. The block has exceptional points of its own, at other
    /// Q (PROOF_F86A_EP_MECHANISM §The real-axis EP).</summary>
    public static IReadOnlyList<RetractedClaim> Standard { get; } = new[]
    {
        new RetractedClaim(
            "Endpoint csc(π/(N+1))",
            "Q_peak = csc(π/(N+1)) for Endpoint bonds",
            "N=7 coincidence; refuted by extended-N data (N=5..8 sweep diverges from formula)",
            "docs/proofs/PROOF_F86B_OBSTRUCTION.md (Retracted Q_peak conjectures, Endpoint) + memory: project_q_peak_ep_structure"),
        new RetractedClaim(
            "c=3 Interior csc(π/5)",
            "Q_peak → csc(π/5) for c=3 Interior bonds as N → ∞",
            "N=7 coincidence; refuted by extended-N data",
            "docs/proofs/PROOF_F86B_OBSTRUCTION.md (Retracted Q_peak conjectures, c=3 Interior) + memory: project_q_peak_ep_structure"),
        new RetractedClaim(
            "F86a real-axis EP mechanism",
            "the (n,n+1)-coherence-block rate-channel degeneracy at Q_EP=2/g_eff is a defective exceptional point on the real Q axis; Petermann K ~6x FRAGILE_BRIDGE proves a real-axis EP",
            "At Q_EP=2/g_eff the full block has no double eigenvalue at -4γ₀ (at c=2, N=5..8, its nearest eigenvalue is 1.18γ₀ or more away). Its exceptional points lie at other Q: on the real axis at N=4, 5, 7, 9 and 11, beside it at N=6 and 8. The spikes of K stand beside those, and their heights say how near a grid point lies, so neither the 6x nor a peak law follows. Q_EP=2/g_eff and t_peak=1/(4γ₀) stand as statements about the 2x2.",
            "docs/proofs/PROOF_F86A_EP_MECHANISM.md (section The real-axis EP); typed at F86.LocalGlobalEpLink (OpenQuestion)"),
    };
}
