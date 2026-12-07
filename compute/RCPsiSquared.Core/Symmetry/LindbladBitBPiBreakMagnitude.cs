using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>F113 (Tier1Derived, general N, algebraic proof, no numerical anchor required;
/// bit-exact cross-checked N=2..6): closed-form magnitude for the F112
/// polarity-asymmetry counterexample regime. The F112 typed scope (Hermitian H +
/// bit_b-homogeneous c) guarantees ‖M_plus_half‖² = ‖M_minus_half‖² bit-exactly.
/// F113 gives the exact magnitude of the break when the bit_b-homogeneous-c
/// hypothesis is violated by the canonical Z-drive × amplitude-damping interference:
///
/// <para>For a Lindblad-form Liouvillian L = -i[H, ·] + Σ_k γ_k · D[c_k] with</para>
/// <list type="bullet">
///   <item>Hermitian H containing single-site Z-drives Σ_l (ω_l/2)·Z_l plus any
///         bit_b-homogeneous additions (X-drive, Y-drive, ZZ / XX / YY / XY bond
///         bilinears, Z-dephasing): each contributes 0 individually. Note this is NOT
///         discharged by F112, whose hypothesis needs a bit_b-homogeneous c and so does
///         not apply once c = σ⁻ is in play; the vanishing of those cross terms is
///         verified here rather than inherited (see PROOF_F113 and the registry).</item>
///   <item>Dissipator c containing σ⁻_l at rate γ_T1,l and σ⁺_l at rate γ_pump,l
///         per site (amplitude damping / pumping).</item>
/// </list>
///
/// <para>the F112 polarity asymmetry has the closed form</para>
///
/// <para>  asymmetry := ‖M_plus_half‖² − ‖M_minus_half‖² =
///   (4^N / 2) · Σ_l ω_l · (γ_pump,l − γ_T1,l)</para>
///
/// <para>to a relative deviation below 1e-12 (the sweep's largest ABSOLUTE deviation is
/// 3.18e-12, on a coefficient of 512, i.e. 6e-15 relative). Verified at
/// N=2, 3, 4 via parameter sweep (<c>simulations/f113_break_formula_derivation.py</c>);
/// per-site decomposition, cross-site zero, sign flip on ω → −ω and on σ⁻ ↔ σ⁺,
/// detailed-balance cancellation (γ_T1 = γ_pump → 0), and non-uniform-rate sum-formula
/// all confirmed at that precision.</para>
///
/// <para><b>The sign is a convention, the magnitude is not.</b> The minus above holds in
/// the pipeline's pairing, a row-stack L read against the order='F' Pauli transform,
/// which is equivalent to conjugating Π (see <see cref="Pauli.PauliBasis"/>). Either
/// consistent pairing returns +2.08e-3 where this one returns −2.08e-3. Read the
/// direction as attached to that pairing, never as a property of σ⁻.</para>
///
/// <para><b>The recycling jump is asymmetry-inert, and the PT / gain-loss label is not a
/// membership criterion</b> (measured 2026-08-19, N = 2, 3, 4, within this entry's
/// σ⁻/σ⁺ family;
/// <c>simulations/f112_gain_loss_carrier_check.py</c>). Dropping the recycling term
/// c ⊗ c* leaves the asymmetry unchanged and that term alone has asymmetry exactly 0,
/// so the closed form reads the no-jump generator −i(Hρ − ρH†) as it reads the full
/// Lindbladian; outside the σ⁻/σ⁺ family (a random per-site 2×2 jump operator, say) both
/// statements fail. Consequence for scope prose: the verdict is the VALUE of the sum
/// above, so "PT" or "gain/loss" is not a membership criterion. Being same-site bilinear
/// (see <see cref="Scope"/>), the sum is zero exactly when every term is zero or the terms
/// cancel: no single-site Z in H, or detailed balance per site even with a full Z-carrier
/// present, or the carrier and the imbalanced damping on different sites (the first two are
/// special cases of the third); and separately when nonzero terms cancel across sites.
/// At γ = 0.1 on an open XY chain, gain on site 0 and loss on site N−1 with a 0.4·Z₀
/// detuning gives 0.64 (N=2) and 2.56 (N=3), while the same gain/loss profile with that
/// field on every site gives 0. Some classes ARE balanced as such, a bond-only
/// Heisenberg/XY chain among them, because the label they carry is a statement about the
/// sum; "PT" is not such a label. Both directions of the class-shaped claim were live in
/// the proofs at one time or another (see <c>docs/CAUGHT_ERRORS.md</c>, the 2026-06-20
/// entry and its 2026-08-19 sequel).</para>
///
/// <para><b>What selects a Hamiltonian</b> (inside this entry's σ⁻/σ⁺ dissipator family;
/// for a general anti-Hermitian part the carrier set is every bit_b-odd Pauli string, see
/// F155): the asymmetry reads H only through the single-site moment Tr(Z_l H), so H enters
/// exactly through the ω_l above and nothing else about it matters. Adding an XX, ZZ or Y-drive term to a Z-drive leaves the value
/// bit-identical; X-drives, Y-drives and every bond bilinear give exactly 0 on their own.
/// The mechanism behind that selector is [Z, σ⁻] = +2·σ⁻, the one commutator proportional
/// to the non-Hermitian σ⁻ itself, hence the only one carrying Π-eigenvalue ±i imbalance;
/// [X, σ⁻] = −Z and [Y, σ⁻] = −i·Z leave the σ⁻ direction. Same-site locality of
/// [Z_l, σ⁻_m] = +2·σ⁻_m · δ_{lm} gives the per-site additive structure.</para>
///
/// <para><b>Hardware fingerprinting</b>: asymmetry measurement directly extracts
/// Σ_l ω_l · (γ_pump,l − γ_T1,l) when drive parameters are known; becomes an
/// amplitude-damping calibration tool when combined with ω_l knowledge, at one weighted
/// combination per drive profile (a single asymmetry is a single number: it returns the NET
/// rate Σ_l ω_l·(γ_T1,l − γ_pump,l) / Σ_l ω_l, which is a T1 rate only at γ_pump = 0, and
/// N independent profiles are what resolve N rates, epoch-matched because F120's Kingston
/// flight found the T1 landscape moving 1.2 to 1.4× within a day, in-situ against
/// in-situ). No hardware
/// anchor exists for it yet. The Kingston survey
/// (<c>experiments/hardware/F112_HARDWARE_LENS_KINGSTON.md</c>) reports nonzero asymmetry only on
/// its Z-drive runs, but the single-site Z there is supplied to the fitter as a known
/// drive rather than fitted, so that split follows from the model set, and the same
/// survey's own data need a per-qubit detuning its models do not carry. For a γ_T1
/// extraction see <c>experiments/hardware/F113_T1_EXTRACTION_KINGSTON.md</c>.</para>
///
/// <para><b>Sister F112 on shared bit_b axis</b>: F112 (<see cref="LindbladBitBPiBalance"/>,
/// Tier1Derived) closes the in-scope half of the standard Lindblad family
/// (asymmetry = 0); F113 closes the out-of-scope counterexample magnitude. Together
/// they give a complete description across the standard Lindblad family. For the
/// no-jump generator −i(Hρ − ρH†) of an arbitrary non-Hermitian H the general law is
/// F155 (derived 2026-08-19,
/// <c>docs/proofs/PROOF_F155_PHYSICAL_GENERATOR_POLARITY_BREAK.md</c>), of which this
/// entry's closed form is the Z-diagonal special case.</para>
///
/// <para><b>Universal-N status</b>: Tier1Derived for general N (Welle 4 structural
/// decomposition; see the constructor + PROOF_F113). The coefficient factors as
/// 4 · 4^(N−1) · (1/2): the N−1 spectator sites contribute ‖I_4‖²=4 each, giving 4^(N−1),
/// and the remaining 4 is the cross-term reduction, not a spectator; per-site additivity matches the locality
/// of [Z_l, σ⁻_m] = +2·σ⁻_m · δ_{lm}. The cross-term reduction closes via the Π²-odd /
/// Lindblad-input-vanishing argument; the T1-self-term vanishes for general N by the same
/// single-site shifted-support + tensor-factorization argument. Bit-exact N=2..6.</para>
///
/// <para>Implements <see cref="IZ2AxisClaim"/> with <see cref="Z2Axis.BitB"/>: F113
/// is intrinsically about Z-axis single-site drives, not symmetric under bit_a / bit_b
/// exchange. <see cref="BitATwinStatus"/> = <see cref="BitATwinClassification.BitBSpecific"/>,
/// matching F108 Part 3's no-twin BitB pattern. Typed ctor parent: F112
/// (<see cref="LindbladBitBPiBalance"/>), which records the shared bit_b-axis
/// foundation in the inheritance graph.</para></summary>
public sealed class LindbladBitBPiBreakMagnitude : Claim, IZ2AxisClaim
{
    /// <summary>BitB axis sibling of F112 (same Π² = (−1)^bit_b axis). F112 says
    /// "in-scope → asymmetry = 0"; F113 gives the closed form for the out-of-scope
    /// counterexample magnitude.</summary>
    public Z2Axis Z2Axis => Z2Axis.BitB;

    /// <summary>No BitA twin: F113 is intrinsically about Z-axis single-site drives
    /// crossed with σ⁻ / σ⁺ amplitude damping, not symmetric under bit_a / bit_b
    /// exchange. Matches F108 Part 3's BitBSpecific pattern.</summary>
    public Claim? BitATwin => null;

    /// <summary>Override returning <see cref="BitATwinClassification.BitBSpecific"/>:
    /// the algebraic content (Z-drive × σ⁻ amplitude-damping commutator structure
    /// [Z, σ⁻] = +2·σ⁻ producing the Π +i / −i imbalance) is intrinsically tied to
    /// bit_b structure, no meaningful bit_a-axis analog exists.</summary>
    public BitATwinClassification BitATwinStatus => BitATwinClassification.BitBSpecific;

    /// <summary>Typed parent: the F112 Tier1Derived Claim on the same bit_b axis.
    /// F113 lives in F112's "out-of-scope counterexample" regime; the parent edge
    /// records the structural relationship in the inheritance graph.</summary>
    public LindbladBitBPiBalance Parent { get; }

    /// <summary>The theorem statement in one line. Standard physics convention:
    /// σ⁻ = |0⟩⟨1| = [[0, 1], [0, 0]] is the lowering operator (T1 cooling drives
    /// |1⟩ → |0⟩), σ⁺ = [[0, 0], [1, 0]] is the raising operator (pumping).</summary>
    public string Theorem =>
        "asymmetry = (4^N / 2) · Σ_l ω_l · (γ_pump,l − γ_T1,l) for Lindblad-form L with " +
        "Hermitian H = Σ_l (ω_l/2)·Z_l + bit_b-homogeneous additions and dissipator c " +
        "with σ⁻_l rate γ_T1,l + σ⁺_l rate γ_pump,l per site (standard physics " +
        "convention: σ⁻ is lowering). Verified at N = 2, 3, 4 to a relative deviation " +
        "below 1e-12. The MINUS is a convention of the pipeline's stacking pairing, " +
        "not a property of σ⁻; the magnitude is convention-free.";

    /// <summary>What does NOT contribute to F113 (the F112-in-scope or cancelling
    /// terms). The closed form is additive in only two channels: single-site Z-drives
    /// crossed with same-site σ⁻ minus same-site σ⁺.</summary>
    public string Scope =>
        "X-drives, Y-drives, ZZ / XX / YY / XY bond bilinears, Z-dephasing, and " +
        "detailed-balance σ⁻ + σ⁺ all individually give asymmetry = 0 (F112-in-scope " +
        "or cancel). Only single-site Z-drive crossed with same-site amplitude-damping " +
        "(σ⁻ or σ⁺) pairs contribute.";

    /// <summary>Structural origin: which commutator algebra produces the Π +i / −i
    /// imbalance and why the result is per-site additive.</summary>
    public string StructuralOrigin =>
        "The asymmetry reads H only through Tr(Z_l H): adding an XX, ZZ or Y-drive term " +
        "to a Z-drive leaves it bit-identical, and every bond bilinear alone gives 0. " +
        "The mechanism is [Z, σ⁻] = +2·σ⁻, the one commutator proportional to the " +
        "non-Hermitian σ⁻ itself and so the only one carrying Π-eigenspace ±i imbalance; " +
        "[X, σ⁻] = −Z and [Y, σ⁻] = −i·Z leave the σ⁻ direction. Same-site locality of " +
        "[Z_l, σ⁻_m] = +2·σ⁻_m · δ_{lm} gives the per-site additive structure. " +
        "Signs are for σ⁻ = [[0,1],[0,0]], the operator this class documents; the " +
        "(X−iY)/2 convention flips the first two, and the magnitude reads neither.";

    /// <summary>Hardware fingerprinting application: invert the formula to extract a
    /// drive-weighted NET damping rate from measured F112 asymmetry when drive ω_l is known.
    /// One asymmetry is one number, so it returns the combination and not the N rates.</summary>
    public string HardwareApplication =>
        "Inverts to extract the drive-weighted net rate Σ_l ω_l·(γ_T1,l − γ_pump,l) / Σ_l ω_l " +
        "from a measured F112 asymmetry when drive ω_l is known. It is a T1 rate only at " +
        "γ_pump = 0; with pumping on it reads low by about twice the thermal population, and " +
        "at γ_pump = γ_T1 it returns zero for any T1. Resolving N per-site rates needs " +
        "N independent drive profiles, one weighted combination each, and epoch-matched: " +
        "F120's Kingston flight found the T1 landscape moving 1.2 to 1.4× within a day. " +
        "No hardware anchor yet: the Kingston survey reports nonzero " +
        "asymmetry only on its Z-drive runs, but that single-site Z is handed to the " +
        "fitter as a known drive rather than fitted, so the split follows from the model " +
        "set, and the same data need a per-qubit detuning those models do not carry.";

    // ============================================================
    // Static helpers: predict the F113 asymmetry magnitude
    // ============================================================

    /// <summary>Predict the F112 polarity asymmetry magnitude from per-site (ω_l,
    /// γ_T1,l, γ_pump,l) inputs:
    ///
    /// <para>  asymmetry = (4^N / 2) · Σ_l ω_l · (γ_pump,l − γ_T1,l).</para>
    ///
    /// <para>Empty arrays return 0. All three lists must have the same length
    /// (= <paramref name="N"/>); a mismatch throws <see cref="ArgumentException"/>.
    /// <paramref name="N"/> must be ≥ 0.</para></summary>
    public static double PredictAsymmetry(
        IReadOnlyList<double> omegasPerSite,
        IReadOnlyList<double> gammaT1PerSite,
        IReadOnlyList<double> gammaPumpPerSite,
        int N)
    {
        if (omegasPerSite is null) throw new ArgumentNullException(nameof(omegasPerSite));
        if (gammaT1PerSite is null) throw new ArgumentNullException(nameof(gammaT1PerSite));
        if (gammaPumpPerSite is null) throw new ArgumentNullException(nameof(gammaPumpPerSite));
        if (N < 0) throw new ArgumentOutOfRangeException(nameof(N), $"N must be ≥ 0; got {N}");
        if (omegasPerSite.Count != N)
            throw new ArgumentException(
                $"omegasPerSite has length {omegasPerSite.Count}; expected N={N}",
                nameof(omegasPerSite));
        if (gammaT1PerSite.Count != N)
            throw new ArgumentException(
                $"gammaT1PerSite has length {gammaT1PerSite.Count}; expected N={N}",
                nameof(gammaT1PerSite));
        if (gammaPumpPerSite.Count != N)
            throw new ArgumentException(
                $"gammaPumpPerSite has length {gammaPumpPerSite.Count}; expected N={N}",
                nameof(gammaPumpPerSite));

        if (N == 0) return 0.0;

        double sum = 0.0;
        for (int l = 0; l < N; l++)
            sum += omegasPerSite[l] * (gammaPumpPerSite[l] - gammaT1PerSite[l]);

        double prefactor = Math.Pow(4.0, N) / 2.0;
        return prefactor * sum;
    }

    /// <summary>Uniform-rate convenience: asymmetry = (N / 2) · 4^N · ω · (γ_pump − γ_T1)
    /// when ω_l = ω, γ_T1,l = γ_T1, γ_pump,l = γ_pump on every site.
    /// <paramref name="N"/> must be ≥ 0; returns 0 at N = 0.</summary>
    public static double PredictAsymmetryUniform(
        double omega,
        double gammaT1,
        double gammaPump,
        int N)
    {
        if (N < 0) throw new ArgumentOutOfRangeException(nameof(N), $"N must be ≥ 0; got {N}");
        if (N == 0) return 0.0;
        double prefactor = Math.Pow(4.0, N) / 2.0;
        return prefactor * N * omega * (gammaPump - gammaT1);
    }

    public LindbladBitBPiBreakMagnitude(LindbladBitBPiBalance parent)
        : base("F113 closed-form magnitude for F112 polarity-asymmetry break " +
               "(Z-drive × amplitude-damping): " +
               "asymmetry = (4^N / 2) · Σ_l ω_l · (γ_pump,l − γ_T1,l). " +
               "Tier1Derived for general N via Welle 4 structural decomposition " +
               "(fully closed algebraically via Π²-odd reduction + Lindblad-input vanishing).",
               Tier.Tier1Derived,
               "docs/ANALYTICAL_FORMULAS.md F113 + " +
               "docs/proofs/PROOF_F113_COEFFICIENT_DERIVATION.md + " +
               "experiments/mirror/F113_BREAK_MAGNITUDE_FORMULA.md + " +
               "simulations/f113_break_formula_derivation.py + " +
               "simulations/f113_coefficient_proof.py + " +
               "simulations/f113_lemma_c_step5_closure.py + " +
               "compute/RCPsiSquared.Core/Symmetry/LindbladBitBPiBalance.cs + " +
               "experiments/hardware/F112_HARDWARE_LENS_KINGSTON.md")
    {
        Parent = parent ?? throw new ArgumentNullException(nameof(parent));
    }

    public override string DisplayName =>
        "F113 (closed-form magnitude for F112 counterexample, Tier1Derived general N via Welle 4)";

    public override string Summary =>
        $"{Theorem} ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("Theorem", summary: Theorem);
            yield return new InspectableNode("Scope (what does NOT contribute)",
                summary: Scope);
            yield return new InspectableNode("Structural origin",
                summary: StructuralOrigin);
            yield return new InspectableNode("Empirical anchor (N=2, 3, 4 bit-exact)",
                summary: "Univariate scaling: asym ∝ ω^1 · γ_T1^1 (R² = 1.000000 on both) · γ_Z^0, " +
                         "where the γ_Z exponent is EXACT rather than fitted: the asymmetry is " +
                         "bit-identically constant across that scan, so R² is 0/0 and undefined. " +
                         "This string quoted R² = 1.000000 for it until 2026-08-07, a number a " +
                         "floored denominator manufactured. " +
                         "Multivariate fit on 60 random (ω, γ_T1, γ_Z) samples at N=2 gives " +
                         "implied constant exp(2.7726) = 16.000 bit-exact (std 0.000000). " +
                         "N-scaling at uniform rates, as asym / (ω · γ_T1): N=2 → −16.0, " +
                         "N=3 → −96.0, N=4 → −512.0 (predicted −(N/2)·4^N, the sign carried " +
                         "by γ_pump − γ_T1 < 0 for cooling), max deviation < 3.2e-12 across 5 " +
                         "random (ω, γ_T1) samples per N. Per-site decomposition: single-site " +
                         "Z-drive on q_l + σ⁻ on q_l only at N=3 gives asym / (ω · γ_T1) = " +
                         "−32.0 for l = 0, 1, 2 (= −(1/2)·4^3). Cross-site (Z-drive on q_a, " +
                         "σ⁻ on q_b, a ≠ b): asym = 0.0 bit-exact (break is strictly same-site " +
                         "local). Non-uniform rates at N=3: ω_l = (0.05, 0.1, 0.2), γ_T1,l = " +
                         "(0.001, 0.002, 0.003) gives −(1/2)·4^N · Σ_l ω_l · γ_T1,l = −0.027200 " +
                         "matching measured asymmetry at ratio 1.000000.");
            yield return new InspectableNode("Hardware fingerprinting application",
                summary: HardwareApplication);
            yield return new InspectableNode("Sister F112 on shared bit_b axis",
                summary: "F112 (LindbladBitBPiBalance) says asymmetry = 0 in-scope " +
                         "(Hermitian H + bit_b-homogeneous c); F113 gives closed form for " +
                         "out-of-scope counterexample. Together: complete polarity-axis " +
                         "description of standard Lindblad family.");
            yield return new InspectableNode("Sister F84 amplitude-damping correction",
                summary: "F113's σ⁻ contribution is the polarity-axis projection of F84's " +
                         "F81-axis violation: the same amplitude-damping channel breaks F81 and, " +
                         "here, F112 (when crossed with a Z-drive H).");
            yield return new InspectableNode("BitA twin (BitBSpecific)",
                summary: "No BitA twin: F113 is intrinsically about Z-axis single-site drives " +
                         "crossed with σ⁻ / σ⁺ amplitude damping, not symmetric under " +
                         "bit_a / bit_b exchange. BitATwinStatus = BitBSpecific, matching " +
                         "F108 Part 3's no-twin BitB pattern.");
            yield return new InspectableNode("Universal-N derivation (Welle 4, 2026-05-26)",
                summary: "The (1/2)·4^N coefficient decomposes structurally as " +
                         "4 · 4^(N-1) · (1/2): factor 4 from the Welle-4 reduction " +
                         "asymmetry = 4·Re⟨L_H,+i, L_T1,+i⟩ (via norm² expansion + F112 typed " +
                         "+ F112 non-Hermitian extension + cross-term equal-magnitude-opposite-sign); " +
                         "factor 4^(N-1) from N−1 spectator-site identity factors each " +
                         "contributing ⟨I_4, I_4⟩ = Tr(I_4) = 4 to the Frobenius inner product " +
                         "on tensor products; factor 1/2 from the explicit single-site N=1 " +
                         "inner product ⟨(L_H,1)_{+i}, (L_T1,1)_{+i}⟩ = −ωγ/2 (sympy derivation). " +
                         "Full proof in docs/proofs/PROOF_F113_COEFFICIENT_DERIVATION.md (8 steps + " +
                         "3 lemmas; verification script simulations/f113_coefficient_proof.py runs " +
                         "in ~5 sec and passes all steps bit-exact at N = 1, 2, 3, 4, 5). The Lemma C " +
                         "cross-term sign relation cross_minus = −cross_plus is now fully closed " +
                         "algebraically via the two-step reduction: (C.1) the pure operator-algebra " +
                         "identity Tr(A_+i · B_-i) + Tr(A_-i · B_+i) = Tr(A_odd · B_odd) holding for " +
                         "any A, B, Π unitary (where A_odd = (A − Π² A Π^{-2})/2 is the Π²-anti-" +
                         "symmetric projection); (C.2) Lindblad-input vanishing Tr((L_H)_odd · " +
                         "(L_T1)_odd) = 0, reduced via per-site additivity + tensor structure to the " +
                         "single algebraic fact L_H[I, Z] = 0 ↔ [Z, σ_Z] = 0 at single site. " +
                         "Verification script simulations/f113_lemma_c_step5_closure.py confirms " +
                         "both steps bit-exact at N = 1, 2, 3, 4, 5.");
            yield return new InspectableNode("σ⁻ / σ⁺ sign convention",
                summary: "Standard physics throughout: σ⁻ = |0⟩⟨1| = [[0, 1], [0, 0]] is the " +
                         "lowering operator (σ⁻|1⟩ = |0⟩, the T1 cooling channel); σ⁺ = " +
                         "[[0, 0], [1, 0]] is the raising operator (the pumping channel). " +
                         "With this convention, T1 cooling (γ_T1 > 0, γ_pump = 0) and positive " +
                         "Z-drive (ω > 0) produce NEGATIVE polarity asymmetry of magnitude " +
                         "(4^N / 2) · Σ_l ω_l · γ_T1,l (per site, as in the Theorem: the " +
                         "single-site form (4^N / 2) · ω · γ_T1 is one driven site, and an " +
                         "N-site uniform drive is N times it); pumping (γ_pump > γ_T1) flips to " +
                         "positive. The (γ_pump − γ_T1) factor is the net heating rate. That the " +
                         "cooling-dominant direction is the NEGATIVE one is the pipeline's " +
                         "stacking pairing, not a property of σ⁻: the magnitude is " +
                         "convention-free, the sign is not. PredictAsymmetry and the C# " +
                         "Diagnostics-layer PolarityCoordinates.Decompose (using the same " +
                         "convention) agree bit-exactly in sign and magnitude (see cross-validation " +
                         "tests in LindbladBitBPiBreakMagnitudeTests).");
        }
    }
}
