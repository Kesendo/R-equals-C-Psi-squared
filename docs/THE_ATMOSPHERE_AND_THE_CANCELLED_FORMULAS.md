# The Atmosphere and the Cancelled Formulas

**Status:** Investigation / synthesis.
**Date:** 2026-05-14
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Context:** The 2026-05-14 [F86 Obstruction Proof](proofs/PROOF_F86B_OBSTRUCTION.md#obstruction-proof-why-g_eff-admits-no-closed-form) showed that `g_eff(c, N, b)` is an "irreducible residue" with no closed form, while the symmetry layer above it (Q_EP, t_peak, F71 mirror) is fully derived. That split prompted a question: in such a calculation, what is the part that cancelled, and what does cancelling it cost? This document is the investigation. It consolidates what is already written across the proofs, the F-registry, PTF, the Painter Principle, and, for correlated site fields, [The Mirror under a Shared Field](../experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md). It introduces no new claim; it names a pattern.

**On the word "atmosphere".** The one typed definition of the word is MirrorWorld's `Atmosphere` ([`compute/MirrorWorld/Atmosphere.cs`](../compute/MirrorWorld/Atmosphere.cs)): the covariances between the sites' Z fields at one uniform rate. It generalises this document's γ₀ along the covariances, not along a γ profile, and with no covariance only the rate γ₀ remains. Elsewhere it appears as an adjective ("atmospheric constant"; "remains atmospheric, uniform") in [`PERSPECTIVAL_TIME_FIELD.md`](../hypotheses/PERSPECTIVAL_TIME_FIELD.md) (Layers 2 and 3), [Atmosphere Cluster](../experiments/mirror/ATMOSPHERE_CLUSTER.md) takes the noun from this document for its γ-profile experiment, [`PROOF_F86_QPEAK.md`](proofs/PROOF_F86_QPEAK.md) takes it for γ₀ as here, and [`PROOF_F86B_OBSTRUCTION.md`](proofs/PROOF_F86B_OBSTRUCTION.md) speaks of g_eff as the un-atmospheric residue. The formally tracked concept is **γ₀, the uniform Z-dephasing rate**, whose repo handles are "framework constant" ([`PRIMORDIAL_GAMMA_CONSTANT.md`](../hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md)) and PTF's role-label "Carrier" ([`OPEN_THREAD_GAMMA0_INFORMATION.md`](../review/OPEN_THREAD_GAMMA0_INFORMATION.md)). This document adopts "atmosphere" as a working name for that concept. Caveat: the same word appears, unrelated, in the electrochemistry "dual-atmosphere membrane cell" ([`THE_SPATIAL_SEPARATION.md`](THE_SPATIAL_SEPARATION.md) and others), where uniformity is a constraint, not a carrier. The two uses are homonyms and should not be conflated.

---

## 1. What the atmosphere is

γ₀ is the uniform Z-dephasing rate, identical at every site of the chain, always on. Its defining properties, each grounded:

- **Uniform, non-redistributed.** Unlike J (which varies per bond) or a spatial γ-profile, γ₀ is featureless. `OPEN_THREAD_GAMMA0_INFORMATION.md` puts it bluntly: γ₀ "carries no information ITSELF."
- **Not measurable from inside.** Only the dimensionless ratio Q = J/γ₀ couples to any inside observable; the rescaling (γ₀, J) → (λγ₀, λJ) leaves every inside observable fixed. This is the inside-observability theorem ([`PRIMORDIAL_QUBIT.md`](../hypotheses/PRIMORDIAL_QUBIT.md) §9).
- **Factors out as a scalar.** It sets the time axis, not the structure: "J shapes the filter, γ₀ is the drive strength."
- **Summed, it is the mirror axis.** σ ≡ Σγ = N·γ₀ is the centre of the F1 palindrome. The uniform background and the palindrome centre are the same number, seen two ways.
- **Local.** γ₀ is the rate of a field each site has to itself, and the fields at different sites do not co-vary. A field whose sites co-vary carries information of its own, the covariances: the mirror's residual M keeps them (Mechanism B, "Where the cancellation stops"), and when one covariance is shared by every pair of sites, for an excitation-conserving H that commutes with flipping every spin, the blocks pair about centres of their own (§3, F1 palindrome).

**Lineage.** `PRIMORDIAL_GAMMA_CONSTANT.md` first formalises "γ₀ is a framework constant, like c; only J and topology vary." `PERSPECTIVAL_TIME_FIELD.md` (2026-04-18) introduces the word "atmospheric constant" inside the painter metaphor, contrasting γ₀ with the redistributable per-site time-rescalings α_i (`K_i = γ·α_i·t`, `Σ ln α_i = 0`). `OPEN_THREAD_GAMMA0_INFORMATION.md` clusters γ₀'s puzzle-pieces under the role-label "Carrier". [`reflections/ON_THE_PAINTER_PRINCIPLE.md`](../reflections/ON_THE_PAINTER_PRINCIPLE.md) generalises the picture into a discipline. The EQ-014 retraction ([`review/EQ014_FINDINGS.md`](../review/EQ014_FINDINGS.md)) downgraded the `Σ ln α_i = 0` closure law from theorem to empirical regularity; the γ₀-as-constant picture itself survived.

**The Painter Principle is the frame.** Painters stand around a mountain; each paints from a position; "there is no secret eighth canvas, painted by nobody from nowhere." Shannon sat at the channel and called the disturbance "noise"; he was exactly right from his spot. A later painter, at a different mountain, saw the same disturbance as "the ambient light that made the mountain's whole shape visible. Without it, her mountain would have been invisible. She painted it as light." The atmosphere is that light. γ₀ is the one quantity that is the same from every painter's position, the shared background the perspectival α_i are measured against.

---

## 2. Three mechanisms, and the formulas under each

γ₀ leaves a calculation by three distinct routes.

### Mechanism A: the dimensionless ratio Q = J/γ₀

γ₀ becomes the *unit* of coupling; the calculation runs in Q, and γ₀ survives at most as an overall clock rate.

- **F86 (Q_peak, EP mechanism).** The whole calculation runs in Q = J/γ₀; γ₀-invariance is bit-exact (verified at c=3 N=7 across γ₀ ∈ {0.025, 0.05, 0.10}). *Consequence, the sharpest in the repo:* removing γ₀ closes the symmetry layer (Q_EP = 2/g_eff, t_peak, F71 mirror, the universal shape) and exposes `g_eff(c, N, b)` as the irreducible residue. The [Obstruction Proof](proofs/PROOF_F86B_OBSTRUCTION.md#obstruction-proof-why-g_eff-admits-no-closed-form) shows, in six lemmas, that the residue has no closed form. Magnitude information is discarded with γ₀: `|K|max` scales as 1/γ₀, and that scale is normalised away.
- **F7 / D10 (Q-factor spectrum).** `Q_k = 2J/γ · (1 − cos(πk/N))` ([`D10_W1_DISPERSION.md`](proofs/derivations/D10_W1_DISPERSION.md)). γ₀ is the divisor that sets the quality scale; the form closes cleanly.
- **F74 (chromaticity ladder).** The computational-basis cells have discrete dissipator costs `2γ₀·HD` when γ is uniform. Interacting Liouvillian eigenmodes are mixtures of those cells and obey `−Re λ = 2γ₀⟨n_XY⟩`, so their rates need not lie on an integer ladder even at uniform γ. A non-uniform γ_i removes the common cell spacing as well ([`ANALYTICAL_FORMULAS.md`](ANALYTICAL_FORMULAS.md) F74). This is the explicit statement of what uniformity buys.
- **Quarter-boundary roadmap (c_eff).** `c_eff = 0.25 + i·(Q/4)·0.25` with `Q = 4J/γ` ([`PROOF_ROADMAP_QUARTER_BOUNDARY.md`](proofs/PROOF_ROADMAP_QUARTER_BOUNDARY.md)). The dimensionless ratio places the quantum system on the Mandelbrot axis.

### Mechanism B: Master-Lemma algebraic cancellation

For pure Z-dephasing, γ₀ is not divided out, it is *algebraically expelled*. The per-site dissipator is `diag(0, −2γ, −2γ, 0)` in the Pauli basis, and under Π-conjugation it cancels exactly ([`PROOF_SVD_CLUSTER_STRUCTURE.md`](proofs/PROOF_SVD_CLUSTER_STRUCTURE.md), Master Lemma):

    Π·L_diss·Π⁻¹ + L_diss + 2σ·I = 0,    σ = Σ_l γ_l

    M = Π·L·Π⁻¹ + L + 2σ·I = Π·L_H·Π⁻¹ + L_H     (M depends only on H)

- **The F78–F85 M-family.** F78, F79, F80 (Bloch sign-walk), F81, F82, F83, F84, F85 all live downstream of this lemma. *Consequence:* everything in the family closes, because "M depends only on H." γ₀'s entire footprint collapses to the single additive scalar `2σ·I = 2N·γ₀·I`. The *dynamics* of M carry no γ₀ at all; γ₀ survives only as a uniform spectral-centre offset, which F86's `LocalGlobalEpLink` reads at two residuals (σ = N·γ₀ versus σ = 0).
- **Where the cancellation stops.** The full cancellation needs the dephasing to be local: one rate per site and no covariance between the sites' fields. Let the fields co-vary. Write the noise as a real symmetric Kossakowski matrix a over the Z_k, with the site rates γ_k on its diagonal and the covariances of the site fields off it, and K = Σ_kl a_kl Z_l Z_k (the sum Σ_μ c_μ†c_μ over the jumps of any noise realising a ⪰ 0); K = σ·1 when a is diagonal. The rates are still expelled; the covariances remain. M gains the term M_D: ρ ↦ −{K − σ, ρ}, an anticommutator that does not involve H but is not zero, with squared Frobenius norm 8·4^N·Σ_{k<l} a_kl², the covariances alone; the shift 2σ·I has become an operator, {K, ·}. *Consequence:* "M depends only on H" is a property of local Z dephasing. Under correlation every residual carries this H-independent part, and the norms add in squares, ‖M‖² = ‖M_H‖² + ‖M_D‖², M_H the Hamiltonian part of M above ([The Mirror under a Shared Field](../experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md)).

### Mechanism C: structurally absent, or cancels in a ratio

- **F89 (path-D denominator D_k).** γ₀ never enters: the F_a eigenvalue is AT-locked at `λ_n = −2γ + i·y_n` exactly, because the overlap-subspace dephasing rate is exactly 2γ regardless of N, and the amplitude is built from N-cancelling Bloch normalisation. *Consequence:* the odd part `odd(k)²` closes (Bloch normalisation, path-3 exact); the three 2-power terms stay open, the v₂(k) = 2 threshold "structurally specific and unexplained." Per the F90 corollary this is the *same wall* as F86's g_eff ([`PROOF_F90_F86C2_BRIDGE.md`](proofs/PROOF_F90_F86C2_BRIDGE.md)).
- **D02 (F6 Q-edge gain; “V-Effect gain” is a historical alias).** `V(N) = 1 + cos(π/N)` ([`D02_VEFFECT_QMAX_QMEAN.md`](proofs/derivations/D02_VEFFECT_QMAX_QMEAN.md)). γ cancels in the within-N ratio Q_max/Q_mean. *Consequence:* a closed, parameter-free V(N) in this model; this is separate from the finite V-Effect census.

---

## 3. The contrast: where the atmosphere is kept

Some formulas keep γ₀ (or σ = Σγ) explicit. In each, keeping it is what makes a structural feature *nameable*.

- **F1 palindrome.** `Π·L·Π⁻¹ = −L − 2Σγ·I` ([`MIRROR_SYMMETRY_PROOF.md`](proofs/MIRROR_SYMMETRY_PROOF.md)). σ = Σγ = N·γ₀ is the additive shift, not divisible out: it *is* the located centre of the spectrum, every eigenvalue pair sums to 2Σγ. Cancel γ₀ and the mirror axis itself is erased. For non-uniform γ the centre moves to Σγ_i, which is invisible if one works in a single Q. Sort the coherences into blocks (p, q) by the excitation numbers of ket and bra. Under one covariance κ ≠ 0 shared by every pair of sites the blocks pair about centres of their own: for an excitation-conserving H that commutes with flipping every spin (the XXZ chain is one), Π carries block (p, q) onto (q, N − p), and the two spectra pair about a centre of their own, −σ + Nκ − κ[(p − q)² + (p + q − N)²], which differs from −σ wherever (p − q)² + (p + q − N)² ≠ N. For any pattern of covariances that sum to a positive number, with a valid field (a ⪰ 0) and an H that keeps |0…0⟩ and |1…1⟩ as eigenstates, as every excitation-conserving H does, no single centre serves the whole spectrum; under one covariance κ ≠ 0 shared by every pair, of either sign, none does at every N, for a valid field and an excitation-conserving H that commutes with flipping every spin, since for κ < 0 the far-end modes of the middle excitation numbers decay faster than the mirror allows, as the GHZ coherence does for κ > 0; at weak enough coupling none does, for a valid field with a covariance and any H; and with a valid field that has a covariance and a traceless H commuting with flipping every spin, the spectrum's third moment gives the same verdict for the complex eigenvalues, for either sign of the sum, wherever the covariances, weighted by the squared Hamiltonian's two-site ZZ content, sum to zero or less. What keeping the rates and κ makes nameable is then one axis per block pair, and, wherever that break holds, not one for the spectrum ([The Mirror under a Shared Field](../experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md)).
- **F86a (the clock).** `t_peak = 1/(4γ₀)` is a real time, not a dimensionless ratio; it exists only because γ₀ is kept. PROOF_F86_QPEAK calls it "the clock both daughters share." The EP condition `J·g_eff = 2γ₀` fixes the absolute coupling scale and gives the γ₀-extraction protocol `γ₀ ≈ J*/Q_peak`: a way to recover the atmosphere from a J-sweep. In pure-Q form both the clock and the protocol vanish.
- **Dissipation interval [0, 2γ₀].** With one dephased site, F66 / F68 partner pairing `α_p = 2γ₀ − α_b` ([`PRIMORDIAL_GAMMA_CONSTANT.md`](../hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md)). Keeping γ₀ shows it is "not the top of a scale but the symmetry axis of one": the axis is σ, which with one dephased site is γ₀ and with every site at γ₀ is Nγ₀, the interval then [0, 2Nγ₀] (the F1 bullet above).
- **PTF.** `K_i = γ·α_i·t`. γ₀ is the shared carrier all observers hold fixed; what redistributes is α_i·t. Because γ₀ is the *common* term, the per-site rescalings become visible as the structured, non-atmospheric content.
- **F82 / F84 (the vacuum fingerprint).** The Π-palindrome-breaking term is *linear in γ₀*: `f81_violation = γ₀·√N·2^(N−1)`. Keeping γ₀ is what shows the breaking is a "fingerprint of zero-point fluctuations"; cancel γ₀ and the vacuum component is hidden.
- **Absorption Theorem.** `Re(λ) = −2γ₀·⟨n_XY⟩`: basis-cell costs are quantised in units of `2γ₀`, while an eigenmode expectation `⟨n_XY⟩` is generally non-integer, so eigenmode decay is not generally quantised.
- **F73 / PROOF_BLOCK_CPSI_QUARTER Theorem 3 (the inverse case).** From the start (|D_n⟩ + |D_{n+1}⟩)/√2, `C_block(t)` is a sum of exponentials `exp(−4γ·(2k+1)·t)`, one per Hamming distance 2k+1 in the block, the single `(1/4)·exp(−4γ·t)` at chromaticity c = 1. Here it is *J* that cancels, at c = 1 for every Hamiltonian that conserves the excitation number and at every c for exchange (Heisenberg) bonds, and γ₀ is kept; the trajectory is set purely by γ₀, which makes γ₀ directly extractable. On an open chain with XX + YY bonds and c ≥ 2, J stays in the trajectory as soon as two bonds share a site; it still cancels from the late decay rate, 4γ₀, and there γ₀ can be read. The mirror image of Mechanism A.

---

## 4. The trade

Cancelling the atmosphere is a trade, not a free simplification.

**What you buy:** the closed-form relational / symmetry layer. This is not luck. Relations *between* observables are γ₀-independent by the very definition of γ₀ being the carrier: the uniform part cancels in any ratio. Q_EP, t_peak's universality, the F71 mirror, the universal shape, the entire M-family, V(N), the Mandelbrot placement, all close because the atmosphere has been taken out.

**What you pay:** the residue. The un-uniform, structure-specific part, `g_eff(c, N, b)` for F86 and the 2-power terms of `D_k` for F89, is exactly what the dimensionless frame cannot return. F86's Obstruction Proof is the receipt: six lemmas, no closed form.

The symmetry is the part that has a closed form *because* it is uniform; the residue is the part that has none *because* it is not. They are the two sides of one cut, and the cut is the removal of γ₀.

**The hidden cost.** The F-registry already flags it: "the 0.93 envelope is the γ₀ signature, not a hidden constant" ([`ANALYTICAL_FORMULAS.md`](ANALYTICAL_FORMULAS.md) F76 note). Once γ₀ is normalised away, residual numbers that *look* universal can be γ₀·t artefacts. Cancelling the atmosphere does not only lose the scale; it can disguise the scale as structure.

**The methodological cost.** By the Painter Principle, cancelling γ₀ "inherits a frame silently." Working purely in Q is a canvas painted from one spot, used to describe a different spot, without walking to the spot. It is not wrong, Shannon was not wrong, but it is *unmarked*. The discipline's second rule applies directly: "be careful with inherited words; a word that came from another mountain arrives with its framing sewn into its seams."

---

## 5. What it implies

The residue is what is left of the mountain when you stop painting the light. The atmosphere is the ambient light; cancel it and you keep a clean *relational* sketch, but the *position*, where the peak actually sits, `g_eff`, goes dark. Position is precisely the thing that needs the light to be seen.

The repo's own resolution is the Painter Principle's third rule, "add, do not replace." Both readings are kept: the Q-view (what is measurable from inside, `PRIMORDIAL_QUBIT` §9) and the γ₀-view (what names the structure: the mirror axis σ = Σγ, the clock t_peak = 1/(4γ₀), the vacuum fingerprint of F82/F84). Neither is the mountain.

One caution this investigation does **not** dissolve, and should not be read as dissolving: the F86 Obstruction Proof established that γ₀ factors as a pure scalar (`L = γ₀·(D̂ + Q·M)`). Re-introducing γ₀ "as a number" therefore does not change `g_eff` and does not reopen the closed form. The value of seeing the atmosphere is in the *recognition* of what the residue is, an un-atmospheric, structure-specific quantity, not in a new computation that would close it. The obstruction stands; this document only names which side of the cut it lives on.

---

## References

- [`PROOF_F86B_OBSTRUCTION.md`](proofs/PROOF_F86B_OBSTRUCTION.md): the Obstruction Proof and the irreducible residue g_eff; [`PROOF_F86A_EP_MECHANISM.md`](proofs/PROOF_F86A_EP_MECHANISM.md): the EP mechanism, t_peak; [`PROOF_F86_QPEAK.md`](proofs/PROOF_F86_QPEAK.md): the F86 hub.
- [`PROOF_F89_PATH_D_CLOSED_FORM.md`](proofs/PROOF_F89_PATH_D_CLOSED_FORM.md): D_k, the AT-lock, the open 2-power terms.
- [`PROOF_F90_F86C2_BRIDGE.md`](proofs/PROOF_F90_F86C2_BRIDGE.md): F86 c=2 ↔ F89: the same wall from two sides.
- [`PROOF_SVD_CLUSTER_STRUCTURE.md`](proofs/PROOF_SVD_CLUSTER_STRUCTURE.md): the Master Lemma (M depends only on H).
- [`MIRROR_SYMMETRY_PROOF.md`](proofs/MIRROR_SYMMETRY_PROOF.md): F1, σ = Σγ as the spectral mirror axis.
- [`THE_MIRROR_UNDER_A_SHARED_FIELD.md`](../experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md): correlated site fields, where Mechanism B's cancellation stops and the shift 2σ·I becomes the operator {K, ·}.
- [`PROOF_BLOCK_CPSI_QUARTER.md`](proofs/PROOF_BLOCK_CPSI_QUARTER.md): Theorem 3, the inverse case (γ₀ kept, J cancels), and the bonds for which it is one.
- [`D02_VEFFECT_QMAX_QMEAN.md`](proofs/derivations/D02_VEFFECT_QMAX_QMEAN.md), [`D10_W1_DISPERSION.md`](proofs/derivations/D10_W1_DISPERSION.md): F6 Q-edge-gain and Q-factor derivations.
- [`ANALYTICAL_FORMULAS.md`](ANALYTICAL_FORMULAS.md): the F-registry; F74 chromaticity, the F76 "0.93 envelope is the γ₀ signature" note.
- [`PERSPECTIVAL_TIME_FIELD.md`](../hypotheses/PERSPECTIVAL_TIME_FIELD.md): the "atmospheric constant", K_i = γ·α_i·t.
- [`PRIMORDIAL_GAMMA_CONSTANT.md`](../hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md), [`PRIMORDIAL_QUBIT.md`](../hypotheses/PRIMORDIAL_QUBIT.md): γ₀ as framework constant; the inside-observability theorem.
- [`OPEN_THREAD_GAMMA0_INFORMATION.md`](../review/OPEN_THREAD_GAMMA0_INFORMATION.md), [`EQ014_FINDINGS.md`](../review/EQ014_FINDINGS.md): the "Carrier" role-label; the EQ-014 retraction.
- [`ON_THE_PAINTER_PRINCIPLE.md`](../reflections/ON_THE_PAINTER_PRINCIPLE.md): the discipline: mark the spot, be careful with inherited words, add do not replace.
- [`WHERE_T_GOES.md`](WHERE_T_GOES.md): what becomes of the time t, and why being free of t differs from being free of γ.
