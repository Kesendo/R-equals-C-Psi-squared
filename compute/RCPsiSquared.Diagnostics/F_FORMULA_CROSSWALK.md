# F-Formula Crosswalk: `RCPsiSquared.Diagnostics` ↔ `docs/ANALYTICAL_FORMULAS.md` + `docs/proofs/`

Each Diagnostics module is a **verkettung** (composition) of `RCPsiSquared.Core` primitives
into a specific F-anchored reading. This map points each C# class to its F-formula in
[`docs/ANALYTICAL_FORMULAS.md`](../../docs/ANALYTICAL_FORMULAS.md), its proof document in
[`docs/proofs/`](../../docs/proofs/), and any hardware-confirmation entry in
[`Core.Confirmations.ConfirmationsRegistry`](../RCPsiSquared.Core/Confirmations/ConfirmationsRegistry.cs).

For Core-side F-formulas (Pauli, Lindblad, Symmetry, etc.) see
[`RCPsiSquared.Core/F_FORMULA_CROSSWALK.md`](../RCPsiSquared.Core/F_FORMULA_CROSSWALK.md).

---

## F49 / F85 — Frobenius scaling

| C# | F-formula | Proof | Confirmation |
|----|-----------|-------|--------------|
| `F49.FrobeniusScaling.PredictNormSquared` | F49 closed-form ‖M‖²_F = c_H · F(N, G) | OPERATOR_RIGIDITY_ACROSS_CUSP.md | — |
| `F49.FrobeniusScaling.PredictNormSquaredFromTerms` | F85's Π²-class weights, for two-letter terms | [`PROOF_F85_KBODY_GENERALIZATION.md`](../../docs/proofs/PROOF_F85_KBODY_GENERALIZATION.md) | — |

## F87 — Pauli-pair trichotomy

| C# | F-formula | Proof | Confirmation |
|----|-----------|-------|--------------|
| `F87.PauliPairTrichotomy.Classify` | F87 truly/soft/hard classifier (the F1 residual decides truly, the pairing of the computed eigenvalues soft against hard) | docs/ANALYTICAL_FORMULAS.md F87 entry | `palindrome_trichotomy` (Marrakesh 2026-04-26; the predictions for one Hamiltonian per class, not the classifier) |
| `F87.DissipatorResonanceLaw` | for Klein-homogeneous pairs, F87-hardness ∈ Klein cell matching dephase-letter Klein index (Z→(0,1), X→(1,0), Y→(1,1)), the other three cells coloured at every body count (PROOF_F110 §2); SU(2)-symmetric; Mother (0,0) hard-free | hypotheses/THE_POLARITY_LAYER.md §The dissipator letter selects its cell + simulations/klein_dissipator_resonance.py | — (witness table N=4 k=3 full enumeration) |
| `F87.KleinCellHardnessWitness` | one cell of the 4×3 hardness table (DephaseLetter, KleinIndex, HardCount, TotalCount) | same | — |
| `F87.DissipatorAxisSelectsPolarityClaim` | Typed bridge: `Pi2KnowledgeBase.PolarityLayerOrigin` ↔ `F87KnowledgeBase.DissipatorResonance`. Names "dissipator letter = polarity-axis selector"; SU(2)-rotation-equivalent; unifies Brecher-from-outside (transverse field) and Hardness-from-inside (F87) as two readings of one polarity | hypotheses/THE_POLARITY_LAYER.md §The dissipator letter selects its cell | — (synthesised 2026-05-05, no new witness numbers) |

(Pre-2026-05-03 this lived under `F77/` as an informal label; the formal F77 in the registry is unrelated, namely Multi-drop MM(0) saturation. F87 was filed retrospectively when the typed `F87KnowledgeBase` cleanup surfaced the naming collision.)

## F80 — Bloch sign-walk

| C# | F-formula | Proof | Confirmation |
|----|-----------|-------|--------------|
| `F80.BlochSignWalk.PredictMSpectrumImaginaryParts` | Spec(M) = ±2i · Spec(H_non-truly) for Π²-odd 2-body bonds on any graph, sharing one Step-5 sign | [`PROOF_F80_BLOCH_SIGNWALK.md`](../../docs/proofs/PROOF_F80_BLOCH_SIGNWALK.md) | — |

## F81 — Π-decomposition (Tier 1)

| C# | F-formula | Proof | Confirmation |
|----|-----------|-------|--------------|
| `F81.PiDecomposition.Decompose` | Tier-1: M_anti = L_{H_odd}, ‖M‖² = ‖M_sym‖² + ‖M_anti‖² | [`PROOF_F81_PI_CONJUGATION_OF_M.md`](../../docs/proofs/PROOF_F81_PI_CONJUGATION_OF_M.md) | `f83_pi2_class_signature_marrakesh` (April 30; Trotter + γ_Z predictions for four Hamiltonians, M not measured) |

## F82 — T1 dissipator correction

| C# | F-formula | Proof | Confirmation |
|----|-----------|-------|--------------|
| `F82.T1DissipatorPrediction.PredictViolation` | ‖D_{T1, odd}‖_F = √(Σγ²)·2^(N−1) | [`PROOF_F82_T1_DISSIPATOR_CORRECTION.md`](../../docs/proofs/PROOF_F82_T1_DISSIPATOR_CORRECTION.md) | none (the `palindrome_trichotomy` fit gives γ_T1 ≈ 0, which leaves nothing to test) |
| `F82.T1DissipatorPrediction.EstimateRmsT1FromViolation` | inverse: γ_T1, RMS = f81_violation / (√N · 2^(N−1)) | same | — |

## F83 — Π-decomposition prediction (anti-fraction)

| C# | F-formula | Proof | Confirmation |
|----|-----------|-------|--------------|
| `F83.PiDecompositionPrediction.Predict` | F81/F85 ‖M‖²/‖M_anti‖²/‖M_sym‖² closed forms | [`PROOF_F83_PI_DECOMPOSITION_RATIO.md`](../../docs/proofs/PROOF_F83_PI_DECOMPOSITION_RATIO.md) + [`PROOF_F85_KBODY_GENERALIZATION.md`](../../docs/proofs/PROOF_F85_KBODY_GENERALIZATION.md) | `f83_pi2_class_signature_marrakesh` (its four Hamiltonians, not the anti-fraction) |
| `F83.PiDecompositionPrediction.AntiFraction` | anti-fraction = 1/(2 + 4·r) | same | — |

## F84 — Amplitude damping (thermal)

| C# | F-formula | Proof | Confirmation |
|----|-----------|-------|--------------|
| `F84.AmplitudeDampingPrediction.PredictViolation` | ‖D_{AmplDamp, odd}‖_F = √(Σ(γ_↓ − γ_↑)²)·2^(N−1) | [`PROOF_F84_AMPLITUDE_DAMPING.md`](../../docs/proofs/PROOF_F84_AMPLITUDE_DAMPING.md) | — |
| `F84.AmplitudeDampingPrediction.EstimateRmsNetCoolingFromViolation` | inverse: |Δγ|_RMS from violation | same | — |

## DZero — d=0 substrate (kernel of L)

| C# | F-formula | Proof | Confirmation |
|----|-----------|-------|--------------|
| `DZero.StationaryModes.Compute` | F4 sector projectors as kernel modes (N+1 dim) | docs/ANALYTICAL_FORMULAS.md F4 | — |
| `DZero.DZeroDecomposition.Decompose` | ρ = ρ_d0 + ρ_d2 via kernel projector; F4 + THE_POLARITY_LAYER.md | F4 derivation | — |
| `DZero.SectorPopulations.FromDensityMatrix` | p_n = Tr(P_n · ρ); Hamming-weight binning | F4 sector projectors | `d_zero_sector_trichotomy_marrakesh` (May 1) |

## Polarity — +0/0/−0 axis reading

| C# | F-formula | Proof | Confirmation |
|----|-----------|-------|--------------|
| `Polarity.PolarityDiagnostic.FromDensityMatrix` | per-site Bloch ⟨X⟩,⟨Y⟩,⟨Z⟩ — no specific F-formula | [`hypotheses/THE_POLARITY_LAYER.md`](../../hypotheses/THE_POLARITY_LAYER.md), [`hypotheses/PRIMORDIAL_QUBIT.md`](../../hypotheses/PRIMORDIAL_QUBIT.md) §9 | — |

## Ptf — Perspectival Time Field

| C# | Source | Hypothesis | Confirmation |
|----|--------|------------|--------------|
| `Ptf.PerturbationMatrixElements.Compute` | first-order PT ⟨W_s|V_L|M_{s'}⟩ matrix elements | [`hypotheses/PERSPECTIVAL_TIME_FIELD.md`](../../hypotheses/PERSPECTIVAL_TIME_FIELD.md) (Tier 2 after EQ-014) | — |
| `Ptf.PerturbationMatrixElements.EigenvectorShift` | δM_s = Σ_{s'≠s} [⟨W_{s'}|V_L|M_s⟩ / (λ_s − λ_{s'})] · M_{s'} | same | — |
| `Ptf.StationaryManifold.Count` / `.Forecast` | closure guardian: PTF closure holds iff all N+1 stationary projectors survive (frame-independent count, Edge 5 of the 2026-06-10 fresh-eyes chain; `simulations/ptf_carrier_seam_retrodiction.py`) | [`experiments/mirror/PTF_PALINDROME_BREAKING_PERTURBATIONS.md`](../../experiments/mirror/PTF_PALINDROME_BREAKING_PERTURBATIONS.md) "Edge 5 result", [`reflections/ON_HOW_THE_CARRIER_SHOWS_ITSELF.md`](../../reflections/ON_HOW_THE_CARRIER_SHOWS_ITSELF.md) "Seen again" | — |

---

## How to read a Diagnostics file without guessing

1. Open the C# file (e.g. `F87/PauliPairTrichotomy.cs`).
2. The class XML doc explicitly names the F-formula (e.g. "F87") and links to:
   - `docs/ANALYTICAL_FORMULAS.md` (the formula entry)
   - The proof in `docs/proofs/` if one exists
   - The Core primitive(s) it composes (`PauliHamiltonian`, `PalindromeResidual`, etc.)
   - A `ConfirmationsRegistry` entry name if hardware-confirmed
3. This crosswalk is an index; not every Diagnostics class has a row.
4. Tests under `RCPsiSquared.Diagnostics.Tests/` carry the same F-anchor in xUnit `[Fact]` names
   (e.g. `XXplusYY_IsTruly_UnderZDephasing`).

## When to add a new entry

If you create a new diagnostic that:
- Implements an F-formula → add a row above with the F-entry + proof pointer.
- Composes Core machinery without a new F-formula → add a row noting the source docs and
  the Core primitives it chains.
- Is hardware-confirmed → cross-reference the `ConfirmationsRegistry` entry name.
