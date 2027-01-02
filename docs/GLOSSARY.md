# Glossary: Every Term in This Repository, Explained

<!-- CROSSING-CURRENT -->

<!-- Keywords: R=CPsi2 glossary notation definitions, CΨ purity coherence
product, Pi operator palindromic conjugation, Liouvillian superoperator
Lindblad, XY-weight incoherenton number grading, K-invariance crossing
time gamma product, fold catastrophe bifurcation, Baumgratz l1 coherence
normalization, R=CPsi2 glossary -->

**Status:** Living document (Reference)
**Date:** 2026-03-30
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)

**V-Effect census.** A finite classifier, not a gain formula. Its primary N=3
sample contains 36 unordered distinct two-term Pauli pairs and reports **14/36**
hard breaks (with the full split 14 hard / 19 soft / 3 truly). The historical
frequency comparison uses **four-decimal** bins and reads **11/4**; a separate
coarser **three-decimal** side table reads **8/4**. Zero is one of the counted
values each time.

**F6 Q-edge gain `V(N)`.** The within-one-N ratio
`Q_max/Q_mean = 1 + cos(pi/N)`. “V-Effect gain” is a qualified historical alias
for F6, not another name for the census and not a mechanism that creates modes.

---

## How to use this glossary

This glossary serves two audiences at once. Every entry has a precise
technical definition (for physicists) and a plain-language explanation
(for everyone else). If you already know quantum mechanics, the first
line of each entry is all you need. If you do not, read the full entry.

If you encounter a term anywhere in the repository and it is not
explained where you find it, it should be here. If it is not here
either, that is a bug; please open an issue.

---

## Core notation

The symbol `CΨ` has two implemented quantum conventions and one algebraic role.
They must be named at the point of use. The active C# owners
`DensityMatrixTools.ComputeCPsi` and `Symphony.Cpsi` use purity; the pairwise
lens experiments use Wootters concurrence. The recurrence accepts the chosen
scalar product as its parameter but does not make the two diagnostics equal.

| Context | C | Ψ | Product |
|---------|---|---|---------|
| **Framework / F25 / hardware quarter** | purity `Tr(ρ²)` | normalized l1-coherence | `CΨ_pur` |
| **Pairwise CΨ lens experiments** | Wootters concurrence | normalized l1-coherence of the reduced pair | `CΨ_conc` |
| **Fixed-point recurrence** | scalar factor | scalar offset | parameter `c = CΨ` in `u²−u+c=0` |
| **R, the namesake** | the C of the context in use | the Ψ of the context in use | `R = CΨ²`, the first step of the recurrence `R = C(Ψ+R)²` from `R = 0`; its fixed points are `R* = u*²/C` with `u = C(Ψ+R)` solving `u²−u+CΨ=0`, real for `CΨ ≤ ¼` |

The subscripts `_pur` and `_conc` are disambiguating labels used here; legacy
files often print both simply as `CΨ`. The original philosophical expansion
of the letters is retired. See [The CΨ Lens](THE_CPSI_LENS.md).

**In plain language:**

- **Purity** and **concurrence** are different inputs. Purity measures mixedness of
  a density matrix; concurrence is a two-qubit entanglement monotone. Neither may
  be substituted for the other when copying a crossing time or closed form.
- **Ψ (coherence)** is the normalized l1 sum of off-diagonal density-matrix
  entries in the stated basis, so it is basis-dependent.
- **CΨ = ¼** is the discriminant-zero parameter of `u²−u+CΨ=0`.
  A physical trajectory may cross, recross, or miss that level. The F25 Bell⁺
  hardware trajectory uses `CΨ_pur`; pair-lens studies using concurrence report
  `CΨ_conc`. Their different crossing doses are listed in the `0.036/γ` row.
- **R = CΨ²** is the product that gives the project its name. Feed CΨ into the
  recurrence R ↦ C(Ψ+R)², starting from nothing (R = 0): the first step is
  R = CΨ². Iterated further, it settles to a resting value only while
  CΨ ≤ ¼; above the quarter the fixed points turn complex and the iteration
  runs away.

---

## Derived quantities

| Symbol | Definition |
|--------|------------|
| **θ** | arctan(sqrt(4c - 1)) for the real recurrence parameter `c=CΨ>1/4`. Angular distance of the recurrence's complex fixed-point pair from the 1/4 discriminant boundary; it does not make either real-valued CΨ diagnostic complex. |
| **τ** | γ * t. Normalized decoherence time. |
| **t_cross** | Time at which CΨ crosses 1/4. |
| **δ** | Tr(ρ^2) - Tr(ρ_predicted^2). Purity residual from a simple noise model. |

**In plain language:**

- **θ (theta)** is a compass for the recurrence's fixed roots: θ is zero at `c=¼` and opens as the real parameter c rises above it. It is the ±angle the two fixed points swing out to once they go complex, and the same square-root form appears past the discriminant zero of a monic real quadratic z² − 2bz + c with b > 0, ¼ being the case b = ½ ([F95](proofs/PROOF_F95_ANGLE_AT_QUADRATIC_ZERO.md); for b < 0 the roots lie in the other half-plane and the angle is measured from π instead). A related quantity has been read on hardware, though not θ: the argument of the phase-bearing extension `CΨ_com`, moved on ibm_kingston by an injected Z rotation, which arrives against the chip's own detuning (`f95_angle_steering_kingston_may2026`).
- **τ (tau)** is time measured in units of decoherence. If noise is strong (high γ), one second of real time corresponds to many units of τ. This lets us compare systems with different noise levels on the same scale.
- **t_cross** is the moment CΨ crosses ¼: the crossing time of a smooth curve, and the quantity hardware actually measures. Q52 is a qualitative crossing record, not a precision match: measured t* = 114.7 μs, t*/T₂* = 1.036, 9.1% above the generalized prediction 0.950 on the same T₂* = 110.7 μs. See [Cockpit Universality](../experiments/dynamics/COCKPIT_UNIVERSALITY.md). On q80, the deviation was 1.9% once the prediction used a same-day Ramsey T2\*, where the locked prediction against a six-day-old T2\* had been off by 61.5% ([IBM Run 3](../experiments/hardware/IBM_RUN3_PALINDROME.md)). Both read C as purity, and which C is meant moves the crossing time: see the 0.036/γ row below.
- **δ (delta)** measures how much the actual system deviates from a simple noise prediction. If δ is large, something interesting is happening that simple noise models cannot explain.

---

## Palindromic symmetry (proven March 14, 2026)

The palindromic symmetry is the central discovery of this project, found
here independently; the spectral statement is also a consequence of Prosen's
PT symmetry of Lindbladians (2012), and the explicit operator Π appears, as its
inverse, in Sá, Ribeiro and Prosen (2023) ([literature review](LITERATURE_REVIEW.md#pt-symmetric-liouvillians-prosen-2012)).
For the full proof, see [Mirror Symmetry Proof](proofs/MIRROR_SYMMETRY_PROOF.md).
For what it means in plain language, see [What We Found](WHAT_WE_FOUND.md).

| Symbol / Term | Definition |
|---------------|------------|
| **Π** | Conjugation operator. Per-site action: I→X, X→I, Y→iZ, Z→iY. Within its Hamiltonian/channel scope it satisfies `Π·L·Π⁻¹ = −L−2Σγ·I` and transports the full complex eigenvalue `λ` to `−λ−2Σγ`, including generalized eigenspaces and multiplicity. This is one member of the P1 family. A second family P4 (I↔Y, X↔Z) supports additional terms (XZ, ZX). Within these two families, XY/YX terms require non-uniform (alternating) operators. See [Mirror Symmetry Proof](proofs/MIRROR_SYMMETRY_PROOF.md), [Non-Heisenberg Palindrome](../experiments/mirror/NON_HEISENBERG_PALINDROME.md). |
| **θ (transpose mirror, D)** | The transpose, ρ → ρᵀ, read as a mirror of operator space (distinct from the compass angle θ above). On the Pauli basis it is the diagonal sign diag((−1)^(n_Y)): the antiautomorphism of the Pauli algebra, whose character is y_par = n_Y mod 2, the one single-letter parity no unitary conjugation can read. This is F114's D, and one of the two factors of Π: Π = R·D. See [Π Factors as R·D](proofs/PROOF_PI_FACTORS_AS_R_TIMES_D.md). |
| **Mirror group D₄** | The group generated by the ket reflection R (ρ → ρ·X^⊗N) and the transpose mirror D: eight mirrors that close exactly into the dihedral group of the square (F118). Π = R·D is its 90° rotation; Π, Π_Y, the charge conjugation 𝓕 and F114's D are elements, while other named mirrors lie outside it (for example P4 and the other uniform palindromizers of §5 of the proof, and the golden router); the windowed-converse spine's involutions {I, 𝓕, R, 𝓕R} are the Klein four-group V₄ inside it. See [Π Factors as R·D](proofs/PROOF_PI_FACTORS_AS_R_TIMES_D.md). **Glyph note:** the F71 bond-mirror family (F100/F101) reuses the letters R and D for different objects, the *spatial* chain-mirror R (site i↔N−1−i) and the bond-deviation function D(b) := c₁(b)−c₁(N−2−b), not these operator-space generators. |
| **Diagonal and anti-diagonal** | The two lines of a square S × S of cells with a swap t (row ↔ column) and a label involution c ≠ id ("the opposite"): the diagonal is Fix(t), the anti-diagonal Fix(t∘(c × c)). With the two-sided flip c × c these are four moves; with the one-sided flip 1 × c, eight (D₄). Which of them act on the physics (carry the generator, or the named object, to itself up to sign and shift) differs by square. Eight: the cells \|a⟩⟨b\| of ρ (c = bit flip; D = transpose, R = ρ·X^⊗N; diagonal = populations, anti-diagonal = b = ā), the blocks (p, q) (anti-diagonal p + q = N), the seed-rung Gram's mode square. Four known: the frozen divisor's single-excitation cells (c = the chain reflection; anti-diagonal = τQ's fixed cells; the two moves that pay there, τQ and the half-turn, keep the lines and fail only on the populations, the divisor's tax) and a mirrored pair of rates at fixed mean (F71 and R₉₀, a Klein group; the anti-diagonal is the R₉₀ locus). On the cell square {1, 𝓕, D, 𝓕D} keep each cell's set of disagreeing sites and so the dephasing, while {R, 𝓕R, Π_Z, Π_Y} complement it, exchange the two lines and turn the dephasing into −L_D − 2Σγ (the Hamiltonian follows a different split: for XXZ-type chains D flips it and R keeps it). On the block grid the lines are the zeros of the charges p − q and p + q − N (the fold lattice's §6), which the first half re-signs and the second half exchanges up to sign. Under Z-dephasing at a positive rate on every site, the palindrome's two ends ([F158](proofs/PROOF_PALINDROME_TWO_END_COUNT.md)) sit on the two lines: the kernel lives on the diagonal, and the XOR modes (every mode with Re λ = −2Σγ, F158's far end ker(L + 2Σγ) among them) on the anti-diagonal. Per site of dimension d the off-diagonal is d − 1 wrapped parallels; at d = 2 it is the single anti-diagonal, the qubit's case in [the qubit necessity](QUBIT_NECESSITY.md). Other senses of the word: the dephasing diagonal Q and its X and Y siblings (diagonal *operators*), the F91/F63 **diagonal blocks**, the F87 **diagonal cell**; D and 𝓕D are both this square's diagonal mirrors and diagonal sign matrices on Pauli strings. See [The One Square](THE_ONE_SQUARE.md), told in plain words in [On the One Square](../reflections/ON_THE_ONE_SQUARE.md); [On the One Diagonal](../reflections/ON_THE_ONE_DIAGONAL.md). |
| **Letter cube** | A Pauli string's point (k_Z, k_X, k_Y), k_P the number of its letters that anticommute with P, so (n_X + n_Y, n_Y + n_Z, n_X + n_Z). The four letters sit on the even tetrahedron of the unit cube (I = 000, X = 101, Y = 110, Z = 011); the strings fill the even lattice points of the tetrahedron with vertices I^N, X^N, Y^N, Z^N, and w = (k_Z + k_X + k_Y)/2 is the number of non-identity letters. The three coordinates are the three dephasing heights: along P at the same rate on every site a string decays at 2γ_P·k_P, and k_Z is the XY-weight n_XY (a mode's light content is its average). The Hamiltonian moves strings between points: a two-site term with two non-identity letters changes w by exactly one, an XX, YY or ZZ bond steps ±2 along one of the two axes other than its own, a one-site field keeps w. The populations {I, Z}^N and the strings of X and Y letters are two opposite edges. The polarity cube below is this cube read mod 2, plus the transpose's y_par = n_Y mod 2, n_Y = (k_Z + k_X − k_Y)/2. Inside a disagreement pattern the cube reads letters and the block grid charges: the strings and the cells of one pattern are two bases of one space, joined by a Walsh transform, and the quarter-turn about Z, S = diag(1, i) on every site, multiplies the cell \|a⟩⟨b\| by i^(p−q), p = popcount a, q = popcount b. On the doubled site of the frozen-band proof (ket and bra as two fermion species, [Fermions](#fermions-jordan-wigner-majoranas-the-spectator-ladder)) the strings are the x frame and the cells the z frame of its two local su(2), η and spin. Framework: `fw.cube_coords`, `fw.cube_coords_table`, `fw.cube_rate`, `fw.cube_rate_per_site`, `fw.cube_step`, `fw.commutator_coefficient`, `fw.cube_moves`, `fw.cube_edges`, `fw.cube_centroid`; MirrorWorld: `LetterCube`, and the instrument `Sextant`. See [The One Square](THE_ONE_SQUARE.md) §7, §8, §10. Every move on the cube is asked two questions, whether it commutes with L (a copy) and whether it is the one-sided action of an element that keeps H and anticommutes with every jump, for Hermitian jumps that square to 1 (a reflection, F158's far end); the table of moves is [The One Square](THE_ONE_SQUARE.md) §9. On a substrate the Z height of a coherence \|i⟩⟨j\| is MirrorWorld's disagreement count with a physical name: on [the proton wire](water/PROTON_WIRE_CROSSING.md#the-cube-on-the-wire) the number of hydrogen bonds in which two proton configurations disagree, on [the selected carbon ring](carbon/BENZENE_THREE_DEPHASE_LETTERS.md#the-cube-on-the-ring-which-letter-the-pairing-can-see) the number of π sites whose selected occupation differs; the neural translation has no letters and no cube. |
| **Polarity cube** | The Z₂³ grading (bit_a, bit_b, y_par) of Pauli strings on which the F87 refinement family (F102-F111) lives. Its three axes are the characters of two conjugations and the transpose: bit_a = conjugation by Z^⊗N, bit_b = conjugation by X^⊗N, y_par = the transpose θ (F118). The y_par axis is the antiautomorphism dimension, invisible to every unitary conjugation. |
| **Antilinear triangle** | The three involutions transpose θ, entrywise conjugation conj, and adjoint † (with † = θ∘conj): a Klein four-group graded by linearity ℓ and multiplicativity m, whose product character is the transport sign μ∘L_H∘μ = ℓm·L_{μ(H)} (F119). Five proofs share this engine (F114, the reversal kill, F112 Lemmas A+B, F113 Lemma C, the K₁/K_b mirrors). In the Pauli basis θ = D and † = the antilinear unit 𝒦, so ⟨R, D, 𝒦⟩ ≅ D₄ × Z₂ is the antilinear double of the mirror group. See [The Antilinear Triangle](proofs/PROOF_ANTILINEAR_TRIANGLE.md). |
| **Polarity content ‖M_anti‖²** | The size of the part of the F81 residual M that the Π-polarity split can see at all: ‖M_anti‖² = ‖M₊₁⁄₂‖² + ‖M₋₁⁄₂‖², the sum of M's two Π-conjugation ±i halves. Identically M_anti = (M − Π·M·Π⁻¹)/2, so it vanishes exactly when L carries no Π²-odd content. It is the denominator of the **relative asymmetry** rel = \|‖M₊‖² − ‖M₋‖²\| / ‖M_anti‖², the whole of what that difference is a difference of, which makes rel a contrast ratio in [0, 1]. Not to be confused with ‖M‖², a strictly larger and differently-scaled quantity: on the 2-body bilinear family under Z-dephasing, F83's anti-fraction gives ‖M‖²/‖M_anti‖² = 2 + 4r exactly, where r = ‖H_even_nontruly‖²_F / ‖H_odd‖²_F (measured 2, 6, 10 at r = 0, 1, 2 for N = 2, 3, 4; r = ∞, i.e. H with no Π²-odd part, is the degenerate case where ‖M_anti‖² = 0 while ‖M‖² stays large). Dividing by ‖M‖² was retired repo-wide on 2026-08-06, because it saturates wherever M vanishes and is the wrong scale even where it does not. Where the polarity content is zero the ratio has no numerator either and the configuration carries **no reading**, balanced or broken; the exact structural companions are `HasNoPi2OddPart` (C#) and, for the c side alone, bit_b-homogeneity. See [F112](proofs/PROOF_F112_LINDBLAD_BIT_B_PI_BALANCE.md), [F81](proofs/PROOF_F81_PI_CONJUGATION_OF_M.md), [Polarity Coordinates](../reflections/POLARITY_COORDINATES.md). |
| **Polarity asymmetry** | The single number the whole polarity layer reads: asymmetry = ‖M₊₁⁄₂‖² − ‖M₋₁⁄₂‖², the **signed** difference of the two Π-conjugation ±i halves of the F81 residual M. Its ABSOLUTE VALUE is the numerator of the relative asymmetry defined in the row above, which is why that ratio lands in [0, 1] while this number carries a sign. It is what [F112](proofs/PROOF_F112_LINDBLAD_BIT_B_PI_BALANCE.md) proves is exactly zero for a full Lindblad-form L with Hermitian H and bit_b-homogeneous collapse operators (and, in [its non-Hermitian extension](proofs/PROOF_F112_NONHERMITIAN_UNIVERSAL_N.md), for a widened H with that same hypothesis on the collapse operators unchanged), what [F113](proofs/PROOF_F113_COEFFICIENT_DERIVATION.md) gives in closed form for a Z-drive against amplitude damping, and what [F155](proofs/PROOF_F155_PHYSICAL_GENERATOR_POLARITY_BREAK.md) gives in closed form for the physical generator. Three things about it are convention-free and one is not: the MAGNITUDE, the zero-versus-nonzero verdict, and the ratio of signs between any two contributing Pauli strings are properties of the physics; the overall SIGN is fixed jointly by the stacking pairing (row-stack L against an order='F' transform, documented on `PauliBasis`) and the phase convention of Π, so a number is quoted in a pairing or it is not quoted. The VALUE is additionally not basis-invariant: it moves under a per-site Hadamard, so it is a reading of the physics PAIRED WITH a palindrome convention rather than of the physics alone. Live: `inspect --root f155`. |
| **The commutator, and the physical (no-jump) generator** | Two different superoperators, and confusing them is recorded in [CAUGHT_ERRORS](CAUGHT_ERRORS.md) as one entry with a sequel, 2026-06-20 and 2026-08-19. The **commutator** is ρ ↦ −i[H, ·], the closed-system generator; [F112's non-Hermitian extension](proofs/PROOF_F112_NONHERMITIAN_UNIVERSAL_N.md) is about a widened H there, while [F112's own balance theorem](proofs/PROOF_F112_LINDBLAD_BIT_B_PI_BALANCE.md) is about a full Lindblad-form L. The **physical or no-jump generator** is ρ ↦ −i(Hρ − ρH†) with H = A + iB non-Hermitian: the un-normalised conditional generator of post-selected dynamics, the operator PT and gain-loss models are usually written with, obtained from a Lindbladian by dropping the recycling term. It is not trace-preserving, and it is not the **full Lindbladian**, which adds Σ_k c_k ρ c_k† back. The three CAN carry three different polarity readings, and where they agree that is a measured fact rather than a definition: for Hermitian H the first two are the same operator, and the recycling term is measured asymmetry-inert on the σ⁻/σ⁺ family (N = 2, 3, 4) and not outside it. What never decides is a LABEL on the system (PT-symmetric, gain-loss, balanced-loss): the verdict is the value of F155's sum. Typed as `NoJumpGenerator` (`compute/RCPsiSquared.Core/Lindblad/`). |
| **Σγ (total noise, total illumination)** | Sum of all individual dephasing rates: Σγ = γ₁ + γ₂ + ... + γ_N. The palindromic axis sits at -Σγ; the paired-eigenvalue form and its scope are in the Palindromic pairing row below. What Σγ fixes on its own is the trace of L, -Σγ·4^N (F91 in [the formula registry](ANALYTICAL_FORMULAS.md); that file carries no heading anchors, search for "F91."). What it does not fix is the ASSIGNMENT, the profile γ_l across the sites. F91 gives the assignment's reach on its own object: the F71-refined diagonal-block matrix elements depend only on the indexed pair-sums S_l = γ_l + γ_{N−1−l}, never on the individual γ_l, so within-pair redistribution leaves those blocks alone while a different assignment of pair-sums to indices does not (two N=6 profiles sharing Σγ and the multiset {1.1, 0.8, 0.8} have diagonal-block spectra differing by 8.69). That is a statement about blocks and not about rates: F91 adds that the breaking reaches the full-L spectrum and the physical rates do move. In transport the assignment is a large effect: on the N=5 mediator chain at fixed Σγ = 0.13 the best and worst arrangements differ by 51% in end-pair mutual information, with concentration at the chain centre the cheapest seat ([Gamma Control](../experiments/gamma/GAMMA_CONTROL.md)). **Σγ and the assignment are two levers and neither ranks the other:** within one shape less Σγ is monotonically better, at fixed Σγ the arrangement is worth up to 51%, and the two CROSS, since the whole of 0.25 on the centre beats a uniform 0.13. So a comparison whose arms differ in both confounds them and can be attributed to neither; match Σγ by construction, or quote both arms' Σγ beside the result ([CAUGHT_ERRORS](CAUGHT_ERRORS.md), 2026-08-23 entry, which records both this confound and the mirror error the first repair made). In the light register Σγ is the total illumination and the assignment is the pattern of γ_l. The Concentrator rows below name the chain EDGE as the seat: that is a different design problem, and [Resonant Return](../experiments/gamma/RESONANT_RETURN.md) records the two as non-mixable rules, edge for total network bandwidth and centre for point-to-point throughput, with no compromise profile. |
| **Light and lens ({X,Y} against {I,Z})** | **Proven:** for a Hermitian H with Z-dephasing and one Pauli string per jump operator, the dissipator sorts every Pauli letter into two classes, the **lens** {I, Z}, passed at no cost, and the **light** {X, Y}, billed 2γ per factor. Theorem 1, at uniform rate γ per site: Re(λ) = -2γ⟨n_XY⟩, the mode's light content. Theorem 2, for site-dependent rates: Re(λ) = -2 Σ_l γ_l·light_l(v), where light_l(v) is the eigenmode's own exposure at site l and not a rate anyone chooses; the chosen quantity is γ_l. Other jump letters keep the form and change the count, and under depolarizing the split collapses to identity against everything (Re(λ) = -4γ⟨n_nonI⟩), which is a different grading from the one Π pairs, so the Palindromic pairing row's depolarizing caveat is not in tension with this. Π swaps light and lens, hence ⟨n_XY⟩_fast + ⟨n_XY⟩_slow = N. Eigenmodes carrying no light are immortal; the ladder's top rungs (2Nγ, and F3's 2(N−1)γ as the highest ordinary band edge) belong to the number-conserving XY/Heisenberg family above Q\*_gap(N), not to a generic Hermitian H, where no mode need reach 2Nγ at all. An {I, Z} string that H rotates into the light is not an eigenmode and does decay, so the light content is read off an eigenvector after diagonalising rather than off a string. **Interpreted (Tier 4, and the proof marks it so):** γ is illumination and {I, Z} is the lens; the chain is not looked at, it stands in light, and γ sits at the sending end rather than at an eye. See [Gamma is Light](../hypotheses/GAMMA_IS_LIGHT.md) for that reading and its fences. On 2026-08-08 γ-as-a-gaze was recomputed to γ-as-sending, with the typed rename following on 08-09 ([The Label Map](quantum/THE_LABEL_MAP.md), which draws the fence: where a watcher is the subject of a reading, a defined graph role, or a real qubit, the word stays; where γ or the dissipator is made the agent, it goes). The graph-role Watcher, the hardware Watcher factor and the Observer qubits further down are on the staying side. **Glyph note:** "lens" also names the CΨ lens ([The CΨ Lens](THE_CPSI_LENS.md), and the CΨ row above) and the slow-mode lens survey in `RCPsiSquared.Compute`; this one is the {I, Z} half of the letter split. "Light" has a second use: [The One Square](THE_ONE_SQUARE.md) calls the dephasing itself a light along its letter, any of the three; under Z its lit letters {X, Y} are this row's light and its dark letters {I, Z} this row's lens. A third use is on [The outside, written down](proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md): there a light is one single qubit that comes by, and γ is what an endless row of them adds up to. See [The Absorption Theorem](proofs/PROOF_ABSORPTION_THEOREM.md). |
| **Palindromic pairing** | The **full complex** eigenvalue multiset is closed under the linear map `λ ↦ −λ−2Σγ`, including multiplicity, within the Hamiltonian/channel family admitting the F1 palindromizer. Equivalently `μ=λ+Σγ` maps to `−μ`. Complex-conjugate closure is separate; composing it with F1 gives `λ ↦ −conj(λ)−2Σγ`, fixed on the line `Re λ=−Σγ`, while linear F1 has only the point `λ=−Σγ` fixed. Proven for Heisenberg/XY/Ising/XXZ with local single-axis dephasing on arbitrary graphs. DM uses a different alternating map and is covered on bipartite interaction graphs, whatever their edge orientation. Depolarizing noise is a breaking control. The direct spectral census reaches N=8. |
| **Pauli weight** | Number of non-identity Pauli operators in a Pauli string. E.g., XYI has weight 2. The mirror-relevant count is the XY-weight, the number of X or Y letters only (ZZI has XY-weight 0): Π maps XY-weight k to N-k (complementarity); the total non-identity weight is NOT flipped (see [Mirror Symmetry Proof](proofs/MIRROR_SYMMETRY_PROOF.md), Step 1). "XY-weight" as in Haga et al. (2023). |
| **Incoherenton** | Term from Haga et al. (2023). The incoherenton number of a Liouvillian eigenmode is our XY-weight; they classify modes into bands by it. They do not have Π or the pairing between bands (see [Literature Review](LITERATURE_REVIEW.md)). |
| **Colouring** | A Pauli string F that anticommutes with every dephasing jump and commutes with H: one letter per site, its colour, lit by every jump of that site and accepted by every term of H. It lies in F158's far kernel, decays at exactly 2σ, and carries the palindrome ([the palindrome as a colouring](../experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md), where F138's clauses are its one-colour solutions). Off the letters a site's colours are a circle, the directions perpendicular to its axis ([F169](proofs/PROOF_HEISENBERG_COLOURS_OFF_THE_LETTERS.md)); a product of such directions, one per site, is no Pauli string and plays the same part. Under Z dephasing on every site a colouring is X^⊗N·Z^φ with φ a balanced signing, and with one string per flip set, on the plane and where one exists, φ can be taken as a binomial pattern of bounded degree, Pascal's triangle mod 2 ([F173](proofs/PROOF_SIGNED_MASK_BALANCE_TORUS_AND_PATCH.md)). Two colourings of one row differ by a string that commutes with H and with every jump, so the colourings are one of them times those strings. Not `PalindromeSoftCertifier`'s `LinearSiteColoring`, a string that anticommutes with H. |

**In plain language:**

- **Π (Pi)** is the explicit operator that proves F1 within its stated Hamiltonian and channel scope. It transports the whole complex spectral value `λ`, not merely a decay rate. It does not by itself supply complex conjugation, stability, or a spatial wave.
- **θ (the transpose mirror)** is the humblest mirror in the inventory: flip a matrix across its diagonal. Of the three Pauli letters only Y changes sign under this flip, so the transpose is the one mirror that can count Y's; no rotation can. It turns out to be the hidden half of Π.
- **Mirror group D₄** is the group generated by the two mirrors Π is made of: eight mirrors that close exactly into the eight symmetries of a square. It is not every mirror the project has named; other palindromizers for the same dephasing, P4 among them, lie outside it. Π itself, the door the project walked through first, has two hinges: Π = R·D, a reflection times the transpose, and each factor carries one half of the palindrome (the reflection moves the noise and the shift, the transpose flips the Hamiltonian).
- **Diagonal and anti-diagonal** are the two lines a square of this project draws for itself: where row equals column, and where the column is the row's opposite. The populations and the fully disagreeing cells, the palindromic and the anti-palindromic rate profiles, the frozen divisor's two kinds of cell: each pair is these two lines on a different square. Of the mirrors that act on the density matrix, half keep each line where it is and leave the dephasing alone; the other half swap the two lines, and that swap is what the palindrome pays for. On a qubit everything off the diagonal is one line, the anti-diagonal, which is what lets the palindrome pair what the light leaves alone with what it touches, one to one.
- **Polarity cube** is the three-axis coordinate system the classifier reads on every interaction term. Two of its axes come from ordinary rotations; the third, y_par, only the transpose can see. That is why the third axis always felt different: it is the mirror-image dimension, not a rotation dimension.
- **Polarity content** is the answer to "how much is there to be asymmetric about?" The polarity reading compares two halves of one quantity, and the honest way to report their difference is as a fraction of their sum, never as a fraction of some larger quantity they both sit inside. When the sum is zero there is nothing to compare and the reading is empty, which is a third answer alongside balanced and broken. For years the ratio was taken against that larger quantity instead, which made empty readings look balanced.
- **Polarity asymmetry** is the number the polarity layer exists to report: how far the two halves are from each other. Its size and its being zero or not are facts about the system; its plus-or-minus sign is a bookkeeping choice, fixed once and then held. And the number itself is read in a chosen frame: turn the system while holding the mirror still and the reading changes, which is why an asymmetry is always quoted together with the mirror convention it was read against, never on its own. Turning the mirror *with* the system is a different move and changes nothing, which is the Klein transport, not this.
- **The commutator and the physical generator** are two different things a formula can mean by "the system's evolution", and the difference has cost this project a proof's worth of scope, in an error it made once and then repeated while repairing. One is the closed system turning. The other is the system that is also leaking, watched only on the runs where nothing was seen to leak. A third is the honest open system, leaks and all. They can give three different answers; sometimes two of them coincide, and where they do, that is something we measured rather than something the words guarantee. What is never a guarantee is a label on the system, however respectable: only the arithmetic decides.
- **Σγ (total noise)** is the sum of the local Z-dephasing coefficients. In an F1-compatible generator it fixes the affine shift of the mirror. Changing its distribution across sites can still change the spectrum and transport, so profile comparisons hold the total fixed when they intend to isolate placement. Outside F1's scope, a spectral mean does not supply a palindrome.
- **Light and lens** are the two kinds of letter a Pauli string can carry: the dephasing is blind to one kind and charges for the other. A mode lives as long as its share of the charged kind allows, and the palindrome is the statement that a fast mode and its partner divide the letters between them. One care is needed with strings: the rule is about the system's own modes, and an all-lens string that the coupling turns into the light is not one of them. Calling γ itself "the light" is this project's reading of that algebra rather than a consequence of it, and the proof says so in its own words.
- **Palindromic pairing** means that an allowed generator carries every complex eigenvalue to its affine negative. The N=2 through N=8 computation checks that scoped statement; it does not promote every open-system spectrum to a palindrome. Keeping only real parts throws away the frequency condition F1 also imposes.
- **Pauli weight** counts how many qubits in a Pauli string are "active" (not identity). For the mirror, the count that matters is narrower: how many sites carry X or Y, the letters the light prices. The palindrome maps strings with k such sites to strings with N-k of them, a complementarity between "mostly quiet" and "mostly lit"; a string of Z's counts as fully quiet for the mirror even though its qubits are active.
- **Incoherenton** is a term from the published literature (Haga et al., 2023): its number is our XY-weight, found independently. Π and the pairing between bands are not in their work.
- **A colouring** is a choice of one letter per site that the light sees completely and the Hamiltonian leaves alone: with every site lit along Z it sits at the far wall, where ket and bra disagree on every site, and in any case it stays a mode, decaying at exactly the far rate. One is enough to make the spectrum a palindrome. The product of two is something the dynamics conserves.

---

## The light content, and what "dark" names

A mode's **light content** ⟨n_XY⟩ is the mean number of {X, Y} letters it carries, a
number in [0, N]. The **Light and lens** row above defines it; this section only names it
and says which words may stand for it.

**The quantity and the ratio are two things, joined by a hypothesis.** At a UNIFORM rate
γ, Theorem 1 of [the Absorption Theorem](proofs/PROOF_ABSORPTION_THEOREM.md) gives
Re(λ) = −2γ·⟨n_XY⟩, so there the ratio −Re λ/(2γ) reads the light content off the
spectrum. Under a per-site profile Theorem 2 applies instead, Re(λ) = −2 Σ_l γ_l·light_l(v),
the quotient by any single 2γ is not a light count, and it is not bounded by N. The proof
says so about exactly this elision: a restatement that drops the word "uniform" is not a
shorthand for Theorem 1, it is a different claim.

**More light, shorter life.** ⟨n_XY⟩ is what the dephasing charges for, so a mode carrying
more of it is gone sooner, and a mode carrying none is immortal.

**Do not name that quantity a darkness.** It measures the light, so under that noun the
immortal mode is the one with "darkness 0", while the repo's own comparative reads the axis
the other way: "the darkest `[H,A]=0` commutant coherence" is a MINIMUM of ⟨n_XY⟩
(`StructuralCeilingWitness.CommutantDarkest`, the smallest nonzero eigenvalue of N_XY on the
ad_H kernel), which is the longest-lived end. A reader meeting both in one file cannot tell
which end is meant. "Above" and "below the floor" need the same care: some sites read them
in Re units, where below means a larger ⟨n_XY⟩, and others in ⟨n_XY⟩ units, where it means a
smaller one.

**"Dark" is a spent word, and this section does not own all of it.** These senses are all
live and they are not one object:

| Sense | Where |
|---|---|
| a MODE carrying little light, the long-lived end | "the darkest `[H,A]=0` commutant coherence"; the third of the eleven axes listed in [the neural palindrome note](neural/ALGEBRAIC_PALINDROME_NEURAL.md) |
| the F135/F136 **record class**, an exact zero in the record laws below | the sense [The Seat That Cuts](../experiments/seats/THE_SEAT_THAT_CUTS.md) calls "the glossary's sense" |
| the **lens** letters {I, Z} themselves, against the light {X, Y} | `CrossoverMirrorSqrtNinetyClaim.cs` (`Dark = { 0, 2 }`), `chain_gap_sector_diagnostic.py` |
| a site with γ_l = 0, a seat with no light on it | fenced at its own door in [The Motion and the Missing Phase](../experiments/seats/THE_MOTION_AND_THE_MISSING_PHASE.md), together with two of the others |

The list is not a census, and the comparative is not uniform either:
[Naked vs Chain](../experiments/dynamics/NAKED_VS_CHAIN_BENCHMARK.md) calls the bonding mode's
palindromic partner the "dark twin" although it carries the COMPLEMENTARY, larger light
content and decays nearly as fast as a naked qubit. Name the end you mean rather than
trusting the word.

**Glyph note.** `Symphony.LightContent(ρ)` computes this same number on a STATE,
Σ popcount(i⊕j)·|ρ_ij|² / Σ |ρ_ij|². It is ⟨n_XY⟩ for any operator, not only for an
eigenmode, because the Pauli strings of XY-weight k span exactly the matrix units with
popcount(i⊕j) = k ([the chromaticity proof](proofs/PROOF_CHROMATICITY.md)'s Lemma 2; [The One Square](THE_ONE_SQUARE.md)
§10 reads it as a change between two bases). What does not carry over is the RATE: a state on a trajectory is a
superposition of modes, so its light content obeys no Absorption-Theorem identity.

**In plain language:** one number says how much of a mode stands in the light, and the more
of it there is the sooner the mode is gone. Dark is the far end of that number, where the
watching finds almost nothing to read and the mode lasts. The word is borrowed by several
other things in this repo, so it is worth checking which one is meant.

---

## XOR space (discovered March 16, 2026)

XOR space names the endpoint eigenspace at `Re λ=−2Σγ` in the scoped
XY/Heisenberg family below. It is spanned by X^⊗N·P_k (P_k the popcount-k
projector), which are left and right eigenvectors at once whenever
[H, X^⊗N] = 0 and [H, Σ_l Z_l] = 0, so the space reduces L and how much of a
state lies in it is an orthogonal projection, invariant.

| Term | Definition |
|------|------------|
| **XOR modes** | The eigenmodes at Re λ = -2Σγ, the maximum decay rate. There are N+1 of them on the XY/Heisenberg chain with every bond non-zero and every site dephased, γ_l > 0 (a zero bond raises the count to Π_c(\|c\|+1); a zero γ on one seat leaves N+1 at N = 3, 4, while γ on the N = 3 middle seat alone gives 12 on XY and 10 on Heisenberg; a longitudinal field keeps it only if uniform); Z-dephasing alone does not fix the count, nor does number conservation (XY plus a non-uniform longitudinal field keeps [H, ΣZ] = 0 and leaves 2 at N = 3, 4), see the -2Σγ row in the constants table. Under F1 they occupy one endpoint of the pairing and match the zero-rate kernel at the other endpoint; this is generally an `(N+1)`-dimensional partner subspace, not a unique steady state. They are purely off-diagonal (coherences). |
| **XOR fraction** | The share of a state's non-stationary part (the state minus its projection onto span{P_k}, the stationary part) that lies in XOR space, by orthogonal projection; invariant because XOR space reduces L. GHZ: 100% at every N, its coherence decaying at exactly 2Σγ. W (N≥3): 0%. \|+⟩^⊗N: 1/(2^N − 1). |
| **Mixed XY Pauli weight** | Fraction of Pauli decomposition terms containing both X and Y operators simultaneously (e.g., XYI, YXZ). Its `r = 0.976` correlation with XOR fraction (N≥3) is retired: it was read from right-eigenvector coordinates, among the structured states behind it only GHZ has nonzero mixed-XY weight, so one point carries the correlation, and no state set with real spread in mixed-XY weight was ever run. |
| **Palindromic modes** | For an F1-compatible generator, all generalized eigenspaces participate in the linear spectral transport, including the zero-rate and XOR endpoints. The palindrome alone does not classify a mode as robust, oscillatory, or physically wave-like. |
| **Spectral filter** | Historical label for decompositions by decay rate or Pauli content. F1 supplies a spectral pairing, not a universal state filter; any fragile/robust classification requires a specified preparation, observable, time window and projection rule. |

**In plain language:**

- **XOR modes** sit at one decay endpoint in the specified chain family, and because their left and right eigenvectors coincide, the dynamics never mixes them with anything else.
- **XOR fraction** tells you how much of a state sits on that fastest endpoint. GHZ puts all of its coherence there and loses it as fast as physically possible; W (N≥3) puts nothing there.
- **Spectral filter** is historical shorthand. F1 pairs generalized eigenspaces but does not automatically divide every state into one fragile and one robust component. Outside XOR space, right-eigenvector coefficient squares of a non-normal generator are not state weights.

---

## Quantum state transfer (verified March 14, 2026)

Quantum state transfer (QST) is the problem of moving quantum
information from one place to another through a noisy network.

| Term | Definition |
|------|------------|
| **QST** | Quantum State Transfer. Moving a quantum state from Alice (A) to Bob (B) through a mediator (S). |
| **F_avg** | Average fidelity of the transferred state, averaged over all pure input states, with Bob's qubit taken as it comes. At γ = 0.05 and with every waiting qubit in \|0⟩, F_avg = 0.886 for the three-qubit star with 2:1 coupling and 0.888 for a four-qubit star with a weak third leaf; with equal bonds and a waiting singlet the three-qubit star reaches 0.958, and the two-qubit direct link 0.969. |
| **Holevo capacity** | Maximum classical information transmittable per channel use, one use at a time. Our star channel: at least 0.534 bits, from one choice of input states. |
| **2:1 coupling** | The best ratio of the two bonds on the three-qubit star at γ = 0.05 with both waiting qubits in \|0⟩ and the weaker bond at 1: one bond twice as strong as the other, and it does not matter which. It leads equal bonds of 1 by 0.034, or by 0.010 once the angle the state arrives with is turned back. With a waiting singlet equal bonds are better, and better than this ([Optimal QST Encoding](../experiments/dynamics/OPTIMAL_QST_ENCODING.md)). |
| **Echo** | Entanglement oscillation in the SA/SB readouts. The tested large-J periods are near π/(4J), and peak C_SB = 0.598 at N=3. The peak decreases over N=3–5; no large-N law or single-mode envelope attribution is established. |

**In plain language:**

- **QST** is the quantum version of "telephone": Alice wants to send Bob a quantum message through a shared intermediary. The question is how accurately the message arrives.
- **F_avg (fidelity)** measures transmission quality. 1.0 means perfect; 0.5 means no better than guessing. Measuring the state and sending the outcome gives 2/3 at best. The four-qubit star's result (0.888) means that the arriving state, compared with the one sent and averaged over all of them, passes the test "is it this one?" 89 times in a hundred.
- **2:1 coupling** is a surprising finding: when the two others simply wait in the plain state and the weaker of the two connections to the intermediary is given, the best transmission at γ = 0.05 happens with the other, Alice's or Bob's, *twice as strong*. Your intuition says equal connections should work best. They do once the intermediary and Bob start out as a singlet, one of the ways two qubits can be entangled with each other.
- **Echo** is the "heartbeat" of the quantum connection: entanglement oscillates back and forth between the qubits, getting weaker with each cycle.

---

## Concentrator formula (discovered March 24, 2026)

For the full discovery story, see
[Resonant Return](../experiments/gamma/RESONANT_RETURN.md).

| Term | Definition |
|------|------------|
| **Concentrator** (formerly "sacrifice zone") | A specified edge-heavy Z-dephasing profile tested for peak created Sum-MI under a fixed total-noise budget. It is not a profile-independent optimum and does not imply that the edge carries no relevant information. |
| **Concentrator formula** | `gamma_edge = N*gamma_base − (N−1)*epsilon`, `gamma_other = epsilon`. This parameterizes the edge-heavy profile; its advantage belongs to the stated chain, start \|+⟩⊗N, objective, and epsilon-floor comparison. |
| **V-shape profile** | Hand-designed dephasing profile with edges higher than center (e.g., [0.070, 0.060, 0.050, 0.060, 0.070]). Baseline for comparison. |
| **ENAQT** | Environment-Assisted Quantum Transport: the literature on transport that dephasing assists, entered here through Plenio & Huelga (2008). What it does with dephasing rates, and for what target: [Literature Review](LITERATURE_REVIEW.md#environment-assisted-quantum-transport-enaqt). |
| **Sum-MI** | Sum of mutual information between all adjacent qubit pairs. The observable used to evaluate dephasing profile quality in the Resonant Return experiments. |
| **DE optimizer** | Differential Evolution global optimizer. Its run stopped at a peak Sum-MI of 0.240 bits at N=7 in simulation; the formula's profile at ε=0, which lay outside that run's search box, creates 0.434 ([the optimizers and the formula](../experiments/gamma/RESONANT_RETURN.md#the-optimizers-and-the-formula)). |

**In plain language:**

- **Concentrator** is an edge-heavy noise profile that scored well for one transport observable. It does not literally absorb heat or protect an interior; those are readings laid over the measured Sum-MI trajectory.
- **ENAQT** studies how an environment can change transport. The repo's large ratios compare one epsilon-floor spatial profile with selected baselines using peak created Sum-MI; they are not directly comparable to every efficiency figure in that literature, and no priority claim follows from this glossary.
- **Sum-MI (mutual information)** measures how much information neighboring qubits share. Higher means more information is flowing through the chain. This is the score we used to judge whether a noise profile is good or bad.

---

## Resonator and stability (March 25-29, 2026)

| Term | Definition |
|------|------------|
| **V-Effect** | The repository name for a finite multi-bond classifier result: the stated N=3 distinct-pair Pauli census has **14/36** hard cases. Under the retained frequency-bin protocol, the **four-decimal** broken/control fixture is **11/4**; the separate coarser **three-decimal** side table is **8/4**, zero counted each time. Those counts depend on model, tolerance and binning; neither pairing failure nor a larger bin count establishes a cross-level or biological mechanism. Named for the V-shaped parameter plot. See [V-Effect Palindrome](../experiments/mirror/V_EFFECT_PALINDROME.md) and the [neural mechanism constraints](neural/proofs/PROOF_VEFFECT_MECHANISM.md). |
| **Resonator** | An interpretive cavity vocabulary for several spectral and trajectory results, not an operator identity following from F1. At Σγ = 0, the stationary-mode count `Stationary(N) = Sum_J m(J,N)*(2J+1)^2` and the star's N harmonic frequencies are statements for the **isotropic Heisenberg** interaction; under XY the N=4 star instead includes `2−√3`, `√3` and `2√2`. A physical standing wave additionally requires a semisimple/diagonalizable centered pair on the imaginary axis, opposite spatial propagation, and preparation/readout that excites both with the required relation. CΨ crossings and frequency-bin counts do not supply those gates. See [Resonance Not Channel](../hypotheses/RESONANCE_NOT_CHANNEL.md), [Cavity Modes Formula](../experiments/dynamics/CAVITY_MODES_FORMULA.md), and [Standing-Wave Theory](STANDING_WAVE_THEORY.md). |
| **Zero Is the Mirror** | At Σγ = 0 the palindrome equation reduces to Π·L·Π⁻¹ = -L: the unitary ground state. Pure oscillation, no decay. Noise shifts the centre of the palindrome from zero to −Σγ. See [Zero Is the Mirror](../hypotheses/ZERO_IS_THE_MIRROR.md). |
| **Quarter cusp** | `CΨ = 1/4` is the discriminant-zero point of the fixed-point equation `R = C(Ψ+R)^2`. It exists algebraically without a minimum-noise threshold. Whether, when, and how often a physical trajectory crosses it depends on the prepared state, Hamiltonian, channel, and parameters. The reported small `γ/J` crossing values are finite protocol results, not a universal constant. |
| **Fragile Bridge** | Coupled gain-loss system (one side decays, the other amplifies, Σγ_total = 0). In the executed sweep of two coupled two-qubit chains, the spectral abscissa leaves zero and off-axis quartets appear; Π supplies λ ↔ −λ and Hermiticity preservation supplies λ ↔ λ*. At generic couplings the threshold is a second-order exceptional point on the real γ axis: in the first block of L to go unstable, two eigenvalues on the imaginary axis meet in a Jordan block and leave the axis as a mirror pair. At J_bridge = 1.0 and 1.9 that block is its own spin-flip image and the full L has one eigenvector for the two, read from the rank of L − λI at the located collision; at other couplings the collision can appear in two or four blocks at once, copies under the spin flip and under the chain reflection combined with a one-sided spin flip. At five exact couplings (J_bridge = 3/4, √5/2, 4/3 and two cubic roots near 1.0294 and 3.3289) an even and an odd frequency of one block already coincide without gain, and the threshold is zero, with no exceptional point: the bridge is unstable at every gain sampled there, from 10⁻⁶ to 2. The sampled maximum is bracketed at J_bridge/J ∈ [1.8, 2.0]. In the large-coupling sample γ_crit·J_bridge decreases from 0.578 at J_bridge=10 to 0.508 at 100 and has not converged; existence and value of an asymptotic limit remain open. See [Fragile Bridge](../hypotheses/FRAGILE_BRIDGE.md), [PT-Symmetry Analysis](../experiments/mirror/PT_SYMMETRY_ANALYSIS.md). |

**In plain language:**

- **V-Effect census** names the historical finite comparison of two specified Pauli-pair catalogues when a second bond is added; it is not a model-independent complexity measure or a causal mechanism. The separate **F6 Q-edge gain**, historically also called a “V-Effect gain,” is the exact ratio `Q_max/Q_mean = 1 + cos(pi/N)` and should be named explicitly wherever that formula is meant.
- **Resonator** is a useful analogy only where its additional gates are checked. The linear palindrome pairs spectral values; it does not by itself provide counter-propagating spatial waves, a cavity round trip, or a standing interference pattern.
- **Zero Is the Mirror** is the insight that without any noise, the palindrome reduces to its simplest form: pure oscillation, no decay. Noise shifts the centre of this perfect mirror away from zero, by the sum of all the rates and by nothing else about them.
- **Quarter cusp** names an algebraic feature of the fixed-point map, not the onset of irreversibility at a universal noise strength. A given open-system trajectory may cross, recross, or never reach `CΨ = 1/4`.

---

## Parameters

| Symbol | Definition |
|--------|------------|
| **γ** | Decoherence rate (Lindblad dephasing strength), per site γ_l. Higher γ means faster loss of coherence. In star topology each qubit has its own; the same γ on the receiver (γ_A) costs more than on the sender (γ_B). What the Absorption Theorem proves about it is in the **Light and lens** row above: γ prices the {X, Y} letters at 2γ each and passes {I, Z} free. Reading γ ITSELF as illumination is this repository's canvas and is Tier 4, not a consequence of that theorem; both readings run the same Re(λ) = -2γ⟨n_XY⟩. |
| **J** | Hamiltonian coupling strength between qubits. In star topology: J_SA (A-to-S coupling), J_SB (B-to-S coupling). |
| **h** | Transverse field strength in the Hamiltonian. |

**In plain language:**

- **γ (gamma)** is the dephasing rate: how fast a qubit loses coherence, and equivalently how much of its structure is exposed to what the dephasing charges for. This project writes the second reading, γ as light falling on the chain, and that is an interpretation laid on the algebra rather than a result of it; the algebra is the same either way. Each qubit can have its own. The concentrator formula works by putting nearly all of it on one qubit and keeping the rest dim.
- **J** is the connection strength between qubits. Stronger J means faster information exchange but also means noise on one qubit spreads faster to the others. The balance between J and γ determines everything.
- **h** is an external magnetic field that pushes each qubit individually. Think of it as a background force acting on each particle.

### The T₂ → γ conversion

This section homes a conversion the repository already derived rather than
deriving it again. The identity is
[F113_T1_EXTRACTION_KINGSTON](../experiments/hardware/F113_T1_EXTRACTION_KINGSTON.md)'s
("a `D[Z]` channel at rate γ_z decays coherences at 2γ_z, and 1/T₂ = 2γ_z +
1/(2T₁)"), and [IBM_CONCENTRATOR](../experiments/hardware/IBM_CONCENTRATOR.md)'s
2026-07-05 retro-note already priced the trap against the T₁-aware form on one
qubit (Q85, ≈ 0.046 MHz where the script had fed 0.268; that script was
repaired 2026-08-05 and now feeds the dephasing-only 0.134; two siblings on
the same Q85-Q94 line, `ibm_cavity_analysis.py` and
`cavity_mode_localization.py`, were found still feeding 1/T2* and repaired
2026-08-18, so the family is five scripts and the trap recurred once after
being logged). Note
that neither is a registry entry: **no F-number owns this conversion**, and the
F113 in that filename belongs to the document, not to the formula. (Reading it
as "F113's formula" is how a fold on 2026-08-04 mis-attributed it here.)

Why it needs a home anyway: three tracked documents call a T₂ → γ form "the
repo's convention" ([GAMMA_AS_SIGNAL](../experiments/gamma/GAMMA_AS_SIGNAL.md),
[IBM_CONCENTRATOR](../experiments/hardware/IBM_CONCENTRATOR.md),
[IBM_RUN3_PALINDROME](../experiments/hardware/IBM_RUN3_PALINDROME.md)), all three naming
γ = 1/(2T₂), which is also what the typed calibration chain implements
(`CalibrationChain.cs`, `g = 1.0 / (2.0 * t2)`). The spread in the tree is
therefore unlabelled drift, not rival conventions: nothing that declares itself
disagrees. One number had crossed the boundary unconverted: the 70× of
[F112_HARDWARE_LENS_KINGSTON](../experiments/hardware/F112_HARDWARE_LENS_KINGSTON.md),
which divided a fitted Lindblad γ_Z by that document's own γ_eff = 1/T₂, while
the 1.72× it imports from
[IBM_BLOCK_CPSI_SATURATION](../experiments/hardware/IBM_BLOCK_CPSI_SATURATION.md) was
computed on 1/(2T₂). Two rulers, one setup. **Corrected 2026-08-05:** the denominator was **halved**,
from 1/T₂ to 1/(2T₂), which doubles the ratio and only sharpens the point it was
making. The ratio
itself is no longer quoted as a value, because its numerator turned out not to
be a rate at all: the optimiser drives that parameter up until the model
predicts no coherence, and the published figure was where double-precision
arithmetic stopped changing. The lesson the entry exists for is the one that
survives, and the ruler crossing was real: two rulers in one setup. The 1.72×
was right and is unchanged.

The one fact underneath: a `D[Z]` channel at rate γ, built as the repository
builds it everywhere (jump operator c = √γ·Z), decays coherences at **2γ**, not
γ. Everything else follows, and **which form is right depends on what else the
model carries**:

| the model's dissipator | the D[Z] rate reproducing the measured T₂ |
|:---|:---|
| Z-dephasing alone | **γ = 1/(2T₂)** |
| Z-dephasing **and** σ⁻ at 1/T₁ | **γ_Z = (1/T₂ − 1/(2T₁)) / 2** |

Both entries are **D[Z] coefficients**. The coherence rate Γ_φ = 1/T₂ − 1/(2T₁)
is *2γ_Z*, not a γ; it appears in the tree under γ-shaped names, and that is the
second factor of two in this area.

Each row reproduces the measured coherence envelope e^(−t/T₂) to machine zero
(worst deviation 5.6·10⁻¹⁷ and 1.2·10⁻¹⁶ on real Torino pairs; gate
[`t2_gamma_book_gate.py`](../simulations/t2_gamma_book_gate.py)). **That is the
whole of what they share.** They are not interchangeable models: row 1 has no T₁
at all, relaxes to the maximally mixed state, and assigns every bit of coherence
loss to dephasing. On Q85 of
[CHAIN_SELECTION_TEST](../experiments/dynamics/CHAIN_SELECTION_TEST.md) (T₁ = 2.9 µs,
T₂ = 5.0 µs) amplitude damping carries most of the loss, and the two rows differ
by **7.25×** in γ; after 200 µs on Q80 they sit at ρ₀₀ = 0.500 against 0.928.
Pick by whether the question touches populations, and say which you picked.
(Only the T₁/T₂ pairs are taken from that document; its own γ column carries
row 1.)

Row 2 also **leaves the palindrome theorem**: a σ⁻ channel breaks the Π mirror,
and the repository already owns the closed form of that breakage in
[F82/F84](ANALYTICAL_FORMULAS.md) (‖D_{T1,odd}‖_F = √(Σγ²_{T1,l})·2^(N−1),
[PROOF_F82_T1_DISSIPATOR_CORRECTION](proofs/PROOF_F82_T1_DISSIPATOR_CORRECTION.md)).
A residual there is F82, not a finding.

Read that sentence exactly: it says **Π** breaks, not the palindrome. By
[F137](ANALYTICAL_FORMULAS.md#f137), for the Hamiltonians named there, a σ⁻ channel on its own leaves the
spectrum palindromic, at the halved centre −Σγ/2, and a thermal bath at −Σ(γ↓+γ↑)/2; outside them
either can break (F137's paragraph on loss and gain exchanged).
In row 2's actual situation what breaks the spectrum is σ⁻ beside **co-axial** Z-dephasing; for an H that commutes with X⊗N and Y⊗N, transverse dephasing along X or Y composes with it exactly. The two claims
are separate, and F137 exists to keep them apart.

Row 2 is undefined where **T₂ > 2T₁**, returning a negative rate. Read that as
the consistency check firing, not as a reason to prefer row 1: the bound is a
theorem for Markovian dynamics, so a record crossing it is a broken record, and
row 1 is silent about them only because it never reads T₁. In the Torino history
344 of 24,073 records (1.4%) cross, but 137 of those are Q53 alone, the only
qubit in the file whose T₂ is frozen (62.413 µs, identical across all 181
calibration dates, while its T₁ ranges over 18.6 to 33.7 µs), and Q53 sits in a live
experiment table. The typed layer already clamps this:
`IbmCalibration.cs` scores coherence as `min(T2, 2·T1)`.

**γ = 1/T₂ is the factor-2 trap**: exactly twice the Lindblad rate under either
row; the repository caught it in prose at least twice before repairing any
producer. When a document converts a calibration T₂ into a γ, it names its
dissipator and the row that goes with it. One more scope, since this is the
conversion's home: hardware T₂ is an echo (or Ramsey) number, and a Markovian γ
maps onto it only for white dephasing noise; under the 1/f noise transmons
actually carry, echo and Ramsey differ and neither is exactly a Lindblad T₂.

### "Machine zero" (say the number)

The phrase "machine zero"/"machine precision" spans 10⁻¹⁰ to 2×10⁻¹⁶ across ~80
files with no anchor; under the repository's no-rounding rule that range is a
category error. The rule: an EXACT route (same quantity computed twice, integer
or rational arithmetic, entry-wise rearrangement) compares **exactly**, `== 0.0`,
never "machine zero". The phrase is reserved for float-algebra routes
(eigensolvers, accumulated linear algebra), and every use states its number and
its scale (what the residual is normalized by). "Bit-exact" means bit-exact:
if a threshold accompanies it, the claim is not bit-exact.

### The coupling ratio q and Q (and the factor-2 convention)

The dimensionless ratio of coupling to dephasing, J/γ₀, is the central control parameter (the "balance between J and γ" above). It is written two ways, and they denote the **same physical ratio** in **two Hamiltonian normalizations that differ by a factor of 2**. Stating it once, here, because both of us have stumbled on it:

| Symbol | Hamiltonian per bond | Written by |
|--------|----------------------|------------|
| **q** | H = J·(XX+YY), hop element 2J (the "doubled" book) | the F89 octic / branch-locus / monodromy / Galois work (`F89Path3OcticBlock`) |
| **Q** | H = (J/2)·(XX+YY), hop element J | the carrier clock (θ = arctan(Q·cos(π/(N+1))), `ClockHandLadderClaim`), the coherence horizon Q*(N), the F86 c=2 block, the Stage-1a probe (`ChainSystem` / `Symphony`); also, by value, the unit-hop pencil of the seed-existence nullity note (its knob is *named* q there; the pin in `experiments/spectral/F89_SEED_EXISTENCE_REDUCTION.md` converts) |

The relation is **q = Q/2** (equivalently J_F89 = J_F86/2; the F90 bridge relabeling in `F90F86C2BridgeIdentity`, where the two are operator-exactly one Liouvillian: ‖L_F86(J) − L_F89(J/2)‖ = 0 at N=5..8). The factor is pure relabeling, not physics. On the real axis, within one convention, the complex variable q is just the analytic continuation of the real Q (`experiments/spectral/F89_BRANCH_LOCUS_PALINDROME.md`, the line under the figure).

**Worked example, so the trap is concrete:** the octic diabolic degeneracy sits at q_EP ≈ 0.659 in octic units (`F89Path3OcticEpClaim`). In carrier-clock units that is 2 × 0.659 = 1.318, i.e. between the coherence-horizon rungs Q*(2) = 1 and Q*(3) = √2, **not** below 1. Convert (halve a Q, or double a q) before putting an octic q and a horizon Q on one axis.

**Two thresholds on this axis, not one:** the coherence horizon **Q\*(N)** (1, √2, 1.8787, 2.3737 in carrier-clock units; the single-excitation EP where the longest-lived mode changes character, `CoherenceHorizonClaim`) and the gap threshold **Q\*_gap(N)** (the coupling below which the spectral gap drops under 2γ: a |Δpopcount| = 0 population mode is Zeno-suppressed below the 2γ floor, while at **uniform γ** every coherence sector keeps its minimum at or above its rung at every coupling, [the Absorption Theorem §4.3](proofs/PROOF_ABSORPTION_THEOREM.md), which derives that floor and measures its attainment separately. Under a per-site rate profile neither the value nor the ladder carries over unchanged, and what does is in [`band_edge_profile_fence_gate.py`](../simulations/band_edge_profile_fence_gate.py)). Q\*_gap is bisected in **Pauli-J units** (H = J·Σ(XX+YY+ZZ)): Heisenberg chain 0.5000 / 0.8002 / 1.3422 / 1.8194 at N = 2..5 (at N = 2..5 the chain's largest J/γ at which F50's count is exceeded, [the count at exceptional couplings](proofs/PROOF_WEIGHT1_DEGENERACY.md#the-count-at-exceptional-couplings), by hand at N = 2 and by bisection and exact root agreeing at N = 3, 4, 5, and a theorem wherever the 2γ regime exists, since every mode slower than 2γ is a real mode of a diagonal block, [the count as a plane crossing](proofs/PROOF_WEIGHT1_DEGENERACY.md#the-count-as-a-plane-crossing); closed forms at N = 2, 3, 4: 1/2, √((1 + √17)/8), and 1/x₀ with x₀ = 0.745022 a root of a degree-12 polynomial in γ/J), XY chain 0.5000 / 0.7071 / 0.9393 / 1.1861, so it belongs to the Hamiltonian, not to N alone. Converted to carrier units (×2), the XY gap threshold matches the horizon to bisection precision at N = 2 and N = 3 (1.000000 and 1.414214, i.e. 1 and √2 to six places) and separates measurably from N = 4 on (1.878541 vs 1.87874, then 2.372175 vs 2.37367). The coincidence at low N is where both reduce to the same clean 2×2 block, and it is exact there for a reason: the coalescing pair sits ON the floor Re = −2γ if and only if its coherence share is exactly ½ (Absorption Theorem, Re λ = −2γ⟨n_diff⟩), the 2×2 forces that share at N = 2, 3 (the plane spanned by |0⟩⟨0| − |N−1⟩⟨N−1| and its commutator with the hopping closes entry-wise, and fails from N = 4), so the pair's darker real branch reaches the floor at the EP itself. From N = 4 the coalescer's light exceeds 1 by 2w2 − 1 (w2 = 0.5072 / 0.5177 at N = 4 / 5), it sits below the floor by 2γ(2w2 − 1), the darker branch reaches the floor before the EP, and for the XY chain Q\*_gap = Q\* − ((2w2 − 1)/c)² to leading order, c the square-root splitting coefficient of the branches: the trace dressing, live at `inspect --root horizon`. The XY Q\*_gap is the handover Q_h of `HandoverFloorClaim` read on the gap axis. The Heisenberg row is the same kind of event in a different block: its gap threshold lies ABOVE the (1,1) pair's own EP (2.243 / 2.886 in carrier units at N = 4 / 5), so a real mode of another diagonal block reaching the floor sets it. Sources: [D06](proofs/derivations/D06_SPECTRAL_GAP.md), [Absorption Theorem proof §4.3](proofs/PROOF_ABSORPTION_THEOREM.md), [`absorption_ladder_regimes.py`](../simulations/spectral/absorption_ladder_regimes.py).

### Classified and certified (a degeneracy's character)

The two words are not synonyms in this repo, and reading them as one manufactures a
contradiction that is not there. Stating it once, here, because two readers in a row
have made exactly that mistake on the same locus.

| Word | What it means | What it rests on |
|------|---------------|------------------|
| **classified** | a stable numerical `EpCharacter` reading, typically at several isolating radii, giving a kind (Diabolic or Defective) and the pair (alg, geo) | an eigensolver and a tolerance |
| **certified** | a statement backed by a certificate that excludes the alternatives | exact algebra, or rigorous outward-rounded interval/ball arithmetic; never an eigensolver tolerance alone |

A locus can be classified and uncertified at the same time, and many are; it can
also be classified numerically by one producer and certified independently by
another. The N=5 A₂ inventory is the clean example: 24 imaginary-q loci are
directly Hermitian-certified, while F164 certifies the complete 26-member R-odd
orbit, overlapping 12 Hermitian loci and adding 2 real-q plus 12 nonreal-q loci.
The distinct total is therefore 38 exact-certified and 20 nonreal-q R-even
numerical-only; the classifier still reads all 32 nonreal-q loci. An artifact
field describes that producer's route, not the
repository's total knowledge: the inventory's empty `exactRankCertificates` list
says that its classifier used no exact-rank fallback, while the independent F164
proof still certifies the full R-odd orbit.

Related, and a different axis: **algebraic** multiplicity is the root order in the
characteristic polynomial, **geometric** multiplicity the kernel dimension. An
order-two discriminant zero gives the first and never the second by itself; that
inference is in the ledger as a caught error.

**Two more uses of the same letter, not this ratio:** lowercase q is also the right-popcount index in a "(p,q)-block" (the coherences between popcount-p and popcount-q basis states, an integer sector label). And the literature's quality factor Q is a different quantity again ("different objects, same letter").

**In plain language:** q and Q both ask how much turning happens in one γ₀-tick. One book (the F89 octic) counts the coupling at double strength, so its number is half. Halve a Q, or double a q, before you compare the two.

**γ₀ is the unit, and a substance does not hand over a Q.** The Liouvillian factors exactly as L(J, γ₀) = γ₀·L₁(Q), so only Q carries physics and the absolute rate cancels ([`Q_SCALE_THREE_BANDS.md:83`](../experiments/gamma/Q_SCALE_THREE_BANDS.md), [`THE_GENESIS_OF_AN_OSCILLATION.md:53`](THE_GENESIS_OF_AN_OSCILLATION.md)). In the dephasing-only book above, γ = 1/(2T₂), so in terms of a measured time and an energy **Q = 2·J·T₂/ℏ** (watch the 2: it is the Lindblad book, and it is absent in the coherence book). Naming a Q therefore requires a chosen two-level degree of freedom, a chosen coupling, and a chosen channel, which is why "the Q of water" is under-determined: [Q Belongs to No Substance](Q_BELONGS_TO_NO_SUBSTANCE.md), which audits every substrate Q in the repository on that basis. The anchors on the axis are in [Q-Regime Anchor Map](Q_REGIME_ANCHORS.md).

---

## Star topology (S + A + B)

The star topology is the simplest non-trivial network: three qubits
where one (S) connects to the other two (A, B), but A and B are not
directly connected. Think of two people who only communicate through
a mutual friend.

| Symbol | Definition |
|--------|------------|
| **S** | Central qubit (shared object), coupled to both A and B |
| **A, B** | Observer qubits, not directly coupled to each other |
| **CΨ_AB** | CΨ is the AB marginal scalar readout (traced over S). Crossing 1/4 means this selected readout passes the level, not that a physical connection switches on. |

### Three conditions for AB crossing (at Q = J_SA/γ = 20)

1. **Strong sender:** J_SB/J_SA >= 1.46295 ([F29](ANALYTICAL_FORMULAS.md#f29-star-topology-coupling-threshold-tier-2-n3); the knob is Q, not γ, exactly, since the generator is linear in J and in γ)
2. **Quiet receiver:** γ_A below a boundary that moves with γ_B, 0.2699 at γ_B = 0.05 and 0.2118 at γ_B = 0.1. Read at a MATCHED partner rate the sender tolerates about 1.7 times as much at low rates, and past a partner rate of 0.17292 the asymmetry inverts and the sender becomes the fragile one
3. **Deep pre-existing connection:** Initial C_SA > 0.8 (Bell-like), and this holds AT that working point rather than in general: a product state with C_SA = 0 still crosses at five times the coupling and a fiftieth of the noise, so the initial state is a price and not a gate. The C_SA > 0.8 figure itself has no reproduction path in the repo; no committed script sweeps it.

---

## Observer distinction: the two kinds of C

| Term | Definition | Status |
|------|---------------------|--------|
| **C_int** | The C of R = CΨ² for an internal observer: parts of a system observing each other, information flowing both ways (A ↔ B) | Tier 3, proposed ([Internal and External Observers](historical/INTERNAL_AND_EXTERNAL_OBSERVERS.md), January 2026) |
| **C_ext** | The C of R = CΨ² for an external observer: one observes, one is observed, information flowing one way (A → B) | Tier 3, proposed (same source) |

Note: The original claim that C_int preserves coherence 33x longer than C_ext, on record a ratio of two δ values (0.427 against 0.013), does not hold on Bell+ in either set-up the repository runs. The retired tool's surviving source (`compute_delta_cint`) renders the two kinds as σ_z dephasing at γ on both sites (C_int) against γ on one site (C_ext), so C_int carries twice the noise and on Bell+ loses its coherence twice as fast; at a fixed total budget (Mathematical Findings §9) the split drops out on Bell+ ([Mediator as Quantum Transistor](../hypotheses/MEDIATOR_AS_QUANTUM_TRANSISTOR.md) §2.3 for the tool's pair). The physical claim about different "kinds of observation" is not verified.

---

## Perspectival Time Field (PTF) and the label layer

| Term | Technical definition | Status |
|------|---------------------|--------|
| **PTF (Perspectival Time Field)** | Each perspective on the one dynamics (each site, each observable) paints it at its own time rate α_i; no perspective is privileged, and the whole is the closure of the perspectives, not a view from nowhere. | Tier 2 computed |
| **Label / canvas** | A name is a canvas painted true at a stance (a vantage at a time); calculations are recomputed at every use, labels are inherited and recomputed at none, so errors accumulate in the names while the formulas keep closing. | Tier 4 reading |

Canonical: [Perspectival Time Field](../hypotheses/PERSPECTIVAL_TIME_FIELD.md) (first named "Site-Local Time"; the rename is the in-house precedent that a label can be falsified while every number under it stands). The label theory chapter is [Labels Translated](quantum/LABELS_TRANSLATED.md); the translation series lives in `docs/quantum/`; every label correction the repository has made is assembled in [The Label Map](quantum/THE_LABEL_MAP.md). The exact core (the dephasing routes by the letter it holds: the price list −2γ·n_anti is letter-routed) is typed as `HeldLetterRoutingClaim` (named `WatchedLetterRoutingClaim` until 2026-08-09, when the sender arc moved the eye out of the typed Tier-1 strings and the API name; the Tier-4 reading keeps its watcher, where the watcher is the subject; the founding chapter moved to the sending on 2026-08-09), recomputed live at `inspect --root label`.

---

## The record laws (F135/F136, July 2026)

The two laws' own object, defined here in the frame the algebra uses (added
2026-08-08, the γ-arc's Q1: the store whose job is defining had entries for the
"Watcher factor" and the "Record radius" but never for the record itself).
Canonical carriers: [PROOF_RECORD_PARITY_LAW](proofs/PROOF_RECORD_PARITY_LAW.md),
[PROOF_RECORD_LETTER_LAW](proofs/PROOF_RECORD_LETTER_LAW.md), the F135/F136
entries of [ANALYTICAL_FORMULAS](ANALYTICAL_FORMULAS.md); typed as
`RecordParityLawClaim` + `RecordLetterLawClaim`, recomputed live at
`inspect --root record`.

| Term | Technical definition | Plain reading |
|------|---------------------|---------------|
| **Record** | The separation the arriving light has effected between two conditional faces of a pair page ρ_Sj, held in the state itself, in exactly two 1-bit forms: the pointer form separates the Z_S faces, the Bell form the anti-pointer X_S/Y_S ones. Pointer record: classical-quantum, distinguishability D_j(t) = β_j(t)·\|sin θ_w(t)\| (a trace distance; β_j is F135's dressed record radius, see that entry below), the bit written in j's equator (the ZY channel), blind to γ_S. Bell record: a rank-2 Bell mixture ½Φ+½Ψ of magnitude κ = e^{−2(γ_S+γ_j)t*}, zero pointer content (D_j = 0), letter XX or YY by dresser count m mod 2, paying both sites. No load-bearing step of either law invokes a reader: the forced verdicts are integer-parity arithmetic on the coupling ratios r_k = Δ_jk/Δ_S plus graph conditions (the write bond and deg(S) ≥ 2 for the pointer; Q = ∅ and m ≥ 1 for Bell), evaluated at the readout point t* = π/(4Δ_S) with every S-bond at the one write coupling Δ_S, which at uniform coupling is the graph-state instant. | A difference the arriving light has separated into a neighbor's page, in one of two shapes. Nothing in the formalism reads it, and it does not need a reader to exist. |
| **Held or not** | At integer ratios the values are forced: a full bit (pointer or Bell) or an exact zero, dark (a mixed-parity D, an odd private watcher, or a nonempty Q for the Bell form, each a cosine of an arriving angle landing on a zero; or a missing write bond, the sine that never leaves zero, no writer; all γ-independent). Non-integer ratios give the free in-between, 0 < I < 1: parities forced, in-betweens generic, with one gated exception at the fully-shared m = 1 corner, where the bit stays forced at every ratio and only its channel rotates. At γ = 0 nothing is ever lost, the cosines turn and recur, and an even-parity return is whole, at worst rotated by π. The only true loss is γ on the pair's own two sites (the Bell record pays both, the pointer only the witness; every traced site's γ is exactly invisible). | Forced or free: the light separates the difference fully, or not at all, or partway between the angles. The turning is reversible; only the page's own standing in light costs. |
| **Watcher (graph role)** | N(j)∖{S}, the witness's other neighbors, read off the bond list; not an agent, and distinct from the hardware "Watcher factor" η(r) below. F136 splits the set: the shared dressers D (adjacent to both S and j) select the family by parity (all even with the write bond → pointer; all odd with Q = ∅, m ≥ 1 → Bell; mixed → dark), and the private watchers P must be even for either record to survive (one odd private watcher kills both). F135's even-forgiven / odd-blind / else-generic trichotomy is the D = ∅ column, under Law A's hypotheses (uniform Δ_S at S, deg(S) ≥ 2, γ = 0, triangle-free at S). | The neighbors whose angles decide the parity: the shared ones pick the record's shape, the private ones decide whether it survives. |

The reader enters only downstream of the laws: Zurek's redundancy R_δ (how many
fragments a reader could consult) and the Holevo bound are imported bookkeeping
on top of the closed form, and the one design that ever implemented a conditional readout is
the unflown record-parity flight, which itself refuses to promote mutual
information to a measured claim. When a reader steps forward, the translation
from qubit to observer is allowed by the algebra, not forced by it
([Observer Inheritance](../reflections/OBSERVER_INHERITANCE.md)).

---

## The blind seat (F157, August 2026)

A **seat** is a site carrying the watching (single-site Z-dephasing); the
**blind** subspace at seat j is the pure single-excitation states that
dephasing cannot touch, counted exactly by F157: blind(j) = N − dim Krylov(e_j), the
Krylov space being span{e_j, He_j, H²e_j, ...} with e_j the seat's unit vector
(one fenced case: an isolated seat adds its own H-invariant ray, F157's
Breaks-for); on the uniform open chain (gcd(2j+1, N) − 1)/2 with the ZZ term
and gcd(j+1, N+1) − 1 without. The **span** beside it is `dim ker L_SE(j)`, what
the arc calls the dimension of the watched sector's stationary manifold (the
manifold of stationary STATES inside it is one dimension smaller), which is
`1 + dim commutant(H restricted to the Krylov complement)` and therefore
`1 + blind(j)` exactly when that restriction has a simple spectrum, a condition
on the Krylov complement and NOT on the blind subspace, which can be degenerate
where the identity holds ([the span
and node-lemma proof](proofs/PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA.md)); a
zero-free chain always supplies that, and it is not the same word as the span
of a sweep window in [The Blind Site](../experiments/seats/THE_BLIND_SITE.md) §7
([The Blind Site](../experiments/seats/THE_BLIND_SITE.md),
[The Seat That Cuts](../experiments/seats/THE_SEAT_THAT_CUTS.md)). Not to be
confused with the repo's other blindnesses, which are different objects:
**J-blind** receiver states
([J-blind receiver classes](../experiments/dynamics/J_BLIND_RECEIVER_CLASSES.md),
read beside F73's closure), **graph-blind** derivations
(F153, a derivation using no graph structure), the local page's kinematic
blindness to distant coherence (F70), and the light/lens letter blindness
above. MirrorWorld's `BlindSeat.cs` fences its own words at the door.

---

## Fermions (Jordan-Wigner, Majoranas, the spectator ladder)

One convention, shared by the pages read for this section: the Jordan-Wigner string sits on the sites to the left, written leftmost, and |1⟩ is the occupied state. Here γ names a Majorana operator, not a dephasing rate.

<!-- STAGE 0 SWEEP RECORD (2026-11-04). The glossary held no entry for Jordan-Wigner, free fermions, Majoranas, the spectator map or eta pairing; the word fermion stood once, in the letter cube entry. Conventions read from PROOF_F80_BLOCH_SIGNWALK, BENZENE_THREE_DEPHASE_LETTERS, ONE_FOUR_THESIS and one_four_thesis.py, DeadSetLawClaim, THE_PALINDROME_AS_A_COLOURING and SpectatorIntertwiner: all put the string on the lower sites; they differ only in names (F80 indexes gamma and gamma prime per site, the colouring page interleaves from zero, F132 calls the full product Gamma, the sodium page uses Gamma for the quadrupole components and gamma for rates). The sodium page named its five Gamma strings Dirac matrices with no fermionic reading and said no other page held Dirac matrices; F167 named them without the fermionic reading too; no page tied them to the two-site Majoranas. The C# Jordan-Wigner code beyond SpectatorIntertwiner and MAJORANA_AXIS_MODES were not read for the convention. CAUGHT_ERRORS: the Majorana phase entry of 2026-09-30 (a product taken without its phase), so the product i^N Z^N and the degree parity rule were recomputed at N = 2, 3, 4 before writing. Adjacency: the sodium pages and F80, F132, ONE_FOUR_THESIS, the colouring page never cited each other; joined at the sodium page, F167 and the colouring page. The colouring page's open question whether its anticommuting sums are Majorana objects is left open. -->

| Term | Definition |
|------|------------|
| **Jordan-Wigner fermions** | The site fermions c_l = (Π_{m<l} Z_m)·σ_l⁻ of a chain, the string Z on every site to the left of l. A hop between neighbouring sites, σ⁺σ⁻ + h.c., becomes c†c + h.c. with no string left; a bond that reaches over other sites keeps the string: on the ring the wrap bond carries a sign set by the parity of the particle number it acts on ([PROOF_RING_GAP_DOMINANCE](proofs/PROOF_RING_GAP_DOMINANCE.md)), on the star, the hub ordered first, each arm carries the string of the arms ordered before it, the first arm none. In plain words: a chain of spins can be rewritten as particles hopping along it, at the price of a sign that counts the particles a hop passes over. |
| **Free fermions (and where they stop)** | The open XY chain is quadratic in the Jordan-Wigner fermions, H = Σ_k E_k c_k†c_k with F2b's sine modes. Z dephasing is not: in the vectorized picture, ket and bra as two species, it couples the two copies of each site, the Hubbard interaction of Medvedyeva, Essler and Prosen's imaginary-U chain ([XY_FROZEN_BAND](../experiments/spectral/XY_FROZEN_BAND.md)), so the dephased chain is an interacting problem in Liouville space, which [PROOF_CHAIN_GAP_DOMINANCE](proofs/PROOF_CHAIN_GAP_DOMINANCE.md) reads as the hopping's leak from one X or Y letter to three. What stays free inside it on the open chain: the floor (Re λ = −2γ, γ the rate here) c_k^(†)·f(N̂) of every Δn = 1 block ([the sterile reading](STERILE_BIRTHCANAL_AND_THE_JUNCTION.md)) and the one-sided sectors (`OneSidedSectorClosedForm`). A ZZ term breaks the quadratic form, the ring's wrap bond leaves it quadratic only within each parity sector, and the star's arms beyond the first break it. In plain words: on the bare chain the particles do not interact; watching them couples each particle to its own bra copy, and that coupling is an interaction. |
| **Majorana operators, Majorana degree** | γ_{2l} = (Π_{m<l} Z_m)·X_l and γ_{2l+1} = (Π_{m<l} Z_m)·Y_l: 2N Hermitian Pauli strings, pairwise anticommuting, each squaring to 1, their product over all 2N in ascending order being i^N·Z^⊗N, the fermion parity up to the phase. Every Pauli string is ±i^(d(d−1)/2) times an ordered product of d of them ([ONE_FOUR_THESIS](../experiments/mirror/ONE_FOUR_THESIS.md)); d is the Majorana degree of F132's dead-set law ([the dead-set rule](../experiments/mirror/LATTICE_DEAD_SET_RULE.md)), and d is odd exactly when the string's height k_Z on the letter cube is odd, the strings that anticommute with the parity. At N = 2 the four are XI, YI, ZX, ZY, and with ZZ = −γ₀γ₁γ₂γ₃, the fermion parity, they are the five Dirac matrices of [the sodium nucleus](../experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#why-spin-32-five-dirac-matrices). In plain words: each fermion splits into two halves that are themselves Pauli strings, and every string is, up to a sign or a factor i, a product of such halves; how many it takes is its degree. |
| **Spectator map W (the η ladder Φ)** | W(ρ) = Σ_l c_l†ρc_l, Jordan-Wigner strings included, carrying the joint-popcount block (p, q) to (p + 1, q + 1) (F125; F142 writes it Φ). It intertwines the dephased Liouvillian, at any bond and rate profile, wherever the ket and the bra see one quadratic hopping matrix: every block of the open XY chain ([PROOF_CODIM1_BY_ADDITIVITY](proofs/PROOF_CODIM1_BY_ADDITIVITY.md) Theorem B), and on the ring the blocks of even height, which it carries onto the ring threaded by a π flux and W² back onto the ring; at odd height it fails, but for one edge pair at even N (§5 there). With its adjoint it closes an sl(2) whose weight p + q − N decides where it is injective (§6 there). On the open chain it carries the (0,1) block onto the floor of every Δn = 1 block and the (1,1) block injectively into every (p, p), 1 ≤ p ≤ N − 1. Not F143's W of squared mode amplitudes, nor the end count's far space 𝒲. In plain words: add one particle at the same site to the ket and to the bra, summed over the sites; where the two copies see the same hopping, the dynamics cannot tell the difference. |
| **η-pairing** | Yang's pairing operator of the Hubbard model. In the vectorized dephased chain, ket and bra as Medvedyeva, Essler and Prosen's two spin species, the spectator W is the η-pairing operator unstaggered: the bra copy already carries the inverted dispersion that the Hubbard η operator supplies with a sublattice sign, so no bipartite lattice is needed ([XY_FROZEN_BAND](../experiments/spectral/XY_FROZEN_BAND.md), F142). F142's second ladder, the spin SU(2)'s raising S⁺ = Σ_l (−1)^l d_l†ρd_l† (d_l F142's letter for the chain fermion c_l), is staggered here and steps sideways, at the price ΣhΣ = −h. In plain words: the same move as the spectator map, under the name the Hubbard model gave it, where the two copies are spin up and spin down. |

---

## Hardware pre-registration vocabulary (the IBM flights)

Terms the flight pre-registrations use as house standard (added 2026-08-04, the
record-parity round-31 prior-work review: five of them had no anchor outside their
own file). Canonical carrier:
[RECORD_PARITY_HARDWARE_PREDICTION](../experiments/hardware/RECORD_PARITY_HARDWARE_PREDICTION.md);
the two-gate architecture originates in
[IBM_F129_RAMSEY_FRINGE](../experiments/hardware/IBM_F129_RAMSEY_FRINGE.md).

| Term | Technical definition | Plain reading |
|------|---------------------|---------------|
| **Band** | A frozen numeric constant of a pre-registration (threshold, floor, or window edge), derived by a pinned rule from simulation banks BEFORE any hardware data exists and committed with the design; bands never change after the commit hash. | The lines on the referee's card, drawn and signed before the match. |
| **VOID** | The verdict class "the instrument was out of spec; no physics verdict is claimed"; takes precedence over every physics verdict, and statistical-guard VOIDs are terminal on a paid one-shot. | The match is abandoned, not lost or won. |
| **Double ratio ρ̂(r)** | [Ŝ(j; r)/D̂(j′; r)] / [Ŝ(j; 0)/D̂(j′; 0)]: the record-parity flight's verdict carrier: the inner ratio cancels slow common drift, the r = 0 division cancels static asymmetry. | Compare the watched witness to its control, then compare that to the unwatched day. |
| **Watcher factor η(r)** | The one-sided device attenuation dressing the predicted cos(r·π/2): incoherent-only by pin; η_nom = its Aer-simulated estimate on the representative line, η_min = the worst-admitted bound, η structurally may exceed 1 (the j′-differential). | How much the machine dims the signal, measured on the machine's own twin. |
| **7a / 7b** | The two-gate standard: 7a = the sim gate (exact models through the frozen verdict code, bands and controls measured from below); 7b = the counts-level gate (the actual runner's circuits and estimator on synthetic counts, bit-for-bit against 7a; contradiction = hard abort). | First prove the plan on paper, then prove the actual instrument replays the paper exactly. |
| **Record radius** | Two non-identical formulas share the name: F135's dressed β_j = e^{−2γ_j t*}·Π\|cos(·)\| and F136's bare parity form (no γ factor); a document using the name states which (the record-parity flight uses F135's, at γ = 0, where they coincide). | Say whose ruler you are holding. |

---

## Boundary values

These are specific numbers that
appear repeatedly across the project.

| Value | Source |
|-------|--------|
| **1/4** | Discriminant of the fixed-point equation. Below 1/4: real fixed points exist. Above: complex. Algebraically exact within the iteration. The fixed-point quadratic of the Mandelbrot map z ↦ z² + c carries that same discriminant, so 1/4 is also the cusp of the main cardioid on the real axis ([F97](proofs/PROOF_F97_CARDIOID_HALF_FIXED_POINT.md)). What puts it there is the square: for R = C(Ψ+R)^α the fold sits at C·Ψ^(α−1) = (α−1)^(α−1)/α^α, a fixed number for every α > 1. Written in the product CΨ that threshold depends on Ψ at every α except 2, where it is 1/4, so α = 2 is singled out only once CΨ is the coordinate one has chosen. |
| **1.46295** | J_SB/J_SA threshold for AB crossing at Q = J_SA/γ = 20 (star topology, [F29](ANALYTICAL_FORMULAS.md#f29-star-topology-coupling-threshold-tier-2-n3)). Five decimals because the value sits on the four-decimal boundary. The older ~1.466 was read off an observable sampled every 0.1 against a period of 0.66, which gives 1.4650. |
| **1/3** | CΨ of a maximally entangled Bell pair (C = 1, Ψ = 1/3). |
| **2γ** | Decay rate of the c− supermode (antisymmetric, slow). At **uniform γ** the 2γ rung exists at every coupling; it is the *slowest* nonzero rate only above the threshold Q*_gap(N). Under a per-site rate profile there is no single 2γ, and what replaces it is a floor rather than a value; on the anti-palindromic locus a ladder does return, with γ̄ in place of γ, under conditions the docstring of [`band_edge_profile_fence_gate.py`](../simulations/band_edge_profile_fence_gate.py) states. |
| **8γ/3** | Middle N=3 Liouvillian-rate limit in F33. At finite coupling it becomes a three-level band; the measured concurrence-envelope residual is not assigned to it. |
| **10γ/3** | Decay rate of the c+ supermode (symmetric, fast) at N=3, same J/γ → ∞ limit as 8γ/3 (F33). |
| **-2Σγ** | Location of XOR modes. The value is a genuine ceiling for any Hermitian H (Bendixson), but the COUNT holds on the XY/Heisenberg chain with every bond non-zero and every site dephased (γ_l > 0), a sufficient condition, and is not Z-dephasing's as such, nor to number conservation (XY plus a non-uniform longitudinal field keeps [H, ΣZ] = 0 and leaves 2 at N = 3, 4): N+1 modes there, 2^N under a pure Ising ZZ chain, and NONE at all under a generic Hermitian H, whose maximum rate falls short of 2Σγ entirely (measured at N = 3, γ = 0.05: 4, 8 and 0 modes; the generic maximum falls short of 2Σγ = 0.30 by a margin that depends on the draw and on the scale of H). |
| **0.886** | Average fidelity of the three-qubit QST star (star topology, J_SB/J_SA = 2:1, γ = 0.05, hub and receiver waiting in \|0⟩). |
| **0.036/γ** | Crossing time t_cross for the Hamiltonian-dead Bell+ trajectory under equal local Z-dephasing **in the fixed Wootters-concurrence readout/book**. Gamma is swept with that trajectory fixed, not across arbitrary states, channels, Hamiltonians, or spatial profiles. Exact there: K = ln(4/3)/8 = 0.03596 (write 0.03596 when the word "exact" is attached; 0.036 is the rounded label). Three K coexist for this one state and channel, and the discriminator is WHICH C: C = Wootters concurrence gives 0.03596; C = purity, the framework's own CΨ = f(1+f²)/6, gives K = 0.03735 ([F25](ANALYTICAL_FORMULAS.md), Tier 1 proven, and the t\* = 0.747 cockpit landing); the February tool's feedback model on the concurrence book gives 0.0387, historically quoted as 0.039. See [the two-book crossing taxonomy](../experiments/crossing/CROSSING_TAXONOMY.md). |
| **0.976** | Correlation between mixed XY Pauli weight and a right-eigenvector XOR coordinate (N≥3); retired: among the structured states behind it only GHZ has nonzero mixed-XY weight, so one point carries it. |
| **360×** | Concentrator formula vs V-shape at N=5 (peak created Sum-MI, a transport metric; simulation with ε=0.0001, both peaks read every 0.5 time units; C# RK4 validated; selective over uniform DD on hardware: 1.4-3.2×, a different comparison). The ratio moves with the reading grid and with the V-shape's sum and step: [what the ratio to the V-shape depends on](../experiments/gamma/RESONANT_RETURN.md#what-the-ratio-to-the-v-shape-depends-on). |
| **180×** | Concentrator formula vs V-shape at N=7 (same transport metric and reading; ε=0, and 179× with ε=0.0001). |
| **139×** | Concentrator formula vs V-shape at N=9 (same transport metric and reading, ε=0.0001; 68× at N=15). |
| **15.45 bits** | Local linearized Gaussian-channel diagnostic at one `N=5` operating point, for rate changes of 0.02 per site and an assumed 1% feature noise. It is conditional on the selected features, power constraint and linearization; it is not demonstrated global capacity or arbitrary-profile recovery. The directly tested noiseless alphabet has four profiles. |

---

## Epistemic tier labels

This project uses a five-level system to mark how confident we are
in each claim. Whenever you see a tier label in the repository, it
means exactly this:

| Tier | Meaning |
|------|---------|
| **1** | Mathematically proven (analytical derivation, no free parameters) |
| **2** | Numerically verified or hardware confirmed (simulation, IBM data). C. elegans stood here as an example until 2026-08-26, when the palindrome-residual comparisons on the connectome were withdrawn; other connectome readings, such as the zero-multiplicity excess, still stand, but the worm is no longer the example to reach for. |
| **3** | Consistent with data but not uniquely proven (plausible, not exclusive) |
| **4** | Plausible hypothesis, needs more work (motivated by computation but untested) |
| **5** | Speculation, interpretation, philosophy (not falsifiable or not yet testable) |

---

*See [The CΨ Lens](THE_CPSI_LENS.md) for the canonical project description.*
*See [Core Algebra](historical/CORE_ALGEBRA.md) for the proven mathematics.*
*See [Mirror Symmetry Proof](proofs/MIRROR_SYMMETRY_PROOF.md) for the palindrome theorem.*
*See [Non-Heisenberg Palindrome](../experiments/mirror/NON_HEISENBERG_PALINDROME.md) for the extended palindrome analysis.*
*See [XOR Space](../experiments/spectral/XOR_SPACE.md) for the endpoint count, the invariant GHZ and W shares, and the retired mixed-XY predictor.*
*See [Resonant Return](../experiments/gamma/RESONANT_RETURN.md) for the concentrator formula.*
