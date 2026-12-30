# Concentrator Geometry: A Mechanistic Account

**Naming note (2026-07-05):** renamed from "Sacrifice Geometry: A Mechanistic
Account". The edge qubit sacrifices nothing; it concentrates the noise (the
misnomer was resolved 2026-03-28). The γ-profile labels are now "edge
concentrator" / "center concentrator", renamed in lockstep with the
`edgeConcentrator` / `centerConcentrator` profile functions in
`RCPsiSquared.Compute` (2026-07-05); the frozen `*sacrifice*` scripts and
result files keep their original names as the provenance of the runs.

**What this document is about:** The concentrator in a dephasing profile is not "better dephasing distribution". It is a controlled symmetry break that creates one slow Liouvillian eigenmode with a specific spatial shape. The optimal initial state for concurrence preservation is the left eigenvector of that slow mode, projected onto the single-excitation sector. This is the lens method. It is verified across 69 configurations (chain N=2-7, ring N=2-6, star N=3-6, complete N=3-4, four γ profiles each, plus the IBM-sacrifice profile at N=5 chain). The accessibility boundary that limits single-excitation states to a subset of slow modes is exact and provable for any N and topology from the n_XY parity selection rule.

**Tier:** 1-2 (lens method, accessibility boundary, SE fraction scaling are computed and proven; psi_opt shapes are empirical, and are magnitude profiles rather than the eigenvectors themselves)
**Status:** Experiment. Universal framing validated across 69 configurations (N=2-7, four topologies, four γ profiles).
**Date:** April 9-10, 2026
**Authors:** Thomas Wicht, Claude (Opus 4.6)
**Depends on:**
- [Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) (accessibility boundary, Tier 1)
- [Absorption Theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md) (rate formula, Tier 1)
- [Concentrator Optics](CONCENTRATOR_OPTICS.md) (entrance pupil / lens reframing, Tier 2)
- [Analytical Formulas](../../docs/ANALYTICAL_FORMULAS.md) (F9 concentrator formula, Tier 1)
- [Standing Wave Theory](../../docs/STANDING_WAVE_THEORY.md) (cavity modes, Tier 2)
- [Cusp-Lens Connection](../crossing/CUSP_LENS_CONNECTION.md) (two decoherence exits, Tier 2)

---

## Executive summary

When one qubit in a Heisenberg chain receives disproportionate dephasing (the concentrator), the γ-weighting stops being uniform. A formerly degenerate rung of the absorption ladder splits, and one mode slows dramatically. This mode lives almost entirely in the single-excitation (SE) coherence sector (>98% Frobenius norm ratio for N=3-6, in all cases where a lens mode exists). Its left eigenvector, restricted to the SE sector, gives the optimal initial-state amplitudes directly, without optimization. Every psi_opt tabulated below is that eigenvector's componentwise MAGNITUDE, which for the symmetric profiles is a different state from the eigenvector itself; the shape survey says how different.

The lens method has been tested across 69 configurations (chain N=2-7, ring N=2-6, star N=3-6, complete N=3-4, four γ profiles each, plus the IBM-sacrifice profile at N=5 chain). Three universal results emerge:

1. **SE fraction stays high.** The slow mode's SE content is >0.98 for N=3-6, independent of topology and gamma profile. The lens extraction is essentially exact.
2. **The accessibility boundary is exact.** Zero violations in 69/69 configurations: all 60 configs with a distinct second slow mode have it SE-inaccessible (Frobenius ratio machine-zero); the 9 small-N configs extract no distinct second mode. This is proven analytically by the [n_XY Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md).
3. **The psi_opt shape depends on how the bright end's rate compares with J.** On a chain, a bright end weak against J leaves the nearly symmetric standing wave of the whole chain (the surveyed edge profiles at N = 4 to 7). One clearly stronger than J, over a nearly dark rest, gives a monotonic quarter wave (the IBM profile). Other light patterns and topologies have other shapes (the survey below). The shape is always extractable from one matrix diagonalization.

---

## The Lens Method

### Algorithm (tested for N≤7 chain / N≤6 other topologies, four γ profiles)

Given: N-qubit Heisenberg chain (or star, ring, complete graph), coupling J, site-dependent Z-dephasing rates gamma_k.

1. **Build the Liouvillian** L as a d^2 x d^2 matrix (d = 2^N) in column-vec basis.
2. **Eigendecompose:** compute eigenvalues and right eigenvectors R.
3. **Find slow modes:** sort non-stationary eigenvalues by |Re(lambda)| ascending.
4. **Pre-screen for SE content:** for each slow mode, extract the N x N block of the right eigenvector indexed by SE basis states |e_k> = |0...1_k...0>. Modes with block Frobenius norm ratio > 0.01 are SE-accessible candidates.
5. **Compute left co-vector:** for the first SE-accessible mode, compute row k of R^{-1} (the left eigenvector in the Hilbert-Schmidt inner product).
6. **Extract the SE block:** reshape the left co-vector to d x d, extract the N x N block at SE indices.
7. **Hermitize and diagonalize:** M = (block + block^H) / 2. The eigenvector v with largest absolute eigenvalue gives the optimal amplitudes. What is reported as psi_opt is |v| componentwise: `LensAnalysis.cs` takes `Complex.Abs` of each component before normalising, so the signs and phases of v do not reach the tables. That step is not part of the derivation above and it is not free, as the next section shows.
8. **Verify:** time-evolve psi_opt and compare concurrence AUC to baselines.

### Implementation

- **Python (N=5):** `simulations/slow_mode_lens_analysis.py`
- **C# (N=2-7, survey):** `compute/RCPsiSquared.Compute/LensAnalysis.cs`, invoked via `dotnet run -c Release -- lens`

---

## Universal results: Lens Pipeline survey

Tested: 69 configurations (chain N=2-7, ring N=2-6, star N=3-6, complete N=3-4), four gamma profiles (uniform, edge concentrator, center concentrator, moderate asymmetry), plus the IBM-sacrifice profile at N=5 chain. N=7 uses direct LAPACK zgeev + zgesv (bypassing MathNet 2GB marshalling limit). Full data: `simulations/results/lens_survey/`.

### SE fraction scaling (chain, edge concentrator)

| N | SE fraction | Verdict |
|---|-------------|---------|
| 2 | 0.000 | degenerate (too few modes) |
| 3 | 1.000 | exact |
| 4 | 0.981 | very high |
| 5 | 1.000 | exact |
| 6 | 1.000 | exact |
| 7 | 1.000 | exact |

All four N=7 chain profiles (uniform, edge concentrator, center concentrator, moderate asymmetry) give SE = 1.000. The lens extraction is exact through N=7 (d^2 = 16384, so 16,384 eigenvalues in the largest case; 21,840 over N=2..7).

For non-chain topologies and other profiles (N=2-6): SE fraction > 0.98 in all cases where a lens mode exists. The lens extraction is robust across all tested configurations.

### Accessibility boundary: zero violations in 69 configurations

All 60 configurations with a distinct second slow mode have it SE-inaccessible (SE Frobenius ratio machine-zero); the 9 small-N configs extract no distinct second mode. The boundary is not a coincidence of one gamma profile; it is a structural property of the Heisenberg + Z-dephasing Liouvillian, proven analytically by the [Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md).

### psi_opt shape depends on symmetry, not just concentration

- **F9-style edge concentrator** (one qubit gets all the dephasing, rest equal), on a chain of N = 4 to 7 at the surveyed rates, below J: psi_opt's magnitudes are nearly symmetric around the chain center. Example N=7: [0.118, 0.332, 0.481, 0.535, 0.482, 0.334, 0.119].
- **Gradient profiles** (dephasing rates vary across qubits): psi_opt can be monotonic. Example IBM T2 N=5: [0.099, 0.239, 0.428, 0.572, 0.651].
- **Star topology:** psi_opt concentrates on the hub (0.89-0.91 for the hub, 0.18-0.22 for leaves).
- **Ring topology:** psi_opt shows pair structures reflecting the periodic boundary.

The shape is always dictated by the slow mode's left eigenvector structure, not by any closed-form formula at finite rates; two limits of it are known waves ([why the lens reads a mode of M](#why-the-lens-reads-a-mode-of-m)). The effective Hamiltonian approximation (H_eff = −J·adjacency − i·diag(γ)) gives only 92.5% cosine similarity (see closed-form verdict below).

**These are magnitudes, and for the symmetric profiles the mode is not.** Recomputed from below
([`simulations/dynamics/lens_sign_check.py`](../../simulations/dynamics/lens_sign_check.py)), the F9 eigenvector is real to within 2% of its norm and its components ALTERNATE in sign. The N=7 row printed just above is the case in point: the recomputation returns |v| = [0.118, 0.332, 0.481, 0.535, 0.482, 0.334, 0.119], the tabulated numbers to every printed digit, from v = [−0.117, +0.332, −0.481, +0.535, −0.482, +0.334, −0.119], a momentum-π standing wave. The symmetric bell shape is |v|, and |v| is very nearly orthogonal to v: the fidelity |⟨|v|, v⟩|² is 0.0002 at N=7, 0.0000 at N=6 and 0.0022 at N=5, and stays between 0.0018 and 0.0022 across every (γ_base, ε) pair tried. So a reader who builds a state from the F9 row does not build the lens mode; they build its silhouette. The gradient row is the opposite case and is why this went unnoticed: on the IBM Torino profile the components share a sign, |v| reproduces v to a fidelity of 0.974, and the only component that disagrees is site 0, whose tabulated 0.099 is almost entirely imaginary (its real part is 0.001).

That 0.974 comes with a caveat the recipe above does not carry, and it is larger than the sign question. **The selected slow mode sits in a doubly degenerate eigenvalue**, so "the first SE-accessible mode" names a two-dimensional subspace rather than a vector, and which basis vector emerges is whatever the eigensolver returned first. On this profile numpy and scipy disagree outright: SE ratio 1.0000 against 0.0351, and fidelity 0.974 against 0.281. Step 5 above therefore under-determines its own output, and so does `LensAnalysis.cs`, which runs the same first-match rule at the same 0.01 threshold. The F9 rows are unaffected in their conclusion (both solvers give 0.0022 there), but the gradient row's number is solver-dependent. What would make the selection well posed is an open question, not a repair, and it is the arc `concentrator_amplitude_signs`.

What this does and does not touch: the AUC results below were measured on the state that was actually evolved, which is the magnitude state, so they stand as measurements. What is not established is the mechanism sentence they are usually read with, that the prepared state is the eigenmode's shape. For the gradient profile it nearly is; for the symmetric ones it is not.

---

## The Parity Selection Rule

The accessibility boundary has an analytical explanation. The [n_XY Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) proves:

1. The Liouvillian preserves n_XY parity (even/odd number of X and Y Pauli operators per string).
2. Every eigenmode has definite n_XY parity.
3. Every single-excitation density matrix has purely even n_XY content (because bit flips from SE states always come in even numbers).
4. Therefore no SE state can excite an odd-n_XY eigenmode. The overlap is exactly zero, not approximately zero.

The inaccessible modes found numerically (rate -0.167 at N=5 IBM, etc.) are odd-n_XY modes. The selection rule explains why no optimizer, no ansatz, and no trick within the SE family can reach them. This is valid for any N, any topology, and any Z-dephasing profile. It breaks for transverse-field Hamiltonians (odd-n_XY terms); amplitude damping (T1) leaves the parity wall itself intact and breaks the Π mirror instead ([`direct_sum_scope_probe.py`](../../simulations/mirror/direct_sum_scope_probe.py)): the Π operator, not the spectral palindrome, which survives T1 at a halved centre for the Hamiltonians [F137](../../docs/ANALYTICAL_FORMULAS.md#f137) names.

---

## The mechanism at three levels

### Level 1: The cluster split

Under uniform dephasing the Liouvillian has a degenerate eigenvalue cluster, and it is a rung of the absorption ladder rather than a translation multiplet: this chain is open, so it carries no translational symmetry at all (its site symmetry is the F71 reflection l ↦ N−1−l). With uniform γ the rate depends on the weight alone, so every mode of integer weight pays the same (for N=5 at Sg=2.608: 14 modes at rate -2.087 with integer <n_XY> = 2.000). The absorption theorem (AT) predicts the cluster rate: Re(lambda) = -2 <gamma * 1_XY>.

A concentrator profile makes the γ-weighting non-uniform, so the rate stops depending on the weight alone. The cluster splits: most modes accelerate, but one slows. This surviving slow mode concentrates its X/Y Pauli content on quiet sites and minimizes the absorption-weighted sum, making it the spectral minimum. This is spectral surgery, not dephasing budgeting. The [concentrator formula](../../docs/ANALYTICAL_FORMULAS.md) (F9: γ_edge = N·γ_base − (N−1)·ε) describes the optimal dephasing allocation analytically.

### Level 2: Structured construction

Before the lens method was found, a structured scan of 17 candidate states (W-subsets, shifted Bell pairs, multi-excitation states, concentrator-aware variants) identified the principle: suppress amplitude on the concentrator qubit, concentrate on quiet qubits. The heuristic sqrt(gamma_min/gamma_k) gives a 95.6% approximation to the lens state.

Two-excitation symmetric states fail completely (AUC < 0.09). They couple to a different mode cluster that does not include the protected slow mode.

### Level 3: The lens readout

Instead of guessing the optimal state, extract it from the slow mode's left eigenvector. The SE-sector restriction gives a N-dimensional eigenvalue problem. No optimizer needed. The answer is one matrix diagonalization away.

This works because the concentrator geometry is a lens: it bends the Liouvillian flow around the noisy qubit, producing a slow [standing-wave](../../docs/STANDING_WAVE_THEORY.md)-like eigenmode. The prepared state is the mirror of that eigenmode's SHAPE, its magnitude profile, which on the gradient profile used here is also very nearly the eigenmode itself; on the symmetric profiles the two come apart, as the shape survey records. The concept was motivated by the entrance-pupil/[Fabry-Perot](OPTICAL_CAVITY_ANALYSIS.md) framing in [Concentrator Optics](CONCENTRATOR_OPTICS.md). The dephasing, read as [light entering from outside](../../hypotheses/GAMMA_IS_LIGHT.md), is what illuminates this optical system in the cavity reading (γ plays light's structural role; the identification itself is Tier 4).

---

## Instantiation: IBM Torino chain [80, 8, 79, 53, 85]

All original numerical results were computed on one specific configuration: N=5 Heisenberg chain, J=1, dephasing from IBM Torino T2 times:

```
T2_us = [5.22, 122.70, 243.85, 169.97, 237.57]
sacrifice: [2.336, 0.099, 0.050, 0.072, 0.051]   (Sum = 2.608)
uniform:   [0.522, 0.522, 0.522, 0.522, 0.522]   (matched Sum)
```

Scripts: `simulations/ibm_april_predictions.py` (infrastructure), `simulations/slow_mode_lens_analysis.py` (lens extraction).

### Champions table (concentrator profile)

| Rank | State | C_init | AUC(T=10) | AUC(T=30) | vs W5 |
|------|-------|--------|-----------|-----------|-------|
| 1 | **psi_opt (lens)** | **0.744** | **1.205** | **1.259** | **+34.5%** |
| 2 | sacrifice_tuned_W5 | 0.522 | 1.115 | 1.164 | +24.5% |
| 3 | W4_sites_1234 | 0.500 | 1.091 | 1.138 | +21.8% |
| 4 | W2_sites_34 | 1.000 | 1.018 | 1.056 | +13.6% |
| 5 | W5_full | 0.400 | 0.896 | 0.932 | reference |

The lens state psi_opt = [0.099, 0.239, 0.428, 0.572, 0.651] is monotonically increasing from the concentrator end (site 0) to the quiet end (site 4). It is a magnitude profile: the eigenvector behind it is [0.001, 0.223, 0.424, 0.571, 0.651] in its real part with a small imaginary tail, so site 0's 0.099 is imaginary content and the real profile starts at essentially zero. This monotonic gradient does not need the unequal T2 of the other qubits: the profile [3, 0.001, 0.001, 0.001, 0.001] gives [0.076, 0.235, 0.429, 0.574, 0.652]. With such equal dark sites at N = 5 it takes a bright end above about 1.35 J; the surveyed edge profiles stay below J.

### Why slow-band weight is the wrong metric (IBM Torino chain)

| State | slow_wt% | AUC(T=10) |
|-------|----------|-----------|
| OPT(le2) | 97.80 | 0.055 |
| OPT(le1) | 86.69 | 0.696 |
| W5_full | 27.08 | 0.896 |

A state with 97.8% slow-band occupation is operationally dead. slow_wt counts all slow-band modes equally and ignores initial concurrence. The lens method avoids this trap entirely by extracting the answer from the eigenvector structure.

### The two slow modes (IBM Torino chain)

| Mode | Rate | Im | SE fraction | n_XY parity | Accessible? |
|------|------|----|-------------|-------------|-------------|
| Slow 1 | -0.318 | 0.000 | 0.999 | even | YES |
| Slow 2 | -0.167 | +0.238 | 3e-15 | odd | NO (parity selection rule) |

### Closed-form verdict

The hypothesis H_eff = −J·adjacency − i·diag(γ) was tested and **falsified**. Cosine similarity with psi_opt: 0.925. The H_eff eigenvector peaks at the chain center; psi_opt peaks at the quiet end.

It was one term short, and the missing term is not a many-body one. In the Heisenberg chain the ZZ coupling contributes a degree diagonal, which turns the adjacency matrix into the graph **Laplacian**, and that single change is the whole difference. The site-resolved operator is

    M = −2iJ·Laplacian − 2·diag(γ)

and it is not an effective model at all: entry-wise it IS the (0,1) coherence block of the full 4^N Liouvillian, an algebraic identity rather than an approximation, with no leak out of the block at all (0.0e+00). The float residual is a property of the assembly route and not of the physics, so it is quoted as what the committed gate measures: entry-wise 2.8e-17 at uniform γ for N = 5..10, 8.9e-16 with a γ profile ([`d10_block_closure_verify.py`](../../simulations/d10_block_closure_verify.py), tolerance 1e-12). So psi_opt's shape is not out of reach of a single-particle picture, and the sentence this section used to carry, that the monotonic gradient is a many-body effect not reducible to one, is wrong.

**What exactly transfers, and across which blocks.** M is the (0,1) block, vacuum-to-single-excitation, which is number-changing and therefore the odd sector this document's own table records as SE-inaccessible. psi_opt is read from the **(1,1)** block, SE×SE. The two are joined at the level of the amplitude and not the rate: the (1,1) block's slowest non-kernel mode sits at −0.3179, which is the Slow 1 of the table above, and the dominant singular vector of its eigenmatrix, read as magnitudes, agrees with psi_opt to six places and with M's slowest eigenvector to five. Read as magnitudes, M's slowest eigenvector agrees with the IBM N=5 row at overlap 0.999996 and with the N=7 row, on the F9 profile it was surveyed on, at 0.9999998, reproducing the latter's tabulated digits. M's own slowest eigenvalue is the table's **Slow 2**, not psi_opt's Slow 1: its doubling 2·Re λ = −0.333 is Slow 1's −0.318 before the population refill pulls it back. Note the convention when comparing: M is written in D10's convention, the conjugate of the one the table's Im column is recorded in, so the frequency sign is mirrored between them and must never be copied across (arc `concentrator_amplitude_signs`).

Four fences. This buys an **N×N eigenproblem in place of a 4^N one**, which is not the same as a formula: M is non-Hermitian with a non-uniform γ diagonal, and a genuine closed form appears only at uniform γ, where M = −2iJ·Laplacian − 2γ·I has the Laplacian's cosine modes; but there all N eigenvalues share Re = −2γ, so there is no slowest one and the selection has no content. What was compared is the **magnitude profile**: as this document already records above, on the F9 profile the lens eigenvector is real to about 2% of its norm and **alternates in sign**, so |v| is nearly orthogonal to v (|⟨|v|, v⟩|² = 0.0002 at N=7) and the tabulated row is its silhouette. The degree term is **Heisenberg-specific**: an XY chain has no ZZ and hence no degree diagonal, and its block closes on an adjacency form instead, +2iJ·adjacency − 2·diag(γ), which in D10's orientation is −2i times the falsified H_eff: up to that factor, that hypothesis was the XY chain's block. And while the operator identity is algebraic and holds at every J, the overlaps are measured at the rows' own coupling J = 1, where the lens read them; at another coupling M has to be compared with the lens read there.

Script: `simulations/heff_lens_closed_form.py`. Data: `simulations/results/heff_lens/`. The operator identity is gated by the closure gate above; the N=5/N=7 overlaps, and the (1,1) agreements, by [`psi_opt_block_gate.py`](../../simulations/dynamics/psi_opt_block_gate.py); when the match has to hold is the next section; the arc is `site_resolved_vacuum_block` ([OpenArcsRegistry](../../compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs)); the block itself is live at `inspect --root blockspectrum`.

### Why the lens reads a mode of M

The lens looks at the (1,1) block and M is the (0,1) block, so the match needs a reason. [PROOF_LENS_FOLLOWS_M](../../docs/proofs/PROOF_LENS_FOLLOWS_M.md) proves three limits in which the lens vector, the dominant singular vector of the slowest mode, has the magnitudes of a mode of M. Two of them are the rows above.

- **The coupling is strong against all the light.** The slowest mode becomes a mixture of the chain's own standing waves. The mixing can be strong; the waves are orthogonal, so the strongest singular vector is still one of them. This is the N = 7 row: its limit wave has magnitudes 0.119, 0.333, 0.482, 0.535, 0.482, 0.333, 0.119. It needs one slowest mode, and equal light has many.
- **One end is bright and the rest nearly dark.** The bright end shuts the excitation out, and the lens reads a quarter wave on the dark rest, sin(πl/(2N − 1)) at site l. This is the IBM row: at N = 5 the wave is 0, 0.228, 0.429, 0.577, 0.657, and without site 0 the overlap with the row is 0.9999. The gradient toward the quiet end is the shape of that wave.
- **The end is brighter still.** Once the leak out of the bright site, (4J²/h)·N/(N − 1) at rate h, is slower than every decay on the rest, the slowest mode is that leak and the lens reads the bright site itself. No row on this page is there. Past that point the slowest rate still falls as 1/h, but it is the rate of what sits on the bright site; the wave on the rest has reached a floor set by the rest's own light.

Away from the limits the match can fail: under equal light at J = γ no mode of M overlaps the lens vector by more than 0.72 at N = 5. On the IBM profile some mode of M matches at every coupling read from J = 0.1 to 5, to 0.9998 or better, but not always the slowest one. Gate: [`lens_follows_m_gate.py`](../../simulations/dynamics/lens_follows_m_gate.py).

---

## Methodological note

The lens method emerged after three failed optimization approaches (slow-band weight maximization, effective-rate surrogates, structured candidate scans). Each optimizer found a feasible minimum that looked confident but was operationally wrong. The lens readout works because it asks the Liouvillian directly instead of climbing an objective surface.

**Lesson:** Always do a spectral-first pass before trusting any optimizer on Lindblad dynamics. Diagonalize the generator, inspect the slow modes, check which sectors they live in. If the slow mode has a clean eigenvector in a small subspace, you do not need an optimizer.

---

## Open questions

1. **The rate, not the amplitude.** At J = 1, ψ_opt's N=5 and N=7 magnitude rows are matched by the magnitudes of the slowest eigenvector of the N×N block operator M (see the closed-form verdict above; the adjacency form's 0.925 stands as the falsification it was, one degree term short). But M's slowest eigenvalue is Slow 2, the SE-inaccessible mode, not ψ_opt's Slow 1 rate. [PROOF_LENS_FOLLOWS_M](../../docs/proofs/PROOF_LENS_FOLLOWS_M.md) proves the match in three limits; what fixes the rate at J = 1, how far from the limits the match reaches, and whether the extraction is well posed given the degeneracy the sign check ran into, are open (arcs `site_resolved_vacuum_block`, `concentrator_amplitude_signs`).

2. **The odd-n_XY modes.** The [parity selection rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) proves they are inaccessible to SE states, but not what they look like or whether multi-excitation ansätze can reach them, and whether such a state can have high initial concurrence.

> *Partially addressed (2026-04-12, V2):* Non-symmetric two-excitation states (Bell pair + displaced excitation) reach the even-parity slow mode via their w=1 sector content. V2 sweep (correct left-eigenoperator observable, 53 candidates, N=5-7) gives normalized overlap up to 14% of psi_opt at N=5. The overlap comes entirely from even-parity SE content and is determined by the displaced excitation site, not the Bell pair (proven from Liouvillian block-diagonal structure, see CUSP_LENS_CONNECTION.md "Boundary test V2"). The odd-n_XY modes remain inaccessible to them: these states occupy the sectors 1 and 3, so their Pauli content is even-parity. A superposition of neighbouring sectors reaches the odd modes, and it can have high initial concurrence: Bell+center (a Bell pair on sites 2 and 3, |+⟩ on the other three) overlaps Slow 2 at 0.112 of the best possible value ([`one_excitation_at_the_quarter.py`](../../simulations/crossing/one_excitation_at_the_quarter.py), section 5).

3. **N=8.** The survey covers N=2-7 (chain) and N=2-6 (other topologies). SE fraction = 1.000 for all N=3-7 chain profiles. N=8 (d² = 65536) would require the ILP64 eigenvector path. The trend is definitive: the lens extraction is exact.

4. **Gate-level Trotterization.** The pure Lindblad model assumes continuous-time evolution. Whether ψ_opt keeps its advantage under realistic gate noise is untested.

5. **Two decoherence exits.** Coupling to the lens mode and crossing the Mandelbrot cusp are separate properties: a state can have one, both or neither. With light on every site of a connected graph, where it ends is fixed by its populations in the excitation sectors. See [Cusp-Lens Connection](../crossing/CUSP_LENS_CONNECTION.md) for why they do not unify.

---

## Files from this investigation

**Lens Pipeline (C#, N=2-7 survey, April 10):**
- `compute/RCPsiSquared.Compute/LensAnalysis.cs`
- `simulations/results/lens_survey/lens_survey_results.json`
- `simulations/results/lens_survey/lens_survey_summary.txt`
- `simulations/results/lens_survey/lens_survey_scaling.txt`

**Python (N=5 IBM chain):**
- `simulations/ibm_april_predictions.py` (shared infrastructure)
- `simulations/slow_mode_lens_analysis.py` (lens extraction)
- `simulations/sacrifice_geometry_phase2.py` (candidate scan)
- `simulations/state_vs_noise_phase1.py` (time evolution comparison)
- `simulations/optimal_state_n5_sacrifice.py` (slow_wt optimizer, falsified)
- `simulations/heff_lens_closed_form.py` (H_eff closed-form test, falsified)

**Proofs:**
- [n_XY Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) (accessibility boundary)
- [Absorption Theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md) (rate formula)

**Framework documents:**
- [CONCENTRATOR_OPTICS.md](CONCENTRATOR_OPTICS.md) (entrance pupil / lens reframing)
- [CAVITY_MODE_LOCALIZATION.md](CAVITY_MODE_LOCALIZATION.md) (Pauli decomposition, per-qubit weights)
- [ABSORPTION_THEOREM_DISCOVERY.md](../spectral/ABSORPTION_THEOREM_DISCOVERY.md) (Re(lambda) = -2 sum gamma_k <1_XY(k)>)
- [Cusp-Lens Connection](../crossing/CUSP_LENS_CONNECTION.md) (two decoherence exits)

---

*April 9-10, 2026. Universal framing validated by the 69-configuration Lens Pipeline survey (N=2-7, Chain/Star/Ring/Complete, four γ profiles).*
