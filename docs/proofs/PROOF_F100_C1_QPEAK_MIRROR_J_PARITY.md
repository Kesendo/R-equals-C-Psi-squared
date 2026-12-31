# PROOF F100: F71 c₁/Q_peak bond-mirror deviation is exactly odd in the F71-anti-palindromic J (observable-side twin of F92)

*(Cross-note 2026-07-16: this oddness is the odd cell of the mirror's order-sorting
law, [PROOF_MIRROR_ORDER_SORTING](PROOF_MIRROR_ORDER_SORTING.md); F92's invariance is
the same mirror's even cell. One mirror, two orders.)*

**Status:** Tier 1 derived (algebraic R-equivariance argument on the PROOF_C1 apparatus + numerical empirical witnesses for c₁ and Q_peak, c₁ oddness residuals ≤ 5e−9, Q_peak oddness residuals ≤ 1e−11 on the fixed-t = t_peak reading)
**Date:** 2026-05-20; 2026-05-21 (κ section, Q_peak witness); 2026-12-28 (κ_b computed as the slope at s = 0)
**Authors:** Thomas Wicht, Claude (Anthropic)
**Typed claim:** [`C1QPeakMirrorJParity.cs`](../../compute/RCPsiSquared.Core/F71/C1QPeakMirrorJParity.cs)

---

## Abstract

F71 says that under palindromic bond couplings, the closure-breaking coefficient c₁ and the Q_peak observable behave symmetrically across the chain mirror: site i swaps with site N−1−i, bond b with bond N−2−b, and the values agree. What happens when the couplings are NOT palindromic? F71 must break somehow; the question is how, and whether the break has a clean structural shape.

The answer is the cleanest possible odd-function form. Split J into its palindromic part and its anti-palindromic part (the asymmetric direction). The F71 bond-mirror deviation D(b) := c₁(b) − c₁(N−2−b) is exactly odd in the anti-palindromic component, at fixed palindromic part, to all orders in the Taylor expansion. For palindromic J the deviation vanishes identically; for asymmetric J it grows, in general, linearly in the asymmetry to leading order, with no quadratic or higher even-power admixture. The breakdown is graceful, not catastrophic.

The proof is a single R-equivariance argument applied to the original closure-breaking-coefficient apparatus. The start is asked to differ from its mirror image at most by unitaries on the single sites, which neither the light nor any bond notices, whatever the profile J, and which per-site purity does not see; the partial-trace-under-reflection lemma carries the rest. Together they exchange c₁(b) and c₁(N−2−b) under J ↔ mirror(J). That turns the sign of the deviation, so it is odd in the anti-palindromic component.

The identical conclusion holds for the F86c per-bond Q_peak observable, by the same R-equivariance argument on its construction. F100 is the observable-side twin of F92: F92 says the diagonal-block spectrum depends only on the palindromic part (anti-palindromic J is invisible to the diagonal-block eigenvalues); F100 says the bond-mirror deviation vanishes for palindromic J and is exactly odd in the anti-palindromic part (its magnitude also carries J_sym, see the κ section). Together they account for the full split. The two diagonal blocks do not see the asymmetry; the bond-mirror deviation is born of it: vanishing without it, odd in it. L's own eigenvalues do move; as a set they are even in J_anti ([F92](PROOF_F92_BOND_ANTI_PALINDROMIC_J.md), "What this is NOT").

## Statement

For an N-qubit XY chain with uniform Z-dephasing, a bond-coupling profile J = (J_0, ..., J_{N−2}) and a start that is reflection-symmetric in the sense of [the c₁ proof](PROOF_C1_MIRROR_SYMMETRY.md) (ψ_k + vac for c₁, the Dicke state for Q_peak), the F71 bond-mirror deviation of the closure-breaking coefficient c₁ (and of the F86c per-bond Q_peak observable),

    D(b) := c₁(b) − c₁(N−2−b),

is an **exactly odd function** of the F71-anti-palindromic component of J. It is the observable-side twin of F92 (the spectrum-side statement).

For palindromic J the deviation vanishes identically: D(b) = 0 for every bond b, however non-uniform the palindromic part of J is. F71 does not need uniform J; a palindromic one is enough. The non-uniform breakdown is therefore graceful (leading-order linear in the asymmetry), not a hard violation.

The identical conclusion holds for the F86c per-bond Q_peak observable K_b(Q, t): ΔQ_peak(b) is odd in J_anti and zero for palindromic J, for every reading of Q_peak off K_b that treats all bonds alike, the fixed-t slice and F86's envelope max_t |K_b| alike. J is here the fixed shape that Q multiplies, so that a profile and its mirror image are read on the same axis Q.

## The J_sym / J_anti structure

The F71 chain-mirror R maps site i ↔ N−1−i, hence bond b ↔ N−2−b. Write the mirrored profile

    F71(J)_b := J_{N−2−b}.

Decompose J into its F71-palindromic and F71-anti-palindromic components,

    J = J_sym + J_anti,
    J_sym  := (J + F71(J)) / 2     (F71-palindromic:      F71(J_sym)  =  J_sym),
    J_anti := (J − F71(J)) / 2     (F71-anti-palindromic: F71(J_anti) = −J_anti).

This is the same orthogonal split that F92 uses on the spectrum side. There the J_anti component is the *invisible* direction: the diagonal-block eigenvalue multiset depends only on J_sym. F100 is the complementary face: the c₁/Q_peak bond-mirror deviation **vanishes for palindromic J and is exactly odd in J_anti** (its leading magnitude κ also depends on J_sym; see the κ section).

c₁(b; J) is the EQ-018 closure-breaking coefficient at bond b for base profile J (see [c₁ mirror symmetry](PROOF_C1_MIRROR_SYMMETRY.md)). The asymmetry of a bond pair is the difference B_b = J_b − J_{N−2−b} = 2(J_anti)_b; F100 says D(b) is leading-order linear in these differences, that of its own pair and, from N = 5 on, those of the other pairs.

## Algebraic proof

### Step 1. F71-conjugation parity of c₁

The superoperator R_sup(·) = R(·)R satisfies

    R_sup · L(J) · R_sup = L(F71(J)),

because R relabels the coupling at bond b to bond N−2−b. The start obeys R · ρ₀ · R = U · ρ₀ · U† with U a product of single-site unitaries, and conjugation by U commutes with every XX+YY bond term and with the dephasing (for ψ_k + vac, U = I or ∏_i Z_i), so it is a symmetry of L(J) for every profile J. Per-site purity does not see such a U. So the PROOF_C1 apparatus, with its partial-trace-under-reflection lemma, carries through unchanged for a non-uniform base profile, yielding R-equivariance of the entire c₁ pipeline:

    c₁(b; J) = c₁(N−2−b; F71(J)).

For palindromic J (F71(J) = J) this is exactly PROOF_C1's c₁(b) = c₁(N−2−b).

### Step 2. Oddness via the J_sym / J_anti split

With D(b; J) := c₁(b; J) − c₁(N−2−b; J), apply Step 1 with b → N−2−b: c₁(N−2−b; J) = c₁(b; F71(J)). Hence

    D(b; J) = c₁(b; J) − c₁(b; F71(J)).

Evaluating D at the mirrored profile:

    D(b; F71(J)) = c₁(b; F71(J)) − c₁(b; F71(F71(J)))
                 = c₁(b; F71(J)) − c₁(b; J)
                 = −D(b; J).

Since F71(J) = J_sym − J_anti, in (J_sym, J_anti) coordinates:

    D(b; J_sym, −J_anti) = −D(b; J_sym, J_anti).

D is exactly odd in J_anti at fixed J_sym, to all orders. ∎

### Consequences

- **Palindromic survival:** J_anti = 0 ⟹ D = −D ⟹ D = 0. The F71 c₁/Q_peak bond-mirror holds for **every** palindromic J, however non-uniform J_sym is; uniform is merely the simplest palindromic profile. Palindromic is enough, not necessary: D can vanish at other J as well (the κ section has a case).
- **Graceful breakdown:** the Taylor series of D in J_anti has odd powers only, so D(b) is leading-order linear in the asymmetries J_b' − J_{N−2−b'} = 2(J_anti)_b' of all bond pairs. Graceful, not a hard violation.
- **J_sym-dependence (Tier 2 empirical):** the leading coefficient κ_b is twice the derivative of c₁(b) along J_anti, taken at J_sym, and generically depends on J_sym. The parity argument fixes the oddness, NOT the coefficient. No closed form for κ_b is held; see the section "The leading coefficient κ" below.
- **Q_peak:** the identical R-conjugation argument applies to F86c's per-bond Hellmann-Feynman response K_b(Q, t) := 2 Re⟨ρ(t)|S|∂ρ/∂J_b⟩ (defined operationally in the Q_peak empirical witness below), built R-equivariantly: K_b(Q, t; J) = K_{N−2−b}(Q, t; F71(J)), so ΔQ_peak(b) := Q_peak(b; J) − Q_peak(N−2−b; J) is odd in J_anti, zero for palindromic J. Both c₁ and Q_peak are numerically witnessed (see Empirical witness).

## Empirical witness

### c₁ (closure-breaking coefficient)

Witness script: [`simulations/f71_nonuniform_j_verification.py`](../../simulations/f71_nonuniform_j_verification.py). c₁ is extracted via the α-rescaling pipeline on per-site purity, probe states ψ_1+vac and ψ_2+vac. The base profile J = J_sym + s·J_anti_dir is swept over s ∈ {0, ±0.04, ±0.08, ±0.12} with a linear-ramp J_anti direction, across 4 palindromic J_sym profiles (uniform 0.8 / 1.0 / 1.2 plus one non-uniform palindromic "valley"). The propagation runs in the (N+1)²-dimensional sector the probe states live in, which is no truncation: the script's Gate 1 compares its generator with the slice of the full 4^N Liouvillian at N = 3 and 4.

| N | palindromic survival max\|D(s=0)\| | oddness max\|D(+s)+D(−s)\| | typ \|D\| at max s |
|---|---|---|---|
| 3 | 1.1e−10 | 4.9e−11 | 0.54 |
| 4 | 6.3e−11 | 1.1e−9 | 0.99 |
| 5 | 8.4e−10 | 4.8e−9 | 4.05 |

Canonical record: [`simulations/results/f71_nonuniform_j_verification/summary_N3_4_5.json`](../../simulations/results/f71_nonuniform_j_verification/summary_N3_4_5.json). Even-power coefficients (constant and quadratic, from a cubic fit of D vs s) are below ~1.1e−7 (quadratic peak at N=5), confirming only odd powers survive; the residual quadratic at N=5 reflects 1/s² fit conditioning over the wide ±0.12 sweep, not a structural even-power leakage (the direct oddness residual sits at 4.8e−9). N=3, 4, 5 verified; N=6 not required (three independent N suffice).

### Q_peak (per-bond resonance)

Witness script: [`simulations/f100_qpeak_nonuniform_j_verification.py`](../../simulations/f100_qpeak_nonuniform_j_verification.py). The F86c per-bond observable K_b(Q, t) = 2 Re⟨ρ(t)|S|∂ρ/∂J_b⟩ is read here as its fixed-t slice at the F86a EP time t_peak = 1/(4γ₀), where the secular term t·e^(−4γ₀t) of the two-level model's propagator at its exceptional point peaks. This witness's Q_peak(b) = argmax_Q |K_b(Q, t_peak)| is read on the window 0.6 ≤ Q ≤ 3.4, where |K_b| has a single peak on every bond read here, and parabola-refined on the grid. Further out |K_b| has more maxima. For some bonds and profiles one of them is higher than the one read here, and an argmax over a wider window can jump from one to another as the profile changes. It is its own observable: F86's Q_peak is the argmax over Q of the envelope max_t |K_b(Q, t)| (`ResonanceScan`), and the two differ in value. F100's parity covers both. The R-relabelling K_b(Q, t; J) = K_{N−2−b}(Q, t; F71(J)) holds at every t, so it holds for max_t as well, and D(b; J_sym, −J_anti) = −D(b; J_sym, J_anti) follows for the envelope reading by the same two lines; the Taylor statement needs a smooth reading, which the fixed-t slice is on this window. The non-uniform profile enters as a global multiplier on a fixed shape Ĵ: L(Q) = D + Σ_b (Q·γ₀·Ĵ_b)·M_H_b, with Ĵ(s) = Ĵ_sym + s·Ĵ_anti swept exactly as for c₁. A gate first checks the uniform-J F86c mirror Q_peak(b) = Q_peak(N−2−b) on this reading to ≤ 1.6e−12, a check of the mirror property of the block engine, not a comparison of values with a C# scan. The deviation D(b) = Q_peak(b) − Q_peak(N−2−b), taken on the F71 bond pairs, is then swept across c=2 (N=4, 5, 6) and a block-agnostic c=3 spot check (N=5):

| case | palindromic survival max\|D(s=0)\| | oddness max\|D(+s)+D(−s)\| | typ \|ΔQ_peak\| at max s |
|---|---|---|---|
| N=4, c=2 | 2.1e−13 | 1.5e−12 | 0.43 |
| N=5, c=2 | 3.1e−12 | 4.4e−12 | 0.40 |
| N=6, c=2 | 1.4e−12 | 7.3e−12 | 0.54 |
| N=5, c=3 | 3.9e−13 | 1.9e−12 | 0.34 |

Survival holds for the non-uniform palindromic "valley" profile as well as for uniform J; oddness and the even-power coefficients sit at floating-point zero against a real ΔQ_peak signal of order 0.4. The leading coefficient κ_b is again shape-dependent (over the seven bond pairs the relative spread between the uniform and valley J_sym shapes runs from 1.6% to 39%), as the κ section finds for c₁.

## Connection to F92

F92 and F100 are the two faces of the same J_sym / J_anti split, read on different observables of the same Liouvillian:

- **F92 (spectrum side):** the F71-refined diagonal-block eigenvalue multiset depends only on J_sym. J_anti is invisible to the diagonal-block spectrum; the breaking it induces sits in the F71-cross-blocks. F92 is the *invariance* statement: the two diagonal blocks do not see J_anti.
- **F100 (observable side):** the c₁/Q_peak bond-mirror deviation D vanishes for palindromic J and is an exactly odd function of J_anti (its leading magnitude κ still depends on J_sym; see the κ section). F100 is the *deviation* statement: the bond-mirror observable's asymmetry is born of J_anti and vanishes without it.

Together they account for the full split. The spectrum-side twin keeps J_anti out of the diagonal blocks; the observable-side twin localises the entire bond-mirror deviation in J_anti and proves it odd. On the palindromic orbit J_anti = 0 the deviation vanishes and F100 reduces to PROOF_C1's c₁(b) = c₁(N−2−b), now seen to hold for every palindromic J, not only uniform J.

## The leading coefficient κ: no closed form held

F100 fixes the *parity* of D(b) exactly: its Taylor series in J_anti has odd powers only (Tier 1 derived, above). It does not fix the *magnitude*. Writing the leading term

    D(b; s) = κ_b · s + O(s³)

with s the amplitude along a fixed anti-palindromic direction, κ_b is the slope of D at s = 0. The partner bond's c₁ moves by the same amount the other way, so κ_b = 2·∂c₁(b)/∂s. c₁ is itself the first-order answer to a change of one bond, which makes κ_b a mixed second derivative, in s and in J_b. No closed form for κ_b is held.

**Inherited from c₁.** κ_b is a derivative of c₁. The closure-breaking coefficient c₁ is bilinear in the initial state with a kernel K; EQ-018 was the dedicated search for K's closed form, and it closed only the endpoint bonds (via F73), leaving the interior open: "interior kernel values remain non-closed", "their closed form remains open". Operationally the c₁ the F100 pipeline uses is the LSQ α-rescaling fit on per-site purity ([c₁ mirror symmetry](PROOF_C1_MIRROR_SYMMETRY.md)), which EQ-018 found is "rational, not bilinear" and probe-specific, not a universal kernel entry. Either way no closed form for c₁ at an interior bond is held, so there is none to differentiate. None of this routes through F86's g_eff, the exceptional point, or the OBC sine-sum structure.

**What the values show.** The generator is linear in s and in J_b, so ρ and its derivatives by s, by J_b and by both solve one linear system, and to first order in the probed bond the α-fit is a projection. [`f100_kappa_perturbation_diagnostic.py`](../../simulations/f100_kappa_perturbation_diagnostic.py) computes κ_b from that at s = 0, with no step in s and no cubic fitted over a sweep, and checks it against D(b; s)/s at small s, and the c₁ it starts from against the witness's own pipeline (γ₀ = 0.05, the α-fit on the witness's sample times, one every 0.4 up to t = 20, and its four J_sym profiles):

| N | probe state | bond pair | J = 0.8 | J = 1.0 | J = 1.2 | valley |
|---|---|---|---|---|---|---|
| 3 | ψ_1+vac | (0, 1) | 5.388 | 3.310 | 2.266 | |
| 3 | ψ_2+vac | (0, 1) | 7.716 | 3.857 | 2.795 | |
| 4 | ψ_1+vac | (0, 2) | 5.271 | 4.930 | 3.069 | 2.768 |
| 4 | ψ_2+vac | (0, 2) | 7.183 | 4.892 | 3.180 | 2.792 |
| 5 | ψ_1+vac | (0, 3) | −21.648 | −6.904 | −3.479 | −15.109 |
| 5 | ψ_1+vac | (1, 2) | −32.909 | −14.854 | −9.034 | −16.758 |
| 5 | ψ_2+vac | (0, 3) | 27.830 | 24.010 | 16.622 | −2.359 |
| 5 | ψ_2+vac | (1, 2) | −146.071 | −84.577 | −55.484 | −80.290 |

(At N = 3 the valley is the uniform profile 1.2.) Over the three uniform couplings of the table |κ_b| falls in every row and keeps its sign. Neither holds in general: at N = 3, ψ_1+vac, it reads 5.39, 1.15, 3.31, 0.83, 2.27 at J = 0.8, 0.9, 1.0, 1.1, 1.2, and at N = 5, ψ_1+vac, bonds (0, 3), it goes from −1.11 at J = 1.6 to +0.81 at J = 2 (the script's mode `couplings`). Between a uniform chain and the valley the sign can turn as well. The largest relative spread over the profiles is 64% / 61% / 108% at N = 3 / 4 / 5. No law in the bond position or in N can be read off. The values belong to these sample times: on times forty times closer they change by up to 18 %, none in sign, and the spreads are 55% / 59% / 108% (the script's mode `times`).

The number the witness [`f71_nonuniform_j_verification.py`](../../simulations/f71_nonuniform_j_verification.py) prints and records as `kappa` is not this slope. It is the linear coefficient of one cubic fitted over its whole sweep, and at |s| = 0.12 D is no cubic any more: at N = 3, J = 0.8, ψ_1+vac, the recorded D/s is +1.38, −2.85 and −4.49 at s = 0.04, 0.08 and 0.12, against the slope 5.388, and in 6 of the 30 cases the fitted number has the other sign. The same example shows that D can vanish at an s other than 0.

**Same family as F86's g_eff; F89's closure does not rescue it.** κ_b is the same kind of object as F86's coupling g_eff: a non-primitive, bond-position-dependent residue downstream of a projection or fit (cf. [F86b obstruction](PROOF_F86B_OBSTRUCTION.md)). F89's path-polynomial closed form (Tier 1 derived) holds nothing for it: it is the weight of one locked mode of the uniform chain, in which neither J nor a bond occurs, while a per-bond coefficient is built from the matrix elements between different modes ([`f86_geff_via_f90_bridge_probe.py`](../../simulations/spectral/f86_geff_via_f90_bridge_probe.py)).

**Perturbation theory.** First-order data of L(J_sym) along J_anti do not hold κ_b. The shift ⟨W_s|V_L|M_s⟩ of every level that stands alone vanishes, because J_anti changes sign under the mirror and the modes at J_sym keep their parity; the mixing of the modes is there, but it is one derivative short. One order further the same route is exact: the linear system above is second-order perturbation theory in s and J_b. At that order the levels move as well. At N = 3 the coherences between one excitation and the vacuum have the levels −2γ₀ − iE with E = 0, ±√(J₀² + J₁²), and along J₀ = J − s, J₁ = J + s the outer two E have the mixed derivative ∓1/(√2·J) in s and J₀. So κ_b is not an effect of the eigenvectors alone.

**Methodological frame.** This is F100's instance of the lesson that what survives a closed-form effort is the symmetry, not the number ([`ON_THE_Q_AXIS_AND_THE_PTF_LESSON`](../../reflections/ON_THE_Q_AXIS_AND_THE_PTF_LESSON.md)): F100's parity, D odd in J_anti, is the Tier-1-derived symmetry that survived; κ_b is the number that, by construction, is the residue. κ_b stays Tier 2 empirical.

## Anchors

- Typed claim: [`C1QPeakMirrorJParity.cs`](../../compute/RCPsiSquared.Core/F71/C1QPeakMirrorJParity.cs) (Tier1Derived; static helpers `PalindromicComponent`, `AntiPalindromicComponent`, `PalindromicDeviation`, `IsPalindromic`).
- Source proof for the uniform-J base case: [c₁ mirror symmetry](PROOF_C1_MIRROR_SYMMETRY.md).
- Spectrum-side twin: [F92 bond anti-palindromic J](PROOF_F92_BOND_ANTI_PALINDROMIC_J.md).
- F86c per-bond Q_peak mirror (uniform J): [F86c F71 mirror](PROOF_F86C_F71_MIRROR.md).
- Empirical witnesses: [`simulations/f71_nonuniform_j_verification.py`](../../simulations/f71_nonuniform_j_verification.py) (c₁), [`simulations/f100_qpeak_nonuniform_j_verification.py`](../../simulations/f100_qpeak_nonuniform_j_verification.py) (Q_peak).
- F-entry: [F100 in Analytical Formulas](../ANALYTICAL_FORMULAS.md).
- Inventory: [`docs/SYMMETRY_FAMILY_INVENTORY.md`](../SYMMETRY_FAMILY_INVENTORY.md).
