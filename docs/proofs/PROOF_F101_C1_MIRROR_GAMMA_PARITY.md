# PROOF F101: F71 c₁ bond-mirror deviation is exactly odd in the F71-anti-palindromic γ (observable-side twin of F91)

**Status:** Tier 1 derived (algebraic R-equivariance argument on the PROOF_C1 apparatus + numerical witness, residuals ≤ 5e-9)
**Date:** 2026-05-21; 2026-12-30 (Q_peak, read on the mean rate)
**Authors:** Thomas Wicht, Claude (Anthropic)
**Typed claim:** [`C1MirrorGammaParity.cs`](../../compute/RCPsiSquared.Core/F71/C1MirrorGammaParity.cs)

---

## Abstract

F100 closed the bond-mirror deviation in the J direction: for the closure-breaking coefficient c₁ and for the Q_peak observable it is exactly odd in the anti-palindromic part of the bond couplings. F101 asks the same question on the orthogonal axis. What happens when the per-site Z-dephasing rates are not palindromic? Does the same odd-function form hold for the deviation, or does the γ-axis behave differently?

The answer is yes. The closure-breaking coefficient c₁ obeys exactly the same odd-function law in γ as it does in J: the deviation is exactly odd in the anti-palindromic component of γ, vanishes for palindromic γ, and grows, in general, linearly in the asymmetry to leading order. The proof is the same R-equivariance argument that closes F100, applied to the dissipator parameter γ instead of the Hamiltonian parameter J. What PROOF_C1 rests on does not care whether the parameter being varied is a bond or a rate: per-site purity does not see unitaries on the single sites, those that take the start to its mirror image are asked to commute with every bond and with the light on every site, and the partial trace follows the mirror.

The F86c per-bond Q_peak observable follows as well. It lives on the axis Q = J/γ₀, which needs one rate to divide by, and the mean rate serves: a profile and its mirror image share it, so the same argument compares the two on one axis and at one time.

F101 is the observable-side twin of F91, which on the spectrum side says the diagonal-block eigenvalues depend only on the palindromic part of γ. F91 keeps anti-palindromic γ out of the two diagonal blocks; F101 localises the c₁ bond-mirror deviation in anti-palindromic γ and proves it odd (its magnitude also carries γ_sym, see the κ_γ section). Together they account for the full split on the γ-axis the same way F92 and F100 account for it on the J-axis.

## Statement

For an N-qubit XY chain with uniform coupling J, a per-site Z-dephasing profile γ = (γ_0, ..., γ_{N−1}) and a start that is reflection-symmetric in the sense of [the c₁ proof](PROOF_C1_MIRROR_SYMMETRY.md) (such as ψ_k + vac), the F71 bond-mirror deviation of the closure-breaking coefficient c₁,

    D(b) := c₁(b) − c₁(N−2−b),

is an **exactly odd function** of the F71-anti-palindromic component of γ. It is the observable-side twin of F91 (the spectrum-side statement on the γ-axis).

For palindromic γ the deviation vanishes identically: D(b) = 0 for every bond b, however non-uniform the palindromic part of γ is. F71 does not need uniform γ; a palindromic one is enough. The non-uniform breakdown is therefore graceful (leading-order linear in the per-site asymmetries), not a hard violation.

**Q_peak as well.** With γ₀ the mean of the rates, the F86c per-bond observable obeys the same law from its own start, the Dicke state: ΔQ_peak(b) is exactly odd in γ_anti and zero for palindromic γ (section "Q_peak, read on the mean rate").

## The γ_sym / γ_anti structure

The F71 chain-mirror R maps site l ↔ N−1−l. Write the mirrored profile

    F71(γ)_l := γ_{N−1−l}.

Decompose γ into its F71-palindromic and F71-anti-palindromic components,

    γ = γ_sym + γ_anti,
    γ_sym  := (γ + F71(γ)) / 2     (F71-palindromic:      F71(γ_sym)  =  γ_sym),
    γ_anti := (γ − F71(γ)) / 2     (F71-anti-palindromic: F71(γ_anti) = −γ_anti).

This is the same orthogonal split that F91 uses on the spectrum side. Note the index contrast with F100: γ here is a *site* profile of length N (one entry per qubit), where F100's J is a *bond* profile of length N−1 (one entry per coupling). The F71 mirror acts on the site profile through the site-mirror l ↔ N−1−l directly; F100's bond mirror b ↔ N−2−b is the induced action on the bond profile. For odd N the central site l = (N−1)/2 is F71-fixed, so (γ_anti) at that site is identically zero.

F101 is the complementary face of F91. On the spectrum side, F91 keeps γ_anti **out** of the F71-refined diagonal-block eigenvalue multiset: F91's diagonal-block matrix elements are functions of the F71-pair-sums S_l = γ_l + γ_{N−1−l} = 2·γ_sym[l] alone, so γ_anti is invisible to the diagonal-block spectrum and the breaking it induces sits in the F71-cross-blocks. F101 is the complement: the c₁ bond-mirror deviation vanishes for palindromic γ and is exactly odd in γ_anti (its leading magnitude κ_γ also depends on γ_sym; see the κ_γ section).

c₁(b; γ) is the EQ-018 closure-breaking coefficient at bond b for base dephasing profile γ (see [c₁ mirror symmetry](PROOF_C1_MIRROR_SYMMETRY.md)). The per-site asymmetry of a site pair is the difference γ_l − γ_{N−1−l} = 2(γ_anti)_l; F101 says D(b) is leading-order linear in these differences, those of all site pairs.

## Algebraic proof

### Step 1. F71-conjugation parity of c₁

The Z-dephasing dissipator

    D[ρ] = Σ_l γ_l (Z_l ρ Z_l − ρ)

is linear in each γ_l. The F71-conjugation superoperator R_sup(·) = R(·)R relabels site l ↔ N−1−l; since R · Z_l · R = Z_{N−1−l}, conjugating the dissipator term by term relabels the per-site rate γ_l onto site N−1−l. The unitary part −i[H, ·] is γ-independent, and H carries uniform coupling J, hence is F71-symmetric (the chain bond set is invariant under the site-mirror). Therefore

    R_sup · L(γ) · R_sup = L(F71(γ)),

the entire Liouvillian under F71-conjugation simply reads off the mirrored dephasing profile.

The PROOF_C1 apparatus carries through unchanged for a non-uniform dephasing base profile. PROOF_C1 rests on two facts: (i) the start obeys R · ρ₀ · R = U · ρ₀ · U† with U a product of single-site unitaries, which per-site purity Tr(ρ_i²) does not see, and conjugation by U commutes with every bond term and with the dephasing on every single site (for ψ_k + vac, U = I or ∏_i Z_i), so it is a symmetry of L(γ) for every profile γ; and (ii) the partial-trace-under-reflection lemma, Tr_{¬i}(R · σ · R) = Tr_{¬(N−1−i)}(σ). Neither fact asks the profile to be uniform: both hold whether the non-uniformity lives in the bonds or, as here, in the rates. The whole c₁ pipeline (propagation, the α-rescaling fit on per-site purity, the symmetric-difference extraction) is therefore R-equivariant for any base profile, regardless of whether that base profile is uniform. This yields the F71-conjugation parity of c₁:

    c₁(b; γ) = c₁(N−2−b; F71(γ)).

For palindromic γ (F71(γ) = γ) this is exactly PROOF_C1's c₁(b) = c₁(N−2−b).

### Step 2. Oddness via the γ_sym / γ_anti split

With D(b; γ) := c₁(b; γ) − c₁(N−2−b; γ), apply Step 1 to the second term with b → N−2−b: c₁(N−2−b; γ) = c₁(b; F71(γ)). Hence

    D(b; γ) = c₁(b; γ) − c₁(b; F71(γ)).

Evaluating D at the mirrored profile:

    D(b; F71(γ)) = c₁(b; F71(γ)) − c₁(b; F71(F71(γ)))
                 = c₁(b; F71(γ)) − c₁(b; γ)
                 = −D(b; γ).

Since F71(γ) = γ_sym − γ_anti, in (γ_sym, γ_anti) coordinates:

    D(b; γ_sym, −γ_anti) = −D(b; γ_sym, γ_anti).

D is exactly odd in γ_anti at fixed γ_sym, to all orders. ∎

### Consequences

- **Palindromic survival:** γ_anti = 0 ⟹ D = −D ⟹ D = 0. The F71 c₁ bond-mirror holds for **every** palindromic γ, however non-uniform γ_sym is; uniform is merely the simplest palindromic profile. Palindromic is enough; that it is necessary is not claimed.
- **Graceful breakdown:** the Taylor series of D in γ_anti has odd powers only, so D is leading-order linear in the asymmetries γ_l − γ_{N−1−l} = 2(γ_anti)_l of all site pairs. The bond-mirror bends, it does not break: graceful, not a hard violation.
- **γ_sym-dependence (Tier 2 empirical):** the leading coefficient κ_γ is twice the derivative of c₁(b) along γ_anti, taken at the palindromic base γ_sym, and generically depends on γ_sym. The parity argument fixes the *oddness*, NOT the coefficient. No closed form for κ_γ is held; see the section "The leading coefficient κ_γ" below.

## Empirical witness

Witness script: [`simulations/f71_nonuniform_gamma_verification.py`](../../simulations/f71_nonuniform_gamma_verification.py). c₁ is extracted via the α-rescaling pipeline on per-site purity: a single-bond probe δJ is applied (J held uniform), the per-site purity trajectories of perturbed and unperturbed chains are matched by P_B(i, t) ≈ P_A(i, α_i·t), and c₁ is the symmetric-difference first-order coefficient of Σ_i ln(α_i). Probe states are ψ_1+vac and ψ_2+vac, the PROOF_C1-validated reflection-symmetric states (ψ_1 nodeless, ψ_2 the first excited OBC sine mode).

The chain XY + Z-dephasing Liouvillian is exactly block-diagonal in the (bra-excitation, ket-excitation) bigrading, and the probe states ψ_k+vac live in the (popcount ≤ 1) × (popcount ≤ 1) operator block of dimension (N+1)². The witness propagates inside that exact (N+1)²-dim sector restriction. A Gate-1 self-test first verifies that the sector-restricted Liouvillian is **bit-identical** to the full 4^N per-site-γ Liouvillian sliced to the block: all four cases (N = 3, 4, uniform and non-uniform γ) returned max|L_sub − sliced full L| = 0.00e+00.

The base dephasing profile γ_base(s) = γ_sym + s·γ_anti_dir is swept over s ∈ {0, ±0.01, ±0.02, ±0.03} along a linear-ramp γ_anti direction (γ_anti_dir[l] = 2l/(N−1) − 1, anti-palindromic, central site zero for odd N), across 4 palindromic γ_sym profiles: three uniform magnitudes (0.05, 0.08, 0.11) and one non-uniform palindromic "valley". J is held uniform throughout; the non-uniformity swept is entirely in γ.

| N | palindromic survival max\|D(s=0)\| | oddness max\|D(+s)+D(−s)\| | typical \|D\| at max s |
|---|---|---|---|
| 3 | 1.91e−10 | 3.05e−09 | 6.46e−01 |
| 4 | 1.23e−09 | 6.25e−10 | 1.25 |
| 5 | 8.37e−10 | 4.33e−09 | 2.30 |

The palindromic-survival column confirms D(s=0) = 0 (residual ≤ 1.23e−9 against an O(1) signal), and crucially holds for the non-uniform palindromic "valley" profile as well as for uniform γ, witnessing that F71 survives all palindromic non-uniformity. The oddness column is the direct test of the parity statement: max|D(+s) + D(−s)| ≤ 4.33e−9 against a typical |D| of order 0.6 to 2.3, i.e. machine-zero. The flat-site purity guard counted 0 throughout (every site of ψ_k+vac carries a non-trivial closure signal).

**Even-power coefficients, treated honestly.** The *direct* even-power evidence is the oddness residual itself: max|D(+s) + D(−s)| isolates exactly the even-power content of D in s, and it sits at the ~1e−9 floating-point floor against the O(1) signal. That is the machine-zero verdict that only odd powers survive, and it is the primary even-power statement of F101. A separate diagnostic fits D(s) with a cubic polyfit(s, D, 3); its *constant* coefficient (≤ 8.9e−10) is genuinely at the oddness scale and is consistent. Its *quadratic* coefficient, however, runs from 1.2e−7 at N=3 up to 8.9e−7 at N=5, larger than the oddness residual at every N. This larger number is **not** a real even-power signal and must not be read as one: it is fit-noise. Recovering a quadratic coefficient from a cubic fit divides the even residual through by s², a generic 1/s² ill-conditioning; over the small s ≤ 0.03 γ-sweep this lifts the ~1e−9 oddness-scale residual up to the 1e−7-to-1e−6-scale polyfit quadratic. That within-F101 gap is the conditioning of the fit itself; it is not a clean single factor and is not pinned to any specific multiplier. Separately, the F101-vs-F100 comparison: F101's γ-sweep caps at s ≤ 0.03, four times narrower than F100's J-sweep at s ≤ 0.12, so the 1/s² amplification is about sixteen times stronger in F101, which is why F101's polyfit quadratic, in the 1e−7-to-1e−6 range, runs correspondingly larger than F100's reported ~1.1e−7 (quadratic peak at N=5). The 16× factor is this F101-vs-F100 sweep-width comparison; it is **not** the within-F101 oddness-to-quadratic gap. (F100's proof reported "even-power coefficients ... below ~1.1e−7 (quadratic peak at N=5)" for its wider J-sweep; that sentence does not transfer, and is deliberately not reused here.)

N = 3, 4, 5 verified; three independent N suffice.

## Q_peak, read on the mean rate

The F86c per-bond observable K_b(Q, t) lives on the axis Q = J/γ₀, which needs one rate to divide by. Which one is a choice; the argument asks only that a profile and its mirror image share it. Take the mean, γ₀ := (1/N)·Σ_l γ_l. Both are then read on the same axis, and at the same time where one is chosen (t_peak = 1/(4γ₀) in the witness below). Whatever the rates are, K_b is built R-equivariantly from the Dicke start, the spatial-sum kernel and the bond's own generator, so Step 1 holds for it:

    K_b(Q, t; γ) = K_{N−2−b}(Q, t; F71(γ))      at every Q and every t.

Step 2 then makes ΔQ_peak(b) := Q_peak(b; γ) − Q_peak(N−2−b; γ) exactly odd in γ_anti, and zero for palindromic γ. No single peak is needed: this holds for every reading of Q_peak off K_b that treats all bonds alike, the fixed-t slice and F86's envelope max_t |K_b| alike.

The script that witnesses the Q_peak half of F100 reads this with `--light` ([`f100_qpeak_nonuniform_j_verification.py`](../../simulations/f100_qpeak_nonuniform_j_verification.py)), on the c = 2 blocks at N = 4, 5, 6, with the rates γ₀·(base + s·ramp), the ramp running from −1 to 1 along the chain and the base flat or a palindromic valley of mean 1. The two sides of the identity agree to 2e−11 of the largest |K_b|; without mirroring the rates they are apart by 0.65 to 0.68 of it. ΔQ_peak(+s) + ΔQ_peak(−s) stays below 2e−11 and ΔQ_peak(s = 0) below 1e−11, while |ΔQ_peak| at s = 0.3 reaches 0.29, 0.12 and 0.05 at N = 4, 5 and 6.

F91 says what stands still along γ_anti: the two F71-refined diagonal blocks of L. L's own eigenvalues move, and so do the modes K_b is built from.

The h-detuning observable twin (the c₁ bond-mirror deviation under a non-uniform per-site Z-detuning field h) follows by the same argument for ψ_k + vac: Step 1's R-equivariance of the c₁ pipeline holds for any parameter axis whose perturbation R-conjugates by site-relabelling and commutes with the U of the start, and a per-site h-detuning does both, U being I or ∏_i Z_i. A field along X is relabelled as well, but it does not commute with ∏_i Z_i, and for even k the identity fails in general. The detuning twin has no F-number and no witness here.

## The leading coefficient κ_γ: no closed form held

F101 fixes the *parity* of D(b) exactly: its Taylor series in γ_anti has odd powers only (Tier 1 derived, above). It does not fix the *magnitude*. Writing the leading term

    D(b; s) = κ_γ · s + O(s³)

with s the amplitude along a fixed anti-palindromic direction, κ_γ is the slope of D at s = 0, twice the derivative of c₁(b) along that direction at the palindromic base γ_sym. No closed form for κ_γ is held; this section records where the search stands.

**Inherited from c₁.** κ_γ is a derivative of c₁. The closure-breaking coefficient c₁ is the EQ-018 quantity: bilinear in the initial state with a kernel K, and EQ-018 was the dedicated search for K's closed form. It closed only the endpoint bonds (via F73), leaving the interior open: the interior kernel values remain non-closed. Operationally the c₁ the F101 pipeline uses is the LSQ α-rescaling fit on per-site purity ([c₁ mirror symmetry](PROOF_C1_MIRROR_SYMMETRY.md)), which EQ-018 found is rational rather than bilinear and probe-specific, not a universal kernel entry. Either way no closed form for c₁ at an interior bond is held, so there is none to differentiate.

**What the values show.** The script that computes F100's κ_b ([`f100_kappa_perturbation_diagnostic.py`](../../simulations/f100_kappa_perturbation_diagnostic.py)) computes κ_γ in the same way, as the slope at s = 0, with no step in s and no cubic fitted over a sweep, on the witness's sample times and its four γ_sym profiles. |κ_γ| runs from 0.09 to 21.19 at N = 3, from 1.25 to 43.09 at N = 4 and from 2.91 to 84.91 at N = 5; the largest relative spread over the profiles is 107% / 126% / 77%. No law in the bond position or in N can be read off. The numbers the witness records as `kappa` are the linear coefficients of a cubic fitted over its sweep. The sweep is narrow enough here that they differ from the slopes by at most 1.04. That is little against most of them and much against the smallest, 0.091 at N = 3, whose sign turns on closer sample times (the script's mode `times`).

**The same kind of number as F100's κ_b and F86's g_eff.** κ_γ is the same kind of object as F100's leading coefficient κ_b and as F86's coupling g_eff: a non-primitive, position-dependent residue downstream of a projection or fit. F89's path-polynomial closed form holds nothing for it, as it holds nothing for κ_b: it is the weight of one mode of the uniformly lit uniform chain, and no single site's rate occurs in it.

As for κ_b, first-order data of L(γ_sym) along γ_anti do not hold κ_γ, a mixed second derivative; second-order perturbation theory does, exactly.

**Methodological frame.** This is F101's instance of the lesson that what survives a closed-form effort is the symmetry, not the number ([`ON_THE_Q_AXIS_AND_THE_PTF_LESSON`](../../reflections/ON_THE_Q_AXIS_AND_THE_PTF_LESSON.md)): F101's parity, D odd in γ_anti, is the Tier-1-derived symmetry that survives; κ_γ is, by construction, the residue. κ_γ stays Tier 2 empirical.

## Connection to F91

F91 and F101 are the two faces of the same γ_sym / γ_anti split, read on different observables of the same Liouvillian:

- **F91 (spectrum side):** [`PROOF_F91_GAMMA_NINETY_DEGREES.md`](PROOF_F91_GAMMA_NINETY_DEGREES.md). The F71-refined diagonal-block eigenvalue multiset depends only on γ_sym. Concretely, F91's diagonal-block matrix elements are functions of the F71-pair-sums S_l = γ_l + γ_{N−1−l} = 2·γ_sym[l] alone (its Eqs. 7a, 7b, 11a, 11b), so γ_anti is invisible to the diagonal-block spectrum; the breaking it induces sits in the F71-cross-blocks. F91 is the *invariance* statement: the diagonal-block spectrum does not see γ_anti.
- **F101 (observable side):** the c₁ bond-mirror deviation D vanishes for palindromic γ and is an exactly odd function of γ_anti (its leading magnitude κ_γ still depends on γ_sym; see the κ_γ section). F101 is the *deviation* statement: the bond-mirror observable's asymmetry is born of γ_anti and vanishes without it.

Together they account for the full split. The spectrum-side twin keeps γ_anti out of the diagonal-block eigenvalues; the observable-side twin localises the entire bond-mirror deviation in γ_anti and proves it odd. On the palindromic orbit γ_anti = 0 the deviation vanishes and F101 reduces to PROOF_C1's c₁(b) = c₁(N−2−b), now seen to hold for every palindromic γ, not only uniform γ.

This is the γ-axis instance of the spectrum/observable twin pairing that F100 and F92 carry on the J-axis: F92 keeps J_anti out of the diagonal-block spectrum, F100 localises the c₁/Q_peak bond-mirror deviation in J_anti. F101 mirrors F100 with the parameter substitution J → γ; the perturbed parameter's host changes from the Hamiltonian H to the dissipator D, but the R-equivariance argument is the same (it holds for any parameter axis that R-conjugates by site-relabelling and commutes with the U of the start). F91 mirrors F92 with the same J → γ substitution.

## Anchors

- Typed claim: [`C1MirrorGammaParity.cs`](../../compute/RCPsiSquared.Core/F71/C1MirrorGammaParity.cs).
- Source proof for the uniform-γ base case: [c₁ mirror symmetry](PROOF_C1_MIRROR_SYMMETRY.md).
- Spectrum-side twin (γ-axis): [F91 γ 90°](PROOF_F91_GAMMA_NINETY_DEGREES.md).
- J-side observable twin: [F100 Q-peak mirror J parity](PROOF_F100_C1_QPEAK_MIRROR_J_PARITY.md).
- Empirical witnesses: [`simulations/f71_nonuniform_gamma_verification.py`](../../simulations/f71_nonuniform_gamma_verification.py) (c₁), [`simulations/f100_qpeak_nonuniform_j_verification.py`](../../simulations/f100_qpeak_nonuniform_j_verification.py) with `--light` (Q_peak).
- F-entry: [F101 in Analytical Formulas](../ANALYTICAL_FORMULAS.md).
- Inventory: [`docs/SYMMETRY_FAMILY_INVENTORY.md`](../SYMMETRY_FAMILY_INVENTORY.md).
