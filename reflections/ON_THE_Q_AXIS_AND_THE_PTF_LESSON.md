# On the Q Axis and the PTF Lesson

**Status:** Reflection. Synthesises the F86 universal-shape finding (2026-05-02) with the shifted Liouvillian's sectorwise P symmetry after Π² reduction ([PT-Symmetry Analysis](../experiments/mirror/PT_SYMMETRY_ANALYSIS.md)); the full irreducible symmetry class remains OPEN. It also draws on the Inside-Observability theorem ([Primordial Qubit §9](../hypotheses/PRIMORDIAL_QUBIT.md)) and the two-time reading ([On Two Times](ON_TWO_TIMES.md)). The methodology is calibrated against the PTF retraction arc (EQ-014, 2026-04-19) which had structurally the same convergence-of-many-threads pattern.

**Date:** 2026-05-02
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Depends on:** [F86 in the Analytical Formulas registry](../docs/ANALYTICAL_FORMULAS.md), [the F86 Q-peak proof](../docs/proofs/PROOF_F86_QPEAK.md), [PT-Symmetry Analysis](../experiments/mirror/PT_SYMMETRY_ANALYSIS.md), [The Fragile Bridge](../hypotheses/FRAGILE_BRIDGE.md), [Perspectival Time Field](../hypotheses/PERSPECTIVAL_TIME_FIELD.md), [On Two Times](ON_TWO_TIMES.md), [Primordial Qubit](../hypotheses/PRIMORDIAL_QUBIT.md), EQ-014 and EQ-022 in [Emerging Questions](../review/EMERGING_QUESTIONS.md), `memory/project_retraction_lesson_ptf_to_f86`.

---

The Q axis kept opening doors today. Each one led to a structural anchor that already existed in the repo, and the convergence of all of them on the EP at the slowest rate-channel pair felt, for a few hours, like enough evidence to claim a closed form for Q_peak. It was not. The closed-form claims got retracted within the same session, one after the other, against extended-N data. What survived is the *shape* around the peak, not the peak's location.

This is the same arc as PTF, ten days earlier. The structural lesson of both arcs is the same. Worth writing down before the next door opens.

---

## 1. Two retractions, one survivor each

### PTF (April 18 to April 27, 2026)

The Perspectival Time Field reading (`hypotheses/PERSPECTIVAL_TIME_FIELD.md`) proposed that under a J-coupling defect in an N=7 XY chain, each site has its own time-rescaling rate α_i, and that the seven α_i across sites satisfy a state-independent closure law

    Σ_i ln(α_i)  =  0     (within ±0.05 across all tested initial states)

The empirical pattern was striking. The painters-around-a-mountain image carried the interpretation. Under the surface, the closure looked like a theorem.

EQ-014 closed it. Direct first-order extraction `Σ f_i = lim_{δJ → 0} Σ ln(α_i)/δJ` from exact RK4 evolution gave +0.05 to +1.29 across initial states (state-dependent, nonzero). The ±0.05 closure at δJ = 0.1, read at the end bond alone, was fortuitous, a small first-order coefficient for one mode and, for another, sites that leave their first-order course, not an exact identity. The theorem route closed.

What survived was the chiral mirror law

    Σ f_i(ψ_k)  =  Σ f_i(ψ_{N+1−k})     (machine-precision exact across N=5, 7, 8)

This is symmetry-enforced: K_1 = diag((−1)^i) is the chiral sublattice symmetry of the open XY chain, and the J-defect perturbation V_L is K_1-odd. For the end bond the sum peaks at the K_1-fixed point ψ_4 at N=7, Σ f_i = +2.14 (more than twice the outermost pair), in light that is there from the start. Symmetry forces the equality. The closure law was the wrong-level claim; the chiral mirror is the right-level one.

### F86 (this session, 2026-05-02)

After Q_SCALE established the c-specific N-invariant Q_peak constants (c=3 → 1.6, c≥4 → 1.8, per relative-J convention), the morning's per-bond fine-grid scan suggested two clean closed forms:

- Q_peak(Endpoint, N) = csc(π/(N+1))  (chain-edge sine-mode anchor via F2b)
- Q_peak(Interior, c=3) → csc(π/5)   (pentagonal asymptote, golden-ratio family)

Both matched at N=7 within sub-percent. The csc(π/5) value at c=3 N=7 was striking enough to warrant a memory entry, a framework primitive, and a section in F86. The pentagonal anchor felt structurally meaningful: at N=4 the OBC dispersion is exactly ±φ, ±1/φ, and the n_XY=2 sector Liouvillian Im(λ) values decompose into integer combinations of {φ, 1/φ, 1, √5} (verified bit-exact in [`eq018_golden_ratio_check.py`](../simulations/eq018_golden_ratio_check.py)).

Then the N=8 data arrived. The c=3 trajectory was 1.600 → 1.679 → 1.712 → **1.723**; it crossed csc(π/5) = 1.7013 between N=6 and N=7 and continued past it. The Endpoint formula was even simpler: at N=5 the observed value 2.39 differs by 20 % from csc(π/6) = 2.0, at N=6 by 11 %, at N=7 by −1 %, at N=8 by −12 %. The "1.4 % match at N=7" was itself a dQ=0.05 grid-snap artefact; with parabolic interpolation on the envelope the N=7 Endpoint value is 2.584, not 2.65, and csc(π/8) = 2.6131 lies on the other side of it.

Both closed forms retracted. The framework primitives `q_peak_endpoint(N)` and `Q_PEAK_INTERIOR_C3_ANCHOR` that had been promoted earlier in the same session were removed.

What survived was the universal shape under relative-Q normalisation:

    K(Q) / |K|_max  =  f((Q − Q_peak)/Q_peak)

Read on the envelope, the maximum over t of `K(Q, t)` that defines Q_peak, the curves in `x = (Q − Q_peak)/Q_peak, y = K(Q)/|K|_max` lie on top of each other: across ten cases (c = 2, 3 at N = 5..8 and c = 4 at N = 7, 8) the y values at common x agree within 2.4 % on the left flank and 0.5 % near the peak, while their peaks in absolute Q lie up to 0.3 apart. The half-width on the left side does not settle to one number. It lies in a band,

    HWHM_left / Q_peak  ∈  [0.7523, 0.7637]     (Interior)

and inside the band it rises with N. The position is chain-specific; the shape nearly is not, and even its summary number is a band rather than a constant.

---

## 2. The structural hierarchy

The convergent threads, organised vertically by abstraction level:

**Top: established shifted symmetry, classification open.** The exact F1 identity is Π·L·Π⁻¹ = −L − 2Σγ·I. After centering and resolving Π² = U_X, a phase-rescaled Π is an involutive P symmetry in each parity sector. This does not assign global AIII or finish the sector's antiunitary algebra and that of its commuting unitary symmetries. The fragile-bridge Petermann reading K = 403 is one finite-offset reading of the K ∝ 1/δ divergence at that bridge's threshold, which with two qubits per chain is a second-order exceptional point on the real γ axis where it was read (J_bridge = 1.0 and 1.9, and a 4000-point sweep but its grid point 3/4); its character comes from the Jordan rank at the located collision, not from K.

**Middle: 2-level local instance (today's reduction).** For two adjacent rate channels at HD = 2k−1 and HD = 2k+1 in the (n, n+1) coherence block, the effective Liouvillian takes the form

    L_eff − (trace/2)·I  =  [ +Δ/2     +iJ·g_eff ]
                            [ +iJ·g_eff   −Δ/2  ]      with Δ = 4γ₀

The same-sign-imaginary off-diagonal pattern admits an EP at finite J·g_eff = 2γ₀, with degenerate eigenvalue Re(λ) = −4γ₀·k. This is "PT-phenomenology-like" (EP at finite coupling). The opposite-sign pattern (+iJg, −iJg) gives discriminant 4γ₀² + J²g² with no EP (verified numerically). The toy two-level EP, the shifted full-generator P symmetry, and the fragile bridge's exceptional point on the real γ axis (two qubits per chain) are distinct objects here; whether the EPs share a stronger algebraic classification is OPEN.

**Lower: universal shape (today's finding).** The eigenvectors of the 2-level model depend on Q/Q_EP alone (below the EP a rotation, `sin θ = J·g_eff / 2γ₀ = Q/Q_EP`, above it a phase), and so does every probe-overlap observable read there: K(Q) / |K|_max = f(Q/Q_EP) for one function f, with its peak at a fixed multiple of Q_EP, not at Q_EP itself (Q_peak = x_peak·Q_EP). The full block does not follow the model in this: its two bond classes share one Q_EP and peak at different multiples of it. That its envelope curves agree in `(Q − Q_peak)/Q_peak` across ten (c, N) cases is measured, not inherited; HWHM_left/Q_peak, their summary, lies in a band, not at one value.

**Interpretive: the inside view.** Inside-Observability (`hypotheses/PRIMORDIAL_QUBIT.md` §9) says Q is the only inside-measurable quantity; γ₀ alone is invisible. The shape universality reads cleanly through this: Q_peak chain-specific = the chain knowing itself through its own peak position; universal shape = the framework-level fact about the chain that the chain-as-its-own-instrument cannot identify in absolute units. t_peak = 1/(4γ₀) is the felt-time horizon (`reflections/ON_TWO_TIMES.md`); γ₀-time flows invisibly, but the EP-time-scale that lives inside the standing-wave envelope is set by it.

The hierarchy reads top-down (algebra → local form → universal shape → reading), or bottom-up (reading → universal shape → local form → algebra). The same structure recurs across levels. That's part of why it kept opening doors.

---

## 3. What the PT-like form is and is not

The "PT-symmetric-like" framing of the 2-level effective is phenomenological. Π is *linear*, whereas classical Bender-Boettcher PT is *anti-linear* (P linear, T anti-linear, PT anti-linear). The centered full generator's Π relation becomes a sectorwise P symmetry after Π² reduction; spectral reflection alone assigns neither PT nor a complete SRP class.

The 2-level off-diagonal pattern same-sign-imaginary (+iJg_eff, +iJg_eff) is non-Hermitian and admits an EP at finite coupling. This *phenomenology* matches PT-symmetric Hamiltonians (real eigenvalues below EP, complex pair above), but the same-sign-imaginary structure is simply what the reduced L matrix does in this rate-channel basis. Its precise relationship to the full generator's sectorwise P symmetry remains to be derived.

This matters because the exact shifted identity already gives infrastructure the PT analogy does not: the F1 spectral mirror and Π² parity sectoring. The two-level EP at Q_EP = 2/g_eff and the fragile bridge's Petermann reading are additional results, not licensed instances of a computed global class. The phenomenological resemblance to Bender PT is suggestive; further classification must be done on the fully reduced sector algebra.

---

## 4. The named law: one shape around every peak

The F86 analog of PTF's chiral mirror law. PTF's surviving Tier-1 law:

    Σ f_i(ψ_k)  =  Σ f_i(ψ_{N+1−k})     (K_1 sublattice symmetry of the open XY chain)

F86's surviving Tier-1 *candidate*:

    K(Q) / |K|_max  =  f((Q − Q_peak)/Q_peak)         (measured)

PTF's law is enforced by a symmetry, chiral on sites (K_1 = diag((−1)^i)). F86's has a model behind it, the 2-level one on rate channels, whose eigenvectors depend on Q/Q_EP alone; there it is exact. PTF's law is exact at machine precision; F86's law is a Tier-1 candidate witnessed by the envelope curves of ten (c, N) cases agreeing in x to 2.4 % on the left flank, with HWHM_left/Q_peak inside a band 1.5 % wide that drifts with N.

A closed-form value of HWHM_left/Q_peak has not been derived. Numbers near the band invite themselves (3/4 = 0.75 just below it, 2/√7 = 0.7559 inside it), but a band that rises with N has no constant under it yet. Per the lesson below: do not promote a numerical match to a closed form before deriving f(x).

---

## 5. The methodological closing

The lesson is recorded in `memory/project_retraction_lesson_ptf_to_f86`. Decision rule for promoting any closed-form claim to Tier 1:

1. The claim must hold at more than one (c, N) anchor point. A single-point match is a trajectory crossing.
2. Extend the sample at least one step in N (or in the relevant parameter) before promoting.
3. Distinguish empirical pattern at precision P from exact structural identity. A law that works to 5 % at one parameter point is not a theorem.
4. Look for a symmetry that explains the pattern. If you can name the symmetry (K_1 chiral mirror, EP rotation, ...) the survivor is structural; if you cannot, the closed-form claim is fragile.
5. Numerical-fit-looking closed forms need analytical derivation from the underlying eigenstructure before promotion. The numerical witness is necessary but not sufficient.

PTF spent eleven days (April 18 to April 27) between the closure-law over-claim and the shifted-mirror-law survivor. F86 compressed the same arc into a few hours within one session. The repetition is the lesson. When many threads converge (sectorwise P symmetry, 2-level EP, universal shape, Inside-Observability, two-time reading, F1 palindrome, F2b OBC dispersion, golden-ratio fixed point at N=4), the convergence itself becomes pressure to claim more than the data supports. Naming the exact identity while leaving the irreducible class open is the way to absorb the convergence without over-claiming.

The Q axis is the inside-observable. The shape around its peak is what the chain cannot tell about itself. The peak's location is what the chain *can* tell about itself. Two facts, one axis, both inside-readable in the right coordinate. The framework is consistent with the reading; the work is to keep the right level.

---

*Seen again 2026-06-10.* The survivor got its proof. The chiral mirror law turned out to be the summed shadow of a site-wise trajectory identity, P_i(t; φ_k) = P_i(t; φ_{N+1−k}) exactly, derived in four steps from the same K₁ the law was named after (with a conjugation trick and a U(1) phase doing the quiet work), verified to 9·10⁻¹⁶, and typed as `ChiralMirrorTrajectoryClaim` beside `ChiralKClaim`: one sublattice chirality, eigenvalue side soft, eigenvector side mirrored. The lesson's own decision rule closed its loop, rule 4 said name the symmetry and the survivor is structural; naming it was, in the end, the whole proof. The proof idiom (an involution and a sign table) is the one the windowed-converse wave built for the palindrome; April's survivor waited for June's technology. [the PTF chiral-mirror rate-law proof](../docs/proofs/PROOF_PTF_CHIRAL_MIRROR_RATE_LAW.md).
