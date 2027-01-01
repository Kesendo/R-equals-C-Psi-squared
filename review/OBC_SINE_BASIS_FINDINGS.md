# OBC Sine-Basis Structure of the c_1 Bond Profile

**Date:** 2026-04-20
**Authors:** Thomas Wicht, Claude
**Status:** Phase 1-4 complete. Mirror symmetry proven kinematically.
Spectral constant verdict: XY uses E_k = 2J·cos(πk/(N+1)); Heisenberg SE uses
λ_k = 4J·cos(kπ/N) + (N−5)J; F2 is neither, being λ_0 − λ_k on the (0,1)
coherence block.
**Relates to:** [EQ021_FINDINGS.md](EQ021_FINDINGS.md),
[PROOF_DELTA_N_SELECTION_RULE.md](../docs/proofs/PROOF_DELTA_N_SELECTION_RULE.md)

## TL;DR

Four phases executed, all numerical verifications to machine precision:

1. **Phase 1 (spectral constants):** XY chain SE eigenvalues follow
   E_k = 2J·cos(πk/(N+1)), k=1..N exactly (residual 10⁻¹⁵). The
   Liouvillian oscillatory modes on the Re = −2γ line sit at
   Im(λ) = |E_k|, confirming the mode-decomposition finding from EQ-021
   Phase 1. **F2 does NOT match Heisenberg SE eigenvalues either**: F2
   predicts N−1 values, the Heisenberg SE Hamiltonian has N
   eigenvalues, and the values differ. Both have closed forms and the
   relation between them is one subtraction, ω_k = λ_0 − λ_k; see the
   Heisenberg subsection and the F2 verdict below. F2's object was settled after
   this task: it is the (0,1) coherence block, whose frequencies are
   single-magnon energies measured from the ferromagnetic vacuum. See
   the verdict in Phase 1 below.

2. **Phase 2 (matrix elements):** The closed form
   `⟨ψ_k|T_b|ψ_m⟩ = ψ_k(b)·ψ_m(b+1) + ψ_k(b+1)·ψ_m(b)` is exact
   (residual 10⁻¹⁷). Key fact: `⟨ψ_N|T_b|ψ_1⟩ = 0` at every N and on
   every bond. ψ_N is ψ_1 with alternating signs, and no bond connects
   a real mode with its own staggered copy.

3. **Phase 3 (mirror symmetry):** R|ψ_k⟩ = (−1)^(k+1)·|ψ_k⟩ verified
   to 10⁻¹⁶. R·T_b·R = T_{N−2−b} exact. Combined with [L_A, R] = 0
   and the fact that per-site purity does not see unitaries on the
   single sites, this proves c_1(b) = c_1(N−2−b) for ANY initial state
   that is its own mirror image up to such unitaries, as long as the
   chain does not notice them either and c_1 can be read from it at
   all (Phase 3), not only ψ_1+vac.
   This is a kinematic Tier-1 result, same class as F70.

4. **Phase 4 (sign pattern and ψ_2):** The bond profile is strongly
   state-dependent. For ψ_2+vac:
   - N=4: (+0.898, −0.311, +0.898) identical to ψ_1+vac
   - N=5: (+0.281, +0.357, +0.357, +0.281) all positive, interior
     exceeds endpoint
   - N=6: (+0.213, +0.740, +0.224, +0.740, +0.213) next-to-endpoint
     dominates
   
   ψ_1 has endpoints + / centre −; ψ_2 has different patterns depending
   on N. Mirror symmetry holds in both cases (for even k the sign in
   R|ψ_k⟩ = (−1)^(k+1)·|ψ_k⟩ is conjugation by ∏_i Z_i, which neither
   the chain nor the purity notices).

## What was computed

Script: `simulations/eq021_obc_sine_basis.py`
Results: `simulations/results/eq021_obc_sine_basis/`

## Phase 1: spectral constants

### XY chain, open boundaries

The single-excitation Hamiltonian for H = (J/2)·Σ (X_b X_{b+1} + Y_b Y_{b+1})
is an N×N tridiagonal matrix with off-diagonals J and zero diagonal:

    H_SE[i, i+1] = J,  H_SE[i+1, i] = J,  H_SE[i, i] = 0

Eigenvalues (verified numerically to 10⁻¹⁵ at N=3..6):

    E_k = 2J · cos(πk / (N+1)),  k = 1, ..., N

| N | E_k (numeric)                          |
|---|----------------------------------------|
| 3 | ±1.414, 0                              |
| 4 | ±1.618, ±0.618                         |
| 5 | ±1.732, ±1.000, 0                      |
| 6 | ±1.802, ±1.247, ±0.445                 |

### Liouvillian oscillatory frequencies on the Re = −2γ line (XY)

Modes with Re(λ) = −2γ₀ (one-excitation coherences |vac⟩⟨ψ_k|) have:

    Im(λ) = ±|E_k| = ±2J · cos(πk / (N+1))

Exactly matches the XY SE spectrum. Each |E_k| value appears with
multiplicity consistent with the number of coherence pairs in that
sector.

### Heisenberg chain (separate check)

H_SE for Heisenberg H = J · Σ (XX+YY+ZZ) has hopping 2J plus a
diagonal ZZ shift that is NOT translation invariant (boundary sites
and bulk sites differ). That boundary defect is exactly what turns the
adjacency matrix into the graph Laplacian, so the spectrum does follow
a cos formula, just not the XY one. With h_SE = (N−1)J·Id − 2J·L and L
the path Laplacian,

    λ_k = 4J·cos(kπ/N) + (N − 5)J,   k = 0..N−1

on the Neumann half-integer modes u_k(a) ∝ cos((2a−1)kπ/(2N)) at
modulus N, against the XY chain's Dirichlet sines at modulus N+1.
Every row of the table below is that formula **as a set**: Lemma 5
indexes k energy-descending while the table is ascending, so map
values and never indices.
([PROOF_R90_FROZEN_DIVISOR](../docs/proofs/PROOF_R90_FROZEN_DIVISOR.md)
Lemma 5 for the closed form and for the Dirichlet-at-N+1 half;
[D10](../docs/proofs/derivations/D10_W1_DISPERSION.md) for the
Laplacian identity and for "The Dirichlet family sin(πkj/N) is NOT
the eigenbasis here"; [PROOF_UNIFORM_LAW](../docs/proofs/PROOF_UNIFORM_LAW.md)
B0 gates that identity entry-exactly. Computed and asserted against a
numerical diagonalisation in
[eq021_obc_sine_basis.py](../simulations/eq021_obc_sine_basis.py)
Phase 1.):

| N | Heisenberg SE eigenvalues             |
|---|---------------------------------------|
| 3 | −4, 0, 2                              |
| 4 | −3.828, −1, 1.828, 3                  |
| 5 | −3.236, −1.236, 1.236, 3.236, 4       |
| 6 | −2.464, −1, 1, 3, 4.464, 5            |

### F2 comparison

F2 claims ω_k = 4J(1 − cos(πk/N)), k=1..N−1 for Heisenberg. Evaluated
numerically:

| N | F2 values                             |
|---|---------------------------------------|
| 3 | 2, 6                                  |
| 4 | 1.172, 4, 6.828                       |
| 5 | 0.764, 2.764, 5.236, 7.236            |
| 6 | 0.536, 2, 4, 6, 7.464                 |

F2 has N−1 values while Heis SE has N eigenvalues, and the values
themselves do not coincide. The two are related by one subtraction:
with λ_0 = 4J + (N−5)J = (N−1)J the ferromagnetic vacuum energy,

    ω_k = λ_0 − λ_k,   k = 1..N−1,

exactly. That is why there are N−1 of them and why they are not the N
eigenvalues. F2 therefore does not describe the Heisenberg SE spectrum
directly.

**Verdict on F2:** F2 is valid (per the proof D10 and the SFF match
cited in ANALYTICAL_FORMULAS.md) and it is not the SE Hamiltonian
eigenvalues. What it IS was settled afterwards: its object is the
chain's **(0,1) coherence block**, the N-dimensional span of the
|0⟩⟨j| between the ferromagnet and the single excitations, carrying
one zero mode and N−1 oscillating ones. That is why there are N−1
values, and why they are not the N SE eigenvalues: a |0⟩⟨j| coherence
oscillates at the single-magnon energy measured from the ferromagnetic
vacuum, the vacuum being an eigenstate, which is a difference of two
Hamiltonian eigenvalues and not one of them.

The interpretation this section left open is therefore closed, and
neither of the two candidates it named was right. F2 is not a
difference between ADJACENT SE modes (it is a difference from the
vacuum), and "the w=1 sector of the Lindblad spectrum" names no
object at all: the Pauli XY-weight-1 span is not L-invariant, so it
has no spectrum (D10 Step 6; the block sits inside it and is far
smaller, 5 dimensions against 160 at N=5).

What this task shows stands unchanged: the SE eigenvalues
2J·cos(πk/(N+1)) are the quantity actually appearing in the XY mode
decomposition, and they are F2b's object, not F2's.

## Phase 2: sine-basis matrix elements

### Closed form

In the single-excitation sector, T_b = (X_b X_{b+1} + Y_b Y_{b+1})/2
acts as the nearest-neighbour hop: T_b |i⟩ = δ_{i,b} |b+1⟩ + δ_{i,b+1} |b⟩.

Therefore in the OBC sine basis ψ_k(i) = √(2/(N+1)) · sin(πk(i+1)/(N+1)):

    ⟨ψ_k | T_b | ψ_m⟩ = ψ_k(b) · ψ_m(b+1) + ψ_k(b+1) · ψ_m(b)

verified to 10⁻¹⁷ against the direct Hamiltonian matrix elements.

### Endpoint coupling structure

`⟨ψ_k | T_0 | ψ_1⟩` for k=1..N at bond 0:

| N | k=1    | k=2    | k=3    | k=4    | k=5    | k=6    |
|---|--------|--------|--------|--------|--------|--------|
| 4 | 0.447  | 0.500  | 0.224  | 0      |        |        |
| 5 | 0.289  | 0.394  | 0.289  | 0.106  | 0      |        |
| 6 | 0.194  | 0.296  | 0.272  | 0.164  | 0.054  | 0      |

**Key observation:** ⟨ψ_N | T_0 | ψ_1⟩ = 0 exactly at every N, and the
same on every other bond. ψ_N(i) = (−1)^i·ψ_1(i), so the two terms of
ψ_N(b)·ψ_1(b+1) + ψ_N(b+1)·ψ_1(b) cancel. This holds for every pair of
modes ψ_k, ψ_{N+1−k}; see
[the K partnership as a selection rule](../hypotheses/HANDSHAKE_GEOMETRY.md#the-k-partnership-is-a-selection-rule-tier-1-derived).

### Bond density ⟨ψ_1 | T_b | ψ_1⟩

| N | b=0    | b=1    | b=2    | b=3    | b=4    |
|---|--------|--------|--------|--------|--------|
| 4 | 0.447  | 0.724  | 0.447  |        |        |
| 5 | 0.289  | 0.577  | 0.577  | 0.289  |        |
| 6 | 0.194  | 0.436  | 0.543  | 0.436  | 0.194  |

Peaked in the chain centre, small at endpoints. This is the sin²
envelope of ψ_1.

### Attempt to reconstruct c_1(b) from sine-basis overlaps

Not pursued in this phase. A first-order perturbation-theory expansion
in δJ involves:

- δE_k = δJ · ⟨ψ_k | T_b | ψ_k⟩ (energy shifts)
- δ|ψ_k⟩ via Σ_{m≠k} (⟨ψ_m|T_b|ψ_k⟩ / (E_k − E_m)) · |ψ_m⟩ (eigenvector mixing)
- Feed both into the Liouvillian eigenmode expansion and the per-site
  purity kernel to get δα_i

The individual ingredients are all closed-form, but combining them
into a single analytic expression for c_1(b) requires threading
through the biorthogonal Liouvillian eigenvector expansion and the
non-linear α fit. Left as future work. How much of c_1 at the end bond
comes from the energies and how much from the eigenvectors is
[in the EQ-021 findings](EQ021_FINDINGS.md#why-the-sum-does-not-reduce-to-05vn);
at N=3 it is the energies alone
([why](EQ021_FINDINGS.md#what-is-different-at-n3)), from N=4 on both.

## Phase 3: mirror symmetry proof

### Ingredients (all verified)

1. **R|ψ_k⟩ = (−1)^(k+1) · |ψ_k⟩** (residual 10⁻¹⁶)
   
   Proof: sin(πk·(N−i)/(N+1)) = sin(π·k − πk(i+1)/(N+1))
   = sin(πk)cos(πk(i+1)/(N+1)) − cos(πk)sin(πk(i+1)/(N+1))
   = 0 − (−1)^k · sin(πk(i+1)/(N+1))
   = (−1)^(k+1) · sin(πk(i+1)/(N+1)).
   
   So R maps ψ_k(i) → ψ_k(N−1−i) = (−1)^(k+1) · ψ_k(i). ✓

2. **R·T_b·R = T_{N−2−b}** (residual 0, exact)
   
   R maps site b to site N−1−b, so bond (b, b+1) maps to bond
   (N−1−b, N−2−b) = (N−2−b, N−1−b) after reordering, which is bond
   N−2−b. ✓

3. **R·H_XY·R = H_XY** for uniform J (sum over bonds is symmetric).
   ✓

4. **R·D·R = D** for uniform γ₀ Z-dephasing (sum over sites is
   symmetric, and R·Z_i·R = Z_{N−1−i}). ✓

5. Combined: **[L_A, R_sup] = 0** where R_sup ρ = R·ρ·R is the
   superoperator lift. Under bond-b perturbation,
   R_sup · L_B(b) · R_sup = L_B(N−2−b). ✓

### The proof for c_1(b) = c_1(N−2−b)

Let ρ_0 be any reflection-symmetric initial state, meaning
R · ρ_0 · R = U · ρ_0 · U† for a product U of single-site unitaries
that is a symmetry of the chain whichever bond is changed,
[L_B(b), U_sup] = 0 for every b, with U_sup(ρ) = U·ρ·U†. Among them are
U = I, U = (−1)^n̂ = ∏_i Z_i and U = ∏_i X_i.

For ψ_k + vac initial states, R·|ψ_k+vac⟩ = |vac⟩ + (−1)^(k+1) · |ψ_k⟩.
For odd k this equals the original state (R-invariant, U = I). For
even k the coherence changes sign, and that is conjugation by
U = (−1)^n̂.

Claim: under bond-b perturbation, the per-site purity at site i in
the B chain equals the per-site purity at site N−1−i in the (N−2−b)
chain:

    P_B(b, i, t) = P_B(N−2−b, N−1−i, t)

Proof: L_B(b) propagation under ρ_0 gives ρ_B(b, t) =
exp(L_B(b) t) ρ_0. Apply R_sup:
R_sup · ρ_B(b, t) = exp(R_sup · L_B(b) · R_sup · t) · R_sup · ρ_0
                  = exp(L_B(N−2−b) · t) · R_sup · ρ_0.

For the purity of the marginal at site i:
P_B(b, i, t) = Tr[(Tr_{¬i}(ρ_B(b, t)))²]
            = Tr[(Tr_{¬i}(R_sup·R_sup·ρ_B(b, t)))²] (insert R² = I)
            = Tr[(Tr_{¬(N−1−i)}(R_sup·ρ_B(b, t)))²] (reflection maps
              site i → site N−1−i in the marginal)
            = Tr[(Tr_{¬(N−1−i)}(exp(L_B(N−2−b) · t) · R_sup · ρ_0))²]
            = Tr[(Tr_{¬(N−1−i)}(U · ρ_B(N−2−b, t) · U†))²] (R_sup · ρ_0
              = U_sup · ρ_0, and U_sup commutes with the evolution)
            = Tr[(Tr_{¬(N−1−i)}(ρ_B(N−2−b, t)))²] (the marginal is
              turned by U_{N−1−i} alone, which keeps its purity)
            = P_B(N−2−b, N−1−i, t). ✓

Therefore α_i(δJ at bond b) = α_{N−1−i}(δJ at bond N−2−b), and

    Σ_i ln(α_i(δJ at b)) = Σ_i ln(α_{N−1−i}(δJ at N−2−b))
                         = Σ_i ln(α_i(δJ at N−2−b))

so c_1(b) = c_1(N−2−b). QED.

This holds for ANY reflection-symmetric initial state in this sense
(in particular ψ_k+vac for all k) and any uniform J chain, wherever the
fit fixes c_1 at all: a site purity that never moves (GHZ) gives no α_i.

**Status:** kinematic Tier-1 result. Same class as F70 (ΔN selection
rule). Should be added to ANALYTICAL_FORMULAS.md as F71 or similar
(via chat).

## Phase 4: sign patterns and state dependence

### ψ_2+vac bond profile (new data)

| N | bond 0 | bond 1 | bond 2 | bond 3 | bond 4 | pattern       |
|---|--------|--------|--------|--------|--------|---------------|
| 4 | +0.898 | −0.311 | +0.898 |        |        | same as ψ_1   |
| 5 | +0.281 | +0.357 | +0.357 | +0.281 |        | all +, interior dominates |
| 6 | +0.213 | +0.740 | +0.224 | +0.740 | +0.213 | next-to-endpoint dominant |

Mirror symmetry holds (residuals at most 4.2·10⁻¹⁰). At N=5 and 6 the
sign/magnitude pattern differs drastically from ψ_1+vac.

All profiles on this page are for light that is there at full strength
when the wave starts. If it rises smoothly over the first 4 time units,
N=6 gives (−0.87, +0.31, +1.40, +0.31, −0.87) for ψ_1 and
(+0.06, −0.14, +0.29, −0.14, +0.06) for ψ_2
([script](../simulations/ptf_shifts_and_closure.py)); the mirror
symmetry stays, the signs do not.

### Comparison ψ_1 vs ψ_2

| N | ψ_1 profile                          | ψ_2 profile                          |
|---|--------------------------------------|--------------------------------------|
| 3 | (+0.264, +0.264)                     | (+0.570, +0.570)                     |
| 4 | (+0.898, −0.311, +0.898)             | (+0.898, −0.311, +0.898)             |
| 5 | (+0.922, −0.212, −0.212, +0.922)     | (+0.281, +0.357, +0.357, +0.281)     |
| 6 | (+1.019, +0.660, −1.243, +0.660, +1.019) | (+0.213, +0.740, +0.224, +0.740, +0.213) |

At N=4 ψ_1 and ψ_2 give the same profile (why: the last subsection of
this phase). At N=5, 6 the profiles differ qualitatively: ψ_1 has sign
alternation, ψ_2 has purely positive profile with interior dominance.

### Why sign patterns differ (qualitative)

The bond profile c_1(b) depends on:

- ⟨ψ_k | T_b | ψ_k⟩ (energy shifts of the modes): this is
  2·ψ_k(b)·ψ_k(b+1), largest where both sine amplitudes are large
  (bulk for ψ_1, specific offsets for ψ_2). Only the differences
  between the shifts can count: a shift common to all modes turns X
  and Y by the same angle at every site, and purity does not see that.
- ⟨ψ_m | T_b | ψ_k⟩ for m ≠ k (eigenvector mixing): these determine
  the direction of the rotation.

For ψ_1 (no nodes inside the chain), the density ψ_1(b)·ψ_1(b+1) is
strictly positive but peaked in the centre. ψ_2 has one node, at
i = (N−1)/2. For even N it lies between the two middle sites, and
ψ_2(b)·ψ_2(b+1) is negative on the middle bond alone; for odd N it lies
on the middle site, the products on the two bonds beside it are 0 and
none is negative. A difference in these products need not show in the
profile: at N=4 they differ on the middle bond, and the two profiles are
the same.

A quantitative reconstruction of c_1(b) from these overlaps was not
attempted in this task (Phase 2, last paragraph) but is the natural
next step. For ψ_1, in weak light that is there from
the start, [Which Bond Answers
Most](../experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md) reads which of
them the beats of the chain hear: the one with ψ_3, and the diagonal.

### Why ψ_1 and ψ_2 agree at N=4

As the slope at δJ = 0, c_1(ψ_1+vac, b) = c_1(ψ_2+vac, b) at N=4 for
every b. At N=3, 5, 6 this fails. With mirror-symmetric bonds and equal
light the two starts differ at N=4, for the site purities, only in that
the end sites and the inner sites have changed places.

The purity of a site is 1 − n + n²/2 + |φ|²/2, with n its population
and φ its amplitude in the coherence with the vacuum, both counted
within the excitation (n sums to 1 over the chain).

1. **The two populations add to ½ at every site and every time.** ψ_k
   and ψ_{N+1−k} have the same populations at all times, whatever the
   bonds and the rates
   ([the K partnership, Lemma 4](../docs/proofs/PROOF_K_PARTNERSHIP.md)).
   So ψ_4 has those of ψ_1, and ψ_3 those of ψ_2. The four modes
   together start as the identity, which stays as it is, so the four
   populations add to 1 at every site and those of ψ_1 and ψ_2 to ½.
2. **When the bonds and the light are mirror-symmetric, an end and an
   inner site add to ½ as well**, for each start alone, because n is
   the same at mirrored sites and sums to 1. Together with step 1, the
   ends of the one start have the population of the inner sites of the
   other.
3. **The same holds for |φ|, in equal light.** ψ_1 is even and ψ_2 odd
   under the mirror. On (end, inner) the even half of the hopping is
   [[0, J_0], [J_0, J_1]], the odd half [[0, J_0], [J_0, −J_1]], which
   is the even half with the two places exchanged, less J_1 times the
   identity. That is a common shift, and |φ| does not see it. The
   starts are exchanged in the same way, (end, inner) is
   (0.372, 0.602) in ψ_1 and (0.602, 0.372) in ψ_2, and equal light
   multiplies φ by one factor at every site.

A change of the middle bond keeps the chain mirror-symmetric, so there
the two starts give the same Σ_i ln α_i, for a change of any size. A
change of one outer bond alone breaks the mirror. A change of both
keeps it, and by the mirror symmetry of Phase 3 each of the two has half
of the first-order answer, summed over a site and its mirror site.
So on the outer bonds these sums change places and not the single
sites, and only at first order: with the step δJ = 0.01 of this task
the two values of c_1 are 0.8979 and 0.8975.

Step 1 needs N=4: only there do two modes make up half the identity, at
N=6 it takes three. ψ_k and ψ_{N+1−k} give the same purities
([the chiral mirror law](../docs/proofs/PROOF_PTF_CHIRAL_MIRROR_RATE_LAW.md)),
so at N=4 all four modes have one profile. The argument holds for every
mirror-symmetric choice of the bonds in equal light, with the same two
starts.

## Recommendations for ANALYTICAL_FORMULAS.md

**Do not edit directly.** Report through chat:

1. **Add a new formula entry for the XY OBC single-excitation
   spectrum:**

       E_k = 2J · cos(πk / (N+1)),   k = 1, ..., N
       (XY chain with OBC, hopping J from H = (J/2)(XX+YY))

   This is the quantity appearing in the XY chain's oscillatory
   Liouvillian modes on the Re = −2γ shell, distinct from F2 (which
   is for Heisenberg and describes a different object).

   **Done.** This is F2b in
   [`docs/ANALYTICAL_FORMULAS.md`](../docs/ANALYTICAL_FORMULAS.md),
   typed as `F2bXyChainSpectrumPi2Inheritance`.

2. ~~**Clarify F2:**~~ **Done, and the answer is not what this
   recommendation guessed.** It asked for a note that F2 refers to
   "the Heisenberg w=1 sector with a specific boundary/Pauli-string
   convention". There is no such object: the Pauli XY-weight-1 span
   is not L-invariant and has no spectrum. F2's object is the (0,1)
   coherence block, N-dimensional with N−1 oscillating modes, which
   is why the count is N−1 and not N. D10 carries the derivation and
   its Step 6 carries the scope; ANALYTICAL_FORMULAS F2 states it.
   See the Phase 1 verdict above.

3. **Add the mirror-symmetry identity for c_1:**

       c_1(N, b, ρ_0) = c_1(N, N−2−b, ρ_0)
       for any reflection-symmetric ρ_0 (in the sense of Phase 3)
       from which c_1 can be read, on the uniform XY+γ₀ chain.

   This is a kinematic Tier-1 result, proof in Phase 3 above. Same
   rigour as F70.

## Files

- `simulations/eq021_obc_sine_basis.py` (Phases 1-4)
- `simulations/results/eq021_obc_sine_basis/phase1_spectral_comparison.json`
- `simulations/results/eq021_obc_sine_basis/phase2_matrix_elements.json`
- `simulations/results/eq021_obc_sine_basis/phase3_mirror_verification.json`
- `simulations/results/eq021_obc_sine_basis/phase4_psi2_bond_profile.json`
- `simulations/results/eq021_obc_sine_basis/summary.json`
- `simulations/results/eq021_obc_sine_basis/run.log`
