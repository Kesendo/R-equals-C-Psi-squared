# The lens follows M: when the (1,1) block's slowest mode reads out a mode of the (0,1) block

**Date**: 2026-12-22 · **Status**: Theorems A, B and C proven; away from the limits, measured
**Gate**: [`lens_follows_m_gate.py`](../../simulations/dynamics/lens_follows_m_gate.py)

<!-- STAGE 0 SWEEP RECORD
experiments/dynamics/CONCENTRATOR_GEOMETRY.md, "Closed-form verdict": the two printed rows this explains
simulations/dynamics/psi_opt_block_gate.py: their overlaps
compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, site_resolved_vacuum_block: the question; concentrator_amplitude_signs: the lens's own degeneracy
docs/proofs/PROOF_WEIGHT1_DEGENERACY.md, "The count as a plane crossing": W and its spectrum at equal light; "The Zeno end", Theorem E: its bond weight |t|²/(γ_i + γ_j) with one rate large gives Theorem B's rate where all rates are large
experiments/mirror/F87_WINDOWED_CONVERSE_PER_BLOCK.md: the first-order dephasing matrix per frequency, the D_ω of Theorem A
experiments/mirror/PALINDROMIC_PARTNER_MODE.md: dominant singular vectors read off a Liouvillian mode, in another block
docs/ANALYTICAL_FORMULAS.md: F152 (M), F143 (the Gram form of W), F154 (D compressed to frequency spaces of the (1,1) block, on the mirror-balanced locus)
docs/proofs/PROOF_UNIFORM_LAW.md B0: the path's modes and u_k² + u_{N−k}² = 2/N
docs/proofs/derivations/D10_W1_DISPERSION.md: the one-magnon Hamiltonian
Searched, nothing on this question: docs/GLOSSARY.md, docs/CAUGHT_ERRORS.md, fw.Confirmations
-->

## What this is about

A chain of qubits stands in light, one of them in much more light than the others. The *lens* takes
the slowest decaying pattern of a single excitation on that chain, an N×N matrix, and reads its
strongest component, the dominant singular vector. Finding that pattern is an N²×N² problem. Next to
it sits a much smaller one, the N×N operator M that moves the coherences between the empty chain and
one excitation. On two rows of [the concentrator page](../../experiments/dynamics/CONCENTRATOR_GEOMETRY.md)
the lens returned, to several digits, the shape of a mode of M.

This page proves three limits in which it has to, and in two of them the shape is a known wave:

- **A**, the coupling is strong against all the light: a standing wave of the whole chain. This is the
  N = 7 row.
- **B**, one site is so bright that the excitation hardly gets out of it: that site itself. Strong
  light on one site freezes the hopping across its bonds, so what sits there stays.
- **C**, one end is bright and the rest nearly dark: a quarter wave on the dark rest,
  sin(πl/(2N − 1)). This is the N = 5 IBM row.

Away from these limits the match can fail. Under equal light at J = γ the
best overlap with any mode of M is 0.72 at N = 5.

## The two operators

G is a connected graph on N ≥ 3 sites, 𝓛 its Laplacian, γ_l ≥ 0 the rates, Γ = diag(γ_l), and
H = J·Σ_b(XX + YY + ZZ) with J real and not zero. Write E_l = |l⟩⟨l|.

    M = −2iJ·𝓛 − 2Γ                                       (the (0,1) block, F152)
    K(X) = 2iJ·[𝓛, X] − 2(ΓX + XΓ) + 4·Σ_l γ_l X_ll E_l       (the (1,1) block)

K acts on N×N matrices X. The first term is −i[H, X] with the one-magnon Hamiltonian
const − 2J𝓛. The other two are the dephasing: X_ab decays at 2(γ_a + γ_b) for a ≠ b, and X_aa does not
decay. Without the last term, the *refill*, K is X ↦ M̄X + XM̄†, two copies of M.

Assume γ_a + γ_b > 0 for a ≠ b. The Hermitian part of K, call it D (the last two terms), is then
negative definite on matrices with zero diagonal and zero on diagonal ones. If Kx = iωx with ω real,
then Dx = 0, so x is diagonal; [𝓛, x] has zero diagonal, so ω = 0 and x commutes with 𝓛, which on a
connected graph makes it a multiple of the identity. So the identity spans the kernel and every other
eigenvalue has negative real part. Since K preserves the trace, every other eigenmatrix is traceless.

The **lens vector** is the dominant singular vector of an eigenmatrix of the slowest non-zero
eigenvalue. All comparisons are of componentwise magnitudes.

## Theorem A: strong coupling

Let 𝓛 have simple spectrum λ_k with real orthonormal eigenvectors u_k; the path has. For each
difference ω let Ω_ω be the span of the matrices u_j u_kᵀ with λ_j − λ_k = ω, and D_ω the compression
of D onto it, a real symmetric matrix built from the u_k and the rates alone:

    ⟨u_j u_kᵀ, D u_m u_nᵀ⟩ = −2·δ_jm δ_kn·(g_j + g_k) + 4·Σ_l γ_l u_j(l)u_k(l)u_m(l)u_n(l),
    g_k = Σ_l γ_l u_k(l)²,

(within one Ω_ω no two of its matrices share an index on one side only, which is why Γ enters
diagonally). Let d be the largest eigenvalue of all the D_ω, the one of the identity left out.

> **Theorem A.** Suppose d is attained once, or once in Ω_ω and once in Ω_−ω, with eigenmatrix
> X = Σ c_j u_j u_σ(j)ᵀ, and suppose the largest |c_j| is attained by one j only. Then as J → ∞ the
> lens vector and one eigenvector of M both tend to u_j (or, for the partner −ω, to u_σ(j)), and the
> overlap of their magnitudes is 1 − O(J⁻²). If that u_j vanishes at no site it is 1 − O(J⁻⁴).

*Proof.* K/J = 2i·ad_𝓛 + D/J. The first term is anti-Hermitian with eigenspaces Ω_ω, and D/J is an
analytic perturbation of it. By the reduction process (Kato, *Perturbation Theory for Linear
Operators*, II.2) the eigenvalues of K are 2iJω + d′ + O(1/J), d′ running through the spectra of the
D_ω, and where d′ is simple in D_ω the eigenmatrix is analytic in 1/J with limit the eigenvector of
D_ω. So for large J the slowest non-zero eigenvalue is the one belonging to d, or the conjugate pair.

For fixed ω and j there is at most one k with λ_k = λ_j − ω, and different j have different k, since
the spectrum is simple. So every matrix in Ω_ω has the form Σ c_j u_j u_σ(j)ᵀ with σ injective, and
that *is* a singular value decomposition: singular values |c_j|, left vectors u_j, right vectors
u_σ(j). The largest is simple by hypothesis, so the lens vector is analytic in 1/J with limit u_j.
M/J = −2i𝓛 − 2Γ/J has simple spectrum at J = ∞, so its eigenvector near u_j is analytic too. Two unit
vectors of non-negative entries at distance δ have overlap 1 − δ²/2, and δ = O(1/J).

For the last claim put ε = 1/J. 𝓛 and Γ are real, so complex conjugation turns K(J) into K(−J) and
M(J) into M(−J). For K this maps the eigenspace of K/J at 2iω to itself. Take each vector as its spectral
projector applied to the real limit vector, normalised; then v(−ε) = conj v(ε). Then
|v(l)|² = v(ε)(l)·v(−ε)(l) is even in ε, and where the limit is not zero so is |v(l)|. Both magnitudes
are then within O(ε²) of |u_j(l)|, and δ² = O(ε⁴). ∎

**What carries it is not weak mixing.** At ω = 0 the matrix D_0 is −4·diag(g) + 4·Σ_l γ_l u_j(l)²u_k(l)²,
and it can mix the u_k u_kᵀ strongly: on the IBM profile the three largest weights of the slowest mode
are 0.894, 0.241 and 0.225. The mixture is still diagonal in the orthonormal u_k, and a singular value
decomposition reads such a mixture apart.

**On the path almost every profile qualifies, with one named exception.** Here
u_k(l)² = (2/N)·cos²(πk(l − ½)/N) for k ≥ 1 and u_0(l)² = 1/N.

At even N, u_0² and u_{N/2}² are both 1/N at every site. Hence u_0u_0ᵀ − u_{N/2}u_{N/2}ᵀ is an
eigenvector of D_0 for every profile, with eigenvalue −4γ̄, γ̄ the mean rate, and every other
eigenvector of D_0 with a different eigenvalue has c_0 = c_{N/2}. The first is never the slowest. The trace of D_0 is
−4Nγ̄ + 4·Σ_l γ_l·Σ_k u_k(l)⁴, and Σ_k u_k(l)⁴ ≥ 1/N since the N squares sum to one. So the N − 1
eigenvalues beside the identity's zero average at least −4γ̄, strictly more when some rate is
positive: equality at a site would need u_1² = u_2² = 1/N there, cos²θ = cos²2θ = ½, which no θ
satisfies. (At N = 4, where u_2 is the flat one, u_1² = 1/N would need cos²θ = ½ at θ = π/8 or 3π/8.)

> **Lemma.** At even N let c be an eigenvector of the largest eigenvalue d of D_0 beside the
> identity's. Then |c_0| = |c_{N/2}| is smaller than the largest |c_k|.

*Proof.* μ = d + 4γ̄ > 0 by the trace bound, so c_0 = c_{N/2}. For 1 ≤ k ≤ m = N/2 − 1 put
a_k = c_k − c_{N−k}, b_k = c_k + c_{N−k} and g_k = γ̄ + φ_k; u_k² + u_{N−k}² = 2/N gives
φ_{N−k} = −φ_k. Rows k and N − k of D_0c = dc added, less twice row 0, read μ(2c_0 − b_k) = 4φ_k a_k.
Tracelessness reads Σ_k b_k = −2c_0. Suppose c_0 = 1 and all |c_k| ≤ 1. Let x = max|φ_k|/γ̄ ≤ 1. If
x = 0 then every b_k = 2, against the trace. If x > 0 take j with g_j = γ̄(1 − x). The Rayleigh
quotient of e_j with the identity projected out, and Σ_l γ_l u_j(l)⁴ ≥ g_j²/(Nγ̄) by Cauchy-Schwarz,
give μ ≥ 4γ̄x(N − 2 + x)/(N − 1). So 4|φ_k|/μ ≤ 1 + δ with δ = (1 − x)/(N − 2 + x) ≤ 1/(N − 2), and

    2 − b_k ≤ (1 + δ)|a_k| ≤ (1 + δ)(2 − |b_k|).

A negative b_k therefore has |b_k| ≤ 2δ/(2 + δ). The m of them must sum to −2, which needs
(m − 1)δ ≥ 2; but (m − 1)δ ≤ (N/2 − 2)/(N − 2) < ½. ∎

> **Corollary.** For N = 3 to 7 Theorem A applies to almost every rate profile.

*Proof.* Two limit rates coincide (beyond ω ↔ −ω), or two squared weights tie in some eigenvector
other than the identity, the flat one, and beyond c_0 = c_{N/2}, only on the zero set of a polynomial
in the rates: a discriminant for the rates, a resultant for the weights. It is non-zero at one integer profile for each N
(gate A2), so its zero set is null. Off it d is attained as Theorem A asks and its largest weight is
unique, by the Lemma also at even N. ∎

**Equal light is in the null set.** There D_0 = 4γ(W − I) with the W of
[PROOF_WEIGHT1_DEGENERACY](PROOF_WEIGHT1_DEGENERACY.md), whose second eigenvalue is 1/N. The
largest limit rate is −4γ(1 − 1/N), and many modes share it, 18 of them at N = 5. Theorem A is then
silent, and which mode is slowest is settled at higher order in 1/J.

## Theorem B: one bright site

Now J is fixed and the rate h of one site, call it 0, grows.

> **Theorem B.** Let G stay connected when site 0 is removed, and let the other rates satisfy
> γ_a + γ_b > 0. As h → ∞ the slowest non-zero eigenvalue of K is
>
>     −(4J²/h)·deg(0)·N/(N − 1) + o(1/h),
>
> its eigenmatrix tends to E_0 − (1/(N − 1))·Σ_{l≠0} E_l, and the lens vector tends to e_0. So does
> the eigenvector of M's fastest mode, and the overlap of their magnitudes is 1 − O(h⁻⁴).

*Proof.* K/h = D_0′ + K_1/h, where D_0′ is the dephasing of site 0 at unit rate and K_1 is K at h = 0.
D_0′ is Hermitian: it is zero on E_0 and on matrices supported on the other sites, and −2 on the
elements linking 0 to another site. The compression of K_1 onto its kernel is zero on E_0, because
[𝓛, ·] moves E_0 only to linking elements, and on the other sites it is the K′ of the same form as K
with 𝓛 replaced by its principal submatrix 𝓛′. 𝓛′ is the Laplacian of G without 0 plus a diagonal, so
the kernel argument above applies to K′ word for word: its kernel is spanned by the identity I′ of the
other sites, and its other eigenvalues have negative real part. Hence the eigenvalues of K
that stay bounded tend to those of 0 ⊕ K′. Exactly two of them tend to zero. One is the exact zero of
the identity. The other is not zero, so it is the slowest for large h, and any limit of its normalised
eigenmatrix lies in the span of E_0 and I′ and is traceless. That leaves E_0 − I′/(N − 1).

Its singular values are 1 and 1/(N − 1) < 1, so the lens vector tends to e_0. M/h tends to −2E_0,
whose eigenvalue −2 is simple, so M's fastest eigenvector tends to e_0.

For the rate, normalise X_00 → 1, X_bb → −1/(N − 1), and let Λ be the eigenvalue. The (0, b) equation
of KX = ΛX gives, for b adjacent to 0, h·X_0b → iJ·N/(N − 1), and h·X_0b → 0 for the other b; X_b0
gives the conjugate. The (0, 0) equation is Λ·X_00 = 2iJ·Σ_{b~0}(X_0b − X_b0), so
h·Λ → 2iJ·deg(0)·2iJ·N/(N − 1). The two eigenvalues near zero are 0 and this, distinct at order 1/h,
so the eigenmatrix is analytic in 1/h.

For the overlap, compare first orders. M's vector has entries of modulus |J|/h at the neighbours of 0
and O(h⁻²) at the other sites. The lens vector is the top eigenvector of XX†; its entry at a neighbour
b is (X_b0 X̄_00 + X_bb X̄_0b)/(1 − 1/(N − 1)²), which with the values above has modulus |J|/h as well, and it
is O(h⁻²) at the other sites. So the magnitudes differ by O(h⁻²) and the overlap is 1 − O(h⁻⁴). ∎

On the path the hypothesis says that the bright site is an end.

**How bright is bright.** The leak has to be slower than the slowest decay on the other sites, so when J is
above those rates h has to beat J² divided by them. With [h, 0.001, 0.001, 0.001, 0.001] at J = 1 the lens still
ignores the bright site at h = 1000, a million times brighter than the rest. That regime is Theorem C's.

**A bright site inside the chain cuts it.** The limit space is then spanned by E_0 and the identity of
each piece. If the largest weight sits on a piece of two or more sites, its singular value is repeated
and the limit singles out no vector. At a bright centre with two equal pieces that is what happens: the slowest mode
is one piece against the other (gate B2). If it sits on a single site alone, the lens reads that site.

## Theorem C: a bright end on a dark chain

> **Theorem C.** On the path with sites 0, …, N − 1 let site 0 have rate h and the others rate zero.
> As h → ∞ the lens vector tends to the quarter wave
>
>     w(l) ∝ sin(πl/(2N − 1)),
>
> and so does the eigenvector of M's slowest mode. The slowest rate is −(4J²/h)·s + o(1/h), s the root
> between the two smallest w_k(1)² below of 1 + Σ_k w_k(1)²/(w_k(1)² − s) = 0. For every accuracy there
> is an h₀, and for each h > h₀ a bound on the other rates, such that all this holds to that accuracy.

*Proof.* As in Theorem B the bounded eigenvalues live on E_0 and the matrices Y on the other sites, now
with K′ = 2iJ·ad_𝓛′. The kernel of K is still the identity's: Dx = 0 leaves x = x_00E_0 ⊕ Y, the linking
elements of [𝓛, x] = ωx/(2J) read Yv = x_00v, and v is cyclic for the tridiagonal 𝓛′, so for ω = 0 Y is x_00
times the identity, and for ω ≠ 0, where Y is nilpotent, x_00 = 0 and Y = 0. 𝓛′ is the path Laplacian with one extra unit at site 1; its eigenvectors are
w_k(l) ∝ sin(θ_k l), θ_k = (2k − 1)π/(2N − 1), k = 1, …, N − 1, all of the same norm before scaling,
and its spectrum 2 − 2cos θ_k is simple. The next order comes from the linking elements, which decay at
2h: X_0· = (iJ/h)(vᵀY − x_0vᵀ) with v = 𝓛_·0, so v = −e_1, and back,

    dY = −(2J²/h)·(vvᵀY + Yvvᵀ − 2x_0vvᵀ),      dx_0 = −(4J²/h)·(x_0 − vᵀYv).

Compress this onto each eigenspace of ad_𝓛′. With κ_k = (4J²/h)·w_k(1)², a matrix w_jw_kᵀ, j ≠ k, decays at
(κ_j + κ_k)/2, and vvᵀY links no two different matrices of one eigenspace. The populations obey
dp_k = −κ_k(p_k − x_0) and dx_0 = −Σ_k κ_k(x_0 − p_k). (Weights and singular vectors read off as in Theorem A.)

A population mode of rate −s ≠ 0 has p_k = κ_k x_0/(κ_k − s), and x_0 = −Σp_k from the trace gives
F(s) = 1 + Σ_k κ_k/(κ_k − s) = 0. Now κ_k is proportional to sin²θ_k, whose smallest value is at k = 1
alone: θ_1 is π/(2N − 1) from 0 and the last θ is 2π/(2N − 1) from π. Below κ_1 F is positive, so the
smallest root lies between κ_1 and the next value κ′. At the midpoint the terms of κ_1 and κ′ add to
2(κ′ − κ_1)/(κ′ − κ_1) = 2, plus the 1 and the other positive terms, and F increases between them,
so the root is below (κ_1 + κ′)/2 and hence below every (κ_j + κ_k)/2. The slowest mode is this one, and
it is simple. In it only p_1 is negative relative to x_0, and |p_1| = x_0 + Σ_{k≥2}p_k exceeds x_0 and every
other p_k. So the largest singular value is |p_1|, simple, with singular vector w_1.

M loses its bright site the same way: on the other sites it is −2iJ𝓛′ − (2J²/h)vvᵀ to this order, its modes tend to the w_k,
at rates κ_k/2, and the slowest is w_1. The slowest non-zero eigenvalue of K and the slowest of M are simple and separated in real part at each large h,
so they and their vectors move continuously when the other rates are switched on. ∎

## The two printed rows

Both are at J = 1.

- **N = 7, [0.344, 0.001 ×6].** The light is weak against J everywhere: Theorem A. Its limit wave is
  u_6, magnitudes 0.119, 0.333, 0.482, 0.535, 0.482, 0.333, 0.119. The overlap with
  the printed row is 0.999998.
- **N = 5, the IBM row.** The bright end is at 2.336, the others at most 0.099: Theorem C's side. The
  quarter wave sin(πl/9) is 0, 0.228, 0.429, 0.577, 0.657 against the printed
  0.099, 0.239, 0.428, 0.572, 0.651. Without site 0 the overlap is 0.9999. The 0.099 at site 0 is what
  a finite h leaves there, and it takes the whole overlap down to 0.995.

So the monotonic gradient of the IBM row is the shape of a wave that is shut out at one end and free at
the other.

## Away from the limits

The gate follows the IBM row through 99 couplings from J = 0.1 to 5. At each of them the lens vector
overlaps some mode of M by at least 0.9998, but not always the slowest. Up to J = 0.33 it is the fastest,
the bright site of Theorem B; from there the slowest. Between about J = 1.43 and 2.01 the slowest
eigenvalue is a complex pair; its two members have the lens vectors of the two M modes that make it up,
so the lens has two answers there. This good agreement at every J is measured, on this profile.
