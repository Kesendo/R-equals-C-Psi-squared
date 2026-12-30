# PROOF F86e: The Strongest Coupling Between the Two Lowest Rates, √(3 + 3√3) in a Long Chain

**Status:** Tier 1. For the block c = 2 by hand, with exact tests: the pieces V_inter·V_interᵀ falls into, the limit √(3 + 3√3), one equation for every N ≥ 8, and the value 2√2 at N = 7. For c ≥ 3 two bounds by hand, and why no bond joins the uniform state to the top pair; the limit itself is open there.
**Date:** 2026-12-25
**Registry:** [F86e](../ANALYTICAL_FORMULAS.md#f86)
**Authors:** Thomas Wicht, Claude (Opus 5.6)
**Hub:** [the Q-peak hub](PROOF_F86_QPEAK.md)
**Gate:** [`f86e_inter_channel_limit_gate.py`](../../simulations/f86e_inter_channel_limit_gate.py)
**Related:** [the EP mechanism](PROOF_F86A_EP_MECHANISM.md) (where σ₀ enters, Q_EP = 2/σ₀); [Slow-Mode R-Parity](../../experiments/spectral/SLOW_MODE_R_PARITY.md) (V_inter under the chain's mirror).

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader)

docs/ANALYTICAL_FORMULAS.md: F86e (σ₀ as a commutator norm), F125 (the map that adds one excitation to ket and bra at the same site goes through all of [H, ·] on the chain; Section 8 is the same map without its signs), F2b (the free walk's band on the open chain), F151 (the signs (−1)^(sum of the occupied sites) turn the hopping over), F71 (the chain's mirror)
compute/RCPsiSquared.Core/F86/SigmaZeroCommutatorNormClaim.cs: the norm; compute/RCPsiSquared.Core/F86/SigmaZeroChromaticityScaling.cs: the values and the number 2√(2(c − 1)); compute/RCPsiSquared.Core/F86/F86OpenQuestions.cs, Item 5: the question
experiments/spectral/SLOW_MODE_R_PARITY.md, Step 6: V_inter keeps the parity of the site that differs, the mirror exchanges the two halves at even N
compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, f86b_obstruction_core_overreach: routes that fail read as a form that does not exist
Searched, nothing on this question: docs/GLOSSARY.md, simulations/framework/confirmations.py, compute/MirrorWorld/

Adjacency: F151's sign gauge is the one that frees the pieces of their minus signs here; the halves of SLOW_MODE_R_PARITY Step 6 are the pieces with even and with odd i + 1.
-->

---

## What this is about

A spin chain stands in light. A coherence between two of its states fades the faster, the more sites the two states differ in: at one rate when they differ at one site, at three times that rate when they differ at three. The hopping between neighbouring sites carries coherences from the one rate to the other and back, and the strongest such coupling is one number, σ₀. The two-level picture of the resonance puts its exceptional point at Q = 2/σ₀, so it matters what σ₀ does as the chain grows.

For one excitation on the one side and two on the other, it grows with every site and ends at √(3 + 3√3) = 2.8629. The reason can be seen by following the excitations. One of them is shared by both sides, the other is extra. Whatever couples the two rates moves the shared one by a step and leaves the extra one where it is. So the shared one walks along the chain, to the left or to the right of the extra one. At every inner site two such walks begin, one to each side, and a single operator belongs to the first step of both. On a long enough chain that one operator is enough to hold a state at the site, above everything the free walks can reach.

## The setting

N ≥ 3 sites, numbered 0 to N − 1, H = (J/2)·Σ_l (X_l X_{l+1} + Y_l Y_{l+1}), Z light at the rate γ on every site. H moves an excitation to a neighbouring site with amplitude J; J = 1 here, σ₀ scales with J.

The block (n, n+1) holds the coherences |A⟩⟨B| with n excited sites in A and n + 1 in B; its chromaticity is c = n + 1 for n + 1 ≤ (N + 1)/2. Under the light |A⟩⟨B| fades at 2γ per site at which A and B differ. They differ at one site when B = S ∪ {e} and A = S; write

  [S; e] = |S⟩⟨S ∪ {e}|,  S the shared excitations, e the extra one.

They differ at three when A = T ∪ {a} and B = T ∪ {b, c}. **V** = V_inter is the part of [H, ·] that leads from the second kind to the first, and **σ₀(c, N)** is its largest singular value.

## Statement

1. **The pieces.** For c = 2, V·Vᵀ is an orthogonal sum of N − 2 pieces, one for each site i that is not an end, and two zeros. Piece i is made of two walks that both start at i: one to the left, with the extra excitation at i + 1, and one to the right, with the extra excitation at i − 1.
2. **The limit.** For c = 2, σ₀ rises strictly with N and tends to √(3 + 3√3) = 2.8628923177.
3. **Every N.** For c = 2 the largest value sits on the middle piece. At N = 7 it is exactly 2√2. From N = 8 on it is √λ with λ = 4 + 4·cosh θ, and for N = 2m + 1

  λ = 6 + 3·sinh((m − 1)θ)/sinh(mθ).

4. **The larger blocks.** For every c ≥ 2, σ₀(c, N) ≤ √(c − 1)·σ₀(2, N), it grows with N, and

  8(c − 2) + 3 + 3√3 ≤ lim σ₀(c, N)² ≤ (c − 1)(3 + 3√3).

5. **One shared excitation more.** While 2n ≤ N, every singular value of the block (n − 1, n) is one of the block (n, n + 1), so σ₀(c, N) ≥ σ₀(c − 1, N). And for c ≥ 3 no bond joins |c_1⟩, the uniform state of the coherences that differ at one site, to a top vector of V·Vᵀ.

## Proof

### 1. What V does

Take |T ∪ {a}⟩⟨T ∪ {b, c}|. One hop makes the ket's sites part of the bra's only if it joins a with b or a with c: any other hop leaves a site of the ket outside the bra. If a and b are neighbours, the hop a → b on the ket gives [T ∪ {b}; c], and the hop b → a on the bra gives −[T ∪ {a}; c]. In both, c is the extra one. For a function ψ on the coherences [S; e] therefore

  (Vᵀψ)(T; a; b, c) = (ψ[T ∪ {b}; c] − ψ[T ∪ {a}; c]), if a is next to b,
           + (ψ[T ∪ {c}; b] − ψ[T ∪ {a}; b]), if a is next to c.  (1)

Each bracket is one step of one shared excitation, with the extra one and all others standing still.

### 2. The pieces at c = 2

Here T is empty and S is one site s. The step s → s′ beside e is read by two operators, |s⟩⟨{s′, e}| and |s′⟩⟨{s, e}|. One operator reads two steps at once only when a lies next to both b and c, that is a = i, {b, c} = {i − 1, i + 1}: the first step of the walk to the left from i beside e = i + 1, and the first step of the walk to the right from i beside e = i − 1. Nothing else joins two walks. With

  x_k = ψ[i − k; i + 1] (k = 0..i),  y_k = ψ[i + k; i − 1] (k = 0..N − 1 − i),  p = x₀ − x₁,  q = y₀ − y₁,

  ‖Vᵀψ‖² = Σ_{i=1}^{N−2} [ (p + q)² + p² + q² + 2·Σ_{k≥1}(x_k − x_{k+1})² + 2·Σ_{k≥1}(y_k − y_{k+1})² ].  (2)

The coherences [0; 1] and [N − 1; N − 2] have no step and give the two zeros. The walks have a = i and b = N − 1 − i steps, their **arms**, with a + b = N − 1 for every piece.

### 3. The limit

Give x_k and y_k the sign (−1)^k. The matrix M of a piece then has no negative entry. Its rows are

  (Mx)₀ = 2x₀ + 2x₁ + y₀ + y₁,  (Mx)₁ = 4x₁ + 2x₀ + 2x₂ + y₀ + y₁,  (Mx)_k = 4x_k + 2x_{k−1} + 2x_{k+1} (k ≥ 2),

the same with x and y exchanged, and at the end of a finite walk 2x_k + 2x_{k+1} is missing.

On endless walks let t = √3 − 1 and u₀ = 1, u_k = √3·t^{k−1} for k ≥ 1, on both. Then Mu = (3 + 3√3)·u. Row 0: 3 + 3√3. Row 1: 3 + 5√3 + 2√3·t = 9 + 3√3 = √3·(3 + 3√3). The others: 4 + 2t + 2/t = 4 + 2(√3 − 1) + (√3 + 1) = 3 + 3√3.

*From above.* On a finite piece u > 0 and Mu ≤ (3 + 3√3)·u, with a true < at the two ends. Let w be M's eigenvector to its largest eigenvalue λ; all its entries are positive. Then λ⟨w, u⟩ = ⟨w, Mu⟩ < (3 + 3√3)⟨w, u⟩, so λ < 3 + 3√3 for every piece and every N.

*From below.* t < 1, so u is square summable. Cut off after k = K it fits into every piece whose arms are longer than K, and its quotient ⟨u, Mu⟩/⟨u, u⟩ tends to 3 + 3√3 with K.

*Rising.* Extended by zero, w is a function on piece i of the chain with one more site, and (2) gains the square 2w_b² > 0 there. So σ₀(2, N + 1) > σ₀(2, N).

### 4. One equation for every N

Undo the signs of 3. For an eigenvalue λ ≠ 0 of a piece let f₀ = 2p + q, g₀ = p + 2q, f_k = 2(x_k − x_{k+1}) and g_k likewise for k ≥ 1, and f_a = g_b = 0 behind the last step. Then λx₀ = f₀ and λx_k = f_k − f_{k−1}, and the differences of these are

  λp = 2f₀ − f₁,  (λ/2)·f_k = 2f_k − f_{k−1} − f_{k+1} (k ≥ 1),  p = (2f₀ − g₀)/3,

and the same for y, q and g. For λ = 4 + 4·cosh θ, θ > 0, the solution on an arm with a steps is f_k ∝ (−1)^k·sinh((a − k)θ). With R_n = sinh((n − 1)θ)/sinh(nθ) that is f₁ = −R_a·f₀, g₁ = −R_b·g₀, and the two first rows give

  (2λ/3 − 2 − R_a)·(2λ/3 − 2 − R_b) = (λ/3)².  (3)

**How many.** Divide (3) by (λ/3)². On the left stand the two factors 2 − (6 + 3R_a)/λ and 2 − (6 + 3R_b)/λ, on the right 1. As θ grows λ rises and no R_n does, since n·coth(nθ) grows with n; so from θ = 0 on both factors are positive and rise strictly, and their product runs up to 4. Equation (3) therefore has at most one root θ > 0. A root leaves one vector, because the first row gives g₀ from f₀. So a piece has at most one eigenvalue above 8, and it has one exactly when at θ → 0, where R_n → (n − 1)/n, the product lies below 1,

  (7/3 + 1/a)·(7/3 + 1/b) < 64/9.

With a + b = N − 1 this fails for every N ≤ 6, is an equality at a = b = 3 and holds at a = 3, b = 4. From N = 9 on it holds exactly for the pieces with both arms at least 2: there are N − 4 of them, each with one value above 8.

**The middle piece.** R_n = cosh θ − sinh θ·coth(nθ), so the first factor of (3) is K + sinh θ·coth(aθ) with K = 2/3 + (5/3)·cosh θ > 0. Its logarithm is strictly convex in a: with g = K + S·coth v, S = sinh θ, v = aθ, one has g·g″ − g′² = 2KS·cosh v/sinh³v + S²·(2cosh²v − 1)/sinh⁴v > 0. So at a fixed sum a + b the left side of (3) is smallest when the arms are as equal as they can be. At the λ of any other piece the middle one's left side lies below its right side, and its own root lies higher. For N ≤ 7 the gate compares the pieces exactly.

**Odd N.** With a = b = m the root has f₀ = g₀, and (3) becomes 2λ/3 − 2 − R_m = λ/3, that is λ = 6 + 3R_m. As m grows, R_m rises to e^{−θ}, and λ = 6 + 3t with e^{−θ} = t is 3 + 3√3 once more. R_m misses e^{−θ} by about 2·sinh θ·e^{−2mθ}, so two more sites shrink the distance to the limit by the factor t² = 4 − 2√3 = 0.536.

### 5. N = 7 and the number 2√2

8 = (2√2)² is the edge of the band: a free walk whose steps weigh 2 comes as close to it as its length allows and no closer. At N = 7 the middle piece reaches it exactly, by the integer vector (3, −5, 3, −1) on both walks. With the signs taken off, the rows of 3 read

  2·3 + 2·5 + 3 + 5 = 8·3,  4·5 + 2·3 + 2·3 + 3 + 5 = 8·5,  4·3 + 2·5 + 2·1 = 8·3,  2·1 + 2·3 = 8·1.

Shorter chains stay below the edge, longer ones lie above it. That is why σ₀ passes 2√2 at N = 7 and goes on.

| N | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | limit |
|---|---|---|---|---|---|---|---|---|---|---|
| σ₀(2, N) | √6 | 2.65544 | √(5 + √7) | 2.80197 | 2√2 | 2.83935 | 2.84835 | 2.85247 | 2.85614 | √(3 + 3√3) |

### 6. The mirror

The reflection l ↔ N − 1 − l takes [s; e] to [N − 1 − s; N − 1 − e], so it takes piece i to piece N − 1 − i, left walk to right walk. At even N no piece is its own image: the operators even and those odd under the mirror see the same list of values. At odd N the middle piece is its own image and splits into x = y and x = −y. The first part carries σ₀. In the second the first step weighs 1 instead of 3 and nothing exceeds 8, and every other piece occurs once in each part. So for c = 2 the largest value of the odd block lies strictly below that of the even one at every odd N: 2.4495 and 1.4142 at N = 3, 2.7651 and 2.7270 at N = 5, 2.8284 and 2.8176 at N = 7.

### 7. The larger blocks

*From above.* In (1) fix T and let φ_T[s; e] = ψ[T ∪ {s}; e]. The rows with this T are the rows of c = 2 for φ_T with a, b, c outside T. Setting φ_T = 0 when s or e lies in T can only add squares, so these rows sum to at most σ₀(2, N)²·‖φ_T‖². Every [S; e] occurs for the c − 1 choices T = S ∖ {s}. Together ‖Vᵀψ‖² ≤ (c − 1)·σ₀(2, N)²·‖ψ‖².

*From below.* Give each shared excitation a stretch of the chain of its own, two empty sites between the stretches. In one of them put the state u of 3 with the extra excitation, in each of the c − 2 others one free walk (−1)^k·sin(πk/(L + 1)) over L sites. A row of (1) moves one excitation, so the squares add up, and as the stretches grow the quotient tends to 3 + 3√3 + 8(c − 2). The sequence rises with N for the same reason as in 3.

The number 2√(2(c − 1)) = √(8(c − 1)) is the edge for c − 1 free walks. It lies below the lower bound at every c, so σ₀ passes it at every c at a finite length: at c = 2 it meets it at N = 7, at c = 3 it passes 4 between N = 17 and N = 18, at c = 4 it passes 2√6 between N = 31 and N = 32.

| c | 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| lim σ₀ is at least | 2.8629 | 4.0244 | 4.9190 | 5.6742 |
| lim σ₀ is at most | 2.8629 | 4.0487 | 4.9587 | 5.7258 |

### 8. One shared excitation more

At a site where the two sides agree, the site is empty or shared. Let G fill one empty site on both sides, each of them in turn: G(ρ) = Σ_l σ_l⁺ ρ σ_l⁻, so

  (Gψ)[S; e] = Σ_{s ∈ S} ψ[S ∖ {s}; e],

and in the same way on the coherences that differ at three sites, with the sum over T.

*G goes through V.* Put Gψ into the bracket ψ[T ∪ {b}; c] − ψ[T ∪ {a}; c] of (1). Where a site t of T is taken away, the bracket of ψ at T ∖ {t} is left. In the two remaining terms b is taken away in the first and a in the second; both are ψ[T; c], and they cancel. So VᵀG = GVᵀ, for every bond by itself, hence on every network and at any couplings. Gᵀ, which sums over the empty sites, goes through in the same way: a filled in the first term and b in the second give ψ[T ∪ {a, b}; c] twice. Together V·Vᵀ·G = G·V·Vᵀ.

On the open chain more is known. [F125](../ANALYTICAL_FORMULAS.md#f125)'s map W(ρ) = Σ_l c_l† ρ c_l is G with the signs of the Jordan–Wigner strings, and it goes through all of [H, ·]. G does not, because the extra excitation steps onto an empty site and onto a shared one with opposite signs; V holds no such step. On [S; e] the strings give + to the sites on the left of e and − to those on the right, so G + W and G − W fill on one side of e only, and each goes through V. Filling on the left of e and emptying there, done in the two orders, differ by the number of empty sites minus the number of shared ones on that side. So V·Vᵀ keeps e − 2·(shared excitations to the left of e); at c = 2 this is i − 1 on piece i.

*The values come again.* On functions of n − 1 shared excitations GᵀG = GGᵀ + (N + 1 − 2n), so G is one-to-one there as long as 2n ≤ N, and it carries every eigenvector of V·Vᵀ to one with the same value. So σ₀(c, N) ≥ σ₀(c − 1, N).

*What a bond makes of the uniform state.* Let ψ = 1 on every [S; e], which is |c_1⟩ up to its length, and let h_b be the hop across the bond b. Every bracket of (1) vanishes, so [h_b, ·] keeps |c_1⟩ at distance one, and there only the extra excitation has moved: at [S; e] the result is 0 if e is not on b, and if it is, +1 when the other end m of b is in S and −1 when it is not. That is G^{n−1}/n! applied to the function of a single shared site s which is 2n − 1 at s = m and −1 elsewhere, for e on b. It comes up from the block c = 2, and on what comes up from there V·Vᵀ has no value above σ₀(2, N)² < 3 + 3√3. For c ≥ 3 the top lies higher, σ₀(c, N) ≥ σ₀(3, N) ≥ σ₀(3, 5) = 3.4033 > 2.8629. Eigenvectors to different values of a symmetric matrix are orthogonal, so ⟨u₀|[h_b, |c_1⟩]⟩ = 0 for each bond b.

∎

## What it says for F86

In the two-level picture Q_EP = 2/σ₀ goes to 2/√(3 + 3√3) = 0.6986 at c = 2. That pair is not alone. From N = 9 on, N − 4 pairs couple more strongly than any free walk, each held at a site of its own. The value of each runs to √(3 + 3√3) as both ends of the chain recede from its site; a site that stays near one end keeps a lower value, at most 2.8368 two steps from the end and 2.8503 three steps from it. The two-level picture takes one of the pairs, the one in the middle.

At c ≥ 3 the model made of the uniform states and the top pairs of all neighbouring distances does not answer to any bond ([the obstruction proof](PROOF_F86B_OBSTRUCTION.md), Item 2). Section 8 is the reason: that model reads the response on |c_1⟩ alone, and no bond joins it to a top pair. The block itself answers through what the bonds make of |c_1⟩: with these N − 1 directions taken out of it, at most 1.3 % of its response is left at c = 3, N = 5 and 6, for Q from 0.5 to 3, and 0.2 % at Q = 1.5.

The pair itself is explicit. On the coherences that differ at one site its amplitudes are λx₀ = f₀ and λx_k = f_k − f_{k−1} of the middle piece, alternating in sign. The first step from the middle raises them by the factor 1 + R_a, which is 5/3 at N = 7 and tends to √3; from there on they fall with every site, far from the ends of a long chain by the factor √3 − 1 = 0.732. At even N there are two middle pieces, each the mirror image of the other, and the even and the odd combination of them are the two top vectors.

## What stays open

- **The limit at c ≥ 3.** The computed values rise towards the lower bound and stay below it: at c = 3, where it is 4.0244, they are 4.0214 at N = 40 and 4.0233 at N = 60. A state that held two shared excitations at the extra one would lie higher; none shows. A proof that none exists is missing. By Section 8 the only new states at each c are those with Gᵀψ = 0, and V·Vᵀ keeps e − 2·(shared excitations to the left of e) on them too.
- **The typed pair.** [`C2InterChannelAnalytical`](../../compute/RCPsiSquared.Core/F86/Item1Derivation/C2InterChannelAnalytical.cs) still takes the two top vectors from the singular value decomposition.

## Verification

The gate builds V from the hops on bit strings and compares V·Vᵀ with (1) and (2) entry by entry in integers, checks u in numbers a + b√3, decides every comparison of largest values by an integer vector (Mu < zu in every entry with u > 0 puts the largest eigenvalue below z, ⟨u, Mu⟩ > z⟨u, u⟩ puts it above), and shows the lower bound at c = 3 and 4 on the vector of Section 7: the squares of the held excitation and of the free ones add up, in integers. Section 8 is read in integers as well: G and V for every pair of sites, W and V on the chain, the number that is kept, and what a bond makes of |c_1⟩. Two readings are in floating point: the share of the response at c = 3, and the overlap of what a bond makes of |c_1⟩ with the top vectors, which Section 8 proves to be zero from c = 3 on. Typed as [`InterChannelWalks`](../../compute/RCPsiSquared.Core/F86/InterChannelWalks.cs), whose pieces are compared with the whole list of singular values of [`InterChannelSvd`](../../compute/RCPsiSquared.Core/Decomposition/InterChannelSvd.cs).
