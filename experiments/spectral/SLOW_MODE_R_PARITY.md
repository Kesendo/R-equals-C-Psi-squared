# Slow-Mode R-Parity Decomposition: F86 Lives in R-Even, and at Even N the R-Odd Half Repeats It

**Status:** Empirically verified at N = 4, 5, 6 (script `slow_modes_r_parity.py`, dense eigendecomposition of L). Structural connection: R = site-reflection; R maps b_k to (−1)^(k+1)·P·b_k, P = Z^⊗N the fermion parity, so on operators that keep the particle number, such as b_p†·b_q, it acts by the sign (−1)^(p+q) (Step 3; see [Majorana Axis Modes](MAJORANA_AXIS_MODES.md) for the operator-space context). R commutes with L for uniform-γ Z-dephasing on the XY chain, so L block-diagonalizes by R-parity at every N. Two things are proved at every even N: the two R-blocks of the coupling V_inter between the HD-1 and the HD-3 coherences have the same singular values (Step 6), and on the coherences F86 reads the R-odd half of L is the complex conjugate of the R-even half ([The same for L](#the-same-for-l)).
**Date:** 2026-05-15
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Depends on:**
- [Majorana Axis Modes](MAJORANA_AXIS_MODES.md), the R-parity decomposition on the axis of the palindrome (Re(λ) = −Nγ₀)
- [the F86a EP-mechanism proof](../../docs/proofs/PROOF_F86A_EP_MECHANISM.md), [the F86b obstruction proof](../../docs/proofs/PROOF_F86B_OBSTRUCTION.md), the F86 channel-uniform L_eff construction
- Script: [`simulations/spectral/slow_modes_r_parity.py`](../../simulations/spectral/slow_modes_r_parity.py)

---

## Abstract

The site-reflection R commutes with the full Liouvillian L = L_H + L_D for the XY chain under uniform Z-dephasing, so L block-diagonalizes by R-parity. Empirically across N = 4, 5, 6:

1. **Stationary subspace (Re(λ) = 0) is exclusively R-even** at all N, with dimension N + 1 (the powers I, M_z, M_z², ..., M_z^N of the conserved total Σ σ_z_l).
2. **First slow band (Re(λ) = −2γ₀) is R-balanced**: 16/16 at N=4, 26/24 at N=5, 36/36 at N=6 (at odd N there is one odd k more than there are even ones).
3. **Fine-structure bands between absorption-grid steps are often R-parity-exclusive**, with R-even and R-odd peaks separated by small splits (~10⁻³ to 10⁻² at N = 4, γ₀ = 0.05).

The F86 channel-uniform vectors |c_k⟩ are R-invariant by construction (uniform sums over HD-k coherences). Therefore F86's L_eff lives entirely in the R-even half of the slow-mode spectrum. What the R-odd half holds depends on N. F86 reads coherences |a⟩⟨b| whose two sides differ at an odd number of sites. On those the R-odd half is at every even N the complex conjugate of the R-even one and repeats it ([The same for L](#the-same-for-l)); at odd N the two halves differ.

---

## Background: R as a Liouvillian symmetry

R is the site-reflection l ↔ N−1−l on the spin chain. Its action on operator space is R_op = R_h ⊗ R_h where R_h is the permutation matrix that reverses computational-basis bit order. For uniform Z-dephasing γ on a chain with uniform J:

- L_H = −i[H, ·]. The XY chain Hamiltonian H = (J/2)·Σ(X_l X_{l+1} + Y_l Y_{l+1}) is R-symmetric (bond at l ↔ bond at N−2−l, with R sending site l to N−1−l). So [L_H, R_op] = 0.
- L_D = γ·Σ_l (σ_z_l ⊗ σ_z_l − I). Each summand is R-symmetric pair-by-pair under l ↔ N−1−l. So [L_D, R_op] = 0.
- Hence [L, R_op] = 0, and L decomposes into R-even (R_op = +1) and R-odd (R_op = −1) blocks.

Under Jordan-Wigner, R maps b_k to (−1)^(k+1)·P·b_k, P = Z^⊗N the fermion parity, so on operators that keep the particle number, such as b_p†·b_q, it acts by the sign (−1)^(p+q) (Step 3). The single-particle dispersion ε(k) = 2J·cos(πk/(N+1)) satisfies ε(N+1−k) = −ε(k); the particle-hole partners k and N+1−k carry opposite R-parities at even N and equal ones at odd N (Step 4; see [Majorana Axis Modes](MAJORANA_AXIS_MODES.md)).

---

## Empirical findings (J = 1.0, γ₀ = 0.05; reproduce with `python simulations/spectral/slow_modes_r_parity.py N`)

### Stationary subspace (Re(λ) = 0): exclusively R-even

| N | dim ker(L) | R-even | R-odd |
|---:|---:|---:|---:|
| 4 | 5 | 5 | 0 |
| 5 | 6 | 6 | 0 |
| 6 | 7 | 7 | 0 |

The stationary subspace dimension equals N + 1: the conserved diagonal observables are the powers I, M_z, M_z², ..., M_z^N where M_z = Σ_l σ_z_l. M_z is a sum over all sites, so it and its powers are R-invariant. The structural reason for the R-asymmetry of the stationary subspace is that all conserved quantities are R-symmetric to begin with. The same holds on every connected graph of such bonds with light on every site: the stationary operators are the N + 1 projectors onto fixed excitation number (Theorem 2 of [the complement connection](../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md)), and every permutation of the sites keeps them.

### First slow band (Re(λ) = −2γ₀): R-balanced

| N | total at Re = −2γ₀ | R-even | R-odd |
|---:|---:|---:|---:|
| 4 | 32 | 16 | 16 |
| 5 | 50 | 26 | 24 |
| 6 | 72 | 36 | 36 |

These modes live in the n_XY = 1 absorption-grid layer (L_D-protected sub-block). They are the b_k and the b_k†, each on each of the N fillings it can act on: 2N² operators, eigenmodes at Re(λ) = −2γ₀ for every N, and in the three runs of the table the whole band. The sign of R on them is (−1)^(k+1)·(−1)^p, p the smaller of the two fillings (Step 3). It alternates in k and in p, so at even N the two halves are equal, and at odd N, with one odd k and one even p to spare, R-even has two more, one from the b_k and one from the b_k†.

### Fine-structure bands: R-parity-exclusive in many cases

Examples at N=4 (γ₀ = 0.05):

| Re(λ) | R-even | R-odd | Note |
|---:|---:|---:|---|
| −0.1192 | 0 | 6 | R-odd only |
| −0.1200 | 6 | 0 | R-even only |
| −0.1408 | 0 | 6 | R-odd only |
| −0.1599 | 3 | 0 | R-even only |
| −0.2592 | 0 | 6 | R-odd only |
| −0.2800 | 6 | 0 | R-even only |

At N=6 the levels of the two parities lie much closer: beside the R-even level at −0.142522 the nearest R-odd one is −0.142565 (γ₀ = 0.05).

These are "selection-rule" bands: R-parity protects them from mixing with the other parity at the same Re-level. At even N they stand on coherences whose two sides differ at an even number of sites, the populations among them; where that number is odd the two halves have the same rates ([below](#the-same-for-l)).

---

## Diagnostic implication for F86

F86's L_eff is built on the channel-uniform vectors |c_k⟩ (uniform sums over HD=k coherences). Each |c_k⟩ is R-invariant by construction, so |c_k⟩ ∈ R-even.

**Consequence:** F86's L_eff matrix elements ⟨c_p|L|c_q⟩ live entirely in the R-even sector. All standard F86 observables (Q_peak, EP positions, HWHM ratios) are implicitly R-even projections.

**The R-odd half of the slow-mode spectrum is invisible to F86's standard probe.** At even N it holds nothing new for F86: on the coherences F86 reads it is the R-even half over again, complex conjugated ([The same for L](#the-same-for-l)). At odd N the two halves have different levels.

### Per-bond R-decomposition

Per-bond M_H_per_bond[b] is NOT R-symmetric: under R, bond b maps to bond N−2−b. For chain bonds, R-mirror pairs are:
- Endpoint: b=0 ↔ b=N−2
- Second-from-endpoint: b=1 ↔ b=N−3
- ... (the central bond at even N is R-fixed; absent for odd N)

For each R-mirror bond pair, two R-decomposed observables emerge:
- R-even bond: (M_H_per_bond[b] + M_H_per_bond[N−2−b]) / 2
- R-odd bond:  (M_H_per_bond[b] − M_H_per_bond[N−2−b]) / 2

Standard F86 reads the first of the two only. Its probe and its readout are R-even, so a bond and its mirror image answer alike ([F86c](../../docs/proofs/PROOF_F86C_F71_MIRROR.md)) and the response to the difference is zero. The difference answers where exactly one of the two, the part of the state or the readout, is R-odd.

---

## Q-sweep follow-up: where R-parity-resolved F86 EP actually lives

The simplest "R-odd Q_peak" experiment, on the channel-uniform basis, is degenerate, because F86's EP does not live there. It belongs to the singular vectors of V_inter, taken up in the next section.

### Channel-uniform L_eff is diagonal (sanity check, reproduces F86B observation)

Script: [`simulations/spectral/r_parity_leff_diag_check.py`](../../simulations/spectral/r_parity_leff_diag_check.py)

At N=4, projecting L onto channel-uniform basis {|c_1⟩, |c_3⟩} (R-even by construction) and computing the 2×2 L_eff across Q ∈ [0.3, 3.0]:

    L_eff_channel-uniform = [[ −2γ₀, 0 ],
                              [ 0, −6γ₀ ]]    for all tested Q

The vectors run over the coherences of all blocks (p, q) here, and the phases of a block and of its transpose cancel in the sum. The off-diagonal coupling ⟨c_1|L|c_3⟩ is identically zero. This matches F86B's own "Probe subspace" observation in [the F86b obstruction proof](../../docs/proofs/PROOF_F86B_OBSTRUCTION.md): *"V_b reduces to +i(α/(N−1))·I, pure diagonal, identical across every bond. There is no EP, and no bond-class distinction in this subspace."*

The R-odd channel-uniform-analogue basis (slowest R-odd L-eigenmode at HD=1 and HD=3, computed at small probe Q) gives the same diagonal structure (Re-gap = 0.183, Im-gap grows linearly with Q, no coalescence). So **neither R-even nor R-odd channel-uniform-analog yields an EP in the simplest probe**.

### Full-L Q-sweep with R-block decomposition

Script: [`simulations/spectral/r_parity_q_sweep.py`](../../simulations/spectral/r_parity_q_sweep.py)

Block-diagonalizing the full L by R-parity and tracking the slowest 2 non-stationary modes per block over Q ∈ [0.3, 3.0] reveals **distinct Q-transitions per parity**:

| N | R-even transition Q | R-odd transition Q |
|---:|---:|---:|
| 4 | 1.68 | 1.88 |
| 5 | 2.02 | 2.37 |

At each block's transition Q the slowest non-stationary mode's Re reaches −2γ₀ (the n_XY=1 layer rate); beyond it the slowest modes are that layer's, with imaginary parts. Below it stand slow modes with quadratic Q-dependence (Re ≈ −A_parity·Q²·γ₀ at small Q, with A_even > A_odd).

**Interpretation:** these are NOT F86's L_eff EPs (those don't exist in channel-uniform, see above). They are a **separate spectral feature**, the slow decay of the Z-strings. With the hopping off every Z-string is conserved. A small J lets the strings decay at second order, except for the functions of M_z, which are the stationary modes above. The slowest is the longest density wave, close to Σ_l cos(π(l + ½)/N)·σ_z_l, with A = 1 − cos(π/N), and the reflection turns its sign. That is why the R-odd block holds the slowest mode: A_odd = 0.293 and A_even = 0.634 at N=4, 0.191 and 0.411 at N=5. It stands once in each filling from 1 to N − 1, so N − 1 modes share its rate. The slowest R-even mode is made of strings with two Z. Its rate stands once in each filling from 2 to N − 2.

### F86's own pair, one for each sign of R

F86's EP belongs to the top singular pair of `V_inter = P_{HD=1}^† M_H_total P_{HD=3}`, not to the channel-uniform vectors. V_inter is R-symmetric, so it block-diagonalizes by R: `V_inter = V_inter⁺ ⊕ V_inter⁻` with no cross-parity coupling, and there is one such pair for each sign of R, each with a 2×2 of its own.

---

## V_inter SVD R-parity decomposition: parity-of-N split

Scripts: [`simulations/spectral/v_inter_svd_r_parity.py`](../../simulations/spectral/v_inter_svd_r_parity.py) (single-N detailed with Q-sweep verification), [`simulations/spectral/v_inter_svd_scan.py`](../../simulations/spectral/v_inter_svd_scan.py) (N=3..6 quick scan).

V_inter (J=1 reference) block-diagonalizes by R: V_inter = V_inter⁺ ⊕ V_inter⁻. Cross-blocks vanish at machine precision (10⁻¹⁶) for all tested N=3..6, confirming the R-symmetry of M_H_total.

SVD each R-block, top σ_0 per parity. On a top pair whose two vectors lie in one of the two halves of Step 6 the 2×2 L_eff has F86 form L_eff = [[−2γ, iJ·σ_0], [iJ·σ_0, −6γ]] at every N, with EP at J·σ_0 = 2γ, i.e. **Q_EP = 2/σ_0**. That is where the 2×2 coalesces, not L: the hops also lead out of the pair ([below](#the-block-1-2-on-its-own)). At odd N the top pair of an R-block can be taken so. At even N an R-even or R-odd pair reaches over both halves, the hopping also puts a diagonal beside the two rates, and whether the levels still meet depends on it ([The block (1, 2) on its own](#the-block-1-2-on-its-own)).

### Empirical table

| N | σ_0⁺ | σ_0⁻ | 2/σ_0⁺ | 2/σ_0⁻ | \|σ_0⁺ − σ_0⁻\| |
|---:|---:|---:|---:|---:|---:|
| 3 | √6 ≈ 2.4495 | √2 ≈ 1.4142 | 0.8165 | 1.4142 | **1.035** |
| 4 | 2.6554 | 2.6554 | 0.7532 | 0.7532 | 0 |
| 5 | 3.4033 | 3.0764 | 0.5877 | 0.6501 | **0.327** |
| 6 | 3.6305 | 3.6305 | 0.5509 | 0.5509 | 0 |

### Parity-of-N effect

- **Odd N (3, 5): σ_0⁺ ≠ σ_0⁻.** R-parity splits the V_inter SVD, and the two 2×2 coalesce at different Q.
- **Even N: σ_0⁺ = σ_0⁻**, proved at every even N (Step 6). R-parity does not split them.

### Structural reason: the mirror and the flipped site

In an HD-1 operator |a⟩⟨b| the ket and the bra differ at one site ℓ. No HD-3 operator feeds both an even ℓ and an odd ℓ (Step 6), so V_inter falls into two halves. The reflection sends ℓ to N−1−ℓ. At even N that turns every even ℓ into an odd one: the mirror exchanges the two halves, and the R-even and the R-odd block, built from the sums and the differences of mirror images, see the same matrix. At odd N an even ℓ stays even, each half is its own mirror image, and nothing ties the two blocks together.

### Dimensional fingerprint at odd N

The odd-N asymmetry also shows in the HD subspace dimensions, as a count of R-fixed operators (Step 5):

| N | R-even HD=1 | R-odd HD=1 | Asymmetry |
|---:|---:|---:|---:|
| 3 | 14 | 10 | yes (+4) |
| 4 | 32 | 32 | balanced |
| 5 | 84 | 76 | yes (+8) |
| 6 | 192 | 192 | balanced |

At odd N, R-even is larger than R-odd by 2^((N+1)/2) within HD=1 (the count of palindromic bit-string pairs from the R-fixed central site).

### Q-sweep verification at N=4

Both R-even and R-odd 2×2 L_eff coalesce between Q = 0.70 and Q = 0.80, at 2/σ_0 = 2/2.6554 = 0.7532:
- Q = 0.70: Re-gap = 0.074 (two rates, pre-EP)
- Q = 0.80: Re-gap = 0 (eigenvalues at Re = −4γ = −0.20, post-EP)

At N = 4 the top value is fourfold in each R-block. Whichever pair the SVD picks, the hopping gives both levels the same drift, at most J·0.841, which moves the two along the imaginary axis and leaves the coalescence where it is.

### σ_0 and the g_eff of a bond

F86's per-bond g_eff is another quantity. It is the Q at which the measured response of one bond peaks, written in other units, g_eff = 4.39382/Q_peak ([F86b](../../docs/proofs/PROOF_F86B_OBSTRUCTION.md)), and no singular value; σ_0 is one number for a whole block.

### σ_0 at odd N, block by block

On the block between one and two excitations σ_0⁺ is the larger one at every odd N, from N = 9 on one equation gives both, and both tend to √(3 + 3√3) ([the inter-channel limit](../../docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md)). From N = 5 on the largest values of the whole V_inter sit in a block with more excitations, where only bounds are known.

---

## Proof: parity-of-N V_inter SVD split

**Theorem.** For the OBC XY chain H = (J/2)·Σ_l (X_l X_{l+1} + Y_l Y_{l+1}) under uniform Z-dephasing γ, let V_inter = P_{HD=1}^† M_H_total P_{HD=3} be R-block-decomposed as V⁺⁺ ⊕ V⁻⁻. Then:

- At **even** N the two blocks have the same singular values, with multiplicity.
- At **odd** N ≥ 3 the block V⁺⁺ has more rows and more columns than V⁻⁻, so the two lists of singular values differ in length.

**Proof.**

**Step 1 (R commutes with L).** R is the site-reflection l ↔ N−1−l. H is bond-summed with bond (l, l+1) mapping to bond (N−2−l, N−1−l) under R; Σ over l is R-invariant. L_D = γ·Σ_l (σ_z_l ⊗ σ_z_l − I) is also R-invariant (uniform over sites). Hence [L, R_op] = 0 on operator space, with R_op = R_h ⊗ R_h.

**Step 2 (R block-decomposes V_inter).** L_H = −i[H, ·] commutes with R_op. The HD-projectors P_{HD=k} are R-invariant (HD is permutation-invariant). So V_inter ≡ P_{HD=1}^† L_H P_{HD=3} block-decomposes by R as V⁺⁺ ⊕ V⁻⁻, with cross-blocks V⁺⁻ = V⁻⁺ = 0 (empirically verified at 10⁻¹⁶, machine precision, for all N=3..6).

**Step 3 (JW Bogoliubov modes have diagonal R-action).** H under JW becomes a free-fermion bilinear; Bogoliubov modes b_k = Σ_l φ_k(l)·c_l with φ_k(l) = √(2/(N+1))·sin(πk(l+1)/(N+1)) and single-particle energies ε_k = 2J·cos(πk/(N+1)) for k = 1, ..., N. Direct computation:

    φ_k(N−1−l) = √(2/(N+1))·sin(πk·(N−l)/(N+1))
                = √(2/(N+1))·sin(πk − πk(l+1)/(N+1))
                = −cos(πk)·φ_k(l) = (−1)^(k+1)·φ_k(l)

So `R · b_k · R⁻¹ = (−1)^(k+1)·P·b_k`, where P = Z^⊗N is the fermion parity that the reversed Jordan-Wigner string turns into. **R is diagonal on Bogoliubov modes up to P** (NOT a momentum-mirror k ↔ N+1−k; that would be PBC). On operators that keep the particle number P cancels: a bilinear b_p†·b_q carries the R-sign (−1)^(p+q). For R-eigenstates a and b the R-parity of σ_(a,b) is the product of their two R-eigenvalues.

**Step 4 (particle-hole partner R-parity at even vs odd N).** Particle-hole partners (k, N+1−k) satisfy ε_{N+1−k} = −ε_k. Sum of indices: k + (N+1−k) = N+1.

- **N even ⟹ N+1 odd ⟹ k and N+1−k have OPPOSITE parities.** Particle-hole partners carry **opposite R-eigenvalues**.
- **N odd ⟹ N+1 even ⟹ k and N+1−k have SAME parity.** Partners carry **same R-eigenvalue**. Plus a self-paired zero mode at k = (N+1)/2 with ε = 0, its own particle-hole partner.

Steps 3 and 4 describe the modes; the theorem rests on Steps 1, 2, 5 and 6.

**Step 5 (R-orbit count asymmetry at odd N, computational-basis side).** Independent of JW, the asymmetry shows directly in operator R-orbits:

R-fixed single-bit-flip operators σ_(α, β) (HD = 1, α and β both R-palindromic) require flipping an R-fixed site. At odd N, the center site (N−1)/2 is R-fixed and flipping it on a palindromic α gives another palindromic β. Counting palindromic strings: 2^((N+1)/2). Each has exactly one HD=1 R-palindromic partner. Ordered ops: 2^((N+1)/2) R-fixed HD=1 operators.

These R-fixed ops contribute exclusively to R-even (eigenvalue +1 of R on σ_(α, β) when σ is R-fixed). Hence at odd N:

    dim(HD=1⁺) − dim(HD=1⁻) = 2^((N+1)/2)

Verified: N=3 → 2² = 4 (empirical 14 − 10 = 4 ✓); N=5 → 2³ = 8 (empirical 84 − 76 = 8 ✓). At even N, no R-fixed site exists, so no R-fixed single-bit-flip ops, and dim(HD=1⁺) = dim(HD=1⁻).

At HD=3 the R-fixed operators flip the center and one mirror pair, (N−1)/2 choices for each palindromic α, so dim(HD=3⁺) − dim(HD=3⁻) = 2^((N+1)/2)·(N−1)/2 at odd N: 4 at N=3 (6 − 2), 16 at N=5 (168 − 152).

**Step 6 (even N: the mirror exchanges two halves of V_inter).** Let 𝒟 multiply |a⟩⟨b| by (−1)^(σ(a)+σ(b)), σ the sum of the occupied site numbers; this is ρ ↦ KρK with K = Z on every second site, the bipartite gauge of [F151](../../docs/ANALYTICAL_FORMULAS.md#f151). H moves one excitation to a neighbouring site, on the ket or on the bra, so every entry of V_inter joins two operators of opposite 𝒟. On an HD-1 operator a and b differ at one site ℓ and agree elsewhere, so 𝒟 = (−1)^ℓ. V_inter therefore falls into two halves: one leads from the HD-3 operators with 𝒟 = −1 to the HD-1 operators with even ℓ, the other from those with 𝒟 = +1 to those with odd ℓ. R commutes with V_inter and sends each site ℓ to N−1−ℓ, which at even N turns the sign of 𝒟 where one site is flipped and where three are. So it carries the first half onto the second, and the sums (x + RxR)/√2 and the differences (x − RxR)/√2, x from the first half, see the same matrix: V⁺⁺ and V⁻⁻ have the same singular values, with multiplicity. In the words of F151: p + q is odd on every block V_inter touches, so at even N the character (p + q)(N − 1) is odd and 𝒟 anticommutes with R.

**Step 7 (odd N).** Here the reflection keeps the parity of ℓ, each half is its own mirror image, and by Step 5 both HD layers hold more R-even than R-odd operators: V⁺⁺ has more rows and more columns than V⁻⁻, and the two lists of singular values differ in length. That the largest ones differ too is measured, at N = 3 and 5 (table above), and proved for the block between one and two excitations at every odd N ([below](#the-block-1-2-on-its-own)). ∎

### The same for L

The rates are real and stand on the diagonal, as 𝒟 does, and 𝒟 turns every hop over. So 𝒟L𝒟 is the complex conjugate of L. At even N the reflection turns the sign of 𝒟 on every |a⟩⟨b| with an odd number of flipped sites, by the count of Step 6. On these coherences 𝒟 carries the R-even half onto the R-odd half, and L on the second is the complex conjugate of L on the first, at every Q and γ: the same decay rates, the frequencies turned over.

F86 lives there. Its probe multiplied by 𝒟 is R-odd and gives the same response at every bond, because the readout takes the coherences with one flipped site site by site and does not see 𝒟 either. At odd N the reflection keeps the sign of 𝒟, each half is its own conjugate, and nothing ties the two together.

### Which maps exchange the two R-blocks

Conjugation by X^⊗N, Y^⊗N or Z^⊗N commutes with H and with R, so it exchanges nothing. The particle-hole map of the modes, b_k ↦ b_{N+1−k}†, is no further candidate, because it is conjugation by X^⊗N: the flip turns over every Z of the Jordan-Wigner string, so c_l goes to (−1)^l·c_l†, and the factor (−1)^l turns the sine of k into the sine of N+1−k. The map that exchanges them at even N is the 𝒟 of Step 6. It does not commute with L_H, it turns L_H into −L_H, and a singular value does not see that sign.

### The block (1, 2) on its own

Script: [`simulations/spectral/step6_c2_v_inter.py`](../../simulations/spectral/step6_c2_v_inter.py)

The script restricts V_inter to the coherences between one and two excitations, the c = 2 block, which [`JwBlockBasis`](../../compute/RCPsiSquared.Core/F86/JordanWigner/JwBlockBasis.cs) carries to Jordan-Wigner modes. R and the hops keep both fillings, so Step 6 holds on this block by itself.

| N | σ_0⁺ | σ_0⁻ | \|σ_0⁺ − σ_0⁻\| | HD=3 R-block dims |
|---:|---:|---:|---:|---:|
| 3 | √6 ≈ 2.4495 | √2 ≈ 1.4142 | 1.035 | 2 / 1 |
| 4 | 2.6554 | 2.6554 | 4·10⁻¹⁶ | 6 / 6 |
| 5 | 2.7651 | 2.7270 | 0.038 | 16 / 14 |
| 6 | 2.8020 | 2.8020 | 9·10⁻¹⁶ | 30 / 30 |

At N = 3 and 4 these are the largest singular values of the whole V_inter; at N = 5 and 6 a middle block lies higher (3.4033 and 3.6305). At N = 4 the two R-blocks agree in the whole list, as Step 6 says: 2.6554, 1.8662, 1.2108 and three zeros in each. That σ_0⁺ > σ_0⁻ at every odd N is proved for this block ([the inter-channel limit](../../docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md), Section 6).

**What the 2×2 leaves out.** The pair (u, v) is a cut out of L, and the hops also lead from it into the rest of the block. At Q = 2/σ_0, where the two levels meet at −4γ if the pair has no diagonal (next paragraph), the nearest level of L stands 0.77γ away from there at N = 3 (R-even), 1.49γ at N = 4, 1.34γ and 1.15γ at N = 5 (R-even, R-odd) and 1.29γ at N = 6. The one exception is N = 3, R-odd: there the pair is closed under the hops, and at Q = √2 L itself has a double level with one eigenvector.

**The diagonal of the 2×2.** On the top pair (u, v) of one R-block L_eff = [[−2γ − iJδ₁, ·], [·, −6γ − iJδ₃]] with δ₁ = ⟨u, [H, u]⟩, δ₃ = ⟨v, [H, v]⟩ at J = 1. The hops turn 𝒟 over (Step 6), so on a pair that lies in one of the two halves both δ are zero and the two levels meet at Q = 2/σ_0 exactly. At odd N the top pair of an R-block can be taken so. At even N it is a sum or a difference over both halves: δ₁ and δ₃ need not vanish, the R-odd ones are the negatives of the R-even ones, and the two levels meet at a real Q only if δ₁ = δ₃. At N = 4 they are equal because multiplying by X^⊗N on the right commutes with [H, ·], keeps this block and turns distance 1 into distance N − 1 = 3: v is u·X^⊗N up to a sign.

| N | δ₁ (R-even, R-odd) | δ₃ | smallest distance of the two levels |
|---:|---:|---:|---|
| 4 | ±0.8407 | ±0.8407 | 0 at Q = 0.7532 |
| 6 | ±0.9072 | ±0.9146 | 0.206γ at Q = 0.714 |
| 8 | ±0.9215 | ±0.9295 | 0.212γ at Q = 0.704 |

---

## Connection to existing results

- **MAJORANA_AXIS_MODES on the axis (Re = −Nγ₀):** The same R-parity decomposition sorts the axis subspace (n_XY = N/2 layer) into R-even and R-odd parts; at N = 4 the Sum/Difference split of MAJORANA_AXIS_MODES follows from this action. The structural framework (R acts on Bogoliubov bilinears b_p†·b_q by the sign (−1)^(p+q), Step 3) is identical; only the spectrum location differs (Re = 0 → −Nγ₀).
- **F86b obstruction:** This experiment does not lift the F86b obstruction on closed-form Q_peak. At even N the R-odd half has the same Q_peak, bond by bond, and offers no second road to it.
- **F71 mirror symmetry (PROOF_F86C):** F71 is the spatial-mirror invariant that constrains F86's per-bond / per-orbit structure. R IS F71's site-reflection on the chain. The slow-mode R-parity decomposition refines F71's role from "the EP positions are R-mirror-symmetric across bonds" to "the slow-mode spectrum block-diagonalizes by R-parity, and F86 sees only one block".

---

## Open questions

1. **The R-odd half at odd N:** there the two halves have different levels on the coherences F86 reads. At which Q does a bond's response peak for a probe with an R-odd part, (|00101⟩ + |10101⟩)/√2 at N = 5 for one?
2. **R-parity-exclusive band structure:** are the fine-structure splits between R-even and R-odd bands derivable from JW spectral structure? The Bloch dispersion ε(k) at N=4, 5, 6 gives specific Im-cluster values; whether the Re-splits follow analogously is open.

