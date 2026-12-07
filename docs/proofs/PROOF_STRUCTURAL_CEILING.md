# The Structural Ceiling: closed forms for the topology gap rate

**Status:** Tier 1 derived (analytical proof + gate-exact numerical verification to machine precision, N=4..8; the global-over-all-sectors leg runs to N=7 for the complete family and to N=8 for the star and the ring, with `K_8` gated in the `(1,1)` commutant, which is where the ceiling lives). Resolves the `topology_band_edge` arc NextStep items 1, 2, 3.
**Date:** 2026-06-16
**Authors:** Thomas Wicht, Claude (Anthropic, Opus 4.8)
**Statement:** `g2(K_N) = 4/N` (N≥5), `g2(star_N) = 4/(N−1)` (N≥6), `g2(K_4) = 2 − 2/√3`, where `g2 = strict_gap / 2γ` is the high-Q structural ceiling, at **uniform** Z-dephasing throughout: `g2` is a ratio to a single `γ` and has no profile reading until a denominator convention is named (§1, and the fence at the band-edge floor).
**Typed claim:** [`StructuralCeilingClaim.cs`](../../compute/RCPsiSquared.Core/Symmetry/StructuralCeilingClaim.cs) (Tier 1 derived)
**Verifier:** [`topology_ceiling_rep_derivation.py`](../../simulations/topology_ceiling_rep_derivation.py) (gate-first, all stages exact; it sweeps whole `(p,q)` sectors, memoised per topology and `N`, so it runs in minutes rather than tens of minutes) and, for the ring family, the fast [`ring_ceiling_commutant_sweep.py`](../../simulations/spectral/ring_ceiling_commutant_sweep.py) (the `(p,q)` sweep giving `g2 = 1` at every `N = 4..11`, the `(1,1)` closed form, the half-filling seam)
**Builds on:** [the Absorption Theorem](PROOF_ABSORPTION_THEOREM.md) (the floor `Re = −2γ⟨n_XY⟩`); the [topology band edge](../../compute/RCPsiSquared.Core/Symmetry/TopologyBandEdgeClaim.cs) (the regime where the band edge loses gap-dominance).
**Formula registry:** [F122 in `ANALYTICAL_FORMULAS.md`](../ANALYTICAL_FORMULAS.md).

---

## What this is about

A small quantum network, a handful of spins wired together, stands in light. The light arrives from outside, takes hold of the system's coherences, and makes its internal rhythms fade. Different patterns of coherence fade at different speeds, and the one that lingers longest is the system's memory, the last rhythm still ringing after the others have gone quiet.

On a plain chain the longest-ringing pattern is a single gentle wave, the most spread-out way one excitation can sit along the line. It rings at a fixed pace that the arriving light cannot hurry: the chain keeps its clock, and the memory is that clock.

Wire the network more tightly and something new appears. A dimmer pattern, one that barely shows itself to the light, outlives even that ringing wave, and it does not ring at all; it just sits and fades, slowly. Because it lasts longer than the ringing pattern, it puts a lid on how long the audible memory can survive. That lid is the structural ceiling, and this document works out, for each shape of network, exactly how low the lid sits and why.

The answer is a story about symmetry. The more interchangeable a network's parts are, the more ways these dim, nearly hidden patterns have to fold themselves away from the arriving light, and the lower the ceiling drops. The fully-connected network, where every part touches every other, drops it furthest; the star, one hub with many spokes, less so; the plain chain, with no symmetry to exploit, never grows such a pattern at all and keeps ringing freely.

Two surprises sit inside the story. At one particular small size, two networks that look nothing alike, the fully-connected one and the ring, go strange in the very same way and for the very same reason: a pattern built from two excitations, rather than one, takes the lead. It lowers the lid only in the fully-connected one; on the ring it merely draws level with the ringing wave and changes its pitch. And a tidy single rule that seems to predict every ceiling from how symmetric a network is almost works, then quietly fails for the ring, whose symmetry stays the same at every size while the number it is supposed to predict keeps moving. So we keep the honest shape-by-shape answers rather than the clean law that is not quite true.

## Abstract

Under uniform Z-dephasing, the slowest non-steady Liouvillian mode of an XY spin network sits at a decay rate `2γ·g2`, where `g2 = ⟨n_XY⟩` of that mode (the Absorption Theorem). For the chain `g2 = 1`: the single-excitation band edge `|vac⟩⟨ψ_k|` (`n_XY = 1`) is the slowest, and the clock reads it. On more connected graphs a darker mode appears below the band edge, capping the gap at `g2 < 1`, a structural ceiling. This document derives the closed forms.

The mechanism is degenerate perturbation theory at `γ ≪ J`. The decay rates are the eigenvalues of `N_XY` (the X/Y-counting operator, diagonal in the coherence basis with entry `hamming(a,b)`) restricted to each eigenspace of the Hamiltonian super-operator `ad_H`. Two kinds of slow mode result: the **band edge**, an `ad_H`-eigenblock inside the `(0,1)` excitation sector where every coherence has `hamming = 1`, so `N_XY = I` there and the rate is exactly `2γ` (`g2 = 1`) at all Q; and the **ceiling**, a coherence in the `ad_H` kernel (the H-commutant, `[H,A]=0`) with `⟨n_XY⟩ < 1`. The ceiling lives in the largest *degenerate single-particle level*: its coherences are the darkest because they can be made almost diagonal.

For the complete graph `K_N` that level is the `(N−1)`-fold `−J` band (the `S_N` standard representation), and the darkest coherence has `⟨n_XY⟩ = 2(1 − λ₂) = 4/N`, where `λ₂ = (N−2)/N` is the second squared principal-angle overlap (a `cos²θ`, the eigenvalue of the projected diagonal) between the commutant and the population (diagonal) operators. For the star `K_{1,N−1}` the level is the `(N−2)`-fold `0`-eigenvalue leaf manifold, giving `4/(N−1)`. Both are exact to machine precision (`K_5,6,7 = 4/5, 2/3, 4/7`; `star_6,7,8 = 4/5, 4/6, 4/7`). The connectivity ordering of the ceiling onset, chain and ring never `<` star `N≥6` `<` complete `N≥5`, is the growth of that degeneracy with edge count. That ordering is about the `(1,1)` ladder alone; the complete graph in fact ceilings from `N = 4` on, since at `N = 4` the half-filling sector takes over with `2 − 2/√3 < 1` (§4).

`N = 4` is the shared outlier of `K_4` and the ring: the `4/N` ladder reaches `1` exactly at `N = 4`, so the single-excitation ladder no longer dips below the band edge, and the ceiling is set instead by the `(2,2)` half-filling two-excitation sector, the same sector that makes ring-4 special. There `K_4 = 2 − 2/√3 ≈ 0.8453` (below the floor) while ring-4 `= 1` (landing on it, so the ring gets no ceiling out of `N = 4` either; that last statement is about the `Q → ∞` limit, and §4 records what the mode does at finite `Q`). The tempting universal law `4/(m+1)` in the degeneracy `m` fits complete and star but is **not** general: the ring holds `m = 2` at every `N` while its `(1,1)` commutant moves, `2(N−2)/N` for even `N` and `2(N−1)/N` for odd, always `≥ 1`. So the ring carries no structural ceiling at all.

## 1. Setup and the high-Q mechanism

Take the open XY network `H = (J/2) Σ_{(i,j)∈E} (X_iX_j + Y_iY_j)` under uniform Z-dephasing at rate `γ`, with Liouvillian `L = L_H + L_D`, `L_H = −i[H,·]`, `L_D(·) = γ Σ_l (Z_l · Z_l − ·)`. Define the **gap rate**

    g2 = (smallest nonzero decay rate of L) / (2γ).

**Two diagonal facts.** In the computational coherence basis `|a⟩⟨b|`:

- `L_D(|a⟩⟨b|) = −2γ · hamming(a,b) · |a⟩⟨b|`, since `Z_l|a⟩⟨b|Z_l = (−1)^{a_l+b_l}|a⟩⟨b|`. So `N_XY := −L_D/2γ` is diagonal with eigenvalue `hamming(a,b) = ` the X/Y site count `n_XY` of that coherence.
- `ad_H = [H,·]` preserves the bigrading `(n_left, n_right) = (popcount a, popcount b)`, because `H` conserves the total excitation number. The whole problem is block-diagonal in `(p,q)`.

**The high-Q limit (`γ ≪ J`).** Treat `L_D` as a perturbation of `L_H`. To leading order the decay rates are the eigenvalues of the part of `N_XY` that commutes with `ad_H`, i.e. for each `ad_H`-eigenspace `Ω` the rates are `2γ ·` the eigenvalues of `P_Ω N_XY P_Ω`. The high-Q `g2` is the smallest nonzero such eigenvalue over all blocks. This reproduces the full Liouvillian `g2` at `Q = J/γ = 1000` to `O(1/Q²) ≈ 10⁻⁶` for every topology and `N` tested (verifier Stage 0; the truncation is second order, not first, because `ad_H` is anti-Hermitian and the first-order correction to the rates is purely imaginary: [experiments/spectral/THE_SPREAD_IS_A_RESONANCE.md](../../experiments/spectral/THE_SPREAD_IS_A_RESONANCE.md) measures the ×100-per-decade shrinkage on the open XXZ chain under a γ profile, the argument using only anti-Hermiticity).

**The band-edge floor.** The `(0,1)` sector (and its conjugate `(1,0)`) consists of the coherences `|vac⟩⟨1_i|`, each with `hamming = 1`. So `N_XY = I` on this whole sector and, at the Setup's uniform `γ`, `L = L_H − 2γ·I` there *exactly* (all Q): the eigenvalues are `iE_k − 2γ`, all at `Re = −2γ`. A band-edge mode at `g2 = 1` is therefore always present, so

    g2 ≤ 1   for every graph and N.

Uniform *hamming* is not uniform `γ`, and the step from `N_XY = I` to a scalar `2γ·I` is where this sector's floor spends the common rate. Under a per-site profile the same sector carries `−2·diag(γ_l)`, diagonal but no longer scalar, so it stops commuting with `L_H`. What the sector does is not "leave its floor" but SPREAD ABOUT ITS MEAN, and the mean is pinned exactly and for free: `Tr M = −2Σ_l γ_l` at every profile, graph and coupling, so the mean of the block's real parts is `−2γ̄` with no eigensolver (measured to 1e-15 on random profiles, N = 4..6, against spreads of 0.27 to 0.43), while Bendixson confines the parts themselves to `[−2γ_max, −2γ_min]`. A corollary worth having: if such a block is flat, arithmetic forces it to be flat at `−2γ̄` and nowhere else, so only the flatness is ever a finding and its location never is. What it does *instead* is topology-dependent and this document's four families do not share one answer: [the edge block under a rate profile](PROOF_EDGE_BLOCK_DEFECTIVE_UNDER_PROFILE.md) proves repeated ⟹ defective for the **chain**, its Lemma A being about paths, and its own §(h) exhibits a star whose repeated eigenvalue stays semisimple; the ring, star and complete readings are in [`band_edge_profile_fence_gate.py`](../../simulations/band_edge_profile_fence_gate.py), which reads them at N = 5 on one generic profile and settles nothing about the anti-palindromic locus off the chain. What decides that is whether the hopping spectrum is SIMPLE, not whether reversal is an automorphism: the uniform ring keeps a k ↔ −k degeneracy and stays spread even though reversal is an automorphism there. The sentence must not be carried out of this document, which is entitled to its uniformity for a plainer reason than any of that: `g2` is defined above with a single `γ` in its denominator, so it has no profile reading until a denominator convention is named; the repo's standing ones are `γ̄` and `σ = Σ_l γ_l`, and the numerator's profile form is already closed, [the Absorption Theorem](PROOF_ABSORPTION_THEOREM.md) Theorem 2 giving `Re λ = −2 Σ_l γ_l·light_l(v)` per mode.

**The ceiling.** A structural ceiling (`g2 < 1`) occurs iff some `ad_H`-kernel mode (an operator with `[H,A]=0`) has `⟨n_XY⟩ < 1`. The kernel is spanned by coherences `|ψ_a⟩⟨ψ_b|` between degenerate Hamiltonian eigenstates. The darkest such coherence lives among the eigenstates of the largest degenerate level, because a larger level allows an operator that is more nearly diagonal in the site basis (lower X/Y content).

## 2. Theorem 1: the complete graph, `g2(K_N) = 4/N`

In the single-excitation sector the Hamiltonian acts as `H_SE = J·A`, `A` the adjacency matrix. For `K_N`, `A = 𝟙 − I` where `𝟙 = N|w⟩⟨w|` is the all-ones matrix and `|w⟩ = N^{−1/2} Σ_i |e_i⟩` is the uniform single-excitation state. The spectrum of `A` is `N−1` (once, eigenvector `|w⟩`) and `−1` (multiplicity `N−1`, eigenspace `w^⊥`).

The H-commutant inside the `(1,1)` sector is `C = ℂ|w⟩⟨w| ⊕ B(w^⊥)` (operators preserving the two `A`-eigenspaces). The only `n_XY = 0` (steady) element of `C` is the identity `I_SE` (a diagonal site operator commutes with `A` only if it is a multiple of `I`). We need the smallest nonzero eigenvalue of `N_XY` restricted to `C`.

On the `(1,1)` sector `N_XY` acts as `(N_XY M)_{ij} = 2(1−δ_{ij}) M_{ij}`, i.e. `N_XY = 2(Id − Diag)` where `Diag` keeps the site-diagonal of `M`. Hence on `C`

    min nonzero eig of N_XY|_C = 2(1 − λ₂),

with `λ₂` the second-largest eigenvalue of `P_C Diag P_C` (the largest, `λ₁ = 1`, is the steady `I_SE`; the spectrum of that operator is `{1, (N−2)/N with multiplicity N−1, 0}`, so nothing sits between them and `2(1 − λ₂)` really is the smallest nonzero rate on `C`). By Schur's lemma the `S_N` symmetry makes every traceless diagonal direction (the standard rep) have the same overlap, so we compute one. Take `d = |e_1⟩⟨e_1| − |e_2⟩⟨e_2|` (traceless, `‖d‖² = 2`). Its component in `C` is `P_⊥ d P_⊥` with `P_⊥ = I − |w⟩⟨w|` (the `|w⟩⟨w|` component vanishes since `⟨|w⟩⟨w|, d⟩ = 0`). Writing `u_i = P_⊥|e_i⟩`,

    ‖u_i‖² = 1 − 1/N,     ⟨u_1,u_2⟩ = −1/N,
    ‖P_⊥ d P_⊥‖² = ‖u_1‖⁴ + ‖u_2‖⁴ − 2|⟨u_1,u_2⟩|²
                 = 2((N−1)/N)² − 2/N² = 2·N(N−2)/N² = 2(N−2)/N.

Therefore `λ₂ = ‖P_C d‖²/‖d‖² = (N−2)/N`, and

    g2(K_N) = 2(1 − λ₂) = 2·(2/N) = 4/N.    ∎

This is `< 1` exactly when `N ≥ 5`. At `N = 4` it equals `1` (the band edge), so the `(1,1)` ladder produces no ceiling there; see §4. Verifier Stage 1 confirms `K_5,6,7 = 4/5, 2/3, 4/7` to `< 10⁻⁹`, and the `(1,1)` commutant value at `N = 8` alongside them.

The same value sits twice. Particle-hole conjugation maps the `(1,1)` sector onto the hole sector `(N−1, N−1)`, and the darkest coherence there carries the identical `⟨n_XY⟩`: the ceiling mode is a pair, not a single mode (`K_5`, `K_6`: `(4,4)` and `(5,5)` give `4/5` and `2/3` exactly, as `(1,1)` does). Sector labels below name the `(1,1)` representative and mean both.

## 3. Theorem 2: the star, `g2(star_N) = 4/(N−1)`

For `star_N = K_{1,N−1}` (center site `0`, leaves `1..N−1`) the adjacency spectrum is `±√(N−1)` (once each) and `0` with multiplicity `N−2`. The largest degenerate level is the `0`-eigenvalue **leaf manifold** `S₀ = { v : v_0 = 0, Σ_{i≥1} v_i = 0 }`, the sum-zero leaf vectors, of dimension `N−2`. It sits inside the `(N−1)`-dimensional leaf space exactly as `w^⊥` sits inside `ℂ^N` in Theorem 1, now with `N → N−1`. The darkest coherence in `B(S₀)` (whose elements are supported entirely on leaf sites, so their site-diagonal is the leaf-diagonal) has, by the identical principal-angle computation,

    λ₂ = ((N−1) − 2)/(N−1) = (N−3)/(N−1),
    g2(star_N) = 2(1 − λ₂) = 4/(N−1).    ∎

This is `< 1` exactly when `N ≥ 6` (`star_5 = 4/4 = 1`, the band edge). Verifier Stage 3 confirms `star_6,7,8 = 4/5, 4/6, 4/7` to `< 10⁻⁹`. **This corrects** the band-edge arc's tentative reading that the star ceiling "saturates at 0.80*2gamma, J-independent": the J-independence is right and is not what is corrected here, the CONSTANT is; it is `4/(N−1)`, and `0.80 = 4/5` was the `N = 6` value alone. An earlier version of this sentence quoted the arc as saying "N-independent", a word the arc has never carried, and it is the load-bearing one.

## 4. Theorem 3: the `N = 4` outlier is the half-filling sector

The `(1,1)` ladders of both `K_4` and ring-4 fail to produce a ceiling at `N = 4`, and they fail in the same way: both sit at exactly `1`, the band-edge floor. For `K_4` that is `4/N = 4/4`; for ring-4 it is the even-N ring value `2(N−2)/N` of §5 at `N = 4`. What is left below the floor at `N = 4` comes from the **`(2,2)` half-filling two-excitation sector**, the same sector that makes ring-4 special, and only for `K_4` does it actually go below:

- **`K_4`**: the darkest `(2,2)` commutant coherence has `g2 = 2 − 2/√3 = 2(1 − 1/√3) ≈ 0.845299`, strictly below the floor. (The diagonal weight of that mode is `1/√3`.)
- **ring-4**: on the XY network of §1, the darkest `(2,2)` coherence has `g2 = 1` exactly **in the `Q → ∞` limit**, landing on the floor rather than undercutting it, so the ring gets no ceiling here either. The limit is load-bearing and this sentence used to be written flat. At finite `Q` the mode is pulled below the floor, `g2 = 1 − 1/(2Q²)`, measured to six digits over `Q = 10 … 1000` with the approach itself second order (verifier Stage 4). That is the **same object** as the marginal star-5 case of §7, which this document already states correctly, with coefficient `1/2` instead of `1`: wherever a closed form equals exactly `1` the mode is marginal, and a marginal mode leaves the floor at every finite `Q`. Only the `(0,1)` band edge itself is genuinely immovable, and that is an exact integer fact (uniform hamming `= 1`), not a limit. **The XY hypothesis is load-bearing at exactly this point.** Under isotropic Heisenberg the same 4-cycle undercuts the floor, at `g2 = 2 − 2/√3 = 0.8452994`, the `K_4` value: measured 0.8452993 at Q = 1000 and stable in J and γ, the mode carried entirely by the `(2,2)` sector and frozen (`Im λ` ≈ 3e-16). `C_4 = K_{2,2}`, and the isotropic interaction enlarges that sector's commutant, which is why the value lands on `K_4`'s; Heisenberg rings at N = 5 and 6 stay at 1, so N = 4 is the lone case there too. That is a MEASUREMENT with a plausible mechanism, not a derivation, and it is not in this document's scope (the known ring-4 "co-occupied floor": a `(2,2)` mode at `Re = −2γ` with `|Im| = 2√2·J >` band edge `2J`, so the clock reads `2√2·J`, not the band edge). That last reading is the high-Q side: the block rides the floor only above its own exceptional point, the coupling where its two eigenvalues coalesce defectively (`Q > 1/√2`), and outranks the band edge only for `Q > 1`, the window of [Ring Gap-Dominance](PROOF_RING_GAP_DOMINANCE.md).

**Where `2√2·J` comes from, and why it is a mirror pair.** The ring-4 `(2,2)` two-excitation energies are `{−2√2, 0, 0, 0, 0, +2√2}·J`, two readings of the same fact:

- *The value* `2√2·J` is the top of the **anti-periodic** free-fermion band of the even-parity sector. Under Jordan-Wigner the parity string wraps the ring, so the even (two-excitation) sector carries anti-periodic boundary conditions and the single-fermion momenta shift to `k = π(2m+1)/N`. For `N = 4` this gives single-fermion energies `±√2·J` (`= 2J cos(π/4)`) and a two-fermion top `2√2·J`, which **exceeds the periodic single-excitation band edge** `2J` (`= 2J cos 0`, read in the odd sector). That overshoot is why the even-sector mode, not the band edge, holds the floor's clock hand.
- *The symmetry* is the palindrome about `0`: the **chiral K-mirror** `K·H·K = −H ⟹ E ↔ −E` ([`ChiralKClaim`](../../compute/RCPsiSquared.Core/Symmetry/ChiralKClaim.cs), `PROOF_K_PARTNERSHIP.md`: the chain's "second mirror", a sibling of F1 acting on `H`, not the Liouvillian), which holds because the even cycle `C_4` is **bipartite**. So `±2√2·J` are a chiral mirror pair, both at `Re = −2γ` on the high-Q side named above. The odd rings `C_3, C_5` are *not* bipartite, their spectra are not `±`-symmetric, and this is the bipartite root of the even/odd ring dichotomy (`PROOF_K_PARTNERSHIP.md` §XXZ, `PROOF_RING_N4_DIHEDRAL_LOCK.md`).

So the `N = 4` anomaly is one mechanism in two topologies: the single-excitation ladder vacates the sub-floor region at `N = 4`, leaving the half-filling sector to answer. It answers differently in the two: for `K_4` it sets the gap (a genuine ceiling, `2 − 2/√3`), for ring-4 it only sets the clock hand in the limit (`g2` stays at `1`, `|Im|` becomes `2√2·J`; at finite `Q` it also moves the gap, by `1/(2Q²)`, per §4). Verifier Stage 2 gates `K_4 (1,1) = 1.0`, the global minimum in `(2,2)`, and `= 2 − 2/√3` to `< 10⁻⁷`; Stage 2b gates the ring-4 `(2,2)` spectrum `= {±2√2, 0⁴}·J` against the anti-periodic two-fermion sums (the chiral palindrome).

## 5. The connectivity ordering, and what is not universal

The ceiling onset is the growth of the largest single-particle degeneracy `m` with edge count:

| topology | `m` (max adjacency degeneracy) | `(1,1)` ladder | ceiling onset |
|---|---|---|---|
| chain (path) | `1` (no degeneracy) | `> 1`, never dips | never |
| ring (cycle) | `2` | `2(N−2)/N` even, `2(N−1)/N` odd; `≥ 1` always, `= 1` only at `N=4` | never in the `Q → ∞` limit (the `N=4` `(2,2)` mode lands on the floor; at finite `Q` it sits `1/(2Q²)` below it, §4) |
| star `K_{1,N−1}` | `N−2` | `4/(N−1)` | `N ≥ 6` |
| complete `K_N` | `N−1` | `4/N` | `N ≥ 5` (and `N=4` via `(2,2)`) |

More edges → larger degenerate manifold → darker coherence → lower ceiling → earlier onset. It is tempting to read off a universal `g2 = 4/(m+1)` (it gives `4/N` for `K_N` with `m=N−1`, and `4/(N−1)` for the star with `m=N−2`). **This is not a general law**, and the ring says so in the sharpest possible way: its degeneracy is `m = 2` at every `N`, yet its `(1,1)` commutant value is not one number but a sequence,

    ring `(1,1)` commutant  =  2(N−2)/N   (even N),    2(N−1)/N   (odd N),

so `1, 8/5, 4/3, 12/7, 3/2, 16/9, …` for `N = 4, 5, 6, 7, 8, 9`, machine-exact through `N = 11` in [`ring_ceiling_commutant_sweep.py`](../../simulations/spectral/ring_ceiling_commutant_sweep.py), and derived: in the plane waves the commutant is spanned by the projectors `|k⟩⟨k|`, at `⟨n_XY⟩` 0 (the trace) and 2, and by the operators `|k⟩⟨−k|`, at `2(N−1)/N` at odd N, while at even N the uniform rate couples `|k⟩⟨−k|` to `|k+π⟩⟨−k−π|` through a 2 × 2 block whose eigenvalues give `2(N−2)/N` and 2 ([PROOF_RING_FROZEN_BAND](PROOF_RING_FROZEN_BAND.md) §5, [F170](../ANALYTICAL_FORMULAS.md#f170)). A fixed `m` with a moving value is exactly what a `4/(m+1)` law forbids. The sequence also settles the ring's own status: it rises toward `2` rather than falling, it never goes below `1`, and it touches `1` only at `N = 4` (all on the XY network, and §4 records what isotropic Heisenberg does at N = 4), so **the ring has no structural ceiling at any N** and stays band-edge-protected like the chain (a statement about the `Q → ∞` limit, per §4, and about the XY network, per the same section); the ring's degenerate manifold is built from Fourier modes `e^{2πikj/N}`, and the two-fold `k ↔ −k` pairing is too little to fold a coherence away from the light. The per-family closed forms `4/N` and `4/(N−1)` are the real results; the degeneracy gives the *intuition* (more degeneracy → darker) but not the *value*. (Verifier final diagnostic prints the ring values to make the break explicit; the full ring picture, the `(p,q)` sweep and the half-filling seam, is the ring sweep and [F122](../ANALYTICAL_FORMULAS.md).)

## 6. Relation to the band edge and the Absorption Theorem

The structural ceiling is the Re-side companion of the topology band edge. The band edge `= J·ρ` (`ρ` the adjacency spectral radius) is the Im side: when it is the gap mode the clock reads `ω_mem = J·ρ` at `Re = −2γ` (`g2 = 1`). The ceiling is the regime where a darker `[H,A]=0` coherence undercuts it, dragging the strict gap to `g2 < 1` and the clock to `ω_mem = 0` (overdamped). Both rest on the Absorption Theorem `Re = −2γ⟨n_XY⟩`: the band edge is its `⟨n_XY⟩ = 1` line, the ceiling its darkest commutant value. Nothing here uses the chain gap-dominance proof, so the closed forms were Tier 1 derived independently of it (that proof has since landed, [Chain Gap-Dominance](PROOF_CHAIN_GAP_DOMINANCE.md), lifting `TopologyBandEdgeClaim` to Tier 1 derived too).

## 7. Corollary: the star has no coherence horizon (the low-Q regime)

The chain has a **coherence horizon** `Q*(N)`: below it the band edge stops being the slowest oscillating mode and an overdamped mode holds the gap (the clock reads `ω_mem → 0`). That horizon is a *dispersion* effect, a square-root exceptional point where the `{0,2}`-coherence pair of the dispersive single-particle band coalesces; it reduces to the single-excitation (Haken-Strobl) Liouvillian and scales as `Q*(N) ~ 2N/π` ([`CoherenceHorizonClaim`](../../compute/RCPsiSquared.Core/Symmetry/CoherenceHorizonClaim.cs), `PROOF_COHERENCE_HORIZON_SLOPE.md`).

**The star has no such horizon.** Its single-particle band is *flat*: the star adjacency spectrum is `±√(N−1)` (once each) and `0` with multiplicity `N−2`. No dispersion, no coalescence, no EP. The chain's Haken-Strobl SE-EP does not port: applied to the star it predicts a spurious horizon (e.g. `N=4` at `Q ≈ 261`) that the full Liouvillian flatly contradicts (the star is already protected far below it, at `Q = 20`).

Instead the *same* `(1,1)`-commutant value `4/(N−1)` that sets the high-Q ceiling governs the star at **every** `Q`:

- `4/(N−1) > 1` (`N = 4`): the sub-band mode is above the `2γ` floor, so the band edge protects down to a low-Q *crossing* near `Q ≈ 1.9` (a real, overdamped mode crosses the floor, not an EP).
- `4/(N−1) = 1` (`N = 5`, marginal): the sub-band mode sits *exactly* on the floor and is pulled marginally below at finite `Q`, asymptotically as `g2 → 1 − 1/Q²` (ring-4 is the same object with coefficient `1/2`, §4) (exact through `O(1/Q²)`: six digits at `Q ≥ 50`, but already `1%` off at `Q = 3`). There is no horizon and no oscillating memory at any finite `Q`, only asymptotic protection. (An apparent `Q* ≈ 316` read off a finite tolerance is an artifact of this `1/Q²` approach.)
- `4/(N−1) < 1` (`N ≥ 6`): the structural ceiling `g2 = 4/(N−1)` (§2–§3).
- `N = 3` is the path `P_3`, i.e. a chain, the lone exception, with the genuine `{0,2}`-EP at `√2`.

So the low-Q question is **subsumed** by the high-Q ceiling: one number, `4/(N−1)`, decides protection at all `Q`, and there is no separate star `Q*(N)` closed form. The chain's coherence horizon is the special case of a *dispersive* band; flat-band graphs do not have one. The survivor-level (dynamical) reading of this no-horizon statement, the star's slowest mode is *frozen* (`|Im| = 0`) at every `Q` for `N ≥ 5`, the same `4/(N−1) ≤ 1` ceiling read as a frozen seam, is [`THE_STAR_FROZEN_SEAM.md`](../THE_STAR_FROZEN_SEAM.md), which sits in the broader sterile↔birth-canal / odd↔even seam of [`STERILE_BIRTHCANAL_AND_THE_JUNCTION.md`](../STERILE_BIRTHCANAL_AND_THE_JUNCTION.md). Verifier: [`star_no_coherence_horizon.py`](../../simulations/spectral/star_no_coherence_horizon.py) (gate-first: chain SE-EP fidelity, the spurious star SE-EP, the `4/(N−1)` governance, the real-mode dichotomy).

Numerical corollary (Tier 2): it is the *hub*, not the flatness, that is decisive. A wheel graph (the same hub with a fully dispersive leaf-ring of tunable strength `ε`) still has no coherence horizon at any `ε`, robust across `N = 5, 6, 7`; the hub always hosts a real, zero-frequency survivor that outlives the dispersive leaf modes. So the no-horizon extends from the flat-band star to *any* hub-graph (the natural generalisation, not proven analytically here). See [`THE_HUB_KILLS_THE_HORIZON.md`](../../experiments/spectral/THE_HUB_KILLS_THE_HORIZON.md), verifier [`wheel_qstar_bandwidth.py`](../../simulations/wheel_qstar_bandwidth.py).
