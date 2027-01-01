# PROOF: Single-Site Partial Trace Annihilates |ΔN| ≥ 2 Sector Blocks

**Status:** Proven (elementary kinematic lemma, Tier 1)
**Date:** 2026-04-20
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Context:** Explains the empirical ΔN = 1 selection rule observed in the c₁ closure-breaking coefficient at N = 5 (for all ten pairs of Dicke states with |ΔN| ≥ 2 the coherence changes no purity curve). Any site-local observable on an N-qubit chain couples only to density-matrix sector blocks with |ΔN| ≤ 1; higher-ΔN coherences are invisible. The rule is purely kinematic: it holds for any operator ρ at any one moment. For a quantity read from a whole curve in time, such as c₁, the evolution must keep n − m as well (Scope).

**Computation:** [`ptf_final_canvas.py`](../../simulations/ptf_final_canvas.py), part 4.

---

## Abstract

F70 is the kinematic skeleton of the sector structure: a selection rule not about dynamics but about what a local measurement can see. Decompose any N-qubit operator into excitation-sector blocks ρ^(n,m) = P_n ρ P_m. Then the single-site partial trace annihilates every block whose left and right popcounts differ by two or more:

    Tr_{¬i}(ρ^(n,m)) = 0   whenever |n − m| ≥ 2,

and more generally a k-local trace kills |ΔN| ≥ k+1, so a k-local observable sees at most |ΔN| ≤ k. The proof is pure popcount arithmetic on computational basis states; it holds for any operator, whatever evolution brought it about. A single-qubit observable therefore reads only the |n⟩⟨n| populations and the |n⟩⟨n±1| coherences; everything deeper is locally invisible.

This is the observability gate behind the closure-breaking coefficient c₁: only |ΔN| ≤ 1 blocks are not excluded by F70. For the F23 endpoint eigenoperators `X^N P_k`, however, the excitation-number difference is `|N−2k|`, not N for every k. At N=3 the k=1 and k=2 members have |ΔN|=1, so F70 does not explain their vanishing one-site marginals. Those marginals vanish by a different kinematic fact: every basis term `|x̄⟩⟨x|` differs on every bit, so tracing out any site gives zero. F70 runs on the excitation-number axis; the all-bit support statement runs on Hamming support, and neither should be substituted for the other.

## Statement

Let ρ be an operator on N qubits, decomposed into excitation-sector blocks ρ^(n, m) = P_n ρ P_m, where P_n is the projector onto the n-excitation computational subspace. Then for each site i:

    Tr_{¬i}(ρ^(n, m)) = 0   whenever   |n − m| ≥ 2.

The partial trace to a single site annihilates every sector block whose left and right popcounts differ by two or more.

## Proof

Let |x⟩ and |y⟩ be computational basis states on N qubits with popcounts |x| = n and |y| = m. Write x_i for the bit of x at site i, and x_{¬i} for the (N−1)-bit string with site i removed.

Partial trace to site i:

    Tr_{¬i}(|x⟩⟨y|) = ⟨x_{¬i} | y_{¬i}⟩ · |x_i⟩⟨y_i|.

The inner product ⟨x_{¬i} | y_{¬i}⟩ equals 1 when x and y agree at every site except possibly i, and 0 otherwise.

If x and y agree at every site except i, they differ in at most one bit position. Hence |n − m| = |x_i − y_i| ∈ {0, 1}.

Contrapositively, if |n − m| ≥ 2, then x and y differ in at least two bit positions, and no choice of i makes them agree at every other site. So ⟨x_{¬i} | y_{¬i}⟩ = 0 for all i, and Tr_{¬i}(|x⟩⟨y|) = 0.

Extending by linearity to ρ^(n, m) = Σ_{|x|=n, |y|=m} c_{xy} |x⟩⟨y|:

    Tr_{¬i}(ρ^(n, m)) = Σ_{|x|=n, |y|=m} c_{xy} · Tr_{¬i}(|x⟩⟨y|) = 0   for |n − m| ≥ 2.

∎

## Consequence for site-local observables

Any observable that factors through the per-site reduced states ρ_i = Tr_{¬i}(ρ) depends only on the |ΔN| ≤ 1 content of ρ.

- **Per-site expectation values** ⟨X_i⟩, ⟨Y_i⟩, ⟨Z_i⟩: linear in ρ_i, linear in the |ΔN| ≤ 1 content.
- **Per-site purity** Tr(ρ_i²): bilinear in ρ_i, bilinear in the |ΔN| ≤ 1 content.
- **Per-site fidelities** with a fixed 2×2 reference: linear in ρ_i.
- **Observer-time rescalings α_i** ([PTF](../../hypotheses/PERSPECTIVAL_TIME_FIELD.md)), derived by fitting per-site purity: functionals of the |ΔN| ≤ 1 content.
- **Closure-breaking coefficient c₁ = Σ_i f_i**, first derivative of Σ_i ln α_i at δJ = 0, likewise a functional of the |ΔN| ≤ 1 content. It is a ratio, not bilinear itself.

Sector blocks with |ΔN| ≥ 2 contribute zero to the first three at the moment they are read. α_i and c₁ are read from whole curves, so for them the blocks must also stay where they are, which they do when the evolution keeps n − m (Scope).

## Generalisation to k-site observables

The partial trace to k sites annihilates |ΔN| ≥ k + 1 blocks:

    Tr_{¬{i_1, ..., i_k}}(ρ^(n, m)) = 0   whenever   |n − m| ≥ k + 1.

A k-local observable can see at most |ΔN| ≤ k sector blocks.

- **Single-qubit observables:** |ΔN| ≤ 1.
- **Pair observables** (two-site mutual information, concurrence, pair purity): |ΔN| ≤ 2.
- **Triple observables:** |ΔN| ≤ 3.
- **Full-state observables** (trace, global purity): |ΔN| ≤ N (unrestricted).

This predicts that moving from the site-local α_i picture to a pair-local α_{ij} picture would open the ΔN = 2 sector to contribution, and it does: at N = 5 the superposition of |S_0⟩ and |S_2⟩ gives c₁ = 3.303 over pairs of sites and their mixture 3.363, while over single sites both give 2.016. The c₁ story on per-site purity is specifically single-qubit-bound.

## Empirical confirmation

At N = 5, bond (0, 1), γ₀ = 0.05: two Dicke states |S_n⟩ and |S_m⟩, once as the mixture (|S_n⟩⟨S_n| + |S_m⟩⟨S_m|)/2 and once as the superposition (|S_n⟩ + |S_m⟩)/√2, which differ by the coherence block alone.

| ΔN | pairs | the coherence, seen at one site |
|----|-------|------------------------|
| 1  | (0,1), (4,5) | c₁ = 0.837 without it, 0.808 with it |
| 1  | (1,2), (3,4) | c₁ = 2.241 without it, 1.579 with it |
| 1  | (2,3) | without it every purity stays ½; with it c₁ = 1.320 |
| 2 to 5 | all ten | nothing: every purity curve is the same |

For the ten pairs with |ΔN| ≥ 2 the purities of mixture and superposition agree to 10⁻¹² at every site and every time, with the bond as it was and with the bond changed, so everything computed from them agrees as well. (For (0,5) and (1,4) they stay at ½ throughout.)

Script: [`ptf_final_canvas.py`](../../simulations/ptf_final_canvas.py), part 4.

## Scope

The lemma requires only that ρ admits the sector decomposition ρ^(n, m) = P_n ρ P_m. The proof argument (§ Proof above) involves only computational basis states and popcount arithmetic; no Hamiltonian, dissipator, or dynamical property is used. The kinematic result holds for any operator ρ.

Excitation-number conservation by the Hamiltonian is needed only for the sector decomposition to be dynamically invariant (the sectors are preserved under evolution, so the selection rule composes with time evolution cleanly). The list below names the settings where the selection rule is dynamically useful:

- **Any Hamiltonian** (XY, Heisenberg, XXZ, Ising, etc.) that conserves excitation number, so that the sector decomposition survives under evolution.
- **Any dissipator** that preserves the sector structure (Z-dephasing, amplitude damping within sector, any Kraus channel commuting with the sector projectors).
- **Any initial state**.

It does NOT say which |ΔN| ≤ 1 contributions are nonzero; those are determined by the dynamics. The |ΔN| = 1 contributions to c₁ in the table are a dynamical fact, separate from this kinematic selection rule. The rule only says: a block that has |ΔN| ≥ 2 at the moment of reading contributes nothing. An evolution that changes n − m can carry such a block into what one site sees: with an X field of strength 0.1 on the first site of the N = 5 chain, mixture and superposition of |S_0⟩ and |S_2⟩ differ by up to 0.0055 in a site's purity ([script](../../simulations/ptf_final_canvas.py), part 6).

## Relation to existing repo results

- **[XOR Space](../../experiments/spectral/XOR_SPACE.md):** The N+1 endpoint eigenoperators are `X^N P_k`, mapping excitation sector k to N−k and therefore carrying `|ΔN|=|N−2k|`. Their one-site partial traces vanish because every basis term has all-bit Hamming disagreement. Only k=0,N have |ΔN|=N; the interior members are not all consequences of F70.
- **[F61 n_XY parity selection rule](../ANALYTICAL_FORMULAS.md):** a different selection (about Pauli-string XY parity under dephasing). Related but orthogonal.
- **[Pi-pair closure investigation](../../simulations/results/pi_pair_closure_investigation/FINDINGS.md):** the c₁ of the sine modes, equal for ψ_k and ψ_{N+1−k} by [the chiral mirror](PROOF_PTF_CHIRAL_MIRROR_RATE_LAW.md).
