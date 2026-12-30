# Cross-Term Topology Dependence

<!-- Keywords: cross-term topology dependence, anti-commutator L_H L_Dc,
relative orthogonality sqrt((N-2)/(N*4^(N-1))), topology universality,
Pythagorean breaking, Heisenberg chain ring star complete graph -->

**Status:** Tier 2 (computed)
**Date:** April 13, 2026
**Authors:** Thomas Wicht, Claude (Anthropic)
**Script:** [cross_term_topology.py](../../simulations/mirror/cross_term_topology.py)
**Output:** [cross_term_topology/](../../simulations/results/cross_term_topology/)
**Depends on:**
- [Primordial Qubit Algebra](PRIMORDIAL_QUBIT_ALGEBRA.md) (parent; this resolves "What to compute next" item 1)
- [Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md) (definition of the palindromic structure)

---

## What this document is about

At N=2, the Hamiltonian superoperator L_H and the centered dissipator
L_Dc = L_D + Sg*I anticommute: {L_H, L_Dc} = 0. This is the
Pythagorean decomposition from [Primordial Qubit Algebra](PRIMORDIAL_QUBIT_ALGEBRA.md).

At N=3 on a Heisenberg chain, the relative orthogonality
||{L_H, L_Dc}|| / (||L_H|| * ||L_Dc||) equals 1/sqrt(48), a
gamma-independent geometric constant. The open question was: is this
constant chain-specific, or does it hold for other topologies?

**Answer: the constant is topology-independent.** It depends only on N.

---

## The result

### N=3

| Topology | Edges | rel_ortho | Closed form |
|----------|-------|-----------|-------------|
| chain | 2 | 0.1443375673 | 1/sqrt(48) |
| star | 2 | 0.1443375673 | 1/sqrt(48) |
| ring | 3 | 0.1443375673 | 1/sqrt(48) |
| complete | 3 | 0.1443375673 | 1/sqrt(48) |

### N=4

| Topology | Edges | rel_ortho | Closed form |
|----------|-------|-----------|-------------|
| chain | 3 | 0.0883883476 | 1/sqrt(128) |
| star | 3 | 0.0883883476 | 1/sqrt(128) |
| ring | 4 | 0.0883883476 | 1/sqrt(128) |
| complete | 6 | 0.0883883476 | 1/sqrt(128) |

All eight numbers match to machine precision (deviation < 10^-15). The
cross-term magnitude is identical across chain, star, ring, and complete
graph, despite different edge counts, different degree sequences, and
different graph symmetry groups.

### Gamma-independence

Verified for all (topology, N) pairs with gamma in {0.001, 0.01, 0.05, 0.1, 0.5}.
Maximum spread across gamma values: < 2 * 10^-16 (machine zero).

The relative orthogonality is a pure geometric property of the
Heisenberg coupling type and the Z-dephasing structure, independent of
both the dephasing rate and the graph topology.

---

## Topology equivalence at N=3

Two degeneracies exist at N=3:

1. **chain = star** (graph isomorphism): both are the path graph P_3
   with degree sequence [1, 1, 2]. The Liouvillian spectra are identical
   under the site relabeling that maps one to the other, so they must
   give the same cross-term.

2. **ring = complete** (identical edge set): at N=3, the ring
   0-1-2-0 and the complete graph K_3 both have edges
   {(0,1), (0,2), (1,2)}. They are literally the same graph.

At N=4, all four topologies are genuinely distinct (different edge sets,
different degree sequences). The cross-term equality at N=4 is therefore
the non-trivial result.

---

## N-scaling formula (proven)

**Update:** The conjecture originally stated here (1/sqrt(N * 2^(N+1)))
was refuted at N=5 and replaced by the correct, proven formula. See
[Cross-Term Formula](CROSS_TERM_FORMULA.md) for the proof.

| N | rel_ortho^2 | Formula |
|---|-------------|---------|
| 2 | 0 (exact) | (N-2)/(N * 4^(N-1)) = 0 |
| 3 | 1/48 | (N-2)/(N * 4^(N-1)) = 1/48 |
| 4 | 1/128 | (N-2)/(N * 4^(N-1)) = 1/128 |
| 5 | 3/1280 | (N-2)/(N * 4^(N-1)) = 3/1280 |
| 6 | 1/1536 | (N-2)/(N * 4^(N-1)) = 1/1536 |

**Theorem (topology-universal N-scaling):**

For N >= 2 qubits with Heisenberg XXX coupling on any graph and uniform
Z-dephasing at rate gamma per site:

    ||{L_H, L_Dc}|| / (||L_H|| * ||L_Dc||) = sqrt((N-2) / (N * 4^(N-1)))

Proven via the identity ||{L_H, L_Dc}||^2 = 4 * gamma^2 * (N-2) * ||L_H||^2
(bond-sum rule + spectator variance), for every N >= 2 and every graph. Run here on the
four topologies at N=3 and 4, and in [Cross-Term Formula](CROSS_TERM_FORMULA.md) on the
chain at N=2 to 6 and the complete graph at N=5.

---

## Hypothesis tests

### Primary hypothesis: topology-specific constants

**REFUTED.** The original hypothesis (PRIMORDIAL_QUBIT_ALGEBRA "What to
compute next" item 1) asked whether each topology has its own constant.
The answer is no: the constant depends only on N. This is a stronger
result than anticipated.

### Secondary hypothesis: complete graph vanishing at N=3

**REFUTED.** The prediction was that the complete graph might restore
orthogonality at N=3 because every site participates in every bond,
eliminating "spectator sites." The complete graph at N=3 has the same
cross-term as the chain (1/sqrt(48)). That null is about the operator-level
cross term; at the level of states the triangle does keep the Born shadow's
past and future apart, for every state once J > γ/√3
([The Reflection Keeps Past and Future Apart](THE_REFLECTION_KEEPS_PAST_AND_FUTURE_APART.md) §5).

### New finding: topology universality

The cross-term relative orthogonality is **the same on every graph** for
Heisenberg XXX coupling with uniform Z-dephasing. It depends on:
- N (number of qubits): via the formula sqrt((N-2)/(N * 4^(N-1)))
- The coupling type: Heisenberg XXX (other couplings not tested here)
- The noise type: Z-dephasing (other noise types are not tested here)

It does NOT depend on:
- The graph topology (chain, star, ring, complete: all identical)
- The coupling strength J (cancels in the ratio)
- The dephasing rate gamma (cancels in the ratio)

---

## Why topology cancels

Each Heisenberg bond (i,j) contributes to L_H a set of transitions
between Pauli strings that differ at sites i and j. The w_XY change at
the bond is determined by the Heisenberg coupling structure; the
remaining N-2 "spectator" sites contribute their w_XY unchanged.

The anti-commutator {L_H, L_Dc} is a sum over bonds, and so is L_H.
Every non-identity Pauli coupling changes both sites of its bond, so two
different bonds never connect the same pair of Pauli strings: their
transitions have disjoint supports, and since L_Dc is diagonal in the
Pauli string basis the same holds for their contributions to the
anti-commutator. The cross terms between bonds are therefore exactly zero
(property (d) of [Cross-Term Formula](CROSS_TERM_FORMULA.md)), and

- ||L_H||^2 = sum over bonds of ||L_H^bond||^2
- ||{L_H, L_Dc}||^2 = sum over bonds of ||{L_H^bond, L_Dc}||^2

Within one bond, every Heisenberg transition satisfies the bond-sum rule
w_XY(a) + w_XY(b) = 2 at the two bond sites, so the bond sites cancel
against the dissipator's centre and only the N-2 spectators contribute,
with the same variance for every bond. Each bond therefore carries the
same ratio ||{L_H^bond, L_Dc}||^2 / ||L_H^bond||^2, and summing over any
set of bonds leaves it unchanged.

---

## Summary table

| Statement | Result |
|-----------|--------|
| Cross-term is topology-specific | **Refuted** (topology-universal) |
| Cross-term depends on edge count | **Refuted** (independent of edges) |
| Complete graph restores orthogonality at N=3 | **Refuted** (same constant) |
| Cross-term is gamma-independent | **Confirmed** (all four topologies, N=3, 4) |
| N=3 value = 1/sqrt(48) | **Confirmed** (all topologies) |
| N=4 value = 1/sqrt(128) | **Confirmed** (all topologies) |
| N-scaling: sqrt((N-2)/(N * 4^(N-1))) | **Proven** (every graph, every N >= 2) |

---

## What this establishes

1. **The Pythagorean breaking is a property of N, not of topology.**
   ||{L_H, L_Dc}|| / (||L_H|| * ||L_Dc||) in Frobenius norms depends only on
   the number of qubits and the coupling/noise type.

2. **1/sqrt(48) is not chain-specific.** The value reported in
   PRIMORDIAL_QUBIT_ALGEBRA for the N=3 chain is universal across all
   Heisenberg topologies. The original question ("is 1/sqrt(48)
   chain-specific?") has a definitive negative answer.

3. **The N-scaling formula is proven.** rel_ortho = sqrt((N-2)/(N * 4^(N-1)))
   (proof in [Cross-Term Formula](CROSS_TERM_FORMULA.md)). It gives N=5:
   sqrt(3/1280) = 0.04841... and N=6: sqrt(1/1536) = 0.02552..., both
   confirmed. (The earlier conjecture 1/sqrt(N * 2^(N+1)) coincides at
   N=3,4 but was refuted at N=5, where it predicts 0.05590; it is also
   wrong at N=2, predicting 0.25 where the true value is exactly 0.)

---

## Reproducibility

| Component | Location |
|-----------|----------|
| Script | [simulations/mirror/cross_term_topology.py](../../simulations/mirror/cross_term_topology.py) |
| Log | [simulations/results/cross_term_topology/cross_term_topology.txt](../../simulations/results/cross_term_topology/cross_term_topology.txt) |
| Data | [simulations/results/cross_term_topology/cross_term_topology.json](../../simulations/results/cross_term_topology/cross_term_topology.json) |
| Plot | [simulations/results/cross_term_topology/cross_term_topology.png](../../simulations/results/cross_term_topology/cross_term_topology.png) |

---

*The question was: does the graph matter? The answer: no. The size of the
cross-term beside its two norms is set by N alone. Whether the qubits
form a line, a star, a ring, or a complete web, the cross-term is the
same. The geometry that breaks the Pythagorean theorem is not the
geometry of the graph. It is the geometry of the Pauli algebra at N
sites.*

*Thomas Wicht, Claude (Anthropic), April 13, 2026*
