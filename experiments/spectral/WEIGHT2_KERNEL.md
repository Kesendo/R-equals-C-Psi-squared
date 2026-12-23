# The Weight-2 Commutator Kernel: Where the Simple Story Ends

<!-- Keywords: weight-2 commutator kernel, Liouvillian degeneracy topology dependence,
SWAP representation theory, Heisenberg chain higher weight, d_real(2) formula,
multi-weight eigenvalue mixing, R=CPsi2 weight-2 kernel -->

**Status:** Numerically characterized (N = 3 through 6, three topologies); at N = 5..8 the chain's weight-2 count is the multiset bound plus the corner commutant, exactly ([DEGENERACY_PALINDROME](DEGENERACY_PALINDROME.md#a-lower-bound-at-every-k-and-the-chains-commutant-counts))
**Date:** April 3, 2026
**Authors:** Thomas Wicht, Claude (Anthropic)
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Depends on:** [Proof: Weight-1 Degeneracy](../../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md),
[Degeneracy Palindrome](DEGENERACY_PALINDROME.md)
**Verification:** [`simulations/weight2_kern_analysis.py`](../../simulations/weight2_kern_analysis.py)

---

## What this means

With one dancer, everything is simple: swap two positions, the dancer
moves, the sum does not change. With two dancers at once there are sums
of that kind too, but they need not be all. A sum can also be silent because
the changes that the different swaps make in it cancel each other, and how
they cancel depends on the wiring. A chain has few silent modes of this
second kind. A complete network has many.

The universal simplicity ends at one dancer, and comes back only when all
of them dance, or all but one. In between, the specific wiring of the
network shapes how many silent modes exist. The world becomes
complicated, and complex.

Whether this degeneracy structure shapes the geometry of the quantum state
flow is asked in [Bures Degeneracy](../crossing/BURES_DEGENERACY.md); for the Hamiltonian-dead
|+⟩^⊗N it cannot. The optical
interpretation is in [Optical Cavity Analysis](../dynamics/OPTICAL_CAVITY_ANALYSIS.md).

---

## What this document is about

At weight 1 the count is clean: on every connected graph with equal bonds
2N operators commute with H, and eight on the triangle
([proof](../../docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md)). This document asks: does the same structure extend
to weight 2?

The answer is no. The weight-2 commutator kernel is more complex: its dimension
depends on the topology, and beyond its 3(N − 1) SWAP-invariant vectors (the
multiset bound) it holds, on the chain from N = 4 on, vectors without definite SWAP eigenvalues, so the
simple group-theoretic argument from weight 1 covers only part of it. This is not a failure of the method;
it is a structural discovery about where the symmetry protection ends.

---

## Results

### Weight-2 kernel dimension: topology-dependent

| N | Chain | Star | Complete | w=2 sector dim |
|---|-------|------|----------|----------------|
| 3 | 6 | 6 | **8 (= K_3, +2)** | 24 |
| 4 | 13* | 16 | 36 | 96 |
| 5 | 14 | 30 | 54 | 320 |
| 6 | 19 | 68 | 133 | 960 |

The star on three sites is the chain. Star and complete graph at N = 6 are counted by
[`f50_per_weight_breakdown.py`](../../simulations/spectral/f50_per_weight_breakdown.py).

*Chain N=4: d_real(2) = 14, but ker([H,·]|_{w=2}) = 13. One eigenvalue
at Re = −0.2 comes from multi-weight mixing (not a pure w=2 mode).

On the triangle, the complete graph on three sites, weight 2 holds 8 and not the
chain's 6. Π carries the operators of weight w that commute with H onto those of weight
N − w, so the two are the partners of
[the triangle's two extra operators](../../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md#the-triangles-two-extra-operators) at weight 1.
They are the antisymmetrised words of X, Y, Z and of X, Y, I, and turn their sign under
every SWAP.

At J = 1 and γ = 0.05 all values match d_real(k = 2) but one: on the chain at N = 4 one real mode on that line
mixes weights (13 against 14; the ring at N = 4 has one too, DEGENERACY_PALINDROME).

### SWAP eigenvalue structure: the key difference from weight 1

**Weight 1:** On every connected graph with equal bonds but the triangle every kernel
vector satisfies SWAP_{ij}(v) = v for every bond ([proof](../../docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md)); the triangle has two
more, which turn their sign.

**Weight 2 on the chain (N ≥ 4):** In the numerical kernel basis the solver returns, no basis vector is
an eigenvector of every SWAP_{i,i+1}; at N = 4 the middle one fixes the whole kernel, the two outer ones do not. The kernel itself does contain
SWAP-invariant vectors, 3(N − 1) of them at every N (the symmetrised Pauli multisets of
[DEGENERACY_PALINDROME](DEGENERACY_PALINDROME.md#a-lower-bound-at-every-k-and-the-chains-commutant-counts)),
so the table below reads that basis, not the kernel's representation content. For the chain the kernel
is not S_N-stable (swapping sites 0 and 1 carries kernel vectors out of it), so no S_N representation is read
on it; on graphs whose automorphism group is S_N the irreps apply. The table's column "Mixed" counts basis vectors that
are not eigenvectors of every SWAP (the symmetric group of all N! permutations; "trivial" means every permutation acts as +1, "mixed" means permutations act as matrices that are neither all +1 nor all ±1).

| N | Trivial (+1) | Alternating (−1) | Mixed | Total |
|---|-------------|-----------------|-------|-------|
| 3 | 6 | 0 | 0 | 6 |
| 4 | 0 | 0 | 13 | 13 |
| 5 | 0 | 0 | 14 | 14 |
| 6 | 0 | 0 | 19 | 19 |

On the chain at N = 3 the whole kernel is SWAP-invariant (6 = 3(N − 1)), matching the weight-1 pattern. At N = 4..8
the chain's kernel exceeds its SWAP-invariant part by the corner commutant (see Excess below).

### Type class decomposition: no antisymmetric modes on the chain

The weight-2 Pauli strings have four type classes based on the active
pair: XX, XY, YX, YY. The SWAP between the two active positions maps
XY ↔ YX, creating symmetric (XY + YX) and antisymmetric (XY − YX)
combinations.

**Hypothesis (from task):** The kernel contains both symmetric and
antisymmetric type-class vectors.

**Result:** On the chain (N = 3 to 6) all kernel vectors have purely
symmetric type pairing (c_{XY} = c_{YX} for every Z-dressing); the
XY − YX sector contributes nothing to the kernel. On other graphs it can:
two of the triangle's eight vectors are the antisymmetrised words of X, Y, Z
and of X, Y, I.

### What is different at weight 2

An operator commutes with H as soon as its commutators with the bonds add up to zero;
it need not commute with each bond. At weight 1 the first implies the second, on every
connected graph with equal bonds but the triangle ([proof](../../docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md)). At weight 2 it does not,
on the chain from N = 4 on. The 3(N − 1) multiset vectors commute with every bond. The corner
commutant vectors beyond one orbit sum per corner do not: different SWAPs pull such a
vector in different directions, and only the sum of the commutators is zero.

### Excess over naive count

The naive count from symmetric types (XX, YY, XY+YX) with Z-count
orbits gives 3 × (N − 1) kernel vectors (3 types × (N−1) Z-counts
for N−2 passive positions):

| N | Kernel dim | Naive 3(N−1) | Excess |
|---|-----------|-------------|--------|
| 3 | 6 | 6 | 0 |
| 4 | 13 | 9 | 4 |
| 5 | 14 | 12 | 2 |
| 6 | 19 | 15 | 4 |

The naive count 3(N − 1) is the lower bound (k + 1)(N − k + 1) at k = 2, which holds for every
graph. The excess is the corner commutant: the (1,1) and (N−1,N−1) blocks carry ⌊N/2⌋ weight-2
commutant vectors each, the frozen modes of the R90 frozen divisor at uniform γ, one of each
SWAP-invariant, so the excess is at least 2(⌊N/2⌋ − 1) for N ≥ 5 and equal to it at N = 5..8 (2 at N = 5, 4 at N = 6); at N = 4,
k = 2 = N − 2 puts both corner pairs on one line and the excess is 4
([DEGENERACY_PALINDROME](DEGENERACY_PALINDROME.md#a-lower-bound-at-every-k-and-the-chains-commutant-counts)).

---

## The multi-weight mixing phenomenon

For Chain N = 4, d_real(2) = 14 but dim(ker([H,·]|_{w=2})) = 13.
One purely-real eigenvalue at Re = −4γ = −0.2 is not a pure weight-2
mode. It arises from Hamiltonian mixing between weight sectors: the
eigenoperator has components at the weights w = 0, 2 and 4,
and the combination of different dephasing rates averages to exactly
Re = −4γ. It sits in the X^⊗N-even half of the (2,2) block as the partner
of the pure weight-2 orbit sum T₂: an operator C commuting with H, of
weights 0 and 4, whose image under the dephasing is cancelled by the
commutator of H with a weight-2 operator C′, so that the mode is
C + γC′, exact at every γ
([The centre rung at N = 4](../../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md#the-centre-rung-at-n--4)).

On the triangle no real mode on the lines k = 1 and k = 2 mixes weights, at every γ/J but √3: d_real(1) = 8 is the number of weight-1
operators that commute with H, and it is that number which stands two above the least count, 2N = 6
([the triangle's two extra operators](../../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md#the-triangles-two-extra-operators)).

---

## Null results

- **No antisymmetric kernel vectors on the chain.** The XY − YX type class was
  hypothesized to contribute to the kernel via the alternating
  representation of S_N. On the chain it does not at N = 3 to 6; on the
  triangle it does, twice.

- **No known combinatorial family for the raw sequence.** The sequence [6, 13, 14, 19]
  for Chain N = 3, ..., 6 (and 14 for d_real(2) including the mixed
  mode at N=4) matches none of the families tried; its structure is the
  multiset bound plus the corner commutant, c_2 = 3N − 5 + 2⌊N/2⌋ at N = 5..8
  (a lower bound at every N ≥ 5; DEGENERACY_PALINDROME).

- **Burnside counting insufficient.** The orbit-counting approach (Burnside's lemma: count distinct patterns by averaging fixed points over all group elements)
  (number of S_N-invariant vectors per orbit) accounts for only
  3(N−1) of the kernel vectors. The excess is the corner commutant
  (Excess above).

---

## What this means for the project

1. **The count at weight 1 does not show the graph.** On every connected graph with equal bonds
   `d_real(1) = 2N`, and 8 on the triangle; at the weights from 2 to N − 2 (this
   document) only the lower bound (k + 1)(N − k + 1) is the same on every graph.
   At F50's exceptional couplings, a finite set of γ/J, real weight-mixing
   modes of the diagonal blocks (p, p) reach rung 1 as well
   ([the count at exceptional couplings](../../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md#the-count-at-exceptional-couplings)).

2. **The topology matters.** A universal formula `d_real(k, N)` for
   2 ≤ k ≤ N − 2 does not exist. Any formula must incorporate the bond
   structure of the graph.

3. **The palindrome is deeper than the kernel.** The palindrome
   `d_real(k) = d_real(N − k)` holds for every topology (proven via Π
   conjugation). But the individual values `d_real(k)` depend on the
   topology. The palindrome is a spectral symmetry; the degeneracy
   counts are dynamical.

4. **The Trivial/Alternating/Mixed table reads a basis.** For the chain the count is the multiset bound plus the corner
   commutant at N = 5..8 (DEGENERACY_PALINDROME); the table format stays useful where the automorphism group acts: the triangle's weight-1 kernel slots into it
   with one row, six in the Trivial column and two in the Alternating one. On graphs with a large automorphism group an
   irrep-by-irrep refinement at weight 2 is open.

---

## Reproduction

- Weight-2 kernel analysis: [`simulations/weight2_kern_analysis.py`](../../simulations/weight2_kern_analysis.py)
- Output: [`simulations/results/weight2_kern_analysis.txt`](../../simulations/results/weight2_kern_analysis.txt)
- Topology eigenvalues: `dotnet run -c Release -- rmt {chain|star|ring|complete}`
- Topology comparison: [`simulations/topology_degeneracy_compare.py`](../../simulations/topology_degeneracy_compare.py)
