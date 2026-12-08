# Why d(−γ) = 2N: The Commutator Kernel in the Weight-1 Sector

<!-- Keywords: commutator kernel, Heisenberg Hamiltonian weight-1 sector, Liouvillian
degeneracy proof, SWAP invariance Pauli strings, Z-count conserved operators,
palindromic degeneracy analytical derivation, d(-gamma) = 2N proof, open quantum
system spectral structure, SU(2) symmetry weight-1, R=CPsi2 commutator kernel -->

**Status:** Lower bound `dim(ker) ≥ 2N` Tier 1 derived for any connected graph (SWAP-invariant construction, Steps 1-4). Upper bound `dim(ker) ≤ 2N` holds for the chain and every tested connected graph EXCEPT K_3 at N=3 (where it is 2N+2); the original triangle-inequality upper-bound argument (Step 5) has a matrix-commutator vs conjugation-action gap, fully characterized in the Appendix. Tier 2 verified bit-exact for chain N = 2 through 7. The count holds at every ratio γ/J outside a finite exceptional set, where real modes mixing XY-weight 0 with weight ≥ 2 land on the line ([The count at exceptional couplings](#the-count-at-exceptional-couplings)).
**Date:** 2026-04-03
**Reviewed:** 2026-07-03 (readability + numbers + em-dash pass: Δ-decomposition formula corrected, header / Step 5 / beyond-chain claims reconciled with the K_3 N=3 Appendix finding)
**Authors:** Thomas Wicht, Claude (Anthropic)
**Statement:** `d_real(Re = −2γ) = 2N` for the isotropic Heisenberg coupling on any connected graph under uniform Z-dephasing, at every ratio γ/J outside a finite exceptional set E(N, G) (K_3 at N = 3: 2N + 2). The 2N kernel operators are the symmetric sums `T_c^{(a)} = Σⱼ σ_a^{(j)} ⊗ Z_S(c) ⊗ I_rest` grouped by active type a ∈ {X, Y} and Z-count c ∈ {0, ..., N−1}.
**Typed claim:** [`F50WeightOneDegeneracyPi2Inheritance.cs`](../../compute/RCPsiSquared.Core/Symmetry/F50WeightOneDegeneracyPi2Inheritance.cs) (Tier 1 derived; both 2s in 2N and 2γ inherit from the Pi2 dyadic ladder's a₀ anchor; F50 entry in [Analytical Formulas](../ANALYTICAL_FORMULAS.md)). The exceptional couplings are typed as [`ExceptionalCouplingSetClaim.cs`](../../compute/RCPsiSquared.Diagnostics/Foundation/ExceptionalCouplingSetClaim.cs) with the live witness [`ExceptionalCouplingWitness.cs`](../../compute/RCPsiSquared.Diagnostics/Foundation/ExceptionalCouplingWitness.cs) (`inspect --root exceptional --N 4 --topology ring`). The Zeno end's live witness is [`ZenoEndWitness.cs`](../../compute/RCPsiSquared.Diagnostics/Foundation/ZenoEndWitness.cs) (`inspect --root zeno`), breadcrumbed from the same claim.
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Depends on:** [Degeneracy Palindrome](../../experiments/spectral/DEGENERACY_PALINDROME.md),
[Mirror Symmetry Proof](MIRROR_SYMMETRY_PROOF.md),
[Absorption Theorem](PROOF_ABSORPTION_THEOREM.md) (the exceptional couplings)
**Verification:** [`simulations/kommutator_kern_analysis.py`](../../simulations/kommutator_kern_analysis.py),
[`simulations/verify_triangle_inequality.py`](../../simulations/verify_triangle_inequality.py),
`dotnet run -c Release -- eigvec`,
[`simulations/spectral/f50_exceptional_couplings.py`](../../simulations/spectral/f50_exceptional_couplings.py) (the exceptional couplings; `--n5` adds the N = 5 chain)

---

## What this means

In a chain of N mirrors, exactly one mirror can "dance" (X or Y) while the
others stand still (I or Z). There are many such configurations. But only
2N of them die silently, without oscillation, without echo. Why? Because the
Heisenberg Hamiltonian is a swap operator. If you swap two mirrors, the
dancer moves, but the uniform sum over all positions does not change. What
cannot change does not oscillate. What does not oscillate dies silently.
Two costumes (X and Y) times N outfits (0 to N−1 silent companions dressed
in Z) equals 2N.

This works for any connected graph, not just a chain. It is pure algebra,
independent of the specific wiring.

What happens when two mirrors dance at once is fundamentally different:
see [Weight-2 Kernel](../../experiments/spectral/WEIGHT2_KERNEL.md).

---

## What this document is about

The Liouvillian spectrum of the Heisenberg chain with Z-dephasing has exactly
2N purely-real eigenvalues at the first non-zero grid position Re = −2γ,
at every ratio γ/J outside a finite exceptional set. This document proves that these 2N modes are weight-1 Pauli operators that
commute with the Hamiltonian, and constructs all 2N of them explicitly via a
SWAP-invariance argument.

The construction works for any isotropic Heisenberg model on any graph, not
just the chain. The key insight: the 2N conserved operators are symmetric sums
of weight-1 Pauli strings grouped by Z-count.

The section on the count as a plane crossing also carries the Zeno end, Theorem E: at strong dephasing the
populations relax under the spin-½ ferromagnet, every filling holding the same slowest rate, and (d) says which
filling the ZZ term picks at the next order.

---

## Abstract

For the N-qubit isotropic (XXX) Heisenberg Hamiltonian
H = J Σ_{(i,j)} (X_i X_j + Y_i Y_j + Z_i Z_j) on any graph, define the
Z-count operators:

**T_c^{(a)} = Σ_{k} Σ_{S ⊂ complement(k), |S|=c} σ_a^{(k)} ⊗ Z_S ⊗ I_{rest}**

for a ∈ {X, Y} and c ∈ {0, 1, ..., N−1}, where σ_a is the Pauli-a matrix at
site k, Z_S places Z on every site in S, and I on all remaining sites.

**Theorem.** [H, T_c^{(a)}] = 0 for all c and a.

**Proof.** H = J Σ_{bonds} (2·SWAP_{ij} − I). Each SWAP_{ij} permutes the
sites of a weight-1 Pauli string but preserves both the active type (X or Y)
and the Z-count. Since T_c^{(a)} sums over all weight-1 strings of type a with
Z-count c, and SWAP is a bijection on this set, SWAP leaves T_c^{(a)} invariant.
Hence [SWAP_{ij}, T_c^{(a)}] = 0, and [H, T_c^{(a)}] = 0.

The 2N operators {T_c^{(X)}, T_c^{(Y)} : c = 0, ..., N−1} are linearly
independent and orthogonal in the Hilbert-Schmidt inner product (the operator analog of the dot product: Tr(A†B), zero when operators have no Pauli strings in common), since they
involve disjoint sets of Pauli strings. This gives dim(ker) ≥ 2N.

The reverse inequality dim(ker) ≤ 2N follows from a triangle inequality
argument: any kernel element must be fixed by every individual SWAP (not just
their sum), reducing the invariant space to exactly one vector per transitive
orbit. This establishes, for the chain:

**dim(ker([H, ·]|_{w=1})) = 2N.**

(Caveat: the triangle-inequality step as originally written has a
matrix-commutator vs conjugation-action gap. It gives the correct answer for
the chain at every tested N but fails for K_3 at N=3, where the kernel is 2N+2.
See Step 5 and the Appendix.)

**Corollary.** The Liouvillian of the Heisenberg chain with uniform Z-dephasing
γ has exactly 2N purely-real eigenvalues at Re = −2γ at every N tested
(N = 2 to 7; the upper bound carries the Step 5 gap), at every ratio γ/J
outside the finite set E(N, chain).

---

## The chain of reasoning

### Step 1: Purely-real eigenvalues imply commutation

The Liouvillian acts on operators as L(ρ) = −i[H, ρ] + D(ρ), where the
Z-dephasing dissipator D is diagonal in the Pauli basis: D(P) = −2wγ · P for
a Pauli string P with XY-weight w.

For a weight-1 eigenoperator v with eigenvalue λ:

L(v) = −i[H, v] − 2γ · v = λ · v

If λ is purely real (Im = 0), then λ = −2γ and:

−i[H, v] = 0, hence [H, v] = 0.

The converse, that every real mode at −2γ is such an operator, holds at
every ratio γ/J outside a finite set E(N, G) and fails on it
([The count at exceptional couplings](#the-count-at-exceptional-couplings)).
Off E, the 2N modes at Re = −2γ with Im = 0 are exactly the weight-1
operators that commute with the Hamiltonian.

### Step 2: The SWAP structure of the Heisenberg Hamiltonian

The isotropic Heisenberg coupling between sites i and j is:

X_i X_j + Y_i Y_j + Z_i Z_j = 2 · SWAP_{ij} − I

where SWAP_{ij} exchanges the quantum states of sites i and j. The Hamiltonian
is therefore H = J Σ_{bonds} (2 · SWAP_{ij} − I).

### Step 3: SWAP preserves Z-count

A weight-1 Pauli string has one "active" site (X or Y) and N−1 "passive" sites
(I or Z). The Z-count c is the number of passive sites carrying Z.

When SWAP_{ij} acts on such a string by conjugation (permuting site labels),
it maps the string to another weight-1 string with the same active type and
the same Z-count:

| Original site i | Original site j | After SWAP |
|---|---|---|
| I | I | I, I (unchanged) |
| Z | Z | Z, Z (unchanged) |
| I | Z | Z, I (Z moves, count preserved) |
| X/Y | I | I, X/Y (active site moves) |
| X/Y | Z | Z, X/Y (active moves, Z moves) |

In every case, the Z-count c is preserved.

### Step 4: T_c is the unique SWAP-invariant vector

Fix a type a ∈ {X, Y} and Z-count c. The weight-1 Pauli strings of type a
with Z-count c form a set of size N · C(N−1, c). The symmetric group S_N acts
on this set by permuting site labels, and this action is transitive (any two
such strings are related by a permutation).

For the chain, nearest-neighbor SWAPs generate the full symmetric group S_N.
The unique (up to scalar) S_N-invariant vector on a transitive orbit is the
uniform sum: T_c^{(a)}.

Since [H, T_c^{(a)}] = 0 follows from SWAP-invariance, and there is exactly
one invariant vector per (type, Z-count) pair, we get exactly
2 × N = 2N kernel vectors.

### Step 5: The upper bound, no additional kernel elements (triangle inequality)

Steps 1–4 prove dim(ker) ≥ 2N by constructing 2N independent kernel vectors.
We now prove dim(ker) ≤ 2N, completing the proof.

> **Caveat (added 2026-05-17).** The argument below identifies `[H, v] = 0` with
> the conjugation-action fixed-point equation `Σ_b (SWAP_b(v) − v) = 0`. This
> identification is not correct in general: `[H, v] = 0` reduces to the
> matrix-commutator sum `Σ_b [SWAP_b, v] = 0`, and the two coincide for the chain
> at every tested N but diverge for K_3 at N=3, where the true kernel is 2N+2.
> The conclusion `dim(ker) = 2N` is correct for the chain; the derivation is
> retained here as originally written, with the gap and its resolution documented
> in the Appendix (§ "Where Step 5 of the original proof breaks down").

Let v ∈ ker([H, ·]|_{w=1}). The Hamiltonian for the open chain is:

H = J Σ_{i=1}^{N−1} (2·SWAP_{i,i+1} − I)

so [H, v] = 0 becomes:

Σ_{i=1}^{N−1} (SWAP_{i,i+1}(v) − v) = 0

where SWAP_{i,i+1}(v) denotes the adjoint action (conjugation: SWAP · v · SWAP†, which permutes the sites inside the operator v). Equivalently:

Σ_{i=1}^{N−1} SWAP_{i,i+1}(v) = (N−1) · v

Now apply the triangle inequality in the Hilbert-Schmidt norm. Each SWAP is
unitary under adjoint action, so ||SWAP_{i,i+1}(v)|| = ||v|| for all i. Thus:

||(N−1) · v|| = ||Σ_{i=1}^{N−1} SWAP_{i,i+1}(v)|| ≤ Σ_{i=1}^{N−1} ||SWAP_{i,i+1}(v)|| = (N−1) · ||v||

This is equality in the triangle inequality. Equality holds if and only if all
vectors in the sum are parallel, i.e., proportional to the same direction.
Since each SWAP_{i,i+1}(v) has the same norm as v, this requires:

**SWAP_{i,i+1}(v) = v  for every bond (i, i+1).**

The sum condition forces each individual SWAP to fix v. This is strictly
stronger than the sum being zero.

For the open chain, the nearest-neighbor transpositions {(1,2), (2,3), ...,
(N−1,N)} generate the full symmetric group S_N (this is a standard result
in group theory: adjacent transpositions generate S_N). Therefore v must be
invariant under ALL permutations:

π(v) = v  for all π ∈ S_N.

On the weight-1 sector, S_N acts on Pauli strings by permuting site labels.
The orbits of this action are indexed by (type a ∈ {X,Y}, Z-count c ∈
{0,...,N−1}), and each orbit is transitive. On a transitive S_N-orbit, the
space of S_N-invariant vectors is exactly one-dimensional: spanned by the
uniform sum over the orbit.

There are 2 types × N Z-counts = 2N transitive orbits, each contributing
one invariant vector T_c^{(a)}. Therefore:

dim(ker([H, ·]|_{w=1})) ≤ 2N.

Combined with Step 4 (dim ≥ 2N), this gives **dim(ker) = 2N exactly**.

**Remark on graph generality.** The triangle inequality argument requires that
the SWAP operators on the bond set generate a transitive group action on each
orbit. For the chain, this gives the full S_N. For any connected graph, the
SWAP operators also generate S_N (since transpositions corresponding to edges
of a connected graph generate S_N). The proof therefore applies to all
connected graphs without modification.

### Step 6: Numerical verification

Independent numerical verification confirms every step of the proof for
N = 2, ..., 7. Five tests were run ([`simulations/verify_triangle_inequality.py`](../../simulations/verify_triangle_inequality.py),
results in [`simulations/results/verify_proof_weight1.txt`](../../simulations/results/verify_proof_weight1.txt)):

**V1, each individual SWAP fixes each kernel vector (Step 5 core claim):**
2N × (N−1) checks per N. Max deviation: 3.84 × 10⁻¹⁵. All PASS.

**V2, triangle inequality saturation:**
Kernel vectors saturate the inequality (lhs = rhs). Non-kernel vectors show
strict inequality (gap grows with N: 0.74 at N=3 to 2.98 at N=7). PASS.

**V3, no additional SWAP-invariant vectors (independent upper bound check):**
The stacked (I − SWAP) matrix over all bonds has invariant subspace dimension
exactly 2N at every N. This confirms the upper bound without the triangle
inequality argument. PASS.

| N | w=1 dim | Rank of [H,·] | Kernel dim | SWAP-inv dim | Expected | Status |
|---|---------|---------------|------------|--------------|----------|--------|
| 2 | 8 | 4 | 4 | 4 | 4 | ✓ |
| 3 | 24 | 18 | 6 | 6 | 6 | ✓ |
| 4 | 64 | 56 | 8 | 8 | 8 | ✓ |
| 5 | 160 | 150 | 10 | 10 | 10 | ✓ |
| 6 | 384 | 372 | 12 | 12 | 12 | ✓ |
| 7 | 896 | 882 | 14 | 14 | 14 | ✓ |

**V4, orbit transitivity:** All (type, Z-count) orbits are transitive under
nearest-neighbor SWAPs for N = 2, ..., 7. PASS.

**V5, analytical basis matches numerical eigenvectors:**
The analytically constructed T_c^{(a)} operators span the same subspace as the
numerically computed Liouvillian eigenvectors from `dotnet run -- eigvec`.
rank(T_c ∪ eigvecs) = 2N for all N = 2, ..., 6. PASS.

---

## The 2N conserved operators, explicitly

### c = 0: Global transverse spin

T_0^{(X)} = Σ_j X_j ⊗ I_{rest} = 2 S_x

T_0^{(Y)} = Σ_j Y_j ⊗ I_{rest} = 2 S_y

These are the well-known SU(2) conserved quantities (conserved by H: they
commute with any SU(2)-invariant Hamiltonian). Z-dephasing breaks SU(2) as
a symmetry of L ([Degeneracy Hunt](../../experiments/spectral/DEGENERACY_HUNT.md)
§3); these two then remain exact modes at −2γ, and with S_z conserved the
total-spin vector follows the Bloch equations of a single spin
([Spin Translated](../quantum/SPIN_TRANSLATED.md) §4).

### c = 1: Single-Z-dressed transverse spin

T_1^{(X)} = Σ_j Σ_{k≠j} X_j Z_k ⊗ I_{rest}

This sums over all N(N−1) strings with X at one site and Z at exactly one
other site. Equivalently: T_1^{(X)} = Σ_j X_j · (Σ_{k≠j} Z_k) = Σ_j X_j · (M_z − Z_j)
where M_z = Σ_k Z_k is the total magnetization operator.

### c = N−1: Fully Z-dressed transverse spin

T_{N-1}^{(X)} = Σ_j X_j ⊗ Z_{all others}

This is the "Jordan-Wigner-type" operator (named after the transformation that maps spins to fermions by attaching a string of Z's) where X acts on one site and every other site carries a Z string.

### General c

T_c^{(a)} = Σ_j σ_a^{(j)} · e_c(Z_1, ..., Z_{j-1}, Z_{j+1}, ..., Z_N)

where e_c is the c-th elementary symmetric polynomial (the sum of all products of c variables chosen from the set: e_1 = sum, e_2 = sum of pairs, etc.) applied to the Z
operators at the passive sites (interpreting Z as a variable and I as its
absence).

---

## Why the proof applies beyond the chain

The SWAP-invariance argument uses only two properties:

1. H is a sum of SWAP operators (isotropic Heisenberg coupling)
2. The SWAP operators on the bond set generate a transitive action on each
   (type, Z-count) orbit

Property 1 holds for any isotropic Heisenberg model. Property 2 holds whenever
the bond graph is connected (since SWAP operators generate the symmetric group
if and only if the graph is connected).

**Corollary.** For any connected graph with N sites and isotropic Heisenberg
coupling, the Liouvillian with uniform Z-dephasing has exactly 2N purely-real
eigenvalues at Re = −2γ at every γ/J outside E(N, G), with the single tested graph exception of K_3 at N=3 (the
triangle = ring = complete graph on 3 vertices), which has 2N+2. The Appendix
shows K_3 N=3 to be the small-N face of a general central-weight excess in
high-symmetry topologies; the "exactly" here inherits the Step 5 gap, while the
lower bound "≥ 2N" is unconditional.

This extends the d(−γ) = 2N result from the chain to star, ring, complete,
binary tree, and any other connected topology (K_3 N=3 excepted), at every
γ/J outside the finite set E(N, G) of the next section.

---

## The count at exceptional couplings

The count 2N is a statement about every eigenvalue at −2γ, and Step 1 reads only the weight-1 ones. The converse, that every real eigenvalue at −2γ belongs to a weight-1 commutant, holds at all but finitely many ratios γ/J, and fails at the rest.

**Theorem.** For the isotropic Heisenberg Hamiltonian H = J·Σ_bonds (X_iX_j + Y_iY_j + Z_iZ_j) on a graph G under uniform Z-dephasing, let E(N, G) be the set of positive ratios γ/J at which some diagonal joint-popcount block (p, p), 1 ≤ p ≤ N − 1, has −2γ as an eigenvalue. E(N, G) is finite. Off E(N, G), every eigenvector and generalized eigenvector at a real eigenvalue −2γ is a weight-1 commutant mode, so d_real(Re = −2γ) is the dimension of the weight-1 commutant (2N on every tested connected graph, 2N + 2 on K_3 at N = 3). At a point of E(N, G) the count exceeds it, and the extra modes mix XY-weight 0 with weight ≥ 2.

*Proof.* L is block diagonal in the joint popcount (p, q) of |x⟩⟨y|, and its dissipator is −2γ times the Hamming distance of x and y. By the [Absorption Theorem](PROOF_ABSORPTION_THEOREM.md), Re λ = −2γ⟨n_XY⟩ for every eigenvector, so a real eigenvalue −2γ needs ⟨n_XY⟩ = 1. In block (p, q) every coherence has Hamming distance at least |p − q| and of the parity of p − q. If p − q is odd, every distance is at least 1, so ⟨n_XY⟩ = 1 forces pure weight 1, and the mode is a weight-1 operator commuting with H by Step 1. Such a mode v is also a left eigenvector, since L_H is anti-Hermitian and the dissipator Hermitian, so (L + 2γ)†v = 0; a generalized eigenvector w with (L + 2γ)w = v would give ‖v‖² = ⟨v, (L + 2γ)w⟩ = 0, so no Jordan chain grows on it. If p − q is even and nonzero, every distance is at least 2, which rules out ⟨n_XY⟩ = 1. That leaves the diagonal blocks (p, p), where the distances are even; off E(N, G) they have no eigenvalue −2γ at all, hence no generalized eigenvector there either. In them P_p(γ) = det(B_pp(γ) + 2γ·I) is a polynomial in γ whose leading coefficient is Π (2 − 2·Hamming) over the block's coherences, nonzero because no distance equals 1. So P_p has finitely many roots, and E(N, G) is the set of positive real ones over all p. ∎

Of the Hamiltonian the proof uses only that it is Hermitian and conserves the excitation number, so the localization and the finiteness hold verbatim for XXZ and XY; off E the count is then that model's weight-1 commutant, and 2N is the isotropic one. The argument sorts the blocks by parity at every rung, and at the rung k = 1 both kinds close: in the blocks of |p − q| = 1 the smallest distance is 1, so ⟨n_XY⟩ = 1 forces pure weight there, the other odd blocks hold no distance 1 at all, and the blocks of even p − q never hold distance 1, so their leading coefficient cannot vanish. At a rung k ≥ 2 the second kind closes the same way and the first does not. The blocks of p − q ≡ k (mod 2) with |p − q| ≤ k ≤ min(p + q, 2N − p − q) hold cells at distance k, so the leading coefficient Π(2k − 2·Hamming) vanishes there and the argument fences nothing: whether such a block holds a real eigenvalue −2kγ at a given coupling is a question about the commutant of H, which the weight-k commutant bounds from below and where [DEGENERACY_PALINDROME](../../experiments/spectral/DEGENERACY_PALINDROME.md#a-lower-bound-at-every-k-and-the-chains-commutant-counts) records weight-mixing real modes on the chain's centre rung at even N, since distance k no longer forces pure weight. At N = 4 the block (2, 2) is answered for the XXZ chain, for its X^⊗N-odd half on any XXZ graph meeting one spectral condition, and for its X^⊗N-even half on any XXZ graph, in [The centre rung at N = 4](#the-centre-rung-at-n--4). The blocks of p − q ≢ k (mod 2) whose distances lie on both sides of k and never at it hold cells on both sides of ⟨n_XY⟩ = k, so their leading coefficient is nonzero and they reach the rung only at finitely many couplings E_k(N, G); the F1 palindrome gives E_{N−k} = E_k. On the Heisenberg chain at N = 3, 4 and k = 2, 3 the wrong-parity blocks hold no real eigenvalue at −2kγ at the ratio γ/J = 1.3, each root of their polynomial carries exactly one, and the self-mirror rung k = 2 at N = 4 has E₂ = {0.947023, 1.059767, √2} from the blocks (1, 2) and (2, 3) ([The One Square](../THE_ONE_SQUARE.md) §9, gate [`cube_moves_gate.py`](../../simulations/mirror/cube_moves_gate.py) M7). What is special to k = 1 is that in the blocks with cells on the rung the smallest distance is the rung itself, which forces pure weight; at k ≥ 2 such a block holds cells below the rung as well. The F1 palindrome carries the exceptions to the mirror rung: Π sends −2γ to −2γ(N − 1) and real eigenvalues to real ones, so d_real at k = N − 1 is exceeded at the same points.

The theorem says where the exceptions can be; it does not say that they exist. They do on every graph computed. In units of J (the Pauli convention above; the C# spin convention has J_s = 4J):

| N, graph | E(N, G) as γ/J | count at −2γ there (2N generically) |
|---|---|---|
| 2 | 2 | 6: the (1,1) pair λ² + 4γλ + 16J² meets its double root, algebraic 2 extra, geometric 1 |
| 3, chain | √((√17 − 1)/2) = 1.249621, √3 = 1.732051 | 8, one extra mode in (1,1) and one in (2,2) |
| 3, K₃ | √3 | 12 (generic 8) |
| 4, chain | 0.745022, 0.745439, 0.910180, 1.545936, 1.572303, 1.867978, 2.088800, 2.197368 | 9 or 10 |
| 4, ring | 1.378129, 2, 2.309401 | 9, 16, 9 |
| 4, star | 0.681250, 1.154701, 1.732051, 2.309401 | 12, 10, 10, 9 |
| 4, complete | 2.309401 = 4/√3 | 11 |
| 5, chain | 13 points from 0.549647 to 2.494351 (four from (1,1) and (4,4), the rest from (2,2) and (3,3)) | not counted |

The values are exact algebraic numbers, pinned by their minimal polynomials for N ≤ 4 (for the N = 5 chain the gate pins the count per block and the degree, 48, of the smallest point), and the N = 2, 3 multiplicities are exact ranks; the N = 4 counts are an eigensolver's, eigenvalues within 10⁻⁶ of −2γ, with the nullity of L + 2γ read beside them ([`f50_exceptional_couplings.py`](../../simulations/spectral/f50_exceptional_couplings.py), gates G1 to G6; the N = 5 chain, about twenty minutes, under `--n5`). The live witness [`ExceptionalCouplingWitness`](../../compute/RCPsiSquared.Diagnostics/Foundation/ExceptionalCouplingWitness.cs) reaches the same set for N ≤ 4 on a second road, the repo's own block builders and exact integer arithmetic: each P_p is recovered over ℤ[i] from dim + 1 Berkowitz determinants by integer interpolation, its positive roots are counted and isolated by Sturm's theorem, the pinned minimal polynomials are certified by exact division (q^m divides the root polynomial, q^(m+1) does not, and their positive roots exhaust the Sturm count), and at the rational points the multiplicities are exact over ℚ(i) by realification. Most points are semisimple crossings. At γ/J = 2, both for N = 2 and on the N = 4 ring, the extra modes are defective: their geometric multiplicity is half the algebraic (1 of 2 at N = 2 and 4 of 8 on the ring, both exact in the witness; the gate's ring reading is the nullity 12 against 16 eigenvalues). At a defective point the eigensolver window is a reading rather than a law, an EP splitting as √ε, which is why the witness reads those points exactly and its tests pin no window count there; at every point it reads the nullity of L + 2γ beside the count, taken at the rational itself where the point is one, and their equality is what makes the window a law (a semisimple eigenvalue moves by O(ε‖L‖) under the solver and by O(δ) from the 2^−41 reading); a count below the nullity, the signature of a defective point evaluated off its position, it refuses.

On the chain each block (p, p) carries exactly C(N, p) − 1 of the points (gate G3b, N = 2 to 4, N = 5 under `--n5`, and N = 6 in the gate of the next section: 5, 14, 19), one for each non-stationary mode of the block's classical hopping generator, the population dynamics strong dephasing leaves behind (at p = 1 the path Laplacian of the [Absorption Theorem](PROOF_ABSORPTION_THEOREM.md) §4.3). The next section proves the count as an upper bound on every connected graph, as an equality at p = 1 on the chain at every N, and reads each point as a population mode crossing the line once.

This pair's 2 × 2 is met in other settings of the repository, gathered in [The Double Root](../THE_DOUBLE_ROOT.md#one-2--2-in-many-settings).

## The count as a plane crossing

<!-- STAGE 0 SWEEP RECORD for this section (for us, not for the reader)

The sweep for this section went to the registry (F50, F3, D6 and F2b: the gap-threshold identification, which stood there on its two routes alone before this section, and the (1, 1) dispersion λ² + 8γλ + 4J²q² of the coherence horizon), to this proof and D06 and the Absorption Theorem §4.3 (the path Laplacian as the Zeno asymptote at p = 1), to [PROOF_DIFFUSION_RAYLEIGH_CLOSURE](PROOF_DIFFUSION_RAYLEIGH_CLOSURE.md) (the configuration-graph master equation at general p, for XY), to [PROOF_COHERENCE_HORIZON_SLOPE](PROOF_COHERENCE_HORIZON_SLOPE.md) and [PROOF_RING_HANDOVER_SLOPE](PROOF_RING_HANDOVER_SLOPE.md) (the same dispersion at p = 1 and p = 2 on the XY ring; neither cites F50 at p = 1), to [PROOF_FROZEN_BAND_SO4](PROOF_FROZEN_BAND_SO4.md) Proposition 5.2 and [PROOF_R90_FROZEN_DIVISOR](PROOF_R90_FROZEN_DIVISOR.md) Lemma 6 (the transpose parity and a complex-symmetric Schur complement one rung up, at −4γ̄, never read as a Krein form), to `experiments/` (THE_EXCEPTIONAL_COUPLINGS, PT_SYMMETRY_ANALYSIS, F89_BETA_EXOTIC_GENERICITY: Krein signatures under the chain reflection and the bipartite metric, not under the transpose; SLOW_MODE_R_PARITY: imaginary parts appear only once Re λ reaches −2γ, consistent with what follows), to the OpenArcs registry (the `zeros_connecting_structure` arc's Krein index on the (1, 2) block; no arc on the diagonal blocks), to the typed layer (`ExceptionalCouplingSetClaim` and its witness carry the count and the caveat; no claim on a Schur complement or a signature bound), to the glossary and CAUGHT_ERRORS (the gap threshold's entries; nothing on Schur or Krein) and to `fw` (`weight_coherence_block.py` builds the pencil; no population split). No store held the Schur complement onto the populations, the transpose as a Krein form on a diagonal block, or a bound of the shape ⟨Hamming⟩ ≥ 1 − κ. Checked for adjacency: the Zeno asymptote of D06 against the configuration-graph Laplacian of F123 (one object at p = 1 and at general p, never cited together; joined below); the coherence-horizon dispersion against F50's (1, 1) points (joined below, on the ring); the transpose parity of Proposition 5.2 against the Krein form here (one structure on two rungs); the open question of [The One Square](../THE_ONE_SQUARE.md) §9, whether each face mode crosses the plane once, against the C(N, p) − 1 count of the previous section (the same item in two places, both answered here).
-->

Throughout, J = 1, the Pauli book, γ > 0, and the height of a mode is k = −Re λ / 2γ, so that the line Re λ = −2γ is the plane k = 1 of [The One Square](../THE_ONE_SQUARE.md) §9, the populations |x⟩⟨x| stand on the face k = 0, and the Zeno end is γ → ∞. The two pictures invert each other on purpose: above the line, Re λ > −2γ, is below the plane, k < 1. In a diagonal block (p, p) write the cells as |x⟩⟨y| with x, y of popcount p and

    B(γ) = −i·A + γ·D,    A = H ⊗ I − I ⊗ Hᵀ,    D = −2·Hamming(x, y),

A real symmetric because H is real symmetric, D diagonal. Populations P (Hamming 0) and coherences Q (Hamming ≥ 2, even) split the block; A_PP = 0, since a hop takes a population to Hamming 2, and D_PP = 0.

**Lemma 1 (the transpose is a Krein form).** Let τ be the transpose, |x⟩⟨y| ↦ |y⟩⟨x|. Then τAτ = −A, τDτ = D, hence τB(γ)†τ = B(γ): B is self-adjoint for the indefinite form [u, v] = ⟨u, τv⟩. The form is positive on the τ-even cells (the populations and the symmetric pairs |x⟩⟨y| + |y⟩⟨x|) and negative on the τ-odd ones; on the Pauli basis τ is the sign (−1)^{n_Y}, the factor D of [the Π factorization](PROOF_PI_FACTORS_AS_R_TIMES_D.md). Two lines follow. If Bv = λv with λ ∉ ℝ then λ[v, v] = [Bv, v] = [v, Bv] = λ̄[v, v], so [v, v] = 0. If Bv = λv and Bw = λw + v with λ real, then [v, v] = [Bw − λw, v] = [w, Bv] − λ[w, v] = 0. So every complex mode and every eigenvector at which a Jordan chain starts is neutral. For a unit vector write κ(v) = [v, v] = ‖v_even‖² − ‖v_odd‖².

**Lemma 2 (the signature bounds the height).** The populations are τ-even, so v_odd lives on cells of Hamming ≥ 2 and ⟨Hamming⟩_v ≥ 2‖v_odd‖² = 1 − κ(v). For a unit eigenvector Re λ = ⟨v, γDv⟩ = −2γ⟨Hamming⟩_v (−iA is anti-Hermitian; this is the Absorption Theorem on the cell basis), so k ≥ 1 − κ.

**Theorem A (what lies above the line).** Every eigenvalue of L with Re λ > −2γ is real, semisimple, and belongs to a diagonal block, its eigenvectors all of positive signature; every complex eigenvalue and every defective one has Re λ ≤ −2γ, which in height reads k ≥ 1, on or above the plane. *Proof.* Off the diagonal blocks every cell has Hamming ≥ |p − q| ≥ 1, so Re λ ≤ −2γ there by the Absorption Theorem. In a diagonal block an eigenvector of height k < 1 has κ ≥ 1 − k > 0 by Lemma 2, so its eigenvalue is real (a complex one would be neutral) and carries no Jordan chain (the eigenvector starting one would be neutral); the same holds for every eigenvector of that eigenvalue. ∎ So when the spectral gap lies below 2γ it is set by a real, overdamped population-coherence mode of a diagonal block and never by a complex pair, and every exceptional point of L sits on or below the line (gate R5: the complex modes' smallest heights, found by a local minimisation over the coupling, are 1.0996, 1.1876, 1.2731 on the chain at N = 3, 4, 5, and exactly 1 on the N = 4 ring, where the K = ±π/2 pair runs along the plane beyond its exceptional point at γ/J = 2). The theorem uses that H is real. A Dzyaloshinskii-Moriya term XY − YX (Hermitian, imaginary) breaks τB†τ = B in this basis; on the chain it is a gauge, a rotation about Z that commutes with the dephasing, and the complex modes keep k ≥ 1, while on the N = 5 ring it is a flux and a complex mode drops to k = 0.009 (gate R1 and R5, the two DM rows).

**Lemma 3 (the Schur complement onto the populations).** With Δ = 2·Hamming − 2 ≥ 2 on Q,

    B + 2γ = [[ 2γ·I,  −iA_PQ ], [ −iA_QP,  −γΔ − iA_QQ ]],

and B_QQ + 2γ is invertible at every γ > 0, its Hermitian part being −γΔ. So det(B + 2γ) = det(B_QQ + 2γ)·det S(γ) with the Schur complement S = 2γ − A_PQ(γΔ + iA_QQ)⁻¹A_QP. Since τ fixes P and anticommutes with A, A_QP sends the populations into the τ-odd coherences Q₋ and A_PQ reads only from them; splitting Q = Q₊ ⊕ Q₋, Δ is block diagonal and A_QQ block off-diagonal, so the Q₋ corner of (γΔ + iA_QQ)⁻¹ is the real symmetric positive definite matrix (γΔ₋ + γ⁻¹A₋₊Δ₊⁻¹A₊₋)⁻¹. Hence

    S(γ) = 2γ·(I − R(γ)),    R(γ) = ½·A_PQ (γ²Δ₋ + A₋₊Δ₊⁻¹A₊₋)⁻¹ A_QP,

R real symmetric positive semidefinite with ker R = ker A_QP, the functions on the populations constant on each component of the exclusion graph (the graph on the popcount-p configurations whose edges are the bonds that move one excitation), so rank R = C(N, p) − c_p with c_p the number of components, c_p = 1 on a connected graph. For γ₁ < γ₂ the difference R(γ₁) − R(γ₂) = ½A_PQ[T(γ₁)⁻¹ − T(γ₂)⁻¹]A_QP with T(γ₂) − T(γ₁) = (γ₂² − γ₁²)Δ₋ > 0 is positive semidefinite with the same kernel: R decreases strictly in γ on the range of A_QP, R'(γ) = −γ·A_PQT⁻¹Δ₋T⁻¹A_QP, R → 0 as γ → ∞ like γ⁻², and R(0⁺) exists as a limit in [0, ∞] along each branch. (Gate R2, R3: exact over ℚ at N = 3, 4, every block up to the X^N mirror, with S computed directly and through the closed form and compared entry by entry; the control with one negated cell of Δ breaks the monotonicity.)

**Theorem B (the Schur bound).** For a real number-conserving H on any graph, XXZ included, E_p is the set of γ at which 1 is an eigenvalue of R(γ). Along the real-analytic branches r_j(γ) of the symmetric family R, each nonzero branch is strictly decreasing and meets 1 at most once, transversally, since ⟨v_j, R'v_j⟩ < 0 wherever A_QPv_j ≠ 0; and det S = Π_j 2γ(1 − r_j(γ)), so the multiplicity of a point of E_p as a root of P_p is the number of branches at 1 there. Counted with that multiplicity,

    #E_p = #{ j : r_j(0⁺) > 1 } ≤ rank R = C(N, p) − c_p,

with equality exactly when every nonzero branch exceeds 1 at the Hamiltonian end γ → 0⁺. ∎ On a connected graph the bound is C(N, p) − 1, the count the chain attains; the ring, the star (under Heisenberg coupling) and K₄ at N = 4 fall short of it exactly where a branch ends at r_j(0⁺) ≤ 1 (on the N = 4 ring the (1, 1) block has two branches meeting the plane together at γ/J = 2, an exceptional point on the plane as Theorem A allows, and the momentum-π branch rising to the plane only in the limit, gate R7).

**Theorem C (the Krein count).** Let n(γ) be the number of eigenvalues of B(γ) with Re λ > −2γ, with multiplicity; by Theorem A they are real, semisimple, of positive type. At the Zeno end n(∞) = C(N, p): B/γ → D, the populations at height 0 and every coherence at height ≥ 2. At the Hamiltonian end n(0⁺) = c_p + m_p, the c_p stationary modes (ker B = ker A_QP for γ > 0) and the m_p non-stationary modes whose height is below 1 for every small γ. An eigenvalue leaves or enters the open half-plane only through the line, where it is a real eigenvalue −2γ₀ of a diagonal block, or a complex pair closing onto the line as an exceptional point of Theorem A; either way γ₀ ∈ E_p, so n changes only on E_p. At γ₀ the change of n is at most the order ν(γ₀) of the root of P_p: the eigenvalue branches through −2γ₀ fall into Puiseux cycles, a cycle of length m with leading exponent s/m contributes s to the order of det(B + 2γ) and, being an irreducible real germ, holds at most two real half-branches in total, so its contribution to the change of n is in absolute value at most 2 ≤ s when s ≥ 2, and when s = 1 at most one, since then the two real half-branches carry opposite signs (on one side of γ₀ for even m, on opposite sides for odd m); an analytic branch (m = 1) changes side only with odd order. Summing,

    C(N, p) − c_p − m_p = n(∞) − n(0⁺) ≤ Σ_{γ₀ ∈ E_p} ν(γ₀) = #E_p ≤ C(N, p) − c_p,

so #E_p lies between C(N, p) − c_p − m_p and C(N, p) − c_p, on a connected graph between C(N, p) − 1 − m_p and C(N, p) − 1 (gate R4: the crossings number C(N, p) − 1 in every block of the chain at N = 3 to 6, and bisected they are E to six decimals at N = 3, 4). ∎ The next theorem turns the first inequality into an equality.

**Theorem D (the inertia identity).** For every γ > 0 outside E_p,

    n(γ) = #{ j : r_j(γ) < 1 },

the c_p zero branches included. *Proof.* Write T = B + 2γ. By Lemma 1 τT is Hermitian, and τ fixes every population, so in the splitting P ⊕ Q the matrix τT has the corner T_PP, the off-diagonal parts T_PQ and τ_Q T_QP, and the corner τ_Q T_QQ. Haynsworth's additivity of inertia for a Hermitian matrix with a nonsingular corner gives In(τT) = In(τ_Q T_QQ) + In(T_PP − T_PQ (τ_Q T_QQ)⁻¹ τ_Q T_QP), and the second matrix is T_PP − T_PQ T_QQ⁻¹ T_QP = S of Lemma 3. The corner τ_Q T_QQ is nonsingular at every γ > 0, since T_QQ is (its Hermitian part is −γΔ, so every eigenvalue of the Hermitian matrix τ_Q T_QQ has modulus at least 2γ), hence its inertia is constant in γ and equals its value at the Zeno end, where τ_Q T_QQ/γ → τ_Q(2 − 2·Hamming) with 2 − 2·Hamming ≤ −2 on every coherence: it has exactly κ₋ := dim Q₋ positive squares, the number of τ-odd coherences, which is the number of negative squares of τ on the whole block. So #pos(τT) = κ₋ + #pos(S) = κ₋ + #{j : r_j(γ) < 1}, S being nonsingular off E_p. On the other side count the squares of τT and of τ on the root subspaces of T, which are mutually τ-orthogonal except for the pairing of a root subspace with that of the conjugate eigenvalue. On the root subspace of a real eigenvalue μ ≠ 0 carrying one Jordan block of size k with sign ε in the canonical form of a τ-selfadjoint matrix, τ is congruent to ε·Z_k and τT to ε·sign(μ)·Z_k, Z_k the matrix with ones on the antidiagonal (deform the nilpotent part to zero; the matrix Z_k(μ·I + t·N) stays Hermitian and nonsingular for 0 ≤ t ≤ 1), so #pos(τT) − #neg(τ) on that subspace is 0 when k is even and, when k is odd, +1 if μ > 0 with ε = +, −1 if μ > 0 with ε = −, and 0 if μ < 0. On the sum of the root subspaces of a conjugate pair λ, λ̄ each root subspace is isotropic for both forms, so both have as many positive as negative squares. Summing over the blocks, #pos(τT) − κ₋ = Σ ε over the Jordan blocks of odd size at the real eigenvalues μ > 0. By Theorem A every eigenvalue of T with Re > 0 is real and semisimple with ε = + on each of its blocks (its eigenvectors have κ > 0), and none is complex, so the sum is n(γ). Hence n(γ) = #pos(τT) − κ₋ = #{j : r_j(γ) < 1}. ∎ (Gate [`f50_inertia_identity.py`](../../simulations/spectral/f50_inertia_identity.py), rows I1 to I5, about one minute: τT − (τT)† = 0 exactly at every grid point of every block; the inertia of τ_Q T_QQ constant and equal to dim Q₋, every eigenvalue of modulus at least 2; Haynsworth's count and the identity at every grid point of every block of the chain at N = 3, 4, 5, of the N = 4 ring, star and K₄ and of the N = 5 ring, the blocks with m_p > 0 included; and the N = 5 ring with a Dzyaloshinskii-Moriya flux, where Theorem A fails, breaks the identity on a fine grid, the control.)

**Corollary D.1 (Theorem C is an equality, and its converse).** #E_p = C(N, p) − c_p − m_p, with m_p = #{nonzero branches with r_j(0⁺) ≤ 1}; in particular #E_p = C(N, p) − c_p if and only if m_p = 0, if and only if every nonzero Schur branch exceeds 1 at the Hamiltonian end. *Proof.* The branches decrease strictly, so r_j(γ) < 1 for every small γ exactly when r_j(0⁺) ≤ 1; by Theorem D n(0⁺) = #{j : r_j(0⁺) ≤ 1}, and Theorem B counts #E_p = #{j : r_j(0⁺) > 1}. ∎ A branch with r_j(0⁺) = 1 is a mode inside the half-plane at every γ > 0 whose height rises to 1 only in the limit, with offset of order (γ/J)² (the height of a self-paired analytic branch is even in γ, since the complex conjugate of B(γ) is −B(−γ); gate I5 reads the ratio 4): the N = 4 ring's K = π mode of gate R7, three such on K₄'s (1, 1) block, which has no point of E at all, one on the star's (1, 1) block, and two on the ring's (2, 2) block beside its mode of limiting height 0.845; so the debts (m₁, m₂, m₃) of the Heisenberg graphs are (1, 3, 1) on the N = 4 ring, (1, 0, 1) on the star and (3, 2, 3) on K₄ (without the ZZ term the ring and K₄ keep theirs and the star's are zero, gate I6), and in every block #E_p + m_p = C(N, p) − 1 with #E_p counted with multiplicity (the ring's (1, 1) block holds the one point γ/J = 2 twice) (gate I5, the debt read at J/γ = 100, 200 and 400, constant, the limit-1 offsets falling by the ratio 4). First-order perturbation sees only the limiting heights strictly below 1, which is why the compression W_p below reads m_p = 0 as "no height below 1", with a height exactly on the plane left undecided.

**Corollary D.2 (no mode returns below the plane, on every graph).** n(γ) = #{j : r_j(γ) < 1} is non-decreasing in γ. As γ falls from the Zeno end, a point γ₀ ∈ E_p of order ν removes exactly ν eigenvalues, with multiplicity, from the open half-plane and admits none: Theorem C's book-keeping bounds each Puiseux cycle's contribution Δ_c to the change of n in absolute value by its order s_c, with Σ_c s_c = ν, and Theorem D says Σ_c Δ_c = ν, so Δ_c = s_c ≥ 0 for every cycle, no cycle moves a mode inward or holds both an inward and an outward half-branch, and every cycle at a point of E_p has s_c ≤ 2. A mode below the plane has positive signature, cannot leave the real axis, and its only way out is up through a point of E_p, for good. What the branch-resolved walk of the (2, 2) block at N = 5 shows, one mode descending slowly far above the plane, is a mode above the plane, where no theorem here speaks about monotonicity in the height; the monotone objects are the Schur eigencurves and the count below the plane.

**Corollary D.3 (the regime is decided by the count).** The 2γ regime of D06 exists if and only if m_p = 0 for every p, which is #E_p = C(N, p) − c_p in every block, a count the exact arithmetic of [`ExceptionalCouplingWitness`](../../compute/RCPsiSquared.Diagnostics/Foundation/ExceptionalCouplingWitness.cs) reads without an eigensolver (the node "the Krein debt, exactly" at `inspect --root exceptional`, the eigensolver's count of modes inside the half-plane at J/γ = 30 and 60 beside it as the second route, the two meeting in every block of the chain, ring, star and complete graph at N ≤ 4).

<!-- STAGE 0 SWEEP RECORD for this section (for us, not for the reader)

The sweep for Theorem D went to this proof (Theorem C's book-keeping, which gives the identity when m_p = 0), to [PROOF_R90_FROZEN_DIVISOR](PROOF_R90_FROZEN_DIVISOR.md) Lemma 6 and [PROOF_FROZEN_BAND_SO4](PROOF_FROZEN_BAND_SO4.md) Proposition 5.2 (a complex-symmetric Schur complement one rung up, no inertia read), to `experiments/spectral/F89_BETA_EXOTIC_GENERICITY.md` (the one place the word inertia occurs, a mixed inertia of a Krein product on the F89 locus, a different form), to the registry, the OpenArcs registry, the glossary, CAUGHT_ERRORS, `fw` and the typed layer (nothing on Haynsworth, on the inertia of a Liouvillian block, or on the Krein debt). Checked for adjacency: the Krein count of Theorem C and the Schur count of Theorem B are two bounds on one number, and Theorem D is the identity between them; the K = π branch of gate R7 and K₄'s (1, 1) block, which holds no point of E, are one object, a branch ending at 1, which is a debt.
-->

**The count at p = 1, every N.** In the (1, 1) block of the chain, as γ → 0⁺ the modes with λ → 0 are the first-order perturbations of ad_H's kernel, which is spanned by |E_a⟩⟨E_a| for the N single-excitation eigenvectors E_a (the spectrum is simple), and their heights are 2(1 − μ_j) with μ_j the eigenvalues of the overlap matrix W_ab = Σ_x E_a(x)²E_b(x)²; every other mode has Im λ → E_a − E_b ≠ 0 and so, by Theorem A, height ≥ 1. The chain's single-excitation Hamiltonian is 2·Adj + 2(e₁e₁ᵀ + e_Ne_Nᵀ) + (N − 5)·I = (N − 1)·I − 2·L_path, the ZZ term giving the two end sites a potential of +2 against the interior, so its eigenvectors are the cosine modes of the Neumann path Laplacian, the very modes of the classical hopping generator of the Absorption Theorem §4.3: E₀ = N^{−1/2}, E_m(x) = √(2/N)·cos(πm(x − ½)/N), 1 ≤ m ≤ N − 1. The sums Σ_x cos(2πm(x − ½)/N) vanish for 1 ≤ m ≤ N − 1 and equal −N at m = N, so

    W = 𝟙/N + (I′ − F′)/(2N),

𝟙 the all-ones matrix, I′ the identity and F′ the reflection m ↦ N − m on the modes m ≥ 1, and the spectrum of W is 1 once, 1/N on the ⌊(N − 1)/2⌋ F′-odd vectors and 0 on the rest. The heights at the Hamiltonian end are therefore 0, 2(N − 1)/N and 2, all above the plane except the stationary one for every N ≥ 2: m₁ = 0, and with Theorems B and C

    #E₁(N, chain) = N − 1    for every N ≥ 2.

(Gate R6: the spectrum of W to N = 60 against eps, the limiting heights at J/γ = 100 and 200 with the deviation falling as (γ/J)². For the XY chain the sine modes give W = (𝟙 + (I + F)/2)/(N + 1), spectrum 1, 1/(N + 1), 0, heights 2N/(N + 1) and 2, and the same conclusion.) W is not new here: with B_xa = E_a(x)² it is the mode-indexed Gram matrix BᵀB, the G of [F143](../ANALYTICAL_FORMULAS.md#f143), and the spectrum 1, 1/M on ⌈N/2⌉ − 1 vectors, 0 on ⌊N/2⌋ is the one [PROOF_R90_FROZEN_DIVISOR](PROOF_R90_FROZEN_DIVISOR.md) Lemma 5 derives for the site-indexed B Bᵀ with M = N for Heisenberg and N + 1 for XY (on XY the two matrices coincide, B being symmetric; on Heisenberg only the spectrum carries over, as that lemma cautions), read there for the frozen corner at −4γ̄ and here for the heights at the Hamiltonian end. Its kernel is the ⌊N/2⌋ vectors at height 2: a vector Σ_a c_a |E_a⟩⟨E_a| with Bc = 0 has zero diagonal, so it is a pure weight-2 element of H's commutant, the weight-2 corner commutant of [WEIGHT2_KERNEL](../../experiments/spectral/WEIGHT2_KERNEL.md) and the (1, 1) modes [F140](../ANALYTICAL_FORMULAS.md#f140) freezes at −4γ at every coupling. For p ≥ 2 the upper bound is proved and the lower bound rests on m_p = 0, which is a statement about the same object at every filling. When the p-excitation spectrum is simple (it is, in every block of the chain to N = 12), ker ad_H inside block (p, p) is the span of the eigenstate populations |E_a⟩⟨E_a|, and since two popcount-p configurations x, y have Hamming(x, y) = 2(p − |x ∧ y|), the Hamming operator compressed onto that kernel is

    K = 2p·I − 2·W_p,    W_p = Σ_l n_l ∘ n_l,    (n_l)_ab = ⟨E_a| n_l |E_b⟩,

∘ the entry-wise product and n_l the occupation of site l in the sector eigenbasis; at p = 1 this is W above, and at every p it is the ω = 0 block of the first-order dephasing matrix of [F87's windowed converse](../../experiments/mirror/F87_WINDOWED_CONVERSE_PER_BLOCK.md) restricted to the populations, M₀ = 4W_p − 4p·I exactly (Z_l = 1 − 2n_l; gate row H6), whose Perron mode (0 of M₀, +N of that document's Z₀ = M₀ + N·I) is the stationary one; and the dissipator compressed onto an eigenspace Ω of ad_H, D_Ω = −2γ̄·P_Ω N_XY P_Ω, is the object of [F154](../ANALYTICAL_FORMULAS.md#f154) (`CompressedDensityLocusClaim`), which reads Π_Ω₀ D Π_Ω₀ = −4γ̄(I − WᵀW) at p = 1 and holds the form at every filling at uniform rates, its spectrum there never read: K is −D_Ω₀/(2γ) on block (p, p). The limiting heights are 2(p − μ) over the eigenvalues μ of W_p. W_p is entry-wise non-negative and positive semidefinite (each n_l is a projector in the sector, so its entry-wise square is positive semidefinite by the Schur product theorem) with every row sum p (Σ_b (n_l)²_ab = (n_l)_aa and Σ_l (n_l)_aa = p), so μ₁ = p is the stationary mode at height 0, every height is at most 2p, with 2p attained exactly when W_p is singular, which it is in every block with p ≤ N/2 at every N with a simple sector spectrum (the orbit sum T_{2p} of the spin-structure paragraph below; a kernel vector Σ c_a|E_a⟩⟨E_a| of W_p is a commutant element of pure Hamming 2p, an exact eigenmode at −4pγ at every coupling), and m_p = 0 if the second eigenvalue μ₂ lies below p − ½ (at μ₂ = p − ½ a limiting height sits on the plane and first order does not decide). On the chain it does in every block through N = 16: the smallest non-stationary height is 1.1835 = 2(1 − 1/√6) at N = 4, p = 2 (μ₂ = 1 + 1/√6 there), it rises with N at every filling (1.2332, 1.2581, 1.2731, 1.2830, 1.2901, 1.2955 at half filling for N = 6, 8, 10, 12, 14, 16) and no height sits on the plane, so with Theorems B and D the count is C(N, p) − 1 in every block of the chain through N = 16, as a float reading of m_p (gate [`f50_hamiltonian_end_heights.py`](../../simulations/spectral/f50_hamiltonian_end_heights.py), rows H1 to H8, about two minutes, `--n16` adding N = 13 to 16 in a quarter of an hour, must print "ALL GATES PASS": the closed form against the direct compression to rounding at N ≤ 6, the compressed heights against the full block at J/γ = 200 and 400 with the deviation falling as (γ/J)² on every block of N = 4, 5, and the XY sine-mode heights as control; the N = 4 ring at p = 1, whose levels are degenerate, needs the full kernel and shows the height exactly 1 of the K = π mode). That μ₂ < p − ½ at every N is not proved for the Heisenberg chain; the measured heights move away from the plane with N, and the gap of the doubly stochastic W_p/p that it asks for is 1/(2p). By Corollary D.1 the open statement has three faces that stand or fall together once the sector spectrum is simple and no limiting height sits exactly on the plane: μ₂(W_p) < p − ½, every nonzero Schur branch r_j(0⁺) > 1, and #E_p = C(N, p) − 1. In Laplacian form, for X = Σ_a c_a|E_a⟩⟨E_a| the height is h(X) = Σ_l ‖[n_l, X]‖²/‖X‖² = Σ_{a≠b} W_ab (c_a − c_b)²/‖c‖², so m_p = 0 asks the graph on the eigenstates weighted by W_ab = Σ_l |⟨E_a|n_l|E_b⟩|², the golden-rule transition rates of the dephasing, for algebraic connectivity above ½: every relaxation rate 4γ(p − μ_j) of the Pauli master equation on the populations (transition rates 4γW_ab, since |⟨E_a|Z_l|E_b⟩|² = 4|⟨E_a|n_l|E_b⟩|²) exceeds the decay 2γ of a single coherence. A sufficient condition one step stronger holds from N = 5 on: every off-diagonal cell of the block has Hamming ≥ 2, so h(X) ≥ 2(1 − ‖diag X‖²/‖X‖²) with the diagonal taken in the configuration basis, and ‖diag X‖²/‖X‖² ≤ σ₂(G)² for G_xa = E_a(x)², the doubly stochastic matrix of the eigenstates' weights (𝟙 is its top singular pair); σ₂(G)² is 1/N at p = 1, where W = GᵀG and the bound 2(1 − 1/N) is the height itself, exactly ½ at N = 4, p = 2, where the bound gives only h ≥ 1 and does not decide, and between 0.335 and 0.396 at p ≥ 2 for N = 5 to 16 (gate row H4, `--n16` for N ≥ 13): a traceless function of H_p carries less than half its weight on the configuration diagonal, read, not proved. For the uniform XY chain it is proved, by results that never cited F50: the compression of the disagreement count 𝒦 = Hamming/2 onto V₀ = ker ad_H is what [PROOF_FROZEN_BAND_SO4](PROOF_FROZEN_BAND_SO4.md) computes (its V₀ holds the degenerate free-fermion coherences too, the kernel Theorem C needs; the η ladder commutes with 𝒦 and with the turning ad_H by its Lemmas 2.1 and 2.2, so it commutes with the projector onto V₀ and Corollary 4.2 holds on V₀). Corollary 4.2 (F141) says the spectrum on rung p is the union of the lowest-weight spectra at ℓ ≤ min(p, N − p); Lemma 6.1 with Theorem 6.2 (F143) gives the ℓ = 1 rung exactly, 𝒦 ∈ {N/(N + 1), 1}, the heights 2N/(N + 1) and 2 of the sine modes (the first on ⌈N/2⌉ − 1 vectors, none at N = 2); Corollary 7.3 (F144) bounds every rung ℓ ≥ 2 from below by ℓ(N − ℓ)/(N + 1) ≥ 2(N − 2)/(N + 1) ≥ N/(N + 1) for N ≥ 4, and ℓ ≥ 2 needs N ≥ 4. So on every rung p the smallest non-stationary limiting height is 2N/(N + 1) > 1 for N ≥ 3 (2 at N = 2) and m_p = 0 at every p and every N (gate row H7 takes the full kernel and reads exactly that minimum in every block from N = 4 to 8). By Corollary D.1, #E_p(N, uniform XY chain) = C(N, p) − 1 for every p and every N. The sweep for this paragraph went to the registry (F141, F143, F144, F154 and F87 hold the objects above under their own names, none citing F50), to `docs/proofs/` (PROOF_R90_FROZEN_DIVISOR Lemma 5 and PROOF_N11_COMPRESSED_DENSITY hold the Gram at p = 1, PROOF_F103_F87_Z2_CUBED_REFINEMENT §7.5 the ω = 0 block and its Perron mode, PROOF_FROZEN_BAND_SO4 the XY compression; nothing on the Heisenberg chain at p ≥ 2), to `experiments/` (F87_WINDOWED_CONVERSE_PER_BLOCK the first-order block, ETA_CEILING_REDUCTION the per-rung floor, DEGENERACY_PALINDROME and WEIGHT2_KERNEL the commutant counts; no spectrum of W_p), to the OpenArcs registry (nothing on the Hamiltonian end), to the typed layer (`SeedRungGramClaim` carries F143, `CompressedDensityLocusClaim` carries F154's compression with its p = 1 spectrum, `FrozenDivisorClaim` carries F140; no claim or witness reads the spectrum at p ≥ 2), to `fw` (nothing), to the glossary (nothing) and to CAUGHT_ERRORS (its F143 entry's caution that only the count and the 1/M gap, not the chirality reading, carry to Heisenberg). Checked for adjacency: F154's compression and F87's ω = 0 block are one matrix on the populations, and neither cited the other or F50; F144's floor decides Theorem C's debt on the XY chain and had not been read against it.

**Where the open statement sits: the isotropy floor, and the sector's price.** In the full space the bound is a theorem. An operator A that commutes with the global SU(2), which every function of H and S² of a Heisenberg Hamiltonian on any graph is, has the same height under X-, Y- and Z-dephasing, h_X(A) = h_Y(A) = h_Z(A) with h_α(A) = Σ_l ‖[σ^α_l, A]‖²/(4‖A‖²), since the global rotation carrying Z to X fixes A; and for every operator the three forms sum to 2⟨w⟩_A with w the Pauli weight, because at a site carrying a non-identity letter two of the three Paulis anticommute with it, each contributing 4/4, and distinct strings stay distinct, so no cross term survives. So h_Z(A) = ⅔⟨w⟩_A exactly. Local rotations keep the weight grading, so each weight component of an invariant A is itself invariant, and a weight-1 invariant Σ_l a_l·σ⃗_l needs every vector a_l fixed by SO(3), hence zero; with the weight-0 part removed by tracelessness, ⟨w⟩_A ≥ 2 and h_Z(A) ≥ 4/3, with equality exactly when A is purely weight 2. On the chain the weight-2 invariants among the functions of (H, S²) are H − ⟨H⟩ and S² − ⟨S²⟩, and the Hamming count compressed to the invariant commutant has spectrum 0, 4/3, 4/3, then larger from N = 4, at N = 3 to 7 (on the complete graph H = 2S² − 3N/2 and the floor is attained once). Gate [`f50_isotropy_and_energy_mode.py`](../../simulations/spectral/f50_isotropy_and_energy_mode.py), row E1 exact in rationals on integer invariants (H, S², H², H·S², H³ at N = 3 to 6, compared with ==) with a traceless function of (H, S_z) as the control that breaks h_X = h_Z, row E2 the spectrum. The open statement is therefore the price of the sector: X = f(H_p) is f(H)·P_p in the full space, and P_p, a symmetric function of the Z_l, is not invariant. Right multiplication by the diagonal P_p restricts f(H) to its (p, p) block, keeping every cell's Hamming distance and only reweighting the Hamming shells, so the sector's diagonal share can move either way: for H itself it falls (⅓ in the full space, 2/7 in block (3, 3) at N = 6) and the height rises from 4/3 to 10/7, while the sector's minimizers, which are not projections of weight-2 invariants, carry a diagonal share above ⅓ (at N = 4, p = 2 at least 1/√6 = 0.408, from the height 2(1 − 1/√6) and Hamming ≥ 2 off the diagonal; the minimizer's share is 0.4125). The energy mode shows the price in closed form: for X = H_p − ⟨H_p⟩ the height is the Rayleigh quotient 2‖H_XY‖²_p/(‖H_XY‖²_p + ‖H_ZZ − ⟨H_ZZ⟩‖²_p), with ‖H_XY‖²_p = 8(N − 1)·C(N − 2, p − 1) in the Pauli book, and it equals 4N(N − 1)/(3N² − 4N − (N − 2p)²) at every p (== in rationals for N = 3 to 12 and every p, row E3, read, not derived): at half filling 3/2, 40/27, 10/7, 84/59, 7/5, 144/103, 18/13, 220/159, 11/8 for N = 4 to 12, at fixed filling x = p/N the limit 4/(3 − (1 − 2x)²), which is the isotropy floor 4/3 exactly at half filling, where the sector's ZZ share approaches the full space's third. Being a Ritz value it bounds the minimum from above, not below: at half filling the minimizer overlaps the energy mode by 0.79 at N = 4, rising to 0.94 at N = 12, and the gap between the two heights times N lies between 1.07 and 1.27, drifting down within each parity (row E4), so the smallest height is read as approaching 4/3 from below with the energy mode as its limit, a reading. The same matrix was already standing on the anisotropy axis: the golden-rule rate matrix R of [XXZ_AXIS_BANDEDGE_TO_LEBENSADER](../../experiments/spectral/XXZ_AXIS_BANDEDGE_TO_LEBENSADER.md) (`xxz_delta_star_descent.py`), gain Σ_k |⟨E_a|Z_k|E_b⟩|² and loss −4Σ_k Var_a(n_k), is 4W_p − 4p·I entry for entry (row E5), so its handover condition gap(R) = 2 is μ₂ = p − ½ moved along Δ, and its verdict Δ*(N) → 1, a fit the experiment labels consistent with exactly 1, would say that at every fixed Δ > 1 the debt m_p becomes positive once N is large enough. That verdict and the heights rising with N at Δ = 1 do not contradict each other; what the sweep near Δ = 1 shows (row E5, the two lowest heights and the lowest mode's overlap with the energy mode, N = 6 to 12) is one continuous lowest branch that bends: from N = 8 on its height first rises with Δ (1.2830 at N = 12 to 1.2898 at Δ = 1.05, at N = 6 it falls by 0.001) and then falls, while the second height descends toward it; on the grid Δ = 1.00 to 1.32 in steps of 0.02 the gap between the two does not close but shrinks with N, its minimum 0.283, 0.244, 0.214, 0.195 at N = 6, 8, 10, 12, an avoided crossing read to N = 12 with a closing trend, and the lowest mode's overlap with the energy mode rises to 0.99 and then swaps across it within about 0.06 in Δ (0.99 to 0.64 between Δ = 1.12 and 1.16 at N = 12), the second mode taking the energy character over; the fall with N shows from Δ = 1.2 on in the table (0.9171 at Δ = 1.2, N = 12) and at Δ = 1.05 the height still rises with N to N = 12. So the two limits are read as not commuting, and the open statement is the one at Δ = 1. What a proof would have to supply is a bound on the pure-Z content of f(H)·P_p: with Hamming ≥ 2 off the configuration diagonal, ‖diag_Z X‖² < ½‖X‖² suffices, and isotropy gives at most ⅓ for the invariant f(H) itself (three equal, disjoint shares; exactly ⅓ for H − ⟨H⟩, 0.185 for the traceless H² at N = 6), so the question is how the sector's reweighting can push a function of H past ½; we do not know. The sweep for this paragraph went to the registry ([F49](../ANALYTICAL_FORMULAS.md#f49-cross-term-formula-tier-1-proven)'s bond decomposition holds the 2/3 XY, 1/3 ZZ split of the Heisenberg bond, its ZZ third typed as `F49NonUniformCrossTermClaim.GHeisenbergFraction` = 4·(1/3); [F33](../ANALYTICAL_FORMULAS.md#f33-the-n3-rate-ladder-tier-1-for-the-pure-weight-rungs-the-two-fractional-rates-are-a-jgamma---infinity-limit) holds ⟨n_XY⟩ → 4/3 at N = 3, the p = 1 height 2(N − 1)/N there, which coincides in number with the isotropy floor and is not H's mode (H − ⟨H⟩ is not an eigenmode of the compressed dissipator at N = 3, and in block p = 1 its height is 12/7); the handover-Δ paragraph holds R), to `docs/proofs/` (PROOF_F49_NONUNIFORM_GAMMA_EXTENSION Step 5 carries the 2/3 split as a cross-term coefficient; [PROOF_ABSORPTION_THEOREM](PROOF_ABSORPTION_THEOREM.md)'s energy paragraph says dephasing does not conserve energy on the Heisenberg chain and gives no rate: h(H) above is the initial rate of excess energy for ρ ∝ I + εH in units of 2γ, a Rayleigh quotient and not an eigenrate, since D(H) = −4γ·H_XY), to `experiments/` (XXZ_AXIS_BANDEDGE_TO_LEBENSADER, the adjacency above, and its ring sibling `ring_xxz_delta_star_descent.py`, the same R on the ring, not read against this paragraph; CHAIN_GAP_SECTOR_DIAGNOSTIC the half-filling slow mode; nothing else, no null result on the relaxation of a function of H), to the OpenArcs registry (`xxz_axis_handover`, the same R, its remaining item a Bethe-ansatz derivation of the limit), to the typed layer (`ExceptionalCouplingSetClaim` names the statement open; `HandoverFloorClaim`'s node on the Δ axis carries gap(R) = 2 with R = 4W_p − 4p·I; no claim or witness computes the relaxation rate of a function of H), to `fw`, the glossary and CAUGHT_ERRORS (nothing). Checked for adjacency: the Δ-handover arc, that node and this statement are one matrix and one threshold and had not cited each other; F33's 4/3 and the floor 4/3 are two objects that share a number.

**The sector's spin structure: one reduced matrix per N, and the half of W_p that is exact.** Every eigenstate of the SU(2)-invariant chain carries a total spin S beside its energy (the sector spectrum is simple in every block of N = 4 to 12, so the labels are sharp), and the populations of block (p, p) sort into spin shells, the sector's eigenstates of one S. Off the diagonal only the Z_l half of n_l contributes, and Z_l is the q = 0 component of a vector operator, so for a ≠ b W_ab = ¼·|⟨S_b m; 1 0 | S_a m⟩|²·Σ_l |⟨a‖σ⃗_l‖b⟩|² at weight m = p − N/2: the Clebsch-Gordan factor carries the whole dependence on the sector and the reduced elements none of it, a multiplet of spin S standing in every sector with |m| ≤ S with the same reduced elements. So the family {W_p : 1 ≤ p ≤ N/2} is one reduced matrix dressed per sector, by m²/(S(S+1)) within a shell, by ((S+1)² − m²)/((S+1)(2S+1)) and (S² − m²)/(S(2S+1)) between neighbouring shells, S the ket's spin with the (2S + 1) ratio between the two directions absorbed into the reduced element, and vanishes at |S_a − S_b| ≥ 2 (row G0 reads the zeros at rounding; row G2 the dressing, W_ab(p)·CG²(p′) = W_ab(p′)·CG²(p) over every pair of sectors and every cell, held against the eigenvectors' first-order rounding eps·‖H‖·Σ 1/gap over the four levels, a bound that is tight through Σ 1/gap of order 10⁴ and loose by more than two orders beyond, the ratio at most 0.052 from N = 4 to 12); the diagonal follows from the row sums, W_aa = p − Σ_{b ≠ a} W_ab, so the reduced matrix is the whole of W_p. The selection rules are the triangle zero and the half-filling zero of [THE_TWO_SPIN_ZEROS](../../experiments/spectral/THE_TWO_SPIN_ZEROS.md), found there on the legs of the compressed site density and never read against W_p, whose entries are those legs squared and summed over the sites. The shell sums are the exact half. The spin-S projector of the sector, P_S·P_p = Σ_{a in shell S} |E_a⟩⟨E_a|, is the intertwiner M_S of [PROOF_UNIFORM_LAW](PROOF_UNIFORM_LAW.md) Lemma A1, and that lemma says span{M_S} = span{T_s}, T_s its orbit sum over the cells of Hamming s of the block, s = 0, 2, …, 2·min(p, N − p); every T_s commutes with H (row G1, 4[H_p, T_s] = 0 entry for entry over the integers; T_s with one symmetric pair of cells removed does not commute, and at Δ = 2 no T_s with s ≥ 2 commutes except T_N at half filling, which is X^N, the lemma being SU(2)'s). T_s is supported on one Hamming class, so the Hamming count has it as an eigenvector, Hamming·T_s = s·T_s, and since T_s lies in the commutant the compression K = 2p·I − 2W_p of the Hamming count, P·Hamming·P with P the projector onto the commutant, acts on its coefficient vector the same way: the span of the shell sums is W_p-invariant, and on it W_p has exactly the eigenvalues p − s/2, the heights 0, 2, 4, …, 2·min(p, N − p) (row G3, at rounding). Three things follow at every N at which the sector spectrum is simple (read to N = 12; at a degenerate level the same holds for W_p built in any eigenbasis adapted to total spin, M_S being basis-free, though that W_p is then only part of the compression and its eigenvalues are no longer the heights), with no eigensolver. T_{2p}, the orbit sum over the cells of Hamming 2p, is in the kernel of W_p in every block with p ≤ N/2; at half filling T_N is X^N·P_p. The smallest non-stationary height is at most 2, since T₂ has height 2 wherever min(p, N − p) ≥ 1, so μ₂ ≥ p − 1. And no shell-sum mode is ever a debt, its height being an even integer; W_p being symmetric, an eigenvector whose height is not an even integer is orthogonal to every shell sum, shell-traceless, zero sum on every spin shell, and so vanishes on the Dicke shell S = N/2, which holds one state. The height of μ₂ lies strictly between 0 and 2 in every block of N = 4 to 12 (row G3, μ₂ above p − 1 by 1/N at p = 1 and by at least 0.28 at p ≥ 2), so there the μ₂ eigenspace is shell-traceless by this, and the open statement is about W_p on the shell-traceless populations, where the Clebsch-Gordan dressing is the only trace of the sector. At half filling the structure sharpens: the diagonal is ⟨a|n_l|a⟩ = ½ for every eigenstate (the half-filling zero's X^N route, also [THE_SPREAD_IS_A_RESONANCE](../../experiments/spectral/THE_SPREAD_IS_A_RESONANCE.md)), so W_aa = N/4, and the within-shell factor m²/(S(S+1)) vanishes at m = 0, so W_{N/2} − (N/4)·I connects only shells of opposite S-parity: it is bipartite, its spectrum is symmetric about 0, and W_{N/2} is mirrored, μ ↔ N/2 − μ, each eigenvector going to its partner by the sign (−1)^S on the odd shells (row G4, at rounding). The Perron vector 𝟙 at N/2 mirrors to (−1)^{S_a} at 0, which spans the same line as T_N, and μ₂ < p − ½ becomes the statement that the second-smallest eigenvalue of W_{N/2} exceeds ½: read 0.591752, 0.616586, 0.629072, 0.636537, 0.641507 at N = 4, 6, 8, 10, 12, rising. At fixed N the smallest non-stationary height falls with p toward half filling (row G5, N = 4 to 12), so the half-filling sector, or p = (N − 1)/2 at odd N, is the binding one, as a reading, and one under which we found no monotone route. In the Laplacian form the height is twice the algebraic connectivity of the graph on the eigenstates with the weights W_ab, and the step from |m| to |m| + 1 does two things to that graph: the shell S = |m| leaves it, and the Clebsch-Gordan weights move, within a shell up as m², between shells down. Taken in that order, removing the shell at fixed weights, the induced subgraph, lowers the height, against the net rise and below 1 in some sectors of N ≤ 11 (1.2332 to 0.8413 at N = 6, 1.2830 to 1.0642 at N = 12), and the re-dressing on the remaining shells overshoots the net (row G6, every consecutive pair of sectors, N = 4 to 12); re-dressing the remaining edges first raises the height every time and the removal after it has no fixed sign; the re-dressing is itself two moves of opposite sign; and deleting a vertex is not a one-signed move for the algebraic connectivity in any case. So none of the decompositions tried gives a chain of one-signed moves, a reading on those decompositions and not a theorem. Within-shell edges do not exist at half filling, so there the slow mode's Rayleigh quotient is carried by the between-shell edges alone; at odd N the binding sector p = (N − 1)/2 keeps a within-shell share, 0.29, 0.22, 0.18, 0.16 at N = 5, 7, 9, 11; and the within-shell share rises strictly with |m| at every N, 0.31 to 0.91 at N = 12 (row G6). The half-filling graph has the fewest nonzero pairs of the family and the largest weight per vertex, N/4, so neither sparsity nor weight names a reason for its height. What the reduction does not give is the bound: on the shell-traceless populations we do not know why the second-smallest eigenvalue stays above ½, and the statement stays open. Gate [`f50_spin_shells.py`](../../simulations/spectral/f50_spin_shells.py) (G0 to G7, under a minute to N = 12, `--nmax` to go further; G1 exact over the integers, every eigensolver row held against its rounding model with the ratio printed, G5, G6 and G7 readings). The sweep for this paragraph went to the registry (F50's own entries; F143 and F154 hold W at p = 1 only; F4 counts stationary modes by Clebsch-Gordan multiplicity, not rates), to `docs/proofs/` (PROOF_UNIFORM_LAW Lemmas A1 and A2, the span and the integer count s/N, never read against W_p; PROOF_FROZEN_BAND_SO4 and PROOF_R90_FROZEN_DIVISOR as in the paragraphs above), to `experiments/` (THE_TWO_SPIN_ZEROS holds both selection rules on exactly these legs, gated at N = 6, naming neither W_p nor F50; THE_SPREAD_IS_A_RESONANCE the n_l = ½ and the handover's rate matrix as a cousin; no other document computes the configuration-diagonal share, none the participation of a Heisenberg eigenstate, and there is no null result on the relaxation of f(H)), to the OpenArcs registry (`compressed_density_laws`, whose NextStep (3) records both zeros as the closed half of what separates the mixed spaces, and `xxz_axis_handover`), to the typed layer (`ExceptionalCouplingSetClaim` names the statement open; no claim or witness builds W_p at p ≥ 2 or reads σ₂(G); `F4StationaryModeCountPi2Inheritance` holds the SU(2) mode count and `StarImMaxBoundClaim` a Casimir bound, both outside the populations), to `fw` (no W_p or rate-matrix primitive), to `simulations/` (W_p is built four times, in `f50_hamiltonian_end_heights.py`, `f50_isotropy_and_energy_mode.py`, `xxz_delta_star_descent.py` and its ring sibling; the second resolves the full-space invariant commutant by joint (E, S) projectors in its row E2, the adjacent object, and none resolves a mode of W_p by spin; this document's spin-isotypic section decomposes the kernel counts of the complete graph by spin, a different object), to the glossary and CAUGHT_ERRORS (nothing). Checked for adjacency: THE_TWO_SPIN_ZEROS's legs and W_p's entries are one object, and Lemma A1's intertwiners and the shell sums of W_p are one object; neither pair had met. The ring's rate matrix has still not been read as W_p on the ring.

**The gap threshold is a consequence.** By Theorem A a gap below 2γ is set by a real mode of a diagonal block, which is below the plane; such a mode leaves the half-plane only through a point of E(N, G), and none is there for γ below min E exactly when m_p = 0 in every block. So the 2γ regime of [D06](derivations/D06_SPECTRAL_GAP.md) and the Absorption Theorem §4.3 exists if and only if m_p = 0 for every p, which by Corollary D.1 is #E_p = C(N, p) − c_p in every block, and wherever it exists its threshold is 1/min E(N, G): the bisected Q*_gap of N = 2 to 5 is this number by Theorems A and D. The existence is decided by the count. On the chain at N = 2, 3, 4 the witness reads C(N, p) − 1 positive roots with multiplicity in every block, exactly over ℤ[i] (the Krein-debt node of `inspect --root exceptional`), at N = 5 gate G3b reads 4, 9, 9, 4 distinct points in the blocks p = 1 to 4 exactly over ℤ[i] under `--n5` (sympy's exact real-root isolation on gcd(Re P, Im P)), the Schur bound's full count in each, so none is multiple, and at N = 6 gate R4 counts C(N, p) − 1 crossings in float; so the regime, and with it the threshold 1/x₀ at N = 4 and the degree-48 number at N = 5, is proved through N = 5 and read at N = 6. On the N = 4 ring and K₄ the regime does not exist, nor on the Heisenberg star at N = 4: with the debts of Corollary D.1 a mode sits inside the half-plane at every small γ, so a gap below 2γ persists to the Hamiltonian end. Under XY coupling the ring and K₄ keep their numbers of debts and the star's vanish, which is [THE_STAR_FROZEN_SEAM](../THE_STAR_FROZEN_SEAM.md)'s N = 4 outlier: the XY star's frozen survivor has limiting height 4/(N − 1), above 1 at N = 4, the Heisenberg star's 4/N, equal to 1 there. In the block p = 1 the ZZ term is a field on the star's hub (one excitation on the hub antialigns three bonds, on an arm one), and that field carries the Heisenberg star's limit-1 branch; on the ring and K₄, whose sites share one degree, it is a constant in that block, while on the ring's (2, 2) block it is not, and there the mode of limiting height 0.845 becomes a third branch of limiting height 1. The XY star at N = 4 has the regime, its slowest rate 2γ at J/γ = 5, 50 and 200 on the full Liouvillian, where the Heisenberg star falls short by γ·(γ/J)²/8 (gate I6 of [`f50_inertia_identity.py`](../../simulations/spectral/f50_inertia_identity.py)); from N = 5 the XY star's survivor, of height 4/(N − 1) ≤ 1 (equal to 1 at N = 5), is a debt and the regime is absent there too. At the Hamiltonian end itself the compression W_p above puts every non-stationary limiting height above 1.18 in every block of the chain through N = 16.

<a id="the-zeno-end"></a>**The Zeno end and the dispersion.** For γ → ∞ (gate R8) the C(N, p) population modes of block (p, p) have eigenvalues −2(J²/γ)·ℓ_j + O(γ⁻³) with ℓ_j the eigenvalues of the Laplacian of the exclusion graph, since the Schur complement of B itself onto P is −A_PQ(Γ + iA_QQ)⁻¹A_QP = −A_PQΓ⁻¹A_QP + i·A_PQΓ⁻¹A_QQΓ⁻¹A_QP + O(γ⁻³), with Γ = γ·2Hamming the cells' rates (the Schur complement's dependence on the eigenvalue itself entering at O(γ⁻³) as well, the slow eigenvalues being O(γ⁻¹)), whose first term is −(A²)_PP/(4γ), and (A²)_PP = 8J²·L_exclusion; at p = 1 this is the path Laplacian of §4.3 and of D06, and at general p the configuration-graph generator of [F123](PROOF_DIFFUSION_RAYLEIGH_CLOSURE.md), one object at every filling. That Laplacian is the ferromagnet. As an operator on the configurations it is Σ_b (1 − SWAP_b) restricted to the block, since 1 − SWAP_b annihilates a configuration whose two sites on b agree and sends one in which they differ to itself minus its hop; with SWAP_ij = (1 + σ_i·σ_j)/2 (σ_i the vector of Paulis at site i) it is ½·Σ_{(i,j)} (1 − σ_i·σ_j), the spin-½ ferromagnetic Heisenberg Hamiltonian on the bonds of the graph. Nothing diagonal in the configurations enters at this order, the anisotropy, longitudinal fields of any profile and ZZ couplings of any range alike: A_QP carries only the hop amplitudes, the diagonal terms acting only inside the coherences. They do enter the first order that does not vanish, through their changes ΔV across a hop, at J²(J² + ΔV²)/γ³, so the limit is reached once γ is large against those changes as well as against J; a uniform field, which no hop changes, drops out of a block exactly. So every XXZ chain, XY included, has this one Zeno generator, an SU(2)-invariant one, and so does every number-conserving two-site bond term, the weight of a bond set by the modulus of its hop amplitude t_b alone: (A²)_PP = 2·Σ_b |t_b|²(1 − SWAP_b), which is 8·Σ_b J_b²(1 − SWAP_b) for XXZ bonds (t_b = 2J_b), a Dzyaloshinskii-Moriya term of strength d_b adding d_b² to J_b². Under a profile of rates γ_l the leading term of the Schur complement is exactly −Σ_b |t_b|²/(γ_i + γ_j)·(1 − SWAP_b) on the bonds b = (i, j), 2J_b²/γ per XXZ bond at uniform rates, and for a real H the next term vanishes identically, every odd power of J/γ being odd under the transpose of Lemma 1, as it does for every H on a graph without triangles, its diagonal parts cancelling pair by pair and the rest needing three configurations pairwise one hop apart; where a flux other than 0 or π threads a triangle that term moves no real part, being anti-Hermitian and, since L commutes with X ↦ X†, which conjugates the populations, real on them, so antisymmetric (row Z2b), but it splits a degenerate level into a complex pair (row Z6c); so the lift and the tree theorem below hold for every positive profile of couplings and rates. For the uniform Heisenberg Hamiltonian on any graph, at uniform rates, it is the Hamiltonian itself read from the top of its spectrum, L_exclusion = (n_B − H/J)/2 on every block with n_B the number of bonds (N − 1 on the chain), so the Zeno modes are H's eigenvectors read as functions on the configurations and the mode at energy E relaxes at the rate (E_max − E)·J/γ, E_max = J·n_B the level of the ferromagnetic multiplet: the fastest population mode is the antiferromagnetic ground state, at J·ΔE_max/γ with ΔE_max the spread of this H, which [F148](../ANALYTICAL_FORMULAS.md#f148-the-imaginary-reach-is-the-hamiltonian-spread-on-every-graph-minted-2026-07-31) reads as the imaginary reach. At p = 1 this is the E_ferro − H₁ = 2J·𝓛 of [D10](derivations/D10_W1_DISPERSION.md) and F152, E_ferro the E_max above and 𝓛 the site Laplacian: one Laplacian runs the (0, 1) block as a coherent walk at 2J·𝓛 and the populations as a random walk at (2J²/γ)·𝓛, so on the Heisenberg chain the Zeno gap is F2's slowest frequency ω₁ = 4J(1 − cos(π/N)) times J/γ. The lift that carries the site Laplacian's spectrum into every block is a power of the SU(2) lowering operator. With S⁻ = Σ_l σ_l⁻ the global step that adds one excitation (the spin lowering, the excitation being the down spin; the registry's σ⁻ = (X + iY)/2 runs the other way), lifting f on the sites to F(𝒜) = Σ_{i∈𝒜} f(i) on the p-subsets 𝒜 is (S⁻)^{p−1}·Σ_i f(i)|i⟩ = (p − 1)!·Σ_𝒜 F(𝒜)|𝒜⟩, and since S⁻ commutes with the ferromagnet, L_token F = lift of L_site f, L_token being the exclusion Laplacian of block p (the Laplacian of the p-token graph) and its gap the token gap (both sides sum c_b(f(i) − f(j)) over the bonds b = (i, j) with i ∈ 𝒜 and j ∉ 𝒜). The lift is injective for 1 ≤ p ≤ N − 1 and sends the constant to the constant. On the populations S⁻ is the ladder Σ_l c_l†(·)c_l, c_l the Jordan-Wigner fermions, the site-summed spectator of [PROOF_CODIM1_BY_ADDITIVITY](PROOF_CODIM1_BY_ADDITIVITY.md) Theorem B, which [PROOF_FROZEN_BAND_SO4](PROOF_FROZEN_BAND_SO4.md) reads as Yang's η-pairing without the staggering, the SU(2) that proof keeps apart from its spin ladder and that acts on the populations as S⁻ acts on the configurations; on the XY chain that ladder intertwines the blocks at every γ and closes an sl(2) with its adjoint, and on the populations the sl(2) is the ferromagnet's SU(2).

**Theorem E (the Zeno end).** Let H = Σ_b (t_b σ_i⁺σ_j⁻ + h.c.) + V, with nonzero hop amplitudes t_b on the bonds b = (i, j) of a connected graph and V diagonal in the configurations (anisotropy, fields, ZZ couplings of any range), and let the dephasing be ρ ↦ Σ_l γ_l(Z_l ρ Z_l − ρ) with γ_l = s·g_l, every g_l > 0. As s → ∞ at fixed N, in every block (p, p), 1 ≤ p ≤ N − 1: (a) the C(N, p) slow eigenvalues are those of −Σ_b |t_b|²/(γ_i + γ_j)·(1 − SWAP_b) on the popcount-p configurations, the ferromagnet on the graph with those weights, up to O(s⁻³), the constant growing with the changes of V across a hop, unless a flux other than 0 or π threads a triangle, where a degenerate level can split along the imaginary axis at O(s⁻²) while every nondegenerate level keeps the O(s⁻³); (b) on a tree the gap of that generator, the token gap, is λ₁, the smallest nonzero eigenvalue of the site Laplacian with the same weights, proved below; on every connected graph it is λ₁ as well, by Caputo, Liggett and Richthammer's theorem, cited and not derived here; (c) on a chain, uniform or not, the slowest non-stationary mode of every block is, at leading order, simple and the lift of the site Laplacian's lowest nonconstant eigenvector, on the uniform chain at uniform rates Σ_l cos(π(l − ½)/N)·n_l, l = 1, …, N; (d) on a chain, uniform or not, the level of that mode in block p is λ₀ + c + δ_p + O(s⁻⁵), with λ₀ its leading level and c the hops' own correction, of order s⁻³ and independent of the diagonal terms, both the same in every block, and δ_p ≥ 0, O(s⁻³) and zero where no hop changes V, the quotient ⟨v_p|D_V|v_p⟩/⟨v_p|v_p⟩ on the lifted mode v_p of the detuning form D_V, the Laplacian of the exclusion graph with the weight (|t_b|²/(γ_i + γ_j))·(ΔV_e/Γ_e)² on each of its edges e, a hop across the bond b = (i, j), where ΔV_e is the change of V across the hop and Γ_e = 2(γ_i + γ_j) the rate of the coherence it passes through; so as s → ∞ the slowest non-stationary rate of the whole Liouvillian sits in the blocks where δ_p is largest.

*Proof of (b) and (c).* By the lift the token gap is at most that of block p = 1, the site Laplacian's, and on every tree it equals it. Let T be a tree with positive bond weights c_b, H_T = Σ_b c_b(1 − SWAP_b), and λ₁(T) the smallest nonzero eigenvalue of its site Laplacian, which is H_T on the one-excitation states. *Claim:* the gap of H_T above its kernel, the ferromagnetic multiplet, is λ₁(T), and every eigenstate of total spin S ≤ N/2 − 2 lies at or above λ₁(T − v) for every leaf v. *Proof,* by induction on N, with N = 2 the singlet at 2c_b = λ₁. Cut a leaf v with bond b: H_T = H_{T−v} ⊗ 1 + c_b(1 − SWAP_b) ≥ H_{T−v} ⊗ 1, since 1 − SWAP has the eigenvalues 0 and 2. A state of total spin S ≤ N/2 − 2 is, by the addition of the spin ½ at v, a sum of components of spin S ± ½ ≤ (N − 1)/2 − 1 on T − v, each orthogonal to the ferromagnetic multiplet of T − v and each preserved by H_{T−v}, so its energy is at least the gap of H_{T−v}, which is λ₁(T − v) by the induction hypothesis. The states of spin N/2 − 1 are the one-magnon band, λ_k(T) for k ≥ 1, and λ₁(T − v) ≥ λ₁(T): extend an eigenvector f of T − v to v by its value f(u) at the leaf's neighbour u, which adds no energy; taking the constant out of that extension leaves the energy as it is and the squared norm at ‖f‖² + f(u)²(1 − 1/N) ≥ ‖f‖², f summing to zero on T − v, so the Rayleigh quotient of T on it is at most λ₁(T − v). ∎ In block p, 1 ≤ p ≤ N − 1, the eigenvalues are those of the multiplets of spin S ≥ |N/2 − p|: zero once, the one-magnon band lifted, and the multiplets new at lower spin, at or above λ₁(T − v). So the token gap of every block is λ₁(T): on the chain the global Zeno gap is the p = 1 one at every N, and D06's asymptote 2(1 − cos(π/N))·2J²/γ is the leading term of the spectral gap of L as γ → ∞, the modes outside the populations decaying at rates of order γ (the Absorption Theorem §4.3 measured it at N = 2 to 5), on every tree with λ₁(T) in its place. On a chain, uniform or not, the inequality λ₁(T − v) ≥ λ₁(T) at an end is strict: the extension argument gives a strictly smaller quotient as soon as an eigenvector of the shorter chain is nonzero at its new end, and an eigenvector of an irreducible tridiagonal matrix that vanished at an end would vanish everywhere. So on every chain the new multiplets lie strictly above λ₁, which is simple, and the slowest mode of every block is simple: the lifted lowest Neumann mode, on the uniform chain the operator Σ_l cos(π(l − ½)/N)·n_l (l = 1, …, N) on the block, the longest density wave, exact at every N at leading order in J/γ and not a continuum limit, with the wavevector π/N for XY and Heisenberg alike since Δ does not enter at this order. Its single-site density is proportional to f: Σ_{𝒜∋j} F(𝒜) = C(N − 2, p − 1)·f(j) when Σ_i f(i) = 0. That is the slow mode F123 sets down as its hydrodynamic coordinate, a theorem at the Zeno end for every positive profile of bond weights; on the uniform chain its bond profile (Δn_b)² ∝ sin²(πb/N) is exact there, so the sin² shape-miss F123 reads at Q = J/γ = 1.5 in its book, H = (J/2)Σ(XX + YY), is the finite-Q dressing and vanishes at every N as Q → 0. On the ring the leaf cut is not available, deleting a vertex leaves a path whose λ₁ lies below the ring's, and the in-house route there is a reading, by the same exact counts: no block of the rings N = 4 to 9, of K₆ or of two random graphs has an eigenvalue below a rational placed within a millionth under λ₁ (row Z7), and on the N = 4 ring the singlet of its bipartition K₂,₂ with both halves at spin 0 joins the two lifted modes at λ₁ = 2 in block p = 2, the three states of that block in the sevenfold zero level of the Casimir table of [PROOF_RING_N4_DIHEDRAL_LOCK](PROOF_RING_N4_DIHEDRAL_LOCK.md). The equality itself holds on every connected graph, the ring included, by a route recognized afterwards and not used for the trees above: the population dynamics at the Zeno end is what probability theory calls the symmetric exclusion process, its p-particle process a quotient of the interchange process, whose spin-½ part this ferromagnet is, so the token gap is at least the interchange gap, which Aldous' spectral gap conjecture, proved by Caputo, Liggett and Richthammer in 2010, sets equal to λ₁, and the lift gives the other side; the tree case is older (Handjani and Jungreis), and the leaf cut above is that case for spin ½, met here from the Zeno end. Recognized afterwards as well: the reduction of the dephased XXZ chain to a ferromagnet that does not see Δ appears in Cai and Barthel (2013), for the XX chain the quantum exclusion process before it (Eisler, 2011; Temme, Wolf and Verstraete, 2012, from memory and not checked), the exclusion process's generator being the spin-½ ferromagnetic Heisenberg chain is the classic of Alcaraz, Droz, Henkel and Rittenberg (1994) and of Schütz and Sandow (from memory and not checked), and the lift is the inclusion of a graph's Laplacian spectrum in that of its token graph (Dalfó and coauthors, 2021).

*Proof of (d).* The slow levels are the eigenvalues of the Schur complement −A_PQ(λ + Γ + iA_QQ)⁻¹A_QP, λ itself entering through it, which expands as −M₁ + iM₃ + M₄ + λK + O(s⁻⁴) with M₁ = A_PQΓ⁻¹A_QP the leading term of (a), M₃ = A_PQΓ⁻¹A_QQΓ⁻¹A_QP, M₄ = A_PQΓ⁻¹A_QQΓ⁻¹A_QQΓ⁻¹A_QP and K = A_PQΓ⁻²A_QP. On a chain M₃ = 0, its hop part needing a triangle and its diagonal part cancelling pair by pair, and a diagonal unitary, which commutes with the dephasing, makes every t_b real, so every odd order vanishes by the transpose as above; the slowest level of block p, simple by (c) with v_p its left and right eigenvector of M₁, therefore moves by ⟨v_p|M₄ + λ₀K|v_p⟩/⟨v_p|v_p⟩ at order s⁻³, and what is left is O(s⁻⁵). Split A_QQ into the hops and the diagonal part A_V, which multiplies a coherence |x⟩⟨y| by V_x − V_y. A term of M₄ with one hop and one A_V between its outer factors needs three configurations pairwise one hop apart, so a triangle, and vanishes; the term with A_V twice multiplies the two coherences of each hop e by ΔV_e²/Γ_e² and is D_V; the term with two hops is, like M₁ and K, that of the hops alone, H − V. On the chain H − V is an XY chain, quadratic in the Jordan-Wigner fermions, and the ladder W = Σ_l c_l†(·)c_l intertwines its Liouvillian from block (p, p) to block (p + 1, p + 1) at every profile of rates (Theorem B of [PROOF_CODIM1_BY_ADDITIVITY](PROOF_CODIM1_BY_ADDITIVITY.md)); it adds an excitation at a site empty on both sides, so it keeps the set of sites where bra and ket differ, with it Γ under any profile of rates, and the split into populations and coherences, and intertwines M₁, K and the hops' term of M₄ one by one, acting on the populations as E′, (E′v)(ℬ) = Σ_{l∈ℬ} v(ℬ ∖ {l}). E′ sends the lift F_p f to p·F_{p+1}f, and E′†E′ multiplies F_p f by p(N − p − 1) when Σ_i f(i) = 0, so for each of the three ⟨E′F_p f|M·E′F_p f⟩ = ⟨E′†E′F_p f|M·F_p f⟩ = p(N − p − 1)·⟨F_p f|M·F_p f⟩ and ‖E′F_p f‖² = p(N − p − 1)·‖F_p f‖²: the quotient on F_{p+1}f is the quotient on F_p f, and λ₀ and c are the same in every block. ∎

**Which filling lasts longest.** At the leading order every filling holds the same slowest rate, by (b); on a chain any choice among them is made at order s⁻³ by the detuning alone, the hops' own correction being shared, by (d). To that order, apart from the hops' own correction, which every filling shares, a hop runs at its leading rate times 1 − ΔV_e²/Γ_e², the first correction of the Lorentzian Γ_e²/(Γ_e² + ΔV_e²), second order in the mismatch: the coherence it passes through turns at ΔV_e while it decays at Γ_e, so a hop that changes the diagonal energy is a slower hop. On the uniform XXZ chain, H = J·Σ(XX + YY + Δ·ZZ) at uniform rates, a hop across a bond with two outer neighbours changes the ZZ energy by 4J|Δ| when those neighbours disagree and not at all when they agree, and in block p they disagree on a fraction 2(p − 1)(N − p − 1)/((N − 2)(N − 3)) of the hops across the bond, the most at half filling, or in the central pair at odd N, while a hop across an end bond changes it by 2J|Δ| always. With f_l = cos(π(l − ½)/N) and N ≥ 4,

    δ_p = (2J⁴Δ²λ₁/(Nγ³))·[2(N − 4 sin²(π/N))·(p − 1)(N − p − 1)/((N − 2)(N − 3)) + sin²(π/N)],    λ₁ = 4 sin²(π/(2N)),

against the leading level λ₀ = −2J²λ₁/γ, and δ_p grows strictly toward the centre. So for Δ ≠ 0 the slowest non-stationary mode of the Liouvillian, as γ → ∞, is the lifted wave of the half-filling block at even N, odd under the reflection and under X^⊗N, and at odd N the lifted waves of the two central blocks hold it together, X^⊗N exchanging them; the blocks p = 1 and N − 1, whose single excitation or single hole is detuned only on the end bonds, hold the fastest of these slowest modes. The half filling is one of the rule's two answers, not the rule. With ZZ couplings K_kl of any range and either sign and no fields, a hop between neighbours i and j changes the ZZ energy by 2·|Σ_k c_k z_k|, c_k = K_ik − K_jk and z_k = ±1 running over the other N − 2 sites; those hold p − 1 particles, every arrangement as often as every other, two of them differing in the fraction φ(p) = 2(p − 1)(N − p − 1)/((N − 2)(N − 3)) of the arrangements, so the mean of (Σ_k c_k z_k)² is (Σ_k c_k)²(1 − 2φ(p)) + 2φ(p)·Σ_k c_k², and the filling enters the bond's weight only through φ(p) times Σ_k c_k² − (Σ_k c_k)² = −2·Σ_{k<l} c_k c_l (row Z11c, exact), positive where the other sites pull the hop's energy against one another and negative where they pull together. At uniform hops and rates, then, δ_p − δ₁ = (4J⁴/(Nγ³))·S·φ(p), S = Σ_b (f_b − f_{b+1})²·(Σ_k c_k² − (Σ_k c_k)²)/(2J²) over the bonds: the half filling is slowest where S > 0, the boundary blocks where S < 0, and the fillings tie at this order where S = 0, no third filling ever being picked. With nearest-neighbour couplings, H = J·Σ_b(XX + YY + Δ_b·ZZ), a hop across a bulk bond changes the ZZ energy by 2J|Δ₁ + Δ₂| when its outer neighbours disagree and by 2J|Δ₁ − Δ₂| when they agree, Δ₁ and Δ₂ on the two bonds beside it, a hop across an end bond by 2J|Δ| always, Δ on the one bond beside it, and S = Σ_b Δ_{b−1}Δ_{b+1}(f_b − f_{b+1})² over the bulk bonds, positive wherever the couplings beside every bulk hop are nonzero and share a sign and negative on the chain N = 6 with couplings (+1, +1, −1, −1, +1), whose boundary blocks last longest (row Z13); the split is read on the Liouvillian against this form with couplings (1, 2, −1, −3, 1) and against the exact weights with a next-nearest coupling (row Z12). Under a profile of hops and rates each term of S carries its bond's positive weight and f is the weighted mode, by the same counting. At uniform Δ ≠ 0 the hops that keep the ZZ energy are those whose outer neighbours agree, (1 + Z_(l−1)Z_(l+2))·(XX + YY), the folded XXZ chain; X^⊗N carries its palindrome under Z on every site, and [the complement connection's Theorem 10](PROOF_PALINDROME_COMPLEMENT_CONNECTION.md#theorem-10-a-pairing-bond-under-a-control-of-its-outer-neighbours) reads the same control on a bond with a pairing beside the hop. Fields alone choose nothing, being quadratic in the fermions, which W intertwines (the XY chain N = 6 under fields ties every filling, row Z13); beside a ZZ term they add a part linear in the filling, and a third filling can win: the Heisenberg chain N = 6 with the field term 4J·(Z₁ + Z₆), Z = +1 on an empty site, holds its slowest level in block 4 (row Z13), and with the opposite sign in block 2, X^⊗N exchanging the two. At Δ = 0 every filling ties at every order, W carrying each block's slowest mode onto the next block's. On the uniform ring, N ≥ 5, every bond has two outer neighbours and δ_p = 4J⁴Δ²λ₁(p − 1)(N − p − 1)/(γ³(N − 2)(N − 3)) with the ring's λ₁ = 4 sin²(π/N), the half filling again, or the central pair at odd N, wherever its lifted pair, twofold, the rotations and the reflection moving its two modes alike, is the whole slowest level of every block, as row Z7 reads it at N = 5 to 9 (at N = 4 a singlet joins the level); the hops' own correction is shared there too, since Jordan-Wigner gives free fermions whose wrapped bond carries a sign set by the parity of the particle number, W intertwines at either sign, and to this order the sign enters only through a path of hops that winds around the ring, which takes N hops, more than the four of this order (on the ring N = 4 one winds, and the hops alone already prefer block 2 at this order, row Z13). Without the ZZ term that sign is all a ring has to part its fillings with, and it depends on the filling only through its parity. At even N the fillings of one parity share the sign, so W, run twice at it, carries block p into block p + 2 below half filling, exactly and at every Q (W, a raising operator, is injective on every block of negative weight, that is below half filling, [PROOF_CODIM1_BY_ADDITIVITY](PROOF_CODIM1_BY_ADDITIVITY.md); gated exactly by `SpectatorRingParityGateTests`, with the step it is made of, onto the ring threaded by a π flux, and its failure where the parities differ): every even filling carries the level of block 2 and every odd filling that of block 1, the half filling among the even ones when 4 divides N, and the two classes are parted at a rate of order γ(J/γ)^N on the XY rings N = 4 and 6 (row Z13), each class tied within itself where read (N = 6 at x = 0.5, 1, 3 and N = 8 at x = 0.3, row Z14), the even class the slower at the Zeno end where read (N = 4, 6 and 8). At odd N the sign parts them at no order of the Zeno end, provided each block's slowest level there is the lifted pair alone, as row Z7 reads it at N = 5 to 9, and the fillings tie at every Q read (N = 5 at x = 0.5, 1, 3 and N = 7 at x = 1, row Z14; at N = 3 the two fillings are each other's complement): the sublattice sign Π_{l odd} Z_l, the many-particle form of [`ChiralKClaim`](../../compute/RCPsiSquared.Core/Symmetry/ChiralKClaim.cs)'s chiral operator, flips every bond of an even ring and every bond of an odd ring but the wrapped one, so that, the transpose turning −H back into H, the odd ring and the same ring threaded by a π flux, its wrapped bond negated, have one spectrum on every diagonal block at every Q (row Z14, exact), while the flux exchanges the two signs, and W, run at one sign, carries each block's spectrum into the next block's below half filling, as on the chain. On the uniform star a hop between the hub and an arm changes the ZZ energy by 2J|Δ|·|N − 2p|, the imbalance of the other arms, the same for every hop of block p, the rule's other sign: every other arm pulls the hop's energy the same way, Σ_k c_k² − (Σ_k c_k)² = −(N − 2)(N − 3)J²Δ², and (N − 2p)² = (N − 2)² − 2(N − 2)(N − 3)φ(p); so D_V there is (JΔ(N − 2p)/(2γ))² times M₁, which is minus the leading generator, and slows every slow level of the block by that factor of its rate, the lifted level by δ_p = J⁴Δ²λ₁(N − 2p)²/(2γ³), λ₁ = 1: the most lopsided fillings, p = 1 and N − 1, last longest and the half filling, or the central pair at odd N, least; that the hops' own correction is shared on the star and on trees in general is read exactly on the stars N = 4 to 7 and two random trees (row Z9), not proved here. On some graphs with squares it is not shared: on the XY ladder of 2 × 3 sites the fillings split at this order with no ZZ term at all, the half filling slowest, and the ZZ term adds a split of the same shape on top, the hops alone prefer block 2 on the ring N = 4 and the two central blocks on the complete bipartite graph K₂,₃, while on K₂,₄, where the ladder fails at M₄ as it does on K₂,₃ (row Z9), the fillings still tie at this order, for a reason this proof does not give (row Z13). Read on the long chain at a fixed filling ρ = p/N, δ_p/|λ₀| → 2ρ(1 − ρ)(JΔ/γ)², to first order in (JΔ/γ)² a diffusion constant D₀(1 − 2ρ(1 − ρ)(JΔ/γ)²), D₀ the XY chain's at the same order, the limit γ → ∞ taken before N → ∞, D₀ times the mean of the hops' factors 1 − ΔV_e²/Γ_e², smallest at half filling, and at even N the split between the half filling and its neighbouring blocks is 2(N − 4 sin²(π/N))(JΔ/γ)²/(N(N − 2)(N − 3)) of the leading rate, about 2(JΔ/γ)²/N² on the long chain: the detuning reweights each hop of the exclusion process by its outer neighbours, a speed change in the sense of Spohn's lattice gases. Without the ZZ term the XY star splits only at the order after, a rate of order J⁶/γ⁵, toward the boundary as well (read at N = 4 to 7, row Z13), and the split is consistent with its exchange statistics: with the Jordan-Wigner signs on its hops, free fermions on the same star, every filling ties (row Z13), the order matching the shortest path in which two particles trade arms through the hub. The survivors measured at finite Q that are still these slow population waves sit in the blocks the Zeno end picks: the central block of the Heisenberg chain and ring and the boundary block of the Heisenberg star at Q = 2 of the book H = (J/4)·Σ σ·σ in [CHAIN_GAP_SECTOR_DIAGNOSTIC](../../experiments/spectral/CHAIN_GAP_SECTOR_DIAGNOSTIC.md), the half filling of the Heisenberg chains N = 6 at Q = 1 and 2 and N = 4 at Q = 1 of the book J·Σ σ·σ in [SURVIVOR_FLIP_AND_REFLECTION_ODD](../../experiments/spectral/SURVIVOR_FLIP_AND_REFLECTION_ODD.md), and the XY chain's tie. [THE_STAR_FROZEN_SEAM](../THE_STAR_FROZEN_SEAM.md) keeps the XY star's survivor in the boundary block at every Q of its sweep from N = 5, and the mode in that block changes on the way: in the book J·Σ σ·σ the Heisenberg star's block (1, 1) holds the lifted wave up to a level crossing between Q = 2 and 2.5 at N = 5, moving out to between 3.5 and 4 at N = 8, and beyond it the hub-against-arms mode, in the arm-symmetric sector, whose only traceless populations are the energy mode's, the Zeno end's fastest in that block, and whose ⟨n_XY⟩ → 4/N is that document's Heisenberg value, while the XY star's block keeps the wave to Q = 20 (row Z15), and toward high Q both stars' survivors are coherences of ad_H's kernel. Where the survivor is another mode than these waves, the band edge above the handover, the ring N = 4's mode with the energy mode's populations at Q = 2 in SURVIVOR_FLIP_AND_REFLECTION_ODD or the Heisenberg star's block past its crossing, the Zeno end says nothing about it. Theorem D says something about the last two: each is a Krein debt, a mode whose height stays below 1 to the Hamiltonian end, the ring's the one of limiting height 0.845 among the three debts of its block (2, 2) in Corollary D.1, the block's slowest mode from a crossing between Q = 1 and 2 on, its populations those of the domain-wall count and its height rising to 0.845 by Q = 100 with three modes below the plane from Q = 1 on (row Z15), and the star's the one of limiting height 4/N, so that the diagonal blocks of neither graph give up a mode below the plane and the band edge never takes the survivor there (Corollary D.3). The choice is the Zeno end's: at finite Q the filling is measured, not derived, and a profile of rates can reorder the diagonal blocks. Under [GAMMA_AS_BINDING](../../experiments/gamma/GAMMA_AS_BINDING.md)'s sacrifice profile, rates proportional to IBM Torino's 1/T2, 2.34·J on the first site and between a twentieth and a tenth of J on the other four, the Heisenberg chain N = 5 holds its slowest diagonal rate at the boundary, 0.318·J in the blocks p = 1 and 4 against 0.375·J in p = 2 and 3, the slowest rate over every block (p, q) there being the (0, 1) band edge's, 0.167·J, with the off-diagonal block (1, 2) next at 0.283·J and below every diagonal block, while the same profile's shape at the Zeno end keeps the centre, as uniform rates 0.05·J, 0.5·J and 2·J do (row Z13). In `simulations/results/survivor_scaling/heisenberg_survivor.csv`, in the book H = (J/2)·Σ(XX + YY + ZZ) at Q = 0.05, whose J is twice the coupling of the formula above, so that δ_p is taken at J/2, the N = 6 Heisenberg chain's ⟨n_XY⟩ lies below the XY chain's, which is the same in every block, by 4.3, 47.9 and 62.4 ×10⁻⁹ in the blocks p = 1, 2, 3, read to the file's last digit, and δ_p/(2γ) gives 4.36, 47.97 and 62.51 ×10⁻⁹, within the file's rounding of ±0.1 and the order Q⁶ left out. Recognized afterwards, from memory and not checked: the Lorentzian is the Haken-Strobl-Reineker hop with a site-energy mismatch, the standard account of the optimum of dephasing-assisted transport (Plenio and Huelga, 2008, whom [the literature review](../LITERATURE_REVIEW.md) cites; Rebentrost and coauthors, 2009), whose Zeno branch this is, and the rate behind the kinetic constraints of dissipative Rydberg gases (Lesanovsky and Garrahan, 2013); the Schur complement itself is the Laplace-domain Nakajima-Zwanzig kernel of the projection onto the populations, the effective generators of strong dissipation of Zanardi and Campos Venuti and of Popkov, Presilla and coauthors its general setting, and Reiter and Sørensen's effective operators the Hilbert-space analogue of its complex denominator; the nearest prior statements of (d)'s mechanism are the strong-dissipation rate equations of Poletti, Bernier, Georges and Kollath (2012), where hops that change the interaction energy are slowed by the same Lorentzian, and, on this chain, the rate equations of the dephased many-body-localization work (Fischer, Maksymenko and Altman; Levi, Heyl, Lesanovsky and Garrahan; Medvedyeva, Prosen and Žnidarič, all 2016; Everest, Lesanovsky, Garrahan and Levi, 2017), and Žnidarič (2010) reads the anisotropy in the dephasing-induced diffusion constant; hop rates set by the two outer neighbours are those of the lattice gas of Katz, Lebowitz and Spohn (1984), here asking only whether a hop changes the Ising energy and not which way.

**The gate.** [`f50_zeno_end_ferromagnet.py`](../../simulations/spectral/f50_zeno_end_ferromagnet.py), about two minutes: rows Z1 to Z4 exact over the integers and rationals on chains, rings, stars, complete and random graphs, Δ = 0, ½, 1, 3/2, 2, −1, integer bond profiles, longitudinal fields, next-nearest ZZ and a Dzyaloshinskii-Moriya term (the rows in Δ and in the diagonal terms check the construction, the diagonal of H cancelling in A_QP), the assembled generator commuting with S⁻ on three of those rows, each with a control that goes red, the operator built without its YY term, the weights J_b in place of J_b², a correlated hop that breaks the commutation, Δ = 2 against the Hamiltonian, S⁻ with one site missing, the anisotropic sum with 2ZZ against S⁻, a perturbed site Laplacian against the lift; row Z2b the profile of rates over the rationals on a chain and on a graph with a triangle, the leading term exact and the next one zero, with the uniform-rate weights and a Dzyaloshinskii-Moriya flux through the triangle, which makes the next term nonzero, as its controls, that nonzero term purely imaginary and antisymmetric there, and zero again on a chain and a 4-ring that carry a Dzyaloshinskii-Moriya term and no triangle, all exact in Gaussian rationals; row Z6 the Liouvillian's C(N, p) slowest eigenvalues following −2x²ℓ_j in units of γ, x = J/γ, at Δ = 0, ½, 1, 2 and with fields and a next-nearest ZZ, the deviation over x⁴ changing across x = 0.005, 0.01, 0.02 by the next even order, the ratio of its successive differences naming that power (2^k for a correction in x^k, the law k = 2 decided against k = 1 and k = 3 at the half-integer powers, a wrong leading term giving k = −2), a generator off by 10⁻⁷ of itself failing that law on every row, and under a random profile of rates and couplings at Δ = 0.7 the deviation times the cube of the rate scale changing by s⁻², its ratio ¼, the uniform weights as the control, at the ratio 4 of a wrong leading term; row Z6c the triangle with a flux, its degenerate pair split as γ⁻², against the ring N = 5, no triangle, as γ⁻⁴, each read against the other's law as its control; row Z5, the counts exact over the integers, an eigensolver only placing the rationals they then verify: for the paths N = 2 to 9, the stars N = 3 to 9, random integer-weighted trees N = 3 to 9 and two chains with random bond profiles, the number of eigenvalues of every block below rationals placed just under λ₁(T), just over it and just under max_v λ₁(T − v) is read by Jacobi's rule on Bareiss minors over the integers and equals the tree's own count, each bracket verified on the site Laplacians; the blocks of the N = 7 chain with its bond (3, 4) doubled, and with it halved, counted through the same row against the unchanged chain's brackets, miss, through the upper bracket and through the lower one; and a four-site term −c(1 − SWAP₀₁)(1 − SWAP₂₃), which vanishes on the ferromagnetic multiplet and the one-magnon band and moves only multiplets of lower spin, added to the blocks of the N = 6 chain, makes them miss through every bracket at c = 1 and, at bond weights 100 and c = 95, through the third alone, a new multiplet then lying between λ₁ and λ₁(T − v). Rows Z9 to Z13 carry (d): the ladder E′ commuting exactly, over the rationals, with M₁, K and M₄ of the hops alone on a chain with a bond and a rate profile, the chain N = 6, the rings N = 5 and 6, the stars N = 4 to 7 and two random trees, M₁ there equal to the Laplacian of (a), the uniform-rate weights missing it, and with M₁ and K but not M₄ on the ring N = 4, on K₂,₃ and on K₂,₄ and with the ZZ term present and with none of the three under a correlated hop, its controls; M₄(H) − M₄(H − V) = D_V exactly on a chain with Δ = ½, fields, a next-nearest ZZ and a rate profile, on a ring, a star with fields and a random tree, and not on a graph with a triangle; the weights of D_V in closed form on the uniform chains and stars N = 4 to 7 and rings N = 5 to 7, every block, exact, the form with every bulk hop detuned missing the chain N = 6 in every block, and the chain with ZZ couplings (+1, +1, −1, −1, +1) missing the uniform form in blocks 1, 3 and 5 and meeting it in 2 and 4, where the two counts agree, the weights' shape under ZZ couplings of either sign and any range, ((Σ_k c_k)²(1 − 2φ(p)) + 2φ(p)·Σ_k c_k²)/2 on every bond, exact on four chains with nearest-neighbour couplings, where it is ((Δ₁ − Δ₂)²(1 − φ(p)) + (Δ₁ + Δ₂)²φ(p))/2, and on three with next-nearest and longer-range terms, the nearest-neighbour form missing the next-nearest chain and the general form missing a chain with fields, its controls, and the displayed δ_p of the chain, the ring and the star against the quotient on those closed-form weights, N = 4 to 12 (rings from 5), at 30 and at 60 digits, the residual falling with the precision, the ring with the chain's λ₁ in place of its own missing; the filling split of the Liouvillian, each block's slowest level less block 1's over x⁴, against the closed form on chains, a ring and stars and against the exact weights on the chain with couplings (1, 2, −1, −3, 1) and on the chain N = 6 with a next-nearest coupling 3/2, and δ_p itself, each block's slowest level less the same block's without the ZZ term over x⁴, against the closed form on two chains, a ring and a star, the law x² of each deviation decided at the half-integer powers, the prediction scaled by 1 + 10⁻² as the control; and a reading of which block holds the slowest rate and at which order the fillings split, XY and Heisenberg on the chain, the ring, the star and the ladder of 2 × 3 sites, XY on K₂,₃, K₂,₄, the rings N = 5 and 7, the stars N = 4 to 7 and the free-fermion star, the chain with ZZ couplings of both signs, the chain N = 6 with fields, XY and Heisenberg, and the slowest rate over every block under GAMMA_AS_BINDING's profile with uniform rates beside it; row Z14 the odd ring's π flux changing no diagonal block's spectrum, exact in every diagonal block at N = 3, 5 and 7, the even rings N = 4 and 6 returning the ring itself instead, and the ring's fillings read at finite Q, the even rings' two parity classes and the ring N = 8 among them; row Z15 the stars' block (1, 1) across Q and the ring N = 4's block (2, 2), its modes below the plane and its slowest mode's height and populations. Row R8 of [`f50_plane_crossing_count.py`](../../simulations/spectral/f50_plane_crossing_count.py) keeps its float reading of the Zeno limit at N = 5 to 7. The C# witness [`ZenoEndWitness`](../../compute/RCPsiSquared.Diagnostics/Foundation/ZenoEndWitness.cs) (`inspect --root zeno`, breadcrumbed from `ExceptionalCouplingSetClaim`) recomputes at inspect time, on the repo's own Hamiltonian and Liouvillian blocks, the ferromagnet identity, (A²)_PP = 8·L_p, the lift, the token gap by exact counts and the detuning weights of (d) on the chain, the ring and the star, the hops read off the Hamiltonian and the energy changes off the bond list, and reads the filling the ZZ term picks on the Liouvillian with the split's law.

Along the curve that runs from this Zeno end to the Hamiltonian end, on the ring, the (1, 1) block splits exactly into momentum sectors K = 2πm/N (ρ_xy = e^{iKx}φ(y − x)), each a ring in the relative coordinate r with one undephased site r = 0 and hopping of modulus 4J·sin(K/2) (gate R7, the sectors' spectra are the block spectrum as a multiset, to the eigensolver's rounding). Gauging the sector to the hopping −iγt·Adj with t = 4(J/γ)·sin(K/2) and the impurity +4γ at r = 0, the bound state of the infinite ring solves 1 = 4γ·G₀₀(λ) with G₀₀ = 1/√((λ + 4γ)² + 4γ²t²), so λ = −4γ + 4γ√(1 − t²/4), the slow mode for N → ∞ at height

    k(K) = 2 − 2·√(1 − 4(J/γ)²·sin²(K/2)),

the coherence-horizon dispersion λ² + 8γλ + 4J²q² of [PROOF_COHERENCE_HORIZON_SLOPE](PROOF_COHERENCE_HORIZON_SLOPE.md) with sin(K/2) in place of q/2 (that proof's J is the hopping amplitude, twice the Pauli J here), reproduced at N = 60 to the rounding of the eigensolver: it rises from the Laplacian start 4(J/γ)²sin²(K/2), crosses the plane at 4(J/γ)·sin(K/2) = √3, the handover of [PROOF_RING_HANDOVER_SLOPE](PROOF_RING_HANDOVER_SLOPE.md) read at p = 1, and meets the shelf k = 2 at the exceptional point 4(J/γ)·sin(K/2) = 2, in agreement with Theorem A, which puts every exceptional point on or above the plane. At N = 4 the finite ring is far from the limit: the K = ±π/2 sectors contain the N = 2 pair λ² + 4γλ + 16J² as a factor, with its exceptional point on the plane at γ/J = 2 and its two modes running along the plane beyond it, the other factor sitting at height 2, and the K = π sector never crosses, its det(B + 2γ) being the constant −16γ⁴. The same sectors, up to the staggering that turns them into total momentum π + r, carry [PROOF_RING_FROZEN_BAND](PROOF_RING_FROZEN_BAND.md) Propositions 7 and 8, and Proposition 8's cost step is the mirror image of Lemma 3 above: in Lemma 3 the Hermitian part sits on the coherences and the Schur complement goes onto the populations, in Proposition 8 it sits on the populations.

**The Zeno end and the Hamiltonian end side by side.** Read together, at uniform rates, the Zeno end and the Hamiltonian end are one construction with the roles of H and the dephasing exchanged. At the Zeno end the slow space is the kernel of the dephaser, the operators diagonal in the configurations, and the generator is the Hamiltonian's commutator compressed onto it, at second order because ad_H has no part inside that kernel (A_PP = 0): a mode's rate is the Rayleigh quotient ‖[H, X]‖²/(4γ‖X‖²). At the Hamiltonian end the slow space is the kernel of ad_H, inside each block (p, p) and for a simple sector spectrum the operators diagonal in H's eigenbasis, and the generator is the dephasers' commutators compressed onto it, at first order: a mode's rate is 2γ·Σ_l ‖[n_l, X]‖²/‖X‖². H and the n_l change places, and γ and 1/γ with them; at both ends a rate is a squared commutator, a golden rule each way, the orders differing because a Hamiltonian perturbation of the dephaser's kernel has no dissipative part to give at first order. Neither window is uniform in N for the whole band, and they close differently: at the Zeno end the fastest population rate, J·ΔE_max/γ on the Heisenberg graph, grows with N and reaches the plane 2γ near γ = √(J·ΔE_max/2), at leading order an estimate of the largest point of E(N, G), and whether the gap alone needs only γ large against the hops and their diagonal mismatches at every N is not proved here, though on the ring at p = 1 the dispersion above points that way, its relative correction to the Zeno rate, (J/γ)²·sin²(K/2), shrinking with K = 2π/N; the Hamiltonian end's compression needs γ below the level spacings inside a block, which close far faster as N grows. Written as dephasers the two generators trade places exactly: at the Zeno end the populations relax under X ↦ (1/(2γ))·(HXH − ½{H², X}), compressed onto them, and at the Hamiltonian end the slow operators relax under X ↦ 4γ·Σ_l (n_l X n_l − ½{n_l, X}), which is the original dephasing, compressed onto ad_H's kernel; each end keeps its own pointer states, the configurations at the Zeno end and H's eigenstates at the Hamiltonian end, and the other side acts as its dephaser. Recognized afterwards: these are the two regimes of pointer states, the interaction's where it dominates (Zurek) and H's eigenstates where H does (Paz and Zurek, there through a slow environment that leaves the energy eigenstates alone, here through a Markovian dephaser below the level spacings that makes the populations hop among them by W_p, as they hop among the configurations at the Zeno end), here reached by second-order adiabatic elimination at one end and first-order perturbation theory on ad_H's kernel at the other. Both ends carry the global spin rotations, in two different actions: at the Zeno end they act on the populations as on vectors of configurations, the ladder's SU(2), and the generator is itself the ferromagnet, invariant under them for every Δ and on every graph, and on a chain the slowest mode of every block is, at leading order in J/γ, exactly linear in the n_l, the density wave; at the Hamiltonian end of the Heisenberg chain they act by conjugation, H's own symmetry, and dress W_p by Clebsch-Gordan factors, and the slowest mode is near the one linear in H, the energy mode, which at half filling, p = ⌊N/2⌋, overlaps it by 0.79 to 0.94 for N = 4 to 12 (rows E3 and E4 of [`f50_isotropy_and_energy_mode.py`](../../simulations/spectral/f50_isotropy_and_energy_mode.py)) and bounds its height from above only. At both ends the XY chain ties the fillings and the ZZ term prefers the half among the diagonal blocks: at the Zeno end by the detuned hops of (d), at the Hamiltonian end in the reading that the Heisenberg chain's smallest height among the modes that do not oscillate falls toward half filling (row G5 of [`f50_spin_shells.py`](../../simulations/spectral/f50_spin_shells.py)), where the XY chain's is 2N/(N + 1) on every rung, proved, and its slowest mode overall, an oscillating one, stands at 2(N − 1)/(N + 1) in every block alike (row G7, read at N = 4 to 6). The Zeno half is a theorem, its gap on every connected graph (on trees by the leaf cut, beyond them by the route recognized above), its slowest mode on every chain and the rule that picks the filling holding it there; whether the Hamiltonian half's smallest height stays above 1 is the open statement above, and we do not know.

<!-- STAGE 0 SWEEP RECORD for this section (for us, not for the reader)

The sweep for "The Zeno end and the dispersion", Theorem E with its proofs, "Which filling lasts longest" and "The Zeno end and the Hamiltonian end side by side" went to the registry (D6 holds the asymptote, F123 the configuration-graph master equation on the XY chain, derived in its proof by adiabatic elimination, the range over every N and the ferromagnet entering both entries, and F50's, from this paragraph, D6's and F50's for every anisotropy, F152 and [D10](derivations/D10_W1_DISPERSION.md) the single-excitation ferromagnet E_ferro − H₁ = 2J·𝓛 of the coherent (0, 1) block, F148 the spread ΔE_max as the imaginary reach, F126 the exact one-excitation renewal whose diffusive branch is the Haken-Strobl diffusion D = 2J²/Γ, F122 the high-Q compression of PROOF_STRUCTURAL_CEILING, F55 the N + 1 immortal modes and a dose that grows below Q*_gap with no Q → 0 form, F158 the commutant 𝒩 = ker L; beyond those three copies no entry names the Zeno generator at general p a ferromagnet), to `docs/proofs/` (this proof's Step 2 writes H = J Σ(2·SWAP − I) for the commutant only; the Absorption Theorem §4.3 holds the p = 1 path Laplacian and measured the asymptote at N = 2 to 5; PROOF_CODIM1_BY_ADDITIVITY and PROOF_FROZEN_BAND_SO4 hold the ladder Φ and its sl(2) on the XY chain, never read at the Zeno end; PROOF_DIFFUSION_RAYLEIGH_CLOSURE sets the slow density down as the hydrodynamic coordinate; it and PROOF_COHERENCE_HORIZON_SLOPE name the strong-dephasing diffusion Haken-Strobl; PROOF_F1_GENERAL_TOPOLOGY holds the N = 8 gaps of four graphs, which at Q → 0 order by λ₁; PROOF_NODE_PAIR_RESOLVENT declines a comparison with the asymptote of §4.3 for a chain watched at one seat, which the profile form, needing every coherence of the block damped, does not reach either), to `docs/` beyond the proofs ([STERILE_BIRTHCANAL_AND_THE_JUNCTION](../STERILE_BIRTHCANAL_AND_THE_JUNCTION.md), like the F123 proof, PROOF_RING_HANDOVER_SLOPE and the registry's F2b handover line, calls the XY chain's diagonal blocks filling-degenerate at finite Q, measured; WHAT_WE_FOUND lets the band below Q*_gap erode to fractional rates and WEAKNESSES_OPEN_QUESTIONS calls the gap there Zeno-suppressed with no lower bound, both true, now with a closed Q → 0 end; THE_ONE_SQUARE puts the populations and the far end of the palindrome on two opposite edges of its tetrahedron, which R exchanges), to `experiments/` and `hypotheses/` (SURVIVOR_FLIP_AND_REFLECTION_ODD sets the survivor's density down as the lowest Neumann harmonic of the same diffusion; OPERATOR_PAIR_VIEW_COMPARISON joins the p = 1 Neumann profile to F126 and F123; XY_FROZEN_BAND writes the XY block in Hubbard form; VEFFECT_CAVITY_MODES holds E_ferro·Id − H₁ = 2J·𝓛 on every coupling graph and warns that cos(π/(N + 1)) belongs to the adjacency matrix, the XY sibling's answer; CHAIN_GAP_SECTOR_DIAGNOSTIC and F1_DISSIPATION_GAP_PATTERN hold the chain prefactors, read at finite Q, and cite two outside results on this object, Medvedyeva, Essler and Prosen's exact gap of the dephased periodic XX chain, whose coefficient is the ring's Zeno value, and Žnidarič's diffusive N⁻² under local dephasing; GAMMA_AS_BINDING's disproved Zeno-language mechanism concerns per-sector rate sensitivity at finite γ, not this generator; TAU_MAX_SPECTRAL_GAP rejects a formula on the ground that the gap does not move with J above Q*_gap, where its measurements sit, and names D06's asymptote below it; RCPSI_DECOHERENCE_READOUT expects a Zeno turnover, sees none up to Q = 0.1 on its canonical substrate and meets it at four times the coupling as the competition of Zeno and transfer, whose transfer rate this end gives at leading order; CONCENTRATOR_AB_MECHANISM_TEST sees no Zeno turnover either, in its Sum-MI at θ = 1 rad of exchange per step, another observable; no other null result on either end), to `reflections/` (ON_THE_SURVIVAL_OF_THE_INCOMPLETE and ON_THE_ONE_DIAGONAL read the dephaser's kernel, where under strong light the half-filled lasts longest on the uniform Heisenberg chain; at the Zeno end every filling shares the leading rate, so that preference is the ZZ term's at the next order, (d), the selector `felt_time_dimensions` names, the neighbouring ZZ diagonal; ON_THE_ADMIXTURE_AS_LEBENSADER reads this slow mode's 0.275·Q²/N² and the star's 1/N, both measured at finite Q; ON_WHO_WATCHES_WHOM reads watcher and watched as the F1 fold, not as the two ends), to the OpenArcs registry (the retired `felt_time_dimensions` holds this diffusion, with k_min = π/N on the chain and 2π/N on the ring, the chain's c = π²/4 (in the book H = (J/2)(XX + YY) of `IncompletenessSurvivorWitness`), and the statement that c stays XY-identical at low Q, its data in `simulations/results/survivor_scaling/`, where `heisenberg_survivor.csv` reads XY and Heisenberg in every block of the chain at Q = 0.05 against N²(1 − cos(π/N))/2, at N = 4 the values 2.3435 and 2.3426 to 2.3434 against 2.3431: the blindness to Δ and to the filling, measured there and proved here, and the file's split across the fillings at the next order is (d)'s, read above; `survival_incompleteness_mirror` reads the XY chain's c ≈ 2.5 against Heisenberg's 0.55 as a retuned prefactor, which at the Zeno end is the factor 4 between the two books with the finite-Q drift on top, and keeps as records the reasons this section replaces, no spatial dispersion for the star, the incomplete as the survival quantum's reciprocal mirror and the XY ring split by parity at every N; `clock_hand_ladder` places the half-occupied survivor with its Hamiltonian named; `unfalsifiable_verification_gates` records D6's Zeno branch in `verify_derivations.py` as dead code, and rows R8 and Z6 here check that asymptote live; `xxz_axis_handover` carries W_p; `f55_cavity_tier_chain` waits on D6 for F55's tier, its own correction narrowing the question to the bisected Q*_gap, which the gap-threshold paragraph above proves through N = 5, while D6's Q → 0 branch is proved here; `site_resolved_vacuum_block` names the (1, 1) block the Haken-Strobl density block that `Cone.cs` uses and warns that the chain's single-excitation Hamiltonian has the modulus N + 1 on the XY chain and N on the Heisenberg chain, the trap the diffusion mode's wavevector fell into in five places (CAUGHT_ERRORS, 2026-10-08); on the token gap only `zeno_end_live_witness`, this section's own port, retired with `ZenoEndWitness`), to the typed layer (`ExceptionalCouplingWitness` counts the exclusion graph's components by union-find and builds no Laplacian; no claim or witness but this section's `ZenoEndWitness` builds the Zeno generator at general p or its gap, and none W_p at p ≥ 2 (`SeedRungGramWitness` builds the XY chain's p = 1 Gram); `W1Dispersion` and `F2W1DispersionPi2Inheritance` type F2 on the (0, 1) block, the first noting that Δ = 1 is what turns its adjacency matrix into the Laplacian, where the populations need no Δ at all; `DephasingFrontRenewalClaim` and its witness hold F126, whose Haken-Strobl plateau is the p = 1 Zeno end; `SurvivorDiffusionGradientClaim` carries F123's density mode, `SurvivalIncompletenessMirrorClaim` and `IncompletenessSurvivorWitness` the survivor's Q²/N² law; `BlockSpectrumWitness` builds the Heisenberg graph shifted so that its ferromagnetic vacuum sits at 0, for the (0, 1) block, and its (1, 1) node reads one sector in two regimes, the high-Q commutant and the low-Q horizon; `compute/MirrorWorld`'s Renewal adopts F126, its Cone runs the (1, 1) block as an N × N matrix, and its Survivor states (c) and (d) on its own XY chain, every filling tied, and with a ZZ term, the half filling at even N and the central pair at odd N, its SmokeTests computing (d)'s detuning quotients from the configurations), to `fw.Confirmations` (nothing at strong dephasing), `fw` (nothing on Laplacians, exclusion graphs or the Zeno end), the rest of `simulations/` (`felt_time_highn_shapemiss.py` and `felt_time_amplitude_law.py`, F123's verifiers, read the shape-miss's fall with N, the finite-Q dressing, and the end bonds' smallest shift; `absorption_ladder_regimes.py` checks that the Zeno law depends on N; `survivor_particle_hole_mirror.py` runs the XY control whose tie across fillings SURVIVOR_FLIP_AND_REFLECTION_ODD reads, and reads the rings' twofold level and the ring N = 4's mode with the energy mode's populations in the joint sectors of X^⊗N and R; `carbon/incompleteness_survivor.py` reads the XY survivor's sector at finite Q, the chain's a pick from a tie and the odd ring N = 5 past its handover at the band edge, its diagonal blocks tied, `star_frozen_seam.py` the XY star's in the boundary block and `star_survivor_heisenberg.py` the Heisenberg star's block (1, 1) at high Q), the glossary (the word Zeno-suppressed, and ENAQT, transport that dephasing assists up to an optimum, this end lying past it, the detuned hop's Lorentzian being the rate behind that optimum and (d) its Zeno branch; the incoherenton of Haga, Nakagawa, Hamazaki and Ueda, which LITERATURE_REVIEW holds, its zero band the populations this end runs and the one-incoherenton edge at 2γ the band edge that holds the gap above Q*_gap; no store holds a hop rate of this Lorentzian form, the Lorentzians the repo holds being line shapes of other objects, F64's half-width, the Q-peaks of `JwBondQPeakUnified` whose width `W1Dispersion` anchors, the beam profiles OPTICAL_CAVITY_ANALYSIS fits, the super-Lorentzian LITERATURE_REVIEW_2026Q2 weighs and the pair of Lorentzians per emission line that `double_lorentzian_test.py` predicted and did not find, a null result, and the word detuning is F93's too, for a profile of longitudinal fields, the same kind of mismatch, which enters D_V through its differences across the hops, while across the repo a bond detuned is a changed coupling, F160's cracked ring, F157's bonds detuned to zero and `MissingPhaseRelaxationScaleWitness`'s end-detuned hopping, another sense) and CAUGHT_ERRORS (its 2026-08-20 entry names D06 among the statements made at uniform rates without saying so; the asymptote here is stated at uniform rates, with the profile weights beside it). Literature was not searched; the names above came from memory, ours and the reviewers', after the proof, beside those the repo already cites, among them the two on this object above, Zurek's pointer states in STRUCTURAL_CARTOGRAPHY, Plenio and Huelga in the literature review, Anderson's superexchange in EXCHANGE_FROM_V_EFFECT, Haga, Nakagawa, Hamazaki and Ueda's incoherentons in the literature review and the glossary, and Nakajima-Zwanzig in RESONANT_RETURN.
-->

**What sits beside it.** The lift and the ladder Φ are one operator on the populations, its sl(2) restricted there is the ferromagnet's SU(2), and the Zeno end is the large-U limit of XY_FROZEN_BAND's Hubbard form, U = 4γ, its exchange of order J²/U, the second-order elimination that EXCHANGE_FROM_V_EFFECT runs through an energy gap and sets beside Anderson's superexchange, ASYMMETRIC_EXCHANGE_FROM_V_EFFECT with the unequal denominator J_A + J_B that the profile weights |t_b|²/(γ_i + γ_j) mirror, a decay rate here in the gap's place and, by (d), the detuning in it as its imaginary part, Γ + iΔV; none of the three had been read at the Zeno end; F123's slow density and SURVIVOR_FLIP_AND_REFLECTION_ODD's Neumann harmonic are the token gap's lifted mode, assumed there at finite Q, where the profile is dressed, and proved here at the Zeno end; on the XY chain the ladder is injective below half filling (PROOF_CODIM1_BY_ADDITIVITY, injectivity by weight), so each block's spectrum lies in the next one's and the half-filling block holds the slowest rate among the diagonal blocks at every Q, a consequence of that injectivity, while the equality across fillings has the token gap as its Zeno limit and stays measured; D06's asymptote is the Q → 0 value of the two chain prefactors (in their spin book N²(1 − cos(π/N))/4 for gap·N²/(γQ²) and half of it for ⟨n_XY⟩N²/Q², 1.1716, 1.1936, 1.2058 and 0.586, 0.597, 0.603 at N = 4, 5, 6, gate row Z8 printing them beside the finite-Q values), and neither had cited the other; the Heisenberg prefactor's fall below the XY chain's as Q grows is (d)'s at its first step, ⟨n_XY⟩_Heis/⟨n_XY⟩_XY = 1 − δ_p/|λ₀| + O(Q⁴), the hops' own correction being the same with and without the ZZ term, the part of CHAIN_GAP_SECTOR_DIAGNOSTIC's open drift that the ZZ term owns, the XY chain's own drift staying open; PROOF_UNIFORM_LAW's B0, the sector-1 restriction H₁ = (N − 1)·J·Id − 2J·L, is the p = 1 case of the identity L_exclusion = (n_B − H/J)/2; F148's spread is the fastest Zeno population rate in units of J/γ, and F2's slowest frequency the Zeno gap in the same units, one Laplacian running the (0, 1) block and the populations, which ON_THE_REFUND says in words of F126's renewal, the random walk the same wave with a shutter; the Zeno generator is minus the Gram operator of ad_H on the dephaser's kernel, weighted by the inverse rates of the coherences it passes through, so its kernel is F158's commutant 𝒩 = ker L, F55's N + 1 immortal modes of the Heisenberg chain, the N + 1 projectors to which PAIR_BREAKING_AT_THE_HORIZON measures H emptying the I/Z sector, the ferromagnetic multiplet, and the palindrome puts its mirror image at −2σ, on the edge of THE_ONE_SQUARE opposite the populations; XY_FROZEN_BAND's ladder, broken there by the ZZ term and by the ring's wrapped string, commutes with the Zeno generator on every graph and at every Δ, both breaks vanishing at this order; the star's ⟨n_XY⟩ = Q²/4, N-independent, that `felt_time_dimensions` reads as the star breaking the diffusion law is the tree theorem with λ₁ = 1; `BlockSpectrumWitness`'s (1, 1) node reads one sector in two regimes, the high-Q commutant and the low-Q horizon, and the Zeno end is a third point of the same block; ON_THE_FOUR_DIRECTIONS, ON_THE_ADMIXTURE_AS_LEBENSADER and ON_THE_SURVIVAL_OF_THE_INCOMPLETE give the low-Q survivor at half filling the reason (d) proves, the hops the ZZ term detunes where the places grip their neighbours alike, which the XY chain, filling-degenerate at every order by the ladder, does not have, ON_THE_HALF places it there under strong light and calls 2·½ = 1 a rhyme beside the reason, and ON_THE_ONE_DIAGONAL leaves the choice to the Hamiltonian, the uniform Heisenberg chain's half filling under strong light being (d)'s; ON_THE_TWO_COLUMNS reads the staircase W and the three ways it tears, the grip, the hop priced by who lies between and the trip round the ring: where W stands the fillings tie, the grip parts them at (J/γ)⁴ on the chain (orders of the rate over γ), as do the squares of the ring N = 4, the 2 × 3 ladder and K₂,₃, the even ring's trip round at (J/γ)^N and the star's exchange at (J/γ)⁶, while K₂,₄, its ladder failing at the same term, still ties at (J/γ)⁴, and the odd ring's trip round costs nothing, a π flux through it changing no diagonal block's spectrum, the even/odd ring dichotomy that PROOF_STRUCTURAL_CEILING roots in bipartiteness, met here on the Liouvillian; THE_VIEW_ONTO_THE_MEMORY's currency, the bilinear p(1 − p), is here the chance 2ρ(1 − ρ) that a hop's outer neighbours differ, the same function in the opposite role, more of it there letting in light and here slowing the mode, one Bernoulli chance and not one object, the detuned hops are those that change PROTON_WIRE_CROSSING's domain-wall count Σ_b(I − Z_l Z_{l+1})/2, whose populations the mode that overtakes the wave carries, and F123's closure law, the slowest rate moved by a bond's weight in proportion to the square of the density's slope across it, is (d) read the other way round: the detuning lowers each hop's weight by its Lorentzian factor, δ_p is that law summed over the bonds and averaged over the filling, and its sin²(π/N) term is the slope at the end bonds, where the wave lies flattest; F1's square pairs each filling with its mirror, so that the central pair of an odd chain ties, and chooses nothing, the XY chain and the star carrying it too, and the retired `felt_time_dimensions` reads 2·½ = 1 as a checksum that predicts nothing, which the XY chain's tie bears out; THE_STAR_FROZEN_SEAM holds the star's survivor at the boundary at every Q of its sweep, frozen, the commutant in the high-Q limit, and (d) puts the Heisenberg star's there at the Zeno end by the other arms' imbalance, the hops' shared correction read there; PROOF_RING_HANDOVER_SLOPE's (2, 2)/(N − 2, N − 2) doublet of the XY ring at N = 6 near its handover is the even fillings' level, the half filling among them when 4 divides N, parted from the odd fillings' by the wrapped string, which at the Zeno end enters at the order (J/γ)^N on the rings N = 4 and 6 of row Z13; GAMMA_AS_BINDING's sacrifice profile is read in the paragraph on the filling, its numbers standing where its mechanism is superseded; [PROOF_STRUCTURAL_CEILING](PROOF_STRUCTURAL_CEILING.md) computes this Hamiltonian end on XY networks by degenerate perturbation theory at γ ≪ J, and its principal-angle overlaps between the commutant and the populations are, for a simple spectrum, the squared singular values of G behind the σ₂(G) bound above; OPERATOR_PAIR_FLOW_ATLAS reduces its centre-lit chain of three sites to a two-level system with a detuning, a drive and pure dephasing, one detuned hop of (d); and the endpoint count of [F89_SEED_EXISTENCE_REDUCTION](../../experiments/spectral/F89_SEED_EXISTENCE_REDUCTION.md), real modes read at the two ends of its coupling axis with the difference counting what is lost between, is the same two-ended book-keeping as Theorem C's, on another object.

Gate: [`f50_plane_crossing_count.py`](../../simulations/spectral/f50_plane_crossing_count.py), rows R1 to R8, about two minutes, must print "ALL GATES PASS"; the exact rows compare to 0 over ℚ, the float rows state their error model and print the ratio to it, the measured rows print what they measured, and the four controls (the DM term in R1, a dissipator that is not τ-even in R2, the negated Δ cell in R3, the DM flux on the ring in R5) must break their rows.

**Where the exceptions were already standing.** At N = 2 to 5 the chain's smallest exceptional γ/J is the inverse of the Heisenberg spectral-gap threshold Q*_gap(N) of [D06](derivations/D06_SPECTRAL_GAP.md) and the [Absorption Theorem](PROOF_ABSORPTION_THEOREM.md) §4.3, below which some mode decays slower than 2γ: Q*_gap = 1/2, √((1 + √17)/8) = 0.800243, 1/x₀ = 1.342243 with x₀ = 0.7450215 and 1/0.5496469 = 1.819350, the six decimals `absorption_ladder_regimes.py` bisects. At N = 2 this follows from the (1,1) pair by hand; at N = 3, 4, 5 it rests on two routes meeting, the exact root against the spectrum on both sides of it, where for γ just below γ* the gap is 2γ and for γ just above a real mode sits below it, and against the bisected decimals (gate G6). By Theorems A and D of [the count as a plane crossing](#the-count-as-a-plane-crossing) it is a consequence wherever the 2γ regime exists: a gap below 2γ is set by a real mode of a diagonal block, such a mode leaves the half-plane above the line only through a point of E, and the count of modes below the plane is non-decreasing in γ on every graph (Corollary D.2), so the threshold is 1/min E; the regime exists exactly when every block's count is full (Corollary D.3), proved on the chain through N = 5, read in float at N = 6 and at the Hamiltonian end through N = 16; on the uniform XY chain it is proved at every N. So the gap threshold is the largest J/γ at which the F50 count is exceeded on the chain, and it is exact: closed forms at N = 2, 3, at N = 4 the root x₀ of 9x¹² + 132x¹⁰ + 68x⁸ − 1696x⁶ − 2240x⁴ + 1280x² + 256 (x = γ/J), and at N = 5 an algebraic number of degree 48 from the (2, 2) block. The event is the Heisenberg chain's handover: [HandoverFloorClaim](../../compute/RCPsiSquared.Diagnostics/Foundation/HandoverFloorClaim.cs) types it for the XY chain, a diagonal survivor whose light content rises until it meets the F50 floor ⟨n_XY⟩ = 1, and the [glossary](../GLOSSARY.md) reads the XY gap threshold as that handover. Since the theorem holds verbatim for XY, the XY ring's handover of [PROOF_RING_HANDOVER_SLOPE](PROOF_RING_HANDOVER_SLOPE.md), a real mode of the (2, 2) doublet reaching the floor (at Qq = √3 to leading order, in that proof's convention), is a point of the XY ring's exceptional set. At N = 3 the exceptions reach the registry's F33: the chain's rungs −2γ and −4γ hold 14 eigenvalues at every coupling sampled and 16 at the two points of E(3, chain) (the oscillating modes on those rungs lie outside the theorem, so the 14 elsewhere is measured). At N = 2 the same point is the coherence horizon's exceptional point Q*(2) = 1 in the carrier convention ([CoherenceHorizonClaim](../../compute/RCPsiSquared.Core/Symmetry/CoherenceHorizonClaim.cs), the F2b corollary), whose double root sits on the line. One rung up, on the XY chain at the frozen root −4γ̄, [THE_EXCEPTIONAL_COUPLINGS](../../experiments/spectral/THE_EXCEPTIONAL_COUPLINGS.md) and [PROOF_FROZEN_BAND_SO4](PROOF_FROZEN_BAND_SO4.md) Proposition 5.3 hold a result of the same shape, a count exact off a finite, non-empty set of couplings by a pencil argument, with the extra modes on the diagonal blocks. There a mode freezes onto the root; here a mode crosses the line.

<!-- STAGE 0 SWEEP RECORD for this section (for us, not for the reader)

The sweep for this section went to the F50 entry and the D6 and F2b entries of the registry, this proof, the Absorption Theorem, D06, PROOF_CHAIN_GAP_DOMINANCE, PROOF_R90_FROZEN_DIVISOR, `experiments/spectral/DEGENERACY_PALINDROME.md` (whose equality criterion, d_real(k) = c_k exactly when every real eigenvector on the line has pure weight, is the general form of this fence), the glossary's Q table, the OpenArcs registry (the arc `site_resolved_vacuum_block` asked for this converse fence), `docs/CAUGHT_ERRORS.md`, `fw.Confirmations` (the XY chain's N = 3 exceptional point at Q*(3) = √2, a defective double root on −2γ in the (1,1) block: by the remark on XY above, a point of the XY chain's exceptional set, and the one a hardware entry names, though the flight did not resolve it), the typed claims F50, CoherenceHorizon, HandoverFloor and AbsorptionTheorem, the witnesses CoherenceHorizonWitness and IncompletenessSurvivorWitness, the F33 entry and claim, `experiments/spectral/THE_EXCEPTIONAL_COUPLINGS.md`, `experiments/spectral/WEIGHT2_KERNEL.md`, PROOF_FROZEN_BAND_SO4, PROOF_RING_HANDOVER_SLOPE, MirrorWorld's Formulas, and the F50 tests and scripts. The N = 2 pair on the line stood in the F50 entry and in the OpenArcs arc, not read as a failure of the count; the C# F50 tests pin it and the N = 3 point γ/J = √3; the gap threshold had no closed form. Checked for adjacency: the gap threshold, the handover (chain and XY ring), the coherence horizon at N = 2, F33's rung multiplicities and the frozen band's exceptional couplings are the results about the same object or the same shape, and none cited F50's count beside them.
-->

## The centre rung at N = 4

At the centre rung k = N/2 = 2 the argument of [the count at exceptional couplings](#the-count-at-exceptional-couplings) fences nothing in the blocks with cells on the rung, and at N = 4 the block (2, 2) is such a block: its cells sit at Hamming 0, 2 and 4, and the middle ones are exactly on the line Re λ = −4γ. This section locates the real eigenvalue −4γ in the X^⊗N-odd half of that block on every graph whose Hamiltonian is real, number-conserving and invariant under the global flip X^⊗N (XXZ on any bonds) and satisfies one spectral condition, and in the whole block on the XXZ chain for Δ ∉ {0, ±1}; the X^⊗N-even half it counts on every such graph, without the spectral condition, through H's commutant, which places the weight-mixing mode beside T₂.

<!-- STAGE 0 SWEEP RECORD for this section (for us, not for the reader)

The sweep for this section went to the registry (F50 and the k = 1 fence; F19, whose fragile bridge splits the same block into spin-flip halves under gain and loss rather than dephasing), to this proof (the fence above, E₂ from the blocks (1, 2) and (2, 3) only, Lemmas 1 and 3, Theorem C's Hamiltonian end, the dephasing compressed onto the populations of H's eigenstates at first order, and the sector's spin structure, whose shell sums T_s commute with H at Δ = 1), to [PROOF_STRUCTURAL_CEILING](PROOF_STRUCTURAL_CEILING.md) (the same first-order compression onto each eigenspace of ad_H, read as rates), to [PROOF_UNIFORM_LAW](PROOF_UNIFORM_LAW.md) (Lemma A1: every orbit sum T_s of a joint-popcount block commutes with every SU(2)-invariant H, so at uniform rates and Δ = 1 the sum T₂ of the Hamming-2 cells is a −4γ mode of every block (p, q) with p = q or |p − q| = 2 that has such cells), to [PROOF_R90_FROZEN_DIVISOR](PROOF_R90_FROZEN_DIVISOR.md) (Lemma 6 on the corner blocks; §5, whose census on a non-uniform locus profile finds nothing frozen in (2, 2) at N = 4), to [PROOF_FROZEN_BAND_SO4](PROOF_FROZEN_BAND_SO4.md) (on the open XY chain the frozen band |p − q| ∈ {0, 2} contains (2, 2), with a floor of ⌊N/2⌋ = 2 modes at −4γ̄ at every coupling), to [PROOF_RING_GAP_DOMINANCE](PROOF_RING_GAP_DOMINANCE.md) (the XY ring's (2, 2) exceptional point is on the rung −2γ, not −4γ), to `experiments/` ([DEGENERACY_PALINDROME](../../experiments/spectral/DEGENERACY_PALINDROME.md#a-lower-bound-at-every-k-and-the-chains-commutant-counts) and [WEIGHT2_KERNEL](../../experiments/spectral/WEIGHT2_KERNEL.md): one weight-mixing real mode in the chain's (2, 2) at generic coupling, counted and not explained; [XY_FROZEN_BAND](../../experiments/spectral/XY_FROZEN_BAND.md): (2, 2) multiplicities 2 on the XY chain and 0 on Heisenberg, on non-uniform locus profiles; [THE_PAIRING_CONDITION](../../experiments/mirror/THE_PAIRING_CONDITION.md): the one-sided flip ρ ↦ X^⊗N·ρ on the same block, a Krein form for complex modes), to [The One Square](../THE_ONE_SQUARE.md) §9 (the same E₂), to the OpenArcs registry, `fw.Confirmations`, the glossary and `docs/CAUGHT_ERRORS.md` (nothing on this block at −4γ), and to the typed layer (`ExceptionalCouplingSetClaim` fences k = 1 only; `FrozenDivisorWitness` reads (2, 2) as a control on a non-uniform locus profile; MirrorWorld's `Divisor` corners are the (1, 1)-type blocks). The stores held −4γ in this block on the XY chain, as the frozen band, and at Δ = 1 as the orbit sum T₂; none held the construction below or why the weight-mixing mode is there, and a search of every markdown file for singular pencils, Kronecker minimal indices and Wong sequences found nothing under those names (the pencils of the same kind the repo holds are named after the result), and a search of the tracked files for the eight real couplings below, also rescaled by 2, 4, ½ and as J/γ, found nothing outside numeric data files. Checked for adjacency: the weight-mixing mode of DEGENERACY_PALINDROME against the X^⊗N-even half here (located and accounted for below); Theorem C's Hamiltonian end against the X-even half (the same compression, which there leaves a height on the plane undecided and here is exact); the zeros of R90 §5 and XY_FROZEN_BAND for Heisenberg against the two modes the uniform chain carries (profile readings, not in conflict: the uniform point is on the locus, the censuses ran off it); the frozen band against the factor Δ⁴ below; the flips of F19 and THE_PAIRING_CONDITION against the one used here, which acts on ket and bra together.
-->

Throughout, J = 1 sets the unit (non-uniform couplings are multiples of it), Δ is the XXZ anisotropy (not Lemma 3's 2·Hamming − 2), and T₄ = B + 4γ on the block (2, 2), with B = −iA + γD as above, so the block reaches the rung where T₄ is singular. The flip X: |x⟩⟨y| ↦ |x̄⟩⟨ȳ| maps the block to itself, commutes with A when H commutes with X^⊗N, and keeps every Hamming distance, so T₄ splits into an X-even and an X-odd half.

**Proposition (the X-odd half is a Green's matrix).** The six popcount-2 states form three complementary pairs {x_i, x̄_i}; put a_i = (x_i + x̄_i)/√2 and b_i = (x_i − x̄_i)/√2, so that 𝓔 = span{a_i} and 𝓞 = span{b_i} are the X-even and X-odd states and H restricts to real symmetric 3 × 3 matrices h_𝓔 and h_𝓞. Call |a_i⟩⟨b_i| and |b_i⟩⟨a_i| the pair operators; each is a combination of four cells |x⟩⟨y|. If h_𝓔 and h_𝓞 share no eigenvalue, the Sylvester operator 𝒮(U) (not Lemma 3's Schur complement S) = h_𝓔·U − U·h_𝓞 on 3 × 3 matrices is invertible and

    det T₄,odd = (det 𝒮)² · det(I − 16γ²𝒢²),

    𝒢_ji = [𝒮⁻¹(|a_i⟩⟨b_i|)]_(a_j, b_j) = Σ_{m, ν} ⟨a_j|m⟩⟨m|a_i⟩⟨b_i|ν⟩⟨ν|b_j⟩ / (E_m − ε_ν),

with m, E_m the eigenpairs of h_𝓔 and ν, ε_ν those of h_𝓞. 𝒢, the Green's matrix, is real symmetric, so the X-odd half reaches −4γ exactly at γ = 1/(4|ω|) for the nonzero eigenvalues ω of 𝒢, the order of each such root being the number of eigenvalues of 𝒢 of that modulus: at most three points, and never at every coupling.

*Proof.* The X-odd operators are U + V with U = Σ U_ij |a_i⟩⟨b_j| and V = Σ V_ij |b_i⟩⟨a_j|. The commutator acts as −i[H, U] = −i𝒮(U) and −i[H, V] = −i(h_𝓞·V − V·h_𝓔) = i·𝒮(Vᵀ)ᵀ, both restrictions being symmetric. A cell |a_i⟩⟨b_j| with i ≠ j is a combination of |x⟩⟨y| with x and y from different pairs, at Hamming 2, where the shifted dephasing γD + 4γ vanishes. The pair operators are what the dephasing sees: |a_i⟩⟨b_i| + |b_i⟩⟨a_i| = |x_i⟩⟨x_i| − |x̄_i⟩⟨x̄_i| is a difference of populations, shifted by +4γ, and |b_i⟩⟨a_i| − |a_i⟩⟨b_i| = |x_i⟩⟨x̄_i| − |x̄_i⟩⟨x_i| a difference of far coherences at Hamming 4, shifted by −4γ, so on the coordinates (U_ii, V_ii) the dephasing is the swap with weight 4γ. Hence T₄,odd = 𝔸 + 4γ·𝒫 with 𝔸 = (−i𝒮) ⊕ (V ↦ i𝒮(Vᵀ)ᵀ) and 𝒫 the rank-6 swap of the pair coordinates (not the populations P). det 𝔸 = (−i)⁹·i⁹·(det 𝒮)² = (det 𝒮)², the transpose entering the second factor twice; 𝔸⁻¹ sends the unit at U_ii to i𝒮⁻¹(|a_i⟩⟨b_i|), whose pair coordinates are iG_ji, and the unit at V_ii to a V whose pair coordinates are −iG_ji. The determinant lemma leaves det 𝔸 · det[[I, −4iγ𝒢], [4iγ𝒢, I]] = (det 𝒮)² det(I − 16γ²𝒢²). The spectral form of 𝒢 follows from 𝒮⁻¹ on the eigenbases, and its symmetry from their reality. ∎

This is the rung-2 counterpart of Lemma 3: there the coherences were eliminated onto the populations, here the whole X-odd half is eliminated onto its pair operators. For a single pair, 𝒢 a number ω, the reduced matrix on the population difference and its far coherence is [[4γ, i/ω], [i/ω, −4γ]], singular where 16γ² = 1/ω². Gate [`f50_centre_rung_green.py`](../../simulations/spectral/f50_centre_rung_green.py), rows C1 and C2: the identity holds as a polynomial in γ, constant included, on the chain at Δ = 1, ½, 2, 3, on the chain with couplings (1, 3/5, 7/5), on five random bonds and on the star, and a dephasing shift on an X-symmetric quadruple of off-pair operators breaks it. The N = 4 ring is outside the hypothesis: there h_𝓔 and h_𝓞 share the eigenvalue 0 and 𝒮 is singular (row C2, at Δ = 1 and ½).

**The XXZ chain.** Here det 𝒮 = 32768·Δ, so the hypothesis holds at every Δ ≠ 0 (row C3). The state |0110⟩ − |1001⟩, which is √2·b_i for its pair, is an eigenvector of H at −Δ: both configurations meet the same two neighbours |1010⟩ and |0101⟩ through the outer bonds, with the same Ising energy. Under the chain reflection the pair operators split one plus two. With a the partner of that b, the first gives 𝒢₊ = ⟨a|(h_𝓔 + Δ)⁻¹|a⟩, where h_𝓔 = [[−Δ, 4, 0], [4, −3Δ, 2], [0, 2, Δ]] on the basis a, (|1010⟩ + |0101⟩)/√2, (|1100⟩ + |0011⟩)/√2. For Δ > 0,

    𝒢₊ = (1 + Δ²)/(8Δ),    γ* = 2Δ/(1 + Δ²)·J,    1 − γ*/J = (Δ − 1)²/(1 + Δ²).

The point from this cell lies at or below γ = J, at J only at Δ = 1, where it touches J with zero slope in Δ. The other two cells give 𝒢₋ = (Δ/8)·[[−1, 1], [1, 4Δ² − 5]], whose points are the positive roots u = (γ/J)² of Δ⁴(Δ² − 1)²u² − Δ²(4Δ⁴ − 10Δ² + 7)u + 1 (at Δ = ½: γ/J = 0.929633 and 5.737034 beside γ* = 0.8; at Δ = 2: 0.090230 and 0.923564). At Δ = 1 the quadratic falls to the linear 1 − u: 𝒢₋ has rank one with eigenvalue −¼, and its point is again γ = J. So on the isotropic chain the X-odd half reaches −4γ once, at γ = J, with a root of order two and a two-dimensional kernel there (rows C3 and C5: the determinant of T₄,odd equals the product of the two closed forms up to a constant, identically in Δ and γ, and the nullity is exact over ℚ(i) at Δ = 1, γ = 1 and at Δ = ½, γ = 4/5).

The coincidence at Δ = 1 is not forced by the spin-rotation symmetry, which every graph has at Δ = 1. On the chain (1, r, 1) at Δ = 1, reflection and SU(2) both kept, the eigenvalues of 𝒢 are 0, r/(4(2 − r)) and −(r² − 2r + 2)/(4r), whose moduli agree at r = 1 and at the real root r₀ = 3.658967 of r³ − 5r² + 6r − 4 and at no other r > 0 with r ≠ 2, where 𝒮 is singular (row C6); the couplings (1, 3/5, 7/5) and the random bonds at Δ = 1 show no doubled modulus at all (row C2). The doubled point on the chain is two eigenvalue moduli of 𝒢 crossing as functions of r. On the star, run at Δ = ½ only, 𝒢 has the eigenvalue ¼ twice and −⅛ once (row C2), so there the points are γ = J, of order two, and γ = 2J; the star's three leaves are interchangeable, and whether that forces the double eigenvalue is not checked here.

**The X-even half of the chain.** Its determinant is c·Δ⁴(Δ² − 1)²(Δ² + 1)²γ⁶ with a nonzero constant c, identically in Δ and γ (row C4). For Δ ∉ {0, ±1} it never vanishes at γ > 0, so there every point at which the chain's block (2, 2) holds −4γ is a point of the proposition, read off 𝒢. At Δ = 0 the factor Δ⁴ meets the frozen band of PROOF_FROZEN_BAND_SO4, whose floor puts at least two modes at −4γ in (2, 2) at every coupling. At Δ = 1 the X-even half has rank 16 of 18 over ℚ(i)(γ), so at every γ the block holds −4γ at least twice and at generic γ exactly twice: the orbit sum T₂ of Lemma A1, of pure weight 2 and in the kernel at every γ, and a second mode, which mixes weights, while the X-odd half holds none there (row C7, exact at γ = 2/3 and 7/5). The mixing mode is the one by which d_real(2) = 14 exceeds the commutant count c_2 = 13 in [DEGENERACY_PALINDROME](../../experiments/spectral/DEGENERACY_PALINDROME.md#a-lower-bound-at-every-k-and-the-chains-commutant-counts). Why it is there is the content of the next proposition, which counts the X-even half on every graph of this section.

**Proposition (the X-even half is the dephasing compressed onto the commutant).** The X-even operators are |𝓔⟩⟨𝓔| ⊕ |𝓞⟩⟨𝓞|. Let 𝒞_𝓔 and 𝒞_𝓞 be the real 3 × 3 matrices commuting with h_𝓔 and with h_𝓞, of dimensions c_𝓔 and c_𝓞 (the sums of the squared multiplicities of the eigenvalues). The pair diagonal δ(C) ∈ ℝ³ of C is its diagonal in the basis a_i for C ∈ 𝒞_𝓔 and in the basis b_i for C ∈ 𝒞_𝓞; Λ_𝓔 and Λ_𝓞 ⊆ ℝ³ are the pair diagonals the two commutants reach, and 𝔯 is the rank of the pairing (C, C′) ↦ δ(C)·δ(C′) between 𝒞_𝓔 and 𝒞_𝓞. Then the X-even half holds −4γ with nullity

    (c_𝓔 − 𝔯) + (c_𝓞 − 𝔯)

at all but finitely many γ, and at least that at every γ, spanned by modes C + γC′ with C ∈ 𝒞_𝓔 ⊕ 𝒞_𝓞 and C′ on cells at Hamming 2. Of these, (c_𝓔 − dim Λ_𝓔) + (c_𝓞 − dim Λ_𝓞) are of pure weight 2, the commutant elements with zero pair diagonal; the remaining dim(Λ_𝓔 ∩ Λ_𝓞^⊥) + dim(Λ_𝓞 ∩ Λ_𝓔^⊥) mix weights, each a commutant element on one side whose pair diagonal is orthogonal to every pair diagonal the other side reaches.

*Proof.* On the X-even half A acts as [h_𝓔, ·] ⊕ [h_𝓞, ·], Hermitian with kernel 𝒞_𝓔 ⊕ 𝒞_𝓞. The shifted dephasing D + 4 vanishes on |a_i⟩⟨a_j| and |b_i⟩⟨b_j| with i ≠ j, which are combinations of cells at Hamming 2, and it exchanges the pair diagonals: |a_i⟩⟨a_i| and |b_i⟩⟨b_i| are half the populations of x_i and x̄_i plus or minus half their far coherences, which D + 4 multiplies by +4 and −4, so (D + 4)|a_i⟩⟨a_i| = 4|b_i⟩⟨b_i| and (D + 4)|b_i⟩⟨b_i| = 4|a_i⟩⟨a_i|. The compression of D + 4 onto ker A therefore couples 𝒞_𝓔 only to 𝒞_𝓞, through 4δ(C)·δ(C′), and its nullity is (c_𝓔 − 𝔯) + (c_𝓞 − 𝔯). Upper bound: −iA is normal, so by Kato's reduction for a semisimple eigenvalue the eigenvalues of T₄ = −iA + γ(D + 4) near 0 are γ times an eigenvalue of this real symmetric compression, plus o(γ), with multiplicity; those from a nonzero eigenvalue are nonzero for small γ ≠ 0, so there the algebraic, and with it the geometric, multiplicity of 0 is at most the compression's nullity, and the nullity of T₄, a matrix polynomial in γ, takes its small-γ generic value at all but finitely many γ. Lower bound: take C ∈ 𝒞_𝓔 with δ(C) ⊥ Λ_𝓞 (for C ∈ 𝒞_𝓞 exchange the sides). Then 𝔇 = (D + 4)C = 4Σ δ_i(C)|b_i⟩⟨b_i| is orthogonal to 𝒞_𝓞, hence in the image of [h_𝓞, ·], and C′ with C′_νν′ = −i𝔇_νν′/(ε_ν − ε_ν′) for ε_ν ≠ ε_ν′ and 0 otherwise, in the real eigenbasis ν of h_𝓞, solves i[h_𝓞, C′] = 𝔇. 𝔇 is real symmetric and the denominators are odd under ν ↔ ν′, so C′ is i times a real antisymmetric matrix, in this basis and in the real basis b_i alike: its pair diagonal vanishes, all its cells are at Hamming 2, and (D + 4)C′ = 0. Hence T₄(C + γC′) = −i[H, C] + γ(𝔇 − i[H, C′]) = 0 at every γ. C′ vanishes between equal energies, so it is orthogonal to ker A, and the projection onto ker A sends C + γC′ to C; the modes, one for each element of the compression's kernel, are therefore independent at every γ. A mode of pure weight 2 has (D + 4)v = 0 and so [H, v] = 0, whatever γ: the pure count holds at every γ. ∎

On the chain, where the spectra are simple and the commutant is spanned by the populations of the eigenstates, the compression is 4(W₂ − 1) with W_p of the Hamiltonian end above, and its kernel is the eigenspace of W₂ at 1, the limiting height 2. There first order leaves a height on the plane, height 1, undecided; at the centre rung of N = 4 every element of the kernel at height 2 is a mode at −4γ at every coupling, the correction C′ already sitting on rung cells. On the chain at Δ = 1, T₂ lies in 𝒞_𝓔 (its |𝓞⟩⟨𝓞| part vanishes) with zero pair diagonal, so dim Λ_𝓔 = 2 (the spectra are simple, so the commutants are spanned by 1, h and h², and the pair diagonals of these have determinant 16Δ(Δ² − 1) on the 𝓔 side and 16Δ(Δ² + 1) on the 𝓞 side), while Λ_𝓞 is all of ℝ³. So 𝔯 = 2, and the partner of T₂ is C = P_𝓞 − 3|b₃⟩⟨b₃|, with b₃ ∝ |0110⟩ − |1001⟩ the eigenvector at −Δ above and P_𝓞 the projector onto 𝓞: its pair diagonal, −2 on the pair of b₃ and 1 on the other two, is the direction orthogonal to Λ_𝓔. The weight-mixing mode is T₂'s partner: T₂ costs 𝒞_𝓔 one direction of reach, the missing direction is that pair diagonal, and 𝒞_𝓞, which reaches all of ℝ³, holds the element that lands on it. In general the mixing count is at least |dim Λ_𝓔 − dim Λ_𝓞|. The proposition needs no spectral hypothesis, so it also covers the ring: at Δ = 1 and ½, c_𝓔 = 3, c_𝓞 = 5, 𝔯 = 2, four modes, three of pure weight 2 and one mixing, and at Δ = 1 the whole block (2, 2) holds these four and nothing in its X-odd half, so the ring's one mode beyond its weight-2 commutant count (23 against d_real(2) = 24) is this partner too. The star and the complete graph hold four and eight modes, all of pure weight 2, and the chain at Δ = 0 two, both pure, the floor of the frozen band. Row C8 checks the count and its pure part exactly at γ = 2/3 and 7/5 on the chain at Δ = 1, ½ and 0 and on the chain (1, 3/5, 7/5), six random bonds, the star, the ring and the complete graph at Δ = 1 and ½, the ring's whole block, and the chain's partner C + γC′ at symbolic γ.

The off-diagonal shape is a move of [the cube](../THE_ONE_SQUARE.md#9-the-moves-and-the-two-questions): R, the right multiplication by X^⊗N (not Theorem B's R(γ)), fixes |𝓔⟩⟨𝓔| and negates |𝓞⟩⟨𝓞|, keeps A because H commutes with X^⊗N, and reflects the shifted dephasing, D + 4 ↦ −(D + 4), since it sends a cell at Hamming h to one at N − h. None of this needs N = 4. In the block (N/2, N/2) at every even N, R keeps A and reflects D + N, so the compression of D + N onto H's commutant pairs the R-even part only with the R-odd part, and the upper-bound half of the proof gives: at all but finitely many γ the block holds −Nγ at most as often as that compression's nullity. What N = 4 adds is the lift, D + 4 vanishing off the pair diagonal so that C′ ends on rung cells; at N = 8, with cells on both sides of the rung, the correction need not stop after one step. On the N = 8 chain at Δ = 1 the bound is 2. The restrictions of H to the 35 X-even and the 35 X-odd states of popcount 4 have simple spectra and no common eigenvalue, so the commutant is spanned by their powers, and the 𝓔–𝓞 matrix of D + 8 between the two power bases has rank 34 modulo two primes; over ℚ it is then exactly 34, since the orbit sum of the block's Hamming-4 cells (Lemma A1's T_s at s = 4, the block's weight-4 commutant) lies in the kernel (row C9). DEGENERACY_PALINDROME measures 2 on that line: the orbit sum and one more mode, so the bound is met. At N = 6 the block (3, 3) has no cell on its centre rung and reaches it only at finitely many couplings, by the count above; its X-odd half reaches it at no fewer than ten of them, counted with multiplicity, on every graph where 𝒮 below is invertible (the signature count further down).

The second mode at N = 8 exists at every γ, for a reason the cube supplies, and it can be taken as a polynomial in γ. Here, on the chain at Δ = 1, 𝓔 and 𝓞 are the spans of the 35 X-even and the 35 X-odd states of popcount 4, 𝒞_𝓞 is H's commutant on 𝓞 (35 dimensions), the rung cells are the cells at Hamming distance 4, where D + 8 vanishes, and the X-even half of the block, |𝓔⟩⟨𝓔| ⊕ |𝓞⟩⟨𝓞|, holds both modes. Transposition followed by R anticommutes with A (transposition does) and with D + 8 (R does), and on the X-even half it squares to 1, so it splits that half in two: its −1 eigenspace is the symmetric operators on |𝓞⟩⟨𝓞| with the antisymmetric ones on |𝓔⟩⟨𝓔| (630 and 595 dimensions), its +1 eigenspace the same with 𝓔 and 𝓞 exchanged, and the pencil −iA + γ(D + 8) maps each into the other. The orbit sum lies in the +1 eigenspace and is orthogonal to the range of both A and D + 8 on the −1 eigenspace; so the pencil from the −1 eigenspace to the +1 eigenspace, 1225 dimensions to 1225, has a left null vector at every γ, is singular, and holds a mode at every γ, exactly. By Kronecker's theory of singular pencils that mode is a polynomial in γ, a chain v₀, …, v_ε with A v₀ = 0, iA v_k = (D + 8) v_{k−1} and (D + 8) v_ε = 0. Since A and D + 8 are real, v_k = i^k w_k with w_k real, on |𝓞⟩⟨𝓞| at even k and on |𝓔⟩⟨𝓔| at odd k: the chain starts in 𝒞_𝓞 and ends on the rung cells. At N = 4 it is C + γC′, ε = 1.

At N = 8 the chain is long. In the real form A + μ(D + 8), μ = iγ, in which every modular computation runs, it first closes at ε = 267 modulo two primes, and the kernels computed directly at μ = 1, …, 600 modulo one prime give the same degree (a reduction modulo a prime can only shorten the chain, so over ℚ ε ≥ 267, with equality unless both primes are bad for this pencil). A bordered determinant of the pencil, modulo one prime, has degree 565 and the root μ = 0 with multiplicity 34, the dimension of 𝒞_𝓞 less the mode; that it is not identically zero shows the pencil has rank one less than full. Its adjugate is then a scalar polynomial c times the mode times the left null vector, and that vector is the constant orbit sum, so for a generic border the bordered determinant's degree is 267, from the border's functional on the mode, which does not vanish at μ = 0, plus the degree of c. That leaves 264 roots μ ≠ 0, complex ones included and counted with multiplicity, where the pencil holds at least one more mode, exact unless that prime is bad for this pencil. Scaled once more by i on the |𝓔⟩⟨𝓔| side, the pencil is real in γ itself, and in floating point it drops rank at ±γ for eight couplings: γ ≈ 0.099186, 0.282490, 0.624282, 0.784448, 0.873035, 1.334206, 1.518087 and 6.551270. They are sixteen of the 298 roots that two random borders share (the shared roots match to 3·10⁻¹⁴, the others come no closer than 3·10⁻⁴); QZ returns these sixteen with imaginary part exactly 0 and every other nonzero shared root at least a tenth of its modulus off the axis, and the singular values of the full block (4, 4) confirm each of the eight. No independent route searches for a ninth. The pencil from the +1 eigenspace to the −1 eigenspace is the transpose of this one, since A and D + 8 are real and symmetric, and has the same finite eigenvalues, so at each of these couplings both eigenspaces gain a mode: the full block holds −8γ four times there, the X-odd half adding none. The two new modes mix weights, since a mode of pure weight 4 at −8γ commutes with H and would be a mode at −8γ at every γ. At 0.099186, 0.873035 and 6.551270 an oscillating pair with real part −8γ reaches zero frequency; at the other five a real palindromic pair −8γ ± r reaches −8γ. In both, the pair grows linearly off the coupling, read on one side, where an exceptional point would grow as a square root: these are crossings. Why the chain is this long is open.

The X-odd half is read by the proposition's elimination, which needs N = 4 only for its last step. In the block (N/2, N/2) at any even N, with 𝓔 and 𝓞 the spans of the X-even and X-odd states of popcount N/2 and h_𝓔, h_𝓞 the restrictions of H to them, write the X-odd operators as U on |𝓔⟩⟨𝓞| and V on |𝓞⟩⟨𝓔|. A keeps each side, acting on U by the Sylvester operator 𝒮(U) = h_𝓔·U − U·h_𝓞; R is −1 on |𝓔⟩⟨𝓞| and +1 on |𝓞⟩⟨𝓔|, keeps A and reflects D + N, so D + N maps each side to the other; and the transposition t carries one side onto the other, carrying A on one side to minus A on the other and D + N to itself. Where h_𝓔 and h_𝓞 share no eigenvalue, eliminating U leaves the X-odd half singular exactly at γ = 1/|ω| for the real nonzero eigenvalues ω of 𝒢 = t·𝒮⁻¹·(D + N), taken from |𝓞⟩⟨𝓔| to itself; a non-real ω gives no real coupling. At N = 4 the dephasing reaches only the pair operators and 𝒢 reduces to the 3 × 3 Green's matrix of the proposition, its nonzero eigenvalues four times as large (the proposition reads γ = 1/(4|ω|)): the point γ = J, twice. At N = 8 on the chain at Δ = 1, where h_𝓔 and h_𝓞 share no eigenvalue (above), D + 8 has rank 595 from one side to the other, and 𝒢 has 566 nonzero eigenvalues, multiplicity counted; both are ranks modulo two primes, hence lower bounds over ℚ that are exact unless both primes are bad, and floating point reads the same 566 across a gap of eleven decades. 48 of them are real and give 48 distinct couplings, so the X-odd half holds −8γ at 48 couplings, from γ ≈ 0.041106 to γ ≈ 65.480415, none of them among the eight of the X-even half. The chain's reflection commutes with 𝒢 and splits the 48 into 24 and 24. The non-real eigenvalue nearest the axis lies 7·10⁻⁴ of its modulus off it and is genuinely non-real: the smallest singular value found along real γ near it is 1.3·10⁻⁶, eight decades above rounding.

Where the X-even half's eight are crossings, the X-odd half's 48 are exceptional points. Transposition followed by R, σ(ρ) = ρᵀ·X^⊗N, carries the half's −iA + γ(D + 8) to its negative (t sends A to −A and keeps D + 8, R keeps A and sends D + 8 to its negative), so the eigenvalues about −8γ come in pairs ±μ, and since the half has even dimension its characteristic polynomial is even: at a coupling the eigenvalue −8γ has even algebraic multiplicity. The gate measures the kernel one-dimensional at each of the 48, so each is a Jordan block, one mode on an exceptional point, and the spectrum gives its size as two: the pair sits at the square-root rounding scale, five decades and more above where a semisimple double zero would split, the third eigenvalue three decades and more above the pair, and μ grows as the square root of the distance to the coupling, μ² real and changing sign there, a real palindromic pair −8γ ± r on one side and an oscillating pair −8γ ± iν on the other. The same σ acts on the X-even half (above), where it squares to +1 and the couplings carry a two-dimensional kernel; on the X-odd half it squares to −1. At N = 4 the chain at Δ = 1 shows the shape twice over: at γ = J two pairs meet at once (the kernel two-dimensional, two Jordan blocks), one real below J and oscillating above, the other the reverse. These are read on the half as constructed above, which the generator built from the cells of the block (4, 4) and projected onto it reproduces exactly. So the block (4, 4) holds −8γ as one more mode at each of these 48 couplings, an exceptional point, as it holds two more modes at the X-even half's eight, crossings.

How many of the 48 are forced is counted by the transpose, as in Theorem D, here as a lower bound rather than an identity. Choose one representative x_i from each complementary pair {x_i, x̄_i} of popcount-N/2 states, i = 1, …, C(N, N/2)/2, and write e_i = (x_i + x̄_i)/√2 and o_i = (x_i − x̄_i)/√2 for the resulting bases of 𝓔 and 𝓞 (at N = 4 the a_i and b_i of the proposition). The transpose maps the X-odd half to itself, exchanging its two sides, and carried through the elimination of U, with 𝒮 invertible as there, it gives two real symmetric forms on |𝓞⟩⟨𝓔|: 𝒮′ = t𝒮t, symmetric because h_𝓔 and h_𝓞 are, and 𝓜 = t(D + N). Then 𝒢 = 𝒮′⁻¹𝓜, and 𝒢 is self-adjoint for both forms, since 𝒮′𝒢 = 𝓜 and 𝓜𝒢 = 𝓜𝒮′⁻¹𝓜 are symmetric. The second form does not see H. The operator |o_i⟩⟨e_j| has its four cells at Hamming distances d_ij and N − d_ij, with d_ij that of x_i and x_j, so the dephasing sends it to β_ij|e_i⟩⟨o_j| with β_ij = N − 2d_ij (another choice of representative flips the signs of β_ij and of o_j together), and 𝓜 is the pair form V ↦ Σ_ij β_ij V_ij V_ji. Its C(N, N/2)/2 diagonal terms carry β_ii = N; each pair i < j with β_ij ≠ 0 is hyperbolic, one positive and one negative square; each pair with β_ij = 0, a cell on the rung, gives two zeros. So sig 𝓜 = C(N, N/2)/2 on every graph of this section. The root subspaces of 𝒢 are 𝒮′-orthogonal, hence 𝓜-orthogonal, except that those of a conjugate pair are paired with each other, and as in the proof of Theorem D each of the two is isotropic for both forms, so their sum carries signature zero. A real eigenvalue ω ≠ 0 contributes at most its algebraic multiplicity, and a simple one contributes its 𝓜-sign, the sign of vᵀ𝓜v = ω·vᵀ𝒮′v on its eigenvector v (Theorem D's sign characteristic, read with 𝓜). So 𝒢 has at least C(N, N/2)/2 − 𝔰₀ real nonzero eigenvalues, multiplicity counted, with 𝔰₀ the signature of 𝓜 on the root subspace of 𝒢 at 0. Each is a root, at γ = 1/|ω|, of the X-odd half's determinant, and ω and −ω give the same coupling, so with simple eigenvalues the distinct couplings number at least half the bound, rounded up.

For N ≡ 2 mod 4 the number is free of H: two states of popcount N/2 are at even Hamming distance, so β_ij ≡ 2 mod 4 never vanishes and 𝓜 is invertible. Wherever 𝒮 is invertible, that is wherever h_𝓔 and h_𝓞 share no eigenvalue, 𝒢 is then invertible too, 𝔰₀ = 0, and the X-odd half reaches −Nγ at least C(N, N/2)/2 times, counted as above, whatever the real, number-conserving, X^⊗N-invariant H. The line −Nγ is the centre of the palindrome, the one rate it maps to itself, so at these values of γ/J the centre block holds an eigenvalue there, and once 𝒮 is invertible the dephasing's geometry alone fixes how many there are at least. At N = 6 that is 10, so at least five distinct couplings when the eigenvalues are simple; the chain at Δ = 1 has 14, and forty random connected XXZ graphs with 𝒮 invertible give 10 to 20, never fewer. Where 𝒮 is singular the bound has no hold, and the half's pencil without the elimination reads what is there: 15 on the N = 6 chain at Δ = ½, where h_𝓔 and h_𝓞 share an eigenvalue, and 8, counted with multiplicity, on a five-site chain beside an isolated sixth site. Random connected graphs with generic couplings gave no singular 𝒮 in the draws tried, so whether a connected graph can fall below 10 is not known. On the N = 8 chain 𝔰₀ = 1, so at this H the bound forces 34 of the 48 real eigenvalues (and the 48 moduli are distinct, so 34 couplings). Of the 24 eigenvalues ω > 0, 20 carry positive 𝓜-sign and 4 negative; of the 24 with ω < 0, 21 and 3. The bound is a statement at fixed H, and it does not say which of the 48 would survive a deformation of H. Along a deformation that keeps 𝒮 invertible, two real eigenvalues that meet at some ω₀ ≠ 0 and leave the axis carry opposite 𝓜-signs, at every even N, since 𝓜 is nondegenerate on the root subspaces away from 0; at N ≡ 0 mod 4, where 𝓜 is singular, a real eigenvalue can also reach 0, where 𝔰₀ changes, and two can meet there from opposite sides of 0 and leave the axis, and at any N an eigenvalue can escape through ∞ where 𝒮 turns singular. The chain's reflection commutes with both forms, so the count holds in each sector: 𝓜 has signature 15 and 20 there and 𝔰₀ is 1 and 0, so 14 and 20 are forced and 24 and 24 found, and this count does not force the equal split. At N = 4 the bound is 3 − 1 = 2, met by the double point γ = J. Gate row D6 of [`f50_centre_mode_degree.py`](../../simulations/spectral/f50_centre_mode_degree.py) (`--krein`) checks 𝓜 against the pair form exactly in integer bases and its spectrum against the inertia the pair form predicts, recovers D5's 48 couplings by this construction and by the pencil without the elimination, and checks that the 𝓜-signs of the real eigenvalues, all simple, and 𝔰₀ add up to sig 𝓜: on the chain at N = 4, 6 and 8 (with the 𝓜-sign splits above), per sector at N = 8 (with the signatures and 𝔰₀), and on the forty graphs, beside the two singular rows, with every eigenvalue taken as real either exactly on the axis or at least 10⁻⁵ of its modulus off it. Checked for adjacency: Theorem D, the same transpose and the same sum over root subspaces on the line −2γ, where a Schur branch makes the count exact; [THE_PAIRING_CONDITION](../../experiments/mirror/THE_PAIRING_CONDITION.md), which names this block as the one where the transpose and the one-sided flip ℒ_U(ρ) = X^⊗N·ρ are both Krein forms and leaves open whether their signs agree (the 𝓜-signs here are signs of eigenvalues of 𝒢, not of the block's modes, so that question is not touched); and the open count of real couplings on the corner block of [PROOF_R90_FROZEN_DIVISOR](PROOF_R90_FROZEN_DIVISOR.md), where this argument has not been tried. Why 𝔰₀ = 1 at N = 8 is open; it depends on H, through the 29 dimensions by which the root subspace of 𝒢 at 0 exceeds the kernel of 𝓜. What keeps the 14 beyond the forced 34 on the axis is open too.

The frozen-band pencil of [PROOF_FROZEN_BAND_SO4](PROOF_FROZEN_BAND_SO4.md) Proposition 5.3 and the pencil argument of [PROOF_R90_FROZEN_DIVISOR](PROOF_R90_FROZEN_DIVISOR.md) §3 are the same kind of object, a block with a kernel at every coupling; both count those modes, and neither reads the degree of a kernel vector. [PROOF_CODIM1_BY_ADDITIVITY](PROOF_CODIM1_BY_ADDITIVITY.md)'s AT-locked strands are exact eigenvector families analytic in the coupling and pinned to a rung, the zero-frequency ones kernels at every coupling of the same kind. At the centre of the XY chain's self-folded block (1, 3) at N = 6, [F89_PATH_K_DIABOLIC](../../experiments/spectral/F89_PATH_K_DIABOLIC.md) finds diabolic crossings, the same kind of point as these eight. [THE_EXCEPTIONAL_COUPLINGS](../../experiments/spectral/THE_EXCEPTIONAL_COUPLINGS.md) measures the finite set Proposition 5.3 leaves, on the same block (4, 4) of the XY chain at −4γ̄, by the same kind of pencil detection.

---

## What breaks the result, and what the anisotropic chain keeps

<!-- STAGE 0 SWEEP RECORD for this section. Asked: the weight-1 commutant of the open XXZ chain at Δ ≠ 1. ANALYTICAL_FORMULAS: F50 lists anisotropic XXZ under Breaks for and gives no count. docs/proofs: this document's own open question below asked it; the theorem of the section on exceptional couplings says the count off E is that model's weight-1 commutant and leaves the number open; the centre rung at N = 4 answers a different block, (2, 2), at rung 2. experiments: XXZ_AXIS_BANDEDGE_TO_LEBENSADER reads the anisotropy axis through a rate matrix, not this commutant; nothing else. OpenArcs registry: no arc on it. Typed layer: F50WeightOneDegeneracyPi2Inheritance (Breaks for, Δ ≠ 1) and ExceptionalCouplingSetClaim (XXZ verbatim with its own commutant off E), no count. Confirmations, glossary, CAUGHT_ERRORS: nothing. review/OPEN_QUESTIONS_INDEX.md carries this document's open question as OQ-085. compute/RCPsiSquared.Diagnostics/Foundation/XxzCoherenceBlock.cs builds the XXZ block (1, 2) with Δ, for F89's diabolics at Re λ = −4γ, not for this rung. No document in the repository names the quantum group U_q(sl2) or Pasquier and Saleur. Adjacency checked against: the free-fermion floor of every Δn = 1 block (docs/STERILE_BIRTHCANAL_AND_THE_JUNCTION.md), whose zero mode at odd N is the Δ = 0 case below, and the spectator W of PROOF_CODIM1_BY_ADDITIVITY, which dies at Δ ≠ 0 while this mode survives. -->

The proof relies critically on isotropy (Δ = 1 in XXZ notation). For the
anisotropic Heisenberg model H = Σ (X_i X_j + Y_i Y_j + Δ Z_i Z_j) with
Δ ≠ 1, the ZZ term does not have the SWAP structure:

X_i X_j + Y_i Y_j + Δ Z_i Z_j = 2 · SWAP_{ij} + (Δ − 1) Z_i Z_j − I

The residual Z_i Z_j term does not preserve the Pauli type (X ↔ Y mixing via
[Z_i, X_i] = 2iY_i), so T_c^{(X)} and T_c^{(Y)} are no longer individually
conserved, and in general the count 2N does not survive. It does at Δ = −1 on
any bipartite graph, where the sublattice rotation Π_{odd l} Z_l carries H(Δ) to
−H(−Δ) and, being diagonal, keeps every weight-1 cell, and on the odd chain at
Δ = 0 (below). What survives on the open chain at every Δ is one closed-form mode
in every block a law names, and, as read, nothing else.

**The count.** Write z_p = N − 1 − 2p, the Z sum of the N − 1 sites other than the one a cell of the block (p, p+1) changes. The block (p, p+1), and with it its
transpose, carries a weight-1 commutant mode, the one below, whenever

  (1 − Δ²)·U_{|z_p|−1}(Δ) = 0  or  z_p = 0,

U the Chebyshev polynomial of the second kind. For |Δ| ≤ 1 write Δ = cos θ; then
(1 − Δ²)·U_{|z_p|−1}(Δ) = sin θ·sin(|z_p|θ), and the condition reads: the block is the
middle one at odd N, or Δ = ±1, or z_p·θ is a multiple of π. For |Δ| > 1 write
|Δ| = cosh φ; the factor is ±sinh φ·sinh(|z_p|φ), and only the middle block qualifies.
That this mode is the only one, at most one per qualifying block and none in the
others, is read and not derived: the counts are exact at N = 3 to 8 and
Δ ∈ {0, ±½, 3/10, 4/5, ±1, 2, 7/3}. Read so, for θ not a rational multiple of π,
which by Niven's theorem is every rational Δ in (−1, 1) other than 0 and ±½, and
for every |Δ| > 1, only the middle block qualifies: off the finite set at which,
for this Δ, a diagonal block reaches −2γ (the set E of the section on exceptional
couplings, read for this H), d_real(Re = −2γ) = 2 at odd N and 0 at even N. At
Δ = 0 the condition reads z_p even, so every block qualifies at odd N, 2N modes,
and none at even N, which is the free-fermion zero mode of the sine band at
energy 0 entering every Δn = 1 block. At Δ = ±½ the blocks with 3 | z_p qualify:
beside the middle one at odd N, alone at even N (p = 0 and 3 at N = 4).

**The mode.** On the cell |a⟩⟨b| whose bra b adds the site l to the ket a, put
T_{|m_l|}(Δ), the Chebyshev polynomial of the first kind, with m_l = Σ_{k<l}(2n̂_k − 1)
the number of occupied minus the number of empty sites to the left of l, and let
σ_l be the operator that empties site l, Σ_a |a⟩⟨a ∪ {l}|:

  v_p = Σ_l T_{|m_l|}(Δ)·σ_l, restricted to the block (p, p+1),

which for Δ = cos θ is Σ_l cos(θ·m_l)·σ_l.

This is a Jordan-Wigner string whose sign has been turned into a phase,
the real part of Σ_l q^(m_l)·σ_l with q = e^{iθ}. At Δ = 1, q = 1,
every coefficient is 1 and v_p is the block's piece of the lowering operator
Σ_l σ_l, a combination of the T_c above; at Δ = 0, q = i, it is the Jordan-Wigner
zero mode.

**Why there.** Read one bond first. The ZZ term keeps the weight-1 strings
among themselves: on the bond touching the string's X or Y letter it turns that
letter into the other one and the neighbour's I into Z or back, and on every
other bond it commutes. The hop moves the letter, and on a bond where a Z meets
an I it also makes strings of weight three, which v_p's combination cancels. A term of v_p whose letter
sits left of the bond does not see it, and one whose letter sits right of it
sees only Z_j + Z_{j+1} in its string, which the bond conserves; so each bond
meets only the two terms whose letter it touches. With the phase q per site,
what one bond leaves of those two is a commutator with the difference of two
one-site fields, (q − q⁻¹)/2·(Z_j − Z_{j+1}), and along the chain these
telescope to the two ends: up to a constant on each block, the q-part of v_p is
the quantum-group lowering operator of the chain that carries the fields
±(q − q⁻¹)/2 on its ends and commutes with that chain (recognized afterwards:
Pasquier and Saleur, 1990, from memory and not checked against the paper), and
the q⁻¹-part belongs to the chain with the fields reversed. The free chain
carries neither field, and only the two ends are left over. The first
site's term is the same in the q-part and the q⁻¹-part, its string being empty,
and the two opposite fields cancel on it. The last site's string carries the whole rest of
the chain, q^(±z_p) on the block (p, p+1), and so [H, v_p] is a single term on
the cells that add the last site, each entry ±2·(1 − Δ²)·U_{|z_p|−1}(Δ). It
vanishes when the other N − 1 sites are balanced, z_p = 0, which only an odd
chain allows, or, for |Δ| ≤ 1, when the phase q^(z_p) is real. That is why the
mode is there; why nothing else is there is the part that is read.

Gate: [`XxzWeightOneCommutantGateTests`](../../compute/RCPsiSquared.Diagnostics.Tests/Foundation/XxzWeightOneCommutantGateTests.cs), by two exact routes that meet. The closed form's
residual is computed in integers (Δ = a/c, H scaled by c, v_p by c^(N−1)) and
compared exactly against ±2 times the law's factor, on the last site only and nonzero
where the law fails, so the kernel is at least one where the law holds; the
kernel itself is counted by a rank modulo a prime, which can only overcount, and
reads exactly one where the law holds and zero elsewhere, N = 3 to 8 at the nine
values of Δ above.

On the ring the boundary is gone and so is this mode, but not every mode. The
outer blocks (0, 1) and (N − 1, N) hold only weight-1 cells, so each carries one
mode for every k with cos(2πk/N) = Δ, a one-magnon level on the vacuum's: none
for generic Δ, two each at N = 6 and Δ = ±½, from k and N − k. At Δ = −1 the even
ring carries one per block by the sublattice rotation above, and the odd ring,
not bipartite, none. That the interior blocks carry none at every other Δ, from
N = 4 on, is read at the gate's values and not gated.

---

## Connection to the palindrome

The Π conjugation maps weight w ↔ N−w. The 2N modes at w = 1 (Re = −2γ) pair
with 2N modes at w = N−1 (Re = −2(N−1)γ), giving the palindromic edge:

d_real(1) = d_real(N−1) = 2N

This is [Result 2 of Degeneracy Palindrome](../../experiments/spectral/DEGENERACY_PALINDROME.md).
The present document provides the analytical explanation for the left side;
the palindrome provides the right side for free.

---

## Open questions

The **anisotropic case** is answered on the open chain in [What breaks the result,
and what the anisotropic chain keeps](#what-breaks-the-result-and-what-the-anisotropic-chain-keeps):
one mode in each block (p, p+1) and its transpose where (1 − Δ²)·U_{|N−1−2p|−1}(Δ)
vanishes or the block is the middle one; that it is the only one, at most one
per qualifying block and none elsewhere, is read through N = 8 and not derived,
and is what stays open there, with every graph other than the open chain.

The topology-dependence questions for higher grid positions k ≥ 2 are resolved:
d_real(k) depends on the graph's bond structure for k ≥ 2 (only k = 0 (N+1)
and k = 1 (2N) are universal). See [Weight-2 Kernel](../../experiments/spectral/WEIGHT2_KERNEL.md).

The K_3 N=3 anomaly + max-spin and sub-max closed-form results from the
2026-05 work, plus the residual open questions on sub-max non-sign-rep
contributions and graph extensions, are catalogued in the Appendix below
(§ Open questions, refined post-resolution).

---

## Reproduction

- Commutator kernel analysis: `python` [`simulations/kommutator_kern_analysis.py`](../../simulations/kommutator_kern_analysis.py)
- Triangle inequality verification: `python` [`simulations/verify_triangle_inequality.py`](../../simulations/verify_triangle_inequality.py)
  (results: [`simulations/results/verify_proof_weight1.txt`](../../simulations/results/verify_proof_weight1.txt))
- Eigenvector export + Pauli projection: `dotnet run -c Release -- eigvec`
  (results: `simulations/results/eigvec_at_minus_gamma_N{2..6}.csv`)
- Eigenvalue CSVs: `simulations/results/rmt_eigenvalues_N{2..7}.csv`
  (generated by `dotnet run -c Release -- rmt`)
- K_3 N=3 anomaly investigation: [`simulations/spectral/f50_topology_anomaly_sweep.py`](../../simulations/spectral/f50_topology_anomaly_sweep.py)
- Per-weight breakdown across topologies: [`simulations/spectral/f50_per_weight_breakdown.py`](../../simulations/spectral/f50_per_weight_breakdown.py)
- Spin-isotypic decomposition: [`simulations/spectral/f50_spin_isotypic_decomposition.py`](../../simulations/spectral/f50_spin_isotypic_decomposition.py)
- Max-spin closed-form via Dicke endpoint ladder rungs: [`simulations/spectral/f50_max_spin_closed_form.py`](../../simulations/spectral/f50_max_spin_closed_form.py)
- Sub-max sign-rep antisymmetric Pauli orbits: [`simulations/spectral/f50_sub_max_antisym.py`](../../simulations/spectral/f50_sub_max_antisym.py)
- Native C# verification + anomaly test: `compute/RCPsiSquared.Core.Tests/Symmetry/F50NativeEigenvalueCountTests.cs`
- The exceptional set E(N, G): [`simulations/spectral/f50_exceptional_couplings.py`](../../simulations/spectral/f50_exceptional_couplings.py) (G1 to G6; `--n5` for the N = 5 chain) and the live witness `inspect --root exceptional`
- The count as a plane crossing (Schur, Krein, p = 1, the ring sectors, the Zeno Laplacian): [`simulations/spectral/f50_plane_crossing_count.py`](../../simulations/spectral/f50_plane_crossing_count.py) (R1 to R8, about two minutes)
- The Zeno end (the exclusion Laplacian as the ferromagnet Σ_b c_b(1 − SWAP_b), blind to Δ, the Heisenberg chain's (N − 1 − H/J)/2, the lift as a power of the SU(2) lowering operator, the number-conserving bond terms gated (XXZ at six anisotropies, fields, next-nearest ZZ, Dzyaloshinskii-Moriya) and the profile of rates exact, the token gap equal to λ₁(T) in every block of the trees gated, by exact counts over the integers, the rings and the chain prefactors of two older documents as readings, and the next order's choice of filling, its ladder and its detuning form exact and its split read on the Liouvillian): [`simulations/spectral/f50_zeno_end_ferromagnet.py`](../../simulations/spectral/f50_zeno_end_ferromagnet.py) (Z1 to Z15, about two minutes); live, `inspect --root zeno` ([`ZenoEndWitness`](../../compute/RCPsiSquared.Diagnostics/Foundation/ZenoEndWitness.cs))
- The inertia identity (Theorem D: Haynsworth on τT, the constant inertia of the coherence corner, n(γ) = #{r_j < 1} on every block including those with m_p > 0, Theorem C as an equality, the Dzyaloshinskii-Moriya control, the debts without the ZZ term): [`simulations/spectral/f50_inertia_identity.py`](../../simulations/spectral/f50_inertia_identity.py) (I1 to I6, about a minute and a half)
- The Hamiltonian end's limiting heights (the compression W_p, the XY control, the ring's full kernel): [`simulations/spectral/f50_hamiltonian_end_heights.py`](../../simulations/spectral/f50_hamiltonian_end_heights.py) (H1 to H8, about two minutes, `--n16` for N = 13 to 16)
- The isotropy floor and the energy mode (h_X = h_Y = h_Z exact in rationals, the sector's price, the Δ-axis rate matrix): [`simulations/spectral/f50_isotropy_and_energy_mode.py`](../../simulations/spectral/f50_isotropy_and_energy_mode.py) (E1 to E5, about a minute)
- The sector's spin structure (one Clebsch-Gordan-dressed reduced matrix per N, the exact shell-sum block with heights 0, 2, …, 2·min(p, N − p), T_{2p} in the kernel for p ≤ N/2 at every N with a simple sector spectrum, the half-filling mirror μ ↔ N/2 − μ, the fall toward half filling as the net of two opposed moves, the XY chain's heights 2(N − 1)/(N + 1) and 2N/(N + 1) at the Hamiltonian end): [`simulations/spectral/f50_spin_shells.py`](../../simulations/spectral/f50_spin_shells.py) (G0 to G7, under a minute to N = 12)
- The centre rung at N = 4 (the X^⊗N split of the block (2, 2), the Green's matrix of the X-odd half, the XXZ chain's closed forms, the X-even half's determinant, the X-even half through H's commutant and the weight-mixing mode as T₂'s partner): [`simulations/spectral/f50_centre_rung_green.py`](../../simulations/spectral/f50_centre_rung_green.py) (C1 to C9, under a minute, exact); the N = 8 mode as a polynomial: [`simulations/spectral/f50_centre_mode_degree.py`](../../simulations/spectral/f50_centre_mode_degree.py) (D1, under two minutes; D2 with `--border`, about twenty minutes on eight processes; D3 with `--pointwise`, about forty minutes on eight processes; exact modulo primes; D4 with `--real`, the real couplings, about fifteen minutes, floating point; D5 with `--odd`, the X-odd half at N = 4 and its 48 couplings at N = 8, about ten minutes, the counts exact modulo primes and the couplings in floating point; D6 with `--krein`, the signature bound on the real couplings at N = 4, 6, 8 and on random graphs at N = 6, about two minutes, the pair form exact, its inertia and the sign characteristics in floating point)

---

## Appendix: Step-5 derivation gap and the K_3 N=3 anomaly

### What we found

Native C# verification of F50 across topologies × N (sweep at J = γ = 1 in the C# spin convention, γ/J = 4 in the Pauli convention, outside every exceptional set computed, for N ≤ 4 and the N = 5 chain, counting pure-real Liouvillian eigenvalues at Re = -2γ):

| Graph at given N | bonds | count at -2γ | 2N | diff |
|---|---|---|---|---|
| Chain N=2..5 | 1, 2, 3, 4 | 4, 6, 8, 10 | 4, 6, 8, 10 | 0 |
| Ring C_n at n=4, 5 | 4, 5 | 8, 10 | 8, 10 | 0 |
| Star K_{1,n−1} at n=3, 4, 5 | 2, 3, 4 | 6, 8, 10 | 6, 8, 10 | 0 |
| Complete K_n at n=4, 5 | 6, 10 | 8, 10 | 8, 10 | 0 |
| paw, bowtie, book (N=4, 5 with triangles) | 4, 6, 7 | 8, 10, 10 | 8, 10, 10 | 0 |
| **N=3 K_3 (= ring = triangle = complete on 3 vertices)** | **3** | **8** | **6** | **+2** |

Every connected-graph + N combination tested gives `d_real = 2N` EXCEPT the single case **N=3 K_3**, which gives 8 = 2N + 2.

The two K_3-specific extras are weight-1 operators that commute with H_K_3 globally (verified to machine precision: `||[H_K_3, A]|| < 10^{-14}` for both extras) but do NOT commute with H_chain alone (where `||[H_chain, A]|| = 1.0` for the same operators). They survive only when all three K_3 bonds are present: the bond commutators cancel pairwise.

### Where Step 5 of the original proof breaks down

The proof writes (for chain at N):

> `H = J Σ_{i=1}^{N−1} (2·SWAP_{i,i+1} − I)`, so `[H, v] = 0` becomes `Σ_{i=1}^{N−1} (SWAP_{i,i+1}(v) − v) = 0`, where `SWAP_{i,i+1}(v)` denotes the adjoint action (conjugation: `SWAP · v · SWAP^dagger`).

This identification is **incorrect**. The matrix commutator and the conjugation action are different:

    H_b v − v H_b = (2·SWAP_b − I) v − v (2·SWAP_b − I)
                  = 2·(SWAP_b · v − v · SWAP_b)
                  = 2·[SWAP_b, v]    (matrix commutator)

But the conjugation action `SWAP_b(v) = SWAP_b · v · SWAP_b^dagger`, and

    SWAP_b · v · SWAP_b^dagger − v   ≠   SWAP_b · v − v · SWAP_b   in general.

So `[H, v] = 0` reduces to `Σ_b [SWAP_b, v] = 0` (matrix-commutator sum), not to `Σ_b (SWAP_b(v) − v) = 0` (conjugation-action sum). The triangle inequality argument as written then doesn't apply.

### Why the empirical 2N still holds for chain (and most graphs)

For the chain, the conclusion is empirically correct (V1, V3, V5 in Step 6 all pass at N=2..7), but the proof's derivation chain has a gap. The 6 chain N=3 SWAP-invariants (`T_c^{(a)}` for `(a, c) ∈ {X, Y} × {0, 1, 2}`) are honestly in `ker[H_chain, ·]`, but additional non-SWAP-invariant operators might satisfy `Σ_b [SWAP_b, v] = 0` without each `[SWAP_b, v] = 0` individually. For chain at N=2..5 such operators don't exist (the constraint is tight); for ring K_3 at N=3 there are 2 of them.

The correct upper-bound statement is:

    dim(ker[H_G, ·] | weight-1) = dim{v in weight-1 sector : Σ_{b in E(G)} [SWAP_b, v] = 0}

which is the dimension of the joint solution space of the matrix-commutator equation, NOT of the conjugation-fixed-point equation. The two coincide for chain (in tested cases) but diverge for K_3 N=3 by 2 dimensions.

### Structural identification of the K_3 extras

The 2 extras live in the 12-dim "weight-1 c=1 sector" (one X or Y, one Z, one I across N=3 sites). Their Pauli decomposition is a mixture of X- and Y-strings with complex phases of the form `α·X-string + β·Y-string` where `(α, β)` realize the 2-dim **standard irreducible representation of S_3** acting on the cyclic site-permutation orbits.

For chain N=3, `Aut(chain) = Z_2` (reflection through site 1), whose irreps are only trivial + sign (both 1-dim); the standard 2-dim rep of S_3 doesn't survive under the symmetry reduction.

For K_3 N=3, `Aut(K_3) = S_3` (full permutation symmetry), and the standard 2-dim irrep contributes 2 extra weight-1 invariants beyond the F50 SWAP-invariant count.

Adding any external bond to K_3 (paw, bowtie, book) breaks the S_3 symmetry; even paw at N=4 (triangle + leaf vertex 3) gives `count = 2N = 8` per the sweep above.

### Matrix-commutator framework: the right structural angle

The right view of `[H, A] = 0`: it is the centralizer condition `A ∈ Centr(H) = {A : HA = AH}`, and `dim(Centr(H)) = Σ_λ m_λ²` where m_λ is the multiplicity of H-eigenvalue λ (this is the standard centralizer-of-a-matrix formula).

For the Heisenberg ring on small N, K_n is fully `S_N`-permutation-symmetric, so H eigenvalues split by total-spin sector. The H spectrum is therefore strongly degenerate. For K_3 N=3 the spectrum is exactly 2 eigenvalues, each with multiplicity 4 (= S = 3/2 multiplet, dim 4; and S = 1/2 multiplet doubled, dim 4):

- K_3 N=3: H spec = (+3J/4 mult 4) ⊕ (−3J/4 mult 4). `dim(Centr) = 16 + 16 = 32`.
- Chain N=3: H spec = (−1 mult 2) ⊕ (0 mult 2) ⊕ (+1/2 mult 4). `dim(Centr) = 4 + 4 + 16 = 24`.

K_3's full centralizer is 8 dimensions larger than chain's. Of these 8 extra centralizer dimensions, how are they distributed across pure-weight sectors? Empirical per-weight breakdown at N=3:

| weight w | chain dim(ker[H, ·]\|_w) | K_3 dim(ker[H, ·]\|_w) | excess |
|---|---|---|---|
| 0 | 4 | 4 | 0 |
| 1 | 6 | 8 | **+2** |
| 2 | 6 | 8 | **+2** |
| 3 | 4 | 4 | 0 |
| Σ (pure-weight) | 20 | 24 | **+4** |
| Centralizer total | 24 | 32 | **+8** |

**Two key structural facts:**

1. **Palindrome pair.** The weight-1 anomaly is paired with a weight-2 anomaly of the same size (+2). This is the F1 palindrome symmetry `w ↔ N − w` (here `N = 3`, so `w = 1 ↔ w = 2`); the 2 K_3 N=3 extras at weight-1 have palindromic partners at weight-2. Together they contribute 4 extra centralizer dimensions in pure-weight sectors.

2. **Multi-weight tail.** The remaining 4 extra centralizer dimensions live in multi-weight operators (operators with components in multiple weight sectors simultaneously). Chain's centralizer is dominated by pure-weight operators (20 of 24 = 83%); K_3's centralizer has 4 multi-weight operators that chain lacks (24 of 32 = 75% pure-weight). The multi-weight mechanism observed in [`WEIGHT2_KERNEL.md`](../../experiments/spectral/WEIGHT2_KERNEL.md) for Chain N=4 weight-2 (`d_real(2) = 14 > ker(w=2) = 13`) is the same kind of phenomenon: H's spin symmetry allows operators whose dephasing decay rates average to a specific target via cross-weight cancellation.

The matrix-commutator picture also clarifies why `Aut(G)`-irrep arguments (Schur class-sum scalar = 0) don't directly predict ker contributions: those arguments use the group-algebra LEFT-multiplication structure, while `[H, A] = 0` is matrix commutation. The centralizer `Centr(H)` decomposes as `⊕_λ M(d_λ)` (matrix algebras on each H-eigenspace), and the weight-w intersection with this depends on how Pauli weight aligns with the eigenspace projectors, a graph-and-N specific algebraic question.

### Cross-link to WEIGHT2_KERNEL.md (April 3, 2026)

The empirical K_3 N=3 anomaly was first recorded in [`experiments/spectral/WEIGHT2_KERNEL.md`](../../experiments/spectral/WEIGHT2_KERNEL.md) (§ The multi-weight mixing phenomenon; the original wording quoted below has since been revised in that file to fold in the same 2026-05-17 correction):

> "This phenomenon was also observed at weight 1 for Ring/Complete at N = 3 (d_real(1) = 8 > 2N = 6). It is rare but structurally important: d_real(k) counts ALL eigenvalues at a grid position, not just those from weight-k."

WEIGHT2_KERNEL tentatively attributed the K_3 N=3 weight-1 anomaly to **multi-weight mixing** (by analogy with the chain N=4 weight-2 case at Re = -4γ, where one eigenvalue at that grid position does come from a multi-weight operator). The 2026-05-17 native verification of F50 checks this attribution explicitly: the 2 K_3 N=3 extras are **pure-weight-1** (verified: `|c_α|² in weight-1 sector = 1.000000`, all other weight sectors exactly zero). They are not multi-weight operators. The correct attribution is the **S_3 standard irrep on the weight-1 c=1 sector**, as derived above.

WEIGHT2_KERNEL also introduced a **Trivial / Alternating / Mixed S_N-representation table** (§ SWAP eigenvalue structure: the key difference from weight 1) for weight-2 kernel vectors. It counts the vectors of a numerical kernel basis, not the kernel's representation content: the weight-2 kernel holds 3(N − 1) SWAP-invariant vectors at every N, the symmetrised Pauli multisets of [DEGENERACY_PALINDROME](../../experiments/spectral/DEGENERACY_PALINDROME.md#a-lower-bound-at-every-k-and-the-chains-commutant-counts), whose bound d_real(k) ≥ (k + 1)(N − k + 1) carries this proof's Z-count construction to every k:

| N | Trivial (+1) | Alternating (−1) | Mixed | Total |
|---|-------------|-----------------|-------|-------|
| 3 | 6 | 0 | 0 | 6 |
| 4 | 0 | 0 | 13 | 13 |
| 5 | 0 | 0 | 14 | 14 |
| 6 | 0 | 0 | 19 | 19 |

Today's K_3 N=3 finding extends the same decomposition format **to weight-1**, with the "Mixed" column refined for S_3 into its precise irreps (Standard = the 2-dim non-trivial non-sign irrep):

| N | topology | Trivial (+1) | Sign (−1) | Standard (2-dim, S_3) | Total |
|---|----------|-------------|-----------|----------------------|-------|
| 3 | Chain | 6 | 0 | 0 | 6 |
| 3 | **K_3 (= ring = complete = triangle)** | **6** | **0** | **2** | **8** |
| 3 | Star (= chain by relabeling) | 6 | 0 | 0 | 6 |
| 4 | Chain, Ring, Star, Complete, paw, K_4 − e | 8 | 0 | 0 | 8 |
| 5 | Chain, Ring, Star, K_5, bowtie, book | 10 | 0 | 0 | 10 |

The Trivial column matches the F50 SWAP-invariant operators (T_c^{(a)} for `a ∈ {X, Y}, c ∈ {0, ..., N−1}`). At weight-1, the Sign and Standard columns are typically empty; **K_3 N=3 is the unique tested exception**, where the S_3 standard 2-dim irrep contributes 2 invariants.

Connecting to WEIGHT2_KERNEL's weight-2 table: there, "Mixed" at N ≥ 4 counts vectors of a numerical basis; on the chain the weight-2 kernel is not S_N-stable (swapping sites 0 and 1 carries kernel vectors out of it), so no S_N representation is read there, while on graphs with S_N symmetry the non-trivial irreps (standard 3-dim of S_4, etc.) apply. At weight-1, the analogous non-trivial reps almost never produce kernel vectors (the dispersion structure rules them out), with K_3 N=3 as the unique witness.

### Resolution of the open question (full topology sweep)

Extending the per-weight breakdown to chain/ring/star/K_4-e/K_4 at N=4 and chain/ring/K_5 at N=5 surfaces a clean universal pattern:

| (graph, N) | per-weight ker (w=0..N) | central-w excess vs chain | palindrome location |
|---|---|---|---|
| chain N=3 | (4, 6, 6, 4) | baseline | – |
| **K_3 N=3** | (4, 8, 8, 4) | **+2 at w=1, +2 at w=2** | pair around N/2 = 1.5 |
| chain N=4 | (5, 8, 13, 8, 5) | baseline | – |
| star N=4 | (5, 8, 16, 8, 5) | +3 at w=2 | self-palindromic at N/2 = 2 |
| K_4-e N=4 | (5, 8, 22, 8, 5) | +9 at w=2 | self-palindromic |
| ring N=4 | (5, 8, 23, 8, 5) | +10 at w=2 | self-palindromic |
| **K_4 N=4** | (5, 8, 36, 8, 5) | **+23 at w=2** | self-palindromic |
| chain N=5 | (6, 10, 14, 14, 10, 6) | baseline | – |
| ring N=5 | (6, 10, 22, 22, 10, 6) | +8 at w=2, +8 at w=3 | pair around N/2 = 2.5 |
| **K_5 N=5** | (6, 10, 54, 54, 10, 6) | **+40 at w=2, +40 at w=3** | pair around N/2 = 2.5 |

**The pattern:** every connected graph with non-trivial automorphism beyond chain shows centralizer excess at the **central weights** `w ∈ {floor(N/2), ceil(N/2)}`, palindromic pair when N is odd, self-palindromic single value when N is even. The excess magnitude is topology-dependent (K_N largest among K_N / ring / star / K_N − e). At edge weights w ∈ {0, 1, N-1, N} the count is topology-independent (matches chain = 2N at w=1 and 2 at w=0 etc.).

**Why K_3 N=3 surfaces as a "weight-1 anomaly":** at N=3, floor(N/2) = 1, so the central palindromic pair is (w=1, w=2). F50 specifically tracks weight-1, so the K_3 excess shows up there. For N ≥ 4 the central weight is ≥ 2 and F50's weight-1 count remains 2N for all topologies tested. **K_3 N=3 is not a special algebraic phenomenon; it is the small-N manifestation of the universal "central-weight excess in high-symmetry topologies" pattern.**

**Why the excess is palindromic:** the F1 Π-conjugation palindrome `d_real(w) = d_real(N − w)` (proven for the full Liouvillian spectrum) forces the per-weight excess to be palindromic too. The conjugation pairing weight-w ↔ weight-(N−w) commutes with H's action on operators (via the standard Π = Z⊗N involution), so any centralizer dimension at weight w has a partner at weight N−w.

**Connection to the WEIGHT2_KERNEL.md observations:** the +23 at K_4 weight-2 and similar topology-dependent counts at weight-2 across N=4..6 (their original table) are the SAME phenomenon as today's K_3 N=3 weight-1 finding, different value of N, same "central weight excess + F1 palindrome". WEIGHT2_KERNEL had documented the topology dependence at weight-2 ≥ 4 weeks ago; we now understand the K_3 N=3 case as the same pattern with N=3's central weight happening to land at w=1.

**What remains genuinely open:**
- A closed-form formula for the excess as a function of (graph G, N, weight w). The values 2, 3, 9, 10, 23 (N=4 w=2 across topologies) and 8, 40 (N=5 K_n w=2) don't fit an obvious combinatorial family.
- The micro-structure of the central-weight extras: what specific S_N-irrep + spin alignment produces them, and why K_N has the largest count.
- Higher N: does the pattern hold at N ≥ 6? (Untested today but no reason to expect deviation.)

### F94/F96/F97 cross-check (do today's other formulas help?)

Asked: can F94's sym3 closed form (4/3 Q²K³ for |0+0+⟩ pair (0,2)) or F96's universal subdominant slopes (-16/9, -8/3) detect K_4 vs Ring topology dependence?

Test ([`simulations/foundations/f94_topology_visibility_probe.py`](../../simulations/foundations/f94_topology_visibility_probe.py)): compute F94's sym3 matrix element for all 4 outcomes on |0+0+⟩ pair (0,2) at chain, ring, K_4.

| Outcome | Chain | Ring | K_4 |
|---------|-------|------|-----|
| sym3 \|00⟩ | +5 | +8 | **+8** (= Ring) |
| sym3 \|01⟩ | -4 | -4 | **-4** (= Ring) |
| sym3 \|10⟩ | -1 | -4 | **-4** (= Ring) |
| sym3 \|11⟩ | 0 | 0 | **0** (= Ring) |

K_4 and Ring give bit-identical Dyson matrix elements across all 4 outcomes. F96's slopes are also identical (chain, ring, K_4 all give -16/9 and -8/3 for the |01⟩ and |11⟩ subdominant slopes). F94/F96 are **blind to the K_4 vs Ring topology distinction** at this canonical lens.

**Why the blindness:** the two extra K_4 bonds vs Ring are (0,2) and (1,3), the "diagonal" bonds, and each is a swap plus a constant (X_iX_j + Y_iY_j + Z_iZ_j = 2·SWAP_ij − 1). The swaps 0↔2 and 1↔3 are symmetries of the ring Hamiltonian and of the uniform dissipator, and |0+0+⟩ is invariant under both (sites 0 and 2 both |0⟩, sites 1 and 3 both |+⟩), so ρ(t) commutes with both swaps at every time and the diagonal bonds never act. K_4 and Ring therefore give the same ρ(t) for this state, exactly, not only the same pair-(0,2) matrix elements. [Orphaned Results](../../experiments/crossing/ORPHANED_RESULTS.md) §2b meets the same identity in the concurrence book (on ring and complete graph alike, the best pair (1,3) peaks at CΨ = 0.201), and [PROOF_F94](PROOF_F94_BORN_DOMINANT_FOUR_THIRDS.md) reads it as its diagnostic's robustness.

The blindness belongs to the state, not to the pair read: on the evolving |0+0+⟩ every observable sees K_4 and Ring alike.

For asymmetric initial states, F94's sym3 DOES detect K_4 vs Ring:

| Lens | Ring sym3 | K_4 sym3 | K_4 − Ring |
|------|-----------|----------|------------|
| \|++00⟩ pair (0,2) | (-0.5, -0.5, 1.5, -0.5) | (-0.5, -3.5, 4.5, -0.5) | (0, **-3**, **+3**, 0) |
| \|10+0⟩ pair (0,1) | (-2, -2, 5, -1) | (-3, -2, 6, -1) | (**-1**, 0, **+1**, 0) |

The K_4 − Ring difference is an **antisymmetric integer shift between outcomes differing by one bit flip**. Magnitudes 1-3, much smaller than F50's +23 central-weight excess at K_4 N=4 weight-2.

**Conclusion:** F94/F96 and F50 are **complementary lenses** on the same Heisenberg + Z-deph topology dependence:

| Lens | What it tracks | K_4 vs Ring sensitivity |
|------|----------------|------------------------|
| F94 sym3 (\|0+0+⟩, pair (0,2)) | Specific observable on specific state | Blind (the state's swap symmetry: same ρ(t) on both graphs) |
| F94 sym3 (\|++00⟩ etc.) | Same observable on asymmetric state | Visible: integer shifts (1-3) |
| F50 weight-1 ker | Full operator algebra, state-independent | Invisible at w=1 for N ≥ 4 (= 2N) |
| F50 weight-w ker (w = central) | Full operator algebra, state-independent | Visible: large excess (+23 at K_4 N=4 w=2) |

No direct closed-form transfer from F94/F96 to F50's central-weight excess. But the structural lesson is consistent: K_4's extra bonds produce **bond-commutator cancellation patterns** that show up as small shifts in observable-specific lenses (F94 with asymmetric states) and as large excesses in operator-algebra-level counts (F50 central weight).

The F94/F96/F97 framework is the right toolkit for tracking specific Heisenberg + Z-deph observables; F50 is the right toolkit for tracking the operator algebra's universal degeneracy structure. Both are needed to fully characterize the Heisenberg + Z-deph topology family.

### Spin-isotypic decomposition: partial closed-form

Decomposing the per-weight ker `dim(ker[H_G, ·] | weight-w)` by spin sector splits the count into **single-block** (operators supported entirely in one H-eigenspace) and **multi-block** (block-diagonal operators that span multiple spin sectors with cross-spin coordination):

    dim(ker[H_K_N, ·] | weight-w) = Σ_S single_block(S, w) + multi_block(w)

For K_N, the spin sectors are indexed by total spin S ∈ {N/2, N/2 − 1, ...}, with block dimension `dim_S = m_S · (2S+1)` where `m_S` is the SU(2) multiplicity (= number of irreducible copies). Empirical decomposition ([`simulations/spectral/f50_spin_isotypic_decomposition.py`](../../simulations/spectral/f50_spin_isotypic_decomposition.py)):

| Setup | (m_S, 2S+1, dim_S) | (w=0, w=1, ..., w=N) single-block pattern |
|-------|--------------------|-------------------------------------------|
| K_3 S=3/2 max | (1, 4, 4) | (2, 4, 4, 2), sum 12 = 4N |
| K_3 S=1/2 | (2, 2, 4) | (0, 2, 2, 0), central only |
| K_4 S=2 max | (1, 5, 5) | (2, 4, 4, 4, 2), sum 16 = 4N |
| K_4 S=1 | (3, 3, 9) | (0, 0, 26, 0, 0), central only |
| K_4 S=0 | (2, 1, 2) | (0, 0, 1, 0, 0), central only |
| K_5 S=5/2 max | (1, 6, 6) | (2, 4, 4, 4, 4, 2), sum 20 = 4N |
| K_5 S=3/2 | (4, 4, 16) | (0, 0, 22, 22, 0, 0), central pair |
| K_5 S=1/2 | (5, 2, 10) | (0, 0, 8, 8, 0, 0), central pair |
| K_6 S=3 max | (1, 7, 7) | (2, 4, 4, 4, 4, 4, 2), sum 24 = 4N |
| K_6 S=2 | (5, 5, 25) | (0, 0, 38, **0**, 38, 0, 0), even-w only (parity!) |
| K_6 S=1 | (9, 3, 27) | (0, 0, 30, 124, 30, 0, 0), central triple |
| K_6 S=0 | (5, 1, 5) | (0, 0, 0, 0, 0, 0, 0), **vanishes** |

**Two universal structural facts:**

1. **Max-spin block (S = N/2, m_S = 1, dim = N+1) gives the universal palindromic pattern (2, 4, 4, ..., 4, 2)** with `(N − 1)` interior 4s and edge 2s, total sum `4N` for all N ≥ 3. This is the SWAP-invariant `T_c^{(a)}` contribution from the original F50 proof, those 2N operators live entirely in the max-spin (fully symmetric) eigenspace.

2. **Sub-max spin blocks (S < N/2) contribute pure-weight operators ONLY at central weights**, with zero contribution at edge weights. The "central window" width and parity depend on (m_S, 2S+1) in a non-trivial way: at K_5 sub-max contributes at w ∈ {2, 3}; at K_6 S=2 contributes at w ∈ {2, 4} (skipping the true center w=3 due to a parity selection rule); at K_6 S=0 the contribution vanishes entirely.

**Consequence: central-weight excess decomposes cleanly.**

    central-weight-excess(K_N) = Σ_{S < N/2} single_block(S, central w) + multi-block contributions

The max-spin pattern is **N-uniform and palindromic in w**, so it contributes equally to central and neighbor weights, max-spin alone does NOT create central-weight excess. The excess comes entirely from sub-max spin sectors concentrating their pure-weight mass at central weights.

For K_3 N=3 weight-1: single-block excess vs chain = 6 − 4 = 2 (from S=1/2 block contributing 2 at w=1). Multi-block contribution is **identical for K_3 and chain** (both = 2 at w=1). The K_3 N=3 "anomaly" is **entirely** a single-block phenomenon: the K_3 spin-1/2 block has 2 pure-weight-1 operators absent from chain's denser eigenspace structure.

For K_4 N=4 weight-2: single-block contribution = 4 (chain) → 31 (K_4) = +27 single-block excess. Multi-block contribution = 9 (chain) → 5 (K_4) = −4 multi-block diff. Net excess = +23 ✓.

**Closed-form for max-spin contribution (Tier 1 derived):**

For the max-spin block (S = N/2, m_S = 1, dim N+1 = symmetric subspace), the pure-weight-w sym-supported operator space has a complete closed-form, bit-exact for N = 2..5 across all w:

    single_block(S = N/2, w) = { 2  if w = 0 or w = N
                                  4  if 1 ≤ w ≤ N-1 }

    Σ_w single_block(S = N/2, w) = 4N
    Multi-weight in max-spin block = (N+1)² − 4N = (N−1)²

The explicit operators are the **Dicke-endpoint ladder rungs** between |D_0⟩ = |0⟩^N and |D_N⟩ = |1⟩^N:

| w | Basis of pure-weight-w max-spin ops | Dim |
|---|-------------------------------------|-----|
| 0 | `|D_0⟩⟨D_0|, |D_N⟩⟨D_N|` (diagonal endpoint projectors) | 2 |
| 1..N-1 | `|D_0⟩⟨D_w| ± h.c., |D_{N-w}⟩⟨D_N| ± h.c.` (two endpoint-anchored rungs, real + imag) | 4 |
| N | `|D_0⟩⟨D_N| + h.c., i(|D_0⟩⟨D_N| − h.c.)` (full-ladder jump) | 2 |

Explicit identification of the w=0 endpoint projectors (derived from `Π_i (I ± Z_i)`):
- `|D_0⟩⟨D_0| = (1/2^N) · Σ_k e_k(Z_1, ..., Z_N) = (1/2^N) · Π_i (I + Z_i)`
- `|D_N⟩⟨D_N| = (1/2^N) · Σ_k (-1)^k e_k(Z_1, ..., Z_N) = (1/2^N) · Π_i (I − Z_i)`

where e_k is the k-th elementary symmetric polynomial in Z-operators (verified bit-exact for N = 2..5).

**Multi-weight identification:** the (N−1)² multi-weight ops in M(N+1) correspond to the (N−1)² **middle-Dicke transitions** |D_k⟩⟨D_l| for k, l ∈ {1, ..., N-1}. These intrinsically mix multiple Pauli weights when expanded (whereas endpoint-anchored rungs are pure-weight). Count check: 4N pure-weight + (N−1)² multi-weight = N² + 2N + 1 = (N+1)² ✓.

**Structural reason:** the extreme Dicke states |D_0⟩ = |0⟩^N and |D_N⟩ = |1⟩^N are SINGLE computational basis states (not superpositions), so operators involving them have clean Pauli weight expansions. Middle Dicke states |D_k⟩ for 1 ≤ k ≤ N-1 are superpositions of C(N, k) computational states, and off-diagonal ops between middle states generate multi-weight Pauli expansions.

**Consequence for F50:** the max-spin contribution to ker(K_N, w) is weight-uniform (always 2 or 4 per weight, never different at central vs edge weights). Therefore the **central-weight excess of K_N over chain is entirely a sub-max-spin phenomenon**, confirming the empirical observation that the K_N anomaly comes from the lower-spin sectors concentrating their mass at central weights.

**Forward link.** The same X⊗N-eigenbasis / Dicke-endpoint mechanism powers the closed-form proof of the 3/8 K-intermediate anchor for the Dicke superposition (|D_n⟩ + |D_{n+1}⟩)/√2 in F86b, see [`PROOF_F86B_UNIVERSAL_SHAPE.md`](PROOF_F86B_UNIVERSAL_SHAPE.md) §Statement 2 closed-form proof block. Both are instances of the orthogonal-symmetry-decomposition pattern: under the involution X⊗N (or equivalently the popcount-mirror structure), Pauli operators split into ±1 eigenspaces whose pure-weight content has clean algebraic descriptions.

**Partial closed-form for sub-max via antisymmetric Pauli orbits (Tier 1 for small cases):**

For sub-max spin sectors at K_N, the **sign-rep (antisymmetric) contribution** is identified as totally antisymmetric Pauli tensors over distinct-letter multisets:

    sign-rep contribution at K_N (S, w) = # distinct-letter Pauli multisets of weight w on N sites

A "distinct-letter multiset" at weight w on N sites means w letters from {X, Y} and N-w letters from {Z, I}, with ALL N letters distinct (no repeats). Since the letter alphabet has size 4 = |{X, Y, Z, I}|, distinct multisets exist only when w ≤ 2 AND N-w ≤ 2:

    distinct_multisets(N, w) = C(2, w) · C(2, N-w)   [zero if w > 2 or N-w > 2]

| N | w=0 | w=1 | w=2 | w=3 | w=4 |
|---|-----|-----|-----|-----|-----|
| 2 | 1   | 4   | 1   | 0   | 0   |
| 3 | 0   | 2   | 2   | 0   | 0   |
| 4 | 0   | 0   | 1   | 0   | 0   |
| ≥5 | 0  | 0   | 0   | 0   | 0   |

**Verified bit-exact** (the antisymmetric op is supported entirely in the corresponding sub-max block):

- **K_3 S=1/2 pure-weight pattern (0, 2, 2, 0)** = exactly the distinct-multiset count ✓. Explicit ops: antisym(X, Z, I), antisym(Y, Z, I) at w=1; antisym(X, Y, Z), antisym(X, Y, I) at w=2.
- **K_4 S=0 pure-weight pattern (0, 0, 1, 0, 0)** = exactly the distinct-multiset count ✓. The 1 op = `ε_{ijkl} · σ_i σ_j σ_k σ_l` summed over permutations of (I, X, Y, Z) across the 4 sites = totally antisymmetric Levi-Civita Pauli tensor.
- **K_6 S=0 pure-weight pattern (0, 0, 0, 0, 0, 0, 0)** = exactly zero from distinct-multiset count (impossible to have 4+ distinct letters in 6 positions) ✓. Predicts the empirically observed vanishing!

The general pattern is consistent with **S_N representation theory**: the sub-max block algebra `M(V_S^{(m_S)}) = V_SN ⊗ V_SN^*` decomposes under S_N into irreps, and the sign-rep [1^N] slot is filled by antisymmetric Pauli orbits which exist only with distinct letters.

**What the antisym rule DOES NOT capture (closed-form remains incomplete):**

The pattern fails for sub-max sectors at N ≥ 4 with non-zero contributions beyond the sign-rep:

- K_4 S=1 pure-weight-2 = 26 (sign-rep gives 0; the 26 comes from [4], [2,2], [3,1], [2,1,1] irrep contributions in the block algebra)
- K_5 S=1/2 pure-weight = 8 each at w=2, 3 (sign-rep gives 0 for N=5)
- K_5 S=3/2 = 22, K_6 S=1 = 30/124/30, K_6 S=2 = 38/0/38

These come from **non-sign S_N-irrep components** that are non-zero for non-distinct-letter multisets. The general formula:

    single_block(K_N, S, w) = Σ_{ρ ∈ S_N-irreps in V_SN ⊗ V_SN^*}
                                (block-mult of ρ) · (# weight-w Pauli orbits in ρ)

For each S_N-irrep ρ:
  - Block multiplicity of ρ = `dim Hom_{S_N}(V_SN, V_SN ⊗ ρ)` (Schur-style)
  - Weight-w Pauli orbits in ρ = sum over multisets of `dim Hom_{S_N}(orbit_multiset, ρ)`

This is the **Schur-Weyl decomposition on operator space**, evaluating Frobenius reciprocity for each (ρ, multiset) pair. Tractable per case via character tables, but a single uniform closed-form for arbitrary (N, S, w) requires summing many irrep contributions.

**Structural insight:** the K_N central-weight excess over chain is driven by:
1. Antisym (sign-rep) ops: # distinct-letter multisets at weight w (clean closed-form, dominates at small N)
2. Other S_N-irrep contributions: more complex, dominate at N ≥ 5 where distinct-letter count vanishes

For K_4 N=4 w=2: excess = 23 = 1 (sign-rep antisym from S=0) + 22 (other irreps from S=1, S=0, S=2). The "antisym" mechanism is a clean but minority piece of the total excess at K_4.

**Status:** 
- Max-spin closed-form: Tier 1 derived (Dicke endpoint ladder rungs, complete identification).
- Sub-max antisym contribution: Tier 1 derived for sign-rep [1^N] (= distinct-letter multiset count), bit-exact verified for K_3 S=1/2, K_4 S=0, K_6 S=0 = 0.
- Sub-max non-sign-rep contributions: Tier 2 empirical, requires per-case S_N-character calculations on weight-w Pauli orbit decompositions.

A complete closed-form formula `f(N, S, w)` exists in principle via Schur-Weyl + character theory, but writing it as a single closed expression rather than a sum-over-irreps remains open.

### Open questions (refined post-resolution; resolved Q1/Q2/Q4 retired 2026-05-17 evening)

> **Q1 (matrix-commutator vs left-action gap), RESOLVED 2026-05-17 morning.** The gap
> is fully characterized in the appendix above (§ "Where Step 5 of the original
> proof breaks down" and § "Matrix-commutator framework: the right structural
> angle") and in `docs/ANALYTICAL_FORMULAS.md` F50 section. Briefly: `[H, A] = 0`
> reduces to `Σ_b [SWAP_b, A] = 0` (matrix-commutator sum), not to
> `Σ_b (SWAP_b(A) − A) = 0` (conjugation-action sum); the centralizer of H decomposes
> as `⊕_λ M(d_λ)` on each H-eigenspace, and the weight-w intersection is a graph-and-N
> specific algebraic question. Explicit falsification of the naive class-sum conjecture
> at K_4 N=4: `simulations/spectral/f50_irrep_decomposition_probe.py`.

> **Q2 (why K_3 N=3 specifically), RESOLVED 2026-05-17 evening.** K_3 N=3 is NOT
> algebraically special. It is the small-N manifestation of the universal
> "central-weight excess in high-symmetry topologies" pattern (this proof §
> "Resolution of the open question (full topology sweep)"). The
> structural cause: sub-max-spin sectors concentrate pure-weight mass at central
> weights only, while max-spin baseline is weight-uniform. N=3's central weight = 1
> coincides with F50's tracked weight, so the excess shows there; N ≥ 4 has central
> weight ≥ 2 and the excess shifts there too (K_4 w=2 excess 23, K_5 w=2 excess 40,
> etc.). Simulation: `f50_spin_isotypic_decomposition.py`, `f50_max_spin_closed_form.py`.

1. **Sub-max-spin single-block closed-form** (Q3, refined). For max-spin `S = N/2`,
   `single_block(S, w) = 2 if w ∈ {0, N}, else 4` is the universal Dicke-endpoint
   ladder-rungs pattern (Tier 1 derived; this proof § "Max-spin closed-form via Dicke
   endpoint ladder rungs"). For sub-max spin `S < N/2`, the corresponding `f(N, S, w)`
   in closed form is open. Empirical patterns:
   - K_3 S=1/2: (0, 2, 2, 0), the antisym piece, now closed-form via Q3' below.
   - K_4 S=0: (0, 0, 1, 0, 0); K_4 S=1: (0, 0, 26, 0, 0); K_6 S=1: (0, 0, 30, 124, 30, 0, 0).
   - K_6 S=0 = (0, 0, 0, 0, 0, 0, 0), predicted to vanish from antisym; confirmed.

2. **Q3' Sub-max non-sign-rep contributions** (partial). The sign-rep [1^N]
   contribution to `single_block(S, w)` is closed-form via distinct-letter Pauli
   multisets: `C(2, w) · C(2, N−w)` (this proof § "Partial closed-form for sub-max
   via antisymmetric Pauli orbits", 2026-05-17 night, Tier 1 derived for small cases).
   For K_4 N=4 w=2 excess = 23 = 1 (sign-rep antisym) + 22 (other irreps from S=1, S=0,
   S=2). The Schur-Weyl per-S_N-irrep decomposition of the 22 piece is open and would
   complete the closed-form via Frobenius reciprocity character calculations.

> **Q4 (does any other high-Aut graph beyond K_3 N=3 anomalize), RESOLVED 2026-05-17
> evening.** The n_XY=1 commutant sweep via efficient rank-of-`[H, ·]`-on-n_XY=1
> subspace (`simulations/spectral/f50_weight1_commutant_efficient.py`, bypasses the
> 4^N × 4^N dense Liouvillian via the observation that L A = -2γ A forces
> n_XY(A) = 1, and `[H, ·]` restricted to the n_XY=1 subspace is a 2N · 2^(N−1)
> × O(N²) · 2^(N−1) sparse matrix). Tested high-Aut graphs all show δ = 0:
>
> | graph | N | Aut size | dim ker | δ |
> |-------|---|----------|---------|---|
> | K_{3,3} (bipartite, edge-transitive) | 6 | 72 | 12 | 0 |
> | Q_3 hypercube (edge-transitive) | 8 | 48 | 16 | 0 |
> | Möbius-Kantor M_8 (Cayley Z_8 with {±1, ±3}) | 8 | 96 | 16 | 0 |
> | Petersen (vertex+edge transitive) | 10 | 120 | 20 | 0 |
>
> Consistent with the Q2 resolution: K_3 N=3 is uniquely anomalous because central
> weight = 1 coincides with the F50-tracked weight ONLY at N=3. For N ≥ 4 the
> central weight is ≥ 2 (where the excess does live, e.g. K_4 w=2 excess = 23),
> so weight-1 has no excess regardless of graph automorphism. K_3 N=3 remains the
> unique weight-1 anomaly in this sweep.

4. **N=3 algebraic-forcing meta-pattern (Q5).** Several N=3 specialties are recorded
   in the repo: F33's exact-rational decay rates (chain N=3 only; D10's
   `cos(πk/3) = ±1/2`), F69's irreducible sextic over ℚ (GHZ_3 + W_3 slice),
   `hypotheses/THE_BOOT_SCRIPT.md` OQ-294 (V-Effect 14 broken combos at N=3),
   `hypotheses/NESTED_MIRROR_STRUCTURE.md`'s 12-class refraction at N=3,
   `experiments/mirror/PRIMORDIAL_QUBIT_ALGEBRA.md`'s `w_M = 3/4` (N=3-chain only). K_3
   weight-1 extras (now resolved as the small-N face of central-weight excess) are
   another facet of "N=3 is algebraically distinguished". A synthesis tying these
   together is open.

### Status update

The F50 formula `d_real(Re = −2γ) = 2N` should be read with the K_3 N=3 caveat and with the exceptional couplings:
- **At every γ/J outside a finite set E(N, G)**: at its points real modes of the diagonal blocks exceed the count ([The count at exceptional couplings](#the-count-at-exceptional-couplings)).
- **Tier 1 lower bound `≥ 2N`**: rigorously proven via SWAP-invariant construction (Steps 1-4 of the original proof).
- **Tier 2 upper bound `≤ 2N`**: empirically verified for chain N=2..7 and most other connected graphs at N ≥ 4, but **violated at N=3 K_3 by 2** (one S_3 standard 2-dim irrep contribution). The proof's Step 5 derivation has a matrix-commutator vs conjugation-action gap that explains the missed K_3 case.

