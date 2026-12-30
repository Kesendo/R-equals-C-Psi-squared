# PROOF: Im_max(star, N, J) = J·N/2 at uniform γ

**Status:** Tier 1 derived. The star Hamiltonian factors through a hub-leaves Casimir structure on the bipartite split A = {hub}, B = {N−1 leaves}, identical in shape to the Ring N=4 K_{2,2} derivation but with the sublattice sizes 1 and N−1 instead of 2 and 2. The maximum H eigenvalue gap is J·N/2, and it is realised in the Liouvillian spectrum by the coherences between a fully polarised computational state and the E_min states at each Hamming rung.
**Date:** 2026-05-19 (Sections 1 to 3 and the anchors), 2026-07-31 (Sections 4 to 6, the scope fences and the minimiser search), 2026-12-24 (Section 6b)
**Authors:** Thomas Wicht, Claude (Opus 4.7)

## Abstract

The star (one hub, N−1 spokes) has a closed-form Hamiltonian spectral spread, and no connected graph has a smaller one. Under isotropic Heisenberg coupling J > 0 on the star bonds with uniform Z-dephasing,

    Im_max(star, N, J) ≡ max_{λ ∈ σ(L)} |Im(λ)| = J·N/2,   equivalently   Im_max/σ = Q/2  (σ = Nγ, Q = J/γ),

independently of γ and of the dephasing-to-coupling ratio. The mechanism is geometric: every bond touches the hub, so the Hamiltonian factors through the hub-leaves total spins, H = J·S_hub·S_leaves, and its largest energy gap, J·N/2, is reached when all leaves align ferromagnetically (S_L = (N−1)/2).

Three statements have to be kept apart. (i) ΔE_max(H_star) = J·N/2 is star-specific and exact at every N. (ii) The saturation `max|Im λ_L| = ΔE_max(H)` is **not** star-specific: it holds for every isotropic Heisenberg graph, connected or not, because the realising modes need only a fully polarised state at an extreme of H and [H, Σ_l Z_l] = 0; Section 6 says for every H whether it saturates. (iii) What is star-specific besides the closed form is that J·N/2 is the **minimum** over connected graphs, at every N, and that from N = 4 on the star alone attains it (Section 6b).

The bound is verified at 25 distinct anchors across N ∈ {3,4,5,6,8} and Q ∈ {0.5,…,2.5}, over 29 runs (four are Python re-runs of points the Q-sweep already covers), agreeing to a worst relative deviation of 1.98e-14, and typed as StarImMaxBoundClaim. The sibling N=4 ring (K_{2,2}) locks at the larger 3J·N/4, from its bipartite-complete Casimir gap rather than from bond count alone.

## Statement

For the open quantum system on N ≥ 3 qubits with

- Hamiltonian: isotropic Heisenberg H = (J/4) Σ_{(i,j)∈E} (X_i X_j + Y_i Y_j + Z_i Z_j), J > 0, on the star bonds E = {(0, k) : k = 1, ..., N−1} (hub site 0, leaves k);
- Dissipation: uniform Z-dephasing γ per site;

the Liouvillian L = −i[H, ·] + D[Z_l] satisfies

    Im_max(star, N, J)  ≡  max_{λ ∈ σ(L)} |Im(λ)|  =  J · N / 2

independently of γ and of the corresponding dimensionless ratio Q = J/γ. The equivalent dimensionless statement is

    Im_max / σ  =  Q / 2              with σ = N·γ.

## Empirical anchors

**Q-sweep at γ₀ = 0.05 (24 anchors, 2026-05-19, `simulations/f1_q_sweep_anchor.py`):**

| N \ Q | 0.5 | 1.0 | 1.5 | √3 | 2.0 | 2.5 |
|---|---:|---:|---:|---:|---:|---:|
| pred Q/2 | 0.2500 | 0.5000 | 0.7500 | 0.8660 | 1.0000 | 1.2500 |
| **3** | 0.2500 | 0.5000 | 0.7500 | 0.8660 | 1.0000 | 1.2500 |
| **4** | 0.2500 | 0.5000 | 0.7500 | 0.8660 | 1.0000 | 1.2500 |
| **5** | 0.2500 | 0.5000 | 0.7500 | 0.8660 | 1.0000 | 1.2500 |
| **6** | 0.2500 | 0.5000 | 0.7500 | 0.8660 | 1.0000 | 1.2500 |

All 24 anchors match Im/σ = Q/2 to machine precision. Output JSON files: `simulations/results/q_sweep_anchor/star_N{3..6}_Q{0.5..2.5}.json`. Five of the six Q values are canonical anchors from [`docs/Q_REGIME_ANCHORS.md`](../Q_REGIME_ANCHORS.md); Q = 0.5 is a below-onset probe that is not in that table.

**N=8 Q=2 anchor (γ=0.5, J=1):** Im_max = 4.000000000000002, σ = N·γ = 4, so Im/σ = 1.0 to machine precision. From the SLOW_N8 sweep (`star_N8.json`, commit 89f725e). Equivalent statement: Im_max = J·N/2 = 4 at J=1, N=8.

**Python re-runs at Q=2 (γ=0.5, J=1) for N=3..6:** `simulations/results/f1_n8_n9_metrics/star_N{3..6}_python.json` reproduce the Q=2 column of the Q-sweep table above. These are re-runs of the same code, not an independent implementation: `f1_q_sweep_anchor.py` imports its `run` from `f1_topology_heisenberg_small_n_anchor.py`, which builds the Liouvillian with the framework helper `framework.lindblad.lindbladian_z_dephasing`. Both paths therefore call the same function, so these four runs confirm reproducibility, not cross-implementation agreement.

25 distinct (N, Q) anchors across N ∈ {3, 4, 5, 6, 8} and Q ∈ {0.5, 1.0, 1.5, √3, 2.0, 2.5}, over 29 runs: 24 Q-sweep + 1 SLOW_N8 + 4 Python re-runs of Q=2 points the sweep already covers.

**Precision.** No stored anchor equals J·N/2 exactly in floating point, so these agreements are machine-precision, not bit-exact. The worst relative deviation across all 29 stored runs is **1.98e-14** (largest at N=6, where the Liouvillian is 4096 × 4096).

## Proof

### Section 1. Star Hamiltonian factors through hub-leaf total spins

Label the star sites with hub site 0 and leaves {1, 2, ..., N−1}. The bond set is E = {(0, k) : k = 1, ..., N−1}, so every bond touches the hub. Vector operators carry no arrow here: S_i = (S^x_i, S^y_i, S^z_i) and the leaf total S_L are three-component operators and the dot is their scalar product, while the same letters read as quantum numbers wherever they carry no dot and no square, as in S_L = (N−1)/2 or S_tot(S_tot+1) from Section 2 on. Using S_i · S_j = (1/4)(X_i X_j + Y_i Y_j + Z_i Z_j) for spin-1/2 operators, the bond Hamiltonian is J · S_0 · S_k for each leaf k, and the total Hamiltonian is

    H_star  =  J · Σ_{k=1}^{N−1} S_0 · S_k  =  J · S_0 · (Σ_{k=1}^{N−1} S_k)  =  J · S_0 · S_L

where S_L := Σ_{k=1}^{N−1} S_k is the total leaf-spin operator. The Hamiltonian is bilinear in the hub spin and the total leaf spin, with no internal leaf-leaf coupling.

This is the bipartite analogue of the Ring N=4 K_{2,2} construction (see [PROOF_RING_N4_DIHEDRAL_LOCK.md](PROOF_RING_N4_DIHEDRAL_LOCK.md) Section 2), with the sublattice sizes 1 (hub) and N−1 (leaves) instead of 2 and 2. The geometric source is the same: bipartite splitting plus all-pairs bonding within the bipartition gives a total-sublattice-spin form.

### Section 2. Casimir spectrum

Using the standard total-spin Casimir identity S_0 · S_L = (1/2)(S²_tot − S²_0 − S²_L) with S_tot := S_0 + S_L,

    H_star  =  (J/2) · (S²_tot − S²_0 − S²_L)
            =  (J/2) · (S_tot(S_tot+1) − 3/4 − S_L(S_L+1)).

The hub is a single spin-1/2 site, so S_0 = 1/2 always and S²_0 = 3/4. The leaf total S_L is the result of coupling N−1 spin-1/2's, so it takes:
- integer values 0, 1, 2, ..., (N−1)/2 when N−1 is even (i.e. N odd);
- half-integer values 1/2, 3/2, ..., (N−1)/2 when N−1 is odd (i.e. N even).

In both cases the maximum is S_L,max = (N−1)/2 (the fully-aligned ferromagnetic leaf state). Coupling the spin-1/2 hub to S_L gives two possible totals: S_tot = S_L + 1/2 (hub aligned with leaves) or S_tot = S_L − 1/2 (hub anti-aligned), the second requiring S_L ≥ 1/2.

For each fixed S_L ≥ 1/2 sector, H_star has exactly two eigenvalues:

| S_tot         | E = (J/2)·(S_tot(S_tot+1) − 3/4 − S_L(S_L+1))    |
|---|---|
| S_L + 1/2    | (J/2)·[(S_L+1/2)(S_L+3/2) − 3/4 − S_L(S_L+1)] = (J/2)·S_L  |
| S_L − 1/2    | (J/2)·[(S_L−1/2)(S_L+1/2) − 3/4 − S_L(S_L+1)] = (J/2)·(−S_L−1)  |

The energy gap within the fixed-S_L sector is

    ΔE(S_L)  =  E(S_L+1/2) − E(S_L−1/2)  =  J · (S_L + 1/2).

The S_L = 0 sector, which exists whenever N is odd, is the exception: it admits only S_tot = 1/2 and so carries a single level, E = 0, with no gap defined. It is not the maximum and does not enter Section 3. (The measured star spectra confirm this: at N = 3, 5, 7 the value E = −J/2 that a two-levels-in-every-sector reading would predict is absent.)

### Section 3. Maximum H eigenvalue gap

The upper level J·S_L/2 rises and the lower level −J·(S_L+1)/2 falls with S_L, so both extremes of H lie at the maximum S_L = (N−1)/2 (all N−1 leaves fully aligned ferromagnetically):

    ΔE_max(H_star)  =  J · ((N−1)/2 + 1/2)  =  J · N / 2.

The maximally-aligned state is the ferromagnetic eigenstate with S_tot = N/2 (energy +(J/2)·(N−1)/2 = +J·(N−1)/4); the anti-aligned state at the same S_L is S_tot = (N−2)/2 (energy −J·(N+1)/4). Their gap is J·N/2 exactly.

### Section 4. No L-mode exceeds the bound

Write L = K + D with K = −i[H, ·] and D[ρ] = Σ_l γ_l (Z_l ρ Z_l − ρ), both as superoperators on the Hilbert-Schmidt space of operators.

Because each jump operator Z_l is Hermitian, D is **self-adjoint** with respect to the Hilbert-Schmidt inner product, and it is negative semidefinite. K is anti-Hermitian and normal, with spectrum {−i(ω_α − ω_β) : ω_α, ω_β ∈ σ(H)}.

Let v be an eigenvector of L with eigenvalue λ. Then λ = ⟨v, Lv⟩/‖v‖², and since ⟨v, Dv⟩ is real,

    Im(λ)  =  ⟨v, Kv⟩ / (i·‖v‖²)

which lies in the convex hull of spec(K)/i = {ω_β − ω_α}, i.e. in [−ΔE_max, +ΔE_max]. Hence

    max |Im(λ_L)|  ≤  max{|ω_α − ω_β| : ω_α, ω_β ∈ σ(H_star)}  =  ΔE_max(H_star)  =  J · N / 2.

This is a numerical-range argument and it holds for any γ_l ≥ 0, uniform or not.

**The hypothesis that carries it is the Hermiticity of the jump operators**, not the informal statement that the dissipator "only adds real decay". The informal version is false. Counterexample, verified in the gate: one qubit, H = 0 (so ΔE_max = 0), single jump operator c = I + iY. The generator is trace preserving, unital and has all Re λ ≤ 0, yet its spectrum is {0, 0, −2+2i, −2−2i}, so max|Im λ| = 2 > 0 = ΔE_max. What that dissipator lacks is self-adjointness: ‖D − D†‖ = 5.6569. Here the identity in the jump carries a Hamiltonian along, D[I + iY]ρ = D[Y]ρ − i[−Y, ρ], and the 2 is its spread. A dissipator with traceless jumps can turn as well: the cyclic hops 1 → 2 → 3 → 1 on three levels, unital too, have the eigenvalues −3/2 ± i√3/2.

### Section 5. Liouvillian eigenmodes realising the bound

Equality in Section 4 forces v into the extremal eigenspace of K **and** forces v to be an eigenvector of D. That is a joint condition, and it is not automatic: the extremal H-coherence block is not D-invariant. A generic rank-1 product |Ψ_+⟩⟨Ψ_−| between the two extremal multiplets of Section 3 is therefore **not** an L-eigenoperator: the products span (N−1)(N+1) dimensions, and 2(N−1) of these are modes.

The realisers are a specific sub-family, and what selects them is the Z-eigenbasis, not the Casimir structure. Let

    |ferro⟩  :  a fully polarised computational state, |0…0⟩ or |1…1⟩
    |β_k⟩    :  the E_min eigenstate with k sites turned against |ferro⟩, k = 1, …, N−1.

Two facts make this well posed. First, |ferro⟩ is the H **maximum**: each bond term J·S_i·S_j has largest eigenvalue +J/4 on the triplet, and |ferro⟩ is triplet on every bond simultaneously, so it attains all of them at once, at energy J·B/4 = J(N−1)/4 for the star's B = N−1 bonds. (With the convention J > 0 the fully polarised state is the top of the spectrum, not the ground state.) Second, |β_k⟩ exists at E_min for **every** k in 1..N−1: the E_min multiplet has S_tot = (N−2)/2 at S_L = (N−1)/2, and its S_z values run over −(N−2)/2 … +(N−2)/2, which is exactly the rungs k = 1 … N−1. This fixes the mode count below, and from N = 4 on the star is the only connected graph that has it: a minimum that reaches rung 1 gives a spread of J/2 times the largest Laplacian eigenvalue of the graph, at most J·N/2, and Section 6b leaves that to the star. On the chain, the ring and the complete graph the minimum sits in the middle, on rung 2 at N = 4, on 2 and 3 at N = 5 and on 3 at N = 6.

|ferro⟩ is a Z-product state, so Z_l|ferro⟩ = s|ferro⟩ with one sign s for every l, and s·Σ_l Z_l is N on it and N − 2k on |β_k⟩. Under **uniform** γ the dissipator therefore acts on |β_k⟩⟨ferro| as the scalar

    D[ |β_k⟩⟨ferro| ]  =  γ·( (N − 2k) − N )·|β_k⟩⟨ferro|  =  −2γk · |β_k⟩⟨ferro|

and since |β_k⟩ sits at E_min while |ferro⟩ sits at E_max,

    L |β_k⟩⟨ferro|  =  ( −2γk  +  i · J·N/2 ) · |β_k⟩⟨ferro|

exactly. Combined with Section 4, the bound is achieved:

    Im_max(star, N, J)  =  J · N / 2.

Counting: two polarised extremes × (N−1) rungs × two signs of Im gives **4(N−1)** eigenvalues at |Im| = J·N/2 **counted with multiplicity**, measured as 8, 12, 16, 20 at N = 3, 4, 5, 6. The distinct values number 2(N−1), each of multiplicity 2.

**Uniform γ is required here.** Under site-dependent γ_l the dissipator acts on the (0,1) coherence block as diag(−2γ_l) rather than as a scalar, no longer commutes with the one-magnon Hamiltonian, and the saturation fails. Measured (star, J = 1):

| N | γ profile | max\|Im\| | J·N/2 |
|---|---|---:|---:|
| 3 | (2.0, 0.5, 0.5) | 1.032100016 | 1.5 |
| 4 | (2.0, 0.5, 0.5, 0.5) | 1.592689809 | 2.0 |
| 4 | (0.1, 0.2, 0.3, 0.4) | 1.981222484 | 2.0 |
| 5 | (0.11, 0.29, 0.47, 0.65, 0.83) | 2.440907393 | 2.5 |

**On the star no profile but the uniform one attains J·N/2.** By Section 4 a mode that attains it lies in the extremal eigenspace of K, so it is a combination of the products |β_k⟩⟨τ_m|, |τ_m⟩ the symmetric state of weight m in the E_max multiplet, and it is an eigenvector of D, which multiplies the entry (x, y) by −2·Σ γ_l over the sites where x and y differ. No amplitude of |β_k⟩ on weight k vanishes, the leaves being symmetric and the hub flipped with probability (N−k)/N, nor one of |τ_m⟩ on weight m. So for one pair (k, m), 1 ≤ k ≤ N−1, that sum is the same for every x of weight k and every y of weight m. If m is 0 or N, exchanging a flipped site a for an unflipped b gives γ_a = γ_b. If not, take y with y_a ≠ y_b and exchange x_a ≠ x_b: the sum changes by ±(γ_a + γ_b), so every rate is zero. Other graphs can differ: on K_4 the profile (a, a, b, b) attains the spread 3J, with a product of two singlets.

The Section 4 bound survives non-uniform γ; the Section 5 saturation does not.

### Section 6. What the saturation is, and is not, a property of

The equality `max|Im(λ_L)| = ΔE_max(H)` is **not** special to the star, and Sections 4 and 5 already prove it in general. Neither used the star geometry. Restating the two steps without it:

- **Bound.** Section 4 used only that the jump operators are Hermitian. Any graph, any γ_l ≥ 0.
- **Attainment.** Section 5 needed |ferro⟩ to be an extreme of H, that it be a Z-product state, and that the opposite extreme lie in a single Hamming rung. For isotropic Heisenberg on **any** graph: |ferro⟩ attains the maximum +J/4 of every bond term simultaneously, so it is the global maximum at J·B/4; H commutes with Σ_l Z_l, so an E_min eigenvector may always be chosen inside one rung k; and then |β⟩⟨ferro| has definite Hamming weight k and the dissipator acts on it as the scalar −2γk.

So `max|Im λ_L| = ΔE_max(H)` for isotropic Heisenberg on any graph under uniform dephasing. Only the rungs that hold an E_min state realise; on the star that is every rung 1..N−1. On a connected graph the modes at |Im| = ΔE_max number four times the dimension of the E_min level. Such a mode, or its adjoint, is a combination of products |β⟩⟨τ_m| whose entries (x, y) all have the same Hamming distance, since γ > 0, and only m = 0 and m = N allow that; two polarised states and two signs of Im make the four. Four sites give 12 on the star, 4 on the chain and on the ring, and 8 on K₄, whose lowest level holds two singlets. Measured for chain, ring and complete at N = 3..6, an asymmetric six-vertex graph (|Aut| = 1) and a disconnected K₃ ⊔ K₃ at N = 6, agreeing to the last printed digit in every case.

What is star-specific is the **value**: ΔE_max(H_star) = J·N/2, the smallest any connected graph has (Section 6b).

**Which H reach their spread.** The equality case of Section 4 decides it for every H. An eigenvector v of L at |Im λ| = ΔE_max lies in the extremal eigenspace of K, so v or its adjoint is a combination of products |β⟩⟨τ|, β in the lowest level of H and τ in the highest; and it is an eigenvector of D. Conversely, a v with both properties is an eigenvector of L at that height. D multiplies the entry (x, y) by −2·Σ γ_l over the sites where x and y differ. So H reaches its spread exactly when some nonzero combination of products |β⟩⟨τ|, β in the lowest level of H and τ in the highest, has all its entries at one value of that sum; at equal rates γ > 0, at one Hamming distance. The number of independent ones is the number of eigenvalues of L at Im λ = ΔE_max, with multiplicity; the gate compares the two.

A fully polarised extreme gives one when also [H, Σ_l Z_l] = 0, the opposite level then holding a state of definite weight. An H diagonal in Z gives one at any rates, any |x⟩⟨y|: Z_0 − Z_1 for example, whose polarised states lie at 0 between the extremes ±2. The XY chain (1/4)·Σ(XX+YY) and the transverse-field Ising chain (1/4)·ΣZZ + (1/2)·ΣX give none: on four sites at γ = 0.5 they stop at 1.4398736 against the spread 2.2360680, and at 3.7344319 against 4.1883993.

### Section 6b. No connected graph has a smaller spread

With P_b the projector onto the singlet of bond b, S_i · S_j = 1/4 − P_b, so H = J·(B/4 − Σ_b P_b). The polarised states have P_b = 0 on every bond, and for J > 0

    ΔE_max(H)  =  J · λ_max(Σ_b P_b).

Sections 1 to 3 give λ_max = n/2 for the star on n sites; a single bond, n = 2, has λ_max = 1 and counts as a star here.

**J·N/2 is a lower bound for every graph in which each site has a bond.** Keep as few of its bonds as still reach every site. No three of them form a triangle or a path, since one bond of the triangle, or the middle bond of the path, could be left out; so they form stars on separate sites, with n_1 + n_2 + ... = N sites together. Their λ_max add up to N/2, and the bonds left out, being projectors, can only raise it.

**From N = 4 on, only the star attains it among connected graphs.** Bonds of which any two share a site form a star or a triangle, so a connected graph on N ≥ 4 sites that is not a star has two bonds without a common site. Take a largest set of bonds of which no two share a site; it has at least two. Every site outside it has a bond to an end of one of them: add one such bond for each of these sites. No chosen bond receives one at both ends, since those two in its place would make the set larger. So the bonds form at least two stars on separate sites that together reach every site. Since the graph is connected, some bond (i, j) of it joins two of these stars. Take every star in a state of its highest level, and turn one of the two as a whole, which keeps its level, until ⟨S_i⟩ · ⟨S_j⟩ ≤ 0. In the product of these states ⟨P_(i, j)⟩ = 1/4 − ⟨S_i⟩ · ⟨S_j⟩ ≥ 1/4, and therefore

    ΔE_max  ≥  J · (N/2 + 1/4).

At N = 3 the triangle ties with the star, both at 3J/2.

### Section 7. The dimensionless form

The formula Im_max = J·N/2 depends on J but not on γ. Translating to the dimensionless ratio Im/σ where σ = N·γ:

    Im_max / σ  =  J · N / 2 / (N · γ)  =  J / (2 · γ)  =  Q / 2.

This is the Q-universal lock observed in the 24-anchor Q-sweep table.

## Which topologies admit the elementary Casimir derivation

This section is about which graphs give a *closed form* for ΔE_max by the argument of Sections 1 to 3. It is not about which graphs saturate: by Section 6, all of them do.

The Casimir derivation applies to any topology where the Heisenberg Hamiltonian factors through a single total-sublattice-spin bilinear `H = J · S_A · S_B`. This requires:

1. Bipartite splitting: sites partition into A ⊔ B with no internal bonds (no A-A or B-B edges).
2. All-pairs bonding: every site in A is bonded to every site in B (bipartite-complete).

The two that carry a claim of their own here:

- **Star** (|A| = 1, |B| = N−1): hub-only A with all N−1 leaves in B, all (hub, leaf) bonds present. Always bipartite-complete for any star. Max H gap = J·N/2.
- **Ring N=4 / K_{2,2}** (|A| = |B| = 2): the 4-cycle has exactly 4 bonds = all (A, B) pairs. Max H gap = 3J = (3/4)·J·N at N=4.

For longer cycles the bipartite-complete condition fails (the 6-cycle is bipartite but has only 6 bonds versus K_{3,3}'s 9; analogously for higher even cycles). For odd-N rings the bipartite condition itself fails. Among the *rings*, then, only N=4 admits the derivation.

- **Complete K_N**: the whole graph is one block, H = (J/2)(S²_tot − 3N/4), the simplest Casimir of the three. It gives ΔE_max = J·N(N+2)/8 at even N and J·(N−1)(N+3)/8 at odd N, verified at N = 3..8 (1.5, 3, 4, 6, 7.5, 10). At N=4 this coincides with the ring's 3J, which is why bipartite-completeness cannot be what produces that value.

Every K_{a,b} with a ≤ b follows the same way: ΔE_max = J·a(b+1)/2, from the polarised states at J·ab/4 down to S_A = a/2, S_B = b/2, S_tot = (b−a)/2 at −J·a(b+2)/4. The star is a = 1, the 4-cycle a = b = 2.

Among all connected graphs, the star's closed form is the **minimum** (Section 6b). An exhaustive search over every connected graph on N vertices (38 at N=4, 728 at N=5, 26704 at N=6) agrees: a minimum ΔE_max of exactly J·N/2 in each case, attained by the N stars and by nothing else.

## Verification

- The gate: [`simulations/star_saturation_gate.py`](../../simulations/star_saturation_gate.py), covering the Casimir closed form (N=3..7), the star law across (J, γ), the universality of the saturation across topologies, the realising modes and their count, which H reach their spread, all three scope fences (non-uniform γ, non-ferromagnetic H, non-Hermitian jumps), the minimiser search and the two steps of Section 6b on the same graphs, the additive composition of disconnected components, and the stored-anchor precision.
- Python anchors at 24 (N, Q) anchors × γ₀=0.05: [`simulations/f1_q_sweep_anchor.py`](../../simulations/f1_q_sweep_anchor.py) → `simulations/results/q_sweep_anchor/star_N{3..6}_Q{0.5..2.5}.json`.
- C# N=8 anchor (γ=0.5, J=1): [`compute/RCPsiSquared.Core.Tests/F1/F1GeneralTopologyN8BlockSpectrumTests.cs`](../../compute/RCPsiSquared.Core.Tests/F1/F1GeneralTopologyN8BlockSpectrumTests.cs) → `star_N8.json`. That test asserts the F1 palindromic-pairing identity; `MaxImag` is one of the statistics it logs, not something it asserts, so it anchors this claim as recorded data rather than as a test.
- Typed claim: [`compute/RCPsiSquared.Core/Symmetry/StarImMaxBoundClaim.cs`](../../compute/RCPsiSquared.Core/Symmetry/StarImMaxBoundClaim.cs) (Tier 1 derived) with `Predict(N, J)` returning J·N/2 and `PredictImOverSigma(Q)` returning Q/2.

## Cross-references

- Parent: [F1PalindromeIdentity](../../compute/RCPsiSquared.Core/F1/F1PalindromeIdentity.cs) (the F1 master under which this Im-max bound is verified by the same SLOW_N* sweep infrastructure that scaffolded the Q-sweep).
- Sister Im-max bound (same Casimir technique, N=4-specific): [PROOF_RING_N4_DIHEDRAL_LOCK.md](PROOF_RING_N4_DIHEDRAL_LOCK.md) and [`RingN4DihedralLockClaim.cs`](../../compute/RCPsiSquared.Core/Symmetry/RingN4DihedralLockClaim.cs).
- Sister Q-universal lock: ring N=6 at 0.717129·J·N = ((5+√13)/12)·J·N, a quadratic surd from the exact S_z=0 characteristic polynomial, no Bethe ansatz needed at that N (see [`hypotheses/F1_DISSIPATION_GAP_PATTERN.md`](../../hypotheses/F1_DISSIPATION_GAP_PATTERN.md) "Ring N=6 dihedral lock" section). Bethe is what the general-N constant needs.
- Companion typed claim from the same May 2026 sharpening sprint: [F4KernelDimensionByComponentsClaim](../../compute/RCPsiSquared.Core/Symmetry/F4KernelDimensionByComponentsClaim.cs) (kernel-dim factorisation across components, Tier 1 derived 2026-05-19).
- Cavity picture this Im-max bound lives inside: [`experiments/spectral/STAR_CONFOCAL_LIMIT.md`](../../experiments/spectral/STAR_CONFOCAL_LIMIT.md) (the point-focus reading of the optical-cavity framework).
- Cavity framework parent: [`experiments/dynamics/OPTICAL_CAVITY_ANALYSIS.md`](../../experiments/dynamics/OPTICAL_CAVITY_ANALYSIS.md) (the April 2026 Fabry-Perot reading of qubit chains under Heisenberg + Z-dephasing).
- F50 SWAP-invariance framework (the weight-1 degeneracy substrate): [`docs/proofs/PROOF_WEIGHT1_DEGENERACY.md`](PROOF_WEIGHT1_DEGENERACY.md) and [`F50WeightOneDegeneracyPi2Inheritance.cs`](../../compute/RCPsiSquared.Core/Symmetry/F50WeightOneDegeneracyPi2Inheritance.cs).
- Q-anchor canonical table: [`docs/Q_REGIME_ANCHORS.md`](../Q_REGIME_ANCHORS.md).
