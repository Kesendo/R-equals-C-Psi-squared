# PROOF: At XY-Weight 1 Nothing Else Commutes (2N Operators on Every Connected Graph with Equal Bonds, Eight on the Triangle)

**Status:** Tier 1 derived, for H = Σ_bonds J_ij·(XX + YY + ZZ) on every connected graph with N ≥ 2 sites. With one strength on every bond, the operators of XY-weight 1 that commute with H are the 2N sums T_c^(X), T_c^(Y) and their combinations, and nothing else; the triangle, three sites with all three bonds, is the one exception and has eight. On a graph in which some two sites are not joined the bonds need not be equal: there it is 2N for all strengths of one sign, and on a tree for any strengths. What unequal bonds can add is in [section 6](#6-bonds-of-unequal-strength).
**Date:** 2026-12-23
**Registry:** [F50](../ANALYTICAL_FORMULAS.md#f50)
**Authors:** Thomas Wicht, Claude
**Builds on:** [the weight-1 degeneracy](PROOF_WEIGHT1_DEGENERACY.md) (the 2N sums, the triangle's two extra operators, and what the count says about the Liouvillian)
**Gate:** [`simulations/spectral/f50_weight1_upper_bound.py`](../../simulations/spectral/f50_weight1_upper_bound.py) (under a minute)

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader: hidden on GitHub, read by every session, agent and hook)

Named in repo primitives: the operators on the cells |a><b| with a and b one site apart (Hamming distance 1, the blocks (p, p + 1) and their transposes) that commute with a sum of exchanges.

Hits: docs/proofs/PROOF_WEIGHT1_DEGENERACY.md (the 2N sums, the triangle's extras, the counts at every weight up to six sites, the count on the Liouvillian off E(N, G)); docs/ANALYTICAL_FORMULAS.md F50 and compute/RCPsiSquared.Core/Symmetry/F50WeightOneDegeneracyPi2Inheritance.cs (the same, registered and typed); docs/proofs/PROOF_UNIFORM_LAW.md (Lemma A1's orbit sum T_1 lives in the same blocks; that the rows Omega_s hold nothing else is a census there, and at s = 1, omega = 0 it is this theorem on the chain); experiments/spectral/DEGENERACY_PALINDROME.md (the least count at every weight, for any bond strengths); compute/RCPsiSquared.Diagnostics.Tests/Foundation/XxzWeightOneCommutantGateTests.cs (the same blocks on the open XXZ chain, exact ranks to N = 8, and on the ring to N = 7); compute/MirrorWorld/Formulas.cs F50_Weight1Degeneracy (the count, with the triangle's 8); compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, arc site_resolved_vacuum_block (the total-spin ladder S^-P_m on the chain, this page's table with one number at one p, and the 6N - 4 modes on the line); docs/CAUGHT_ERRORS.md, 2026-10-07 (d_real(1) = 2N called proven while the upper bound was measured; F50 as the count at special gamma/J).

Adjacency: docs/ANALYTICAL_FORMULAS.md F152 (the Laplacian weighted with the bond strengths as the block (0, 1), the end p = 0 here); docs/proofs/PROOF_F4_KERNEL_DIMENSION_BY_COMPONENTS.md (F4, the same question at weight 0, where a connected graph has N + 1); docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md (F158, what commutes with H and with every jump); docs/proofs/PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA.md (F157, a kernel read as a commutant, of H and one seat's projector); named, not joined.

F50 or its count is named in docs/GLOSSARY.md, the Diagnostics witnesses (ExceptionalCouplingWitness), hypotheses/GAMMA_IS_LIGHT.md and reflections/. Searched without a hit: fw.Confirmations.

Words: a loaded triangle is one that carries a nonzero theta for the table at hand (section 2); theta is not the XXZ angle of PROOF_WEIGHT1_DEGENERACY; a piece is a connected component; D_q is no dissipator.
-->

## What this is about

A network of qubits is held together by Heisenberg bonds. Up to a factor and a constant, each bond is the exchange of its two qubits' states. Now take an operator that acts with X or Y on one site and with nothing but Z on some of the others, or a sum of such operators: in the words of these pages it has XY-weight 1. Which of them commute with the Hamiltonian? The answer counts something one can see. If every qubit is dephased along Z at the same rate γ, an operator of weight 1 is weakened at the rate 2γ, and if it commutes with H, that quiet fading is all that ever happens to it.

Some are easy to find. Add up all the strings that have one X and c letters Z. Exchanging two sites only reorders the sum, so it commutes with every bond, whatever the network looks like. With X or Y and c = 0, …, N − 1 these are 2N operators, T_c^(X) and T_c^(Y) ([the weight-1 degeneracy](PROOF_WEIGHT1_DEGENERACY.md)). This page proves that beyond their combinations there are no others: on a connected network with equal bonds, an operator of weight 1 that commutes with the sum of the bonds commutes with each of them. One network is different, three qubits in a triangle. There two more operators commute with the sum of the three bonds, though with none of the three.

The proof shows why it is the triangle, and why only when it stands alone. Written as a table of numbers, an operator that commutes with H does not notice when two neighbours are exchanged, as long as they do not form a triangle with the site it turns. In a triangle the three exchanges are tied to one another and may share one common value; in the triangle that stands alone it is a spin current running round the three sites. A fourth site joined to one or two of the corners forbids such a value, whatever the strengths of the bonds, and with equal bonds so does one joined to all three. What is left then is the triangle alone.

If some two qubits of the network are not joined, the bonds need not even be equally strong, as long as all of them pull the same way. On a chain not even that matters.

## 1. The operator as a table

Let G be a connected graph on N ≥ 2 sites, l ∼ j for a bond, and

H = Σ_bonds J_ij·(X_iX_j + Y_iY_j + Z_iZ_j),  J_ij = J_ji real and not 0.

Each bracket is 2·SWAP_ij − 1, so an operator W commutes with H exactly when Σ_bonds J_b·[SWAP_b, W] = 0.

A basis state is the set x of the sites that are at 1. An operator of XY-weight 1 changes the state of exactly one site. H keeps the number of ones, so the part of W that turns a 0 into a 1 and the part that turns a 1 into a 0 commute with H separately, and taking adjoints carries one kind into the other. It is enough to count the first kind and double. Such an operator is a table of numbers F(x, j), one for each set x and each site j outside it:

W|x⟩ = Σ_{j ∉ x} F(x, j)·|x + j⟩,

where x + j is x with j added, and every table is an operator of XY-weight 1. H keeps |x| = p, so each p = 0, …, N − 1 can be treated on its own.

In the 2N sums F(x, j) depends on p alone, and every such table comes from them: the Z letters of T_c have on x the value of the elementary symmetric polynomial e_c of N − 1 − p numbers +1 and p numbers −1, a polynomial of degree c in p, and N polynomials of the degrees 0, …, N − 1 span every function of p = 0, …, N − 1.

**Theorem.** *Let W be an operator of XY-weight 1 that commutes with H.*

*(a) If all bonds are equally strong, its table F(x, j), |x| = p, is one number for each p, unless G is the triangle. So the operators of XY-weight 1 that commute with H form a space of dimension 2N. On the triangle the dimension is 8.*

*(b) If some two sites of G are not joined, the table is one number for each p from 1 to N − 2, whatever the strengths. At p = 0 and p = N − 1 it is a zero mode of the Laplacian weighted with the strengths. With z independent zero modes the dimension is 2N + 4(z − 1). It is 2N on every tree, and wherever all strengths have one sign.*

Write s_jl x for x with the states of j and l exchanged, z_l(x) = +1 if l is at 0 in x and −1 if it is at 1. Where j and l are not joined, put J_jl = 0.

**Lemma 1.** *The table F commutes with H exactly when, for every p,*

(1)  Σ_{l∼j} J_jl·z_l(x)·(F(x, j) − F(s_jl x, l)) = 0  *for every x with |x| = p and every j ∉ x,*

(2)  J_ki·(F(u + k, j) − F(u + i, j)) = J_jk·(F(u + j, i) − F(u + k, i)) = J_ij·(F(u + i, k) − F(u + j, k))  *for every three sites i, j, k and every set u of p − 1 other sites.*

*Proof.* The matrix element of Σ_b J_b·[SWAP_b, W] from x to y is Σ_b J_b·(W(s_b y, x) − W(y, s_b x)), where W(y, x) is F(x, j) if y = x + j and 0 otherwise. It can differ from 0 only if y has one 1 more than x and the two differ at one site or at three. If y = x + j, only the bonds at j contribute, a bond (j, l) with −J_jl·z_l(x)·(F(x, j) − F(s_jl x, l)). If x = u + i and y = u + j + k, only the bonds (i, j) and (k, i) contribute, and the sum is the third member of (2) minus the first; x = u + j and x = u + k give the other two differences. ∎

## 2. Exchanges away from the turned site

From here on 1 ≤ p ≤ N − 2, until section 5. If i, j, k do not form a triangle, one of the three J in (2) is 0, so all three members are 0. If they do, the members are only equal to each other. Call their common value

θ(u; i, j, k) = J_ki·(F(u + k, j) − F(u + i, j)).

It changes its sign when two corners change places. For a given table and a given p, a triangle is **loaded** if θ(u; i, j, k) ≠ 0 for some u.

**Lemma 2.** *F(·, j) does not change when the two ends of a bond are exchanged that does not touch j and forms no loaded triangle with j. So it does not change either when two sites are exchanged that are joined by a path of such bonds.*

*Proof.* Let (i, k) be the bond. If x holds both ends or none, exchanging them does nothing. Otherwise the change is ±(F(u + k, j) − F(u + i, j)), which is 0 off a triangle and ±θ(u; i, j, k)/J_ki = 0 on one that is not loaded. The exchanges along a path generate the exchange of its ends. ∎

The next section says where a loaded triangle can stand, and section 4 what follows where there is none. In both the strengths may be any, unless they are said to be equal.

## 3. A loaded triangle needs every two sites joined

**Lemma 3.** *A site joined to two corners of a loaded triangle is joined to the third as well, and every triangle among these four sites is loaded. If all bonds are equally strong, there is no such site.*

*Proof.* Let (i, j, k) be the triangle and m joined to i and k. If m were not joined to j, the bonds (i, m) and (m, k) would form no triangle with j, and by Lemma 2 the exchange of i and k would leave F(·, j) as it is: θ = 0 for every u.

So every two of the four sites are joined. Call them a, b, c, d. Fix the states of all other sites and let the four hold one 1. Look from a corner a that is at 0, and carry the 1 once round the other three. Each step changes F(·, a) by the θ of the face that a forms with the two sites of the step, divided by the strength of the bond between these two, and the three changes add up to 0. A face has one value for each sense of going round it, the same from all three corners, and the opposite one for the opposite sense. Give each of the four faces the sense it has as part of the surface of the tetrahedron, and let t_b be the value of the face opposite b. The three faces at a are passed all in this sense or all against it, so

(3)  t_b/J_cd + t_c/J_bd + t_d/J_bc = 0,

and the same with the names exchanged for each of the other corners. If the four hold two 1s, a and one other corner are at 0, and carrying that other 0 round gives (3) again. These two cases are all the u there are. Now suppose that one of the four values is 0, say t_d. Then (3) at a, b and c is three equations for t_a, t_b and t_c, with the determinant 2/(J_ad·J_bd·J_cd) ≠ 0, so all four are 0. So if one face is loaded, all four are.

If all bonds are equally strong, (3) says that the three t_b with b ≠ a add up to 0, for each corner a. So every t_a equals the sum T of all four, hence T = 4T, and all are 0. ∎

**Lemma 4.** *If a triangle is loaded, every two sites of G are joined.*

*Proof.* Let C be a largest set of sites that contains the triangle, and in which every two sites are joined and every triangle is loaded. Suppose a site m outside C is joined to two sites i and k of C. By Lemma 3 for the triangles (i, j, k) it is joined to every j of C. Any two sites of C lie in a loaded triangle of C, so by Lemma 3 they form a loaded triangle with m too, and C with m would be a larger such set. So every site outside C is joined to at most one site of C.

Suppose C is not all of G. Since G is connected, a site m outside C is joined to a site j of C. Let i and k be two other sites of C. Neither m nor any neighbour v ≠ j of m, which lies outside C too, is joined to both i and k. So by Lemma 2 neither F(·, m) nor any of these F(·, v) changes when i and k are exchanged. Compare (1) at m for a set x and for s_ik x. The signs z_l are the same, since i and k are no neighbours of m, and so are all the terms but the one of j: there F(s_jm x, j) stands in the one and F(s_ik s_jm x, j) in the other. So these two are equal. As x runs through the sets without m, s_jm x runs through all the sets without j. So F(·, j) does not change when i and k are exchanged, and θ(u; i, j, k) = 0 for every u. But (i, j, k) is loaded. ∎

## 4. Where no triangle is loaded

Suppose now that no triangle is loaded. By Lemma 2, for every site v, F(·, v) does not change when the ends of any bond away from v are exchanged.

Suppose further that F(·, v) = c is one number. For a neighbour q of v and a set x ∌ v put D_q(x) = c − F(s_vq x, q). Then (1) at v is

(4)  Σ_{q∼v} J_vq·z_q(x)·D_q(x) = 0.

**Lemma 5.** *(a) No D_q(x) changes when neighbours of v are exchanged in x. (b) If x holds some neighbours of v but not all of them, all J_vq·D_q(x) are equal.*

*Proof.* (a) The exchanges of q with the other neighbours n generate all permutations of the neighbours, so take one of these. Since s_vq s_qn = s_vn s_vq, F(s_vq s_qn x, q) = F(s_vn s_vq x, q), and by Lemma 2 this is F(s_vq x, q), since the bond (v, n) does not touch q. (b) Let q and m be two neighbours. By (a) the neighbours may be exchanged in x until z_q and z_m differ. Compare (4) at x and at s_qm x. Only the two signs have changed places, so (z_q − z_m)·(J_vq·D_q − J_vm·D_m) = 0. ∎

**Lemma 6 (the constant spreads).** *Let m be a neighbour of v with F(·, v) = F(·, m) = c. Then F(·, q) = c for every neighbour q of v.*

*Proof.* D_m = 0, so by Lemma 5(b) every D_q(x) is 0 when x holds some neighbours of v but not all. Let x hold all or none, and suppose D_q(x) ≠ 0 for some q. Put y = s_vq x, and let C be the piece of G without q that contains v. Any two sites of C may be exchanged in F(·, q), since the bonds inside C do not touch q. Now v has a neighbour in C, for m is not q, since D_m = 0. If y were not constant on C, then after such exchanges v and one of its neighbours n in C would differ in y, and this new y is s_vq x′ for a set x′ in which n and q differ. Such an x′ holds some neighbours of v but not all, so D_q would be 0. So y is constant on C, which says that x has one and the same value on q and on all of C except v.

Now suppose D_q′(x) ≠ 0 for a second neighbour q′. It lies in C, so x has the same value on both. A site outside C reaches q without entering C, hence without passing q′, and q is joined to v; so it lies in the corresponding piece for q′. So x is constant on all sites but v, and p = 0 or p = N − 1, which is excluded. Hence at most one of the D_q(x) is not 0, and by (4) none is. So F(s_vq x, q) = c for every x without v, and s_vq x runs through every set without q. ∎

**Lemma 7 (where it starts).** *G contains a bond (l, q) with F(·, l) = F(·, q) = one number.*

*Proof.* If G has no site whose removal disconnects it, let B′ be all of G; then there is no site r in what follows. Otherwise let B′ be an end of G (a leaf block, in the language of graphs): a part of at least two sites, connected, without such a site of its own, and joined to the rest of G at a single site r.

Let l ≠ r be a site of B′. Its neighbours all lie in B′, and G without l is connected, so by Lemma 2 F(·, l) = c_l is one number. If B′ is a single bond, it holds r, since without r it would be all of G, and N = 2 has no p from 1 to N − 2. Then (4) at l has one term and says F(·, r) = c_l, and this bond is the one we want.

Otherwise every site of B′ has at least two neighbours in B′, and B′ without r is connected and has a bond. Suppose c_l ≠ c_q for every bond (l, q) of B′ away from r. Take one and put κ = J_lq·(c_l − c_q) ≠ 0. Read Lemma 5 and (4) at the site l. There J_lq·D_q = κ, so J_ln·D_n(x) = κ for all neighbours n of l whenever x holds some of them but not all, and then (4) says that x holds exactly half of them. Such x exist, since 1 ≤ p ≤ N − 2: one neighbour in x, one not, the other sites at will.

Suppose l has a non-neighbour w. In such an x exchange w with a neighbour of l that differs from it. The number of neighbours held changes by one, so it is no longer half; so now x holds all or none, and l has exactly two neighbours. If r were not one of them, J_ln·(c_l − c_n) = κ for both, and (4) at an x that holds both or none of them, which exists since l, its two neighbours and w are four sites, would give 2κ = 0. So l has exactly two neighbours, one of them r.

If there is an r, B′ is not all of G, so every site l ≠ r of B′ has a non-neighbour, and the last paragraph applies to all of them. So each site of B′ without r has one neighbour there, so it is a single bond (l, q), and B′ is the triangle (l, q, r). Let y be a set without r, and read (4) and Lemma 5 at l for x = s_lr y, which holds r if y holds l. If y holds one of l and q but not both, they say J_lr·(c_l − F(y, r)) = κ, and otherwise J_lr·(c_l − F(y, r)) = −κ. At q the difference κ has the other sign: J_qr·(c_q − F(y, r)) = −κ in the first case and κ in the second. So c_l − c_q is κ·(1/J_lr + 1/J_qr) by the first and −κ·(1/J_lr + 1/J_qr) by the second. Sets y of both kinds exist, since there is a site outside B′. So c_l = c_q, a contradiction.

If there is no r, B′ is all of G. No site can have a non-neighbour, since it would need r. So any two sites are neighbours, and there are at least three. For the site l, J_ln·(c_l − c_n) is one number κ_l for all n ≠ l, and seen from n it is −κ_n. So κ_n = −κ_l for any two sites, and with three sites all are 0, a contradiction. ∎

**Lemma 8.** *All of F is one number.*

*Proof.* Start from the bond of Lemma 7 and let U be the largest connected set of sites that contains it and on which every F(·, s) is that same number. If U were not all of G, some site s of U would have a neighbour outside U, and it has one in U. But Lemma 6 puts all its neighbours into U. ∎

## 5. The theorem

*Proof of (b).* For 1 ≤ p ≤ N − 2 no triangle is loaded, by Lemma 4, and Lemma 8 makes F one number. For p = 0 and for p = N − 1 there is one set x for each j, the table is N numbers φ(j), (2) is empty, and (1) reads Σ_{l∼j} J_jl·(φ(j) − φ(l)) = 0 for every j. This is the Laplacian weighted with the strengths, which [F152](../ANALYTICAL_FORMULAS.md#f152) finds in the same block of the Liouvillian. So the count is 2·(z + (N − 2) + z). On a tree take a site l with a single neighbour n: (1) at l says φ(l) = φ(n), so l can be taken away without changing the other equations, and so on until one site is left. If all strengths have one sign, take φ real, multiply the equation at j by φ(j) and add them up: Σ_bonds J_jl·(φ(j) − φ(l))² = 0, and φ is constant again. ∎

*Proof of (a).* If some two sites are not joined, this is (b) with strengths of one sign. So let every two sites be joined. For p = 0 and p = N − 1 the table is constant as in (b), and for N = 2 there is no other p. For N ≥ 4 every triangle has a fourth site joined to its corners, so by Lemma 3 none is loaded, and Lemma 8 makes F one number.

Let N = 3 and p = 1, on the triangle. There is a single θ, since u is empty, and a table with θ = 0 is one number by Lemma 8. So the tables form a space of dimension 2 at most, and it is 2: with the sites numbered round the triangle, turning j from 0 to 1 and multiplying by Z_{j+1} − Z_{j+2}, summed over j, commutes with H and has θ(∅; 1, 2, 3) = −4 with bonds of strength 1. With the turn split into its letters X and Y these are the antisymmetrised words of [the weight-1 degeneracy](PROOF_WEIGHT1_DEGENERACY.md#the-triangles-two-extra-operators). Up to a sign they are the y and the x part of σ_1 × σ_2 + σ_2 × σ_3 + σ_3 × σ_1, the spin current round the triangle.

One number for each p makes N for the operators that turn a 0 into a 1, and as many for the others: 2N. The triangle has one more on each side: 8. ∎

**What it settles.** Under dephasing along Z at one rate γ on every site, the line Re λ = −2γ holds exactly 2N real eigenvalues of the Liouvillian on every connected graph with equal Heisenberg bonds, the triangle aside, at every ratio γ/J outside a finite set ([the count at exceptional couplings](PROOF_WEIGHT1_DEGENERACY.md#the-count-at-exceptional-couplings)). And in [the uniform law](PROOF_UNIFORM_LAW.md) the row with one site of disagreement at frequency zero holds, in each block (p, p + 1), the symmetric sum and nothing else. Equation (2) does not see the ZZ part of a bond, so Lemma 2 holds at any strength of that part, and with it [the open XXZ chain and the ring](PROOF_WEIGHT1_DEGENERACY.md#what-breaks-the-result-and-what-the-anisotropic-chain-keeps), all bonds equal, are settled.

## 6. Bonds of unequal strength

The 2N sums commute with every bond, so no choice of strengths has fewer than 2N. For most choices it is 2N on every connected graph: the rank of the equations is largest outside the zero set of a polynomial in the strengths, and it reaches its largest possible value at equal strengths, by the theorem, and on the triangle at the strengths 1, 1, 2, where the count is 6. Special strengths raise it.

**Where some two sites are not joined** only the two ends p = 0 and p = N − 1 can hold more, and only where strengths of both signs meet, by part (b). On a ring of N ≥ 4 sites a zero mode φ has the same J_b·Δφ on every bond, so there is a second one exactly where Σ_b 1/J_b = 0, and there the count is 2N + 4. The ring of four with the strengths 3, 3, 3, −1 has 12 operators instead of 8.

**The triangle.** At p = 1 read an operator that commutes with H as a map on the three states with one 1, using that flipping all sites commutes with H: a 3 × 3 matrix that commutes with H's block there, a real symmetric h, and has XY-weight 1 exactly when its diagonal is zero. If the three levels of h differ, let e run through its three eigenvectors, real and of length one, with entries e(l). Then such a matrix is Σ_e m_e·|e⟩⟨e| with numbers m_e for which Σ_e m_e·e(l)² = 0 at each site l. The symmetric sum is one solution, and a second would need all e(l)² equal, which three orthonormal real vectors cannot have. If two levels meet, let e be the eigenvector of the third. Then h is a multiple of 1 plus a multiple of |e⟩⟨e|, and since the strengths stand off its diagonal, doubled, no entry of e is 0. Five dimensions of matrices face three conditions, and these are independent: a diagonal matrix D orthogonal to all that commutes with h has e(l)·e(m)·(D_l + D_m) = 0 for l ≠ m, so D = 0. So two solutions are left. With the strengths a, b, c two levels meet where a = b = c, the two doublets, and where ab + bc + ca = 0, a doublet and the quartet. In the second case the Laplacian weighted with the strengths has a second zero mode, so p = 0 and p = 2 have a second solution as well. The count is 8 in the first case, 12 in the second and 6 everywhere else.

**Four sites and more, every two joined.** With the strength 2 on the four sides of a square and 1 on its two diagonals, the inverse squares of their lengths, the count is 12 instead of 8, though all strengths have one sign and equal ones would add nothing. By Lemma 8 what is added at 1 ≤ p ≤ N − 2 comes with loaded triangles. Which strengths load them is open from N = 4 on.

## 7. What the gate checks

The gate compares equations (1) and (2) with the commutator of integer matrices on every connected graph with two to five sites, entry by entry, with equal bonds and with random strengths of both signs. It then takes Lemmas 3, 4 and 8 on every connected graph up to six sites, each with only the equations it uses, as ranks modulo a prime: with equal bonds, with random strengths, and with the strengths J_ab = r_a·r_b/(x_a − x_b)² for random numbers x and r, for which (3) has a solution other than zero on any four sites that are all joined, so that on a complete graph (2) alone does not decide.

Beside them stand cases in which θ has to survive, and does: under every equation on the triangle alone, and on the square with strength 2 on its sides and 1 on its diagonals, where one table is left for each p once θ = 0 is asked. One more site on a single corner of either takes it away.

And it counts: 2N on each of the 142 graphs but the triangle, and 8 there; on every graph in which some two sites are not joined, z tables at each of the two ends and one at each p between, with z taken from the weighted Laplacian, for strengths of the two kinds above, for every choice from −2 to 2 without 0 on four sites, and, on each graph with a ring in it, for strengths searched until there was more than one zero mode; and the counts of section 6, on the triangle for all integer strengths from −4 to 4 and on the ring of four for all from −3 to 3, without 0. The spin current round the triangle is compared with the two words of section 5 as matrices.
