# Proof of M's SVD Cluster Structure (F78 single-body + F79 two-body)

**Tier:** 1 (fully analytical)
**Date:** April 29, 2026
**Depends on:**
- [MIRROR_SYMMETRY_PROOF.md](MIRROR_SYMMETRY_PROOF.md) (Π operator construction, palindrome equation F1)
- [PROOF_BIT_B_PARITY_SYMMETRY.md](PROOF_BIT_B_PARITY_SYMMETRY.md) (bit_b parity, Π² eigenstructure)
- [`framework/symmetry.py`](../../simulations/framework/symmetry.py) (`pi_action`, `pi_squared_eigenvalue`, `build_pi_full`)
- [`framework/lindblad.py`](../../simulations/framework/lindblad.py) (`palindrome_residual`)
- Numerical verification: [`svd_active_spectator.py`](../../simulations/svd_active_spectator.py) (single-body, chain/star/complete, N=3-5), [`svd_two_body_pi_squared_block.py`](../../simulations/svd_two_body_pi_squared_block.py) (Π²-block verification, N=3-5)
- Pytest locks: `test_F78_single_body_M_additive_decomposition`, `test_F79_two_body_pi_squared_block_decomposition`

**Status:** Proven (Master Lemma + F78 + F79).
**Scope:** Any Hamiltonian H with Z-dephasing at any site rates γ_l, on any topology (chain, ring, star, complete K_N, arbitrary graph). The Master Lemma is universal in H. F78 specializes to single-body H = Σ_l c_l·P_l. F79 covers all two-body bond-bilinears via three cases (all-even, all-odd, mixed); the structural form of M (block-diagonal vs off-diagonal) is established for all three.

**Does NOT establish:**
- The cluster values of a two-body M: F79 gives its block form. The values are F80's 2|a − b|, one for each pair of an eigenvalue a of H_Y and an eigenvalue b of H_Z, the words of H with an odd number of Y's and of Z's ([F80](PROOF_F80_BLOCH_SIGNWALK.md), "Reach beyond the chain").
- T1 amplitude damping and X-dephasing: the Master Lemma fails with this Π. Y-dephasing obeys it: Π exchanges I with X and Y with Z, and Y-dephasing damps one letter of each pair, as Z-dephasing does; X-dephasing damps both of one pair.

---

## Abstract

The palindrome residual M = Π·L·Π⁻¹ + L + 2σ·I is what the mirror conjugation cannot reflect away, the exact measure of a Hamiltonian's incompatibility with palindromic symmetry. A Master Lemma first strips the dephasing rate out entirely: for Z-dephasing M does not depend on γ at all, only on the Hamiltonian's Pauli-letter composition. Two theorems then read M's structure off that composition. F78: every single-body H = Σ_l c_l·P_l decomposes M additively over sites, M = Σ_l M_l ⊗ I, with each M_l a normal 4×4 block whose eigenvalues ±2c_l·i (for P ∈ {Y, Z}) or 0 (for P = X) fix M's whole spectrum by sign-walk combinatorics. F79: every two-body bond bilinear is sorted by Π²-parity (the count of Y/Z letters per term, mod 2), and that parity alone decides the shape, all-even ⟹ M block-diagonal in the V_± eigenspaces, all-odd ⟹ M purely off-diagonal, mixed ⟹ both, once an even term is not truly.

This is the Lebensader funnel made precise: the broad space of Hamiltonians narrows to a small set of combinatorial rules on M's singular-value clusters, holding across chain, star, and complete graphs. It generalizes the F1 palindrome (M = 0 exactly for the "truly" Hamiltonians) to the non-truly case, is closed for chains by the F80 Bloch sign-walk, and is split by Π into its symmetric and antisymmetric parts by F81 (the antisymmetric part being exactly L_{H_odd}).

## Theorems

### Theorem F78 (Single-body Additive Decomposition)

For any single-body Hamiltonian H = Σ_l c_l·P_l with P ∈ {X, Y, Z} and Z-dephasing at any site rates γ_l, the palindrome residual M = Π·L·Π⁻¹ + L + 2σ·I (with σ = Σ_l γ_l) decomposes additively:

    M = Σ_l M_l ⊗ I_(others)

where each M_l is a 4×4 matrix on per-site Pauli space. Furthermore:

1. Each M_l is **normal**.
2. For P = X: M_l = 0.
3. For P ∈ {Y, Z}: M_l has eigenvalues +2c_l·i and −2c_l·i, each with multiplicity 2 in the per-site basis (singular values all equal to 2|c_l|). Y and Z give algebraically distinct M_l matrices but spectrally identical. (The eigenvalues are γ-independent: the dephasing rate cancels by Lemma 1; verified numerically at γ≠1 for Y fields in `simulations/mirror/f78_gamma_check.py`, and at one site for Y and Z in `PerSiteEigenvalues_MatchTheBuiltResidual_AtTwoRates`, the test of the typed claim `F78SingleBodyMAdditivePi2Inheritance`.)

With P_l ∈ {Y, Z} on every site, the full M's eigenvalues are Σ_l ε_l·2c_l·i for ε_l ∈ {±1}, each sign-combination with multiplicity 2^N. Singular values are |Σ_l ε_l·2c_l|, with the same multiplicities. Cluster sizes are pure sign-combination statistics on the weight vector (c_l).

### Theorem F79 (Two-body Π²-Block Decomposition)

For a two-body bond bilinear Hamiltonian H = Σ_b Σ_t c_t·(P_t ⊗ Q_t)_b (sum over bonds b and bilinear types t), define the Π²-parity of each bilinear term:

    p(P_t, Q_t) = (bit_b(P_t) + bit_b(Q_t)) mod 2 ∈ {0, 1}

where bit_b(I) = bit_b(X) = 0 and bit_b(Y) = bit_b(Z) = 1.

Let V_± denote the ±1 eigenspaces of Π² (i.e., Pauli strings with even/odd total bit_b count).

1. **All p_t = 0 (Π²-even)**: M is block-diagonal in V_+ ⊕ V_-. The off-diagonal blocks M[V_+, V_-] and M[V_-, V_+] vanish exactly.

2. **All p_t = 1 (Π²-odd)**: M is purely off-diagonal between V_+ and V_-. The diagonal blocks M[V_+, V_+] and M[V_-, V_-] vanish exactly.

3. **Mixed parities**: M = M_diag + M_offdiag, M_diag from the p_t = 0 terms and M_offdiag ≠ 0 from the p_t = 1 terms. M_diag vanishes when every p_t = 0 term is truly, as in XX + XY.

---

## Master Lemma: Dissipator-conjugation cancellation

### Lemma 1 (γ-independence of M for pure Z-dephasing)

For any Hamiltonian H and Z-dephasing dissipator L_diss = Σ_l γ_l·(Z_l·Z_l − I):

    Π·L_diss·Π⁻¹ + L_diss + 2σ·I = 0

where σ = Σ_l γ_l. Consequently:

    M = Π·L·Π⁻¹ + L + 2σ·I = Π·L_H·Π⁻¹ + L_H

with L_H = −i[H, ·]. **M depends only on H** (independent of γ_l).

**Proof.** L_diss is additive over sites:

    L_diss = Σ_l L_diss,l ⊗ I_(others), where L_diss,l acts on site l only.

In the per-site Pauli basis (I, X, Y, Z):

    L_diss,l = diag(0, −2γ_l, −2γ_l, 0).

Π factors per site as Π = ⊗_l Π_l, and consequently the conjugation T_Π = ⊗_l T_Π,l (this follows from `pi_action` in `framework/symmetry.py`: each site idx maps independently). Therefore:

    Π·L_diss·Π⁻¹ = Σ_l (Π_l · L_diss,l · Π_l⁻¹) ⊗ I_(others).

It suffices to verify the per-site identity:

    Π_l · L_diss,l · Π_l⁻¹ + L_diss,l + 2γ_l·I_l = 0.

In the per-site basis (I, X, Y, Z), the framework's Π_l acts as (`pi_action`):
- I → X (phase 1), X → I (phase 1)
- Y → i·Z, Z → i·Y

Hence Π_l⁻¹ acts as: X → I, I → X, Z → −i·Y, Y → −i·Z.

Computing Π_l · L_diss,l · Π_l⁻¹·|σ⟩ = Π_l · L_diss,l · (Π_l⁻¹|σ⟩):

| σ | Π_l⁻¹·σ | L_diss,l(Π_l⁻¹·σ) | Π_l of result | Diagonal entry |
|---|---------|--------------------|----------------|-----------------|
| I | X | −2γ_l·X | −2γ_l·I | −2γ_l |
| X | I | 0 | 0 | 0 |
| Y | −i·Z | −i·0 = 0 | 0 | 0 |
| Z | −i·Y | −i·(−2γ_l)·Y = 2γ_l·i·Y | 2γ_l·i·(i·Z) = −2γ_l·Z | −2γ_l |

So Π_l · L_diss,l · Π_l⁻¹ has diagonal (−2γ_l, 0, 0, −2γ_l) in the basis (I, X, Y, Z).

Adding L_diss,l = diag(0, −2γ_l, −2γ_l, 0) gives diag(−2γ_l, −2γ_l, −2γ_l, −2γ_l) = −2γ_l·I_l.

Adding 2γ_l·I_l gives 0. **Per-site identity proved.**

Summing over sites:

    Π · L_diss · Π⁻¹ + L_diss = Σ_l (Π_l · L_diss,l · Π_l⁻¹ + L_diss,l) ⊗ I_(others)
                              = Σ_l (−2γ_l·I_l) ⊗ I_(others)
                              = −2σ·I.

Adding 2σ·I gives 0. □

**Corollary.** For pure Z-dephasing, M = Π·L_H·Π⁻¹ + L_H. The structure of M is determined entirely by the Hamiltonian commutator superoperator and its Π-conjugate. ∎

---

## Auxiliary Lemmas

### Lemma 2 (Π preserves bit_b parity)

For any Pauli string σ = σ_0 ⊗ σ_1 ⊗ ... ⊗ σ_{N−1}, the action of Π preserves total bit_b parity: Π(σ) has the same Σ_l bit_b(σ_l) mod 2 as σ.

**Proof.** Per-site action (from `pi_action`):
- I (b=0) → X (b=0): bit_b unchanged.
- X (b=0) → I (b=0): unchanged.
- Y (b=1) → i·Z (b=1): unchanged.
- Z (b=1) → i·Y (b=1): unchanged.

Each site preserves its bit_b. The total Σ_l bit_b(σ_l) is conserved. □

**Corollary.** T_Π preserves the V_± eigenspaces of Π², i.e., T_Π is block-diagonal in the V_+ ⊕ V_- decomposition.

### Lemma 3 (Pauli commutator parity arithmetic)

For two Pauli strings A, B: the commutator [A, B] is either 0 (if A, B commute as operators) or 2·AB (if they anticommute). The product AB is a Pauli string (up to phase) with bit_b parity equal to bit_b(A) + bit_b(B) mod 2.

**Proof.** Per-site Pauli multiplication: σ_a · σ_b = δ_{ab}·I + i·ε_{abc}·σ_c (for a, b, c ∈ {x, y, z}, identity case a=b giving I, a≠b giving the third Pauli with phase). Bit_b summing follows since each Pauli has a fixed bit_b: I, X have b=0; Y, Z have b=1. The product of Paulis with bits b_1, b_2 is a Pauli with bit b_1 ⊕ b_2 (mod 2). For full strings, summing per-site gives total parity. □

**Corollary.** Let H = Σ_t c_t·H_t be a sum of Pauli-string Hamiltonians, each with bit_b parity p_t = Σ_l bit_b(H_t,l) mod 2. Then for any Pauli string σ:

    L_H · σ = −i[H, σ] = Σ_t c_t · (some Pauli string σ'_t)

where each σ'_t has bit_b parity equal to (p_t + bit_b(σ)) mod 2.

If all p_t are equal to some common p ∈ {0, 1}, then L_H maps V_+ to V_+ ⊕ V_- with parity shifted by p:
- If p = 0: L_H preserves V_+ and V_- separately.
- If p = 1: L_H maps V_+ → V_- and V_- → V_+.

---

## Proof of F78 (Single-body Additive Decomposition)

For H = Σ_l c_l·P_l with P ∈ {X, Y, Z}:

L_H = −i[Σ_l c_l·P_l, ·] = Σ_l c_l·(−i[P_l, ·]) = Σ_l c_l·K_P^(l).

Each K_P^(l) acts only on site l (since [P_l, σ_l'] = 0 for l ≠ l'). Hence L_H is a sum of single-site superoperators:

    L_H = Σ_l c_l·K_P^(l) ⊗ I_(others).

By the Master Lemma:

    M = T_Π·L_H·T_Π⁻¹ + L_H.

Since T_Π factors per site and L_H is per-site additive:

    T_Π · L_H · T_Π⁻¹ = Σ_l c_l · (T_Π,l · K_P^(l) · T_Π,l⁻¹) ⊗ I_(others).

Therefore:

    M = Σ_l c_l · (T_Π,l · K_P^(l) · T_Π,l⁻¹ + K_P^(l)) ⊗ I_(others) = Σ_l M_l ⊗ I_(others)

where M_l = c_l·(T_Π,l · K_P^(l) · T_Π,l⁻¹ + K_P^(l)).

### M_l for P = X: vanishing

In the per-site (I, X, Y, Z) basis, K_X (= −i·[X, ·]) is:

    K_X = ⎡0  0  0  0 ⎤
          ⎢0  0  0  0 ⎥
          ⎢0  0  0 −2 ⎥
          ⎣0  0  2  0 ⎦

(action: Y → 2Z, Z → −2Y; I, X annihilated).

Computing T_Π,l · K_X · T_Π,l⁻¹ via the |σ⟩ table yields:

    T_Π,l · K_X · T_Π,l⁻¹ = ⎡0  0  0  0 ⎤
                            ⎢0  0  0  0 ⎥
                            ⎢0  0  0  2 ⎥
                            ⎣0  0 −2  0 ⎦

i.e., −K_X. Therefore T_Π,l · K_X · T_Π,l⁻¹ + K_X = 0. **M_l = 0 for P = X.**

### M_l for P = Y

K_Y has action Y commutators: −i[Y, X] = −2Z, −i[Y, Z] = 2X.

    K_Y = ⎡0  0  0  0 ⎤
          ⎢0  0  0  2 ⎥
          ⎢0  0  0  0 ⎥
          ⎣0 −2  0  0 ⎦

Computing T_Π,l · K_Y · T_Π,l⁻¹ via the |σ⟩ table yields:

    T_Π,l · K_Y · T_Π,l⁻¹ = ⎡0  0 −2i  0 ⎤
                            ⎢0  0   0  0 ⎥
                            ⎢−2i  0  0  0 ⎥
                            ⎣0  0   0  0 ⎦

Sum:

    M_l (P=Y) / c_l = ⎡0   0  −2i  0 ⎤
                     ⎢0   0   0   2 ⎥
                     ⎢−2i  0   0   0 ⎥
                     ⎣0  −2   0   0 ⎦

This block-decomposes into two 2×2 blocks: one on (I, Y) with [[0, −2i], [−2i, 0]], one on (X, Z) with [[0, 2], [−2, 0]]. Each 2×2 block has trace 0 and:
- (I, Y) block: det = −(−2i)² = 4 (but trace²=0 so eigenvalues are ±2i).
- (X, Z) block: det = 0 − (2)(−2) = 4, eigenvalues ±2i.

Each block contributes eigenvalues ±2i (one of each). Total: M_l/c_l has eigenvalues +2i, −2i, +2i, −2i (multiplicity 2 each). Multiplied by c_l: ±2c_l·i (mult 2). Each block is normal: M_l·M_l^† = M_l^†·M_l = 4c_l²·I, so all singular values are 2|c_l|. **M_l for P=Y is normal with eigenvalues ±2c_l·i, mult 2 each.**

### M_l for P = Z

K_Z has action: −i[Z, X] = 2Y, −i[Z, Y] = −2X.

    K_Z = ⎡0  0  0  0 ⎤
          ⎢0  0 −2  0 ⎥
          ⎢0  2  0  0 ⎥
          ⎣0  0  0  0 ⎦

Computation analogous to P=Y yields (by direct application of T_Π,l):

    M_l (P=Z) / c_l = ⎡0   0   0   2i  ⎤
                     ⎢0   0  −2   0   ⎥
                     ⎢0   2   0   0   ⎥
                     ⎣2i  0   0   0   ⎦

Block-decomposes into (I, Z) and (X, Y) blocks; same trace/det analysis: eigenvalues ±2c_l·i (mult 2 each), normal. **M_l for P=Z is spectrally identical to M_l for P=Y.**

### From M_l to full M's spectrum

Since each M_l is normal and the {M_l ⊗ I_(others)}_l mutually commute (acting on different tensor factors), M = Σ_l M_l ⊗ I_(others) is normal. Eigenvalues of M are sums Σ_l λ_l where λ_l ∈ Spec(M_l). Multiplicities multiply across sites; with P_l ∈ {Y, Z} on every site (an X site contributes M_l = 0):

    Spec(M) = { Σ_l ε_l · 2c_l·i : ε_l ∈ {+1, −1} }, multiplicity 2^N per sign-combination.

Singular values (= |eigenvalues| for normal M) are |Σ_l ε_l · 2c_l| with the same multiplicities. **F78 proved.** ∎

---

## Proof of F79 (Two-body Π²-Block Decomposition)

By the Master Lemma, M = T_Π·L_H·T_Π⁻¹ + L_H. By Lemma 2, T_Π preserves V_± (block-diagonal). The structure of M follows from how L_H interacts with V_± (Lemma 3).

### Case 1: All terms Π²-even (p_t = 0 for all t)

For each Pauli string σ ∈ V_+ (parity 0), L_H,t · σ has parity (0 + 0) mod 2 = 0, hence stays in V_+. Similarly L_H sends V_- to V_-.

Equivalently: L_H is block-diagonal in V_+ ⊕ V_-:

    L_H = ⎡L_++  0   ⎤
          ⎣ 0   L_-- ⎦   (in V_+ ⊕ V_- decomposition)

Since T_Π is also block-diagonal:

    T_Π·L_H·T_Π⁻¹ = ⎡ T_Π,+ · L_++ · T_Π,+⁻¹     0     ⎤
                    ⎣        0          T_Π,− · L_−− · T_Π,−⁻¹ ⎦

Sum M = T_Π·L_H·T_Π⁻¹ + L_H is also block-diagonal. Off-diagonal blocks vanish exactly:

    M[V_+, V_-] = 0 = M[V_-, V_+].

### Case 2: All terms Π²-odd (p_t = 1 for all t)

For σ ∈ V_+, L_H · σ has parity (1 + 0) mod 2 = 1, hence lands in V_-. Similarly L_H sends V_- to V_+.

L_H is purely off-diagonal:

    L_H = ⎡ 0     L_+- ⎤
          ⎣L_-+   0    ⎦

Conjugating by T_Π (block-diagonal):

    T_Π·L_H·T_Π⁻¹ = ⎡    0           T_Π,+ · L_+- · T_Π,−⁻¹ ⎤
                    ⎣T_Π,− · L_-+ · T_Π,+⁻¹      0          ⎦

Also off-diagonal. Sum M = T_Π·L_H·T_Π⁻¹ + L_H is purely off-diagonal:

    M[V_+, V_+] = 0 = M[V_-, V_-].

The singular values of M are those of its two off-diagonal blocks. M is anti-Hermitian (Lemma 4 below), so M[V_-, V_+] is minus the adjoint of M[V_+, V_-] and has the same singular values: each stands twice among those of M.

### Case 3: Mixed parities

If H has terms of both parities:

    L_H = L_H^(even) + L_H^(odd)

where L_H^(even) is block-diagonal and L_H^(odd) is block-anti-diagonal. After T_Π conjugation (which preserves block structure):

    M = (T_Π · L_H^(even) · T_Π⁻¹ + L_H^(even))^(diag) + (T_Π · L_H^(odd) · T_Π⁻¹ + L_H^(odd))^(off-diag)

So M has a diagonal piece from the even terms, zero when they are all truly, and an off-diagonal piece from the odd ones. **F79 proved (cases 1 and 2 explicitly; case 3 by linearity).** ∎

---

## Connection to existing framework formulas

- **F1 (Palindrome equation)**: For "truly" Hamiltonians, M = 0 exactly. Both single-body X (F78 case M_l = 0) and bond-bilinear Heisenberg XX+YY+ZZ (F79: all terms Π²-even, but additionally satisfying the truly condition) recover F1. For non-truly Hamiltonians F78 gives the clusters of M for a single-body H and F79 its block form for a two-body one.

- **F49 (Cross-term formula)**: For words with a letter X, Y or Z on both sites the Frobenius norm ‖M‖²_F is per-bond additive ([Lemma 3](PROOF_CROSS_TERM_FORMULA.md)). The singular values behind that norm are F80's 2|a − b|.

- **F61 (n_XY parity selection rule)**: The bit_a parity (n_XY) selection rule selects which Pauli strings can mix under L. F79's bit_b parity is a complementary Π² selection rule.

- **F63 ([L, Π²] = 0 for w_YZ-even)**: F63 proves that for Π²-even Hamiltonians, [L, Π²] = 0. F79 makes this concrete at the M-block level: even Hamiltonians give block-diagonal M, odd Hamiltonians give purely off-diagonal M.

---

## Lemma 4 (M is anti-Hermitian for any Hermitian H, Z-dephasing)

For any Hermitian Hamiltonian H and Z-dephasing at any site rates, the palindrome residual M = Π·L·Π⁻¹ + L + 2σ·I is **anti-Hermitian**: M^† = −M.

**Proof.** By the Master Lemma, M = T_Π·L_H·T_Π⁻¹ + L_H. We show each summand is anti-Hermitian.

(a) L_H = −i[H, ·] is anti-Hermitian on operator space. For the Frobenius inner product ⟨A, B⟩ = tr(A^† B):

    ⟨L_H(A), B⟩ = tr((−i[H, A])^† B) = i·tr((HA − AH)^† B)
                = i·tr((A^†H − HA^†) B)  [since H = H^†]
                = i·(tr(A^†HB) − tr(HA^†B))

    −⟨A, L_H(B)⟩ = −tr(A^†·(−i[H, B])) = i·tr(A^†(HB − BH))
                 = i·(tr(A^†HB) − tr(A^†BH))

By cyclic invariance, tr(HA^†B) = tr(A^†BH). Hence ⟨L_H(A), B⟩ = −⟨A, L_H(B)⟩, so L_H^† = −L_H. ✓

(b) T_Π is unitary on operator space (it permutes Pauli-string basis vectors with phases of unit modulus). Hence T_Π·L_H·T_Π⁻¹ is anti-Hermitian: (T_Π L_H T_Π⁻¹)^† = T_Π·L_H^†·T_Π⁻¹ = T_Π·(−L_H)·T_Π⁻¹ = −T_Π L_H T_Π⁻¹. ✓

(c) Sum of anti-Hermitian matrices is anti-Hermitian: M = (T_Π·L_H·T_Π⁻¹) + L_H satisfies M^† = −M. □

**Corollary 4.1.** Eigenvalues of M are purely imaginary (Re(λ) = 0 for any eigenvalue λ of an anti-Hermitian operator). Furthermore, M is normal (since anti-Hermitian matrices satisfy M·M^† = M^†·M = −M²). Singular values of M are equal to |λ| = |Im(λ)|.

**Corollary 4.2 (spectrum-equality ⇒ unitary equivalence).** If two Hamiltonians H_1, H_2 yield M_1, M_2 with identical spectra (as multi-sets), then M_1 and M_2 are unitarily equivalent: there exists a unitary U on operator space such that U·M_1·U^† = M_2.

This follows from the spectral theorem for normal operators: each anti-Hermitian M_k diagonalizes as M_k = V_k·D·V_k^†, where D is the common diagonal matrix and V_k are unitaries. Then U = V_2·V_1^† satisfies U·M_1·U^† = M_2. ∎

---

## Π²-odd Universality

**Statement.** Within the Π²-odd pure 2-body bilinear class (i.e., terms (P, Q) with P, Q ∈ {X, Y, Z}, P · Q ∈ {Y, Z} parity-odd), the specific Pauli-letter choice is **M-spectrum-irrelevant**, on every graph. By F80 ("Reach beyond the chain") the spectrum of M is ±2i times that of H, each value 2^N times, and one turn, the same on every site, carries the Hamiltonian of (X,Y) onto that of each of the other three, (X,Z), (Y,X) and (Z,X), so the four H share their spectrum. Verified on the chain, the ring and the star at N = 3 to 6.

By Corollary 4.2, this means M_XY, M_XZ, M_YX, M_ZX are pairwise **unitarily equivalent**.

**Frobenius accounting (necessary condition).** F49 gives ‖M‖²_F as a function of bond pattern and per-bond coefficients squared. For any Π²-odd 2-body single-bond bilinear (P, Q) with |c|² = 1, ‖M‖² is determined entirely by N and topology, not by the specific (P, Q) letters within the parity class. So Frobenius norm equality is automatic for these pairs. Spectrum equality is strictly stronger.

**Bound: where the universality breaks.** The Π²-even non-truly class (only YZ, ZY at the pure 2-body level) is universal in the same way: M_YZ ≡ M_ZY at the spectrum level. But mixing across parities (e.g., adding YZ + XY) produces a non-pure Hamiltonian whose M has both diagonal and off-diagonal contributions and a richer spectrum. The universality is strictly within-parity-class.

**Refined scope of the universality (April 2026 follow-up).** Systematic exploration via the Lebensader reduction (per-bond Π applied to each bilinear) reveals when the reduction proves universality and when it fails. The reduction works iff TWO conditions hold:

(R1) **Bond commutativity.** The bond bilinears commute pairwise as Hamiltonian operators. For Π²-odd 2-body (P, Q) summed over bonds {(i_k, j_k)}: bonds commute iff they don't share a site, OR they share a site at which both bonds carry the SAME Pauli letter.

(R2) **Reduction non-collision.** The per-bond Π-images (single Paulis at one site each) hit pairwise distinct sites, with no two bonds reducing to the same site.

When both (R1) and (R2) hold, M of the 2-body multi-bond Hamiltonian is unitarily equivalent to M of the per-bond Π-image (a 1-body sum), and F78's universality applies.

| Case | (R1) commute? | (R2) no collision? | Reduction works? | Universality holds? |
|------|---------------|---------------------|------------------|----------------------|
| Single-bond Π²-odd | trivial | trivial | ✓ | ✓ (via reduction + F78) |
| Disjoint multi-bond (bonds share no sites) | ✓ | ✓ | ✓ | ✓ (via reduction + F78) |
| Star (X, Y), X on hub | ✓ (same X at hub) | ✓ (Z's go to distinct leaves) | ✓ | ✓ (via reduction + F78) |
| Star (Y, X), Y on hub | ✓ (same Y at hub) | ✗ (all reductions collide on hub) | ✗ | ✓ (F80) |
| Chain (X, Y) bond-summed | ✗ ([X_l Y_{l+1}, X_{l+1} Y_{l+2}] ≠ 0) | ✓ | ✗ | ✓ (F80) |

**Cluster comparison at N=4 chain (X, Y) showing reduction failure:**
- M(chain (X, Y)) clusters: {(2√5, 128), (2, 128)}
- M(Z_1 + Z_2 + Z_3) clusters: {(6, 64), (2, 192)}
- Same ‖M‖²_F = 3072, different cluster patterns.

**Mixed-letter chain bilinears** (a different (P, Q) on each bond) are read off the same line: the clusters are 2|a − b|, a an eigenvalue of H_Y and b of H_Z.

The Lebensader reduction therefore closes the universality for the (R1)+(R2)-cases (which include single-bond, disjoint, and star-with-distinct-reductions) but not for cases where bonds non-commute (chain) or reductions collide (star (Y, X), its Y on the hub).

**Update 2026-04-29: chain case CLOSED via F80.** The chain bond-summed Π²-odd 2-body universality is closed by a separate theorem F80, which gives explicit cluster values via a momentum-space sign-walk: cluster(N) = 2|c|·|Σ_{k=1}^{⌊N/2⌋} σ_k·ε(k)| with ε(k) = 2cos(πk/(N+1)) the open-chain free-fermion dispersion. F80 reduces the (X,Y) chain by Jordan-Wigner to a Majorana bilinear, and one turn, the same on every site, carries it onto the other three Π²-odd pairs. Verified through N=7. The "characteristic polynomial route" is realized via JW + Bogoliubov mode decomposition. See [PROOF_F80_BLOCH_SIGNWALK.md](PROOF_F80_BLOCH_SIGNWALK.md). On every other graph M is still −2i·(H⊗I) or +2i·(I⊗Hᵀ) when all words stand on one side, so its clusters are 2|λ| over the eigenvalues λ of H; F80 ("Reach beyond the chain") writes them out for the star with X on its hub, onto which the one turn above carries the other hub letters, and for the ring.

---

---

## Numerical Verification

| Theorem | Verification Path | Test Case |
|---------|-------------------|-----------|
| Master Lemma | `palindrome_residual` numerical check | Any H with Z-dephasing, ‖M(γ=1) − M(γ=2)‖ = 0 (after subtracting proper σ shifts) |
| F78 (single-body, additive) | `svd_active_spectator.py`, `svd_single_body_extension.py` | P = Y on chain/star/complete N=3-5; P ∈ {X,Y,Z} on the chain N=3, 4; all match additive prediction exactly |
| F78 normality of M_l | `svd_single_body_extension.py` | M_l direct construction, normality check returns True |
| F79 Π²-even block-diag | `svd_two_body_pi_squared_block.py` | YZ, YZ+ZY, Heisenberg: ‖M[V_+,V_-]‖ = 0 exactly |
| F79 Π²-odd off-diag | `svd_two_body_pi_squared_block.py`, pytest lock (XY) | XX+XY, XY: ‖M[V_+,V_+]‖ = ‖M[V_-,V_-]‖ = 0 exactly |
| F79 Π²-odd universality | `pi2_odd_universality_data_sweep.py`, pytest lock | XY ≡ YX ≡ XZ ≡ ZX on chain, ring and star at N = 3 to 6, XY ≡ XZ ≡ XX+XY at N=4 chain, identical SV-cluster spectra |
| Pytest locks | `simulations/framework/tests/diagnostics/test_f78_f79_m_structure.py` | `test_F78_single_body_M_additive_decomposition` (chain N=4 IY+YI clusters), `test_F79_two_body_pi_squared_block_decomposition` (block structure + universality) |
