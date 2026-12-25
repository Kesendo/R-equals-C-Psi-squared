# Proof of F85: Higher-Body Hamiltonian Generalization of F49/F81-F84

**Tier:** 1 (closed-form classification, derived; numerical verification at machine precision N=3,4,5).
**Date:** 2026-04-30
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Depends on:**
- [PROOF_F81_PI_CONJUGATION_OF_M.md](PROOF_F81_PI_CONJUGATION_OF_M.md) (Π²-conjugation algebra, generalizes verbatim to k-body)
- [PROOF_F80_BLOCH_SIGNWALK.md](PROOF_F80_BLOCH_SIGNWALK.md) ("Reach beyond the chain": M for every Hamiltonian, word by word)
- [PROOF_F83_PI_DECOMPOSITION_RATIO.md](PROOF_F83_PI_DECOMPOSITION_RATIO.md) (the norm of M and the anti-fraction via Π²-class)
- [`framework/symmetry.py`](../../simulations/framework/symmetry.py) (`_pauli_tuple_is_truly`, `_pauli_tuple_pi2_class`)
- [`framework/pauli.py`](../../simulations/framework/pauli.py) (`_build_kbody_chain`)

## Abstract

F49 and F81-F84 closed the Π²-decomposition machinery for two-body (bilinear) Hamiltonians: the trichotomy classifier (truly / Π²-odd / Π²-even-non-truly), the Frobenius scaling closed form, the F81 identity on M, the T1 and thermal-amplitude-damping corrections. The natural question after the bilinear case was whether the entire machinery extends to higher-body Hamiltonians (3-body, 4-body, k-body in general).

The answer is the cleanest possible kind of "yes". The same trichotomy classifier works for any k-body Pauli term: a term is truly (contributes M = 0) iff its Y-letter count and Z-letter count are both even; the Π²-parity classifier is the bit_b parity as before; the trichotomy splits non-truly terms into Π²-odd or Π²-even-non-truly the same way. Each of the two non-truly classes enters the residual norm with a prefactor that does not depend on the body count. The whole F-chain (F81, F82, F83, F84) lifts verbatim by replacing the bilinear bond graph with a k-body sliding-window chain.

A small correction surfaces at the higher-body level. The 2-body Frobenius scaling formula used n_YZ (the count of Y plus Z letters) as the per-term factor; at k = 2 this agrees with the per-class factor, because in a non-truly term of two letters neither Y nor Z occurs twice (n_YZ = 1 ↔ Π²-odd, n_YZ = 2 ↔ Π²-even non-truly). At k ≥ 3 the agreement breaks: a term like YYY has n_YZ = 3 but is Π²-odd (per-class factor 1, not 3). The structurally correct factor is the Π²-class factor, which is 0 / 1 / 2 depending on trichotomy class.

The diagnostic upshot is that F49-F84 are not specifically about bilinears; they are about the Π²-class structure of Pauli terms. Adding higher-body Hamiltonians to a system doesn't break the F-chain, it just routes through the same trichotomy classifier with k-body terms. The F87Z₂³ refinement family later (F103, F105, F106) explores how this plays out at k = 3 and k = 4 in detail.

**Statement (Theorem F85):** For any k-body Pauli term (P_1, P_2, ..., P_k) with letters from {I, X, Y, Z}, under Z-dephasing, the Π²-class trichotomy and the F49 Frobenius scaling generalize:

  - **truly criterion**: term contributes M = 0 iff
    
        #Y is even  AND  #Z is even
    
  - **Π²-parity**: bit_b(σ) = (#Y + #Z) mod 2; Π²-odd if bit_b = 1, Π²-even if bit_b = 0.
  - **trichotomy**: each non-truly term is either Π²-odd or Π²-even non-truly.
  - **Frobenius factor c(k)**:
    
        c(truly term)              = 0
        c(Π²-odd non-truly)        = 1
        c(Π²-even non-truly)       = 2
    
  - **F49 generalized**: a term H_k alone has ‖M‖²_F = 4·c(k)·‖H_k‖²_F·2^N; in a sum the terms of one class are added first and the norm is taken then (Step 4).

The 2-body F49 formula 2^(N+2)·n_YZ·‖H_k‖² used n_YZ as the factor; for the non-truly terms this coincides with c(k) at k=2 (n_YZ=1 ↔ Π²-odd, n_YZ=2 ↔ Π²-even non-truly). For k ≥ 3, n_YZ is no longer the determining quantity (e.g., YYY has n_YZ=3 but c=1 since Π²-odd). Only the Π²-class matters.

The full F-chain (F81, F82, F83, F84) extends verbatim to k-body via the Π²-class generalization:

  - F81: Π·M·Π⁻¹ = M − 2·L_{H_odd} holds for any k-body H, where H_odd is the sum of Π²-odd terms.
  - F82, F84: dissipator-only theorems, body-count-independent.
  - F83: anti-fraction = 1/(2 + 4r), r = ‖H_even_nontruly‖²/‖H_odd‖², generalizes verbatim.

---

## Numerical verification (N=4 chain for k=3, N=5 chain for k=4; all matches at machine precision)

**Trichotomy enumeration** (Pauli tuples over {X, Y, Z}^k, no I):

| k | total | truly | Π²-odd | Π²-even non-truly |
|---|-------|-------|--------|-------------------|
| 2 | 9 = 3² | 3 | 4 | 2 |
| 3 | 27 = 3³ | 7 | 14 | 6 |
| 4 | 81 = 3⁴ | 21 | 40 | 20 |

**Closed form for Π²-odd count**: (3^k − (−1)^k) / 2, since the signs (−1)^{#Y+#Z} of the 3^k words sum to (1 − 1 − 1)^k.

**Frobenius factor verification at k=3** (N=4 chain, γ=0):

| triple | bit_b | #Y | #Z | class | predicted ‖M‖²/(‖H‖²·2^N) | measured |
|--------|-------|----|----|-------|--------------------------|----------|
| XXX | 0 | 0 | 0 | truly | 0 | 0 ✓ |
| XYY | 0 | 2 | 0 | truly | 0 | 0 ✓ |
| XZZ | 0 | 0 | 2 | truly | 0 | 0 ✓ |
| YYY | 1 | 3 | 0 | Π²-odd | 4 | 4 ✓ |
| YYZ | 1 | 2 | 1 | Π²-odd | 4 | 4 ✓ |
| ZZZ | 1 | 0 | 3 | Π²-odd | 4 | 4 ✓ |
| XXY | 1 | 1 | 0 | Π²-odd | 4 | 4 ✓ |
| XXZ | 1 | 0 | 1 | Π²-odd | 4 | 4 ✓ |
| XYZ | 0 | 1 | 1 | Π²-even non-truly | 8 | 8 ✓ |
| XZY | 0 | 1 | 1 | Π²-even non-truly | 8 | 8 ✓ |

All 27 words of k=3 and all 81 of k=4 are run exactly at N = k by [`f80_every_word.py`](../../simulations/f80_every_word.py); `test_F85_kbody_trichotomy_counts` counts the classes.

---

## Proof of the truly criterion

### Step 1: Π²-conjugation acts diagonally with sign (-1)^bit_b

PROOF_F81 Step 1 established: Π² acts on Pauli string σ_α as (-1)^{bit_b(α)}·σ_α, where bit_b(α) = (#Y + #Z) mod 2 of the α multi-index. This is k-body-independent (the proof's Pauli-string argument applies to any tensor structure).

### Step 2: M = 0 iff Π·L·Π⁻¹ = -L - 2Σγ·I

The palindrome residual is M = Π·L·Π⁻¹ + L + 2Σγ·I, so M = 0 iff Π·L·Π⁻¹ = -L - 2Σγ·I (palindrome closure). Under Z-dephasing the dissipator cancels against its own image and the shift, Π·L_diss·Π⁻¹ = -L_diss - 2Σγ·I (the Master Lemma, [PROOF_SVD_CLUSTER_STRUCTURE](PROOF_SVD_CLUSTER_STRUCTURE.md)). What remains is M = Π·L_H·Π⁻¹ + L_H with L_H = -i[H, ·], a condition on H alone.

### Step 3: Π·L_H·Π⁻¹ = -L_H requires single-term-truly per Pauli string

Π carries left multiplication by a Pauli word over to right multiplication and back, at a sign each, and so M is one line for every Hamiltonian ([F80](PROOF_F80_BLOCH_SIGNWALK.md), "Reach beyond the chain"):

    M(ρ) = −2i·H_Y·ρ + 2i·ρ·H_Z,

with H_Y the words of H that hold an odd number of Y's and H_Z those that hold an odd number of Z's. If M = 0, then H_Y·ρ = ρ·H_Z for every ρ; ρ = I gives H_Y = H_Z, this operator commutes with every ρ, and having no identity word it is 0. So M = 0 exactly when H_Y and H_Z are both empty, word by word:

**truly = #Y even AND #Z even**, at every body count and on every graph.

For 2-body (P, Q):
  - #Y even AND #Z even: e.g., (X, X) where #Y=#Z=0; (Y, Y) where #Y=2,#Z=0; (Z, Z) where #Y=0,#Z=2. All truly. ✓
  - {I, X} subset: e.g., (I, X): #Y=#Z=0 even. Truly. ✓
  - (Y, Z), (Z, Y): #Y=#Z=1 odd. Non-truly (Π²-even non-truly). ✓
  - (X, Y), (Y, X), (X, Z), (Z, X): #Y or #Z is odd, the other even. Π²-odd non-truly. ✓

For 3-body, 7 of the 27 words over {X,Y,Z}: XXX, XYY, YXY, YYX, XZZ, ZXZ, ZZX. For 4-body, 21 of the 81.

### Step 4: Frobenius factor closed form via F49 + Π²-class

The same line gives the norm: each side on which a word stands costs 4·2^N·‖H_k‖² ([F83](PROOF_F83_PI_DECOMPOSITION_RATIO.md), Step 2). So the factor counts sides,

    c = (#Y mod 2) + (#Z mod 2),

0 for a truly word, 1 for a Π²-odd word, 2 for a Π²-even non-truly word. A term H_k alone has ‖M‖²_F = 4·c·‖H_k‖²·2^N, and the whole Hamiltonian, the class first and then the norm,

    ‖M‖²_F = 4·‖H_odd‖²·2^N + 8·‖H_even_nontruly‖²·2^N.

The two-body count n_YZ agrees with c for a reason: in a non-truly word of two letters neither Y nor Z occurs twice, so counting the letters and counting the odd numbers is the same. From three letters on a repeated Y or Z breaks this, as in YYY. ∎

### Step 5: F-chain extension to k-body

The F-chain (F81, F82, F83, F84) extends verbatim:

  - **F81** (Π·M·Π⁻¹ = M − 2·L_{H_odd}, Z-dephasing): the proof's Step 1-5 use Π²-conjugation per Pauli string, body-count-independent. Verified at k=3 numerically (`test_F85_kbody_F81_identity_at_k3`).
  - **F82** (T1 amplitude damping): single-site dissipator, H-independent. Closed form ‖D_T1_odd‖_F = γ_T1·√N·2^(N-1) is k-body-independent.
  - **F83** (anti-fraction = 1/(2+4r)): ratio derivation uses Π²-class-grouped Frobenius norms, generalizes verbatim with `_build_kbody_chain` and `_pauli_tuple_pi2_class`.
  - **F84** (thermal amplitude damping with cooling+heating): same closed form applies, dissipator is body-count-independent.

The framework primitives (`predict_pi_decomposition`, `pi_decompose_M`, `predict_residual_norm_squared_from_terms`) accept k-body terms via tuple length detection (2-body uses bond graph for non-chain topology; k≥3 uses chain sliding-window).

---

## Reading

F85 closes the analytical Π-decomposition theory across body-counts:

| Theorem | scope before F85 | scope after F85 |
|---------|------------------|-----------------|
| F49 (Frobenius scaling) | 2-body, n_YZ-based | k-body, c(k)-based via Π²-class |
| Π²-class trichotomy (truly / Π²-odd / Π²-even non-truly) | 2-body bilinears | k-body terms |
| F80 (Spec(M) = ±2i·Spec(H)) | 2-body chain Π²-odd | Π²-odd words that stand on one side, any body count, any graph |
| F81 (Π·M·Π⁻¹ = M − 2·L_H_odd) | 2-body | k-body verbatim |
| F82, F84 (dissipator violations) | dissipator only | unchanged |
| F83 (anti-fraction = 1/(2+4r)) | 2-body | k-body verbatim |

**The n_YZ formula in F49 holds at 2-body only.** The structurally correct factor is c(k) ∈ {0, 1, 2} based on Π²-class, where:

  - 2-body, non-truly terms: c = n_YZ (Π²-odd ↔ n_YZ=1, Π²-even non-truly ↔ n_YZ=2).
  - k ≥ 3: c is determined by Π²-class alone, not by n_YZ.

For example, 3-body YYY has n_YZ=3 but c=1 (Π²-odd). The factor is 4, not 4·3 = 12.

**Verified:** every word of three and of four letters, exactly at N = k; chosen terms against the built residual, k=3 at N=4, 5 and k=4 at N=5, at machine precision; the F81 identity on a k=3 chain.

**Framework primitives (k-body support added):**
- `_pauli_tuple_is_truly(letters)`: O(k) classifier, "#Y even AND #Z even".
- `_pauli_tuple_pi2_class(letters)`: returns 'truly', 'pi2_odd', or 'pi2_even_nontruly'.
- `_build_kbody_chain(N, terms)`: chain sliding-window builder for any tuple length.
- `predict_pi_decomposition(chain, terms)`: extended to accept k-body tuples; auto-detects body count.
- `pi_decompose_M(chain, terms, gamma_z, gamma_t1, gamma_pump)`: extended for k-body.
- `predict_residual_norm_squared_from_terms(chain, terms, gamma_t1)`: rewritten using Π²-class instead of n_YZ; backward-compatible at 2-body.
- 2-body topology preserved via bond graph (chain/ring/star/K_N); k-body uses chain sliding-window.

**Pytest lock:** `test_F85_kbody_trichotomy_counts` (counts at k=2,3,4) + `test_F85_kbody_predict_pi_decomposition` (forward primitive matches numerical at k=3, k=4) + `test_F85_kbody_F81_identity_at_k3` (F81 verbatim at k=3). All existing 2-body tests (92 prior) pass unchanged via backward compatibility.

**Source:** Discovered 2026-04-30 (Tom + Claude). Empirical exploration of 3-body and 4-body Pauli-tuple ‖M‖² ratios revealed the trichotomy persists with factor scheme {0, 4, 8}, but the n_YZ-based F49 formula breaks for k ≥ 3. Tracing the structural reason gave the truly criterion "#Y even AND #Z even" and the c(k) ∈ {0, 1, 2} factor scheme. Tom's "wir werden sicher viel unabhängiger und schneller damit" prompted full implementation.

**Open generalizations:**
- The cluster values of F80 at k ≥ 3: Spec(M) = ±2i·Spec(H) is proved for every Hamiltonian whose words all stand on the same side of ρ ([F80](PROOF_F80_BLOCH_SIGNWALK.md), "Reach beyond the chain"); a closed formula for Spec(H) itself is not.
- The framework's builders place terms of k ≥ 3 letters on a chain only; the criterion and the factor do not use the graph.
