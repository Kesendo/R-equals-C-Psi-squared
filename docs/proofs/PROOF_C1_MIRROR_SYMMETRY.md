# Proof: Mirror Symmetry of the Closure-Breaking Coefficient c₁

**Date:** 2026-04-20
**Authors:** Thomas Wicht, Claude
**Status:** Proven (kinematic, Tier 1)
**Formula:** F71 in [Analytical Formulas](../ANALYTICAL_FORMULAS.md)
**Numerical verification:** [OBC Sine-Basis Structure](../../review/OBC_SINE_BASIS_FINDINGS.md)

---

## Abstract

F71 is the spatial-mirror law of the closure-breaking coefficient. For a uniform N-qubit XY chain under uniform Z-dephasing and any reflection-symmetric initial state, perturbing the coupling at bond b produces, summed over the sites, the same first-order purity response as perturbing its mirror partner bond N−2−b:

    c₁(N, b, ρ₀) = c₁(N, N−2−b, ρ₀)   for all b ∈ {0, …, N−2},

where c₁ is the leading coefficient of the closure sum Σ_i ln α_i under a single-bond δJ. The proof is purely kinematic: the spatial reflection R (site i ↔ N−1−i) commutes with the uniform Hamiltonian and with uniform Z-dephasing, so the bond-wise profile is blind to handedness. The chain does not care which half you flip; the count of independent c₁ components drops from N−1 to at most ⌈(N−1)/2⌉.

The law degrades gracefully off the uniform line. F100 carries the same mirror to the F86c Q_peak, with the bond-mirror deviation D(b) = c₁(b) − c₁(N−2−b) exactly odd in the F71-anti-palindromic part of J (any palindromic J keeps D = 0); F101 is the dephasing-axis version, and the spectrum-side partner F91 says the two diagonal mirror blocks of L see only the symmetric part of γ. Orthogonal to all of these is [the K₁ chiral mirror](PROOF_K_PARTNERSHIP.md) (PTF), which pairs single-excitation modes by sublattice color rather than bonds across the center.

## Statement

For a uniform N-qubit XY chain with uniform Z-dephasing γ₀ and any reflection-symmetric initial state ρ₀ (defined in the Proof section), the closure-breaking coefficient c₁ satisfies:

    c₁(N, b, ρ₀) = c₁(N, N−2−b, ρ₀)

for all bond indices b ∈ {0, 1, ..., N−2}.

Here c₁(N, b, ρ₀) is the first-order coefficient of the closure sum under a single-bond perturbation at bond b:

    Σ_i ln(α_i(δJ at bond b)) = c₁(N, b, ρ₀) · δJ + O(δJ²)

---

## Setup

- H = (J/2) · Σ_{b=0}^{N−2} (X_b X_{b+1} + Y_b Y_{b+1}), uniform J
- L(ρ) = −i[H, ρ] + γ₀ · Σ_i (Z_i ρ Z_i − ρ), uniform γ₀
- Chain A: all bonds at coupling J (unperturbed)
- Chain B(b): bond b at coupling J + δJ (perturbed)
- α_i: per-site purity rescaling factor from fitting P_B(i, t) ≈ P_A(i, α_i · t)
- C(b, δJ) := Σ_i ln α_i(δJ at bond b): the closure sum at finite δJ
- c₁(b) := ∂C(b, δJ)/∂(δJ) |_{δJ=0}, the first-order closure coefficient; numerically extracted as the symmetric difference [C(b, +δJ) − C(b, −δJ)] / (2·δJ)

---

## Ingredients

### 1. Spatial reflection operator R

R acts on the N-qubit Hilbert space by mapping site i to site N−1−i. On single-qubit operators: R · O_i · R = O_{N−1−i}.

### 2. OBC sine modes are eigenstates of R

The single-excitation eigenmodes of the XY chain with open boundary conditions are:

    ψ_k(i) = √(2/(N+1)) · sin(π · k · (i+1) / (N+1)),   k = 1, ..., N

Under reflection:

    ψ_k(N−1−i) = √(2/(N+1)) · sin(π · k · (N−i) / (N+1))
               = √(2/(N+1)) · sin(π · k − π · k · (i+1) / (N+1))
               = √(2/(N+1)) · [sin(π · k) cos(π · k · (i+1)/(N+1))
                              − cos(π · k) sin(π · k · (i+1)/(N+1))]
               = √(2/(N+1)) · [0 − (−1)^k · sin(π · k · (i+1)/(N+1))]
               = (−1)^(k+1) · ψ_k(i)

Therefore: R |ψ_k⟩ = (−1)^(k+1) |ψ_k⟩.

### 3. R maps bonds to mirror bonds

R maps site b to site N−1−b and site b+1 to site N−2−b. Therefore the bond operator T_b = (X_b X_{b+1} + Y_b Y_{b+1}) / 2 transforms as:

    R · T_b · R = T_{N−2−b}

### 4. The Liouvillian commutes with R (for uniform parameters)

L_A has uniform J on all bonds and uniform γ₀ on all sites. Since H = Σ_b J · T_b is symmetric under R (sum over all bonds), and D = γ₀ · Σ_i (Z_i · · · Z_i − ·) is symmetric under R (sum over all sites with Z_i mapping to Z_{N−1−i}):

    [L_A, R_sup] = 0

where R_sup(ρ) = R · ρ · R is the superoperator lift.

### 5. Perturbed Liouvillian transforms under R

The perturbed Liouvillian L_B(b) differs from L_A only at bond b. Applying R_sup:

    R_sup · L_B(b) · R_sup = L_B(N−2−b)

because R maps the perturbation at bond b to bond N−2−b.

---

## Proof

Let ρ₀ be a **reflection-symmetric initial state**, meaning:

    R · ρ₀ · R = U · ρ₀ · U†

for some product of single-site unitaries U = ⊗_i U_i that is a symmetry of the Liouvillian whichever bond is changed, [L_B(b), U_sup] = 0 for every b (with U_sup(ρ) = U ρ U†). Every XX+YY bond term and the Z-dephasing dissipator commute with conjugation by the excitation-parity operator U = ∏_i Z_i = (−1)^n̂ and by the flip of every qubit U = ∏_i X_i, so both are such symmetries. For ψ_k + vac, Dicke, GHZ and W states the first of them (or U = I) is all that is needed; |0101⟩, whose mirror image |1010⟩ is |0101⟩ flipped, needs the second.

Why this is enough: conjugation by a product of single-site unitaries commutes with the partial trace onto any site, Tr_{¬i}(U σ U†) = U_i · Tr_{¬i}(σ) · U_i†, and purity is invariant under unitary conjugation. So ρ₀ and R_sup · ρ₀ have identical per-site purities at every site, and (Step 2) this persists under evolution.

**Example (ψ_k + vac).** For ρ₀ = (|vac⟩ + |ψ_k⟩)(⟨vac| + ⟨ψ_k|) / 2:

    R · ρ₀ · R = (|vac⟩ + (−1)^(k+1) |ψ_k⟩)(⟨vac| + (−1)^(k+1) ⟨ψ_k|) / 2.

For odd k this is ρ₀ itself (U = I). For even k the coherences |vac⟩⟨ψ_k| and |ψ_k⟩⟨vac| pick up a minus sign while the diagonal blocks are unchanged, and this sign flip is exactly conjugation by U = (−1)^n̂: U|vac⟩ = |vac⟩ and U|ψ_k⟩ = −|ψ_k⟩ (single excitation). Dicke, GHZ and W states are R-invariant outright (U = I).

**Step 1: Relate time evolution under bond b to bond N−2−b.**

    ρ_B(b, t) = exp(L_B(b) · t) · ρ₀

Apply R_sup to both sides:

    R_sup · ρ_B(b, t) = exp(R_sup · L_B(b) · R_sup · t) · (R_sup · ρ₀)
                     = exp(L_B(N−2−b) · t) · (R_sup · ρ₀)

**Step 2: Relate per-site purities.**

    P_B(b, i, t) = Tr[(Tr_{¬i}(ρ_B(b, t)))²]

**Lemma (partial trace under reflection):** for any operator σ on N qubits,

    Tr_{¬i}(R · σ · R) = Tr_{¬(N−1−i)}(σ).

*Proof.* In computational-basis matrix elements, R|x⟩ = |Rx⟩ where (Rx)_j = x_{N−1−j}. Fixing bit a at position i of Rx is equivalent to fixing bit a at position N−1−i of x. Summing over the remaining bits produces the claimed identity. Note that R is a site permutation, not a local operation, so no single-qubit conjugation appears on the right side. ∎

Apply the lemma with σ = R_sup · ρ_B(b, t) (so that R · σ · R = R² · ρ_B · R² = ρ_B):

    Tr_{¬i}(ρ_B(b, t)) = Tr_{¬(N−1−i)}(R_sup · ρ_B(b, t)).

Hence:

    P_B(b, i, t) = Tr[(Tr_{¬(N−1−i)}(R_sup · ρ_B(b, t)))²].

From Step 1, R_sup · ρ_B(b, t) = exp(L_B(N−2−b) · t) · (R_sup · ρ₀), so:

    P_B(b, i, t) = Tr[(Tr_{¬(N−1−i)}(exp(L_B(N−2−b) · t) · (R_sup · ρ₀)))²].

Finally, evolve R_sup · ρ₀ under L_B(N−2−b). By reflection-symmetry (as defined above), R_sup · ρ₀ = U ρ₀ U† with [L_B(N−2−b), U_sup] = 0, so the conjugation commutes through the evolution:

    exp(L_B(N−2−b) · t) · (U ρ₀ U†) = U · [exp(L_B(N−2−b) · t) · ρ₀] · U†,

and conjugation by U, a product of single-site unitaries, leaves every per-site purity unchanged (Tr_{¬i}(U σ U†) = U_i Tr_{¬i}(σ) U_i†). So:

    Tr[(Tr_{¬(N−1−i)}(exp(L_B(N−2−b) · t) · (R_sup · ρ₀)))²]
    = Tr[(Tr_{¬(N−1−i)}(exp(L_B(N−2−b) · t) · ρ₀))²]
    = P_B(N−2−b, N−1−i, t).

**Step 3: From purity identity to α identity.**

The α_i fitting matches P_B(b, i, t) against P_A(i, α_i · t). The fit is a model ansatz (hence the ≈), but Step 2 makes the two purity traces pointwise identical in t, so any deterministic fitting procedure returns the same α on both sides; the identity below is exact regardless of fit quality. From Step 2:

    P_B(b, i, t) = P_B(N−2−b, N−1−i, t)

By the same reflection argument on the unperturbed chain:

    P_A(i, t) = P_A(N−1−i, t)

Therefore the α fit at (bond b, site i) gives the same result as the α fit at (bond N−2−b, site N−1−i):

    α_i(δJ at bond b) = α_{N−1−i}(δJ at bond N−2−b)

**Step 4: Sum over sites.**

    Σ_i ln(α_i(δJ at b)) = Σ_i ln(α_{N−1−i}(δJ at N−2−b))

Re-indexing j = N−1−i:

    = Σ_j ln(α_j(δJ at N−2−b))

So the closure sums agree at every δJ: C(b, δJ) = C(N−2−b, δJ). Every coefficient of the δJ-expansion therefore agrees; in particular the first-order coefficient:

    c₁(b) = c₁(N−2−b)

∎

---

## Scope and limitations

**Valid for:**
- Any uniform XY chain (all J_b = J) with uniform Z-dephasing (all γ_i = γ₀)
- Any reflection-symmetric initial state in the sense defined in the Proof section, among them ψ_k + vac for all k, Dicke states, GHZ, W, and every bit string that reads from the other end as the same string (|0110⟩, U = I) or as its flip (|0101⟩, U = ∏_i X_i)
- Any N ≥ 2

Where a site purity never moves, as for GHZ and the half-filled Dicke state, always ½, the fit fixes no α_i and c₁ is not defined; the purity identity of Step 2 holds there too.

**Does NOT require:**
- Specific form of the Hamiltonian beyond reflection symmetry, IF the initial state is exactly R-invariant (R · ρ₀ · R = ρ₀, e.g. odd-k ψ_k + vac, Dicke, GHZ, W): then U = I and the argument runs for any Hamiltonian with [H, R] = 0 whose changed bond term satisfies R · T_b · R = T_{N−2−b}, and any dissipator with [D, R_sup] = 0.
- Excitation-number conservation. Uniform amplitude damping breaks it yet preserves the mirror identity for U = (−1)^n̂, because it still commutes with conjugation by that U. The operative extra ingredient for even-k ψ_k + vac is that local symmetry, not number conservation. Amplitude damping does not commute with the flip of every qubit (the flip turns the loss into a gain), and with damping |0101⟩ loses the purity identity.

**Breaks for:** (in general)
- Non-uniform coupling (J_b ≠ J_{N−2−b}): reflection symmetry of L_A lost
- Non-uniform dephasing (γ_i ≠ γ_{N−1−i}): reflection symmetry of D lost
- Initial states that are not reflection-symmetric in that sense; which of them keep the purity identity of Step 2 all the same is open. For bit strings on the uniform XY chain under uniform Z-dephasing it is settled: none does. At order t² the purity of a site falls by 2J²t² for each neighbour in the other state, and only a string that reads from the other end as itself or as its flip has at every site as many such neighbours as at the mirror site (compare from the ends inward).
- Up-to-sign initial states (even-k ψ_k + vac) in a uniform transverse field h · Σ_i X_i: [H, R] = 0 still holds, but the field anticommutes with U site-wise, and the purity identity fails at linear order in h (by up to ~7·10⁻² at N = 4, h = 0.3, ψ₂ + vac, t = 0.3 and 0.8), while exactly R-invariant states survive the same field at machine precision. Probe: [`simulations/mirror/c1_mirror_scope_probe.py`](../../simulations/mirror/c1_mirror_scope_probe.py)

**Verified:**
- N = 3, 4, 5, 6, ψ_1 + vac: residual < 2·10⁻⁹ (largest 1.32·10⁻⁹ at N = 6)
- N = 4, 5, 6, ψ_2 + vac: residual < 5·10⁻¹⁰ (largest 4.22·10⁻¹⁰ at N = 6)
- Source: [`simulations/eq021_obc_sine_basis.py`](../../simulations/eq021_obc_sine_basis.py), [`simulations/c1_veffect_scaling_small.py`](../../simulations/c1_veffect_scaling_small.py); scope boundary: [`simulations/mirror/c1_mirror_scope_probe.py`](../../simulations/mirror/c1_mirror_scope_probe.py)

---

## Generalisation to non-uniform J (F100)

The proof above takes uniform J as a hypothesis (Ingredient 4: \[L_A, R_sup\] = 0 for uniform coupling). F100 extends it: the mirror identity holds not just for uniform J but for every **palindromic** J (J_b = J_{N−2−b}), however non-uniform the palindromic part is. Uniform is merely the simplest palindromic profile.

For a general non-uniform J the bond-mirror **breaks gracefully, not hard**. Write the mirrored profile F71(J)_b := J_{N−2−b} and split J = J_sym + J_anti into its F71-palindromic and F71-anti-palindromic parts. The R-equivariant version of this proof's apparatus gives c₁(b; J) = c₁(N−2−b; F71(J)), from which the deviation D(b) = c₁(b) − c₁(N−2−b) is an **exactly odd function of J_anti**: D(b; J_sym, −J_anti) = −D(b; J_sym, J_anti). Hence D = 0 for any palindromic J (J_anti = 0), and D is leading-order linear in the asymmetries J_b' − J_{N−2−b'} of the bond pairs otherwise. See [F100](../ANALYTICAL_FORMULAS.md#f100) and [the bond-mirror parity proof](PROOF_F100_C1_QPEAK_MIRROR_J_PARITY.md).

## Relation to other results

- **F1 (Palindrome):** The Π operator is a different symmetry (a map of the Pauli letters at every site, not a spatial reflection). F71 uses spatial R, not Π. R is an involution and commutes with the uniform-chain Liouvillian L. Π has order four, Π² being conjugation by X^⊗N, and it does not commute with L but reverses it: Π·L·Π⁻¹ = −L − 2Nγ₀·I. They act on different things too: Π maps XY-weight w to N−w, R maps site i to site N−1−i.
- **F70 (ΔN selection rule):** F70 restricts WHICH sectors contribute to c₁. F71 restricts the SPATIAL structure of c₁ across bonds. Complementary, not overlapping.
- **EQ-019 (bond-position dependence):** F71 halves the independent components of the c₁ bond profile: at most ⌈(N−1)/2⌉ values are independent instead of N−1.
- **F100 (non-uniform-J generalisation):** extends F71 from uniform to palindromic J; for any other J the deviation is odd in the F71-anti-palindromic component of J.

---

*The mountain is symmetric. The painters on opposite sides see the same total.*
