# Proof of F83: Π-Decomposition Ratio Closed Form for Mixed Hamiltonians

**Tier:** 1 (closed-form derivation from F80 and F81 + numerical verification N=3,4,5).
**Date:** 2026-04-30
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Depends on:**
- [PROOF_F81_PI_CONJUGATION_OF_M.md](PROOF_F81_PI_CONJUGATION_OF_M.md) Step 6 (M_anti = L_{H_odd} for Z-dephasing)
- [PROOF_F80_BLOCH_SIGNWALK.md](PROOF_F80_BLOCH_SIGNWALK.md) ("Reach beyond the chain": M for every Hamiltonian, word by word)
- [PROOF_SVD_CLUSTER_STRUCTURE.md](PROOF_SVD_CLUSTER_STRUCTURE.md) (Master Lemma: M is γ-independent)
- [`framework/diagnostics/f49_frobenius_scaling.py`](../../simulations/framework/diagnostics/f49_frobenius_scaling.py) (`predict_residual_norm_squared_from_terms`, the norm evaluated from the terms)

## Abstract

F49 closed the Frobenius scaling of the palindrome residual M under Z-dephasing, summing across the Π²-trichotomy classes (truly / Π²-odd / Π²-even-non-truly). F81 then split M itself into symmetric and antisymmetric pieces under Π conjugation. The natural composition question is: how does the Π-symmetric / Π-antisymmetric split distribute across the three trichotomy classes?

This proof writes the closed-form distribution. M_anti carries content only from the Π²-odd part of the Hamiltonian (this is the F81 identity in slogan form). M_sym carries content from BOTH the Π²-odd part and the Π²-even-non-truly part, weighted by different prefactors. The Π²-truly part contributes nothing to either piece (it makes M = 0 by definition). So the ratio between M_anti and the Π²-even-non-truly piece of M_sym is a clean function of the Frobenius weights of H_odd versus H_even_non_truly: a closed-form expression in the trichotomy weights, independent of the Z-dephasing rate, of the graph and of the body count.

The mechanism is the F81 identity composed with F80's one line for M. F81 tells you what Π conjugation does to M; the one line tells you on which side of ρ each word of H leaves its residual, a Π²-odd word on one side and a Π²-even non-truly word on both, and each side costs the same. Combining them gives the per-class contribution to M_anti and M_sym.

The upshot is that the two norms together give the weights of the Π²-odd and of the Π²-even non-truly part of H; the truly part leaves no trace in M. F112 later builds on this further by going one level deeper into the Π +i / Π −i eigenspace split of M_anti, but the cleaner two-way split of F83 is the building block.

**Statement (Theorem F83):** For any Hamiltonian H, its Pauli words sorted by Π²-parity and trichotomy as

    H = H_truly + H_odd + H_even_nontruly,

under Z-dephasing at any γ ≥ 0, the residual M = Π·L·Π⁻¹ + L + 2Σγ·I and its halves M_sym = (M + Π·M·Π⁻¹)/2 and M_anti = (M − Π·M·Π⁻¹)/2 have the closed-form Frobenius norms

    ‖M‖²_F        = 4 · ‖H_odd‖²_F · 2^N  +  8 · ‖H_even_nontruly‖²_F · 2^N,
    ‖M_anti‖²_F  = 2 · ‖H_odd‖²_F · 2^N,
    ‖M_sym‖²_F   = 2 · ‖H_odd‖²_F · 2^N  +  8 · ‖H_even_nontruly‖²_F · 2^N.

The Π-decomposition anti-fraction (relative to ‖M‖²) is

    anti-fraction = ‖H_odd‖²_F / (2·‖H_odd‖²_F + 4·‖H_even_nontruly‖²_F)
                  = 1 / (2 + 4·r),         where r = ‖H_even_nontruly‖²_F / ‖H_odd‖²_F.

Special cases:

  - r = 0 (pure Π²-odd):              anti = 1/2,  the F81 "50/50" split.
  - r = ∞ (pure Π²-even non-truly):   anti = 0,    the F81 "100/0" trivial split.
  - r = 1 (equal-norm mix XY+YZ):     anti = 1/6,  the empirical "5/6 + 1/6" finding.
  - r = 1/2 (more odd, e.g. XY+YX+YZ): anti = 1/4.
  - r = 2 (more even, e.g. XY+YZ+ZY):  anti = 1/10.

The truly part (H_truly) drops out of all three norms (Step 2); only H_odd and H_even_nontruly contribute.

---

## Numerical verification (N=3 and N=4, all matches at machine precision)

| H | ‖H_odd‖² | ‖H_even‖² | r | predicted ‖M‖² | measured ‖M‖² | predicted anti | measured anti |
|---|----------|-----------|---|----------------|---------------|----------------|---------------|
| XY+YX (pure odd) at N=3 | 32 | 0 | 0 | 1024 | 1024 | 0.5000 | 0.5000 |
| YZ+ZY (pure even non-truly) at N=3 | 0 | 32 | ∞ | 2048 | 2048 | 0.0000 | 0.0000 |
| XY+YZ (mixed equal) at N=3 | 16 | 16 | 1 | 1536 | 1536 | 0.1667 | 0.1667 |
| XY+YX+YZ (asymmetric, more odd) at N=3 | 32 | 16 | 1/2 | 2048 | 2048 | 0.2500 | 0.2500 |
| XY+YX+YZ+ZY (full mix) at N=3 | 32 | 32 | 1 | 3072 | 3072 | 0.1667 | 0.1667 |
| XX+XY+YZ (truly + mixed) at N=3 | 16 | 16 | 1 | 1536 | 1536 | 0.1667 | 0.1667 |
| (same six configurations at N=4) | (96 / 0 / 48 / 96 / 96 / 48) | (0 / 96 / 48 / 48 / 96 / 48) | (0 / ∞ / 1 / ½ / 1 / 1) | (6144 / 12288 / 9216 / 12288 / 18432 / 9216) | (matches) | (matches) | (matches) |

---

## Proof

### Step 1: ‖M_anti‖² closed form

By F81 (PROOF_F81 Step 6) for Z-dephasing, M_anti = L_{H_odd} = -i[H_odd, ·]; its proof goes Pauli string by Pauli string and holds for every H. The standard commutator-Frobenius identity for traceless Hermitian H_odd acting on a 2^N-dimensional Hilbert space gives

    ‖L_{H_odd}‖²_F = 2 · 2^N · ‖H_odd‖²_F.

(Identity: ‖[H, ·]‖²_F = 2·d·‖H‖²_F − 2·|tr(H)|², with tr(H_odd) = 0 since H_odd is a sum of non-identity Pauli strings.)

Therefore ‖M_anti‖²_F = 2 · 2^N · ‖H_odd‖²_F. ∎

### Step 2: ‖M‖² from the two sides

For every Hamiltonian M is one line ([F80](PROOF_F80_BLOCH_SIGNWALK.md), "Reach beyond the chain"):

    M(ρ) = −2i·H_Y·ρ + 2i·ρ·H_Z,

with H_Y the words of H that hold an odd number of Y's and H_Z those that hold an odd number of Z's. Left multiplication by an operator A has the norm ‖A⊗I‖²_F = 2^N·‖A‖²_F, right multiplication the same, and the two are orthogonal for traceless operators, tr[(A⊗I)†(I⊗Bᵀ)] = tr(A†)·tr(B) = 0 ([F155](PROOF_F155_PHYSICAL_GENERATOR_POLARITY_BREAK.md), Lemma 3). H_Y and H_Z have no identity word, so

    ‖M‖²_F = 4 · 2^N · (‖H_Y‖²_F + ‖H_Z‖²_F).

A Π²-odd word has one of its two numbers odd and is in one of the two operators; a Π²-even non-truly word has both odd and is in both; a truly word is in neither. Distinct words are Frobenius-orthogonal, so the bracket is ‖H_odd‖² + 2·‖H_even_nontruly‖²: a Π²-odd word costs 4·2^N per unit ‖H‖², a Π²-even non-truly word 8·2^N.

The per-class total is the norm of the class's combined sub-Hamiltonian, ‖H_odd‖² and ‖H_even_nontruly‖², not the sum of per-term norms. For terms built from distinct Pauli strings the two coincide, since distinct strings are Frobenius-orthogonal. They part company as soon as two terms in one class place the same string on the bond graph, which an identity leg makes possible: on a chain at N=3, (Z,I) and (I,Z) both put a Z on site 1, so Σ_k ‖H_k‖² = 32 while ‖H_odd‖² = 48, and it is 48 that the closed form needs (‖M‖² = 4·2³·48 = 1536, matching the built residual). The same happens for a lone term on a topology whose bonds revisit a site: (Z,I) on a star at N=4 is 3·Z at the hub, ‖H‖² = 144 against a per-bond 48. So the statement is

    Σ over the class first, then take the norm.

Hence

    ‖M‖²_F = 4 · 2^N · ‖H_odd‖²_F + 8 · 2^N · ‖H_even_nontruly‖²_F. ∎

### Step 3: ‖M_sym‖² by Pythagoras

By F81 Step 6 the norms add, ‖M‖² = ‖M_sym‖² + ‖M_anti‖². Hence

    ‖M_sym‖²_F = ‖M‖²_F − ‖M_anti‖²_F
                = (4 · 2^N · ‖H_odd‖² + 8 · 2^N · ‖H_even_nontruly‖²) − (2 · 2^N · ‖H_odd‖²)
                = 2 · 2^N · ‖H_odd‖²_F + 8 · 2^N · ‖H_even_nontruly‖²_F. ∎

### Step 4: anti-fraction closed form

Taking the ratio:

    anti-fraction = ‖M_anti‖²/‖M‖²
                  = (2 · 2^N · ‖H_odd‖²) / (4 · 2^N · ‖H_odd‖² + 8 · 2^N · ‖H_even_nontruly‖²)
                  = ‖H_odd‖² / (2·‖H_odd‖² + 4·‖H_even_nontruly‖²)
                  = 1 / (2 + 4·r),

where r = ‖H_even_nontruly‖²/‖H_odd‖². The 2^N factors and γ-dependence cancel out (Master Lemma: M is γ-independent for Z-dephasing). ∎

### Step 5: γ-independence by Master Lemma

The closed form uses only ‖H_odd‖²_F and ‖H_even_nontruly‖²_F, which are properties of the Hamiltonian alone (no dissipation). Master Lemma (PROOF_SVD_CLUSTER_STRUCTURE) ensures M is γ_z-independent for pure Z-dephasing, so all three norms are γ_z-independent. The closed form is for Z-dephasing alone: T1 amplitude damping adds to both halves, the same for every H, 4^(N−1)·Σ_l γ_T1,l² to ‖M_anti‖² ([F82](PROOF_F82_T1_DISSIPATOR_CORRECTION.md)) and 4^(N−1)·[2·Σ_l γ_T1,l² + 4·(Σ_l γ_T1,l)²] to ‖M_sym‖² (the rest of the [T1 closed form](PROOF_F1_T1_RESIDUAL_CLOSED_FORM.md)).

---

## Why the factor 8 for Π²-even non-truly?

A Π²-odd word leaves its residual on one side of ρ, a Π²-even non-truly word on both, and each side costs the same. Read on the commutator L = L_H and its mirror image Π·L·Π⁻¹, class by class:

  - **Truly**: Π·L·Π⁻¹ = −L, giving ‖M‖² = 0.
  - **Π²-odd non-truly**: Π·L·Π⁻¹ is a sum of anticommutators ±i·{T, ·}, one for each word T, and ⟨Π·L·Π⁻¹, L⟩_F = 0: a Pauli string R that commutes with T has [T, R] = 0, one that anticommutes has {T, R} = 0, and distinct words send R to distinct strings. ‖M‖² = 2‖L‖².
  - **Π²-even non-truly**: Π·L·Π⁻¹ = +L. ‖M‖² = 4‖L‖².

Combined with ‖L_H‖² = 2·2^N·‖H‖² (commutator identity), this gives the per-class scaling factors 0 (truly), 4·2^N (Π²-odd non-truly), 8·2^N (Π²-even non-truly).

---

## Reading

F83 closes the Π-decomposition picture analytically across all Hamiltonian classes:

| Class | r | anti-fraction | meaning |
|-------|---|---------------|---------|
| truly | undefined (M=0) | undefined | mirror perfectly closes |
| pure Π²-odd | 0 | 1/2 (50/50) | F81 Step 8: balanced split |
| pure Π²-even non-truly | ∞ | 0 (100/0) | M is fully Π-symmetric, mirror-aligned |
| equal mix odd+even | 1 | 1/6 | the "5/6 + 1/6" empirical finding |
| general mix | r | 1/(2+4r) | continuous family |

For Π²-odd content the "drive" (M_anti) is half of M; for Π²-even non-truly content the drive is zero (M is fully "remembered"). Mixed Hamiltonians interpolate continuously via the Frobenius-norm ratio r.

**Connection to F80, F81, F82**:

- F80 says what M and its spectrum are. F83 gives ‖M‖² for any Hamiltonian; the two are consistent (F80's Frobenius identity ‖M‖² = 4·‖H‖²·2^N is recovered when r = 0, i.e., pure Π²-odd).
- F81 says how M decomposes under Π-conjugation (M_sym + M_anti). F83 gives the closed form for the norm ratio of this decomposition.
- F82 adds the T1 dissipator correction. With T1 enabled, an additional ‖D_{T1, odd}‖² joins M_anti's norm, which `pi_decompose_M` reads as `f81_violation`; M_sym gains its own part (Step 5).

**Verified:** N = 3, 4, 5 across 11 non-truly configurations, six of them mixed, at machine precision.
[`f80_every_word.py`](../../simulations/f80_every_word.py) checks the three norms exactly on one Hamiltonian holding all 63 Pauli words of three sites.
**Framework primitives:**
- `fw.predict_residual_norm_squared_from_terms(chain, terms)`: returns ‖M‖².
- `fw.predict_pi_decomposition(chain, terms)`: returns the three norms and r.
- `fw.predict_pi_decomposition_anti_fraction(chain, terms)`: returns the F83 anti-fraction closed form 1/(2 + 4·r).

**Verified topologies:** chain (N=3,4,5 in `test_F83_pi_decomposition_anti_fraction_closed_form`), ring/star/complete K_N (N=4 in `test_F83_topology_generalization`). The matrix-based `predict_pi_decomposition` primitive builds H_odd and H_even_nontruly via `_build_bilinear` which respects the chosen topology's bond graph.

**Open generalizations:**
- Non-Z dissipators: F82 covers T1 specifically; combining F82 with F83 for general dissipator + general Hamiltonian is the next step.
