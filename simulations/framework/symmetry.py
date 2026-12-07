"""Symmetry operators and panels: Π conjugation, K-chiral, F71 chain-mirror, Y-parity.

Public API:
  Π conjugation:  pi_action, pi_squared_eigenvalue, build_pi_full
  Parity selection: respects_bit_a_parity, respects_bit_b_parity, is_both_parity_even
  Chain-mirror (F71): chain_mirror_state, f71_symmetric_projector,
                       f71_antisymmetric_projector, f71_eigenstate_class,
                       receiver_engineering_signature, bond_mirror_basis
  Chiral panel: chiral_K_full, k_classify_pauli, k_classify_hamiltonian, chiral_panel
  Y-parity panel: y_parity_panel
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

from .pauli import (
    PAULI_LABELS, _PAULI_MATRICES,
    _resolve, bit_a, bit_b,
    _k_to_indices, _indices_to_k,
    _vec_to_pauli_basis_transform, pauli_basis_vector,
)


# ----------------------------------------------------------------------
# Π conjugation (per site and full Pauli-string basis)
# ----------------------------------------------------------------------
# Π is the palindrome operator for a single-letter dephasing dissipator.
# Per dephase_letter ∈ {'X', 'Y', 'Z'} it flips the Klein axis that
# swaps the dissipator's per-letter immune sector with its damped sector:
#
#   Z-dephasing (immune {I, Z}, damped {X, Y}): flip bit_a, phase  i^bit_b.
#                I↔X (sign 1), Y↔Z (sign  i).
#   X-dephasing (immune {I, X}, damped {Y, Z}): flip bit_b, phase −i^bit_a.
#                I↔Z (sign 1), X↔Y (sign −i).
#   Y-dephasing (immune {I, Y}, damped {X, Z}): flip bit_a, phase −i^bit_b.
#                I↔X (sign 1), Y↔Z (sign −i).
#
# Π_X and Π_Y are derived from Π_Z by SU(2) rotation: Π_X = V_xz·Π_Z·V_xz⁻¹
# (Hadamard X↔Z), Π_Y = V_yz·Π_Z·V_yz⁻¹ (X-axis π/2 rotation Y↔Z). The
# resulting phase carries the sign of V's action on the rotated letters.

def pi_action(idx, dephase_letter='Z'):
    """Return ((new_a, new_b), phase) for Π acting on Pauli at idx.

    Args:
        idx: Pauli letter index, either a string ('I','X','Y','Z') or
            (bit_a, bit_b) tuple.
        dephase_letter: which dissipator's palindrome is being built. The
            choice determines which Klein axis Π flips and the phase
            convention. Default 'Z'.

    Returns:
        ((new_a, new_b), phase) — the Klein index after Π and the phase.
    """
    a, b = _resolve(idx)
    if dephase_letter == 'Z':
        return (1 - a, b), (1j if b == 1 else 1)
    if dephase_letter == 'X':
        return (a, 1 - b), (-1j if a == 1 else 1)
    if dephase_letter == 'Y':
        return (1 - a, b), (-1j if b == 1 else 1)
    raise ValueError(
        f"dephase_letter must be 'X', 'Y', or 'Z'; got {dephase_letter!r}"
    )


def pi_squared_eigenvalue(indices, dephase_letter='Z'):
    """Π² eigenvalue on a Pauli string for a given dephasing letter.

    Π² counts the bit that the per-letter phase depends on (the bit
    preserved under the axis flip): bit_b for Z and Y, bit_a for X.
    """
    if dephase_letter not in ('X', 'Y', 'Z'):
        raise ValueError(
            f"dephase_letter must be 'X', 'Y', or 'Z'; got {dephase_letter!r}"
        )
    bit_fn = bit_a if dephase_letter == 'X' else bit_b
    return (-1) ** (sum(bit_fn(idx) for idx in indices) % 2)


@lru_cache(maxsize=None)
def build_pi_full(N, dephase_letter='Z'):
    """Π in the 4^N Pauli-string basis: 4^N × 4^N matrix.

    Args:
        N: chain length.
        dephase_letter: which dissipator's palindrome operator. Default 'Z'.

    Cached by (N, dephase_letter) since Π depends only on these. Π is a
    unitary signed permutation: callers should treat the returned array
    as read-only.
    """
    d2 = 4 ** N
    Pi = np.zeros((d2, d2), dtype=complex)
    for k in range(d2):
        indices = _k_to_indices(k, N)
        new_indices = []
        sign = 1
        for idx in indices:
            (na, nb), phase = pi_action(idx, dephase_letter=dephase_letter)
            new_indices.append((na, nb))
            sign *= phase
        new_k = _indices_to_k(new_indices)
        Pi[new_k, k] = sign
    Pi.flags.writeable = False
    return Pi


# ----------------------------------------------------------------------
# Parity selection on bilinears (bit_a / bit_b parities)
# ----------------------------------------------------------------------

def respects_bit_a_parity(idx_pair):
    return (bit_a(idx_pair[0]) + bit_a(idx_pair[1])) % 2 == 0


def respects_bit_b_parity(idx_pair):
    return (bit_b(idx_pair[0]) + bit_b(idx_pair[1])) % 2 == 0


def is_both_parity_even(idx_pair):
    return respects_bit_a_parity(idx_pair) and respects_bit_b_parity(idx_pair)


# ----------------------------------------------------------------------
# F71: chain-mirror spatial symmetry (Section 17)
# ----------------------------------------------------------------------
# F71 is the chain-reflection symmetry of uniform-J Liouvillian:
# R: |b₀b₁…b_{N-1}⟩ → |b_{N-1}…b₁b₀⟩ commutes with H, D, hence L. Proved
# in docs/proofs/PROOF_C1_MIRROR_SYMMETRY.md.
#
# Bond-input parity: R induces a permutation J_b ↔ J_{N-2-b} on the (N-1)
# bonds. Symmetric/antisymmetric subspaces have sizes:
#   odd N (even bond count):  balanced k+k split.
#   even N (odd bond count):  unbalanced (k+1)+k split (one self-mirror bond).
#
# Empirical (EQ-024 2026-04-28): F71-eigenstate receivers are
# capacity-optimal at odd N, capacity-suboptimal at even N. See
# experiments/dynamics/J_BLIND_RECEIVER_CLASSES.md.

def zn_mirror_state(psi_or_rho, N):
    """Apply Z⊗N (= ⊗_l Z_l) globally to a state vector or density matrix.

    Z⊗N has the property: Z⊗N · σ_a · Z⊗N = (-1)^n_XY · σ_a for any Pauli
    string σ_a, where n_XY = #{l : a_l ∈ {X, Y}}. Equivalently it's the
    bit_a-parity sign in our convention.

    For an X-basis Néel-state |+−+−…⟩, Z⊗N gives |−+−+…⟩ — the AFM-mirror
    partner. Operators with even n_XY per term (XX, YY, ZZ, II, σ⁻σ⁺ pairs,
    Z-detuning δ_l Z_l) commute with Z⊗N. Single-site X or Y (transverse
    fields) anti-commute and thus break Z⊗N.

    Args:
        psi_or_rho: state vector (length 2^N) or density matrix (2^N × 2^N)
        N: number of qubits

    Returns:
        Z⊗N · ψ for state vectors; Z⊗N · ρ · Z⊗N for density matrices.
    """
    arr = np.asarray(psi_or_rho, dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    Zn = Z
    for _ in range(N - 1):
        Zn = np.kron(Zn, Z)
    if arr.ndim == 1:
        if arr.shape[0] != 2 ** N:
            raise ValueError(f"psi length {arr.shape[0]} != 2^N = {2**N}")
        return Zn @ arr
    if arr.ndim == 2:
        d = 2 ** N
        if arr.shape != (d, d):
            raise ValueError(f"rho shape {arr.shape} != ({d},{d})")
        return Zn @ arr @ Zn
    raise ValueError(f"psi_or_rho must be 1D or 2D; got ndim={arr.ndim}")


def chain_mirror_state(N):
    """Chain-mirror operator R on 2^N Hilbert space.

    R|b₀b₁…b_{N-1}⟩ = |b_{N-1}…b₁b₀⟩ (bit-reversal permutation).
    Real, symmetric, involutory (R² = I).
    """
    dim = 2 ** N
    R = np.zeros((dim, dim), dtype=complex)
    for i in range(dim):
        rev = 0
        x = i
        for _ in range(N):
            rev = (rev << 1) | (x & 1)
            x >>= 1
        R[rev, i] = 1.0
    return R


def f71_symmetric_projector(N):
    """P_sym = (I + R)/2 onto the F71-symmetric (+1) eigenspace."""
    return (np.eye(2 ** N, dtype=complex) + chain_mirror_state(N)) / 2.0


def f71_antisymmetric_projector(N):
    """P_anti = (I − R)/2 onto the F71-antisymmetric (−1) eigenspace."""
    return (np.eye(2 ** N, dtype=complex) - chain_mirror_state(N)) / 2.0


def f71_eigenstate_class(psi, tol=1e-6):
    """Classify state psi as F71-eigenstate.

    Returns +1, -1, or None (F71-mixed/breaking).
    F71-eigenstates of either sign trigger the bond-block decomposition
    of the J-Jacobian.
    """
    N = int(round(np.log2(len(psi))))
    if 2 ** N != len(psi):
        raise ValueError(f"psi length {len(psi)} is not a power of 2")
    R = chain_mirror_state(N)
    Rpsi = R @ psi
    norm_psi = np.linalg.norm(psi)
    if norm_psi < tol:
        raise ValueError("psi has zero norm")
    overlap = np.vdot(psi, Rpsi) / (norm_psi ** 2)
    if abs(overlap.imag) > tol:
        return None
    o_real = float(overlap.real)
    if abs(o_real - 1.0) < tol:
        return +1
    if abs(o_real + 1.0) < tol:
        return -1
    return None


def bond_mirror_basis(N):
    """Symmetric/antisymmetric basis vectors for the bond-input space.

    R̄: J_b → J_{N-2-b} acts on R^{N-1}. Returns (sym_basis, asym_basis)
    as orthonormal arrays.

    Dimensional structure (verified at N=3..8):
      odd N: balanced k+k split, n_sym = n_asym = (N-1)/2
      even N: unbalanced (k+1)+k split, self-mirror bond at (N-2)/2
    """
    n_bonds = N - 1
    sym, asym = [], []
    used = [False] * n_bonds
    for b in range(n_bonds):
        if used[b]:
            continue
        b_mirror = n_bonds - 1 - b
        if b == b_mirror:
            v = np.zeros(n_bonds)
            v[b] = 1.0
            sym.append(v)
            used[b] = True
        else:
            v_s = np.zeros(n_bonds); v_s[b] = 1 / np.sqrt(2); v_s[b_mirror] = 1 / np.sqrt(2)
            v_a = np.zeros(n_bonds); v_a[b] = 1 / np.sqrt(2); v_a[b_mirror] = -1 / np.sqrt(2)
            sym.append(v_s)
            asym.append(v_a)
            used[b] = True
            used[b_mirror] = True
    return np.array(sym), np.array(asym)


def receiver_engineering_signature(psi):
    """F71-based receiver-engineering favorability forecast.

    Returns dict with N, f71_eigenvalue (+1/-1/None), bond_block_dims,
    bond_block_balanced, prediction (str). Combines f71_eigenstate_class
    with bond_mirror_basis.

    Tier 2: verified at N=5 (balanced, F71-eigenstate optimal) and N=6
    (unbalanced, F71-breaking wins). See J_BLIND_RECEIVER_CLASSES.md.
    """
    N = int(round(np.log2(len(psi))))
    eig = f71_eigenstate_class(psi)
    sym, asym = bond_mirror_basis(N)
    n_sym, n_asym = len(sym), len(asym)
    balanced = (n_sym == n_asym)

    if eig is None:
        prediction = 'no-prediction (F71-mixed state — no block structure)'
    elif balanced:
        prediction = 'capacity-optimal (balanced split, F71-eigenstate)'
    else:
        prediction = 'capacity-suboptimal (unbalanced split, F71-eigenstate)'

    return {
        'N': N,
        'f71_eigenvalue': eig,
        'bond_block_dims': (n_sym, n_asym),
        'bond_block_balanced': balanced,
        'prediction': prediction,
    }


# ----------------------------------------------------------------------
# Chiral (K-sublattice) panel
# ----------------------------------------------------------------------
# K_full = ⊗_{odd i} Z_i. K anti-commutes with H_xy = (X_a X_{a+1} +
# Y_a Y_{a+1})/2: K H K = -H. Z-dephasing commutes with K trivially.
# When K anti-commutes with H, conjugation by K reverses the Hamiltonian part
# of L and keeps the dissipator, so it is not a symmetry of L by itself;
# composed with the transpose, U rho = K rho^T K, it is one for real H
# (docs/proofs/PROOF_K_PARTNERSHIP.md Lemma 4 in the single-excitation sector,
# there with the complex conjugation, line for line the same on the full space).

def chiral_K_full(N):
    """K_full = ⊗_{odd i} Z_i — chain chiral / sublattice operator."""
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    out = np.array([[1.0]], dtype=complex)
    for i in range(N):
        out = np.kron(out, Z if (i % 2 == 1) else I2)
    return out


def k_classify_pauli(N, K_full=None):
    """For each Pauli string α, return its K-eigenvalue (+1, -1, or 0=mixed)."""
    if K_full is None:
        K_full = chiral_K_full(N)
    out = {}
    for alpha in range(4 ** N):
        idx_tuple = _k_to_indices(alpha, N)
        P = np.array([[1.0]], dtype=complex)
        for idx in idx_tuple:
            P = np.kron(P, _PAULI_MATRICES[idx])
        KPK = K_full @ P @ K_full
        if np.allclose(KPK, P, atol=1e-10):
            out[alpha] = +1
        elif np.allclose(KPK, -P, atol=1e-10):
            out[alpha] = -1
        else:
            out[alpha] = 0
    return out


def k_classify_hamiltonian(H, N, K_full=None):
    """Classify H as 'K-even', 'K-odd', or 'K-mixed'."""
    if K_full is None:
        K_full = chiral_K_full(N)
    KHK = K_full @ H @ K_full
    if np.allclose(KHK, H, atol=1e-10):
        return 'K-even'
    if np.allclose(KHK, -H, atol=1e-10):
        return 'K-odd'
    return 'K-mixed'


def chiral_panel(H, rho_0, N, K_full=None):
    """Chiral structure panel: K-symmetry status of L + ρ_0's K-decomposition.

    Returns dict with K_status, K_symmetric_L, rho_decomposition (w_plus,
    w_minus, rho_plus, rho_minus), rho_is_K_eigenstate, pauli_classification
    (n_K_even, n_K_odd), static_zero_at_t0, chiral_protected_dynamic.

    Dynamical K-protection requires: conjugation by K is a symmetry of L AND
    ρ_0 is a K-eigenstate. Under Z dephasing the conjugation keeps the
    dissipator and sends −i[H, ·] to −i[KHK, ·], so it is a symmetry exactly
    when H is K-even; for K-odd H it reverses the Hamiltonian part, and the
    symmetry there, for real H, is the conjugation composed with the
    transpose (docs/proofs/PROOF_K_PARTNERSHIP.md Lemma 4), which this panel
    does not use. Then ρ(t) keeps the K-parity of ρ_0, and the Paulis of the
    other parity keep expectation zero; a state is never K-odd (the identity
    is K-even), so for a K-even ρ_0 these are the K-odd Paulis.
    """
    if K_full is None:
        K_full = chiral_K_full(N)

    K_status = k_classify_hamiltonian(H, N, K_full=K_full)
    K_symmetric_L = K_status == 'K-even'

    rho_KKt = K_full @ rho_0 @ K_full
    rho_plus = (rho_0 + rho_KKt) / 2
    rho_minus = (rho_0 - rho_KKt) / 2
    w_plus = float(np.real(np.trace(rho_plus @ rho_plus)))
    w_minus = float(np.real(np.trace(rho_minus @ rho_minus)))
    rho_is_K_eigenstate = (w_plus < 1e-12) or (w_minus < 1e-12)

    k_class = k_classify_pauli(N, K_full=K_full)
    n_even = sum(1 for v in k_class.values() if v == +1)
    n_odd = sum(1 for v in k_class.values() if v == -1)

    static_zero = []
    for alpha in range(1, 4 ** N):
        P_alpha_idx = _k_to_indices(alpha, N)
        P_alpha = np.array([[1.0]], dtype=complex)
        for idx in P_alpha_idx:
            P_alpha = np.kron(P_alpha, _PAULI_MATRICES[idx])
        if k_class[alpha] == +1:
            exp_val = float(np.real(np.trace(P_alpha @ rho_plus)))
        elif k_class[alpha] == -1:
            exp_val = float(np.real(np.trace(P_alpha @ rho_minus)))
        else:
            exp_val = 1.0
        if abs(exp_val) < 1e-10:
            static_zero.append(alpha)

    chiral_protected_dynamic = []
    if K_symmetric_L and rho_is_K_eigenstate:
        for alpha in range(1, 4 ** N):
            if (k_class[alpha] == -1 and w_minus < 1e-12) or \
               (k_class[alpha] == +1 and w_plus < 1e-12):
                chiral_protected_dynamic.append(alpha)

    static_zero_labels = [
        ''.join(PAULI_LABELS[idx] for idx in _k_to_indices(a, N))
        for a in static_zero
    ]
    chiral_dynamic_labels = [
        ''.join(PAULI_LABELS[idx] for idx in _k_to_indices(a, N))
        for a in chiral_protected_dynamic
    ]

    return {
        'K_status': K_status,
        'K_symmetric_L': K_symmetric_L,
        'rho_decomposition': {
            'w_plus': w_plus, 'w_minus': w_minus,
            'rho_plus': rho_plus, 'rho_minus': rho_minus,
        },
        'rho_is_K_eigenstate': rho_is_K_eigenstate,
        'pauli_classification': {'n_K_even': n_even, 'n_K_odd': n_odd},
        'static_zero_at_t0': static_zero_labels,
        'chiral_protected_dynamic': chiral_dynamic_labels,
    }


# ----------------------------------------------------------------------
# Y-parity panel: Z₂ grading on Pauli-Y count
# ----------------------------------------------------------------------

def _y_parity_classify_paulis(N):
    """Return Y-parity (0 or 1) for each Pauli index α = 0..4^N-1."""
    out = np.zeros(4 ** N, dtype=int)
    for alpha in range(4 ** N):
        idx_tuple = _k_to_indices(alpha, N)
        n_y = sum(1 for idx in idx_tuple if idx == (1, 1))
        out[alpha] = n_y % 2
    return out


def y_parity_panel(H, gamma_l, rho_0, N, gamma_t1_l=None):
    """Y-parity panel: tests whether L preserves Y-parity, reports protected Y-odd Paulis.

    Returns dict with L_preserves_Y_parity, L_offdiag_weight,
    rho_0_Y_decomposition, pauli_classification, Y_odd_observables,
    Y_parity_protected.

    Y-parity-protected observables stay 0 forever iff L preserves Y-parity
    AND ρ_0 has no Y-odd content (or vice versa).
    """
    from .lindblad import lindbladian_z_dephasing, lindbladian_z_plus_t1
    if gamma_t1_l is None:
        gamma_t1_l = [0.0] * N

    if any(g != 0 for g in gamma_t1_l):
        L = lindbladian_z_plus_t1(H, gamma_l, gamma_t1_l)
    else:
        L = lindbladian_z_dephasing(H, gamma_l)

    M_basis = _vec_to_pauli_basis_transform(N)
    L_pauli = (M_basis.conj().T @ L @ M_basis) / (2 ** N)

    y_parity = _y_parity_classify_paulis(N)
    even_idx = np.where(y_parity == 0)[0]
    odd_idx = np.where(y_parity == 1)[0]
    n_even = len(even_idx)
    n_odd = len(odd_idx)

    L_oe = L_pauli[np.ix_(odd_idx, even_idx)]
    L_eo = L_pauli[np.ix_(even_idx, odd_idx)]
    offdiag_norm = float(np.linalg.norm(L_oe)) + float(np.linalg.norm(L_eo))
    diag_norm = float(np.linalg.norm(L_pauli[np.ix_(even_idx, even_idx)])) \
                 + float(np.linalg.norm(L_pauli[np.ix_(odd_idx, odd_idx)]))
    relative_offdiag = offdiag_norm / (diag_norm + 1e-15)
    L_preserves_Y_parity = (relative_offdiag < 1e-10)

    rho_pauli_vec = pauli_basis_vector(rho_0, N)
    rho_even_pauli = rho_pauli_vec.copy()
    rho_even_pauli[odd_idx] = 0
    rho_odd_pauli = rho_pauli_vec.copy()
    rho_odd_pauli[even_idx] = 0
    w_even = float(np.linalg.norm(rho_even_pauli))
    w_odd = float(np.linalg.norm(rho_odd_pauli))

    y_odd_labels = [
        ''.join(PAULI_LABELS[idx] for idx in _k_to_indices(int(a), N))
        for a in odd_idx
    ]

    Y_parity_protected = []
    if L_preserves_Y_parity and w_odd < 1e-10:
        Y_parity_protected = list(y_odd_labels)
    elif L_preserves_Y_parity and w_even < 1e-10:
        even_labels = [
            ''.join(PAULI_LABELS[idx] for idx in _k_to_indices(int(a), N))
            for a in even_idx if a != 0
        ]
        Y_parity_protected = even_labels

    return {
        'L_preserves_Y_parity': L_preserves_Y_parity,
        'L_offdiag_weight': offdiag_norm,
        'L_relative_offdiag': relative_offdiag,
        'rho_0_Y_decomposition': {'w_even': w_even, 'w_odd': w_odd},
        'pauli_classification': {'n_Y_even': int(n_even), 'n_Y_odd': int(n_odd)},
        'Y_odd_observables': y_odd_labels,
        'Y_parity_protected': Y_parity_protected,
    }


# ----------------------------------------------------------------------
# F85 syntactic Π²-class helpers (moved from core.py 2026-04-30)
# ----------------------------------------------------------------------

def _pauli_pair_is_truly(a, b):
    """Syntactic per-term truly check for a single Pauli-pair bilinear.

    A bond bilinear (a, b) preserves the Π-palindrome (M = 0) iff
    a == b (any of II, XX, YY, ZZ) or {a, b} ⊆ {I, X}. Verified
    against classify_pauli_pair for all 16 single-term pairs.

    Equivalent to `_pauli_tuple_is_truly((a, b))` and kept for
    backward compatibility.
    """
    return _pauli_tuple_is_truly((a, b))


def _pauli_tuple_is_truly(letters):
    """F85 syntactic per-term truly check for a k-body Pauli tuple.

    A k-body Pauli term (P_1, ..., P_k) on a chain preserves the
    Π-palindrome (M = 0 for that term alone) iff:

        bit_b sum is even (Π²-even)  AND  #Z is even

    where bit_b sum = #Y + #Z and #Z is the count of Z letters.
    Equivalently: both #Y and #Z are even (since both parities being
    even gives both sums even).

    Special case (2-body): the rule reduces to "a == b OR {a, b} ⊆ {I, X}",
    matching `_pauli_pair_is_truly`:
      - XX, YY, ZZ: #Y, #Z each even (0 or 2). Truly ✓
      - IX, XI: #Y = #Z = 0 even. Truly ✓
      - YZ, ZY: #Y = #Z = 1 odd. Non-truly ✓
      - XY, YX, XZ, ZX: bit_b sum = 1 odd. Π²-odd ✓

    Verified bit-exact against numerical `palindrome_residual` at
    k = 2, 3, 4 (all 9 + 27 + 81 letter combinations over {X, Y, Z};
    plus single-body cases over {I, X, Y, Z}).

    Args:
        letters: tuple/list of k Pauli letters from {'I', 'X', 'Y', 'Z'}.

    Returns:
        True if the term is truly (M=0 for this term alone), False otherwise.
    """
    n_y = sum(1 for L in letters if L == 'Y')
    n_z = sum(1 for L in letters if L == 'Z')
    return (n_y % 2 == 0) and (n_z % 2 == 0)


def _pauli_tuple_pi2_class(letters):
    """F85 Π²-class of a k-body Pauli term: 'truly', 'pi2_odd', or 'pi2_even_nontruly'.

    Determines the F85 Frobenius factor c(k) for the term:
        truly:               factor = 0     (M = 0 by Master Lemma)
        Π²-odd non-truly:    factor = 4·2^N (single-term)
        Π²-even non-truly:   factor = 8·2^N (single-term)

    Args:
        letters: tuple/list of k Pauli letters from {'I', 'X', 'Y', 'Z'}.

    Returns:
        One of 'truly', 'pi2_odd', 'pi2_even_nontruly'.
    """
    if _pauli_tuple_is_truly(letters):
        return 'truly'
    n_y = sum(1 for L in letters if L == 'Y')
    n_z = sum(1 for L in letters if L == 'Z')
    bit_b_parity = (n_y + n_z) % 2
    return 'pi2_odd' if bit_b_parity == 1 else 'pi2_even_nontruly'


# Klein-Vierergruppe Z₂×Z₂ index: (bit_a, bit_b) parity of a Pauli term.
#
# Per-letter (bit_a, bit_b):
#     I: (0, 0)   X: (1, 0)   Y: (1, 1)   Z: (0, 1)
#
# The Klein-Vierergruppe is the structural alphabet of the framework:
# four slots labeled by (bit_a, bit_b) ∈ {(0,0), (0,1), (1,0), (1,1)}.
# Klein-product (vector sum mod 2) corresponds to operator-product structure.
#
# Klein-homogeneity does NOT imply soft-or-truly. It holds for the 6
# identity-free two-letter pairs (0/6 hard), but 5 of the 15 Klein-homogeneous
# pairs carrying an identity are hard (IZ+ZI at N=3 and N=4), and at k=3 the
# 294-pair Z₂³-homogeneous sweep has 50 hard in one Klein cell. Among Klein-HOMOGENEOUS pairs, sitting in the
# dephase letter's own cell is necessary for hardness but not sufficient (XY+YX
# sits in Z's cell and is soft); without homogeneity not even necessary (10 hard
# two-letter pairs at N=3 have neither term in Z's cell).

_LETTER_KLEIN_BITS = {'I': (0, 0), 'X': (1, 0), 'Y': (1, 1), 'Z': (0, 1)}


def klein_index(letters):
    """Klein-Vierergruppe (Z₂ × Z₂) index of a Pauli term as (bit_a, bit_b).

    The Klein index is the parity-sum of per-letter (bit_a, bit_b)
    contributions. Two Pauli terms with the same Klein index are in
    the same Klein-class; their pair is "homogeneous" in the sense
    relevant to the F87 trichotomy.

    Single-letter Klein indices:
        I → (0, 0),  X → (1, 0),  Y → (1, 1),  Z → (0, 1)

    Examples (bilinears):
        XX, YY, ZZ: (0, 0)  — Mother / truly
        XY, YX:    (0, 1)  — Father subtype a (Y-Father)
        YZ, ZY:    (1, 0)  — Child
        XZ, ZX:    (1, 1)  — Father subtype b (Z-Father)

    Args:
        letters: tuple/list of k Pauli letters from {'I', 'X', 'Y', 'Z'}.

    Returns:
        (bit_a_parity, bit_b_parity) ∈ {(0,0), (0,1), (1,0), (1,1)}.
    """
    a = sum(_LETTER_KLEIN_BITS[L][0] for L in letters) % 2
    b = sum(_LETTER_KLEIN_BITS[L][1] for L in letters) % 2
    return (a, b)


KLEIN_LABELS = {
    (0, 0): 'M',     # Mother (truly substrate)
    (0, 1): 'F_a',   # Father subtype a (Y-Father, bit_a-preserving Π²-odd)
    (1, 0): 'C',     # Child (Π²-even non-truly)
    (1, 1): 'F_b',   # Father subtype b (Z-Father, bit_a-breaking Π²-odd)
}


# ----------------------------------------------------------------------
# K-partnership (HANDSHAKE_ALGEBRA.md)
# ----------------------------------------------------------------------
# The bipartite sublattice gauge K = diag((-1)^ℓ) swaps bonding modes:
# K · ψ_k = ψ_{N+1-k}. Under bipartite NN-hopping with real H, the partner
# bonding modes give identical mirror-pair |·|²-observables (populations,
# coherence moduli, MI, log-purity).

def k_partner(N, k):
    """K-partner index for the F65 bonding-mode k.

    Under the bipartite sublattice gauge K = diag((-1)^ℓ), the bonding mode
    ψ_k maps to ψ_{N+1-k}: K · ψ_k(ℓ) = (-1)^ℓ ψ_k(ℓ) = ψ_{N+1-k}(ℓ).

    For odd N the middle index k = (N+1)/2 is its own partner (self-K).
    For even N every k has a distinct partner.

    Args:
        N: chain length.
        k: bonding-mode index, 1 ≤ k ≤ N.

    Returns:
        Partner index N+1-k.
    """
    if not 1 <= k <= N:
        raise ValueError(f"k={k} outside [1, N={N}]")
    return N + 1 - k


# ----------------------------------------------------------------------
# F1 pairing distance (the canonical numerical palindrome check)
# ----------------------------------------------------------------------
# The C# side owns this check: F1SpectrumStatistics.MaxF1PairingDistance in
# compute/RCPsiSquared.Core/F1/, which its own summary calls "the canonical F1
# check", which backs MultisetAssert.NearestNeighbourEqual, and which surfaces
# as the live witness BlockSpectrumWitness.PalindromePairingDistance with
# committed reference values in simulations/results/f1_n8_n9_metrics/.
#
# It lives here because the Python side had grown three hand-copies of the same
# port while converting the defective greedy palindrome scorers inventoried in
# experiments/dynamics/CONCENTRATOR_MAPPING.md, which is precisely the cockpit signal
# that a primitive was missing.

def max_f1_pairing_distance(spectrum, sigma):
    """Distance between a spectrum and its F1 mirror image.

    F1: the Liouvillian eigenvalue multiset is closed under λ ↦ −2σ − λ, with
    σ the dephasing centre (the sum of the per-site γ). This returns the max
    greedy nearest-neighbour distance, WITH REMOVAL, between the spectrum and
    its reflection {−2σ − λ}, on the FULL COMPLEX spectrum.

    Removal is what makes it multiplicity-aware against an ASYMMETRIC error:
    each mirror point is consumed once, so a duplicated or dropped eigenvalue
    leaves an unmatched point and surfaces as a large distance, which a set
    distance or a Hausdorff distance would miss.

    ONE BLIND SPOT, because the spectrum is compared against ITS OWN
    reflection rather than against an independent one: a corruption that
    RESPECTS the reflection is invisible. Dropping one mirror pair while
    duplicating another leaves the result bit-identical. That is the shape a
    BLOCK solver would produce, since it builds symmetry-respecting spectra by
    construction, so this number does not certify a block spectrum against a
    dense one. (Nothing here measures a block solver; the point is what the
    metric cannot see, not what any solver did.)

    A near-degeneracy is NOT a second blind spot, though it reads like one.
    Duplicating onto an EXACTLY equal neighbour leaves the multiset unchanged,
    so there is no corruption to miss; at a separation of 1e-15 the result does
    move. The C# summary says the same and is right.

    It is also greedy, hence order-dependent: permuting only the array order of
    the eigenvalues, identical spectrum, moves the result. So one spectrum does
    not have a value here, it has an ORBIT of values, and permutation never
    rises above the matcher's best available pairing: the orbit has a CEILING.
    Measured on an N=5 chain over 200 permutations at each of three seeds, the
    IBM sacrifice and uniform profiles return their identity-order value and
    never exceed it (both printed values ARE their ceiling), while the γ = 0
    profile is beaten by roughly three quarters of orderings, its ceiling
    83.5 against an identity-order 67.5.

    What follows is NOT that between-profile differences are noise. Applying
    the same permutation to all three spectra, the order-dependence is almost
    entirely common mode and cancels in the difference (IBM over uniform in 187
    of 200 paired draws, about 31 standard errors). Two profiles differ
    systematically; what differs is the conditioning of the eigenproblem, not
    palindromicity. Do not rank two systems by this number because the numbers
    are not the same kind of quantity, one being a ceiling and another a
    mid-orbit draw, not because the difference is small.

    Producer for these figures: `python simulations/ibm_cavity_analysis.py
    --sweeps`, which emits the orbit statistics into its results file.

    Args:
        spectrum: eigenvalues, any array-like of complex.
        sigma: the dephasing centre, sum of the per-site γ.

    Returns:
        The distance in absolute units. Divide by eps * spectral radius, or
        call f1_distance_in_eps, to compare against the eigensolver's floor.

    Raises:
        ValueError: if the spectrum holds a non-finite value. This is not
            defensive tidiness: np.argmin selects a NaN index and `nan > worst`
            is False, so without the guard a broken spectrum silently returns a
            small number instead of a large one. The C# throws in the same
            situation: see the "no candidate" throw inside
            F1SpectrumStatistics.NearestNeighbourDistances. (Named by phrase, not
            by line: an insertion above it moved that line once already.)
    """
    spectrum = np.asarray(spectrum)
    if not np.all(np.isfinite(spectrum)):
        raise ValueError(
            "spectrum contains non-finite values; the F1 distance is undefined "
            "and would otherwise be silently understated")
    reflected = -2.0 * sigma - spectrum
    taken = np.zeros(len(spectrum), dtype=bool)
    worst = 0.0
    for x in spectrum:
        d = np.abs(x - reflected)
        d[taken] = np.inf
        j = int(np.argmin(d))
        taken[j] = True
        if d[j] > worst:
            worst = d[j]
    return float(worst)


def f1_distance_in_eps(evals, sigma):
    """F1 pairing distance in units of eps * spectral radius.

    An eigensolver on a non-normal matrix has no exact route to the spectrum,
    so the honest way to publish this distance is against its backward-error
    model rather than against a threshold: the returned value is dimensionless,
    and "at the solver's floor" is an N-DEPENDENT band, not a universal one
    (measured on an IBM γ profile over two decades of J: 2.1 to 4.0 at N=2,
    69.0 to 72.4 at N=5). Grade a reading against its own N.

    Two cases where the unit's justification does not apply, both worth
    checking before quoting the number:

    * At σ = 0 with a real symmetric H the Liouvillian is exactly
      anti-Hermitian, hence NORMAL, so the non-normal argument for the unit
      lapses; and the reflection degenerates to λ ↦ −λ, which holds for any
      Hamiltonian by the index swap and carries no information about dephasing.
    * A zero spectral radius means every eigenvalue is 0, so the reflection is
      the constant −2σ and the F1 distance is 2|σ|, which is a MAXIMAL
      violation, not a clean one. There is no eps * rho to divide by, so the
      raw distance is returned and the caller must not print it as eps * rho.
      Unreachable for a Lindbladian with σ > 0, whose spectrum is not the zero
      matrix; reachable if the primitive is reused on synthetic input.

    Args:
        evals: eigenvalues, any array-like of complex.
        sigma: the dephasing centre, sum of the per-site γ.

    Returns:
        (distance_in_eps_rho, spectral_radius), except when the radius is 0,
        where the first element is the RAW distance 2|sigma| (see above).
    """
    evals = np.asarray(evals)
    radius = float(np.max(np.abs(evals))) if len(evals) else 0.0
    scale = np.finfo(float).eps * radius
    dist = max_f1_pairing_distance(evals, sigma)
    if scale == 0.0:
        # Not "the distance is zero too": with every eigenvalue at 0 the
        # reflection sits at -2*sigma and the distance is 2|sigma|. Returning
        # 0.0 here would report a perfect score for a maximal violation, in a
        # function whose sibling guard exists precisely so it cannot fail quiet.
        return dist, radius
    return dist / scale, radius
