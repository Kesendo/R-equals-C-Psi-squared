#!/usr/bin/env python3
"""F50 sub-max sign-rep antisymmetric Pauli orbit verifier.

Canonical statement: docs/proofs/PROOF_WEIGHT1_DEGENERACY.md
"The split by total spin", words of different letters.

Checks that for each distinct-letter weight-w multiset on three and four sites,
the totally antisymmetric Pauli tensor over the orbit is supported entirely in the
corresponding sub-max block (K_3 S=1/2, K_4 S=0).
"""
from __future__ import annotations

import sys
import numpy as np
from itertools import product, permutations
from math import comb

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

PAULI = {
    "I": np.eye(2, dtype=complex),
    "X": np.array([[0, 1], [1, 0]], dtype=complex),
    "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
    "Z": np.array([[1, 0], [0, -1]], dtype=complex),
}


def pauli_string_op(N, letters):
    op = np.array([[1]], complex)
    for L in letters:
        op = np.kron(op, PAULI[L])
    return op


def weight(letters):
    return sum(1 for c in letters if c in "XY")


def perm_sign(perm):
    n = len(perm)
    sign = 1
    for i in range(n):
        for j in range(i + 1, n):
            if perm[i] > perm[j]:
                sign = -sign
    return sign


def antisym_pauli_op(N, letter_multiset):
    """Σ_π sign(π) · σ_π(1)...σ_π(N) over all distinct site permutations."""
    d = 2 ** N
    op = np.zeros((d, d), complex)
    seen = set()
    for perm in permutations(range(N)):
        letters = [""] * N
        for k in range(N):
            letters[perm[k]] = letter_multiset[k]
        L_str = "".join(letters)
        if L_str in seen:
            continue
        seen.add(L_str)
        sign = perm_sign(perm)
        op += sign * pauli_string_op(N, letters)
    return op


def distinct_multisets(N, w):
    """Count weight-w Pauli multisets on N sites with all distinct letters."""
    if w > 2 or (N - w) > 2:
        return 0
    return comb(2, w) * comb(2, N - w)


def heisenberg_KN(N):
    H = np.zeros((2 ** N, 2 ** N), complex)
    for i in range(N):
        for j in range(i + 1, N):
            for L in "XYZ":
                ops = ["I"] * N
                ops[i] = L
                ops[j] = L
                H += 0.25 * pauli_string_op(N, ops)
    return H


def spin_projectors(H, N, tol=1e-7):
    eigs, V = np.linalg.eigh(H)
    rounded = np.round(eigs, 7)
    unique = sorted(set(rounded))
    projs = {}
    for lam in unique:
        idx = [i for i, e in enumerate(rounded) if abs(e - lam) < tol]
        P = np.zeros((2 ** N, 2 ** N), complex)
        for i in idx:
            P += np.outer(V[:, i], V[:, i].conj())
        projs[lam] = (P, len(idx))
    return projs


def all_distinct_letter_multisets(N, w):
    """Enumerate distinct-letter multisets of weight w."""
    from itertools import combinations
    multisets = []
    actives_pool = ["X", "Y"]
    passives_pool = ["Z", "I"]
    for active_choice in combinations(actives_pool, w):
        for passive_choice in combinations(passives_pool, N - w):
            multiset = list(active_choice) + list(passive_choice)
            if len(set(multiset)) == N:  # all distinct
                multisets.append(multiset)
    return multisets


def main():
    print("=" * 78)
    print("F50 sub-max antisymmetric Pauli orbit verification")
    print("=" * 78)
    print()

    print("(1) Distinct-letter multiset count by (N, w):")
    print(f"  {'N':>3} {'w=0':>4} {'w=1':>4} {'w=2':>4} {'w=3':>4} {'w=4':>4} {'w=5':>4} {'w=6':>4}")
    print("  " + "-" * 40)
    for N in range(2, 8):
        row = [distinct_multisets(N, w) for w in range(7)]
        print(f"  {N:>3} {row[0]:>4} {row[1]:>4} {row[2]:>4} {row[3]:>4} {row[4]:>4} {row[5]:>4} {row[6]:>4}")
    print()

    print("(2) Antisym ops verification (each antisym op IS supported in sub-max block):")
    print()

    test_cases = [
        (3, 1, "S=1/2"),  # K_3 S=1/2 at w=1
        (3, 2, "S=1/2"),  # K_3 S=1/2 at w=2
        (4, 2, "S=0"),    # K_4 S=0 at w=2
    ]

    for N, w, label in test_cases:
        H = heisenberg_KN(N)
        projs = spin_projectors(H, N)
        # Find the sub-max projector
        sorted_eigs = sorted(projs.keys())
        # S=1/2 at K_3 is the LOWER eigenvalue; S=0 at K_4 is LOWEST
        if N == 3 and label == "S=1/2":
            P_sub = projs[sorted_eigs[0]][0]
        elif N == 4 and label == "S=0":
            P_sub = projs[sorted_eigs[0]][0]
        else:
            P_sub = projs[sorted_eigs[0]][0]
        multisets = all_distinct_letter_multisets(N, w)
        print(f"  K_{N} {label} at w={w}: distinct multisets = {len(multisets)}")
        for ms in multisets:
            A = antisym_pauli_op(N, ms)
            leak = np.linalg.norm(A - P_sub @ A @ P_sub)
            print(f"    antisym({''.join(ms)}): ||A − P·A·P|| = {leak:.2e} {'✓' if leak < 1e-10 else '✗'}")
            assert np.linalg.norm(A) > 1 and leak < 1e-10, (N, w, ms, leak)
    print()

    print("(3) What the other lower blocks hold, of K_4 at S=1 and of K_5 and K_6, is of other types:")
    print("    f50_spin_isotypic_decomposition.py counts it.")


if __name__ == "__main__":
    main()
