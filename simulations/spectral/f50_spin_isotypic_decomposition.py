#!/usr/bin/env python3
"""F50 spin-isotypic decomposition of the per-weight ker for K_N.

Canonical statement: docs/proofs/PROOF_WEIGHT1_DEGENERACY.md, "The split by total spin".

Computes the per-spin × per-weight pure-weight ker dimension for K_N (N=3..6),
splitting into single-block (operators supported in one spin sector) and
multi-block (block-diagonal across multiple spin sectors) contributions. The
max-spin block holds (2, 4, ..., 4, 2) on every connected graph with equal bonds.
The run stops where a count differs from that section; N = 6 takes most of the time.
"""
from __future__ import annotations

import sys
import numpy as np
from itertools import product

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


def heisenberg_KN(N, J=1.0):
    H = np.zeros((2 ** N, 2 ** N), complex)
    for i in range(N):
        for j in range(i + 1, N):
            for L in "XYZ":
                ops = ["I"] * N
                ops[i] = L
                ops[j] = L
                H += (J / 4) * pauli_string_op(N, ops)
    return H


def weight(letters):
    return sum(1 for c in letters if c in "XY")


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


def single_block_per_weight(N, target_w, P_S, tol=1e-7):
    d = 2 ** N
    all_letters = list(product("IXYZ", repeat=N))
    weight_ops = [pauli_string_op(N, L) for L in all_letters if weight(L) == target_w]
    M = np.column_stack([op.flatten("F") for op in weight_ops])
    n_w = M.shape[1]
    T = np.zeros((d * d, n_w), complex)
    for k in range(n_w):
        A = M[:, k].reshape(d, d, order="F")
        T[:, k] = (A - P_S @ A @ P_S).flatten("F")
    return n_w - np.linalg.matrix_rank(T, tol=tol)


def total_block_diagonal_per_weight(N, target_w, projs, tol=1e-7):
    """Dim of weight-w Pauli combinations A with P_lam A P_lam' = 0 for lam != lam'."""
    d = 2 ** N
    all_letters = list(product("IXYZ", repeat=N))
    weight_ops = [pauli_string_op(N, L) for L in all_letters if weight(L) == target_w]
    M = np.column_stack([op.flatten("F") for op in weight_ops])
    n_w = M.shape[1]
    constraints = []
    items = list(projs.items())
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            P_i, _ = items[i][1]
            P_j, _ = items[j][1]
            T1 = np.zeros((d * d, n_w), complex)
            T2 = np.zeros((d * d, n_w), complex)
            for k in range(n_w):
                A = M[:, k].reshape(d, d, order="F")
                T1[:, k] = (P_i @ A @ P_j).flatten("F")
                T2[:, k] = (P_j @ A @ P_i).flatten("F")
            constraints.append(T1)
            constraints.append(T2)
    if not constraints:
        return n_w
    big_T = np.vstack(constraints)
    return n_w - np.linalg.matrix_rank(big_T, tol=tol)


# inside each level of K_N, from the lowest total spin to the highest, w = 0 .. N
INSIDE = {3: [(0, 2, 2, 0), (2, 4, 4, 2)],
          4: [(0, 0, 1, 0, 0), (0, 0, 26, 0, 0), (2, 4, 4, 4, 2)],
          5: [(0, 0, 8, 8, 0, 0), (0, 0, 22, 22, 0, 0), (2, 4, 4, 4, 4, 2)],
          6: [(0, 0, 0, 0, 0, 0, 0), (0, 0, 30, 124, 30, 0, 0), (0, 0, 38, 0, 38, 0, 0), (2, 4, 4, 4, 4, 4, 2)]}

# across several levels, w = 2 .. N - 2
ACROSS = {3: (), 4: (5,), 5: (20, 20), 6: (61, 12, 61)}


def main():
    print("=" * 78)
    print("F50 spin-isotypic decomposition for K_N (single + multi-block)")
    print("=" * 78)
    print()

    for N in [3, 4, 5, 6]:
        H = heisenberg_KN(N)
        projs = spin_projectors(H, N)
        spin_list = [(round(lam, 4), dim) for lam, (_, dim) in projs.items()]
        print(f"--- K_{N} (N={N}, eigenspaces {spin_list}) ---")
        header = f"  {'lam':>6} {'dim':>4} " + " ".join(f"{'w=' + str(w):>5}" for w in range(N + 1)) + f" {'sum':>6}"
        print(header)
        print("  " + "-" * (len(header) - 2))
        sb_per_w = {w: 0 for w in range(N + 1)}
        for expected, (lam, (P, dim)) in zip(INSIDE[N], projs.items()):
            rows = [single_block_per_weight(N, w, P) for w in range(N + 1)]
            assert tuple(rows) == expected, (N, lam, rows)
            for w, r in enumerate(rows):
                sb_per_w[w] += r
            cols = " ".join(f"{r:>5}" for r in rows)
            print(f"  {lam:>+6.2f} {dim:>4} {cols} {sum(rows):>6}")
        # Total block-diagonal (single + multi)
        totals = [total_block_diagonal_per_weight(N, w, projs) for w in range(N + 1)]
        totals_cols = " ".join(f"{t:>5}" for t in totals)
        print(f"  {'total':>6} {'-':>4} {totals_cols} {sum(totals):>6}")
        mb = [totals[w] - sb_per_w[w] for w in range(N + 1)]
        mb_cols = " ".join(f"{m:>5}" for m in mb)
        print(f"  {'multi':>6} {'-':>4} {mb_cols} {sum(mb):>6}")
        assert tuple(mb[2:N - 1]) == ACROSS[N], (N, mb)
        print()


if __name__ == "__main__":
    main()
