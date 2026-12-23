#!/usr/bin/env python3
"""F50 K_3 N=3 anomaly: the S_3 representation of its two extra operators, and a
class-sum-scalar conjecture that fails.

Eight weight-1 operators commute with H on K_3: the 2N = 6 SWAP-invariant ones and
two more, the antisymmetrised words of X, Z, I and of Y, Z, I. Each of the two turns
its sign under every SWAP, so they are two copies of the sign representation of
S_3 = Aut(K_3); report() counts them, exactly.

  CONJECTURE (fails): For graph G with bond set forming a single conjugacy class of
  Aut(G), the dimension excess `dim(ker[H_G, ·]|_{weight-1}) − 2N` equals
  Σ_{ρ ≠ trivial} [mult(ρ, weight-1-as-Aut(G)-module)] × dim(ρ) where the sum
  is over irreps ρ for which the bond-class-sum acts as scalar 0 under
  Schur's lemma (i.e., χ_ρ(t) = 0 on the transposition class).

For K_3 N=3 the rule picks the standard rep (dim 2, χ on transposition = 0), which
the weight-1 words hold 8 times: predicted 8×2 = 16. There are 2 extras, they carry
the sign representation, and the standard one does not occur in the kernel at all.

For K_4 N=4 it picks the (2,2) irrep (dim 2, χ on transposition = 0), held 4 times:
predicted 4×2 = 8. There are no extras.

Where the zero scalar does count is on the states, not on the operators. With S the
sum of the SWAPs, an operator A that turns its sign under each of them has
[S, A] = 2·S·A, so it commutes with H exactly when S is zero on every state A makes.
S is zero on the two spin-1/2 doublets of three qubits, the states' irrep (2,1), and
on the two singlets of four, (2,2). Such an A needs letters that are all different:
on four sites that is X, Y, Z, I, at weight 2, and beyond four sites there is none.

References:
- docs/proofs/PROOF_WEIGHT1_DEGENERACY.md, "The triangle's two extra operators"
- docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md: no other connected graph with equal bonds has any
- experiments/spectral/WEIGHT2_KERNEL.md: the Trivial/Alternating/Mixed framework, read here at weight 1
- f50_sub_max_antisym.py: the antisymmetrised words on three and four sites
- f50_topology_anomaly_sweep.py: the count read from the Liouvillian's spectrum, graph by graph
"""
from __future__ import annotations

import sys
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product

import numpy as np

from f50_per_weight_breakdown import exact_count

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

# S_3 character table (rows: irreps, cols: classes e | (ab) | (abc))
# Class sizes: 1 | 3 | 2
S3_CHARS = {
    "trivial": [1, 1, 1],
    "sign":    [1, -1, 1],
    "standard (2-dim)": [2, 0, -1],
}
S3_CLASS_SIZES = [1, 3, 2]

# S_4 character table (rows: irreps, cols: classes e | (ab) | (ab)(cd) | (abc) | (abcd))
# Class sizes: 1 | 6 | 3 | 8 | 6
S4_CHARS = {
    "trivial":           [1, 1, 1, 1, 1],
    "sign":              [1, -1, 1, 1, -1],
    "(3,1) standard":    [3, 1, -1, 0, -1],
    "(2,2) two-row":     [2, 0, 2, -1, 0],
    "(2,1,1) skew-std":  [3, -1, -1, 0, 1],
}
S4_CLASS_SIZES = [1, 6, 3, 8, 6]


# the cycle lengths of a permutation in each class, in the order of the tables above
S3_CYCLES = [(1, 1, 1), (2, 1), (3,)]
S4_CYCLES = [(1, 1, 1, 1), (2, 1, 1), (2, 2), (3, 1), (4,)]


def cycle_lengths(g):
    lengths, seen = [], set()
    for start in range(len(g)):
        i, n = start, 0
        while i not in seen:
            seen.add(i)
            i, n = g[i], n + 1
        if n:
            lengths.append(n)
    return tuple(sorted(lengths, reverse=True))


def multiplicity(irrep, chars, class_sizes, class_cycles, w=1):
    """How often an irrep stands in the words of weight w, from the words each permutation of the sites leaves alone."""
    order = sum(class_sizes)
    for a, b in product(chars, repeat=2):
        assert sum(s * x * y for s, x, y in zip(class_sizes, chars[a], chars[b])) == order * (a == b), (a, b)
    N = sum(class_cycles[0])
    words = [u for u in product("XYZI", repeat=N) if sum(c in "XY" for c in u) == w]
    size, fixed = Counter(), Counter()
    for g in permutations(range(N)):
        size[cycle_lengths(g)] += 1
        fixed[cycle_lengths(g)] += sum(all(u[g[i]] == u[i] for i in range(N)) for u in words)
    assert [size[c] for c in class_cycles] == class_sizes, size
    return sum(x * fixed[c] for x, c in zip(chars[irrep], class_cycles)) // order


def class_sum_scalar(chi_irrep, dim_irrep, class_idx, class_size):
    """Scalar by which the class sum acts on an irrep (Schur's lemma):

        λ_ρ(class) = (class size) · χ_ρ(class) / dim(ρ)
    """
    return class_size * chi_irrep[class_idx] / dim_irrep


def predict_class_sum_zero_irreps(chars, class_sizes, transposition_idx):
    """For each irrep, compute the class-sum scalar at the transposition class.
    Return list of (name, scalar) pairs, highlighting those with scalar 0."""
    results = []
    for name, chi in chars.items():
        dim = chi[0]  # identity class
        lam = class_sum_scalar(chi, dim, transposition_idx, class_sizes[transposition_idx])
        results.append((name, dim, lam))
    return results


K3 = [(0, 1), (1, 2), (0, 2)]
K4 = list(combinations(range(4), 2))

PAULI = {
    "I": np.eye(2, dtype=complex),
    "X": np.array([[0, 1], [1, 0]], dtype=complex),
    "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
    "Z": np.array([[1, 0], [0, -1]], dtype=complex),
}


def word(letters):
    op = np.eye(1, dtype=complex)
    for letter in letters:
        op = np.kron(op, PAULI[letter])
    return op


def arranged(letters, sign):
    """The arrangements of three letters, summed: plain (sign=0) or with the sign of each permutation (sign=1)."""
    return sum((-1) ** (sign * sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3)))
               * word([letters[k] for k in p]) for p in permutations(range(3)))


def k3_commutant_content(w):
    """The weight-w commutant of K_3: its dimension, and how many symmetrised and antisymmetrised words it holds.

    Every matrix here has small integer entries, so "commutes" is an exact zero. The symmetrised words
    span all operators of trivial type, the antisymmetrised ones all of sign type."""
    H = sum(word([L if i in b else "I" for i in range(3)]) for b in K3 for L in "XYZ")
    sets = [m for m in combinations_with_replacement("XYZI", 3) if sum(c in "XY" for c in m) == w]
    commuting = [sum(not np.any(H @ A - A @ H) for A in (arranged(m, sign) for m in sets) if np.any(A))
                 for sign in (0, 1)]
    return exact_count(3, K3, w), *commuting


def report():
    print("=" * 70)
    print("F50 K_3 N=3 anomaly: class-sum scalar conjecture test")
    print("=" * 70)
    print()
    print("CONJECTURE: irreps with class-sum scalar = 0 on transpositions contribute to ker[H_KN, ·]|_{w=1}.")
    print()
    print("K_3 = full S_3 transposition class. Class size = 3.")
    print(f"  {'irrep':>20} {'dim':>4} {'class-sum scalar':>20}")
    for name, dim, lam in predict_class_sum_zero_irreps(S3_CHARS, S3_CLASS_SIZES, transposition_idx=1):
        marker = " ← ZERO" if abs(lam) < 1e-9 else ""
        print(f"  {name:>20} {dim:>4} {lam:>20.4f}{marker}")
    mult = multiplicity("standard (2-dim)", S3_CHARS, S3_CLASS_SIZES, S3_CYCLES)
    found = exact_count(3, K3, 1) - 2 * 3
    print(f"  Standard (dim 2) stands {mult} times in weight 1 → predicted excess {mult} × 2 = {2 * mult}")
    print(f"  Extras found at K_3 N=3: {found}, and of another representation:")
    assert (mult, found) == (8, 2), (mult, found)
    for w in (1, 2):
        dim, trivial, sign = k3_commutant_content(w)
        print(f"    weight {w}: {dim} commuting operators, trivial {trivial}, sign {sign}, "
              f"standard {dim - trivial - sign}")
        assert (dim, trivial, sign) == (8, 6, 2), (w, dim, trivial, sign)
    print()
    print("K_4 = full S_4 transposition class. Class size = 6.")
    print(f"  {'irrep':>20} {'dim':>4} {'class-sum scalar':>20}")
    for name, dim, lam in predict_class_sum_zero_irreps(S4_CHARS, S4_CLASS_SIZES, transposition_idx=1):
        marker = " ← ZERO" if abs(lam) < 1e-9 else ""
        print(f"  {name:>20} {dim:>4} {lam:>20.4f}{marker}")
    print()
    mult = multiplicity("(2,2) two-row", S4_CHARS, S4_CLASS_SIZES, S4_CYCLES)
    found = exact_count(4, K4, 1) - 2 * 4
    print(f"  (2,2) (dim 2) stands {mult} times in weight 1 → predicted excess {mult} × 2 = {2 * mult}")
    print(f"  Extras found at K_4 N=4: {found} ✗ CONJECTURE FALSIFIED")
    assert (mult, found) == (4, 0), (mult, found)
    print()
    print("=" * 70)
    print("Lesson: class-sum scalar = 0 (Schur's lemma on left-multiplication)")
    print("does not pick the operators with [H, A] = 0 (matrix commutator).")
    print()
    print("The two actions of Aut(G) on the operator space differ:")
    print("  - Conjugation: A → g A g^{-1}.  Decomposes operator space into irrep-isotypic parts.")
    print("  - Left mult:    A → g · A.       Different decomposition.")
    print()
    print("[H, A] = 0 lives in the matrix-commutator framework, not pure left-mult or pure conj.")
    print("On K_3 the extras are of sign type: [S, A] = 2·S·A with S the sum of the SWAPs,")
    print("and S is zero on the spin-1/2 doublets, the only states such an A acts on.")


if __name__ == "__main__":
    report()
