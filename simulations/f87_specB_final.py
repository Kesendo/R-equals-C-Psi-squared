#!/usr/bin/env python3
"""F87 spec-B: a palindromizer exists only if the spectrum already pairs, and where the break begins.

=================================================================================================
THEOREM.  Let L be the Liouvillian of a Hermitian H under Z-dephasing, sigma the sum of the rates.
The following are equivalent:
   (P1) there exists an invertible superoperator W with  W L W^-1 = -L - 2 sigma  (a palindromizer);
   (P2) L and -L-2sigma are SIMILAR;
   (P3) L and -L-2sigma have the same characteristic polynomial;
   (P4) spec(L) = spec(-L-2sigma) as multisets (the spectral palindrome).
Proof. (P1)=>(P2) by definition. (P2)=>(P3): similar matrices share char polys. (P3)<=>(P4): the
char poly's roots-with-multiplicity ARE the eigenvalue multiset. None of these steps asks whether L
is diagonalizable, and the converse below needs no other. (P4)=>(P1) is a fact about these L, not
about matrices, where equal spectra leave the Jordan structure open: in a paired spectrum 0 and
-2sigma are equally often there, and for these L that alone gives the similarity, Jordan structure
included (PROOF_PALINDROME_TWO_END_COUNT.md section (f8)).  QED.

CONSEQUENCE.  The converse 'non-bipartite => hard' (= 'when no chiral K exists, NO operator of
any kind restores the palindrome') is EXACTLY EQUIVALENT to the purely spectral statement
   'non-bipartite  =>  spec(L) != spec(-L-2sigma)',
which is proved in PROOF_F103 section 7.3.
No enumeration or exclusion of 'clever' non-chiral / non-sign / Liouville-space W is needed: by the
theorem, a palindromizer exists IFF the eigenvalue multiset is already palindromic.

bipartite => soft is the explicit chiral-K similarity, exact at every gamma whether L is
diagonalizable or not (simulations/f87_specB_defective.py).

=================================================================================================
WHERE THE BREAK BEGINS.  At first order in gamma, in the omega=0 (static) block of the degenerate
dephasing generator: the pair is hard exactly when that block's spectrum is not symmetric about -N
(PROOF_F103 sections 7.5 and 7.6).

This script reads three things off each Mixed+Mixed pair of equal Y parity in the diagonal cell, at N=4 under each of
the three letters and at N=5 under Z: whether H's graph, in the eigenbasis of the dephasing letter,
has a 2-colouring; whether the spectrum pairs; and, at N=4, whether the block's does. The colouring
is found on the matrix elements of H, without any eigenvalue.
=================================================================================================
"""
from __future__ import annotations
import sys
from functools import reduce
from itertools import product, combinations_with_replacement
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
import framework as fw
from framework.pauli import _build_kbody_chain, site_op
from framework.lindblad import lindbladian_pauli_dephasing

# the eigenvectors of each letter as columns, +1 first
EIGENBASIS = {"Z": np.eye(2), "X": np.array([[1, 1], [1, -1]]) / 2 ** 0.5,
              "Y": np.array([[1, 1], [1j, -1j]]) / 2 ** 0.5}


def is_mixed(t, diag):
    return any(L not in diag for L in t)


def bipartite(H, N, letter, tol=1e-9):
    """Has H's graph a 2-colouring in the eigenbasis of the letter? A diagonal entry is a loop."""
    V = reduce(np.kron, [EIGENBASIS[letter]] * N)
    A = np.abs(V.conj().T @ H @ V) > tol
    if A.diagonal().any():
        return False
    colour = np.full(len(A), -1)
    for s in range(len(A)):
        if colour[s] >= 0:
            continue
        colour[s], stack = 0, [s]
        while stack:
            u = stack.pop()
            for v in np.flatnonzero(A[u]):
                if colour[v] < 0:
                    colour[v] = 1 - colour[u]
                    stack.append(v)
                elif colour[v] == colour[u]:
                    return False
    return True


def multiset_res(A, sigma):
    ev = np.linalg.eigvals(A)
    tgt = -ev - 2 * sigma
    cost = np.abs(ev[:, None] - tgt[None, :])
    r, c = linear_sum_assignment(cost)
    return float(cost[r, c].max())


def omega0_asym(H, N, letter, tol=1e-6):
    E, V = np.linalg.eigh(H)
    d = len(E)
    D = [V.conj().T @ site_op(N, l, letter) @ V for l in range(N)]
    modes = [(a, b) for a in range(d) for b in range(d) if abs(E[a] - E[b]) < tol]
    n = len(modes)
    M = np.zeros((n, n), dtype=complex)
    for i, (a, b) in enumerate(modes):
        for j, (ap, bp) in enumerate(modes):
            val = sum(D[l][a, ap] * D[l][bp, b] for l in range(N))
            if (a, b) == (ap, bp):
                val -= N
            M[i, j] = val
    s = np.linalg.eigvals(M).real
    tgt = -2 * N - s
    cost = np.abs(s[:, None] - tgt[None, :])
    r, c = linear_sum_assignment(cost)
    return float(cost[r, c].mean())


def run(N, k, letter, klein, do_block=True):
    """(pairs, pairs without a 2-colouring, agreements spectrum, agreements block)"""
    diag = {"I", letter}
    mixed = [t for t in product("IXYZ", repeat=k)
             if any(L != "I" for L in t) and fw.klein_index(t) == klein and is_mixed(t, diag)]
    g = 0.6180339887
    n = odd = sp_agree = blk_agree = 0
    for t1, t2 in combinations_with_replacement(mixed, 2):
        if (t1.count("Y") - t2.count("Y")) % 2:
            continue
        n += 1
        H = _build_kbody_chain(N, [tuple(t1) + (1.0,), tuple(t2) + (1.0,)])
        L = lindbladian_pauli_dephasing(H, [g] * N, dephase_letter=letter)
        no_colouring = not bipartite(H, N, letter)
        odd += no_colouring
        sp_agree += (multiset_res(L, N * g) > 1e-6) == no_colouring
        if do_block:
            blk_agree += (omega0_asym(H, N, letter) > 1e-6) == no_colouring
    return n, odd, sp_agree, (blk_agree if do_block else None)


def main():
    print(__doc__)
    print("RE-VERIFICATION")
    print("=" * 96)
    print(f"{'cell':26s} {'pairs':>6} {'no 2-colouring':>15} {'spectrum <=> colouring':>24} {'block <=> colouring':>21}")
    for (N, k, letter, klein, tag, blk) in [
        (4, 3, 'Z', (0, 1), "N=4 k=3 Z (F103 cell)", True),
        (4, 3, 'X', (1, 0), "N=4 k=3 X", True),
        (4, 3, 'Y', (1, 1), "N=4 k=3 Y", True),
        (5, 3, 'Z', (0, 1), "N=5 k=3 Z", False),
    ]:
        n, odd, sp, bl = run(N, k, letter, klein, do_block=blk)
        assert (n, odd, sp) == (42, 16, 42) and bl in (42, None), (tag, n, odd, sp, bl)
        blstr = f"{bl}/{n}" if bl is not None else "(skipped N=5)"
        print(f"{tag:26s} {n:>6} {odd:>15} {f'{sp}/{n}':>24} {blstr:>21}")
    print()
    print("The spectral statement, non-bipartite => hard, is proved in PROOF_F103 section 7.3.")


if __name__ == "__main__":
    main()
