#!/usr/bin/env python3
"""F87 spec-B: the pairs whose L is not diagonalizable at gamma = 1, and why that does not touch soft or hard.

On the 42 Mixed+Mixed pairs of equal Y parity in the diagonal cell at N = 4 under Z-dephasing, k = 3, J = 1,
with hard and soft read off the 2-colouring of H's graph:

  (1) at gamma = 1 sixteen of the L have a Jordan block, eight soft and eight hard; at gamma = 3/5 none. Decided
      in integers: the minimal polynomial of L modulo two primes, and whether it has a repeated factor.
  (2) an eigenvalue solver loses digits at a Jordan block. At gamma = 3/5 its spectra pair exactly on the soft
      pairs; at gamma = 1 two soft pairs, XXZ + ZYY and YYZ + ZXX, look broken by 1e-5.
  (3) the similarity (K Pi) L (K Pi)^-1 = -L - 2 sigma, with K the sign of the colouring, holds at gamma = 1 on
      every soft pair. It takes no eigenvalue, so a Jordan block does not touch it.
"""
from __future__ import annotations
import sys
from collections import Counter
from itertools import product, combinations_with_replacement
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
import framework as fw
from framework.pauli import _build_kbody_chain, _vec_to_pauli_basis_transform
from framework.lindblad import lindbladian_pauli_dephasing
from framework.symmetry import build_pi_full

PRIMES = (67108913, 67108933)          # both 1 mod 4, so that i has an image


def colouring(H, tol=1e-9):
    """The signs of a 2-colouring of H's graph, or None. A diagonal entry is a loop."""
    A = np.abs(H) > tol
    if A.diagonal().any():
        return None
    sign = np.zeros(len(A), dtype=int)
    for s in range(len(A)):
        if sign[s]:
            continue
        sign[s], stack = 1, [s]
        while stack:
            u = stack.pop()
            for v in np.flatnonzero(A[u]):
                if not sign[v]:
                    sign[v] = -sign[u]
                    stack.append(v)
                elif sign[v] == sign[u]:
                    return None
    return sign


def berlekamp_massey(s, p):
    """The minimal polynomial of a linear recurrence modulo p, lowest coefficient first."""
    C, B, L, m, b = [1], [1], 0, 1, 1
    for n in range(len(s)):
        d = s[n]
        for i in range(1, L + 1):
            d = (d + C[i] * s[n - i]) % p
        if d == 0:
            m += 1
            continue
        T, c = C[:], d * pow(b, -1, p) % p
        C += [0] * (len(B) + m - len(C))
        for i, x in enumerate(B):
            C[i + m] = (C[i + m] - c * x) % p
        if 2 * L <= n:
            L, B, b, m = n + 1 - L, T, d, 1
        else:
            m += 1
    return (C[:L + 1] + [0] * (L + 1 - len(C)))[::-1]


def gcd_degree(a, b, p):
    def trim(q):
        while q and q[-1] == 0:
            q.pop()
        return q
    a, b = trim([x % p for x in a]), trim([x % p for x in b])
    while b:
        inv = pow(b[-1], -1, p)
        while len(a) >= len(b):
            c, s = a[-1] * inv % p, len(a) - len(b)
            for i, x in enumerate(b):
                a[i + s] = (a[i + s] - c * x) % p
            a.pop()
        a, b = b, trim(a)
    return len(a) - 1


def has_jordan_block(M, p, seed=0):
    """Has the minimal polynomial of the Gaussian-integer matrix M a repeated factor modulo p? Read off the
    recurrence of u M^k v for random u, v."""
    re, im = np.rint(M.real).astype(np.int64), np.rint(M.imag).astype(np.int64)
    assert np.array_equal(re + 1j * im, M)
    root = next(pow(g, (p - 1) // 4, p) for g in range(2, 50) if pow(g, (p - 1) // 2, p) == p - 1)
    A = csr_matrix((re + im * root) % p)
    rng = np.random.default_rng(seed)
    u, v = rng.integers(0, p, len(M)), rng.integers(0, p, len(M))
    s = []
    for _ in range(2 * len(M)):
        s.append(sum(int(x) for x in u * v % p) % p)
        v = (A @ v) % p
    q = berlekamp_massey(s, p)
    return gcd_degree(q, [j * c for j, c in enumerate(q)][1:], p) > 0


def spec_pal_residual(L, sigma):
    ev = np.linalg.eigvals(L)
    cost = np.abs(ev[:, None] + ev[None, :] + 2 * sigma)
    r, c = linear_sum_assignment(cost)
    return float(cost[r, c].max())


def main():
    N, k = 4, 3
    d = 2 ** N
    cell = [t for t in product("IXYZ", repeat=k)
            if any(c in "XY" for c in t) and fw.klein_index(t) == (0, 1)]
    pairs = [(a, b) for a, b in combinations_with_replacement(cell, 2) if (a.count("Y") - b.count("Y")) % 2 == 0]
    T = _vec_to_pauli_basis_transform(N, order='C')         # row stacking, as L
    Pi = T @ build_pi_full(N, 'Z') @ T.conj().T / d

    print("=" * 96)
    print("The 42 windowed pairs at N = 4 under Z light: Jordan blocks, computed spectra, and the similarity")
    print("=" * 96)
    count, broken, jordan, worst = Counter(), {1.0: [], 0.6: []}, [], 0.0
    for a, b in pairs:
        name = "".join(a) + "+" + "".join(b)
        H = _build_kbody_chain(N, [a + (1.0,), b + (1.0,)])
        sign = colouring(H)
        kind = "hard" if sign is None else "soft"
        L1 = lindbladian_pauli_dephasing(H, [1.0] * N, dephase_letter='Z')
        L5 = lindbladian_pauli_dephasing(5 * H, [3.0] * N, dephase_letter='Z')         # 5 L at gamma = 3/5
        seen = [{has_jordan_block(M, p) for p in PRIMES} for M in (L1, L5)]
        assert all(len(x) == 1 for x in seen), name                                    # the two primes agree
        at1, at35 = (x.pop() for x in seen)
        count[kind] += 1
        count[kind, "gamma = 1"] += at1
        count[kind, "gamma = 3/5"] += at35
        for g, L in ((1.0, L1), (0.6, L5 / 5)):
            r = spec_pal_residual(L, N * g)
            if (r > 1e-6) != (kind == "hard"):
                broken[g].append(f"{name} {r:.1e}")
        if at1:
            jordan.append(f"{name} {kind}")
        if kind == "soft":
            # K stands on the side of rho on which M does: left for an odd number of Y's, right for one of Z's
            K = np.diag(sign).astype(complex)
            S = (np.kron(K, np.eye(d)) if a.count("Y") % 2 else np.kron(np.eye(d), K)) @ Pi
            worst = max(worst, np.abs(S @ L1 @ S.conj().T + L1 + 2 * N * np.eye(d * d)).max())

    assert (count["soft"], count["hard"]) == (26, 16), count
    print("  with a Jordan block:   " + "   ".join(
        f"{at}: {count['soft', at]} of 26 soft, {count['hard', at]} of 16 hard" for at in ("gamma = 1", "gamma = 3/5")))
    assert (count["soft", "gamma = 1"], count["hard", "gamma = 1"]) == (8, 8), count
    assert (count["soft", "gamma = 3/5"], count["hard", "gamma = 3/5"]) == (0, 0), count
    print("     at gamma = 1:  " + ",  ".join(jordan))
    for g, text in ((1.0, "gamma = 1"), (0.6, "gamma = 3/5")):
        print(f"  computed spectra pair exactly on the soft pairs at {text}: {42 - len(broken[g])} of 42"
              + (f"  (not on {', '.join(broken[g])})" if broken[g] else ""))
    assert [x.split()[0] for x in broken[1.0]] == ["XXZ+ZYY", "YYZ+ZXX"] and not broken[0.6], broken
    print(f"  (K Pi) L (K Pi)^-1 + L + 2 sigma at gamma = 1, largest entry over the 26 soft pairs: {worst:.1e}")
    assert worst == 0.0, worst                                                         # Gaussian integers throughout


if __name__ == "__main__":
    main()
