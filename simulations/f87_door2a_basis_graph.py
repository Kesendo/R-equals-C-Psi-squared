#!/usr/bin/env python3
"""Door 2a resolution: the soft criterion is the BASIS-STATE graph bipartiteness, not the site graph
(scout, 2026-06-05).

The §7.5 -N-mode criterion (inside the diagonal cell, §7.6) soft <=> exists diagonal D with {H,D}=0.
For an off-diagonal H and diagonal D, {H,D}_ij = H_ij (D_i + D_j), so the condition is D_i = -D_j on every edge of the BASIS-STATE hopping
graph (2^N nodes, edges = nonzero off-diagonals of H). That is a proper signed 2-colouring, i.e. the
basis-state graph being BIPARTITE. This is the actual (letter-dependent) criterion; the mask/site
bipartite test (the chiral K on the LATTICE graph) is a chain-specific proxy that coincides with it on
the chain but not in general.

The criterion holds beyond the cell, wherever some product K reverses H and every Z_l (a lit chiral,
PROOF_F87_WINDOWED_MONOMIAL_CONVERSE §7). lit_chiral_criterion() checks it with K = (2X + Y)^⊗N, exactly and in
both directions: dim ker L is the number of components of the graph, dim ker(L + 2 sigma) the number of its
2-colourable, loop-free ones, for random sums of words that K reverses. It raises on failure.

Hypothesis: XY+YX (pure pair term, Δn=±2) has a BIPARTITE basis-state graph (colour by n mod 4) even on
a frustrated lattice, so it is soft; XY / XY-YX (with Δn=0 hopping) do not. This scout builds the
basis-state graph for each and checks basis-bipartite <=> not-hard against the spectral verdict. Beside them stands
XX+YY, of another cell: it is truly, M = 0, which asks for no colouring, and on the triangle its graph has none.
"""
from __future__ import annotations

import sys
from collections import deque
from itertools import product
from pathlib import Path

import numpy as np

if sys.platform == "win32":
    try: sys.stdout.reconfigure(encoding="utf-8")
    except Exception: pass

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
from framework.pauli import _build_bilinear
from framework.lindblad import lindbladian_z_dephasing, palindrome_residual
from framework.diagnostics.f158_end_count import end_count


def spectral_verdict(N, bonds, bilinear, gamma=0.05, op_tol=1e-10, spec_tol=1e-6):
    H = _build_bilinear(N, bonds, bilinear)
    L = lindbladian_z_dephasing(H, [gamma] * N)
    sigma = N * gamma
    if np.linalg.norm(palindrome_residual(L, sigma, N)) < op_tol:
        return 'truly'
    ev = np.linalg.eigvals(L)
    used = np.zeros(len(ev), dtype=bool); mx = 0.0
    for i in range(len(ev)):
        if used[i]: continue
        d = np.abs(ev - (-ev[i] - 2 * sigma)); d[used] = np.inf
        j = int(np.argmin(d)); used[i] = True
        if j != i: used[j] = True
        mx = max(mx, float(d[j]))
    return 'soft' if mx < spec_tol else 'hard'


def basis_graph_bipartite(N, bonds, bilinear):
    """Build H, take its basis-state hopping graph (nonzero off-diagonals), test bipartiteness.
    Returns (is_bipartite, colouring_or_None)."""
    H = _build_bilinear(N, bonds, bilinear)
    d = 1 << N
    adj = {i: [] for i in range(d)}
    A = np.abs(H) > 1e-12
    for i in range(d):
        for j in range(i + 1, d):
            if A[i, j]:
                adj[i].append(j); adj[j].append(i)
    color = {}
    for s in range(d):
        if s in color: continue
        color[s] = 0; q = deque([s])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v not in color: color[v] = color[u] ^ 1; q.append(v)
                elif color[v] == color[u]: return False, None
    return True, color


def lit_chiral_criterion(N=3, rows=80, seed=11):
    """Random H = sum c_w w over words w in {I, a, b, Z}, a = 2X + Y, b = X - 2Y, with #b + #Z odd, so that K = a^⊗N
    reverses H and every Z_l. The graph is read off integer matrix entries, the two ends are exact ranks (F158)."""
    rng = np.random.default_rng(seed)
    letters = {'I': {'I': 1}, 'a': {'X': 2, 'Y': 1}, 'b': {'X': 1, 'Y': -2}, 'Z': {'Z': 1}}
    words = [''.join(w) for w in product('IabZ', repeat=N) if sum(c in 'bZ' for c in w) % 2]
    X, Y, Z = (np.array(m, dtype=complex) for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]))
    pauli = {'I': np.eye(2, dtype=complex), 'X': X, 'Y': Y, 'Z': Z}

    def matrix(word, table):
        m = np.eye(1, dtype=complex)
        for c in word:
            m = np.kron(m, table[c])
        return m

    K = matrix('X' * N, {'X': 2 * X + Y})
    seen = {True: 0, False: 0}
    for _ in range(rows):
        h = {}
        for w in rng.choice(words, size=int(rng.integers(1, 5)), replace=False):
            c = int(rng.choice([-3, -2, -1, 1, 2, 3]))
            for combo in product(*(letters[x].items() for x in w)):
                s, f = ''.join(p for p, _ in combo), c
                for _, v in combo:
                    f *= v
                h[s] = h.get(s, 0) + f
        H = sum(c * matrix(s, pauli) for s, c in h.items())
        assert np.array_equal(K @ H, -H @ K)                       # small Gaussian integers: exact
        color, components, colourable = {}, 0, 0
        for start in range(len(H)):
            if start in color:
                continue
            components, good, color[start], queue = components + 1, True, 0, deque([start])
            while queue:
                u = queue.popleft()
                for v in np.flatnonzero(H[u]):
                    if v not in color:
                        color[v] = color[u] ^ 1
                        queue.append(v)
                    elif color[v] == color[u]:                     # v == u is a loop
                        good = False
            colourable += good
        ends = end_count(N, h, ['I' * l + 'Z' + 'I' * (N - 1 - l) for l in range(N)])
        assert (ends.near, ends.far) == (components, colourable), (h, ends.near, ends.far, components, colourable)
        seen[components == colourable] += 1
    assert min(seen.values()) >= 10, seen
    print(f"\n  a lit chiral other than X^⊗N, K = (2X + Y)^⊗{N}: {rows} random H, the two ends of the spectrum count the")
    print(f"  components of the basis-state graph and its 2-colourable ones, exactly ({seen[True]} pair, {seen[False]} do not)")


def main():
    print("=" * 84)
    print("Door 2a resolution: inside the diagonal cell, soft <=> BASIS-STATE graph bipartite (not the site graph)")
    print("=" * 84)
    triangle = (3, [(0, 1), (1, 2), (0, 2)])
    chain3 = (3, [(0, 1), (1, 2)])
    cases = [
        ("XY+YX  (pure pair)",   [('X', 'Y', 1.0), ('Y', 'X', 1.0)]),
        ("XY     (pair+hop)",    [('X', 'Y', 1.0)]),
        ("XY-YX  (pure hop)",    [('X', 'Y', 1.0), ('Y', 'X', -1.0)]),
        ("XX+YY  (sym hop)",     [('X', 'X', 1.0), ('Y', 'Y', 1.0)]),
    ]
    for glabel, (N, bonds) in [("triangle K3", triangle), ("chain-3", chain3)]:
        print(f"\n  {glabel}:")
        print(f"    {'H':<22} {'basis-bipartite':<16} {'spectral':<9} consistent?")
        for clabel, bilinear in cases:
            bip, col = basis_graph_bipartite(N, bonds, bilinear)
            sp = spectral_verdict(N, bonds, bilinear)
            ok = bip == (sp != 'hard')
            verdict = 'outside (M = 0)' if sp == 'truly' else 'OK' if ok else 'MISMATCH'
            print(f"    {clabel:<22} {('yes' if bip else 'NO'):<16} {sp:<9} {verdict}")
            assert ok or sp == 'truly', (glabel, clabel, bip, sp)
            assert (sp == 'truly') == (bilinear == cases[-1][1]), (glabel, clabel, sp)

    # confirm the XY+YX colouring is the excitation-number (n mod 4) structure
    print("\n  XY+YX basis-state 2-colouring vs n mod 4 (triangle):")
    N, bonds = triangle
    bip, col = basis_graph_bipartite(N, bonds, [('X', 'Y', 1.0), ('Y', 'X', 1.0)])
    assert bip
    agree = all(col[s] == ((bin(s).count('1') // 2) % 2) for s in col)
    print(f"    colour[s] == (popcount(s)//2) mod 2 for all s: {agree}  "
          f"(pairing changes n by +-2, so n mod 4 two-colours it)")
    assert agree

    print("\n  reading: on the words of the cell basis-bipartite == not hard: the soft criterion is the BASIS-STATE")
    print("  graph 2-colouring (letter-dependent), and the mask/site test is its chain proxy. XY+YX is")
    print("  soft because its pairing keeps the basis graph bipartite (n mod 4) even when the site is")
    print("  frustrated -- the 'other mechanism' is the excitation-number structure, not a new symmetry.")

    lit_chiral_criterion()


if __name__ == "__main__":
    main()
