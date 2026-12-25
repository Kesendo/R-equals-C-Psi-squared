#!/usr/bin/env python3
"""The rank of the flip masks against the conserved sectors, pair by pair.

  span-rank r  ->  2^(N-r) components of the graph that joins two basis states whenever a mask does.

H's own hopping graph can be sparser: two terms with one mask cancel on some entries (XX + YY leaves
|00> and |11> unjoined), and it can then have more than 2^(N-r) components, depending on the letters.
One component is one diagonal conserved sector (the diagonal commutant), and at strictly positive rates
these are the whole of ker L. Two templates whose masks have different (1 + x)-valuations are not shifts
of each other, so no two placed strings share a mask and dim ker L = 2^(N-r), whatever the letters. In
the Z diagonal cell every hard pair of two Mixed templates (an X or a Y in both) is of this kind
(PROOF_F103 section 7.10). The census below runs all pairs of Mixed templates of that cell.
"""
from __future__ import annotations

import sys
from itertools import combinations, product
from pathlib import Path

import numpy as np

if sys.platform == "win32":
    try: sys.stdout.reconfigure(encoding="utf-8")
    except Exception: pass

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
import framework as fw
from framework.pauli import _build_kbody_chain
from framework.lindblad import lindbladian_pauli_dephasing

def gf2_rank(vectors):
    basis = []
    for v in vectors:
        for b in basis: v = min(v, v ^ b)
        if v: basis.append(v); basis.sort(reverse=True)
    return len(basis)

def windowed(mask, k, N): return [mask << w for w in range(N - k + 1)]
def mask_of(letters): return sum(1 << i for i, L in enumerate(letters) if L in ("X", "Y"))

def n_components(masks, N):
    parent = list(range(1 << N))
    def find(a):
        while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for i in range(1 << N):
        for m in masks:
            ri, rj = find(i), find(i ^ m)
            if ri != rj: parent[ri] = rj
    return len({find(i) for i in range(1 << N)})

def sectors(H, N):
    """(dimension of the diagonal commutant of H, whether H's graph can be 2-coloured).
    A diagonal D commutes with H iff d_i = d_j wherever H_ij != 0, so the first is the number of
    connected components. An entry on the diagonal is a loop, which no colouring survives. Inside the
    diagonal cell a pair is hard exactly when the second is False (PROOF_F103 section 7.3)."""
    A = np.abs(H) > 1e-9
    colour, count, bipartite = [None] * (1 << N), 0, True
    for start in range(1 << N):
        if colour[start] is not None: continue
        count, colour[start], stack = count + 1, 0, [start]
        while stack:
            i = stack.pop()
            for j in np.flatnonzero(A[i]):
                if colour[j] is None: colour[j] = 1 - colour[i]; stack.append(j)
                elif colour[j] == colour[i]: bipartite = False
    return count, bipartite

def dim_ker_L(letter_terms, N, gamma=0.05):
    H = _build_kbody_chain(N, [tuple(t) + (1.0,) for t in letter_terms])
    L = lindbladian_pauli_dephasing(H, [gamma] * N, dephase_letter='Z')
    return int(np.sum(np.abs(np.linalg.eigvals(L)) < 1e-8)), H


def valuation(p):
    """The multiplicity of (1 + x) in p over GF(2), bit i of p the coefficient of x^i."""
    v = 0
    while bin(p).count("1") % 2 == 0:
        q = 0
        for i in range(p.bit_length() - 1): q |= ((p >> i) & 1 ^ (q >> (i - 1) & 1 if i else 0)) << i
        p, v = q, v + 1
    return v

def census(k, N, spectrum):
    """Every pair of Mixed templates of the Z diagonal cell: {hard, a shared mask, excess: how many}."""
    cell = [t for t in product("IXYZ", repeat=k) if mask_of(t)
            and sum(c in "XY" for c in t) % 2 == 0 and sum(c in "YZ" for c in t) % 2 == 1]
    count = {}
    for a, b in combinations(cell, 2):
        fa, fb = windowed(mask_of(a), k, N), windowed(mask_of(b), k, N)
        shared = bool(set(fa) & set(fb))
        foot = 1 << (N - gf2_rank(fa + fb))
        if spectrum: kerd, H = dim_ker_L([a, b], N)
        else: H = _build_kbody_chain(N, [a + (1.0,), b + (1.0,)])
        dc, bipartite = sectors(H, N)
        assert not spectrum or kerd == dc, (a, b, kerd, dc)
        assert dc >= foot, (a, b, dc, foot)
        # N = 2k - 2 sites or more: the graph is not bipartite exactly when the valuations differ (section 7.7)
        assert (not bipartite) == (valuation(mask_of(a)) != valuation(mask_of(b))), (a, b, bipartite)
        key = (not bipartite, shared, dc > foot); count[key] = count.get(key, 0) + 1
    return count

def main():
    print("=" * 96)
    print("2^(N-r) from the masks, against the conserved sectors of H itself and dim ker L")
    print("=" * 96)
    N = 4
    pairs = [
        [('X','Y','I'), ('Y','I','X')],
        [('X','I','Y'), ('I','X','Y')],
        [('X','X','I'), ('Y','Y','I')],
        [('X','Y','Z'), ('Y','X','Z')],
        [('X','X','I'), ('I','X','X')],
    ]
    print(f"\n  {'pair':<16} {'r':<3} {'2^(N-r)':<8} {'masks':<6} {'diag.commutant':<15} {'dim ker L':<10}")
    print("  " + "-" * 78)
    chain = fw.ChainSystem(N=N)
    for terms in pairs:
        label = f"{fw.classify_pauli_pair(chain, terms):<6}{'+'.join(''.join(t) for t in terms)}"
        k = len(terms[0])
        flips = []
        for t in terms: flips += windowed(mask_of(t), k, N)
        r = gf2_rank(flips)
        comps = n_components(set(flips), N)
        kerd, H = dim_ker_L(terms, N)
        dc = sectors(H, N)[0]
        foot = 1 << (N - r)
        assert comps == foot and kerd == dc, (label, comps, foot, kerd, dc)
        note = "ker L = 2^(N-r)" if kerd == foot else f"ker L exceeds 2^(N-r) by {kerd - foot}"
        print(f"  {label:<16} {r:<3} {foot:<8} {comps:<6} {dc:<15} {kerd:<10} {note}")

    print("\n  reading: the graph of the masks has 2^(N-r) components. dim ker L equals the diagonal")
    print("  commutant of H itself in every row, and that can be larger where two terms with one mask")
    print("  cancel on some entries.")

    print("\n  all pairs of Mixed templates of the diagonal cell, by (hard, two placed strings share a mask, more")
    print("  than 2^(N-r) conserved sectors); at k = 3 dim ker L is computed beside them:")
    for k, N, spectrum in ((3, 4, True), (4, 6, False)):
        count = census(k, N, spectrum)
        print(f"    k={k} N={N}: {count}")
        assert not any(hard and (shared or more) for hard, shared, more in count), count
        assert not any(more and not shared for hard, shared, more in count), count
        assert any(more for hard, shared, more in count) and any(hard for hard, shared, more in count), count
    print("  no hard pair shares a mask, none exceeds 2^(N-r); every excess is a soft pair with a shared mask.")


if __name__ == "__main__":
    main()
