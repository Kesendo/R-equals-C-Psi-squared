#!/usr/bin/env python3
"""Door 2 deeper: the family of scalable basis-graph 2-colourings (scout, 2026-06-05).

§7.12: wherever a lit chiral stands (X^⊗N inside the diagonal cell) the spectrum pairs exactly when the basis-state
hopping graph is bipartite; without one neither direction holds alone. That graph is the 2^N object;
a SCALABLE soft-certifier needs structured 2-colourings c(s) checkable per-term. The certifier carries
three: LINEAR c(s)=<phi,s> (the chiral K), EXCITATION-2 c(s)=floor(n/2) mod 2 (pure Δn=±2 pairing) and
PARITY c(s)=n mod 2 (every term odd k_xy), each gated to one Klein cell. This scout maps the whole family
on small N: for each soft H it builds the actual basis-graph and tests which structured colourings 2-colour it --
    LIN     : some linear <phi,s>            (handles bipartite flip-value graphs / the chiral K)
    PAR     : n mod 2, the linear one with phi = 1...1  (handles all-edges-odd-Δn, i.e. every term odd k_xy)
    PAIR    : floor(n/2) mod 2                (handles pure Δn=±2 pairings)
    LIN+PAIR: <phi,s> XOR (floor(n/2) mod 2)
-- and fails if a soft case of the battery has a bipartite basis-graph that NO structured colouring
2-colours, or if one 2-colours a HARD case (a check of the battery, not a theorem: XZ + ZXZ and
XX - YY + ZXX - ZYY are hard and 2-coloured, both outside it).
"""
from __future__ import annotations

import sys
from collections import deque
from pathlib import Path

import numpy as np

if sys.platform == "win32":
    try: sys.stdout.reconfigure(encoding="utf-8")
    except Exception: pass

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
from framework.pauli import _build_bilinear
from framework.lindblad import lindbladian_z_dephasing, palindrome_residual

def popcount(x): return bin(x).count("1")

def spectral_verdict(N, bonds, bilinear, gamma=0.05, op_tol=1e-10, spec_tol=1e-6):
    H = _build_bilinear(N, bonds, bilinear)
    L = lindbladian_z_dephasing(H, [gamma] * N); sigma = N * gamma
    if np.linalg.norm(palindrome_residual(L, sigma, N)) < op_tol: return 'truly'
    ev = np.linalg.eigvals(L); used = np.zeros(len(ev), bool); mx = 0.0
    for i in range(len(ev)):
        if used[i]: continue
        d = np.abs(ev - (-ev[i] - 2 * sigma)); d[used] = np.inf
        j = int(np.argmin(d)); used[i] = True
        if j != i: used[j] = True
        mx = max(mx, float(d[j]))
    return 'soft' if mx < spec_tol else 'hard'

def basis_edges(N, bonds, bilinear):
    H = _build_bilinear(N, bonds, bilinear); d = 1 << N
    A = np.abs(H) > 1e-12
    return [(i, j) for i in range(d) for j in range(i + 1, d) if A[i, j]]

def is_bipartite(N, edges):
    adj = {i: [] for i in range(1 << N)}
    for i, j in edges: adj[i].append(j); adj[j].append(i)
    col = {}
    for s in range(1 << N):
        if s in col: continue
        col[s] = 0; q = deque([s])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v not in col: col[v] = col[u] ^ 1; q.append(v)
                elif col[v] == col[u]: return False
    return True

def colours_with(N, edges, c):
    return all(c(i) != c(j) for i, j in edges)

def which_structured(N, edges):
    """Return the list of structured colourings that 2-colour these edges."""
    out = []
    lin = [phi for phi in range(1 << N) if colours_with(N, edges, lambda s, p=phi: popcount(p & s) & 1)]
    if lin: out.append("LIN")
    if colours_with(N, edges, lambda s: popcount(s) & 1): out.append("PAR")
    if colours_with(N, edges, lambda s: (popcount(s) // 2) & 1): out.append("PAIR")
    if any(colours_with(N, edges, lambda s, p=phi: (popcount(p & s) & 1) ^ ((popcount(s) // 2) & 1)) for phi in range(1 << N)):
        out.append("LIN+PAIR")
    return out


def main():
    print("=" * 90)
    print("Door 2: which structured basis-graph 2-colourings cover which soft Hamiltonians?")
    print("=" * 90)
    chain = (4, [(0, 1), (1, 2), (2, 3)])
    triangle = (3, [(0, 1), (1, 2), (0, 2)])          # on its three sites: an idle site would enter n
    battery = [
        ("chain", chain, "XY+YX  pair",   [('X','Y',1.), ('Y','X',1.)]),
        ("chain", chain, "XZ+ZX  odd-flip",[('X','Z',1.), ('Z','X',1.)]),
        ("chain", chain, "XY-YX  hop",     [('X','Y',1.), ('Y','X',-1.)]),
        ("chain", chain, "XY     pair+hop",[('X','Y',1.)]),
        ("chain", chain, "XZ     1-flip",  [('X','Z',1.)]),
        ("chain", chain, "all-odd 4-term", [('X','Z',1.), ('Z','X',1.), ('Y','Z',1.), ('Z','Y',1.)]),
        ("chain", chain, "pair+odd mix",   [('X','Y',1.), ('Y','X',1.), ('X','Z',1.), ('Z','X',1.)]),
        ("tri",   triangle, "XY+YX pair",  [('X','Y',1.), ('Y','X',1.)]),
        ("tri",   triangle, "XZ+ZX odd",   [('X','Z',1.), ('Z','X',1.)]),
        ("tri",   triangle, "XZ     1-flip",[('X','Z',1.)]),
        ("tri",   triangle, "XY-YX hop",   [('X','Y',1.), ('Y','X',-1.)]),
        ("tri",   triangle, "XY    hard",  [('X','Y',1.)]),
        ("tri",   triangle, "all-odd 4-term",[('X','Z',1.), ('Z','X',1.), ('Y','Z',1.), ('Z','Y',1.)]),
        ("tri",   triangle, "pair+odd mix", [('X','Y',1.), ('Y','X',1.), ('X','Z',1.), ('Z','X',1.)]),
    ]
    print(f"\n  {'graph':<5} {'H':<16} {'spectral':<8} {'bipartite':<10} {'structured colourings'}")
    print("  " + "-" * 80)
    seen = {}
    for glabel, (N, bonds), hlabel, bil in battery:
        sp = spectral_verdict(N, bonds, bil)
        edges = basis_edges(N, bonds, bil)
        bip = is_bipartite(N, edges)
        cols = which_structured(N, edges)
        assert bip or not cols, (glabel, hlabel, cols)      # a colouring found is a colouring
        assert not (sp == 'hard' and cols), ("a structured colouring on a hard graph", glabel, hlabel, cols)
        assert not (sp == 'soft' and bip and not cols), ("bipartite, no structured colouring", glabel, hlabel)
        seen[glabel, hlabel] = sp, cols
        print(f"  {glabel:<5} {hlabel:<16} {sp:<8} {('yes' if bip else 'NO'):<10} {','.join(cols) if cols else '-'}")

    # what the lines below read off the table
    for row in (("chain", "XZ+ZX  odd-flip"), ("chain", "XZ     1-flip"), ("tri", "XZ+ZX odd"), ("tri", "XZ     1-flip")):
        assert seen[row][0] == 'soft' and "PAR" in seen[row][1], (row, seen[row])
    assert seen["tri", "pair+odd mix"] == ('soft', ["LIN+PAIR"]), seen["tri", "pair+odd mix"]
    assert seen["chain", "pair+odd mix"][0] == 'hard', seen["chain", "pair+odd mix"]
    print("\n  no structured colouring on a hard graph, and one for every soft case with a bipartite graph.")
    print("  reading: PAR (n mod 2) covers the all-odd-k_xy cases (XZ+ZX, XZ) on the chain and on the")
    print("  frustrated triangle alike -- the third scalable strategy. The pair + odd mix, hard on the chain,")
    print("  is soft on the triangle, and there LIN+PAIR alone colours it, which the certifier does not try.")


if __name__ == "__main__":
    main()
