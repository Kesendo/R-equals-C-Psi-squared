#!/usr/bin/env python3
"""Door 2: the soft case no strategy of the certifier colours, XY+YX+XZ+ZX on a triangle (scout, 2026-06-05).

Neither a linear colouring nor one of the two excitation gradings, n mod 2 and floor(n/2) mod 2, 2-colours its
basis-state graph. This script (1) re-verifies that it is soft and its graph bipartite (the Z-sign
cancellations make the actual edge set sparser than the naive flip-mask set, so this needs checking); (2)
extracts the 2-colouring c(s), one up to a swap since the graph is connected, computes its GF(2) algebraic normal
form (ANF) DEGREE (degree 1 = linear, 2 = quadratic, 3 = cubic, ...) and names it: the sum of the two gradings,
n + floor(n/2) mod 2, which is 0, 1, 1, 0 at n = 0, 1, 2, 3. A control on two more graphs: on K4 and on the
5-cycle the same H is hard and its graph has no 2-colouring.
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

def spectral_verdict(N, bonds, bil, gamma=0.05, op_tol=1e-10, spec_tol=1e-6):
    H = _build_bilinear(N, bonds, bil); L = lindbladian_z_dephasing(H, [gamma]*N); sg = N*gamma
    if np.linalg.norm(palindrome_residual(L, sg, N)) < op_tol: return 'truly'
    ev = np.linalg.eigvals(L); used = np.zeros(len(ev), bool); mx = 0.
    for i in range(len(ev)):
        if used[i]: continue
        d = np.abs(ev-(-ev[i]-2*sg)); d[used]=np.inf; j=int(np.argmin(d)); used[i]=True
        if j!=i: used[j]=True
        mx=max(mx, float(d[j]))
    return 'soft' if mx<spec_tol else 'hard'

def basis_adj(N, bonds, bil):
    H = _build_bilinear(N, bonds, bil); d = 1<<N
    A = np.abs(H) > 1e-12
    adj = {i: [j for j in range(d) if j!=i and A[i,j]] for i in range(d)}
    return adj, d

def colour(adj, d):
    """BFS 2-colour; return (bipartite, colour dict, #components)."""
    col = {}; comps = 0; bipartite = True
    for s in range(d):
        if s in col: continue
        comps += 1; col[s]=0; q=deque([s])
        while q:
            u=q.popleft()
            for v in adj[u]:
                if v not in col: col[v]=col[u]^1; q.append(v)
                elif col[v]==col[u]: bipartite = False
    return bipartite, (col if bipartite else None), comps

def anf_degree(N, col):
    """GF(2) ANF degree of the colouring c (defined on 2^N states)."""
    d = 1<<N
    c = [col[s] for s in range(d)]
    # Mobius (zeta) transform over the subset lattice: a_T = XOR_{u subset of T} c[u]
    a = c[:]
    for i in range(N):
        for s in range(d):
            if s & (1<<i):
                a[s] ^= a[s ^ (1<<i)]
    deg = max((popcount(s) for s in range(d) if a[s]), default=0)
    nterms = sum(a)
    return deg, nterms


def main():
    print("="*84)
    print("Door 2: XY+YX+XZ+ZX on three graphs, and the 2-colouring of the soft one")
    print("="*84)
    cases = [
        ("triangle K3",      3, [(0,1),(1,2),(0,2)], 'soft'),
        ("K4",               4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)], 'hard'),
        ("5-cycle",          5, [(0,1),(1,2),(2,3),(3,4),(4,0)], 'hard'),
    ]
    bil = [('X','Y',1.), ('Y','X',1.), ('X','Z',1.), ('Z','X',1.)]   # XY+YX + XZ+ZX
    for glabel, N, bonds, expected in cases:
        sp = spectral_verdict(N, bonds, bil)
        adj, d = basis_adj(N, bonds, bil)
        nedges = sum(len(v) for v in adj.values())//2
        bip, col, comps = colour(adj, d)
        print(f"\n  {glabel} (N={N}):  spectral={sp}  basis-edges={nedges}  components={comps}  bipartite={bip}")
        assert sp == expected and bip == (sp == 'soft') and comps == 1, (glabel, sp, bip, comps)
        if bip:
            deg, nterms = anf_degree(N, col)
            print(f"    2-colouring ANF: degree={deg}  (#monomials={nterms})  "
                  f"[1=linear, 2=quadratic, 3=cubic, ...; N={N} so max possible deg={N}]")
            grade = {n: {col[s] for s in range(d) if popcount(s) == n} for n in range(N + 1)}
            print(f"    the colour at n = 0..{N}: " + ", ".join("/".join(map(str, sorted(c))) for c in grade.values())
                  + "  = n + floor(n/2) mod 2")
            assert deg == 2 and all(c == {(n + n // 2) % 2} for n, c in grade.items()), (deg, grade)

    print("\n  reading: the sum of the certifier's two excitation gradings colours the triangle, where neither of")
    print("  them does. On K4 and on the 5-cycle there is nothing to colour: hard, and no 2-colouring exists.")


if __name__ == "__main__":
    main()
