#!/usr/bin/env python3
"""Door 2a thread: does geometric frustration make a two-letter bond word hard? (scout, 2026-06-05).

On the triangle and on the 5-cycle the flip-masks of the bonds close an odd 𝔽₂-relation, the condition that
means HARD for two templates of the diagonal cell on the chain. This scout classifies every single bond word there, and the
symmetric and antisymmetric sums. XY, YX and XY-YX are hard on both graphs, so frustration can make a word of
two letters hard; XY+YX is soft on both, under the same masks, so the masks alone do not decide off the chain.
In the diagonal cell the basis-state graph does (f87_door2a_basis_graph.py, PROOF_F103 section 7.12): XY+YX
moves two excitations at a time and keeps it 2-colourable.
"""
from __future__ import annotations

import sys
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


def spectral_verdict(N, bonds, bilinear, gamma=0.05, op_tol=1e-10, spec_tol=1e-6):
    H = _build_bilinear(N, bonds, bilinear)
    L = lindbladian_z_dephasing(H, [gamma] * N)
    sigma = N * gamma
    M = palindrome_residual(L, sigma, N)
    if np.linalg.norm(M) < op_tol:
        return 'truly'
    ev = np.linalg.eigvals(L)
    used = np.zeros(len(ev), dtype=bool); max_err = 0.0
    for i in range(len(ev)):
        if used[i]: continue
        d = np.abs(ev - (-ev[i] - 2 * sigma)); d[used] = np.inf
        j = int(np.argmin(d)); used[i] = True
        if j != i: used[j] = True
        max_err = max(max_err, float(d[j]))
    return 'soft' if max_err < spec_tol else 'hard'


def main():
    print("=" * 80)
    print("Door 2a thread: which two-letter bond words are HARD on a frustrated graph?")
    print("=" * 80)
    letters = "XYZ"
    triangle = (3, [(0, 1), (1, 2), (0, 2)])
    cycle5 = (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)])

    for glabel, (N, bonds) in [("triangle K3", triangle), ("5-cycle", cycle5)]:
        print(f"\n  {glabel}:")
        verdicts = {}
        # all 9 single bond terms
        for a, b in product(letters, letters):
            v = spectral_verdict(N, bonds, [(a, b, 1.0)])
            verdicts.setdefault(v, []).append(a + b)
        # symmetric and antisymmetric combos of distinct pairs
        for a, b in [("X", "Y"), ("X", "Z"), ("Y", "Z")]:
            vs = spectral_verdict(N, bonds, [(a, b, 1.0), (b, a, 1.0)])
            va = spectral_verdict(N, bonds, [(a, b, 1.0), (b, a, -1.0)])
            verdicts.setdefault(vs, []).append(f"{a}{b}+{b}{a}")
            verdicts.setdefault(va, []).append(f"{a}{b}-{b}{a}")
        # the full Heisenberg + XY model
        verdicts.setdefault(spectral_verdict(N, bonds, [('X','X',1.),('Y','Y',1.),('Z','Z',1.)]), []).append("Heisenberg")
        for v in ("truly", "soft", "hard"):
            items = verdicts.get(v, [])
            print(f"    {v:<6}: {len(items):>2}  {', '.join(items)}")
        assert verdicts["hard"] == ["XY", "YX", "XY-YX"] and "XY+YX" in verdicts["soft"], verdicts

    print("\n  reading: XY, YX and XY-YX are hard on both graphs, so frustration can make a bond word hard;")
    print("  XY+YX has the same flip-masks and is soft, so off the chain the masks alone do not decide.")


if __name__ == "__main__":
    main()
