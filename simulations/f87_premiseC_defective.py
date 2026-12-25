#!/usr/bin/env python3
"""The soft pairs whose computed spectrum misses its mirror at gamma = 1: a loss of digits (attack #5, final).

At gamma=1 a few SOFT pairs have a DEFECTIVE L (f87_specB_defective.py finds the Jordan blocks in integers), and
eigvals returns a spec-pairing 'break' of ~1e-5. The pairing itself is not in question there: the chiral K has
KHK = -H, which carries it at every gamma (f87_premiseC_softK.py). Two looks at the number eigvals returns:

  (A) move gamma off 1.0 by 1e-4: the 'break' collapses to ~1e-11, L being diagonalizable again (the matrix V of
      its eigenvectors has cond(V) far below 1/eps).
  (B) 21 gammas in [0.99, 1.01]: the 'break' stands at gamma = 1 alone.
"""
from __future__ import annotations
import sys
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
from framework.lindblad import lindbladian_pauli_dephasing
from framework.pauli import _build_kbody_chain


def spec_break(L, sig):
    ev = np.linalg.eigvals(L)
    cost = np.abs(ev[:, None] + ev[None, :] + 2 * sig)
    r, c = linear_sum_assignment(cost)
    return float(cost[r, c].max())


def cond_V(L):
    """The condition number of the matrix of L's eigenvectors."""
    return float(np.linalg.cond(np.linalg.eig(L)[1]))


def main():
    N = 4
    broken = ("XXZ+ZYY", "YYZ+ZXX")          # the two whose spectra miss at gamma = 1; the third keeps more digits
    print("Soft pairs with a defective L at gamma=1: is the 'break' of the computed spectrum a point?")
    print(f"{'pair':14s} {'gamma':>9s} {'cond(V)':>11s} {'spec_break':>11s}")
    for lab in broken + ("IXY+XYI",):
        H = _build_kbody_chain(N, [tuple(t) + (1.0,) for t in lab.split("+")])
        for g in [1.0, 1.0 + 1e-4, 1.0 - 1e-4, 0.999, 1.05]:
            L = lindbladian_pauli_dephasing(H, [g] * N, dephase_letter="Z")
            b, cond = spec_break(L, N * g), cond_V(L)
            print(f"{lab:14s} {g:9.5f} {cond:11.3e} {b:11.3e}")
            assert (b > 1e-6) == (g == 1.0 and lab in broken), (lab, g, b)
            assert g == 1.0 or cond < 1e8, (lab, g, cond)
        print()

    # (B) gamma scan around 1.0 for XXZ+ZYY
    lab = broken[0]
    H = _build_kbody_chain(N, [tuple(t) + (1.0,) for t in lab.split("+")])
    gs = [1.0 + j / 1000 for j in range(-10, 11)]
    breaks = [spec_break(lindbladian_pauli_dephasing(H, [g] * N, dephase_letter="Z"), N * g) for g in gs]
    off = [b for g, b in zip(gs, breaks) if g != 1.0]
    print(f"{lab}: spec_break over 21 gammas in [0.99, 1.01]:")
    print(f"   at gamma=1.0: {breaks[10]:.3e}")
    print(f"   off it, largest: {max(off):.3e}   median: {np.median(off):.3e}")
    assert len(off) == 20 and max(off) < 1e-6 < breaks[10], (max(off), breaks[10])
    print()
    print("VERDICT: the 'break' stands at gamma=1 alone, where L is defective and eigvals loses digits.")


if __name__ == "__main__":
    main()
