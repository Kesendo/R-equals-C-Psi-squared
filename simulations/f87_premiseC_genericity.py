#!/usr/bin/env python3
"""ATTACK #3 (genericity) + #4 (higher-order healing): could a HARD pair be
spec-EXACT at some isolated gamma>0?

The proof's analyticity step: Delta(x;gamma) = char_L(x;gamma) - char_{-L-2sigma}(x;gamma)
has coefficients polynomial in gamma (L is affine in gamma), so Delta != 0 (identically)
=> Delta vanishes on only finitely many gamma. The first-order c != 0 shows the spectra
split at small gamma; the claim is then "hard for all but finitely many gamma, and the
physical/test gamma is generic (not an accidental root)".

The hole to realise: a hard pair (c != 0) that is nonetheless spec-EXACT at some isolated
gamma_0 > 0 (an accidental coincidence of the two spectra AS SETS, i.e. a genuine root of
Delta). PROOF_F103 §7.3 excludes it at every gamma > 0; this sweep looks at the 16 hard
windowed pairs of equal Y parity at N=4 directly.

The break measure is the distance of the two multisets, A(gamma) = max optimal-assignment
|lambda - (-lambda-2sigma)|, zero iff they coincide.

Sweep: all 16 hard windowed pairs (N=4, Z), fine deterministic grid + 300 random gammas in
(0,2], + eight fixed test gammas, 1.0, 0.5, 0.1 and 0.05 among them. It fails if ANY hard pair's
set-distance dips below 1e-6 at any gamma>1e-3. (Some ten minutes.)
"""
from __future__ import annotations
import sys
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
from framework.lindblad import lindbladian_pauli_dephasing
from framework.pauli import _build_kbody_chain

DIAG = {"I", "Z"}


def set_distance(L, sig):
    """The distance of the multisets spec(L) and spec(-L-2sigma): the largest gap of the optimal
    assignment. (An element-wise compare of the two sorted lists is no distance of the sets: they are
    two different spectra, and dense regions misalign.)"""
    ev = np.linalg.eigvals(L)
    cost = np.abs(ev[:, None] + ev[None, :] + 2 * sig)
    r, c = linear_sum_assignment(cost)
    return float(cost[r, c].max())


def main():
    N, k = 4, 3
    chain = fw.ChainSystem(N=N)
    terms = [t for t in product("IXYZ", repeat=k)
             if not all(L == "I" for L in t) and fw.klein_index(t) == (0, 1)
             and any(L not in DIAG for L in t)]
    pairs = []
    for t1, t2 in combinations_with_replacement(terms, 2):
        if (sum(c == "Y" for c in t1) % 2) != (sum(c == "Y" for c in t2) % 2):
            continue
        cls = fw.classify_pauli_pair(chain, [t1, t2], dephase_letter="Z")
        if cls == "hard":
            pairs.append((t1, t2))
    print(f"hard windowed pairs (N=4, Z): {len(pairs)}")
    assert len(pairs) == 16, len(pairs)

    rng = np.random.default_rng(20260604)
    fine = list(np.linspace(0.005, 2.0, 400))
    rand = list(rng.uniform(1e-3, 2.0, 300))
    physical = [1.0, 0.5, 0.25, 0.1, 0.05, 0.075, 2.0, 1.5]
    gammas = sorted(set(fine + rand + physical))

    SET_TOL = 1e-6
    closest = (np.inf, None, None)
    suspicious = []  # (pair, gamma, set distance)
    for (t1, t2) in pairs:
        lab = "".join(t1) + "+" + "".join(t2)
        H = _build_kbody_chain(N, [tuple(t1) + (1.0,), tuple(t2) + (1.0,)])
        dist = [(set_distance(lindbladian_pauli_dephasing(H, [g] * N, dephase_letter="Z"), N * g), g) for g in gammas]
        suspicious += [(lab, g, sd) for sd, g in dist if sd < SET_TOL and g > 1e-3]
        local_min, local_at = min(dist)
        closest = min(closest, (local_min, local_at, lab))
        # report each pair's closest approach to spec-exact
        print(f"  {lab:14s}  min set-distance over sweep = {local_min:.4e}  at gamma={local_at:.4f}", flush=True)

    print()
    print(f"GLOBAL min set-distance over all hard pairs & all gamma: {closest[0]:.4e}")
    print(f"  achieved by {closest[2]} at gamma={closest[1]:.5f}")
    print(f"Suspicious (set-distance < {SET_TOL} at gamma>1e-3): {len(suspicious)}")
    for lab, g, sd in suspicious[:20]:
        print(f"    {lab:14s} gamma={g:.5f}  setdist={sd:.2e}")

    if not suspicious:
        print("\nVERDICT(attack #3/#4): NO hard pair spec-exact anywhere on the dense+random sweep.")
        print("  The closest any hard pair comes to spec-restoration is the GLOBAL min above.")
    else:
        print("\nVERDICT(attack #3/#4): POTENTIAL HOLE -- a hard pair approaches spec-exact; inspect above.")
        sys.exit(1)


if __name__ == "__main__":
    main()
