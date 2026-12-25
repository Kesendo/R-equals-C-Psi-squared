#!/usr/bin/env python3
"""The 42 windowed k = 3 pairs of equal Y parity in the diagonal cell at the rate the repository classifies at:
gamma_0 = 0.05, J = 1, N = 4 and N = 5 (PROOF_F103 section 7.6). Is this rate an accidental restoration for any hard pair?

The two sides come by different routes. The CLASS is read off the masks, with no spectrum and no rate: a pair
is soft when some set of sites meets every placed X/Y mask in an odd number of sites, and hard when none does
(PROOF_F103 sections 7.1 and 7.3). The BREAK is read off the computed eigenvalues, on two measures of the
distance between spec(L) and its mirror image -spec(L) - 2 sigma:
  bottleneck  the smallest e for which some one-to-one pairing moves no eigenvalue by more than e
              (framework.diagnostics.f77_trichotomy.spectrum_pairing_error, what classify_pauli_pair thresholds);
  OT          the largest distance in the pairing of least total distance (section 7.6's A(gamma)), never smaller.
Each class is held to the measure that is harder on it: a hard pair must show its break on the bottleneck, a
soft pair must close on OT. At N = 5 each word stands on three windows, at N = 4 on two; the classes agree.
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
from framework.diagnostics.f77_trichotomy import spectrum_pairing_error
from framework.lindblad import lindbladian_pauli_dephasing
from framework.pauli import _build_kbody_chain

GAMMA = 0.05
TOL = 1e-6


def cell_pairs(k=3):
    terms = [t for t in product("IXYZ", repeat=k)
             if fw.klein_index(t) == (0, 1) and any(c in "XY" for c in t)]
    y = lambda t: t.count("Y") % 2
    return [(a, b) for a, b in combinations_with_replacement(terms, 2) if y(a) == y(b)]


def soft_by_masks(pair, N):
    """Some set of sites that meets every placed X/Y mask in an odd number of sites."""
    masks = {sum(1 << (l + j) for j, c in enumerate(t) if c in "XY") for t in pair for l in range(N - len(t) + 1)}
    return any(all(bin(s & m).count("1") % 2 for m in masks) for s in range(2 ** N))


def breaks(pair, N):
    H = _build_kbody_chain(N, [tuple(t) + (1.0,) for t in pair])
    ev = np.linalg.eigvals(lindbladian_pauli_dephasing(H, [GAMMA] * N, dephase_letter="Z"))
    cost = np.abs(ev[:, None] + ev[None, :] + 2 * N * GAMMA)
    r, c = linear_sum_assignment(cost)
    return spectrum_pairing_error(ev, N * GAMMA), float(cost[r, c].max())


def run(N):
    rows = [("".join(a) + "+" + "".join(b), soft_by_masks((a, b), N), *breaks((a, b), N)) for a, b in cell_pairs()]
    hard = [r for r in rows if not r[1]]
    soft = [r for r in rows if r[1]]
    print(f"\n===== N={N}, gamma_0={GAMMA}, J=1.0  (k=3 windowed diagonal cell) =====")
    print(f"  by the masks: hard={len(hard)}  soft={len(soft)}")
    assert (len(hard), len(soft)) == (16, 26), (N, len(hard), len(soft))
    assert all(ot >= bottleneck for _, _, bottleneck, ot in rows), (N, "OT below the bottleneck")
    print(f"  {'pair':16s} {'bottleneck':>11s} {'OT':>10s}")
    for lab, _, bottleneck, ot in hard:
        print(f"  {lab:16s} {bottleneck:11.3e} {ot:10.3e}{'' if bottleneck > TOL else '  <-- hard and not broken'}")
    least = min(hard, key=lambda r: r[2])
    least_ot = min(hard, key=lambda r: r[3])
    worst = max(soft, key=lambda r: r[3])
    print(f"  --- hard: smallest break {least[2]:.3e} on the bottleneck ({least[0]}), {least_ot[3]:.3e} on OT ({least_ot[0]})")
    print(f"  --- soft: largest OT distance {worst[3]:.3e} ({worst[0]})")
    return least[2] > TOL and worst[3] < TOL


def main():
    ok = [run(4), run(5)]
    print()
    if not all(ok):
        print("FAIL: a class read off the masks does not show in the spectrum at gamma_0 = 0.05")
        sys.exit(1)
    print("PASS: at gamma_0 = 0.05, J = 1 every pair the masks call hard is broken and every one they call soft")
    print("  is closed, at N = 4 and N = 5; the rate is no accidental restoration for any hard pair.")


if __name__ == "__main__":
    main()
