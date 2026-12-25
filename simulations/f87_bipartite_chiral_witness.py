#!/usr/bin/env python3
"""Computational witness for the F87 diagonal-cell bipartite mechanism.

For a diagonal-cell pair, soft <=> H's hopping graph (in the dephasing letter's eigenbasis)
is bipartite, i.e. a chiral K (diagonal there, KHK=-H) exists. Proof of bipartite => soft,
link by link (rho H is I(x)H^T here, H rho is H(x)I). Under Z dephasing the words of a cell pair
hold an odd number of Z's and an even number of Y's, or the other way round:

                               odd in Z                     odd in Y
  link 1 (F80's one line)      M = +2i (I(x)H^T)            M = -2i (H(x)I)         M := Pi L Pi^-1 + L + 2sigma
  so                           Pi L Pi^-1 + 2sigma = +i{H,.} - D    or    -i{H,.} - D
  link 2                       KHK = -H
  link 3 (chiral mirror)       W = I(x)K                    W = K(x)I               W (Pi L Pi^-1 + 2sigma) W = -L
  => Spec(L) = Spec(Pi L Pi^-1) = Spec(-L-2sigma) : SOFT.

For a hard pair, K does not exist (odd hopping cycle or a lifted diagonal), and
Spec(L) != Spec(-L-2sigma) (optimal lambda<->-lambda-2sigma matching leaves a finite residual).
The links are compared exactly, at rate 1/4, where every entry is a binary fraction; the spectra
are read at gamma_0.
"""
from __future__ import annotations
import sys
from collections import deque
from pathlib import Path

import numpy as np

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
from framework.pauli import _build_kbody_chain, _vec_to_pauli_basis_transform
from framework.symmetry import build_pi_full


def two_coloring(H, tol=1e-9):
    """Return diag(+-1) K with KHK=-H if H's hopping graph is bipartite (zero diagonal),
    else None."""
    d = H.shape[0]
    if np.max(np.abs(np.diag(H))) > tol:
        return None
    adj = [np.where(np.abs(H[a]) > tol)[0] for a in range(d)]
    color = {}
    for s in range(d):
        if s in color:
            continue
        color[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v == u:
                    continue
                if v not in color:
                    color[v] = color[u] ^ 1
                    q.append(v)
                elif color[v] == color[u]:
                    return None
    return np.diag([1.0 if color[a] == 0 else -1.0 for a in range(d)]).astype(complex)


def marginal_diffs(L, Sigma):
    """(Re-marginal symmetric about -sigma, Im-marginal symmetric about 0) diffs.

    Im always pairs (Lindbladian spectrum is conjugation-closed). The Re marginal (decay
    rates) no longer pairs about -sigma for the hard pairs shown here; not every hard pair
    shows it there (PROOF_F103 §7.3)."""
    ev = np.linalg.eigvals(L)
    re_diff = float(np.max(np.abs(np.sort(ev.real) - np.sort(-2 * Sigma - ev.real))))
    im_diff = float(np.max(np.abs(np.sort(ev.imag) - np.sort(-ev.imag))))
    return re_diff, im_diff


def links(pair, H, K, N):
    """Links 1 to 3 as matrix equations, exact. Link 3 is None where there is no K."""
    d, rate = 2 ** N, 0.25
    Id = np.eye(d)
    L = lindbladian_pauli_dephasing(H, [rate] * N, dephase_letter='Z')
    T = _vec_to_pauli_basis_transform(N, order='C')         # row stacking, as L
    Pi = T @ build_pi_full(N, 'Z') @ T.conj().T / d
    image = Pi @ L @ Pi.conj().T + 2 * N * rate * np.eye(d * d)
    odd_in_y = {t.count('Y') % 2 for t in pair}
    assert len(odd_in_y) == 1, "the two terms of a cell pair share the parity of their Y's"
    if odd_in_y == {1}:
        M, W = -2j * np.kron(H, Id), None if K is None else np.kron(K, Id)
    else:
        M, W = 2j * np.kron(Id, H.T), None if K is None else np.kron(Id, K)
    return (odd_in_y == {1}, np.array_equal(image + L, M),
            None if K is None else np.array_equal(K @ H @ K, -H),
            None if K is None else np.array_equal(W @ image @ W, -L))


def witness(label, pair, soft, N=4):
    g0 = fw.ChainSystem(N=N).gamma_0
    Sigma = N * g0
    H = _build_kbody_chain(N, [tuple(t) + (1.0,) for t in pair])
    L = lindbladian_pauli_dephasing(H, [g0] * N, dephase_letter='Z')
    K = two_coloring(H)
    on_left, link1, link2, link3 = links(pair, H, K, N)

    print(f"{label}:")
    print(f"   link1  M = {'-2i(H(x)I)  ' if on_left else '+2i(I(x)H^T)'}                      : {link1}")
    if K is None:
        print("   link2  chiral K with KHK = -H                 : DOES NOT EXIST")
    else:
        print(f"   link2  KHK = -H                               : {link2}")
        print(f"   link3  {'K(x)I' if on_left else 'I(x)K'} takes Pi L Pi^-1 + 2sigma to -L  : {link3}")
    re_diff, im_diff = marginal_diffs(L, Sigma)
    residual = spectrum_pairing_error(np.linalg.eigvals(L), Sigma)
    print(f"   marginals   Re about -sigma diff = {re_diff:.3e}   Im about 0 diff = {im_diff:.3e}")
    print(f"   conclusion  optimal |lambda<->-lambda-2s| residual = {residual:.3e}")
    print()
    # an unpaired spectrum misses by the order of the rate, a paired one by rounding
    return bool(link1 and (link2 and link3 and residual < 1e-6 * g0 if soft else K is None and residual > g0))


def main():
    ok = [
        witness("SOFT  XXZ+ZXX (bipartite, odd in Z)", [('X', 'X', 'Z'), ('Z', 'X', 'X')], True),
        witness("SOFT  XYI+YXI (bipartite, odd in Y)", [('X', 'Y', 'I'), ('Y', 'X', 'I')], True),
        witness("HARD  XXZ+XZX (odd cycle)", [('X', 'X', 'Z'), ('X', 'Z', 'X')], False),
        witness("HARD  ZZZ+XXZ (pure-D template lifts diagonal)", [('Z', 'Z', 'Z'), ('X', 'X', 'Z')], False),
    ]
    print("ALL PASS" if all(ok) else f"{ok.count(False)} FAILED")
    return 0 if all(ok) else 1


if __name__ == "__main__":
    sys.exit(main())
