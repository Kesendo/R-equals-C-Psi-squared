"""The singular values of M for the six two-letter words that are not truly, against the closed form of F80, N = 3..6.

One word on every bond of a chain, a star or a ring, Z-dephasing on every site. With E the levels of H
(docs/proofs/PROOF_F80_BLOCH_SIGNWALK.md, the structural identity):

    (X,Y), (Y,X), (X,Z), (Z,X):   the singular values are 2|E|, every level 2^N times
    (Y,Z), (Z,Y):                 the singular values are 2|E - E'|, every pair of levels once

Each list is compared with its closed form entry by entry, within 64 ulp of the largest singular value. The words of one line then
have the same list, since the four Hamiltonians share their levels: one turn of all sites takes X to P and Y to Q.

The table written to simulations/results/pi2_odd_universality_sweep/sweep_results.csv holds the distinct values, to four decimals,
with their counts.

Run from repo root: python simulations/pi2_odd_universality_data_sweep.py [largest N]   (N = 5: under a minute)
"""
from __future__ import annotations

import sys
sys.path.insert(0, 'simulations')
import numpy as np
import time
from pathlib import Path

from framework.pauli import _build_bilinear
from framework.lindblad import lindbladian_z_dephasing, palindrome_residual


def chain_bonds(N): return [(i, i + 1) for i in range(N - 1)]
def star_bonds(N): return [(0, i) for i in range(1, N)]
def ring_bonds(N): return chain_bonds(N) + [(N - 1, 0)]


def singular_values(H, N, gamma=1.0):
    return np.linalg.svd(palindrome_residual(lindbladian_z_dephasing(H, [gamma] * N), N * gamma, N), compute_uv=False)


def closed_form(H, N, parity):
    """The predicted singular values, largest first."""
    E = np.linalg.eigvalsh(H)
    values = np.repeat(2 * np.abs(E), 2 ** N) if parity == 'odd' else 2 * np.abs(E[:, None] - E[None, :]).ravel()
    return np.sort(values)[::-1]


def cluster_svs(svs, tol=1e-6):
    out = []
    for s in svs:
        placed = False
        for i, (v, c) in enumerate(out):
            if abs(s - v) < tol:
                out[i] = (v, c + 1); placed = True; break
        if not placed:
            out.append((s, 1))
    return sorted(out, key=lambda x: -x[0])


def main():
    words = [('odd', [('X', 'Y'), ('X', 'Z'), ('Y', 'X'), ('Z', 'X')]), ('even', [('Y', 'Z'), ('Z', 'Y')])]
    N_max = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    rows, worst = [], 0.0

    for N in range(3, N_max + 1):
        for topo_name, topo_func in (('chain', chain_bonds), ('star', star_bonds), ('ring', ring_bonds)):
            bonds = topo_func(N)
            print(f"--- N={N}, topology={topo_name}, {len(bonds)} bonds ---")
            for parity, pairs in words:
                for (P, Q) in pairs:
                    t0 = time.time()
                    H = _build_bilinear(N, bonds, [(P, Q, 1.0)])
                    svs = singular_values(H, N)
                    off = float(np.abs(svs - closed_form(H, N, parity)).max() / (svs[0] * np.finfo(float).eps))
                    assert off < 64, f"({P},{Q}) on the {topo_name}, N={N}: {off:.3g} ulp of the largest value off the closed form"
                    worst = max(worst, off)
                    cl = cluster_svs(svs)
                    cluster_str = ', '.join(f'({v:.4f},{m})' for v, m in cl)
                    rows.append(f"{N},{topo_name},{P},{Q},{parity},{len(cl)},{cl[0][0]:.6f},{float((svs ** 2).sum()):.4f},"
                                f"\"{cluster_str}\"\n")
                    print(f"  ({P},{Q}) {parity}: {cluster_str} ({time.time() - t0:.1f}s, {off:.1f} ulp off)")
            print()

    print(f"{len(rows)} lists, each equal to its closed form; the largest difference is {worst:.1f} ulp of the largest value")
    if N_max == 6:
        out_dir = Path('simulations/results/pi2_odd_universality_sweep')
        out_dir.mkdir(parents=True, exist_ok=True)
        with open(out_dir / 'sweep_results.csv', 'w', encoding='utf-8') as f:
            f.write('N,topology,P,Q,parity,num_distinct,max_sv,frob_sq,cluster\n')
            f.writelines(rows)
        print(f"Written: {out_dir / 'sweep_results.csv'}")


if __name__ == '__main__':
    main()
