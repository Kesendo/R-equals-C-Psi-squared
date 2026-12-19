"""Second route and readings for the component spectrum of the open XY chain under Z dephasing.

The spectrum comes from `rcpsi block-spectrum --refine spin4 --out file.csv`
(compute/RCPsiSquared.Core/BlockSpectrum/XyChainSpin4Spectrum.cs): one row per eigenvalue of each
component (j_eta, j_spin), without its multiplicity. This script reads such a file (plain or
gzipped, .csv.gz) and

  1. compares the power sums  sum_c mult_c sum_i lambda_i^k,  k = 1..4,  with the traces
     sum over the joint-popcount blocks of tr(L_b^k), computed from sparse blocks with no
     eigensolver (a route that shares nothing with the component solve but L itself);
  2. solves the two blocks next to the corner, (N-1, N-1) and (N-1, N-2) in (ket, bra) popcounts,
     densely and compares each with the union of the components that meet it, each once: the check
     that the labels sit the right way round, which the power sums cannot see (a component and its
     fold partner exchanged leave them unchanged); the same comparison with every label pair
     exchanged is printed beside it, as the control that must fail;
  3. with --sector55 (N = 10), reads the sector (5,5) as the union of the components with integer
     spins, each once, and sets its eigenvalues beside the sixteen Ritz values of
     experiments/spectral/N10_BLOCK_SPECTRUM_PUSH.md section 3 (as printed there, six decimals).

H = sum_b (J_b/2)(X_b X_{b+1} + Y_b Y_{b+1}) (hop element J_b), dissipator gamma_l (Z rho Z - rho),
site l on bit N-1-l, as in the C# path. Usage:
  python simulations/spectral/xy_spin4_checks.py FILE.csv --N 10 --J-list 1,...,1 --gamma-list 0.05,... [--sector55]
"""
import argparse
import csv
import gzip

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment

EPS = 2.220446049250313e-16
RITZ_N10 = [0, -0.2, -0.2, -0.287688 - 0.000001j, -0.181723, -0.181782, -0.181797, -0.181802,
            -0.286576 + 0.069437j, -0.286576 - 0.069437j, -0.290573 + 0.067426j, -0.290573 - 0.067426j,
            -0.162803 + 0.237879j, -0.162803 - 0.237879j, -0.322187 + 0.070162j, -0.322187 - 0.070162j]


def block_builder(N, J, g):
    """L restricted to the joint-popcount block (p, q), (ket, bra), as a sparse matrix."""
    states = {}
    for x in range(1 << N):
        states.setdefault(bin(x).count('1'), []).append(x)
    idx = {k: {x: i for i, x in enumerate(v)} for k, v in states.items()}
    bit = lambda x, l: (x >> (N - 1 - l)) & 1

    def hop_block(k):
        st = states[k]; r, c, v = [], [], []
        for x in st:
            for b in range(N - 1):
                if bit(x, b) != bit(x, b + 1):
                    y = x ^ (1 << (N - 1 - b)) ^ (1 << (N - 2 - b))
                    r.append(idx[k][y]); c.append(idx[k][x]); v.append(J[b])
        return sp.csr_matrix((v, (r, c)), shape=(len(st), len(st)))

    Hk = {k: hop_block(k) for k in states}
    bits = {k: np.array([[bit(x, l) for l in range(N)] for x in states[k]]) for k in states}

    def block(p, q):
        D = -2 * ((bits[p][:, None, :] != bits[q][None, :, :]) * g).sum(axis=2).ravel()
        return (-1j * (sp.kron(Hk[p], sp.identity(len(states[q])))
                       - sp.kron(sp.identity(len(states[p])), Hk[q].T)) + sp.diags(D)).tocsr()
    return block


def block_traces(N, block):
    tr = np.zeros(5, dtype=complex)
    for p in range(N + 1):
        for q in range(N + 1):
            L = block(p, q)
            L2 = (L @ L).tocsr()
            # tr(AB) = sum of the entrywise product of A and B transposed; L squared is the largest product formed
            tr[1] += L.diagonal().sum()
            tr[2] += L.multiply(L.T).sum()
            tr[3] += L2.multiply(L.T).sum()
            tr[4] += L2.multiply(L2.T).sum()
    return tr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv'); ap.add_argument('--N', type=int, required=True)
    ap.add_argument('--J-list', required=True); ap.add_argument('--gamma-list', required=True)
    ap.add_argument('--sector55', action='store_true')
    a = ap.parse_args()
    N = a.N; J = [float(x) for x in a.J_list.split(',')]; g = np.array([float(x) for x in a.gamma_list.split(',')])
    rows = list(csv.DictReader(gzip.open(a.csv, 'rt') if a.csv.endswith('.gz') else open(a.csv)))
    lam = np.array([complex(float(r['re']), float(r['im'])) for r in rows])
    mult = np.array([int(r['multiplicity']) for r in rows])
    labels = [(int(r['two_j_eta']), int(r['two_j_spin'])) for r in rows]
    print(f"N={N}: {mult.sum()} eigenvalues with multiplicity (4^N = {4 ** N})")
    block = block_builder(N, J, g)
    tr = block_traces(N, block)
    for k in range(1, 5):
        ps = np.sum(mult * lam ** k); scale = np.sum(mult * np.abs(lam) ** k); dev = abs(ps - tr[k])
        print(f"  k={k}: sum lambda^k = {ps:.10e}, tr L^k = {tr[k]:.10e}, |diff| {dev:.2e}, "
              f"relative {dev / abs(tr[k]):.2e} ({dev / (EPS * scale):.1f} eps*sum|lambda|^k)")
    for p, q in ((N - 1, N - 1), (N - 1, N - 2)):
        dense = np.linalg.eigvals(block(p, q).toarray())
        def meets(je, js):
            m_eta, m_spin = p + q - N, p - q
            return je >= abs(m_eta) and (je - m_eta) % 2 == 0 and js >= abs(m_spin) and (js - m_spin) % 2 == 0
        def matched_max(sel):
            # the largest distance in the assignment of least total distance: an upper bound on the
            # bottleneck distance, which is enough for the agreement; the control fails by far more
            u = lam[sel]
            if len(u) != len(dense): return float('inf')
            C = np.abs(u[:, None] - dense[None, :]); r, c = linear_sum_assignment(C); return C[r, c].max()
        right = matched_max([i for i, (je, js) in enumerate(labels) if meets(je, js)])
        swapped = matched_max([i for i, (je, js) in enumerate(labels) if meets(js, je)])
        print(f"  block ({p},{q}), {len(dense)} rows, dense against the components that meet it: {right:.1e}; "
              f"labels exchanged (the control): {swapped:.1e}")
    if a.sector55:
        sel = [i for i, (je, js) in enumerate(labels) if je % 2 == 0 and js % 2 == 0]
        sec = lam[sel]; lab = [labels[i] for i in sel]
        print(f"sector (5,5): {len(sec)} eigenvalues from the components with integer spins (C(10,5)^2 = {252 ** 2})")
        for z in RITZ_N10:
            d = np.abs(sec - z); k = int(np.argmin(d))
            print(f"  Ritz {z:.6f}: nearest {sec[k].real:.9f}{sec[k].imag:+.9f}i in component (2j_eta, 2j_spin) = {lab[k]}, distance {d[k]:.2e}")
        win = [i for i in range(len(sec)) if -0.1830 < sec[i].real < -0.1805 and abs(sec[i].imag) < 0.01]
        print("  eigenvalues of (5,5) with Re in (-0.1830, -0.1805) and |Im| < 0.01:")
        for i in sorted(win, key=lambda i: sec[i].real):
            print(f"    {sec[i].real:.12f} {sec[i].imag:+.1e}i  component (2j_eta, 2j_spin) = {lab[i]}")


if __name__ == '__main__':
    main()
