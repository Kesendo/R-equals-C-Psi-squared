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
  3. with --against OTHER.csv, another run of the same setting (another route, another build),
     compares the two component by component as multisets (dimension and multiplicity columns
     equal, the same count): the eigenvalues of both files are put together, joined into clusters by
     every pair closer than a joining distance (--join, default 1e-9), and each cluster must hold as
     many from one file as from the other. The joining distance is a number, so the run reads its own
     window and prints it: the widest balanced cluster (the rounding the two routes differ by) and
     the nearest distance between two clusters (the spacing it must not bridge); the window is held
     when both lie two decades or more from the joining distance, and the line says when it is not.
     A cluster out of balance is printed with its members: near a defective eigenvalue two
     eigensolvers split it by about sqrt(eps*|L|), which shows here as a false alarm, never as a false
     pass; merging can only hide a difference, and a difference hidden that way sits inside one
     cluster, where the widest-cluster reading shows it. The control
     compares each component with the other file's fold partner (j_eta != j_spin), which must fall
     out of balance. Sorting on the exact values and pairing in order cannot do this: a conjugate
     pair whose real parts differ in the last digit (zgeev) against one with equal real parts (dgeev)
     sorts differently;
  4. with --count VALUE, the eigenvalues within 1e-9 of VALUE, with their multiplicities, by
     component, and the nearest other eigenvalue (the frozen root -4 gamma, for instance);
  5. with --sector55 (N = 10), reads the sector (5,5) as the union of the components with integer
     spins, each once, and sets its eigenvalues beside the sixteen Ritz values of
     experiments/spectral/N10_BLOCK_SPECTRUM_PUSH.md section 3 (as printed there, six decimals).

H = sum_b (J_b/2)(X_b X_{b+1} + Y_b Y_{b+1}) (hop element J_b), dissipator gamma_l (Z rho Z - rho),
site l on bit N-1-l, as in the C# path. Usage:
  python simulations/spectral/xy_spin4_checks.py FILE.csv --N 10 --J-list 1,...,1 --gamma-list 0.05,...
      [--against OTHER.csv [--join 1e-9]] [--count -0.2] [--sector55]
"""
import argparse
import csv
import gzip
import os

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree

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
    ap.add_argument('--against')
    ap.add_argument('--join', type=float, default=1e-9)
    ap.add_argument('--count', type=float)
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
    if a.against:
        rows2 = list(csv.DictReader(gzip.open(a.against, 'rt') if a.against.endswith('.gz') else open(a.against)))
        def by_component(rs):
            d, meta = {}, {}
            for r in rs:
                k = (int(r['two_j_eta']), int(r['two_j_spin']))
                d.setdefault(k, []).append(complex(float(r['re']), float(r['im'])))
                meta[k] = (int(r['dimension']), int(r['multiplicity']))
            return {k: np.array(v) for k, v in d.items()}, meta
        (mine, meta1), (theirs, meta2) = by_component(rows), by_component(rows2)
        assert set(mine) == set(theirs), "the two files hold different components"
        assert meta1 == meta2, "the dimension or multiplicity columns differ"
        for k in mine:
            assert len(mine[k]) == len(theirs[k]), f"component {k}: {len(mine[k])} against {len(theirs[k])} rows"
        tol = a.join

        def clusters(u, v):
            z = np.concatenate([u, v]); n = len(z)
            tree = cKDTree(np.c_[z.real, z.imag])
            parent = np.arange(n)
            def find(i):
                while parent[i] != i:
                    parent[i] = parent[parent[i]]; i = parent[i]
                return i
            for i, j in tree.query_pairs(tol):
                ri, rj = find(i), find(j)
                if ri != rj: parent[ri] = rj
            roots = np.array([find(i) for i in range(n)])
            _, inv = np.unique(roots, return_inverse=True)
            cu = np.bincount(inv[:len(u)], minlength=inv.max() + 1)
            cv = np.bincount(inv[len(u):], minlength=inv.max() + 1)
            bad = np.nonzero(cu != cv)[0]
            order = np.argsort(inv, kind='stable'); starts = np.searchsorted(inv[order], np.arange(inv.max() + 2))
            spread = 0.0
            for c in range(inv.max() + 1):
                members = order[starts[c]:starts[c + 1]]
                if len(members) > 1 and cu[c] == cv[c]:
                    spread = max(spread, np.abs(z[members][:, None] - z[members][None, :]).max())
            separation = np.inf
            for i, j in tree.query_pairs(100 * tol):
                if inv[i] != inv[j]: separation = min(separation, abs(z[i] - z[j]))
            shown = [z[order[starts[c]:starts[c + 1]]] for c in bad[:3]]
            return len(bad), spread, separation, shown

        bad, spread, separation, where, shown = 0, 0.0, np.inf, None, []
        for k in mine:
            nb, spr, sep, sh = clusters(mine[k], theirs[k])
            bad += nb; separation = min(separation, sep)
            if spr > spread: spread, where = spr, k
            shown += [(k, x) for x in sh]
        control = sum(clusters(mine[k], theirs[(k[1], k[0])])[0] for k in mine if k[0] != k[1])
        held = spread * 100 <= tol and separation >= 100 * tol
        name = os.path.basename(a.against)
        sep_text = f"{separation:.1e}" if np.isfinite(separation) else f"more than {100 * tol:.0e}"
        print(f"  against {name}: {len(mine)} components, dimension and multiplicity columns and row counts equal; joining distance {tol:.0e}: "
              f"clusters out of balance {bad}; the widest balanced cluster {spread:.1e} across (component {where}); "
              f"the nearest two clusters {sep_text} apart; window {'held' if held else 'NOT held'}; "
              f"control (each component against the other file's fold partner): {control} out of balance")
        for k, members in shown:
            print(f"    out of balance in component {k}: " + ", ".join(f"{x.real:.12f}{x.imag:+.3e}i" for x in members))
    if a.count is not None:
        hit = {}; total = 0; worst = 0.0; nearest = np.inf
        for i, (lab, z) in enumerate(zip(labels, lam)):
            d = abs(z - a.count)
            if d < 1e-9:
                hit[lab] = hit.get(lab, 0) + 1; total += int(mult[i]); worst = max(worst, d)
            else:
                nearest = min(nearest, d)
        print(f"  eigenvalues within 1e-9 of {a.count}: {total} with multiplicity, all within {worst:.2e}; by component "
              f"(2j_eta, 2j_spin): rows {hit}; the nearest other eigenvalue {nearest:.4f} away")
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
