#!/usr/bin/env python3
"""F50 per-weight breakdown: at which weights does the number of operators that
commute with H depend on the graph?

Companion to [`f50_topology_anomaly_sweep.py`](f50_topology_anomaly_sweep.py).
That sweep reads the count at weight 1 off the Liouvillian's spectrum, as the real
eigenvalues at -2γ, and finds 2N but for K_3. This script counts every weight, first on ten named graphs in floating
point, then on every connected graph with 3 to 6 sites in exact arithmetic.

Weights 0 and N hold N + 1 operators on every one of these graphs, and from
N = 4 on weights 1 and N - 1 hold 2N, the least (w + 1)(N - w + 1) that any graph
can have. The graph shows at the weights 2 to N - 2. The chain is no floor there
and a symmetry of the graph does not say on which side of it the count falls:
the paw (a triangle with one more site) holds 10 at N = 4, w = 2 against the
chain's 13, and the ring at N = 6 holds more than the chain at w = 2 and w = 4
and the same at the centre, w = 3. Up to six sites the complete graph holds the
most, and that is no law: at N = 8, w = 3 it holds 304, and K_{6,1,1}, two joined
sites and six more that are joined to these two only, holds 324. At N = 3 there is
no weight between 1 and N - 1, and K_3's extra operators lie at weights 1 and 2.

`dim(ker[H, ·]|_w)` is computed via the rank of the constraint matrix
C|_{weight-w} where C[A] = [H, A] (matrix commutator). The pure-weight ker
is the # of pure-weight-w operators that commute with H. In the census the
same count is the nullity of an integer matrix, block by block in the two
popcounts of a cell |a><b|, whose weight is the Hamming distance of a and b;
its rank is taken modulo a prime, which can only lose rank, so a count could
only come out too high. The run stops where a count differs from what is written
here and in PROOF_WEIGHT1_DEGENERACY: the least count, the two weights at either
end, the tallies against the chain, the named graphs, and the two on eight sites.
Those two are counted by a second route, from the levels of H in floating point,
which is held against the exact counts of K_4, K_5 and K_6 first.
"""
from __future__ import annotations

import sys
from itertools import combinations, permutations, product
from collections import Counter

import numpy as np

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

PAULI = {
    "I": np.eye(2, dtype=complex),
    "X": np.array([[0, 1], [1, 0]], dtype=complex),
    "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
    "Z": np.array([[1, 0], [0, -1]], dtype=complex),
}


def pauli_string_op(N, letters):
    op = np.array([[1]], dtype=complex)
    for L in letters:
        op = np.kron(op, PAULI[L])
    return op


def heisenberg(N, bonds, J=1.0):
    H = np.zeros((2 ** N, 2 ** N), dtype=complex)
    for (a, b) in bonds:
        for L in "XYZ":
            ops = ["I"] * N
            ops[a] = L
            ops[b] = L
            H += (J / 4) * pauli_string_op(N, ops)
    return H


def weight(letters):
    return sum(1 for c in letters if c in "XY")


def weight_w_ker_dim(H, N, target_w, tol=1e-8):
    """Number of pure-weight-w operators A with [H, A] = 0."""
    d = 2 ** N
    all_letters = list(product("IXYZ", repeat=N))
    weight_ops = [pauli_string_op(N, L) for L in all_letters if weight(L) == target_w]
    if not weight_ops:
        return 0
    M = np.column_stack([op.flatten("F") for op in weight_ops])
    I_d = np.eye(d, dtype=complex)
    C = np.kron(I_d, H) - np.kron(H.T, I_d)
    CM = C @ M
    return M.shape[1] - np.linalg.matrix_rank(CM, tol=tol)


def centralizer_dim_from_spectrum(H):
    eigs = np.linalg.eigvalsh(H)
    deg = Counter(np.round(eigs, 6))
    return sum(m ** 2 for m in deg.values())


def per_weight_breakdown(H, N):
    return [weight_w_ker_dim(H, N, w) for w in range(N + 1)]


PRIME = 2147483629  # below 2^31, so a product of two residues fits in int64


def rank_mod(M):
    M = M % PRIME
    r = 0
    for c in range(M.shape[1]):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        M[[r, r + nz[0]]] = M[[r + nz[0], r]]
        M[r] = M[r] * pow(int(M[r, c]), PRIME - 2, PRIME) % PRIME
        idx = np.nonzero(M[:, c])[0]
        idx = idx[idx != r]
        M[idx] = (M[idx] - M[idx, c][:, None] * M[r][None, :] % PRIME) % PRIME
        r += 1
        if r == M.shape[0]:
            break
    return r


def exact_count(N, bonds, w):
    """Number of weight-w operators commuting with H, H a sum of swaps up to a constant."""
    def swap(s, a, b):
        return s if (s >> a) & 1 == (s >> b) & 1 else s ^ (1 << a) ^ (1 << b)

    pop = [bin(s).count("1") for s in range(1 << N)]
    total = 0
    for p, q in product(range(N + 1), repeat=2):
        # transposing and turning every bit over carry these blocks onto each other, same count
        alike = {(p, q), (q, p), (N - p, N - q), (N - q, N - p)}
        if (p, q) != min(alike):
            continue
        cells = [(s, t) for s in range(1 << N) if pop[s] == p
                 for t in range(1 << N) if pop[t] == q and pop[s ^ t] == w]
        target, entry = {}, Counter()
        for i, (s, t) in enumerate(cells):
            for a, b in bonds:
                entry[i, target.setdefault((swap(s, a, b), t), len(target))] += 1
                entry[i, target.setdefault((s, swap(t, a, b)), len(target))] -= 1
        if cells:
            M = np.zeros((len(cells), len(target)), dtype=np.int64)
            for (i, j), v in entry.items():
                M[i, j] = v
            total += len(alike) * (len(cells) - rank_mod(M))
    return total


def count_by_levels(N, bonds, w):
    """The same count by a second route, in floating point, for an H whose levels are integers: A commutes
    with H exactly when the sum of P_E A P_E over the levels E gives A back. On the cells of one block at distance
    w that sum is a symmetric matrix with eigenvalues from 0 to 1, and the eigenvalue 1 counts the operators.
    Returns the count and the largest eigenvalue that is not 1."""
    states = [[s for s in range(1 << N) if bin(s).count("1") == p] for p in range(N + 1)]
    levels = {}
    for p, basis in enumerate(states):
        at = {s: i for i, s in enumerate(basis)}
        h = np.zeros((len(basis), len(basis)))
        for s in basis:
            for a, b in bonds:
                h[at[s if (s >> a) & 1 == (s >> b) & 1 else s ^ (1 << a) ^ (1 << b)], at[s]] += 1
        e, v = np.linalg.eigh(h)
        assert np.abs(e - np.round(e)).max() < 1e-8, (N, bonds, e)
        for level in {int(x) for x in np.round(e)}:
            on = v[:, np.round(e) == level]
            levels.setdefault(level, {})[p] = on @ on.T
    total, below = 0, 0.0
    for p, q in product(range(N + 1), repeat=2):
        cells = [(i, j) for i, s in enumerate(states[p]) for j, t in enumerate(states[q]) if bin(s ^ t).count("1") == w]
        if not cells:
            continue
        i, j = np.array(cells).T
        pinched = sum(P[p][np.ix_(i, i)] * P[q][np.ix_(j, j)] for P in levels.values() if p in P and q in P)
        e = np.linalg.eigvalsh(pinched) if np.ndim(pinched) else np.zeros(len(cells))
        total += int((e > 1 - 1e-9).sum())
        below = max([below, *e[e <= 1 - 1e-9]])
    return total, below


def connected_graphs(N):
    """One graph per isomorphism class: (bonds, number of symmetries)."""
    pairs = list(combinations(range(N), 2))
    where = {e: i for i, e in enumerate(pairs)}
    perms = [[where[tuple(sorted((g[a], g[b])))] for a, b in pairs]
             for g in permutations(range(N))]
    seen = set()
    for mask in range(1 << len(pairs)):
        if mask in seen:
            continue
        on = [i for i in range(len(pairs)) if mask >> i & 1]
        orbit = {sum(1 << g[i] for i in on) for g in perms}
        seen |= orbit
        reached, bonds = {0}, [pairs[i] for i in on]
        for _ in range(N):
            reached |= {x for e in bonds if reached & set(e) for x in e}
        if len(reached) == N:
            yield bonds, len(perms) // len(orbit)


def census(N):
    """Per graph: (bonds, symmetries, counts at the weights 0 .. floor(N/2))."""
    return [(bonds, sym, tuple(exact_count(N, bonds, w) for w in range(N // 2 + 1)))
            for bonds, sym in connected_graphs(N)]


CONNECTED = {3: 2, 4: 6, 5: 21, 6: 112}  # connected graphs on N sites up to relabelling, OEIS A001349

# at the weights from 2 to N - 2: other graphs that hold more than the chain, as many, fewer
AGAINST_THE_CHAIN = {(4, 2): (4, 0, 1), (5, 2): (11, 4, 5), (6, 2): (54, 15, 42), (6, 3): (35, 76, 0)}


def is_chain(N, bonds):
    return len(bonds) == N - 1 and max(Counter(x for e in bonds for x in e).values()) == 2


def main():
    print("=" * 72)
    print("F50 per-weight centralizer breakdown")
    print("=" * 72)
    print()

    graphs = [
        ("N=3 chain", 3, [(0, 1), (1, 2)], [4, 6, 6, 4]),
        ("N=3 K_3", 3, [(0, 1), (1, 2), (2, 0)], [4, 8, 8, 4]),
        ("N=4 chain", 4, [(0, 1), (1, 2), (2, 3)], [5, 8, 13, 8, 5]),
        ("N=4 ring", 4, [(0, 1), (1, 2), (2, 3), (3, 0)], [5, 8, 23, 8, 5]),
        ("N=4 star", 4, [(0, 1), (0, 2), (0, 3)], [5, 8, 16, 8, 5]),
        ("N=4 K_4-e", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)], [5, 8, 22, 8, 5]),
        ("N=4 K_4", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], [5, 8, 36, 8, 5]),
        ("N=5 chain", 5, [(0, 1), (1, 2), (2, 3), (3, 4)], [6, 10, 14, 14, 10, 6]),
        ("N=5 ring", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)], [6, 10, 22, 22, 10, 6]),
        ("N=5 K_5", 5, [(i, j) for i in range(5) for j in range(i + 1, 5)], [6, 10, 54, 54, 10, 6]),
    ]

    print(f"{'graph':>14} " + "".join(f"{w:>5}" for w in range(6))
          + f"{'sum_w':>7} {'Centr':>7}")
    print("-" * 75)
    results = {}
    for name, N, bonds, _ in graphs:
        H = heisenberg(N, bonds)
        w_ker = per_weight_breakdown(H, N)
        centr = centralizer_dim_from_spectrum(H)
        results[name] = (N, w_ker, centr)
        cols = "".join(f"{w_ker[w]:>5}" if w < len(w_ker) else f"{'-':>5}"
                       for w in range(6))
        print(f"{name:>14} {cols} {sum(w_ker):>7} {centr:>7}")

    print()
    print("Excess (K_N - chain) per weight at each N:")
    for N_target in [3, 4, 5]:
        chain_name = f"N={N_target} chain"
        kn_name = f"N={N_target} K_{N_target}"
        if kn_name not in results:
            continue
        _, ch_w, ch_c = results[chain_name]
        _, kn_w, kn_c = results[kn_name]
        print(f"  N={N_target}: K_N vs chain centralizer = {kn_c} vs {ch_c} (Δ={kn_c - ch_c})")
        excess_str = " ".join(f"w={w}:Δ={kn_w[w]-ch_w[w]:+d}" for w in range(len(kn_w)))
        print(f"    weights: {excess_str}")

    print()
    print("The same counts by the exact route:")
    for name, N, bonds, written in graphs:
        exact = [exact_count(N, bonds, w) for w in range(N + 1)]
        assert exact == list(results[name][1]) == written, (name, exact, results[name][1], written)
    print(f"  all {len(graphs)} graphs above agree")

    print()
    print("Every connected graph, against the chain (weights above N/2 mirror these):")
    for N in (3, 4, 5, 6):
        rows = census(N)
        assert len(rows) == CONNECTED[N], (N, len(rows))
        least = tuple((w + 1) * (N - w + 1) for w in range(N // 2 + 1))
        for bonds, _, c in rows:
            assert all(found >= floor for found, floor in zip(c, least)), (N, bonds, c)
            assert c[0] == N + 1 and (N == 3 or c[1] == 2 * N), (N, bonds, c)
        chain = next(c for bonds, _, c in rows if is_chain(N, bonds))
        others = [r for r in rows if not is_chain(N, r[0])]
        print(f"  N={N}: {len(others)} other graphs")
        for w in range(N // 2 + 1):
            more = sum(c[w] > chain[w] for _, _, c in others)
            same = sum(c[w] == chain[w] for _, _, c in others)
            fewer = [sym for _, sym, c in others if c[w] < chain[w]]
            values = [c[w] for _, _, c in rows]
            most = [len(bonds) for bonds, _, c in rows if c[w] == max(values)]
            if w >= 2:
                assert (more, same, len(fewer)) == AGAINST_THE_CHAIN[N, w], (N, w, more, same, len(fewer))
                assert most == [N * (N - 1) // 2], (N, w, most)
            print(f"    w={w}: chain {chain[w]}, least any graph can have {least[w]}, "
                  f"found {min(values)} to {max(values)} | more {more}, same {same}, "
                  f"fewer {len(fewer)} ({sum(x > 1 for x in fewer)} of them with a symmetry)"
                  + (" | most on the complete graph alone" if most == [N * (N - 1) // 2] else ""))
        bare = Counter(c for _, sym, c in rows if sym == 1)
        assert bare == (Counter({least: 8}) if N == 6 else Counter()), (N, bare)
        if bare:
            print("    without a symmetry: " + ", ".join(f"{k} graphs with {c}" for c, k in bare.items()))
    for name, N, bonds, expected in (
            ("paw", 4, [(0, 1), (1, 2), (2, 0), (2, 3)], (5, 8, 10, 8, 5)),
            ("chain", 6, [(i, i + 1) for i in range(5)], (7, 12, 19, 16, 19, 12, 7)),
            ("ring", 6, [(i, (i + 1) % 6) for i in range(6)], (7, 12, 33, 16, 33, 12, 7)),
            ("star", 6, [(0, i) for i in range(1, 6)], (7, 12, 68, 32, 68, 12, 7)),
            ("K_6", 6, list(combinations(range(6), 2)), (7, 12, 133, 140, 133, 12, 7))):
        found = tuple(exact_count(N, bonds, w) for w in range(N + 1))
        assert found == expected, (name, N, found)
        print(f"  N={N} {name}: {found}")

    print()
    print("Beyond six sites the complete graph need not hold the most (from the levels of H):")
    for N, w, expected in ((4, 2, 36), (5, 2, 54), (6, 2, 133), (6, 3, 140)):
        assert count_by_levels(N, list(combinations(range(N), 2)), w)[0] == expected, (N, w)
    everyone = list(combinations(range(8), 2))
    for name, bonds, expected in (("K_8", everyone, 304), ("K_{6,1,1}", [e for e in everyone if e[1] > 5], 324)):
        found, below = count_by_levels(8, bonds, 3)
        assert found == expected and below < 0.99, (name, found, below)
        print(f"  N=8 {name}, w=3: {found} (the next eigenvalue is {below:.3f})")


if __name__ == "__main__":
    main()
