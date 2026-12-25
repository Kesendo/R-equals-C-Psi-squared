#!/usr/bin/env python3
"""ATTACK #5: re-confirm the SOFT direction. (i) KHK = -H for every soft pair, the link that carries
W L W^-1 = -L-2sigma, and the eigenvalue lists at several gamma INCLUDING the defective gamma=1 cases;
(ii) a K for every soft pair of the windowed cell and for no hard one;
(iii) the defective-gamma claim: a soft pair whose L is defective (Jordan block)
at gamma=1 is still EXACTLY palindromic via the similarity (its computed spectrum looks broken because
the eigenvalue solver loses digits at a Jordan block, NOT as a real failure).

The soft direction is the load-bearing half of 'c=0 <=> bipartite => soft for all gamma'. If the
chiral-K similarity is exact at every gamma for every bipartite pair, soft is airtight independent
of the first-order premise. The DANGER the proof itself raises: at gamma=1 some soft pairs have a
DEFECTIVE L; we must confirm the similarity STILL holds exactly there (so the apparent 'break'
is a numerical artifact of diagonalizing a defective matrix, not a physical hardness).

Build the chiral K = diag((-1)^phi) from the 2-colouring of H's hopping graph and test KHK = -H as a
matrix identity. The mirror Pi followed by K on the side PROOF_F103 section 7.1 names is then the
whole similarity, at every gamma: it does NOT go through eigenvalues, so it is immune to
defectiveness. The comparison of eigenvalue lists beside it is not, so it is held to what a solver can keep:
a computed eigenvalue is off by about cond(V) eps ||L|| (Bauer-Fike, V the eigenvectors). A soft pair's lists
miss each other by at most SLACK times that at every gamma (measured: 5 times), and each hard pair's miss by
more at some gamma.
"""
from __future__ import annotations
import sys
from collections import deque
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
SLACK = 100


def two_colouring(H, tol=1e-9):
    """Return diag vector of K = (-1)^colour for H's hopping graph, or None if not bipartite
    or diagonal lifted."""
    d = H.shape[0]
    if np.max(np.abs(np.diag(H))) > tol:
        return None
    colour = {}
    for s in range(d):
        if s in colour:
            continue
        colour[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v in np.where(np.abs(H[u]) > tol)[0]:
                if v == u:
                    continue
                if v not in colour:
                    colour[v] = colour[u] ^ 1
                    q.append(v)
                elif colour[v] == colour[u]:
                    return None
    k = np.ones(d)
    for s, col in colour.items():
        k[s] = -1.0 if col else 1.0
    return k


def yparity(pair):
    return sum(c == "Y" for c in pair[0]) % 2


def spectrum_miss(H, N, g):
    """(miss, bound, cond(V)): how far spec(L) is from spec(-L - 2 sigma) under the best pairing, and SLACK cond(V) eps ||L||."""
    L = lindbladian_pauli_dephasing(H, [g] * N, dephase_letter="Z")
    ev = np.linalg.eigvals(L)
    cost = np.abs(ev[:, None] + ev[None, :] + 2 * N * g)
    r, c = linear_sum_assignment(cost)
    cond = cond_V(L)
    return float(cost[r, c].max()), SLACK * cond * np.finfo(float).eps * float(np.linalg.norm(L, 2)), cond


def cond_V(L):
    """The condition number of the matrix V of L's eigenvectors: large where L is defective or close to it."""
    w, V = np.linalg.eig(L)
    try:
        return float(np.linalg.cond(V))
    except np.linalg.LinAlgError:
        return np.inf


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
        pairs.append((t1, t2, cls))
    soft = [p for p in pairs if p[2] == "soft"]
    hard = [p for p in pairs if p[2] == "hard"]

    d = 2 ** N
    Id = np.eye(d, dtype=complex)
    gammas = [0.05, 0.5, 1.0, 1.7]  # include gamma=1 (defective regime) and a large gamma

    print("=" * 92)
    print("ATTACK #5: soft direction. (i) KHK=-H exact for every soft pair, with the eigenvalue lists at")
    print("  several gamma beside it; (ii) a K for every soft pair and for no hard one; (iii) the pairs")
    print("  whose L is defective at gamma=1 (an apparent break there is the eigenvalue solver's).")
    print("=" * 92)

    # for every SOFT pair, K exists, KHK=-H exactly, and spec equality holds at every gamma.
    worst_khk = 0.0
    beyond = 0                  # soft pairs and gammas whose lists miss by more than the bound
    sharp = 0                   # soft pairs with a bound under 1e-8 at some gamma
    K_missing_soft = 0
    defective_seen = []  # (lab, gamma, cond, spec_break)
    for (t1, t2, _) in soft:
        H = _build_kbody_chain(N, [tuple(t) + (1.0,) for t in [t1, t2]])
        kdiag = two_colouring(H)
        lab = "".join(t1) + "+" + "".join(t2)
        if kdiag is None:
            K_missing_soft += 1
            print(f"  SOFT {lab}: NO chiral K found (UNEXPECTED for soft!)")
            continue
        K = np.diag(kdiag).astype(complex)
        worst_khk = max(worst_khk, float(np.linalg.norm(K @ H @ K + H)))
        reads = [spectrum_miss(H, N, g) for g in gammas]
        beyond += sum(not miss <= bound for miss, bound, _ in reads)
        sharp += min(bound for _, bound, _ in reads) < 1e-8
        defective_seen += [(lab, g, cond, miss) for g, (miss, _, cond) in zip(gammas, reads) if cond > 1e6]
    print(f"\n  SOFT pairs: chiral K missing on {K_missing_soft}/{len(soft)}")
    print(f"  worst ||KHK + H||_F over all soft pairs = {worst_khk:.3e}  (want exactly 0: K is the chiral sym)")
    print(f"  spec(L) against spec(-L-2s): {beyond} of {len(soft) * len(gammas)} (soft pair, gamma) miss by more than")
    print(f"     {SLACK} cond(V) eps ||L||, which is under 1e-8 at some gamma for {sharp} of the {len(soft)}")
    print(f"  soft pairs and gammas with cond(V)>1e6, V the eigenvectors of L: {len(defective_seen)}")
    for x in defective_seen[:12]:
        print(f"     {x[0]:16s} gamma={x[1]:.2f}  cond(V)={x[2]:.2e}  spec_break={x[3]:.2e}")
    print("  At a defective L an eigenvalue solver keeps only part of its digits, so spec_break reads the")
    print("  solver there; the pairing itself follows from KHK = -H.")

    # (ii) c=0 <=> bipartite: HARD pairs must have NO chiral K
    K_present_hard = 0
    hard_seen = 0               # hard pairs whose lists miss by more than the bound at some gamma
    for (t1, t2, _) in hard:
        H = _build_kbody_chain(N, [tuple(t) + (1.0,) for t in [t1, t2]])
        hard_seen += any(miss > bound for miss, bound, _ in (spectrum_miss(H, N, g) for g in gammas))
        if two_colouring(H) is not None:
            K_present_hard += 1
            print(f"  HARD {''.join(t1)}+{''.join(t2)}: chiral K EXISTS (UNEXPECTED for hard!)")
    print(f"\n  HARD pairs: chiral K present on {K_present_hard}/{len(hard)} (want 0)")
    print(f"  spec(L) against spec(-L-2s): {hard_seen} of {len(hard)} miss by more than the bound at some gamma")

    print()
    spectra = beyond == 0 and sharp == len(soft) and hard_seen == len(hard)
    if (len(soft), len(hard)) == (26, 16) and worst_khk == 0.0 and K_missing_soft == 0 and K_present_hard == 0 and spectra:
        print("VERDICT(attack #5): all 26 soft pairs have a chiral K with KHK = -H exactly, none of the 16 hard ones has,")
        print("  and the computed spectra pair and break accordingly.")
        print("  With the mirror Pi this gives spec(L) = spec(-L-2sigma) at every gamma (PROOF_F103 section 7.1),")
        print("  at gamma=1 too, where L can be defective, and without the first-order premise.")
    else:
        print("VERDICT(attack #5): FAILED, see the counts above.")
        sys.exit(1)


if __name__ == "__main__":
    main()
