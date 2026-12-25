#!/usr/bin/env python3
r"""F87 spec-A: is 'the system {d_i+d_j=0 : i^j in S} has a nonzero solution' equivalent
to 'a global linear φ:𝔽₂^N→𝔽₂ with φ|_S=1 exists', for an ABSTRACT, FULL Cayley graph on 𝔽₂^N
with generator set S (every i ~ i⊕m for all m∈S)?

This is the IDEALIZED graph (all masks realized at every vertex, weights all 1). If the
equivalence is an identity here, then the ONLY way the physical G_H can deviate is through
'missing edges' (a mask in S not realized at some vertex due to a vanishing matrix element).
The hard direction is safe regardless: with an odd relation no two placed strings share a
mask, so every mask IS realized at every vertex (PROOF_F103 §7.5).

Tests over MANY random S ⊆ 𝔽₂^N \ {0}:
  (A) nonzero-solution(full Cayley system)  ⟺  φ_exists(S)   [the clean identity]
  (B) when φ exists, the solution space has one free sign per coset of <S>, so its dimension is
      2^(N−r), r = rank<S>.
"""
from __future__ import annotations
import sys
from pathlib import Path
import random

import numpy as np

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
from f87_flip_generators import phi_exists_gf2


def full_cayley_system_nullity(S, N):
    """Nullity of {d_i + d_{i⊕m} = 0 : all i, all m∈S} over the reals (d∈R^{2^N})."""
    d = 2 ** N
    rows = []
    for i in range(d):
        for m in S:
            j = i ^ m
            if j > i:
                r = np.zeros(d)
                r[i] += 1.0
                r[j] += 1.0
                rows.append(r)
    s = np.linalg.svd(np.array(rows), compute_uv=False)
    rank = int(np.sum(s > 1e-9))
    return d - rank


def rank_gf2(vecs):
    basis = []
    for v in vecs:
        x = v
        for b in basis:
            x = min(x, x ^ b)
        if x:
            basis.append(x)
            basis.sort(reverse=True)
    return len(basis)


def main():
    print("=" * 88)
    print("F87 spec-A: abstract full-Cayley identity  nonzero-solution ⟺ φ-exists")
    print("=" * 88)
    rng = random.Random(0)
    trials = phi_cases = 0
    for N in (2, 3, 4):
        univ = list(range(1, 2 ** N))
        for _ in range(400):
            S = set(rng.sample(univ, rng.randint(1, min(5, len(univ)))))
            trials += 1
            nullity, phi = full_cayley_system_nullity(S, N), phi_exists_gf2(S, N)
            assert (nullity >= 1) == phi, ("(A) fails", N, sorted(S), nullity, phi)
            if phi:
                phi_cases += 1
                assert nullity == 2 ** (N - rank_gf2(S)), ("(B) fails", N, sorted(S), nullity)
    assert 0 < phi_cases < trials, (trials, phi_cases)
    print(f"  random S at N = 2, 3, 4: {trials}, with a φ on {phi_cases}, without on {trials - phi_cases}")
    print("  (A) nonzero solution ⟺ φ exists: on every one")
    print("  (B) with a φ the nullity is 2^(N−rank<S>): on every one")
    print()
    print("  Reading: φ exists ⟺ S has no odd 𝔽₂-relation (standard GF(2) consistency). The K3 triangle")
    print("  {m1,m2,m3}, m1⊕m2⊕m3=0, is an odd relation ⟹ no φ ⟹ no nonzero 2-colour solution ⟹ hard.")
    print("  Physical G_H only ever DROPS edges vs the full Cayley graph, and none where S has an odd")
    print("  relation: no two placed strings then share a mask (PROOF_F103 §7.5), so the obstruction is")
    print("  preserved.")


if __name__ == "__main__":
    main()
