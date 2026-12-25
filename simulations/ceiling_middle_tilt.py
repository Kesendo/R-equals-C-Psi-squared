#!/usr/bin/env python3
r"""Ceiling middle-site tilt: soft at both ends, hard between, and why the two ends are one Hamiltonian.

The committed record of the sweep stored in `simulations/results/ceiling_middle_tilt.{tsv,png}`. On the open
chain of N = 4 sites, gamma = 0.05 per site, the middle letter of the local soft triple turns into that of the
ceiling triple:

    H(theta) = cos(theta) * (XIX + XIY + YIX)  +  sin(theta) * (XZX + XZY + YZX),

the middle-site operator cos(theta)*I + sin(theta)*Z inside each term.

  1. The sweep in 2.5-degree steps, held against every stored column:
     verdict   the same at all 37 angles, soft at 0 and 90 degrees and hard between;
     rates     the minimax pairing distance between the real parts of spec(L) and of -spec(L) - 2*sigma,
               the same at all 37 angles;
     norm      ||palindrome_residual||_F, the same at all 37 angles;
     pairing   the minimax pairing distance between the two spectra: the same at 30 angles and smaller than
               the stored value at the other seven. How the stored values were measured is not recorded.
  2. Every angle strictly between the ends is hard, on every open chain of N >= 3 sites: XIX times XZX leaves a
     Z on the middle site, so Tr(H(theta)^2 Z_m) = 6 cos(theta) sin(theta) 2^N at every site m that is not an
     end, while a palindrome makes every word with an odd number of jump operators traceless
     (PROOF_PALINDROME_TWO_END_COUNT, section (f5)). Read in integers at N = 3 to 8.
  3. The two ends are one Hamiltonian in two frames. D, one CZ between every odd site and each even site to
     its right, is diagonal, so it commutes with the light, and D H(theta) D = H(90 degrees - theta): under D
     a lit letter gains a Z on each CZ partner of its site, and the partners of l and of l + 2 differ by l + 1
     alone. Read in integers, word by word, at N = 3 to 8; the sweep is symmetric about 45 degrees.

A comparison that fails ends the run with exit code 1. Writes `simulations/results/ceiling_middle_tilt_regen.tsv`.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
import framework as fw  # noqa: E402
from framework.lindblad import lindbladian_pauli_dephasing  # noqa: E402
from framework.pauli import _build_kbody_chain  # noqa: E402

N = 4
GAMMA = 0.05
SIGMA = N * GAMMA
LOCAL, CEILING = ('XIX', 'XIY', 'YIX'), ('XZX', 'XZY', 'YZX')
SOFT_TOL = 1e-6          # the tolerance of the C# spectral authority, PauliPairTrichotomy
TSV_ORIGINAL = SCRIPT_DIR / "results" / "ceiling_middle_tilt.tsv"
TSV_REGEN = SCRIPT_DIR / "results" / "ceiling_middle_tilt_regen.tsv"


def chain(n, words):
    return _build_kbody_chain(n, [tuple(w) + (1.0,) for w in words])


def bottleneck(ev, tg):
    """Minimax (bottleneck) pairing distance between two eigenvalue multisets."""
    D = np.abs(ev[:, None] - tg[None, :])
    cand = np.unique(D)
    lo, hi = 0, len(cand) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        m = maximum_bipartite_matching(csr_matrix(D <= cand[mid]), perm_type='column')
        if (m >= 0).all():
            hi = mid
        else:
            lo = mid + 1
    return float(cand[lo])


def bit(x, site, n):
    return (x >> (n - 1 - site)) & 1


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))
    if not ok:
        sys.exit(1)


def two_frames():
    """Statements 2 and 3, in integers."""
    for n in range(3, 9):
        states = range(2 ** n)
        d = np.array([(-1) ** sum(bit(x, j, n) & bit(x, w, n) for j in range(1, n, 2) for w in range(j + 1, n, 2))
                      for x in states])
        check(f"N={n}: D turns the I between two lit letters into a Z, for each of XIX, XIY, YIX, YIY",
              all(np.array_equal(d[:, None] * chain(n, [a + 'I' + b]) * d[None, :], chain(n, [a + 'Z' + b]))
                  for a in 'XY' for b in 'XY'))
        A, B = chain(n, LOCAL), chain(n, CEILING)
        z = [np.array([(-1) ** bit(x, m, n) for x in states]) for m in range(n)]
        cross = [int((np.diag(A @ B + B @ A).real @ zm)) for zm in z]
        square = [int((np.diag(M).real @ zm)) for M in (A @ A, B @ B) for zm in z]
        check(f"N={n}: with A, B the two triples, Tr((AB + BA) Z_m) = 6 * 2^N at every inner site and 0 at the ends,"
              " Tr(A^2 Z_m) = Tr(B^2 Z_m) = 0", cross == [0] + [6 * 2 ** n] * (n - 2) + [0] and not any(square))


def main():
    two_frames()

    stored = [line.split('\t') for line in TSV_ORIGINAL.read_text().splitlines()[1:]]
    Hl, Hc = chain(N, LOCAL), chain(N, CEILING)
    rows = []
    for angle in (float(r[0]) for r in stored):
        th = np.deg2rad(angle)
        L = lindbladian_pauli_dephasing(np.cos(th) * Hl + np.sin(th) * Hc, [GAMMA] * N, dephase_letter='Z')
        ev = np.linalg.eigvals(L)
        pair = bottleneck(ev, -ev - 2 * SIGMA)
        rate = bottleneck(ev.real, -ev.real - 2 * SIGMA)
        norm = float(np.linalg.norm(fw.palindrome_residual(L, SIGMA, N, dephase_letter='Z')))
        rows.append((angle, 'Soft' if pair < SOFT_TOL else 'Hard', pair, rate, norm))

    # the stored columns carry seven digits; a value and its stored copy agree when they do
    def same(value, text):
        return abs(value - float(text)) <= 6e-7 * abs(float(text)) or (value < 1e-9 and float(text) < 1e-9)

    check("37 angles, soft at 0 and 90 degrees, hard at the 35 between, as stored",
          len(rows) == 37 and [r[1] for r in rows] == ['Soft'] + ['Hard'] * 35 + ['Soft'] == [s[1] for s in stored])
    check("the rate column is the stored one", all(same(r[3], s[3]) for r, s in zip(rows, stored)))
    check("the norm column is the stored one, rising from 64 to sqrt(10240)",
          all(same(r[4], s[4]) for r, s in zip(rows, stored)) and all(a[4] < b[4] for a, b in zip(rows, rows[1:]))
          and abs(rows[0][4] - 64) < 1e-9 and abs(rows[-1][4] ** 2 - 10240) < 1e-8)
    differs = [r[0] for r, s in zip(rows, stored) if not same(r[2], s[2])]
    check("the pairing column is the stored one at 30 angles and below it at the other seven",
          differs == [17.5, 20.0, 22.5, 45.0, 67.5, 70.0, 72.5]
          and all(r[2] < float(s[2]) for r, s in zip(rows, stored) if r[0] in differs))
    # the two angles of a mirror pair have one spectrum, computed here from two different matrices
    gap = max(max(abs(a[2] - b[2]), abs(a[3] - b[3])) for a, b in zip(rows, rows[::-1]))
    check("both spectral columns are symmetric about 45 degrees", gap < 1e-9, f"largest difference {gap:.1e}")
    print("  the pairing break by angle:", {a: f"{p:.4f}" for a, _, p, _, _ in rows if a in (2.5, 5, 10, 15, 20, 25, 45)})

    with TSV_REGEN.open('w', encoding='utf-8', newline='\n') as f:
        f.write("angle_deg\tverdict\tminimax_pairing\tminimax_rate\tM_norm\n")
        for (ang, v, pair, rate, mn) in rows:
            f.write(f"{ang:.2f}\t{v}\t{pair:.6E}\t{rate:.6E}\t{mn:.6E}\n")
    print(f"regenerated: {TSV_REGEN.relative_to(SCRIPT_DIR.parent).as_posix()}")
    print("ALL PASS")


if __name__ == "__main__":
    main()
