#!/usr/bin/env python3
"""F80's one line for every Hamiltonian, on every Pauli word, in exact arithmetic.

The mirror Π of a dephasing letter D exchanges D with a partner letter: Y for D = Z and for D = X, Z for D = Y.
It carries each side of an operator ρ over to the other, at a sign read off the word T,

    Π(Tρ) = (−1)^d · Π(ρ)T,    Π(ρT) = (−1)^p · TΠ(ρ),    d letters D and p partners in T,

so in the residual M = ΠLΠ⁻¹ + L + 2σ a word stands on the left if p is odd and on the right if d is odd:

    M(ρ) = −2i·H_p·ρ + 2i·ρ·H_d.

For D = Z, H_p holds the words with an odd number of Y's and H_d those with an odd number of Z's. The proof is
two lines (docs/proofs/PROOF_F80_BLOCH_SIGNWALK.md, "Reach beyond the chain"). This script takes the framework's
own Π, runs all words of up to five sites against all strings, and reads off what F83 and F85 say of the norms.

Everything is integers: a phase is a power of i, a word a tuple of letters.
"""
from __future__ import annotations

import sys
from itertools import product
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from framework.symmetry import pi_action

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

LETTERS = "IXYZ"
BITS = {"I": (0, 0), "X": (1, 0), "Y": (1, 1), "Z": (0, 1)}
NAME = {v: k for k, v in BITS.items()}
PARTNER = {"Z": "Y", "X": "Y", "Y": "Z"}
POWER = {1: 0, 1j: 1, -1: 2, -1j: 3}
UNIT = np.array([1, 1j, -1, -1j])

# one site: a·b = i^PHASE[a, b] · LETTERS[TIMES[a, b]]
MATRIX = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]),
          "Z": np.diag([1, -1])}
TIMES, PHASE = np.zeros((4, 4), int), np.zeros((4, 4), int)
for (i, a), (j, b) in product(enumerate(LETTERS), repeat=2):
    TIMES[i, j], PHASE[i, j] = next((c, k) for c in range(4) for k in range(4)
                                    if np.array_equal(MATRIX[a] @ MATRIX[b], 1j ** k * MATRIX[LETTERS[c]]))

failures = []


def check(text, ok):
    print(f"  [{'ok' if ok else 'FAILED'}] {text}")
    if not ok:
        failures.append(text)


def site_mirror(lamp):
    """Π on one site, read off the framework: the image of each letter and its power of i."""
    pairs = [pi_action(BITS[a], lamp) for a in LETTERS]
    return np.array([LETTERS.index(NAME[bits]) for bits, _ in pairs]), np.array([POWER[phase] for _, phase in pairs])


def words(n):
    return np.array(list(product(range(4), repeat=n)), int).reshape(-1, n)


def index(letters):
    return (letters * 4 ** np.arange(letters.shape[-1])[::-1]).sum(-1)


def odd(w, letter):
    return (w == LETTERS.index(letter)).sum(-1) % 2


def residual(n, lamp):
    """ΠL_TΠ⁻¹ + L_T and L_T for L_T(ρ) = −i[T, ρ], every word T (rows) on every string R (columns).

    Both send R to a multiple of the string T·R; the two arrays hold the multiples.
    """
    image, power = site_mirror(lamp)
    w = words(n)
    t, r = w[:, None, :], w[None, :, :]

    def commutator(b):
        """−i[T, b] = coefficient · i^power · (string T·b)."""
        anticommute = ((t != 0) & (b != 0) & (t != b)).sum(-1) % 2
        return 2 * anticommute, 3 + PHASE[t, b].sum(-1), TIMES[t, b]

    size, phase, string = commutator(r)
    own = size * UNIT[phase % 4]
    back = np.argsort(image)[r]                       # Π⁻¹R = i^(−power of back) · back
    size, phase, turned = commutator(back)
    phase = phase - power[back].sum(-1) + power[turned].sum(-1)
    assert np.array_equal(image[turned], string)
    return own + size * UNIT[phase % 4], own, index(string)


def one_line(n, left_letter, right_letter):
    """−2i·Tρ for the words with an odd number of left_letter, plus 2i·ρT for those with an odd number of right_letter."""
    w = words(n)
    t, r = w[:, None, :], w[None, :, :]
    on_left, on_right = UNIT[PHASE[t, r].sum(-1) % 4], UNIT[PHASE[r, t].sum(-1) % 4]
    return -2j * odd(w, left_letter)[:, None] * on_left + 2j * odd(w, right_letter)[:, None] * on_right


print("1. ΠL_TΠ⁻¹ + L_T = −2i·H_p·ρ + 2i·ρ·H_d, every word T on every string (the light's part of M is zero)")
for lamp in "ZXY":
    for n in (1, 2, 3, 4, 5):
        wrong = int((residual(n, lamp)[0] != one_line(n, PARTNER[lamp], lamp)).sum())
        check(f"D = {lamp}, N = {n}: {4 ** n} words on {4 ** n} strings, {wrong} entries off", wrong == 0)

print("2. What the comparison must refuse, N = 3")
for lamp in "ZXY":
    m = residual(3, lamp)[0]
    third = next(x for x in "XYZ" if x not in (lamp, PARTNER[lamp]))
    for text, left, right in (("the two sides exchanged", lamp, PARTNER[lamp]),
                              (f"{third} in the partner's place", third, lamp)):
        wrong = int((m != one_line(3, left, right)).sum())
        check(f"D = {lamp}, {text}: {wrong} entries off", wrong > 0)

print("3. The classes of F85, D = Z, words without the letter I")
for n, expected in ((2, (3, 4, 2)), (3, (7, 14, 6)), (4, (21, 40, 20))):
    m, w = residual(n, "Z")[0], words(n)
    full = (w != 0).all(-1)
    filled, size = (m != 0).sum(1), abs(m).max(1)
    counts = (int((full & (filled == 0)).sum()), int((full & (filled == 4 ** n) & (size == 2)).sum()),
              int((full & (filled == 4 ** n // 2) & (size == 4)).sum()))
    check(f"{n} letters: {counts[0]} leave nothing, {counts[1]} fill every column with size 2, "
          f"{counts[2]} fill half the columns with size 4", counts == expected and sum(counts) == 3 ** n)

print("4. The norms of F83, D = Z, one Hamiltonian holding all 63 words of 3 sites with integer coefficients")
m, own, string = residual(3, "Z")
w = words(3)
rng = np.random.default_rng(3)
c = rng.integers(1, 10, 64) * rng.choice((-1, 1), 64)
c[0] = 0                                                  # the word III commutes with everything
assert np.count_nonzero(c) == 63
y, z = odd(w, "Y"), odd(w, "Z")
M, L_odd = np.zeros((64, 64), complex), np.zeros((64, 64), complex)
for k in range(64):
    M[string[k], np.arange(64)] += c[k] * m[k]
    L_odd[string[k], np.arange(64)] += c[k] * own[k] * (y[k] != z[k])
image, power = site_mirror("Z")
Pi = np.zeros((64, 64), complex)
Pi[index(image[w]), np.arange(64)] = UNIT[power[w].sum(-1) % 4]
anti = (M - Pi @ M @ Pi.conj().T) / 2


def square(a):
    return int((a.real ** 2 + a.imag ** 2).sum())


h_odd, h_even = 8 * int((c[y != z] ** 2).sum()), 8 * int((c[(y == 1) & (z == 1)] ** 2).sum())
check("M_anti is the commutator with H_odd", np.array_equal(anti, L_odd))
check(f"|M|^2 = {square(M)} = 4*8*{h_odd} + 8*8*{h_even}", square(M) == 32 * h_odd + 64 * h_even)
check(f"|M_anti|^2 = {square(anti)} = 2*8*{h_odd}", square(anti) == 16 * h_odd)
check(f"|M_sym|^2 = {square(M - anti)} = 2*8*{h_odd} + 8*8*{h_even}", square(M - anti) == 16 * h_odd + 64 * h_even)

print()
print(f"{len(failures)} FAILED" if failures else "ALL PASS")
sys.exit(1 if failures else 0)
