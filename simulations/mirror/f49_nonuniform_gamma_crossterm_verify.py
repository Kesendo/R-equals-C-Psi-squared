"""The F49 cross-term with a rate of its own on every site, on built generators, in whole numbers.

    |{L_H, L_Dc}|^2 = 4 sum_b |L_b|^2 sum_{m not in b} g_m^2 + sum_b G_b (g_i - g_j)^2,

with L_Dc = L_D + (sum g) I, L_b the commutator of bond b = (i, j) on all N sites, and G_b = 4 |L of the bond's ZZ word|^2, for
bond words with both letters in {X, Y} or both Z (docs/proofs/PROOF_F49_NONUNIFORM_GAMMA_EXTENSION.md); a coupling J_b on the
bond multiplies |L_b|^2 and G_b by J_b^2. Couplings and rates are
whole numbers here, so every entry and both sides are too, and they are compared with ==.

  1. Heisenberg, Ising, XY and XY + YX on the chain and on the ring, N = 3, 4, 5: the rates 1, 2, 3, ... at equal couplings, and
     the rates 3, 1, 4, 1, 5 at the couplings 2, 1, 3, 1, 2. At coupling 1 G_b / |L_b|^2 is 4/3, 4, 0, 0, and |L_b|^2 is 96, 32,
     64, 64 times 4^(N-2). The page's decimals are the numbers of the first list over 100 and over 400.
  2. The centre: with L_D + s I in place of L_Dc the left side is larger by 4 (s - sum g)^2 |L_H|^2.
  3. Outside: a word X_i Z_j adds 4 |L_b|^2 g_j^2 per bond, at the site of its Z.
  First, that the built commutator is -i[H, rho] on rho.flatten(): on a word with one Y, whose transpose is its negative.

Usage: python simulations/mirror/f49_nonuniform_gamma_crossterm_verify.py   (about 10 s)
"""
from __future__ import annotations

import sys
from fractions import Fraction

import numpy as np

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

LETTER = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1])}
CLASSES = {"Heisenberg": (["XX", "YY", "ZZ"], Fraction(4, 3), 96), "Ising": (["ZZ"], Fraction(4), 32),
           "XY": (["XX", "YY"], Fraction(0), 64), "XY + YX": (["XY", "YX"], Fraction(0), 64)}
RISING, UNEVEN = (1, 2, 3, 4, 5), (3, 1, 4, 1, 5)     # rates, site by site
EQUAL, MIXED = (1, 1, 1, 1, 1), (2, 1, 3, 1, 2)       # couplings, bond by bond
# Rates 0.1, 0.2, 0.3 are RISING / 10, rates 0.05, 0.10, ... are RISING / 20; the squared norm goes with the square.
DECIMALS = {("Heisenberg", "chain", 3, 100): 163.84, ("Ising", "chain", 3, 100): 61.44, ("XY", "chain", 3, 100): 102.4,
            ("XY + YX", "chain", 3, 100): 102.4, ("Heisenberg", "chain", 3, 400): 40.96,
            ("Heisenberg", "chain", 4, 400): 737.28, ("Heisenberg", "chain", 5, 400): 8437.76,
            ("Ising", "chain", 4, 400): 256.0, ("XY", "chain", 4, 400): 481.28, ("XY + YX", "chain", 4, 400): 481.28,
            ("Heisenberg", "ring", 4, 400): 983.04}


def on_sites(N, letters):
    """The Pauli word with the given {site: letter}, the identity elsewhere."""
    out = np.eye(1, dtype=complex)
    for l in range(N):
        out = np.kron(out, LETTER[letters.get(l, "I")])
    return out


def hamiltonian(N, bonds, words, J=EQUAL):
    return sum(c * on_sites(N, {i: w[0], j: w[1]}) for (i, j), c in zip(bonds, J) for w in words)


def commutator(H):
    """-i[H, .] on rho.flatten(), rho read row by row."""
    Id = np.eye(len(H))
    return -1j * (np.kron(H, Id) - np.kron(Id, H.T))


def dissipator(N, rates):
    """sum_l g_l (Z_l rho Z_l - rho) on rho.flatten()."""
    return sum(g * (np.kron(on_sites(N, {l: "Z"}), on_sites(N, {l: "Z"})) - np.eye(4 ** N)) for l, g in enumerate(rates))


def norm_sq(M):
    """|M|^2, a whole number for a matrix of whole numbers; below 2^53 the float holds it."""
    n = float((M.real ** 2 + M.imag ** 2).sum())
    assert n == int(n) and n < 2 ** 53, f"{n} is not a whole number the float can hold"
    return int(n)


def _bond_LH_norm_sq(N, bond, words):
    return norm_sq(commutator(hamiltonian(N, [bond], words))) if words else 0


def cross_term(L_H, L_D):
    return norm_sq(L_H @ L_D + L_D @ L_H)


def closed_form(N, bonds, words, rates, J=EQUAL):
    total = 0
    for (i, j), c in zip(bonds, J):
        spectators = sum(rates[m] ** 2 for m in range(N) if m not in (i, j))
        G = 4 * _bond_LH_norm_sq(N, (i, j), [w for w in words if w == "ZZ"])
        total += c ** 2 * (4 * _bond_LH_norm_sq(N, (i, j), words) * spectators + G * (rates[i] - rates[j]) ** 2)
    return total


def main():
    H, rho = on_sites(2, {0: "X", 1: "Y"}), np.arange(16).reshape(4, 4)
    assert (commutator(H) @ rho.flatten() == (-1j * (H @ rho - rho @ H)).flatten()).all(), "the built commutator is another map"
    print("1. closed form == built generator, couplings and rates in whole numbers")
    built = {}
    for name, (words, fraction, local) in CLASSES.items():
        for N in (3, 4, 5):
            bond = _bond_LH_norm_sq(N, (0, 1), words)
            G = 4 * _bond_LH_norm_sq(N, (0, 1), [w for w in words if w == "ZZ"])
            assert bond == local * 4 ** (N - 2) and Fraction(G, bond) == fraction, f"{name}, N={N}: {bond}, {G}"
            chain = [(l, l + 1) for l in range(N - 1)]
            for graph, bonds in (("chain", chain), ("ring", chain + [(0, N - 1)])):
                for rates, J in ((RISING[:N], EQUAL), (UNEVEN[:N], MIXED)):
                    L_H = commutator(hamiltonian(N, bonds, words, J))
                    seen = cross_term(L_H, dissipator(N, rates) + sum(rates) * np.eye(4 ** N))
                    said = closed_form(N, bonds, words, rates, J)
                    assert seen == said, f"{name}, {graph}, N={N}, rates {rates}: {seen} built, {said} from the closed form"
                    built[name, graph, N, rates] = seen
            line = ",  ".join(f"{graph} {built[name, graph, N, rates[:N]]}" for graph in ("chain", "ring") for rates in (RISING, UNEVEN))
            print(f"   {name:>10}, N={N}: |L_b|^2 = {bond:>4}, G/|L_b|^2 = {str(fraction):>3};  {line}")
    print(f"   {len(built)} cases; chain and ring each at the rates 1, 2, 3, ... with equal couplings and at 3, 1, 4, 1, 5 with the couplings 2, 1, 3, 1, 2")
    for (name, graph, N, over), decimal in DECIMALS.items():
        assert built[name, graph, N, RISING[:N]] / over == decimal, f"{name}, {graph}, N={N}: {decimal}"
    for over, rates in ((100, "0.1, 0.2, 0.3"), (400, "0.05, 0.10, 0.15, ...")):
        print(f"   rates {rates}: " + ",  ".join(f"{name} {graph} N={N}: {d}" for (name, graph, N, o), d in DECIMALS.items() if o == over))

    print("\n2. the centre: |{L_H, L_D + s}|^2 - |{L_H, L_Dc}|^2 = 4 (s - sum g)^2 |L_H|^2")
    L_H, D = commutator(hamiltonian(3, [(0, 1), (1, 2)], CLASSES["Heisenberg"][0])), dissipator(3, RISING[:3])
    least = cross_term(L_H, D + 6 * np.eye(64))
    for s in (0, 2, 5, 7):
        more = cross_term(L_H, D + s * np.eye(64)) - least
        assert more == 4 * (s - 6) ** 2 * norm_sq(L_H), f"s={s}: {more}"
        print(f"   Heisenberg, N = 3, rates 1, 2, 3, s = {s}: larger by {more}")

    print("\n3. a word X_i Z_j adds 4 |L_b|^2 g_j^2 per bond")
    for N in (3, 4):
        bonds, rates = [(l, l + 1) for l in range(N - 1)], UNEVEN[:N]
        seen = cross_term(commutator(hamiltonian(N, bonds, ["XZ"])), dissipator(N, rates) + sum(rates) * np.eye(4 ** N))
        extra = sum(4 * _bond_LH_norm_sq(N, b, ["XZ"]) * rates[b[1]] ** 2 for b in bonds)
        assert extra > 0 and seen == closed_form(N, bonds, ["XZ"], rates) + extra, f"N={N}: {seen}"
        print(f"   XZ on the chain, N = {N}, rates {', '.join(map(str, rates))}: {seen}, of which {extra} at the sites of the Z")
    print("\nall equal")


if __name__ == "__main__":
    main()
