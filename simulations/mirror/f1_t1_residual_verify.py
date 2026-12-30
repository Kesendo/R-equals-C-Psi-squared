"""The F1 residual under T1 amplitude damping, on built generators.

    |M(L_Z + T1)|^2 = 2^(N+2) n_YZ |H'|^2  +  4^(N-1) [3 sum g^2 + 4 (sum g)^2],        g = the T1 rates,

with H' the Hamiltonian without its truly bilinears (XX, YY, ZZ, which add nothing) and n_YZ the number of letters Y and Z in a
bilinear of H', the same for all of them. M is `palindrome_residual` of `framework/lindblad.py`, in the orthonormal Pauli-string
basis (docs/proofs/PROOF_F1_T1_RESIDUAL_CLOSED_FORM.md).

The checks use rates like 1/4, 1, 9/4: their roots are exact, so every entry of M is a multiple of 1/16 and both sides are compared
with ==. The decimal rates the page quotes are printed beside them.

  1. no T1: M = 0 for Z-dephasing alone and with Heisenberg
  2. T1 alone, N = 2..5: the closed form, and its two coefficients 3 and 4 solved back from two built norms
  3-5. T1 beside Heisenberg, beside Heisenberg and Z-dephasing, beside the soft XY + YX: the squared norms add
  6. the one-site matrix M_l behind the two coefficients
  7. the halves under Pi: |(M - Pi M Pi^-1)/2|^2 = 4^(N-1) sum g^2, |(M + Pi M Pi^-1)/2|^2 = 4^(N-1) [2 sum g^2 + 4 (sum g)^2]

Usage: python simulations/mirror/f1_t1_residual_verify.py   (a few seconds)
"""
from __future__ import annotations

import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from framework.lindblad import lindbladian_z_plus_t1, palindrome_residual  # noqa: E402
from framework.pauli import _build_bilinear  # noqa: E402
from framework.symmetry import build_pi_full  # noqa: E402

UNIFORM = (0.25,) * 5
UNEVEN = (0.25, 1.0, 2.25, 0.25, 4.0)


def norm_sq(M):
    return float((M.real ** 2 + M.imag ** 2).sum())


def chain(N, words):
    """sum of the words on the bonds of the open chain; the zero matrix for no words."""
    if not words:
        return np.zeros((2 ** N, 2 ** N), dtype=complex)
    return _build_bilinear(N, [(b, b + 1) for b in range(N - 1)], [(w[0], w[1], 1.0) for w in words])


def residual(N, words, z_rates, t1_rates):
    return palindrome_residual(lindbladian_z_plus_t1(chain(N, words), list(z_rates), list(t1_rates)), sum(z_rates), N)


def t1_only(N, rates, local=3, cross=4):
    """4^(N-1) [local sum g^2 + cross (sum g)^2]."""
    return 4 ** (N - 1) * (local * sum(g * g for g in rates) + cross * sum(rates) ** 2)


HEISENBERG, SOFT = ("XX", "YY", "ZZ"), ("XY", "YX")


def section_1_no_t1():
    print("(1) no T1: M = 0")
    for N in (2, 3, 4):
        rates = [0.25, 1.0, 4.0, 2.25][:N]
        alone, beside = norm_sq(residual(N, (), rates, [0.0] * N)), norm_sq(residual(N, HEISENBERG, rates, [0.0] * N))
        assert alone == 0.0 == beside, f"N={N}: {alone}, {beside}"
        print(f"  N={N}, Z rates {rates}: |M|^2 = {alone} alone, {beside} with Heisenberg")


def section_2_t1_alone():
    print("\n(2) T1 alone: |M|^2 = 4^(N-1) [3 sum g^2 + 4 (sum g)^2]")
    for N in (2, 3, 4, 5):
        seen = [norm_sq(residual(N, (), [0.0] * N, rates[:N])) for rates in (UNIFORM, UNEVEN)]
        assert seen == [t1_only(N, UNIFORM[:N]), t1_only(N, UNEVEN[:N])], f"N={N}: {seen}"
        # [sum g^2, (sum g)^2] (a, b) = |M|^2 / 4^(N-1), solved in fractions
        (p, q), (r, s) = [[Fraction(sum(g * g for g in v[:N])), Fraction(sum(v[:N])) ** 2] for v in (UNIFORM, UNEVEN)]
        u, v = (Fraction(x) / 4 ** (N - 1) for x in seen)
        a, b = (u * s - q * v) / (p * s - q * r), (p * v - r * u) / (p * s - q * r)
        assert (a, b) == (3, 4), f"N={N}: ({a}, {b})"
        print(f"  N={N}: {seen[0]} at rates {list(UNIFORM[:N])}, {seen[1]} at {list(UNEVEN[:N])}; coefficients ({a}, {b})")
    print("  the page's decimals (built, closed form):")
    for N in (2, 3, 4, 5):
        rows = []
        for rates in ([0.1] * N, [0.05 * (l + 1) for l in range(N)]):
            rows.append(f"{norm_sq(residual(N, (), [0.0] * N, rates)):.6f}, {t1_only(N, rates):.6f}")
        print(f"  N={N}: rates 0.1: {rows[0]};   rates 0.05, 0.10, ...: {rows[1]}")


def section_3_to_5_the_norms_add():
    for number, title, words, with_z in ((3, "Heisenberg", HEISENBERG, False), (4, "Heisenberg and Z-dephasing", HEISENBERG, True),
                                         (5, "XY + YX (soft)", SOFT, False)):
        print(f"\n({number}) T1 beside {title}: |M|^2 is the sum of the two")
        for N in (3, 4):
            z_rates = [1.0, 0.25, 4.0, 2.25][:N] if with_z else [0.0] * N
            beside, alone, both = (norm_sq(residual(N, w, z, t)) for w, z, t in
                                   ((words, z_rates, [0.0] * N), ((), [0.0] * N, UNEVEN[:N]), (words, z_rates, UNEVEN[:N])))
            size = 2 ** (N + 2) * norm_sq(chain(N, words)) if words == SOFT else 0.0        # n_YZ = 1 in XY and in YX
            assert beside == size and alone == t1_only(N, UNEVEN[:N]) and both == beside + alone, f"N={N}: {beside}, {alone}, {both}"
            print(f"  N={N}: {beside} + {alone} = {both}")
    print(f"  at T1 rates 0.1, N=3: {norm_sq(residual(3, SOFT, [0.0] * 3, [0.1] * 3)):.4f}")


def section_6_one_site():
    print("\n(6) the one-site matrix M_l = Pi D Pi^-1 + D at rate 1, letters I, X, Y, Z")
    D, Pi = np.zeros((4, 4), dtype=complex), build_pi_full(1)
    paulis = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1.0, -1.0])]
    lower = np.array([[0, 1], [0, 0]], dtype=complex)                            # (X + iY)/2
    for j, P in enumerate(paulis):
        out = lower @ P @ lower.T - 0.5 * (lower.T @ lower @ P + P @ lower.T @ lower)
        D[:, j] = [np.trace(Q @ out) / 2 for Q in paulis]
    by_hand = np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1j], [0, 0, 1j, 0]])   # I <-> X, Z -> iY, Y -> iZ
    assert np.array_equal(Pi, by_hand), "the framework's one-site mirror is not I <-> X, Y <-> iZ"
    turned = Pi @ D @ Pi.conj().T
    M = turned + D
    for name, A in (("D", D), ("Pi D Pi^-1", turned), ("M_l", M)):
        print(f"  {name}:")
        for letter, row in zip("IXYZ", A):
            print(f"    {letter} | " + " ".join(f"{(z.real if z.imag == 0 else z):>8}" for z in row))
    order = [0, 1, 3, 2]                                                         # the framework keeps its letters as I, X, Z, Y
    assert np.array_equal(M[np.ix_(order, order)], residual(1, (), [0.0], [1.0])), "not the residual of the framework's own generator"
    size, trace = norm_sq(M), complex(np.trace(M))
    assert (size, trace) == (7.0, -4.0), f"{size}, {trace}"
    assert np.array_equal(np.diag(M), [-0.5, -0.5, -1.5, -1.5]) and np.count_nonzero(M) == 6
    print(f"  |M_l|^2 = {size}, tr M_l = {trace.real}: 7 sum g^2 + (16/4) [(sum g)^2 - sum g^2] = 3 sum g^2 + 4 (sum g)^2, times 4^(N-1)")


def halves(N, rates):
    M, Pi = residual(N, (), [0.0] * N, rates), build_pi_full(N)
    turned = Pi @ M @ Pi.conj().T
    return norm_sq((M - turned) / 2), norm_sq((M + turned) / 2)


def section_7_halves():
    print("\n(7) T1 alone, the two halves under Pi: 4^(N-1) sum g^2 and 4^(N-1) [2 sum g^2 + 4 (sum g)^2]")
    for N in (2, 3, 4):
        for rates in (UNIFORM[:N], UNEVEN[:N]):
            seen = halves(N, rates)
            assert seen == (t1_only(N, rates, 1, 0), t1_only(N, rates, 2, 4)), f"N={N}, {rates}: {seen}"
            print(f"  N={N}, rates {list(rates)}: {seen[0]} and {seen[1]}")
    for rates in ([0.1] * 3, [0.1, 0.2, 0.3]):
        print(f"  N=3, rates {rates}: " + " and ".join(f"{x:.4f}" for x in halves(3, rates)))


def main():
    section_1_no_t1()
    section_2_t1_alone()
    section_3_to_5_the_norms_add()
    section_6_one_site()
    section_7_halves()
    print("\nall equal")


if __name__ == "__main__":
    main()
