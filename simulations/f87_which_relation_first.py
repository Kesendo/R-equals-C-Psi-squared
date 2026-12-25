#!/usr/bin/env python3
"""F87: the first odd moment can belong to a longer relation than the shortest one.

PROOF_F87_WINDOWED_MONOMIAL_CONVERSE.md §5. H is a sum of Pauli strings, each with #Y + #Z odd, under Z dephasing;
M = A + gamma*Q, p_m = Tr(M^m). A d-leg moment Tr(Z_l1 H^a1 ... Z_ld H^ad) with |a| = u is a sum over words of d lights
and u strings. It vanishes unless the strings used an odd number of times cancel their lit masks (a relation) and the
lights cancel the Z-string that relation leaves. So a relation of u strings, u odd, leaving a Z-string on w sites can
appear in p_m from m = 2u + w on, and p_m = 0 for every odd m below the smallest 2u + w. The shortest relation has the
smallest u, which is the girth ell, and need not have the smallest 2u + w.

At that smallest m every string and every light of a word is used once, so the leg moments are sums of signs over the
orders of one relation, and P_{m,d} = (m/d) * sum_l sum_k |U|^2 (F117) is a whole number computed without H.

  Block 1  the route against coefficients known from the full matrix (f87_pascal_gram_positivity.py,
           f87_girth_dichotomy.py): 573440, 143360, 2064384; and two pairs whose bound is not reached
  Block 2  three pairs of six-letter windows: the relations, the bound and the coefficients at the first odd moment
  Block 3  every leg moment of the first pair's seven-string relation against the integer matrix at N = 10
  Block 4  two classes at one moment read on the full 1024-dimensional M, N = 5, exact by CRT

Every block raises on failure. Run: python simulations/f87_which_relation_first.py   (about half a minute)
"""
from __future__ import annotations

import itertools
import sys
from fractions import Fraction
from math import comb, prod

import numpy as np

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass


def placed(templates, N):
    """The window strings of the templates on the open chain, as (label, lit mask, Z-part mask)."""
    out = []
    for t in templates:
        for s in range(N - len(t) + 1):
            word = "I" * s + t + "I" * (N - len(t) - s)
            out.append((word, sum(1 << i for i, c in enumerate(word) if c in "XY"),
                        sum(1 << i for i, c in enumerate(word) if c in "YZ")))
    return out


def odd_relations(strings):
    """Every odd set of placed strings whose lit masks cancel, as (u, w, indices, sites of the Z-string it leaves)."""
    basis, kernel = {}, []
    for i, (_, x, _) in enumerate(strings):
        tag = 1 << i
        while x:
            top = x.bit_length()
            if top not in basis:
                basis[top] = (x, tag)
                break
            x, tag = x ^ basis[top][0], tag ^ basis[top][1]
        else:
            kernel.append(tag)
    found = []
    for pick in range(1, 1 << len(kernel)):
        tag = 0
        for j, t in enumerate(kernel):
            if pick >> j & 1:
                tag ^= t
        idx = [i for i in range(len(strings)) if tag >> i & 1]
        if len(idx) & 1:
            z = 0
            for i in idx:
                z ^= strings[i][2]
            sites = [l for l in range(z.bit_length()) if z >> l & 1]
            found.append((len(idx), len(sites), idx, sites))
    return found


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for a in range(total + 1):
        for rest in compositions(total - a, parts - 1):
            yield (a,) + rest


def leg_signs(strings, idx, order, alphas):
    """For the lights in this order: the leg moment of each composition, as a sum of signs over the orders of the
    strings (in units of 2^N times one common phase)."""
    u, d = len(idx), len(order)
    perms = np.array(list(itertools.permutations(range(u))), dtype=np.int64)
    anti = np.array([[(bin(strings[a][1] & strings[b][2]).count("1") + bin(strings[a][2] & strings[b][1]).count("1")) & 1
                      for b in idx] for a in idx])
    sign = np.ones(len(perms), dtype=np.int64)
    for i in range(u):
        for j in range(i + 1, u):
            sign[(perms[:, i] > perms[:, j]) & (anti[perms[:, i], perms[:, j]] == 1)] *= -1
    lit = np.array([[strings[i][1] >> l & 1 for i in idx] for l in order])
    later = np.cumsum(lit[::-1], axis=0)[::-1] - lit            # lights after slot i that anticommute with string s
    chi = 1 - 2 * (later & 1)
    out = []
    for alpha in alphas:
        slots = [i for i, a in enumerate(alpha) for _ in range(a)]
        word = sign.copy()
        for t, i in enumerate(slots):
            word = word * chi[i][perms[:, t]]
        out.append(int(word.sum()))
    return out


def class_coefficient(strings, N, relations, u, d):
    """P_{m,d} at m = 2u + d for the relations of u strings leaving d sites, at the smallest such m."""
    here = [r for r in relations if r[0] == u and r[1] == d]
    assert len({tuple(r[3]) for r in here}) == len(here), "two relations leave one Z-string: their legs would add"
    alphas = list(compositions(u, d))
    ks = [k for total in range(u + 1) for k in compositions(total, d)]
    C = np.array([[prod(comb(a, b) for a, b in zip(alpha, k)) for alpha in alphas] for k in ks], dtype=np.int64)
    total = 0
    for _, _, idx, sites in here:                               # a rotation of lights and legs together changes nothing
        orders = [(sites[0],) + rest for rest in itertools.permutations(sites[1:])]
        T = np.array([leg_signs(strings, idx, order, alphas) for order in orders], dtype=np.int64).T
        bound = int(np.abs(C).sum(axis=1).max()) * int(np.abs(T).max())
        assert bound ** 2 * len(orders) < 2 ** 63               # every row sum of squares fits an int64
        total += d * sum(int(v) for v in ((C @ T) ** 2).sum(axis=1))
    value = Fraction(2 * u + d, d) * total * 4 ** N
    assert value.denominator == 1
    return int(value)


def first_moment(templates, N):
    strings = placed(templates, N)
    for word, _, z in strings:
        assert bin(z).count("1") & 1, f"{word}: #Y + #Z even"
    rel = odd_relations(strings)
    m = min(2 * u + w for u, w, _, _ in rel)
    classes = {w: class_coefficient(strings, N, rel, u, w) for u, w in sorted({(r[0], r[1]) for r in rel}) if 2 * u + w == m}
    return min(r[0] for r in rel), sorted({(r[0], r[1]) for r in rel}), m, classes


def block1():
    print("BLOCK 1  the route against known coefficients")
    for templates, N, m, expect in ((("IXXZ", "XIXZ"), 5, 7, {1: 573440}), (("IXY", "XZX"), 4, 7, {1: 143360}),
                                    (("XXZ", "XZX"), 4, 9, {3: 2064384})):
        ell, sizes, got_m, classes = first_moment(templates, N)
        assert (got_m, classes) == (m, expect), f"{templates}: {got_m}, {classes}"
        print(f"  {'+'.join(templates)}, N = {N}: relations (u, w) {sizes}, p_{got_m} = {show(classes)}")
    # the bound is a bound: with one Y in every string H^T = -H, and the orders of a relation cancel in every t_j
    for templates, N, first in ((("IXY", "XIY"), 4, 9), (("IIXY", "ZXZY"), 5, 11)):
        ell, sizes, m, classes = first_moment(templates, N)
        assert (m, classes) == (7, {1: 0})
        print(f"  {'+'.join(templates)}, N = {N}: relations {sizes}, the bound is {m} and its class is 0 "
              f"(the first odd moment is p_{first})")
    print("BLOCK 1 PASS")


def show(classes):
    return " + ".join(f"{classes[d]}*gamma^{d}" for d in sorted(classes))


def block2():
    print("BLOCK 2  pairs of six-letter windows")
    rows = ((("XXYIXI", "XZYXZX"), 10, 7, [(7, 3)], 17, None),
            (("XXYIXI", "XZYXZX"), 12, 5, [(5, 9), (7, 3)], 17, {3: 864173258478452736}),
            (("YXYZXI", "XZYXIY"), 12, 5, [(5, 9), (7, 3)], 17, {3: 201646034487607296}),
            (("XXZZIZ", "YZIIYI"), 11, 5, [(5, 7), (7, 3)], 17, {3: 49268978601689088, 7: 2040888057271418880}))
    for templates, N, ell, sizes, m, expect in rows:
        got_ell, got_sizes, got_m, classes = first_moment(templates, N)
        assert (got_ell, got_sizes, got_m) == (ell, sizes, m), f"{templates}: {got_ell}, {got_sizes}, {got_m}"
        assert set(classes) == {d for u, d in sizes if 2 * u + d == m} and min(classes.values()) > 0
        assert expect is None or classes == expect, f"{templates}: {classes}"
        print(f"  {'+'.join(templates)}, N = {N}: ell = {ell}, relations (u, w) {sizes}, p_{m} = {show(classes)}")
    print("BLOCK 2 PASS")


def block3():
    print("BLOCK 3  every leg moment of XXYIXI+XZYXZX's relation against the integer matrix, N = 10")
    N = 10
    strings = placed(("XXYIXI", "XZYXZX"), N)
    [(u, w, idx, sites)] = odd_relations(strings)
    assert (u, w) == (7, 3)
    dim = 1 << N
    x = np.arange(dim)
    light = [1.0 - 2 * (x >> l & 1) for l in range(N)]
    R = np.zeros((dim, dim))                                    # H = i*R: every string holds one Y, so R is real
    for word, lit, z in strings:
        assert word.count("Y") == 1
        R[x ^ lit, x] += prod(light[l] for l in range(N) if z >> l & 1)     # Y|0> = i|1>, Y|1> = -i|0>
    assert np.array_equal(R, -R.T)
    P = [np.eye(dim)]
    while len(P) <= u:
        P.append(P[-1] @ R)                                     # entries below 10^7: exact in doubles
    alphas = list(compositions(u, w))
    signs, full = [], []
    for order in itertools.permutations(sites):
        signs += leg_signs(strings, idx, order, alphas)
        for a, b, c in alphas:                                  # Tr(Z_l1 R^a Z_l2 R^b Z_l3 R^c)
            left = (P[a] * light[order[1]]) @ P[b]
            full.append(int(np.sum((light[order[0]][:, None] * left * light[order[2]]) * P[c].T)))
    unit = next(f // s for f, s in zip(full, signs) if s)       # 2^N and the phase of the one relation
    assert abs(unit) == dim and full == [s * unit for s in signs]
    nonzero = sum(s != 0 for s in signs)
    assert nonzero > len(signs) // 2
    print(f"  {len(signs)} leg moments equal, {nonzero} of them not zero")
    print("BLOCK 3 PASS")


def block4():
    print("BLOCK 4  two classes at one moment on the full M: ZZZZZ + XYIII + IXYII + XZXII, N = 5")
    N, d = 5, 32
    pauli = {"I": np.eye(2, dtype=complex), "X": np.array([[0, 1], [1, 0]], dtype=complex),
             "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1]).astype(complex)}

    def op(word):
        m = np.eye(1, dtype=complex)
        for c in word:
            m = np.kron(m, pauli[c])
        return m

    H = sum(op(w) for w in ("ZZZZZ", "XYIII", "IXYII", "XZXII"))
    A = -1j * (np.kron(H, np.eye(d)) - np.kron(np.eye(d), H.T))
    Q = sum(np.kron(z, z) for z in (op("I" * l + "Z" + "I" * (N - 1 - l)) for l in range(N))).real
    re, im, q = (np.rint(v).astype(np.int64) for v in (A.real, A.imag, Q))
    primes = [2097133, 2097097, 2097041, 2097013]               # all = 1 mod 4, 1024*p^2 < 2^53: exact in doubles
    roots = []
    for p in primes:
        assert p % 4 == 1 and all(p % s for s in range(3, 1449, 2))
        roots.append(next(r for r in (pow(g, (p - 1) // 4, p) for g in range(2, 50)) if r * r % p == p - 1))
    modulus = prod(primes)
    r = int((abs(re) + abs(im) + 4 * abs(q)).sum(axis=1).max())  # |Tr(M^m)| <= d^2 * r^m, r the largest row sum
    assert modulus > 2 * d * d * r ** 7
    value = {}
    for gamma in (1, 2, 3, 4):
        residues = {m: [] for m in (1, 3, 5, 7)}
        for p, r in zip(primes, roots):
            M = ((re + r * im + gamma * q) % p).astype(float)
            M2 = np.mod(M @ M, p)
            M3 = np.mod(M2 @ M, p)
            M4 = np.mod(M2 @ M2, p)
            residues[1].append(int(np.trace(M)) % p)
            for m, (left, right) in {3: (M2, M), 5: (M3, M2), 7: (M4, M3)}.items():
                residues[m].append(int(np.mod(left * right.T, p).sum()) % p)
        for m, res in residues.items():
            v = sum(r * (modulus // p) * pow(modulus // p, -1, p) for r, p in zip(res, primes)) % modulus
            value[m, gamma] = v - modulus if v > modulus // 2 else v
    assert all(value[m, g] == 0 for m in (1, 3, 5) for g in (1, 2, 3, 4))
    # p_7 is odd in gamma: four values fix its four coefficients
    V = [[Fraction(g) ** e for e in (1, 3, 5, 7)] + [Fraction(value[7, g])] for g in (1, 2, 3, 4)]
    for i in range(4):
        V[i] = [v / V[i][i] for v in V[i]]
        for j in range(4):
            if j != i:
                V[j] = [a - V[j][i] * b for a, b in zip(V[j], V[i])]
    coefficients = {e: int(V[i][4]) for i, e in enumerate((1, 3, 5, 7)) if V[i][4]}
    assert coefficients == {1: 573440, 5: 5160960}, coefficients
    print(f"  p_1 = p_3 = p_5 = 0, p_7 = {show(coefficients)}")
    print("BLOCK 4 PASS")


if __name__ == "__main__":
    block1()
    block2()
    block3()
    block4()
    print("ALL BLOCKS PASS")
