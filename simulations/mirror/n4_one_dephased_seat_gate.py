#!/usr/bin/env python3
"""One dephased seat on two, three or four sites: a palindrome is coloured, or its seat is blind.  Exact, in whole numbers.

The gate of docs/proofs/PROOF_ONE_DEPHASED_SEAT_FOUR_SITES.md.  H is Heisenberg bonds of any real strength on the sites
0, 1, 2, 3 with at most one letter field on each site; the jump is Z on site 0, the seat.  If the spectrum of L pairs, a
unitary W commutes with H and anticommutes with Z_0 (F158, (f5)), so the trace of every product of H's and an odd number
of Z_0's is zero: the odd words vanish.  The gate shows that they cannot all vanish at real numbers when the fields lie
on more than one letter, or on Z, and kappa(J), which is zero when the seat is blind, is not zero.

Names: s, t, u = J01, J02, J03, the seat's bonds; p, q, r = J12, J13, J23, the bonds among the others; x0 the field on the seat
along X; xj, yj, zj the fields on the site j.  A pattern such as XxYY names the letters of the seat and of the sites 1, 2,
3: a capital is a field that is not zero, x one along X of any strength, 0 no field.

  G1  the words, read from 8 x 8 blocks, are the traces of ordinary 16 x 16 matrices
  G2  the letters on the states that G^2 tells apart are products of the 8 x 8 matrices
  G3  the short steps as identities on four sites: the laws of the Y fields and of the Z fields, and the light that walks on
  G4  the cases: every pattern of letters with every set of seat bonds, each closed by exact elimination
  G5  the split covers every row: rows of small whole numbers are sent through it, and their odd words are read modulo a prime
  G6  the other way round: what has to stay open stays open

Every comparison is an equality of whole numbers or of polynomials with whole coefficients.  Requires python-flint.
Run: python simulations/mirror/n4_one_dephased_seat_gate.py"""
import functools
import itertools
import math
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

import numpy as np
from flint import Ordering, fmpq, fmpq_mat, fmpq_poly, fmpz_mpoly_ctx, fmpz_poly

NAMES = 's t u p q r x0 x1 x2 x3 y1 y2 y3 z1 z2 z3'.split()
CTX = fmpz_mpoly_ctx.get(NAMES, Ordering.degrevlex)
VAR = dict(zip(NAMES, CTX.gens()))
IDX = {n: i for i, n in enumerate(NAMES)}
ZERO, ONE = CTX.constant(0), CTX.constant(1)
BONDS = 's t u p q r'.split()
ENDS = {'s': (0, 1), 't': (0, 2), 'u': (0, 3), 'p': (1, 2), 'q': (1, 3), 'r': (2, 3)}
ORDER = 'p q r z1 z2 z3 y1 y2 y3 x1 x2 x3 x0 s t u'.split()                 # solved for first, other things equal
LIMIT = 120                                                                 # seconds for one case before it counts as open


# ---------------------------------------------------------------- matrices {(row, column): (real part, imaginary part)}
def add(M, i, j, re, im=ZERO):
    a, b = M.get((i, j), (ZERO, ZERO))
    M[(i, j)] = (a + re, b + im)


def clean(M):
    return {k: v for k, v in M.items() if v[0] != 0 or v[1] != 0}


def mul(X, Y):
    rows = {}
    for (k, j), v in Y.items():
        rows.setdefault(k, []).append((j, v))
    d = {}
    for (i, k), (a, b) in X.items():
        for j, (c, e) in rows.get(k, ()):
            o = d.get((i, j), (ZERO, ZERO))
            d[(i, j)] = (o[0] + a * c - b * e, o[1] + a * e + b * c)
    return clean(d)


def chain(*Ms):
    X = Ms[0]
    for M in Ms[1:]:
        X = mul(X, M)
    return X


def scale(M, f):
    return {k: (a * f, b * f) for k, (a, b) in M.items()}


def plus(X, Y, f=1):
    d = dict(X)
    for k, (a, b) in Y.items():
        add(d, *k, f * a, f * b)
    return clean(d)


def trace(M):
    re = im = ZERO
    for (i, j), (a, b) in M.items():
        if i == j:
            re += a
            im += b
    return re, im


def eye(n):
    return {(i, i): (ONE, ZERO) for i in range(n)}


def dagger(M):
    return {(b, a): (x, -y) for (a, b), (x, y) in M.items()}


def bit(b, j):
    """the spin of site j = 1, 2, 3 in the basis state b of the three other sites, 0 = up"""
    return (b >> (3 - j)) & 1


def flipped(b, j):
    return b ^ (1 << (3 - j))


# ---------------------------------------------------------------- the row and its words
class Row:
    """H = [[A, B], [B^+, C]] in the spin of the seat.  With X on every other site of the lower half it reads
    H = [[A0, G], [G, A1]]: G = B XXX is a real symmetric matrix, and A1 is A0 with the Y and the Z fields reversed."""

    def __init__(self, values):
        v = {n: ZERO for n in NAMES}
        v.update({n: CTX.constant(x) if isinstance(x, int) else x for n, x in values.items()})
        self.v = v
        self.a = a = (v['s'], v['t'], v['u'])
        A = [{}, {}]
        for side in (0, 1):
            sign = 1 - 2 * side
            for b in range(8):
                for J, i, j in ((v['p'], 1, 2), (v['q'], 1, 3), (v['r'], 2, 3)):
                    same = bit(b, i) == bit(b, j)
                    add(A[side], b, b, J if same else -J)
                    if not same:
                        add(A[side], flipped(flipped(b, i), j), b, 2 * J)
                for j in (1, 2, 3):
                    e = 1 - 2 * bit(b, j)
                    add(A[side], b, b, e * (a[j - 1] + sign * v[f'z{j}']))
                    add(A[side], flipped(b, j), b, v[f'x{j}'], sign * e * v[f'y{j}'])
        self.A = [clean(A[0]), clean(A[1])]
        G = {}
        for b in range(8):
            f = b ^ 7
            add(G, f, b, v['x0'])
            for j in (1, 2, 3):
                if bit(f, j) == 0:
                    add(G, flipped(f, j), b, 2 * a[j - 1])
        self.gpow = {1: clean(G), 0: eye(8)}
        self.apow = [{0: eye(8), 1: self.A[0]}, {0: eye(8), 1: self.A[1]}]
        if v['x0'] != 0:
            N = clean({(flipped(b, j), b): (2 * a[j - 1], ZERO) for b in range(8) for j in (1, 2, 3) if bit(b, j) == 0})
            x, S, P = v['x0'], {}, eye(8)
            for k in range(4):                              # x0^4 (x0 + N)^-1 = x0^3 - x0^2 N + x0 N^2 - N^3, as N^4 = 0
                S = plus(S, scale(P, (-1) ** k * x ** (3 - k)))
                P = mul(P, N)
            self.gpow[-1] = {(i ^ 7, j): z for (i, j), z in S.items()}
            assert not P and mul(self.gpow[1], self.gpow[-1]) == scale(eye(8), x ** 4)

    def g(self, i):
        """G^i; for negative i times a power of x0"""
        if i not in self.gpow:
            e = 1 if i > 0 else -1
            self.gpow[i] = mul(self.g(i - e), self.gpow[e])
        return self.gpow[i]

    def ak(self, side, k):
        if k not in self.apow[side]:
            self.apow[side][k] = mul(self.ak(side, k - 1), self.A[side])
        return self.apow[side][k]

    def odd(self, word):
        """word = ((k1, i1), (k2, i2), ...): tr(A^k1 G^i1 A^k2 G^i2 ...) begun on the upper half minus the same begun on
        the lower half; every odd power of G changes the half.  Real part and imaginary part, both zero when the row pairs."""
        assert sum(i for _, i in word) % 2 == 0
        out = []
        for side in (0, 1):
            X = eye(8)
            for k, i in word:
                X = mul(X, mul(self.ak(side, k), self.g(i)))
                side ^= i & 1
            out.append(trace(X))
        return [out[0][0] - out[1][0], out[0][1] - out[1][1]]


def kappa(J, one=1):
    """det(e0, L e0, L^2 e0, ...), L the Laplacian weighted by the bonds J, the seat first; one: the number 1 of the kind of J"""
    n = len(J)
    L = [[sum((J[i][k] for k in range(n) if k != i), 0 * one) if i == j else -J[i][j] for j in range(n)] for i in range(n)]
    w = [[one if i == 0 else 0 * one for i in range(n)]]
    for _ in range(n - 1):
        w.append([sum((L[i][j] * w[-1][j] for j in range(n)), 0 * one) for i in range(n)])
    return det(w)


def det(M):
    if len(M) == 1:
        return M[0][0]
    return sum(((-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(len(M)) if M[0][j] != 0), 0 * M[0][0])


# ---------------------------------------------------------------- word lists: ((k1, i1), (k2, i2), ...) stands for A^k1 G^i1 A^k2 G^i2 ...
def two(k1, k2, exps):
    return [((k1, i), (k2, j)) for i in exps for j in exps if k1 != k2 or j >= i]


def one(ks, exps):
    return [((k, i),) for k in ks for i in exps]


def patterns(nb, total):
    """A^k1 G A^k2 G ... with nb single G's and k1 + k2 + ... = total, up to turning round and reading backwards"""
    seen, out = set(), []
    for ks in itertools.product(range(total + 1), repeat=nb):
        if sum(ks) == total:
            key = min(b[i:] + b[:i] for b in (ks, ks[::-1]) for i in range(nb))
            if key not in seen:
                seen.add(key)
                out.append(tuple((k, 1) for k in key))
    return out


def necklaces(letters, n, keep=lambda w: True):
    """words of length n in the letters, up to turning round and reading backwards"""
    seen, out = set(), []
    for w in itertools.product(letters, repeat=n):
        turns = [w[i:] + w[:i] for i in range(n)]
        key = min(turns + [r[::-1] for r in turns])
        if key not in seen and keep(turns):
            out.append(key)
        seen.add(key)
    return out


CACHE = {}


def built(kind, vals, *more):
    key = (kind.__name__, more, tuple(sorted((n, str(f)) for n, f in vals.items())))
    if key not in CACHE:
        CACHE[key] = kind(vals) if kind is Row else kind(built(Row, vals), *more)
    return CACHE[key]


def raw(ws):
    return lambda vals: (f for w in ws for f in built(Row, vals).odd(w))


def lettered(kind, ws, *more):
    return lambda vals: (built(kind, vals, *more).word(w) for w in ws)


def levels(seat_field, z_fields):
    """the word lists, short words first"""
    if seat_field:
        L = [two(1, 1, (-1, 1)), two(1, 1, (-1, 1, 3)) + two(2, 1, (-1, 1)), two(1, 1, (-3, -1, 1, 3)),
             two(2, 2, (-1, 1)) + two(3, 1, (-1, 1)), two(2, 1, (-1, 1, 3)), patterns(4, 3), two(3, 2, (-1, 1)),
             two(2, 1, (-3, -1, 1, 3)), patterns(4, 4), two(3, 3, (-1, 1)), two(4, 1, (-1, 1)), two(4, 2, (-1, 1))]
        Z = [one((1, 2), (0, 2, -2)) + one((1,), (4, 6)), one((3,), (0, 2, -2)), one((4,), (0, 2, -2))]
    else:
        L = [two(1, 1, (1,)) + two(2, 1, (1,)) + two(1, 1, (1, 3)), patterns(4, 3), patterns(2, 5) + patterns(4, 4),
             patterns(2, 6) + patterns(6, 3), patterns(4, 5), patterns(4, 6), patterns(4, 7)]
        Z = [one((1, 2, 3), (0, 2, 4)) + one((1,), (6,)), one((4,), (0, 2, 4)), one((5,), (0, 2, 4))]
    return [raw(w + (Z[i] if z_fields and i < len(Z) else [])) for i, w in enumerate(L)]


# ---------------------------------------------------------------- no field on the seat, X and Y fields: the states G^2 tells apart
TURNED = (0b011, 0b101, 0b110)                              # site i up, the two others down, for i = 1, 2, 3
SINGLE = (0b100, 0b010, 0b001)                              # site i down


class ThreeStates:
    """All three seat bonds present.  G/2 restricted to the three states TURNED is M = [[0, u, t], [u, 0, s], [t, s, 0]];
    the squares of its eigenvalues differ from the other eigenvalues of G^2/4, which are 0 and n = s^2 + t^2 + u^2, and
    M is a polynomial in M^2.  Letters, C the block of A0 on these states:
      T  through the states where G^2 = 0;  R  through those where G^2 = 4n;  K  first through 4n, then through 0"""

    def __init__(self, row):
        a, A = row.a, row.A[0]
        block = lambda R, C: clean({(i, j): A[(r, c)] for i, r in enumerate(R) for j, c in enumerate(C) if (r, c) in A})
        n = sum((z * z for z in a), ZERO)
        M = clean({(i, j): (a[3 - i - j], ZERO) for i in range(3) for j in range(3) if i != j})
        F1, F3, av = block(TURNED, SINGLE), block(TURNED, (7,)), clean({(i, 0): (a[i], ZERO) for i in range(3)})
        off = plus(scale(eye(3), n), mul(av, dagger(av)), -1)                          # n times the projector off a
        onto = mul(F1, av)
        self.L = {'M': M, 'C': block(TURNED, TURNED), 'T': chain(F1, off, dagger(F1)),
                  'R': plus(mul(onto, dagger(onto)), scale(mul(F3, dagger(F3)), n)),
                  'K': mul(onto, dagger(chain(F1, off, block(SINGLE, SINGLE), av)))}

    def word(self, w):
        return trace(chain(*(self.L[x] for x in w)))[1]


class FourStates:
    """Exactly one seat bond missing: i and j are the seat's neighbours, k is the site not joined to it.  G^2/4 is n = (J_0i)^2 + (J_0j)^2
    on four states and 0 on the others.  Matrices stand in the basis e with vectors that are not normalised, so that no
    root appears.  A letter and its flip (complex conjugation and the turn J = G/(2 sqrt n)) are added and subtracted:
      e, d    from the block of A0 on the four states;   S0, T0  from A0 taken once through the others and back;
      S1, T1  the same with one more A0 among the others
    d is made of a and b in `leaves` alone, and it is zero where both are"""

    def __init__(self, row, i, j, k):
        A, s, t = row.A[0], row.a[i - 1], row.a[j - 1]
        assert row.a[k - 1] == 0 and row.v['x0'] == 0 and all(row.v[f'z{m}'] == 0 for m in (1, 2, 3))
        self.n = n = s * s + t * t
        state = lambda a, b, c: (a << (3 - i)) | (b << (3 - j)) | (c << (3 - k))
        self.e = e = [{state(1, 0, c): s, state(0, 1, c): t} for c in (0, 1)] + [{state(1, 1, c): ONE} for c in (0, 1)]
        self.f = f = [{state(0, 0, c): ONE} for c in (0, 1)] + [{state(1, 0, c): -t, state(0, 1, c): s} for c in (0, 1)]

        def block(U, V, weight):
            M = {}
            for a in range(4):
                for b in range(4):
                    for x, cx in U[a].items():
                        for y, cy in V[b].items():
                            if (x, y) in A:
                                add(M, a, b, weight[a] * cx * cy * A[(x, y)][0], weight[a] * cx * cy * A[(x, y)][1])
            return clean(M)
        we, wf = (ONE, ONE, n, n), (n, n, ONE, ONE)                                    # n / norm^2
        inner, out, back, rest = block(e, e, we), block(e, f, we), block(f, e, wf), block(f, f, wf)
        rest = plus(scale(rest, 4), scale(eye(4), trace(rest)[0]), -1)                 # a multiple of 1 only mixes S1 with S0
        self.L = {}
        for a, b, M in (('e', 'd', inner), ('S0', 'T0', mul(out, back)), ('S1', 'T1', chain(out, rest, back))):
            turned = self.flip(M)
            S, T = plus(scale(M, n), turned), plus(scale(M, n), turned, -1)
            self.L[a], self.L[b] = (reduced(X, (s, t, n)) for X in (plus(scale(S, 4), scale(eye(4), trace(S)[0]), -1), T))

    def flip(self, M):
        n = self.n
        f = {(0, 0): n, (1, 1): n, (0, 1): n ** 2, (1, 0): ONE}
        return {(3 - a, 3 - b): (x * f[(a // 2, b // 2)], -y * f[(a // 2, b // 2)]) for (a, b), (x, y) in M.items()}

    def word(self, w):
        re, im = trace(chain(*(self.L[x] for x in w)))
        assert re == 0
        return im


def reduced(M, known):
    """M divided by a common divisor of its entries, made of factors of the polynomials known, which do not vanish.  A common
    factor that can vanish stays: where it does, M is zero, and that has to show"""
    g = None
    for x in M.values():
        for z in x:
            if z != 0:
                g = z if g is None else g.gcd(z)
    if g is None:
        return M
    g /= without(g, {str(b) for a in known for b in factors(a)})
    return M if g == 1 else {k: (x / g if x != 0 else x, y / g if y != 0 else y) for k, (x, y) in M.items()}


def flip_words(even, odd, n):
    """words with an odd number of odd letters (the others are zero of themselves) that do not equal their own mirror image"""
    ok = lambda turns: sum(x in odd for x in turns[0]) % 2 == 1 and not set(turns) & {r[::-1] for r in turns}
    return necklaces(even + odd, n, ok)


# ---------------------------------------------------------------- polynomials
def degs(f):
    return dict(zip(NAMES, f.degrees()))


def form(f):
    return len({sum(map(int, m)) for m in f.to_dict()}) == 1


def coeffs(f, v):
    i, d = IDX[v], {}
    for m, c in f.to_dict().items():
        mm = list(m)
        mm[i] = 0
        d.setdefault(int(m[i]), {})[tuple(mm)] = c
    return {k: CTX.from_dict(x) for k, x in d.items()}


def prim(f):
    return f if f == 0 else f.primitive()[1]


def remainder(f, c, v):
    """lead(c)^k f - (a multiple of c), of lower degree in v than c"""
    a, b = coeffs(f, v), coeffs(c, v)
    m, lead = max(b), b[max(b)]
    while a and max(a) >= m:
        n = max(a)
        top = a.pop(n)
        a = {k: x * lead for k, x in a.items()}
        for k, x in b.items():
            if k < m:
                a[n - m + k] = a.get(n - m + k, ZERO) - top * x
        a = {k: x for k, x in a.items() if x != 0}
    return sum((x * VAR[v] ** k for k, x in a.items()), ZERO)


def subst(f, v, n, d):
    """f at v = n/d times a power of d"""
    if f == 0 or degs(f)[v] == 0:
        return f
    c = coeffs(f, v)
    K = max(c)
    return prim(sum((a * n ** k * d ** (K - k) for k, a in c.items()), ZERO))


FACTORS = {}


def factors(f):
    """the irreducible factors of f, sign normalised; f is not zero"""
    assert f != 0
    key = str(f) if len(f) < 300 else None
    if key in FACTORS:
        return FACTORS[key]
    out = []
    try:
        parts = f.factor()[1]
    except OverflowError:                                       # flint cannot sort factors with very long coefficients
        raise Open('coefficients too long') from None
    for a, _ in parts:
        d = a.to_dict()
        out.append(a if d[min(d)] > 0 else -a)
    if key:
        FACTORS[key] = out
    return out


def product(fs):
    o = ONE
    for a in fs:
        o *= a
    return o


def without(f, names):
    """f without the factors whose names are listed"""
    return f if f == 0 else product([a for a in factors(f) if str(a) not in names])


def sturm(cs):
    """number of distinct real roots of the integer polynomial with the coefficients cs, constant term first"""
    p = fmpz_poly(cs)
    if p.degree() < 1:
        return 0
    seq = [p, p.derivative()]
    while seq[-1].degree() > 0:
        a, b = seq[-2], seq[-1]
        e = a.degree() - b.degree() + 1
        r = (a * int(b[b.degree()]) ** (e + e % 2)) % b     # an even power of the leading coefficient keeps the sign
        if r.degree() < 0:
            break
        g = abs(int(r.content()))
        seq.append(fmpz_poly([-int(c) // g for c in r.coeffs()]))
    sign = lambda x: (x > 0) - (x < 0)
    at = lambda f, end: sign(int(f[f.degree()])) * (1 if end > 0 or f.degree() % 2 == 0 else -1)
    changes = lambda end: sum(1 for x, y in zip(seq, seq[1:]) if at(x, end) != at(y, end))
    return changes(-1) - changes(1)


def slim(fs, names, most=30, longest=300):
    """replace a condition by its combination with another of the same degree wherever that is shorter; what is left has
    the same common zeros where the factors in names do not vanish"""
    fs = sorted(fs, key=len)
    head = [f for f in fs if len(f) <= longest]
    head, tail = head[:most], head[most:] + [f for f in fs if len(f) > longest]
    again = True
    while again:
        again = False
        for i, j in itertools.permutations(range(len(head)), 2):
            f, g = head[i], head[j]
            if f == 0 or g == 0 or len(g) > len(f) or f.total_degree() != g.total_degree():
                continue
            df, ratios = f.to_dict(), {}
            for m, c in g.to_dict().items():
                if m in df:
                    h = abs(df[m].gcd(c))
                    k = (df[m] / h, c / h)
                    ratios[k] = ratios.get(k, 0) + 1
            if ratios:
                a, b = max(ratios, key=ratios.get)
                h = f * b - g * a                           # b is not zero, so f may be replaced by h beside g
                if len(h) < len(f):
                    head[i] = without(h, names)
                    again = True
    out, seen = [], set()
    for f in sorted((f for f in head if f != 0), key=len) + tail:
        if str(f) not in seen:
            seen.add(str(f))
            out.append(f)
    return out


# ---------------------------------------------------------------- exact elimination over the real numbers
class Open(Exception):
    """the elimination did not close; vals: the place where it stopped"""

    def __init__(self, text, vals=None):
        super().__init__(text)
        self.vals = vals


class Place:
    """One place in the tree.
      vals   the row's numbers as polynomials in the unknowns still free, up to a common factor that is not zero
      raw    conditions: polynomials that vanish when the row pairs
      nz     polynomials that do not vanish
      cons   [(v, c)]: c = 0, not solvable for v; a condition is replaced by its resultant with c before it is used
      van    polynomials that vanish because others in raw do; a condition with such a factor says nothing new
      level  how many word lists have been read"""

    def __init__(self, vals, raw, nz, cons=(), van=(), level=0):
        self.vals, self.raw, self.nz, self.cons, self.van, self.level = vals, list(raw), list(nz), list(cons), list(van), level

    def but(self, **k):
        d = dict(vals=self.vals, raw=self.raw, nz=self.nz, cons=self.cons, van=self.van, level=self.level)
        d.update(k)
        return Place(**d)


class Elimination:
    """Can all words vanish at real numbers where the polynomials in `nonzero` do not?  close() proves that they cannot,
    or raises Open.  Every step is a complete alternative or a necessary condition:
      factor      a product vanishes when one of its factors does; factors that do not vanish are dropped
      squares     a sum of squares with one sign, or a form in two unknowns without a real root, vanishes only where all
                  its terms do, or both unknowns
      solve       c v + d = 0: either c = 0 = d, or c is not zero and v = -d/c everywhere
      eliminate   a condition of higher degree in every unknown becomes a constraint, the others their resultants with it
      line        two unknowns left: a common real zero of forms is a real zero of their greatest common divisor"""

    def __init__(self, vals, nonzero, levels, limit=LIMIT, dear=(14, 300), cap=700, first=()):
        self.levels, self.limit, self.dear, self.cap = levels, limit, dear, cap
        self.order = [*first, *(v for v in ORDER if v not in first)]
        self.root = Place(dict(vals), [], nonzero)
        self.nodes = self.used = 0
        self.steps = dict.fromkeys(('squares', 'solve', 'eliminate', 'line'), 0)

    def close(self):
        self.start = time.time()
        self.node(self.root)
        return self

    # ---- which factors can vanish
    def alive(self, f, nz):
        return [a for a in factors(f) if str(a) not in nz and not self.positive(a, nz)]

    def squares(self, a):
        """polynomials that all vanish where a does, when a is a sum of squares of one sign or a form in two unknowns
        without a real root; otherwise None"""
        d = a.to_dict()
        if len({c > 0 for c in d.values()}) == 1 and all(int(e) % 2 == 0 for m in d for e in m):
            return [product([VAR[NAMES[i]] for i, e in enumerate(m) if e]) for m in d]
        used = [v for v, e in degs(a).items() if e]
        return [VAR[v] for v in used] if len(used) == 2 and form(a) and self.real_roots(a, used[0]) == 0 else None

    def positive(self, a, nz):
        q = self.squares(a)
        return q is not None and any(all(str(b) in nz for b in factors(m)) for m in q)

    @staticmethod
    def real_roots(a, v):
        """number of real roots of the form a in two unknowns, v one of them, by Sturm's theorem in whole numbers"""
        n = a.total_degree()
        cs = [0] * (n + 1)
        for m, c in a.to_dict().items():
            cs[int(m[IDX[v]])] += int(c)
        return sturm(cs) + (1 if cs[n] == 0 else 0)

    # ---- moving to a smaller place
    def solved(self, P, v, n, d):
        """v = n/d, d not zero"""
        K = max([degs(f)[v] for f in P.vals.values() if f != 0] + [0])
        out = {name: sum((a * n ** k * d ** (K - k) for k, a in coeffs(f, v).items()), ZERO) if f != 0 else f
               for name, f in P.vals.items()}
        g = None
        for f in out.values():
            if f != 0:
                g = f if g is None else g.gcd(f)
        if g is not None and g != 1:
            out = {name: (f / g if f != 0 else f) for name, f in out.items()}
        go = lambda f: subst(f, v, n, d)
        nz = [go(f) for f in P.nz] + [d]
        names = {str(b) for f in nz if f != 0 for b in factors(f)}
        assert g is None or any(f == 0 for f in nz) or without(g, names).total_degree() == 0          # g does not vanish here
        return Place(out, slim(self.tidy(map(go, P.raw), names, set()), names), nz, [(w, go(c)) for w, c in P.cons],
                     [f for f in map(go, P.van) if f != 0], P.level)

    def tidy(self, fs, names, seen):
        """conditions without the factors that cannot vanish; long ones are left out, which only weakens what is known"""
        out = []
        for f in fs:
            if f != 0 and len(f) <= self.cap:
                f = without(f, names)
                if str(f) not in seen:
                    seen.add(str(f))
                    out.append(f)
        return out

    def words(self, P):
        """the conditions of the next word list at this place"""
        names = {str(b) for f in P.nz for b in factors(f)}
        new = self.tidy(self.levels[P.level](P.vals), names, {str(f) for f in P.raw})
        self.used = max(self.used, P.level + 1)
        return P.but(raw=slim(P.raw + new, names), level=P.level + 1)

    # ---- the tree
    def node(self, P):
        self.nodes += 1
        if time.time() - self.start > self.limit:
            raise Open(f'time, {self.nodes} places')
        if any(f == 0 for f in P.nz):                             # a quantity that is not zero would be
            return
        for k, (v, c) in enumerate(P.cons):                       # a constraint that has fallen apart
            fs = [] if c == 0 else factors(c)
            if len(fs) == 1 and degs(fs[0])[v] >= 2:
                continue
            rest = P.cons[:k] + P.cons[k + 1:]
            if c == 0:
                self.node(P.but(cons=rest))
            for x in fs:
                self.node(P.but(cons=rest + [(v, x)]) if degs(x)[v] >= 2 else P.but(raw=P.raw + [x], cons=rest))
            return
        nz = {str(b) for a in P.nz for b in factors(a)}
        van = {str(factors(a)[0]) for a in P.van if len(factors(a)) == 1}
        while True:
            red = {}
            for f in P.raw:
                fs = self.reduced(f, P.cons, nz)
                if fs is None:
                    return
                for g in fs:
                    if not any(str(a) in van for a in g):
                        red[tuple(sorted(map(str, g)))] = g
            keep = []
            for k in sorted(red, key=lambda k: (len(k), sum(map(len, k)))):
                if not any(set(j) <= set(k) for j in keep):
                    keep.append(k)
            if keep:
                left = sorted({v for fs in red.values() for a in fs for v, e in degs(a).items() if e}, key=NAMES.index)
                if len(left) <= 2 and self.line(red, nz, left):
                    self.steps['line'] += 1
                    return
                best = min(keep, key=lambda k: self.cost(red[k], nz))
                simple = sum(len(f) - 1 for f in P.vals.values() if f != 0) <= 3
                if self.cost(red[best], nz) < self.dear[0 if simple else 1] or P.level >= len(self.levels):
                    break
            elif P.level >= len(self.levels):
                raise Open('every condition read vanishes at ' + ', '.join(f'{n} = {str(f)[:60]}' for n, f in P.vals.items() if f != 0), P.vals)
            P = self.words(P)
        if len(left) <= 2 and P.level >= len(self.levels) and self.cost(red[best], nz) >= 400:
            raise Open(f'real points left on the line {left}')
        found = []
        for a in sorted(red[best], key=len):
            self.branch(a, P.but(nz=P.nz + found))
            found.append(a)

    def reduced(self, f, cons, nz):
        """what f = 0 says under the constraints: a list of necessary conditions, each the list of its factors that can
        vanish; None: f cannot vanish.  With a constraint c quadratic in v the remainder of f by c is linear in v and can
        be solved for v; the resultant is free of v"""
        out = []
        for v, c in cons:
            if f == 0:
                return out
            f = without(f, nz)
            if degs(f)[v] == 0:
                continue
            if f.gcd(c).total_degree() > 0:
                return out
            if degs(c)[v] == 2:
                g = prim(remainder(f, c, v))
                if g == 0:
                    return out
                if len(g) <= 400 and all(degs(g)[w] == 0 for w, _ in cons if w != v):
                    fs = self.alive(g, nz)
                    if not fs:
                        return None
                    out.append(fs)
            if len(f) * len(c) > 60000 or f.total_degree() > 60:
                return out
            f = prim(f.resultant(c, v))
        if f != 0:
            fs = self.alive(f, nz)
            if not fs:
                return None
            out.append(fs)
        return out

    def cost(self, fs, nz):
        c = 0
        for a in fs:
            w = self.linear(a, nz)
            c += (1 if self.squares(a) is not None or len(a) == 1 and w else
                  (3 + len(a) if w[2] else 20 + 4 * len(a)) if w else 400 + 20 * len(a))
        return c

    def linear(self, a, nz):
        """(v, coefficient, is the coefficient known not to vanish) for the best unknown in which a is linear"""
        best, deg = None, degs(a)
        for v in NAMES:
            if deg[v] == 1:
                c = coeffs(a, v)[1]
                known = all(str(b) in nz for b in factors(c))
                w = (not known, len(c), self.order.index(v))
                if best is None or w < best[0]:
                    best = (w, v, c, known)
        return best and best[1:]

    def branch(self, a, P):
        """a = 0"""
        q = self.squares(a)
        if q is not None and len(a) > 1:
            self.steps['squares'] += 1
            self.node(P.but(raw=P.raw + q, van=P.van + [a]))
            return
        nz = {str(b) for f in P.nz for b in factors(f)}
        w = self.linear(a, nz)
        if w:
            self.steps['solve'] += 1
            v, c, known = w
            d = coeffs(a, v).get(0, ZERO)
            if not known:
                self.node(P.but(raw=P.raw + [c, d], van=P.van + [a]))
            self.node(self.solved(P, v, -d, c))
            return
        deg = degs(a)
        self.steps['eliminate'] += 1
        v = min((v for v in NAMES if deg[v] > 0), key=lambda v: (deg[v], v in nz, v not in ('p', 'q', 'r')))
        self.node(P.but(cons=P.cons + [(v, a)]))

    def line(self, red, nz, left):
        """at most two unknowns occur in the conditions and all are forms: apart from the origin a common real zero is a
        real zero of their greatest common divisor"""
        G = None
        for fs in red.values():
            f = product(fs)
            if not form(f):
                return False
            G = f if G is None else G.gcd(f)
        return any(v in nz for v in left) and (G.total_degree() == 0 or not self.alive(G, nz))


# ---------------------------------------------------------------- conditions read as linear equations; algebraic places
class Field:
    """Q[a]/(f), f irreducible, given by its whole coefficients, constant term first"""

    def __init__(self, cs):
        self.f = fmpq_poly([fmpq(int(c)) for c in cs])

    def __call__(self, cs):
        return fmpq_poly([fmpq(int(c)) if not isinstance(c, fmpq) else c for c in cs]) % self.f

    def mul(self, x, y):
        return (x * y) % self.f

    def inv(self, x):
        g, a, _ = x.xgcd(self.f)
        assert g.degree() == 0
        return (a / g[0]) % self.f

    def poly(self, d):
        """{(e, k): c} -> the polynomial with the coefficient sum of c a^e at the power k of a second unknown"""
        by = {}
        for (e, k), c in d.items():
            by.setdefault(k, {})[e] = by.get(k, {}).get(e, 0) + int(c)
        out = [self([by.get(k, {}).get(e, 0) for e in range(max(by.get(k, {0: 0})) + 1)]) for k in range(max(by, default=-1) + 1)]
        return self.cut(out)

    @staticmethod
    def cut(A):
        while A and A[-1] == 0:
            A = A[:-1]
        return A

    def rem(self, A, B):
        """A modulo B, whose leading coefficient is 1"""
        while len(A) >= len(B):
            c, k = A[-1], len(A) - len(B)
            A = self.cut([x if i < k else (x - self.mul(c, B[i - k])) % self.f for i, x in enumerate(A)][:-1])
        return A

    def quotient(self, A, B):
        """A/B where B divides A and has leading coefficient 1"""
        Q = []
        while len(A) >= len(B):
            c, k = A[-1], len(A) - len(B)
            Q = [c] + Q
            A = [x if i < k else (x - self.mul(c, B[i - k])) % self.f for i, x in enumerate(A)][:-1]
        assert not self.cut(A)
        return Q

    def gcd(self, polys):
        """the greatest common divisor over the field, leading coefficient 1"""
        G = []
        for A in polys:
            while A:
                iv = self.inv(A[-1])
                A = [self.mul(c, iv) for c in A]
                G, A = A, self.rem(G, A) if len(G) >= len(A) else G
        return G


def combination(K, rows):
    """Gauss over K on polynomials {monomial: coefficient}: is a single monomial a combination of them?  Returns those found."""
    done, zero = [], K([0])

    def take(r, c, q):
        return {k: v for k in set(r) | set(q) for v in [(r.get(k, zero) - K.mul(c, q.get(k, zero))) % K.f] if v != 0}
    for r in rows:
        for p, q in done:
            if p in r:
                r = take(r, r[p], q)
        if r:
            p = max(r, key=lambda k: (sum(k), k))
            iv = K.inv(r[p])
            r = {k: K.mul(iv, v) for k, v in r.items()}
            done = [(a, take(q, q[p], r) if p in q else q) for a, q in done] + [(p, r)]
    return [p for p, q in done if len(q) == 1]


def split(f, names):
    """f as {monomial in the names: coefficient free of them}"""
    ix, d = [IDX[n] for n in names], {}
    for m, c in f.to_dict().items():
        mm = list(m)
        for i in ix:
            mm[i] = 0
        d.setdefault(tuple(int(m[i]) for i in ix), {})[tuple(mm)] = c
    return {k: CTX.from_dict(v) for k, v in d.items()}


def null_vector(M):
    """for k rows of k + 1 entries: their maximal minors with alternating sign, and the common divisor taken out of them"""
    full = [(-1) ** j * det([r[:j] + r[j + 1:] for r in M]) for j in range(len(M) + 1)]
    g = None
    for f in full:
        if f != 0:
            g = f if g is None else g.gcd(f)
    return [f / g if f != 0 else f for f in full], g


def the_word(row, w):
    """the one part of an odd word that is not zero of itself"""
    re, im = row.odd(w)
    assert re == 0 or im == 0
    return im if re == 0 else re


# ---------------------------------------------------------------- the cases
LIVE = {2: 's', 3: 'stp', 4: 'stupqr'}                      # the bonds of a piece with 2, 3, 4 sites, the seat first
PATTERNS = {2: ('XY', 'XZ', '0Z'),
            3: ('XxY', 'XYY', 'XxZ', 'XYZ', 'XZZ', '0XY', '0xZ', '0ZZ'),
            4: ('XxxY', 'XxYY', 'XYYY', 'XxxZ', 'XxYZ', 'XYYZ', 'XxZZ', 'XYZZ', 'XZZZ', '0XxY', '0xxZ', '0XYZ', '0xZZ', '0ZZZ')}
SUPPORTS = {2: ('s',), 3: ('st', 's', 't'), 4: ('stu', 'st', 'su', 'tu', 's', 't', 'u')}


def bonds(vals, n):
    """the bond matrix of a piece with n sites"""
    J = [[ZERO] * n for _ in range(n)]
    for b, (i, j) in ENDS.items():
        if j < n:
            J[i][j] = J[j][i] = vals.get(b, ZERO)
    return J


class Leaf:
    """One case of the split.
      letters  the seat, then the other sites; a capital is a field that is not zero, x one along X of any strength
      support  the seat bonds that are not zero
      vals     the numbers of the row as polynomials in the unknowns, up to a common factor that does not vanish
      nz       polynomials that do not vanish in this case, kappa(J) among them
      at       the values of the unknowns that give back a row of this case, up to a common factor
      how      what the elimination is told beyond its word lists
      close()  shows that the odd words do not all vanish at real numbers in this case, and says how; or raises Open"""

    def __init__(self, letters, support, put=None, nonzero=(), lists=None, by=None, at=dict, **how):
        n, self.letters, self.support, self.at, self.by, self.how = len(letters), letters, support, at, by, how
        self.vals = {b: VAR[b] for b in LIVE[n] if b not in 'stu' or b in support}
        self.vals.update({f'{c.lower()}{j}': VAR[f'{c.lower()}{j}'] for j, c in enumerate(letters) if c != '0'})
        self.vals.update(put or {})
        self.kappa = kappa(bonds(self.vals, n), ONE)
        assert self.kappa != 0
        self.nz = [self.vals[b] for b in support] + [self.vals[f'{c.lower()}{j}'] for j, c in enumerate(letters) if c.isupper()]
        self.nz += [*nonzero, self.kappa]
        self.lists = lists or levels(letters[0] == 'X', 'Z' in letters)

    def close(self):
        if self.by:
            return self.by(self)
        c = Elimination(self.vals, self.nz, self.lists, **self.how).close()
        return f'{c.nodes}/{c.used}'


def three_state_lists():
    first = ['MRT', 'MMRMT', 'MMRT', 'MMTMTT', 'MMTRTT', 'CMT', 'CMR', 'CRT', 'KM', 'KMM']
    more = [w for w in necklaces('MCTR', 3) if ''.join(w) not in first] + necklaces('MCT', 4)
    return [lettered(ThreeStates, tuple(first)), lettered(ThreeStates, tuple(more)), raw(patterns(4, 3)),
            raw(patterns(2, 5) + patterns(4, 4))]


def four_state_lists(i, j, k):
    even, odd = ['e', 'S0', 'S1'], ['d', 'T0', 'T1']
    first = [('S0', 'd', 'e'), ('S0', 'T0', 'e'), ('S1', 'd', 'e'), ('T0', 'T1', 'd'), ('S0', 'S1', 'd')]
    more = [w for w in flip_words(even, odd, 3) if min(v[m:] + v[:m] for v in (w, w[::-1]) for m in range(3)) not in
            [min(v[m:] + v[:m] for v in (f, f[::-1]) for m in range(3)) for f in first]]
    lists = [first, more, flip_words(even[:2], odd[:2], 4), flip_words(even[:2], odd[:2], 5)]
    return [lettered(FourStates, tuple(ws), i, j, k) for ws in lists]


def leaves():
    """every case of the split by name"""
    s, t, u, p, q, r, x1, x2, y1, y2, y3 = (VAR[n] for n in 's t u p q r x1 x2 y1 y2 y3'.split())
    out = {}
    for n in PATTERNS:
        for P, S in itertools.product(PATTERNS[n], SUPPORTS[n]):
            if (P, S) in (('XxYY', 'stu'), ('XYYY', 'stu')) or P == '0XxY' and S != 'stu':
                continue                                        # split further below, or the light walks on
            out[f'{P} {S}'] = Leaf(P, S, lists=three_state_lists() if P == '0XxY' else None)
    # a field on the seat, two or three fields along Y, all seat bonds present: the two laws of G3 fix u : t, or the fields
    out['XxYY stu, u = t'] = Leaf('XxYY', 'stu', {'u': t, 'y3': -y2})
    out['XxYY stu, u = -t'] = Leaf('XxYY', 'stu', {'u': -t, 'y3': -y2}, by=two_y)
    out['XYYY stu, t = s, u = -s'] = Leaf('XYYY', 'stu', {'t': s, 'u': -s, 'y3': -y1 - y2})
    null = [t ** 2 * u ** 2 * (t ** 2 - u ** 2), s ** 2 * u ** 2 * (u ** 2 - s ** 2), s ** 2 * t ** 2 * (s ** 2 - t ** 2)]
    out['XYYY stu, squares differ'] = Leaf(
        'XYYY', 'stu', {f'y{j + 1}': y1 * null[j] for j in range(3)}, by=three_y,
        at=lambda v: {**v, 'y1': Fraction(v['y1'], v['t'] ** 2 * v['u'] ** 2 * (v['t'] ** 2 - v['u'] ** 2))})
    # no field on the seat, one Y, two bonds at the seat.  The letter d is diag(b - a, a + b, -a - b, a - b) in the two
    # combinations a and b of the bonds that are named below, so the places are: a not 0; a = 0, b not 0; both 0
    k, m = s * s, lambda s, t: (s - t) ** 2 * s * s             # the bonds times k or m
    xxy, back = ('x1', 'x2', 'y3'), lambda b: lambda v: {**v, **{n: v[n] * m(v['s'], v[b]) for n in xxy}}
    # the seat joined to 1 and 2, Y on 3: x1 is not zero.  At a = b = 0 the word S0 T0 e gives x2, so it is read first
    a, b = s * s * q + t * t * r, s * t * (s + t) - (s - t) ** 2 * p
    L, name = four_state_lists(1, 2, 3), '0XxY st, '
    then = 'S0 S0 T0 e|S0 S1 T0|S0 S0 S0 T0 e|S0 T0 e e e|S0 T0 e e|S1 T0 e|S0 T1 e'.split('|')
    out[name + 'a not 0'] = Leaf('0XxY', 'st', None, [a], L)
    out[name + 'a = 0, b not 0'] = Leaf('0XxY', 'st', {'s': s * k, 't': t * k, 'p': p * k, 'q': -t * t * r, 'r': r * k,
                                                       **{n: VAR[n] * k for n in xxy}}, [b], L)
    out[name + 'a = b = 0'] = Leaf('0XxY', 'st', {'s': s * m(s, t), 't': t * m(s, t), 'p': s * t * (s + t) * s * s,
                                                  'q': -t * t * r * (s - t) ** 2, 'r': r * m(s, t)}, at=back('t'),
                                   lists=[lettered(FourStates, tuple(tuple(w.split()) for w in ws), 1, 2, 3) for ws in (('S0 T0 e',), then)],
                                   first=('x2',), cap=3000)
    # the seat joined to 1 and 3, Y on 3: x1 and x2 are not both zero
    a, b = s * s * p + u * u * r, s * u * (s + u) - (s - u) ** 2 * q
    L, name = four_state_lists(1, 3, 2), '0XxY su, '
    out[name + 'x2 = 0'] = Leaf('0xxY', 'su', {'x2': ZERO}, [x1], L)
    out[name + 'x1 = 0'] = Leaf('0xxY', 'su', {'x1': ZERO}, [x2], L)
    out[name + 'a not 0'] = Leaf('0xxY', 'su', None, [x1, x2, a], L)
    out[name + 'a = 0, b not 0'] = Leaf('0xxY', 'su', {'s': s * k, 'u': u * k, 'p': -u * u * r, 'q': q * k, 'r': r * k,
                                                       **{n: VAR[n] * k for n in xxy}}, [x1, x2, b], L)
    out[name + 'a = b = 0'] = Leaf('0xxY', 'su', {'s': s * m(s, u), 'u': u * m(s, u), 'p': -u * u * r * (s - u) ** 2,
                                                  'q': s * u * (s + u) * s * s, 'r': r * m(s, u)}, [x1, x2], by=on_both, at=back('u'))
    return out


def two_y(leaf):
    """XxYY with u = -t and y3 = -y2: the words A G^i A G^j are linear in 1, p, q, r and x1/x0, and four of them leave one
    direction; there a longer word does not vanish"""
    s, t, x0, y2 = (VAR[n] for n in ('s', 't', 'x0', 'y2'))
    row, M = Row(leaf.vals), []
    for w in ((-1, 3), (-1, 5), (1, 5), (3, 5)):
        d = split(the_word(row, tuple((1, i) for i in w)), ('p', 'q', 'r', 'x1', 'y2'))
        assert all(k[4] == 1 and sum(k[:4]) <= 1 for k in d)
        M.append([d.get((*(int(i == k) for i in range(1, 5)), 1), ZERO) * (x0 if k == 4 else ONE) for k in range(5)])
    null, g = null_vector(M)
    want = [t * t - s * s, s * t * (s + t), s * t * (t - s), ZERO, s * s - t * t]
    assert null == want or null == [-f for f in want]
    assert {str(f) for f in factors(g)} <= {'s', 't', 'x0'}     # so the four rows have rank four at every s, t, x0 not zero
    D = t * t - s * s                                           # were D zero, p or q alone would stand against 1
    last = the_word(Row({'s': s * D, 't': t * D, 'u': -t * D, 'p': want[1], 'q': want[2], 'x0': x0 * D, 'x1': -x0 * D,
                         'y2': y2 * D, 'y3': -y2 * D}), ((2, -1), (1, 1)))
    assert last == -256 * t ** 3 * y2 ** 3 * x0 * D ** 7        # the row stands times D and G^-1 times (x0 D)^4
    return "p = st/(t-s), q = st/(t+s), r = 0, x1 = -x0; there the word through A^2, G^-1, A', G is -256i t^3 y2^3/x0^3"


def three_y_words(leaf):
    """the coefficients of the words A G^i A G^j in 1, p, q, r; every word is linear in the fields along Y"""
    row, out = Row(leaf.vals), {}
    for w in two(1, 1, (-3, -1, 1, 3, 5)):
        f = the_word(row, w)
        if f != 0:
            assert set(split(f, ('y1',))) == {(1,)}
            d = split(without(f, {'s', 't', 'u', 'x0'}), ('p', 'q', 'r', 'y1'))
            assert all(k[3] == 1 and sum(k[:3]) <= 1 for k in d)
            out[(w[0][1], w[1][1])] = [d.get((*(int(i == k) for i in range(1, 4)), 1), ZERO) for k in range(4)]
    return out


def symmetric(f):
    """f is symmetric in s, t, u, even in x0: {(k1, k2, k3, m): c} with f = sum c e1^k1 e2^k2 e3^k3 x0^(2m), where e1, e2, e3
    are the elementary symmetric functions of s, t, u.  Exact: what is left over is zero"""
    s, t, u, x0 = (VAR[n] for n in ('s', 't', 'u', 'x0'))
    e1, e2, e3, out = s + t + u, s * t + s * u + t * u, s * t * u, {}
    while f != 0:
        a, c = max((tuple(int(m[IDX[n]]) for n in ('s', 't', 'u', 'x0')), int(c)) for m, c in f.to_dict().items())
        assert a[0] >= a[1] >= a[2] and a[3] % 2 == 0
        k = (a[0] - a[1], a[1] - a[2], a[2], a[3] // 2)
        out[k] = c
        f -= c * e1 ** k[0] * e2 ** k[1] * e3 ** k[2] * x0 ** a[3]
    return out


E3 = fmpz_mpoly_ctx.get(['e2', 'e3', 'X'], Ordering.lex)


def three_y(leaf):
    """XYYY, the squares of the seat bonds pairwise different: the 4 x 4 minors of three_y_words have no common real zero.
    Without the factors s, t, u, x0, s +- t, s +- u, t +- u a minor is symmetric in s, t, u, so it is a polynomial in
    e1 = s + t + u, e2 = st + su + tu, e3 = stu and X = x0^2; it is a form, so e1 is 0 or 1"""
    s, t, u = VAR['s'], VAR['t'], VAR['u']
    rows = three_y_words(leaf)
    walls = {'s', 't', 'u', 'x0'} | {str(factors(f)[0]) for f in (s - t, s - u, t - u, s + t, s + u, t + u)}
    e2, e3, X = E3.gens()

    def minor(ks):
        f = without(det([rows[k] for k in ks]), walls)
        assert f != 0 and form(f)
        d = symmetric(f)
        at = lambda ok: sum((c * e2 ** k[1] * e3 ** k[2] * X ** k[3] for k, c in d.items() if ok(k)), 0 * e2)
        return at(lambda k: True), at(lambda k: k[0] == 0)      # at e1 = 1, and at e1 = 0
    head = ((-1, 3), (-1, 5), (1, 5))
    M = [minor(head + (k,)) for k in ((-3, 1), (3, 5), (-3, -1), (-3, 3))]
    names = lambda f: {str(a) for a, _ in f.factor()[1]}
    # e1 = 0: only e2 = 0 or e3 = 0 is left; e3 = 0 is a wall, and e2 = 0 is s^2 + t^2 + u^2 = e1^2 - 2 e2 = 0
    zero = M[0][1].resultant(M[1][1], 'X')
    assert zero != 0 and names(zero) <= {'e2', 'e3'}
    # e1 = 1: X goes first, then e3; the walls are e3 = 0, e2 = e3, which is (s+t)(s+u)(t+u) = 0, and disc = 0
    R = [M[i][0].resultant(M[j][0], 'X') for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3))]
    R = [[a for a, _ in f.factor()[1] if str(a) not in ('e3', 'e2 - e3')] for f in R]
    assert all(len(f) == 1 for f in R)
    R, ground = [f[0] for f in R], None
    for f in R[1:]:
        g = R[0].resultant(f, 'e3')
        assert g != 0
        d = {int(m[0]): int(c) for m, c in g.to_dict().items()}
        g = fmpz_poly([d.get(i, 0) for i in range(max(d) + 1)])
        ground = g if ground is None else ground.gcd(g)
    disc = e2 ** 2 - 4 * e2 ** 3 - 4 * e3 + 18 * e2 * e3 - 27 * e3 ** 2     # ((s-t)(s-u)(t-u))^2 at e1 = 1
    double = 0
    for a, _ in ground.factor()[1]:
        if a.degree() == 1 and int(a[1]) + 2 * int(a[0]) == 0:  # e2 = 1/2: s^2 + t^2 + u^2 = 0
            continue
        K = Field(a.coeffs())
        up = lambda f: K.poly({(int(m[0]), int(m[1])): c for m, c in f.to_dict().items()})
        G = K.gcd([up(f) for f in R])
        for wall in map(up, (e3, disc)):                        # take out the zeros that lie on the walls
            while len(G) > 1 and len(H := K.gcd([G, wall])) > 1:
                G = K.quotient(G, H)
        if len(G) == 1:
            continue
        # a double zero e3 = c, where the three rows of the head are dependent: two minors that leave the head
        double += 1
        c = K.mul(G[1], K([fmpq(-1, 2)]))
        assert len(G) == 3 and K.mul(c, c) == G[0]
        more = []
        for ks in (((-1, 3), (-1, 5), (-3, 1), (3, 5)), ((-1, 3), (-1, 5), (-3, 1), (-3, -1))):
            d = {}
            for m, z in minor(ks)[0].to_dict().items():
                w = K([0] * int(m[0]) + [int(z)])
                for _ in range(int(m[1])):
                    w = K.mul(w, c)
                d[int(m[2])] = (d.get(int(m[2]), K([0])) + w) % K.f
            more.append(K.cut([d.get(i, K([0])) for i in range(max(d) + 1)]))
        assert all(more) and len(K.gcd(more)) == 1
    return f'{len(rows)} words, {len(ground.factor()[1])} polynomials for e2 to look at, {double} of them off the walls, no common zero'


SR = fmpz_mpoly_ctx.get(['s', 'r'], Ordering.lex)


def on_both(leaf):
    """0XxY, J02 = 0, x1 x2 not zero, p = -u^2 r/s^2 and q = s u (s+u)/(s-u)^2; s = u would make b = 2 s^3 zero.  One word
    gives x2 : x1, and six more are then linear in 1, x1^2, y3^2"""
    s, u, r, x1 = (VAR[n] for n in ('s', 'u', 'r', 'x1'))
    name = lambda f: str(factors(f)[0])
    known = {'s', 'u', 'r', name(s - u), name(s + u), name(s * s + u * u)}
    assert {'r', name(s + u)} <= {str(f) for f in factors(leaf.kappa)}                 # r = 0 and s = -u are blind
    word = built(FourStates, leaf.vals, 1, 3, 2).word
    first = split(without(word(('S0', 'T0', 'e')), known | {'y3'}), ('x1', 'x2'))
    assert set(first) == {(1, 0), (0, 1)}
    c1, c2 = first[(1, 0)], first[(0, 1)]                       # c1 x1 + c2 x2 = 0
    g = without(c2, known)
    top, low = 6 * s ** 2 * (s ** 2 + u ** 2), u * (u ** 2 - s ** 2)
    assert g in (low * r - top, top - low * r)
    pairs = lambda f: {(int(m[IDX['s']]), int(m[IDX['r']])): c for m, c in f.to_dict().items()}    # at u = 1

    def ratios(f):                                              # the irreducible factors of f(s) with a real root off s = 0, 1, -1
        return [a for a, _ in f.factor()[1] if a not in (fmpz_poly(w) for w in ([0, 1], [1, 1], [-1, 1])) and sturm(a.coeffs()) > 0]
    flat = lambda f: SR.from_dict(pairs(f))
    line = lambda d: fmpz_poly([d.get((i, 0), 0) for i in range(max(d)[0] + 1)])                  # when r does not occur
    # g = 0, so r = top/low; then c1 = 0 as well, which fixes s : u, and a single product of the fields has to vanish
    here = ratios(line(pairs(subst(c1, 'r', top, low))))
    assert len(here) == 1
    K = Field(here[0].coeffs())
    r0 = K.mul(K([0, 0, 6, 0, 6]), K.inv(K([1, 0, -1])))
    rows = []
    for w in (flip_words(['e', 'S0', 'S1'], ['d', 'T0', 'T1'], 3) + flip_words(['e', 'S0'], ['d', 'T0'], 4)
              + [('S0', 'T0', 'e', 'e', 'e'), ('S0', 'T0', 'T0', 'T0', 'e'), ('S0', 'S0', 'S0', 'T0', 'e')]):
        f = {}
        for m, c in (word(w).to_dict() if word(w) != 0 else {}).items():
            v = K([0] * int(m[IDX['s']]) + [int(c)])
            for _ in range(int(m[IDX['r']])):
                v = K.mul(v, r0)
            key = tuple(int(m[IDX[n]]) for n in ('x1', 'x2', 'y3'))
            f[key] = (f.get(key, K([0])) + v) % K.f
        rows.append({key: v for key, v in f.items() if v != 0})
    assert combination(K, sorted(filter(None, rows), key=len))
    # g not zero, so x2 = -c1 x1/c2
    known.add(name(g))
    rows = []
    for w in (('S0', 'T0', 'e', 'e'), ('S0', 'S0', 'T0', 'e'), ('S0', 'T0', 'T0', 'T0', 'e'), ('S0', 'S1', 'T0'),
              ('S1', 'T0', 'e'), ('S0', 'T1', 'e')):
        d = split(without(subst(word(w), 'x2', -c1 * x1, c2), known | {'x1', 'y3'}), ('x1', 'y3'))
        assert d and set(d) <= {(0, 0), (2, 0), (0, 2)}
        rows.append([d.get(m, ZERO) for m in ((0, 0), (2, 0), (0, 2))])
    minors = [without(det(list(c)), known) for c in itertools.combinations(rows, 3)]
    assert all(f != 0 for f in minors)
    left, met = {}, []
    for a in map(flat, factors(minors[0])):                     # r goes; what is left is an equation for s : u
        some = (line({tuple(map(int, m)): c for m, c in h.to_dict().items()})
                for f in minors[1:] for h in [a.resultant(flat(f), 'r')] if h != 0)
        ground = next(some)
        for h in itertools.islice(some, 3):
            ground = ground.gcd(h)
        left.update({str(f): f for f in ratios(ground)})
    for a in left.values():
        K = Field(a.coeffs())
        G, wall = K.gcd([K.poly(pairs(f)) for f in minors]), K.poly(pairs(g))
        met += [a] if len(G) > 1 else []
        while len(G) > 1 and len(H := K.gcd([G, wall])) > 1:    # the zeros with g = 0 are the ones seen above
            G = K.quotient(G, H)
        assert len(G) == 1
    assert met == here                                          # and the search does come upon them
    return (f'{len(minors)} minors of six words, {len(left.keys() | {str(here[0])})} polynomials for s : u to look at; the minors have no '
            'common zero but where the first word leaves x1 : x2 open, and there a product of the fields would be zero: at u = 1 where '
            f"{str(here[0]).replace('*', '').replace('x', 's').replace('+ (-', '- ').replace(')', '')} = 0, "
            f'at {sturm(here[0].coeffs())} real s, and r = 6s^2(s^2 + 1)/(1 - s^2)')


# ---------------------------------------------------------------- where a row belongs
def terms(f):
    return [(int(c), [(NAMES[i], int(e)) for i, e in enumerate(m) if e]) for m, c in f.to_dict().items()] if f != 0 else []


def value(ts, v):
    out = 0
    for c, m in ts:
        for n, e in m:
            c *= v[n] ** e
        out += c
    return out


class Directory:
    """the cases by number of sites and seat bonds, ready to be asked"""

    def __init__(self):
        self.of = {}
        for name, leaf in leaves().items():
            entry = (name, leaf, {n: terms(f) for n, f in leaf.vals.items() if f != 0}, [terms(f) for f in leaf.nz])
            self.of.setdefault((len(leaf.letters), leaf.support), []).append(entry)

    @staticmethod
    def holds(entry, v):
        """does the row v, {name: number}, belong to this case?  Its numbers have to come out up to one common factor, and
        nothing that does not vanish in the case may vanish at the row"""
        _, leaf, vals, nz = entry
        if any(v[n] != 0 and n not in vals for n in NAMES):
            return False
        try:
            at = leaf.at(v)
        except ZeroDivisionError:
            return False
        w = {n: value(ts, at) for n, ts in vals.items()}
        b = next(n for n in BONDS if v[n] != 0)
        k = Fraction(w.get(b, 0), v[b])
        return k != 0 and all(w.get(n, 0) == k * v[n] for n in NAMES) and all(value(ts, at) != 0 for ts in nz)

    def land(self, J, F):
        """the way of a row through the split, 'no place' at its end if there is none.  J: symmetric matrix of whole numbers, the
        seat first; F: for every site its letter and strength, or None"""
        n = len(J)
        piece, more = {0}, {0}
        while more:
            more = {j for i in more for j in range(n) if J[i][j]} - piece
            piece |= more
        if len(piece) < n:
            keep = sorted(piece)
            return ['a smaller piece'] + self.land([[J[i][j] for j in keep] for i in keep], [F[i] for i in keep])
        letters = {f[0] for f in F if f}
        if letters <= {'X'} or letters <= {'Y'}:
            return ['coloured']
        if kappa(J) == 0:
            return ['blind']
        if F[0] and F[0][0] == 'Z':
            return ['Z on the seat']
        rest = [f[0] if f else '0' for f in F[1:]]
        few = rest.count('Y') > rest.count('X') and (rest.count('X') or 'Z' in rest)
        if F[0] and F[0][0] == 'Y' or not F[0] and few:         # a quarter turn about Z of every site
            return ['turned'] + self.land(J, [f and {'X': ('Y', -f[1]), 'Y': ('X', f[1])}.get(f[0], f) for f in F])
        for turn in itertools.permutations(range(1, n)):
            o, v = (0, *turn), dict.fromkeys(NAMES, 0)
            for b, (i, j) in ENDS.items():
                if j < n:
                    v[b] = J[o[i]][o[j]]
            v.update({f'{F[i][0].lower()}{j}': F[i][1] for j, i in enumerate(o) if F[i]})
            for entry in self.of.get((n, ''.join(b for b in 'stu' if v[b])), ()):
                if self.holds(entry, v):
                    return [entry[0]]
        near = [j for j in range(1, n) if J[0][j]]
        if F[0] and letters == {'X', 'Y'}:
            if any(sum(J[0][j] ** e * F[j][1] for j in range(1, n) if F[j] and F[j][0] == 'Y') for e in (2, 4)):
                return ['the two laws']
        if not F[0] and len(near) == 1:
            o = near + [j for j in range(1, n) if j not in near]
            return ['the light walks on'] + self.land([[J[i][j] for j in o] for i in o], [F[i] for i in o])
        return ['no place']


# ---------------------------------------------------------------- the gates; each returns [(what is checked, passed, detail)]
PAULI = {'X': np.array([[0, 1], [1, 0]]), 'Y': np.array([[0, -1j], [1j, 0]]), 'Z': np.array([[1, 0], [0, -1]])}


def string(letters):
    """a Pauli string on four sites, site 0 first, '1' where nothing stands"""
    M = np.eye(1)
    for c in letters:
        M = np.kron(M, PAULI.get(c, np.eye(2)))
    return M


FIELDS = NAMES[6:] + ['y0', 'z0']


def strings(v):
    """the row v, {name: number}, as [(coefficient, Pauli string)]"""
    out = []
    for b, (i, j) in ENDS.items():
        out += [(v[b], string([c if k in (i, j) else '1' for k in range(4)])) for c in 'XYZ']
    return out + [(v[n], string([n[0].upper() if k == int(n[1]) else '1' for k in range(4)])) for n in FIELDS if n in v]


def doubled(M):
    """a matrix of Gaussian integers as a real one of twice the size"""
    return fmpq_mat([[fmpq(int(x)) for x in row] for row in np.block([[M.real, -M.imag], [M.imag, M.real]])])


def words_gate():
    """G1: Row.odd against tr(Z_0 E^k1 O^i1 E^k2 O^i2 ...) of 16 x 16 matrices, E and O the parts of H that commute and
    anticommute with Z_0"""
    rng, n, seen, bad = random.Random(4), 0, [0, 0], 0
    Z = string('Z111')
    for _ in range(4):
        v = {name: rng.choice([-3, -2, -1, 1, 2, 3]) for name in NAMES}
        H = sum(c * M for c, M in strings(v))
        E, O, Z0 = doubled((H + Z @ H @ Z) / 2), doubled((H - Z @ H @ Z) / 2), doubled(Z)
        inverse, row = O.inv(), Row(v)
        for w in [((2, 0),), ((1, 2),), ((3, -2),)] + two(1, 1, (-1, 1, 3)) + two(2, 1, (-1, 1)) + two(3, 2, (-1, 1)) + patterns(4, 3):
            M = Z0
            for k, i in w:
                for F in [E] * k + [O if i > 0 else inverse] * abs(i):
                    M = M * F
            f = v['x0'] ** (4 * sum(-i for _, i in w if i < 0))
            trace16 = [f * sum((M[a + d, a] for a in range(16)), fmpq(0)) for d in (0, 16)]
            mine = [int(value(terms(x), {})) for x in row.odd(w)]
            n, bad = n + 1, bad + (trace16 != mine)
            seen = [a + (x != 0) for a, x in zip(seen, mine)]
    return [('the words from 8 x 8 blocks are the traces of 16 x 16 matrices', bad == 0 and min(seen) > 10,
             f'{n} words at 4 rows, {seen[0]} real parts and {seen[1]} imaginary parts not zero')]


def letters_gate():
    """G2: the letters are products of the 8 x 8 matrices, as identities in all the numbers of the row"""
    out, conj = [], lambda M: {k: (a, -b) for k, (a, b) in M.items()}
    same = lambda X, Y: not plus(X, Y, -1)
    # three states: G^2/4 is n on |a> and |111>, 0 on two of the SINGLE states and |000>, M^2 on the TURNED ones
    row = Row(Leaf('0XxY', 'stu').vals)
    s, t, u = row.a
    n, A, G2 = s * s + t * t + u * u, row.A[0], row.g(2)
    P3 = {(b, b): (ONE, ZERO) for b in TURNED}
    Pn = {**{(b, c): (x * y, ZERO) for b, x in zip(SINGLE, row.a) for c, y in zip(SINGLE, row.a)}, (7, 7): (n, ZERO)}      # times n
    P0 = plus(plus(scale(eye(8), n), scale(P3, n), -1), Pn, -1)                                                            # times n
    on3 = lambda M: clean({(i, j): M[(b, c)] for i, b in enumerate(TURNED) for j, c in enumerate(TURNED) if (b, c) in M})
    L = ThreeStates(row).L
    m = [[L['M'].get((i, j), (ZERO,))[0] for j in range(3)] for i in range(3)]
    far = [[(n if i == j else ZERO) - sum((m[i][k] * m[k][j] for k in range(3)), ZERO) for j in range(3)] for i in range(3)]
    ok = [not mul(G2, P0), same(mul(G2, Pn), scale(Pn, 4 * n)), same(mul(G2, P3), mul(P3, G2)),
          same(on3(row.g(1)), scale(L['M'], 2)), same(on3(A), L['C']), same(on3(chain(A, P0, A)), L['T']),
          same(on3(chain(A, Pn, A)), L['R']), same(on3(chain(A, Pn, A, P0, A)), L['K'])]
    ok += [det(m) == 2 * s * t * u, det(far) == -4 * (s * t * u) ** 2, sum((m[i][i] for i in range(3)), ZERO) == 0]
    out.append(('three seat bonds: the letters M, C, T, R, K on the three states', all(ok), f'{sum(ok)} of {len(ok)} identities'))
    # four states: Q = G^2/4 is n times the projector on them, g = G/2 squares to Q
    keep = []
    for i, j, k in ((1, 2, 3), (1, 3, 2)):
        row = Row(Leaf('0xxY', {3: 'st', 2: 'su'}[k]).vals)
        F, A = FourStates(row, i, j, k), row.A[0]
        J = {i: row.a[i - 1], j: row.a[j - 1], **{(x, y): VAR[b] for b, (x, y) in ENDS.items() if x}}
        J[i, k], J[j, k] = J[min(i, k), max(i, k)], J[min(j, k), max(j, k)]
        never = {str(f) for x in (J[i], J[j], F.n) for f in factors(x)}
        half = lambda M, d: {key: (a / d if a != 0 else a, b / d if b != 0 else b) for key, (a, b) in M.items()}
        n, Q, g = F.n, half(row.g(2), 4), half(row.g(1), 2)
        rest = plus(scale(eye(8), n), Q, -1)
        ok = [same(mul(Q, Q), scale(Q, n)), same(mul(g, g), Q), trace(Q)[0] == 4 * n]
        E = clean({(b, c): (x, ZERO) for c, e in enumerate(F.e) for b, x in e.items()})
        ok.append(same(mul(Q, E), scale(E, n)))
        R = chain(rest, A, rest)
        R = plus(scale(R, 4 * n), scale(rest, trace(R)[0]), -1)
        for even, odd, X in (('e', 'd', chain(Q, A, Q)), ('S0', 'T0', chain(Q, A, rest, A, Q)), ('S1', 'T1', chain(Q, A, R, A, Q))):
            turned = chain(g, conj(X), g)
            S = plus(scale(X, n), turned)
            for name, full in ((even, plus(scale(mul(S, E), 4), scale(E, trace(S)[0]), -1)), (odd, mul(plus(scale(X, n), turned, -1), E))):
                mine = mul(E, F.L[name])                        # full divided by a product of the two bonds and n
                key, part = next((key, part) for key, v in mine.items() for part in (0, 1) if v[part] != 0)
                c = full.get(key, (ZERO, ZERO))[part] / mine[key][part]
                ok.append(c != 0 and without(c, never).total_degree() == 0 and same(scale(mine, c), full))
        a, b = J[i] ** 2 * J[i, k] + J[j] ** 2 * J[j, k], J[i] * J[j] * (J[i] + J[j]) - (J[i] - J[j]) ** 2 * J[i, j]
        ok.append(same(F.L['d'], {(m, m): (x, ZERO) for m, x in enumerate((b - a, a + b, -a - b, a - b))}))
        place = leaves()[f'0XxY {"st" if k == 3 else "su"}, a = 0, b not 0'].vals
        there = FourStates(Row(place), i, j, k).L['d']
        b = str(factors(b)[0])
        keep.append(len(there) == 4 and all(b in map(str, factors(x)) for x, _ in there.values()))
        out.append((f'seat bonds to {i} and {j}: the letters e, d, S0, T0, S1, T1 on the four states', all(ok), f'{sum(ok)} of {len(ok)} identities'))
    out.append(('a common factor that can vanish stays in its letter: where a = 0, the letter d is b times another matrix', all(keep), '2 pairs of seat bonds'))
    return out


def laws_gate():
    """G3: the identities behind the short steps"""
    s, t, u, p, q, r, x0 = (VAR[n] for n in 's t u p q r x0'.split())
    out, n, ok = [], s * s + t * t + u * u, []
    for letters in itertools.product('xyz', repeat=3):
        v = {**{b: VAR[b] for b in BONDS}, 'x0': x0, **{f'{c}{j + 1}': VAR[f'{c}{j + 1}'] for j, c in enumerate(letters)}}
        row = Row(v)
        L1, L2 = (sum((a ** e * row.v[f'y{j + 1}'] for j, a in enumerate(row.a)), ZERO) for e in (2, 4))
        w = [the_word(row, ((1, i), (1, j))) for i, j in ((1, -1), (1, 3), (-1, 3))]    # each G^-1 stands times x0^4
        ok += [w[0] == 64 * x0 ** 3 * L1, w[2] - x0 ** 2 * w[1] == 64 * x0 ** 3 * ((4 * n - x0 ** 2) * L1 - 8 * L2)]
        if letters == ('y',) * 3:
            y = [VAR[f'y{j}'] for j in (1, 2, 3)]
            D = s * t * (s - t) * p * (y[0] - y[1]) + s * u * (s - u) * q * (y[0] - y[2]) + t * u * (t - u) * r * (y[1] - y[2])
            ok.append(w[2] == -128 * x0 ** 3 * (2 * L2 + 2 * D + x0 ** 2 * L1))
    out.append(('one letter on each site, X on the seat: sum J0j^2 yj = 0 and sum J0j^4 yj = 0', all(ok), f'{len(ok)} identities, 27 choices of letters'))
    row = Row({name: VAR[name] for name in NAMES if name != 'z0'})
    z = [VAR[f'z{j}'] for j in (1, 2, 3)]
    ok = [row.odd(((2, 0),))[0] == 32 * (s * z[0] + t * z[1] + u * z[2]), row.odd(((1, 2),))[0] == -32 * (s * s * z[0] + t * t * z[1] + u * u * z[2])]
    out.append(('any fields, X on the seat: sum J0j zj = 0 and sum J0j^2 zj = 0', all(ok), ''))
    # one seat bond s = J01 and no field on the seat, as 16 x 16 matrices of polynomials: O, the part of H that anticommutes
    # with Z_0, its square, and H without the seat's bond, in which nothing stands on the seat
    mat = lambda M, f=ONE: clean({(int(a), int(b)): (int(M[a, b].real) * f, int(M[a, b].imag) * f) for a, b in zip(*np.nonzero(M))})
    H, bond = {}, {}
    for c, M in strings({name: ZERO if name in 'tu' or name == 'x0' else VAR[name] for name in NAMES}):
        if c != 0:
            H = plus(H, mat(M, c))
    for c in 'XYZ':
        bond = plus(bond, mat(string([c, c, '1', '1']), s))
    Z0, Z01 = mat(string('Z111')), mat(string('ZZ11'))
    O2, rest = plus(H, chain(Z0, H, Z0), -1), plus(H, bond, -1)                         # O2 is 2 O
    ok = [not plus(O2, plus(mat(string('XX11'), 2 * s), mat(string('YY11'), 2 * s)), -1),
          not plus(mul(O2, O2), plus(scale(eye(16), 8 * s * s), scale(Z01, 8 * s * s), -1), -1),
          all(i // 8 == j // 8 for i, j in rest), all(rest.get((i + 8, j + 8)) == v for (i, j), v in rest.items() if i < 8)]
    J = bonds({b: VAR[b] for b in 'spqr'}, 4)
    k4, k3 = kappa(J, ONE), kappa([row_[1:] for row_ in J[1:]], ONE)
    ok.append(k3 != 0 and k4 in (s ** 3 * k3, -s ** 3 * k3))
    out.append(('one seat bond, no field on the seat: the light walks on to the neighbour', all(ok), f'{sum(ok)} of {len(ok)} identities'))
    return out


def more_sites_gate():
    """G3: the identity behind the fourth powers at rows of five and of six sites, from the matrices of all their spins"""
    rng, good, seen = random.Random(12), 0, 0
    for n in (5, 6) * 4:
        at = lambda c, *ks: functools.reduce(np.kron, [PAULI[c] if k in ks else np.eye(2) for k in range(n)])
        J = {e: rng.randint(-3, 3) for e in itertools.combinations(range(n), 2)}
        F = [(rng.choice('XYYZ') if k else 'X', rng.choice((-3, -2, -1, 1, 2, 3))) for k in range(n)]
        H = sum(x * at(c, *e) for e, x in J.items() for c in 'XYZ') + sum(h * at(c, k) for k, (c, h) in enumerate(F))
        Z, d, x0, m = at('Z', 0), 2 ** n, F[0][1], sum(J[0, k] ** 2 for k in range(1, n))
        L1, L2 = (sum(J[0, k] ** e * F[k][1] for k in range(1, n) if F[k][0] == 'Y') for e in (2, 4))
        E, O = doubled((H + Z @ H @ Z) / 2), doubled((H - Z @ H @ Z) / 2)
        w1, w2 = (doubled(Z) * E * X * E * O * O * O for X in (O.inv(), O))
        re, im = (sum((x0 * w1[a + k, a] - w2[a + k, a] / x0 for a in range(d)), fmpq(0)) for k in (0, d))
        good += re == 0 and im == 2 ** (n + 2) * ((4 * m - x0 ** 2) * L1 - 8 * L2)
        seen += im != 0
    return [('the identity behind sum J0j^4 yj = 0, on five and on six sites', good == 8 and seen > 4,
             f'8 rows drawn at random, both sides not zero at {seen}')]


# ---- rows of whole numbers, checked without the solver
P29 = 2 ** 29 - 3                                               # a prime with a square root of -1; 16 products stay below 2^63
ROOT = next(x for x in (pow(g, (P29 - 1) // 4, P29) for g in range(2, 50)) if x * x % P29 == P29 - 1)
BASIS = None


def odd_and_even(vs):
    """E and O of many rows modulo P29"""
    global BASIS
    if BASIS is None:
        BASIS = np.array([(M.real.astype(np.int64) + ROOT * M.imag.astype(np.int64)) % P29 for _, M in strings(dict.fromkeys(BONDS + FIELDS, 1))])
    names = [b for b in BONDS for _ in 'XYZ'] + FIELDS
    c = np.array([[v[n] for n in names] for v in vs], dtype=np.int64) % P29
    H = np.zeros((len(vs), 16, 16), dtype=np.int64)
    for k in range(len(names)):
        H = (H + c[:, k, None, None] * BASIS[k]) % P29
    even = np.equal.outer(np.arange(16) // 8, np.arange(16) // 8)
    return np.where(even, H, 0), np.where(even, 0, H)


def odd_words_vanish(vs, factors_=12, exactly=False, seed=1):
    """for every row: are all odd words of up to `factors_` letters E, O zero?  A product of random combinations a E + b O + c
    is a combination of all of them; not zero modulo P29 proves that one of them is not zero"""
    E, O = odd_and_even(vs)
    rng, zero = random.Random(seed), np.ones(len(vs), dtype=bool)
    for _ in range(2):
        M = np.broadcast_to(np.diag(np.where(np.arange(16) < 8, 1, P29 - 1)), E.shape).copy()
        for _ in range(factors_):
            a, b, c = rng.randrange(1, P29), rng.randrange(1, P29), 0 if exactly else rng.randrange(1, P29)
            S = (a * E % P29 + b * O % P29) % P29
            S[:, np.arange(16), np.arange(16)] = (S[:, np.arange(16), np.arange(16)] + c) % P29
            M = np.matmul(M, S) % P29
        zero &= np.trace(M, axis1=1, axis2=2) % P29 == 0
    return zero


def one_by_one(vs, most):
    """the odd words of up to `most` letters E, O, each read by itself: how many there are, and how many are not zero at one of the
    rows.  Whole numbers: 64 bits wrap around, but a trace is at most 16 |H|^most, and that is below 2^63"""
    assert all(16 * (3 * sum(abs(v[b]) for b in BONDS) + sum(abs(v[f]) for f in FIELDS)) ** most < 2 ** 63 for v in vs)
    H = [sum(c * M for c, M in strings(v)) for v in vs]
    H = np.rint([np.block([[M.real, -M.imag], [M.imag, M.real]]) for M in H]).astype(np.int64)      # a + ib as [[a, -b], [b, a]]
    down = np.arange(32) // 8 % 2                               # the seat's position
    letters = [np.where(np.equal.outer(down, down) == stays, H, 0) for stays in (True, False)]
    words, count, seen = [np.broadcast_to(np.diag(1 - 2 * down), H.shape)], 0, 0
    for _ in range(most):
        words = [M @ W for M in words for W in letters]
        count += len(words)
        seen += sum(any(np.einsum('kaa->k', M[:, a:a + 16, :16]).any() for a in (0, 16)) for M in words)
    return count, seen


def row_of(J, F):
    v = dict.fromkeys(BONDS + FIELDS, 0)
    v.update({b: J[i][j] for b, (i, j) in ENDS.items()})
    v.update({f'{f[0].lower()}{j}': f[1] for j, f in enumerate(F) if f})
    return v


DIRECTORY = None


def directory():
    global DIRECTORY
    DIRECTORY = DIRECTORY or Directory()
    return DIRECTORY


def family_operator(J, F):
    """at a row H = e s1.s2 + a (s0 - s3).(s1 - s2) - h X1 + h X2 + g Y3, up to the numbering and a quarter turn: the operator that
    PROOF_ONE_DEPHASED_SEAT.md gives in closed form ("Why it pairs"), times a number; else None"""
    for i, j, k in itertools.permutations((1, 2, 3)):
        a = J[0][i]
        if a and J[0][j] == J[i][k] == -a and J[j][k] == a and not J[0][k] and not F[0] and F[i] and F[j] and F[k] \
                and F[i][0] == F[j][0] and F[i][1] == -F[j][1] and {F[i][0], F[k][0]} == {'X', 'Y'}:
            h = F[j][1]
            b, c, d, m = 2 * a * h * h, 4 * a * a * h, h * (2 * a * a + h * h), a * h * h
            U = 0
            for w, x in (('XIII', d), ('XXII', -b), ('XIXI', -b), ('XXXI', -d), ('XYYI', h ** 3 - 2 * a * a * h), ('XZZI', -d), ('XIYY', -c),
                         ('XYIY', -c), ('XYXY', -b), ('XXYY', -b), ('YYII', b), ('YIYI', b), ('YXYI', -c), ('YYXI', -c), ('YIIY', m),
                         ('YXIY', -c), ('YIXY', -c), ('YXXY', -m), ('YYYY', a * h * h - 8 * a ** 3), ('YZZY', -m)):
                if F[i][0] == 'Y':                              # the quarter turn: X to Y, Y to -X
                    w, x = w.translate(str.maketrans('XY', 'YX')), x * (-1) ** w.count('Y')
                at = dict(zip((0, i, j, k), w))
                U = U + x * string([at[n] for n in range(4)])
            return U


def carried(rows):
    """for every row with a blind seat: the operator at hand that commutes with H and turns Z_0 over, by name, or None.  Either an
    exchange of sites that keeps the seat, with a half turn of every spin of the piece about X, Y or one of their two diagonals,
    or the one of the family above.  All entries are small whole numbers, so every product is exact"""
    if not rows:
        return []
    base = np.array([M for _, M in strings(dict.fromkeys(BONDS + FIELDS, 1))])
    names = [b for b in BONDS for _ in 'XYZ'] + FIELDS
    H = np.tensordot(np.array([[row_of(J, F)[n] for n in names] for J, F in rows], dtype=float), base, 1)
    out, pieces, Z, one = [None] * len(rows), {}, string('Z111'), np.eye(16)

    def right(U, at):
        fit = np.array_equal(U @ Z, -Z @ U) and np.array_equal(U @ U.conj().T, (U @ U.conj().T)[0, 0] * one) and U.any()
        return fit & (np.matmul(U, H[at]) == np.matmul(H[at], U)).all(axis=(1, 2))
    for k, (J, F) in enumerate(rows):
        near = {0}
        while True:
            more = near | {j for i in near for j in range(4) if J[i][j]}
            if more == near:
                break
            near = more
        pieces.setdefault(tuple(sorted(near)), []).append(k)
    for piece, at in pieces.items():
        for turn in itertools.permutations(piece[1:]):
            to = dict(zip(piece, (0, *turn)))
            P = np.zeros((16, 16))
            for x in range(16):
                bit = [x >> (3 - l) & 1 for l in range(4)]
                P[sum(bit[l] << (3 - to.get(l, l)) for l in range(4)), x] = 1
            for x, y in ((1, 0), (0, 1), (1, 1), (1, -1)):
                U = P
                for l in piece:
                    U = U @ (x * string(['X' if n == l else '1' for n in range(4)]) + y * string(['Y' if n == l else '1' for n in range(4)]))
                for k, fits in zip(at, right(U, at)):
                    if fits:
                        out[k] = 'an exchange of sites with a half turn'
    for k, (J, F) in enumerate(rows):
        U = family_operator(J, F) if out[k] is None else None
        if U is not None and right(U, [k])[0]:
            out[k] = 'the family on four sites'
    return out


def box_gate(part, parts, big):
    """G5: rows of small whole numbers, one letter or none on every site.  The split finds a place for each.  The odd words of
    a coloured row all vanish, those of a row that is neither coloured nor blind do not.  Where the seat is blind they decide
    nothing by themselves, and there an operator that carries the palindrome is looked for"""
    rng, rows = random.Random(1000 * big + part), []
    if big:
        many = ([rng.randint(-3, 3) for _ in range(6)] for _ in range(big))
    else:
        many = itertools.islice(itertools.product((-1, 0, 1), repeat=6), part, None, parts)
    for b in many:
        J = [[0, b[0], b[1], b[2]], [b[0], 0, b[3], b[4]], [b[1], b[3], 0, b[5]], [b[2], b[4], b[5], 0]]
        for letters in itertools.product('0XYZ', repeat=4):
            rows.append((J, [None if c == '0' else (c, rng.choice((-2, -1, 1, 2))) for c in letters]))
    ways = [directory().land(J, F) for J, F in rows]
    pairs = odd_words_vanish([row_of(J, F) for J, F in rows])
    wrong = [r for r, w, p in zip(rows, ways, pairs) if w[-1] == 'no place' or w[-1] != 'blind' and (w[-1] == 'coloured') != bool(p)]
    blind = [k for k, w in enumerate(ways) if w[-1] == 'blind']
    by = carried([rows[k] for k in blind])
    astray = [rows[k] for k, name in zip(blind, by) if bool(pairs[k]) != (name is not None)]
    found = {name: by.count(name) for name in by if name}
    count = {}
    for w, p in zip(ways, pairs):
        end = w[-1] if w[-1] in ('coloured', 'blind', 'Z on the seat', 'the two laws') else 'a case'
        end += (', all odd words zero' if p else ', not all odd words zero') if end == 'blind' else ''
        count[end] = count.get(end, 0) + 1
    return len(rows), count, wrong[:3], found, astray[:3], {w[-1] for w in ways}


def own_rows_gate():
    """G5: rows made from every case come back to it, and none of them pairs"""
    rng, back, rows, names = random.Random(7), 0, [], list(leaves())
    for name in names:
        leaf, got = next(e[1] for es in directory().of.values() for e in es if e[0] == name), 0
        while got < 4:
            at = {x: rng.choice([-3, -2, -1, 1, 2, 3]) for x in NAMES}
            if any(value(terms(f), at) == 0 for f in leaf.nz):
                continue
            v, m = {x: value(terms(f), at) for x, f in leaf.vals.items()}, len(leaf.letters)
            J = [[0] * m for _ in range(m)]
            for b, (i, j) in ENDS.items():
                if j < m:
                    J[i][j] = J[j][i] = v.get(b, 0)
            F = [next(((c.upper(), v[f'{c}{j}']) for c in 'xyz' if v.get(f'{c}{j}')), None) for j in range(m)]
            back += directory().land(J, F) == [name]
            got += 1
            rows.append({x: v.get(x, 0) for x in BONDS + FIELDS})
    pairs = odd_words_vanish(rows)
    return [('rows made from every case come back to that case', back == len(rows), f'{len(rows)} rows, {len(names)} cases'),
            ('every one of these rows has an odd word that is not zero', not pairs.any(), '')]


def thin_gate():
    """G5: rows with two bonds at the seat, no field on it, X and Y on the others, and a = b = 0 (see `leaves`), a place that
    on four connected sites whole-number bonds up to 3 meet only where the seat is blind.  Made from the bonds, in every
    numbering, not from the cases"""
    rng, rows, ways = random.Random(5), [], []
    for s, t, r in itertools.product((-3, -2, -1, 1, 2, 3), repeat=3):
        if abs(s) != abs(t):
            m = (s - t) ** 2 * s * s                            # J0i, J0j, Jij, Jik, Jjk, k the site not joined to the seat
            b = [s * m, t * m, s ** 3 * t * (s + t), -t * t * r * (s - t) ** 2, r * m]
            b = [x // math.gcd(*b) for x in b]
            i, j, k = rng.sample((1, 2, 3), 3)
            J = [[0] * 4 for _ in range(4)]
            for (x, y), z in zip(((0, i), (0, j), (i, j), (i, k), (j, k)), b):
                J[x][y] = J[y][x] = z
            assert J[0][i] ** 2 * J[i][k] + J[0][j] ** 2 * J[j][k] == 0
            assert J[0][i] * J[0][j] * (J[0][i] + J[0][j]) == (J[0][i] - J[0][j]) ** 2 * J[i][j]
            for letters in itertools.product('0XY', repeat=3):
                F = [None] + [None if c == '0' else (c, rng.choice((-3, -2, -1, 1, 2, 3))) for c in letters]
                rows.append((J, F))
                ways.append(directory().land(J, F)[-1])
    pairs = odd_words_vanish([row_of(J, F) for J, F in rows])
    count = {w: ways.count(w) for w in sorted(set(ways))}
    ok = all((w == 'coloured') == bool(p) for w, p in zip(ways, pairs))
    want = {'coloured', '0XxY st, a = b = 0', '0XxY su, a = b = 0', '0XxY su, x1 = 0', '0XxY su, x2 = 0'}
    return [('rows with a = b = 0: each finds its place, and all odd words vanish exactly on the coloured ones', ok and set(count) == want,
             f'{len(rows)} rows: ' + '; '.join(f'{w} {n}' for w, n in count.items()))], set(ways)


def uneven_gate():
    """G5: rows with X on the seat, Y on the three others and seat bonds whose squares all differ.  At bonds up to 3 the two laws of G3
    ask there for fields in the ratio 15 : -6 : 1, and the boxes draw fields up to 2.  Made from the bonds, not from the cases"""
    rng, rows, ways = random.Random(6), [], []
    for s, t, u in itertools.product((-4, -3, -2, -1, 1, 2, 3, 4), repeat=3):
        if len({abs(s), abs(t), abs(u)}) == 3:
            a, b = [x ** 2 for x in (s, t, u)], [x ** 4 for x in (s, t, u)]
            y = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]                # a.y = b.y = 0
            y = [x // math.gcd(*y) for x in y]
            for _ in range(3):
                J = [[0]]
                while kappa(J) == 0 or len(J) == 1:
                    p, q, r = (rng.randint(-4, 4) for _ in range(3))
                    J = [[0, s, t, u], [s, 0, p, q], [t, p, 0, r], [u, q, r, 0]]
                rows.append((J, [('X', rng.choice((-3, -2, -1, 1, 2, 3)))] + [('Y', x) for x in y]))
                ways.append(directory().land(*rows[-1])[-1])
    pairs = odd_words_vanish([row_of(J, F) for J, F in rows])
    return [('rows with X on the seat, Y on the others and seat bonds of three sizes: each finds its place, and at none do all odd words vanish',
             set(ways) == {'XYYY stu, squares differ'} and not pairs.any(), f'{len(rows)} rows, the seat blind at none')], set(ways)


def edge_gate():
    """G6: chains with the seat at one end, X and Y on the two far sites: how many letters E, O the first odd word takes that is not zero"""
    out, rng = [], random.Random(11)
    for chain_ in ('0-2-3-1', '0-2-1-3'):
        o, rows = [int(c) for c in chain_.split('-')], []
        for drawn in (True,) * 5 + (False,):
            pick = lambda most: rng.choice([x for x in range(-most, most + 1) if x]) if drawn else 1
            J = [[0] * 4 for _ in range(4)]
            for a, b in zip(o, o[1:]):
                J[a][b] = J[b][a] = pick(5)
            rows.append(row_of(J, [None, ('X', pick(3)), None, ('Y', pick(3))]))
        count, seen = one_by_one(rows, 10)
        out.append((f'the chain {chain_} with X on site 1 and Y on site 3: every odd word of up to ten letters is zero, and some of eleven are not',
                    seen == 0 and not odd_words_vanish(rows, 11, exactly=True).any(),
                    f'6 rows, one of them with all strengths 1; {count} words, each read by itself'))
    return out


def blind_gate(name):
    """G6: without the condition kappa(J) != 0 the same elimination closes, or it stops at a place where kappa(J) is zero"""
    leaf = leaves()[name]
    try:
        Elimination(leaf.vals, leaf.nz[:-1], leaf.lists, **leaf.how).close()
        return 'closes'
    except Open as e:
        blind = e.vals is not None and kappa(bonds(e.vals, len(leaf.letters)), ONE) == 0
        return 'stops at a blind seat' if blind else f'{name}: {e}'


def planted_gate(seeds):
    """G6: forms with a common real zero that was put there; the elimination must not close"""
    closed, steps = [], {}
    for seed in seeds:
        rng = random.Random(seed)
        names, power = rng.sample(['p', 'q', 'r', 'x1', 'y2', 's'], 4), rng.choice([1, 2])
        spot = dict.fromkeys(NAMES, 0)
        spot.update({n: rng.choice([-2, -1, 1, 2, 3]) for n in names[:rng.choice([2, 3, 4])]})
        lists = []
        for _ in range(2):
            fs = []
            for _ in range(3):
                d = rng.choice([1, 2, 2, 2])
                g = sum((rng.choice([-2, -1, 1, 2]) * product([VAR[rng.choice(names)] for _ in range(d)]) for _ in range(3)), ZERO)
                line = sum((rng.choice([-1, 0, 1, 2]) * VAR[n] for n in names), ZERO)
                at = {n: x ** power for n, x in spot.items()}
                a, b = value(terms(line), at), value(terms(g), at)
                fs.append((g * a ** d - b * line ** d).compose(*[VAR[n] ** power for n in NAMES], ctx=CTX))
            rest = [n for n in names if spot[n] == 0]
            if rest:
                fs.append(sum((rng.choice([1, 2, 5]) * VAR[n] ** 2 for n in rest), ZERO))
            lists.append([f for f in fs if f != 0])
        assert all(value(terms(f), spot) == 0 for fs in lists for f in fs)
        read = [lambda vals, fs=fs: (f.compose(*[vals.get(n, ZERO) for n in NAMES], ctx=CTX) for f in fs) for fs in lists]
        case = Elimination({n: VAR[n] for n in names}, [VAR[n] for n in names if spot[n]], read, limit=4)
        try:
            case.close()
            closed.append(seed)
        except Open:
            pass
        for k, n in case.steps.items():
            steps[k] = steps.get(k, 0) + n
    return closed, steps


def small_gate():
    """G6: two and three unknowns with known answers, irrational zeros among them, and Sturm's count against known roots"""
    p, q, s = VAR['p'], VAR['q'], VAR['s']
    out, bad, rng = [], 0, random.Random(3)
    for fs, real in (([p ** 2 - 2 * s ** 2, q * s - p * s], True), ([p ** 2 + 2 * s ** 2], False), ([p ** 2 - 2 * s ** 2, q ** 2 + p * s], True),
                     ([p ** 3 - 2 * s ** 3, q ** 2 + p * s], False), ([(p ** 2 - 2 * s ** 2) * (p + s), (p ** 2 - 2 * s ** 2) * (p ** 2 + s ** 2)], True),
                     ([(p ** 2 + 2 * s ** 2) * (p + s), (p ** 2 + 2 * s ** 2) * (p - s)], False), ([p * q - s ** 2, p ** 2 + q ** 2 - 2 * s ** 2], True),
                     ([p * q - s ** 2, p ** 2 + q ** 2 - s ** 2], False), ([p ** 2 + q ** 2 - 3 * s ** 2, p - q], True),
                     ([p * q, p ** 3 + 2 * q ** 3 + p * p * q], True)):        # only at p = q = 0, where both factors of p q vanish
        read = [lambda vals, fs=fs: (f.compose(*[vals.get(n, ZERO) for n in NAMES], ctx=CTX) for f in fs)]
        try:
            Elimination({'p': p, 'q': q, 's': s}, [s], read).close()
            bad += real
        except Open:
            bad += not real
    out.append(('small systems: closed exactly when there is no real zero', bad == 0, '10 systems, 6 with a real zero'))
    bad = 0
    for _ in range(300):
        f, roots = fmpz_poly([rng.choice([-2, 1, 3])]), set()
        for _ in range(rng.randint(0, 4)):
            a, b, e = rng.randint(1, 3), rng.randint(-4, 4), rng.choice([1, 1, 2])
            f *= fmpz_poly([-b, a]) ** e
            roots.add(Fraction(b, a))
        for _ in range(rng.randint(0, 2)):
            b, c = rng.randint(-3, 3), rng.randint(1, 5)
            f *= fmpz_poly([b * b + c, 2 * b, 1])               # (x + b)^2 + c
        bad += sturm([int(c) for c in f.coeffs()]) != len(roots)
    out.append(('Sturm counts the real roots', bad == 0, '300 polynomials with known roots'))
    return out


def close_gate(name):
    """G4: one case of the split"""
    try:
        return name, leaves()[name].close()
    except (Open, AssertionError) as e:
        return name, f'OPEN: {type(e).__name__} {e}'


def main():
    failed, total = [], 0

    def check(name, ok, detail=''):
        nonlocal total
        total += 1
        if not ok:
            failed.append(name)
        print(f'  [{"pass" if ok else "FAIL"}] {name}{": " + detail if detail else ""}')
    names = list(leaves())
    with ProcessPoolExecutor(min(20, os.cpu_count() or 1)) as pool:
        closes = [pool.submit(close_gate, name) for name in names]
        boxes = [[pool.submit(box_gate, k, 40, 0) for k in range(40)], [pool.submit(box_gate, k, 20, 8) for k in range(20)]]
        ways = [pool.submit(f) for f in (words_gate, letters_gate, laws_gate, more_sites_gate, own_rows_gate, thin_gate, uneven_gate, edge_gate, small_gate)]
        sight = [pool.submit(blind_gate, name) for name, leaf in leaves().items() if not leaf.by]
        plants = [pool.submit(planted_gate, range(10 * k, 10 * k + 10)) for k in range(12)]
        words, letters, laws, more, own, thin, uneven, edge, small = (w.result() for w in ways)
        for title, results in (('G1  the words', words), ('G2  the letters', letters), ('G3  the short steps', laws + more)):
            print(title)
            for r in results:
                check(*r)
        print('G4  the cases: for every set of seat bonds the places in the tree / the word lists read, or how the case closes')
        sites = [sum(len(leaf.letters) == n for leaf in leaves().values()) for n in (2, 3, 4)]
        check('no case is missing', sites == [3, 24, 102], '{} at two sites, {} at three, {} at four'.format(*sites))
        done = dict(c.result() for c in closes)
        for n in PATTERNS:
            for P in PATTERNS[n]:
                mine = {name[len(P) + 1:]: text for name, text in done.items() if name.split(' ')[0] == P}
                plain = {k: text for k, text in mine.items() if text.replace('/', '').isdigit()}
                check(f'{n} sites, {P}', len(mine) > 0 and not any(text.startswith('OPEN') for text in mine.values()),
                      '; '.join(f'{k} {text}' for k, text in plain.items()))
                for k, text in mine.items():
                    if k not in plain:
                        print(f'         {P} {k}: {text}')
        print('G5  the split covers every row')
        met = thin[1] | uneven[1]
        ends = {'a case', 'the two laws', 'Z on the seat', 'coloured', 'blind, all odd words zero', 'blind, not all odd words zero'}
        for text, box in zip(('bonds from {-1, 0, 1}, all of them, one field on each site or none', 'bonds from -3 to 3, drawn at random'), boxes):
            parts = [b.result() for b in box]
            met = met.union(*(p[5] for p in parts))
            count = {}
            for _, c, *_ in parts:
                for k, m in c.items():
                    count[k] = count.get(k, 0) + m
            wrong, astray = [r for p in parts for r in p[2]], [r for p in parts for r in p[4]]
            by = {k: sum(p[3].get(k, 0) for p in parts) for k in sorted({k for p in parts for k in p[3]})}
            check(f'{text}: where the seat is not blind, all odd words vanish exactly on the coloured rows', not wrong and set(count) == ends,
                  f'{sum(p[0] for p in parts)} rows: ' + ', '.join(f'{k} {m}' for k, m in sorted(count.items())) + (f' {wrong[:2]}' if wrong else ''))
            check('the same box, seat blind and no colouring: an operator that carries the palindrome is at hand exactly where the odd words read vanish', not astray and by,
                  ', '.join(f'{k} {m}' for k, m in by.items()) + (f' {astray[:2]}' if astray else ''))
        for r in thin[0] + uneven[0]:
            check(*r)
        check('each case is met by a row that was not made from the list of the cases', met >= set(names), f'{len(met & set(names))} cases')
        for r in own:
            check(*r)
        print('G6  the other way round')
        sight = [f.result() for f in sight]
        stop, close = sight.count('stops at a blind seat'), sight.count('closes')
        check('without the condition kappa(J) != 0 49 cases stop, each at a place where kappa(J) is zero, and 77 close all the same',
              [stop, close, len(sight)] == [49, 77, 126], f'{stop} cases stop, {close} close' + ''.join(f'; {x}' for x in sight if ':' in x))
        parts = [p.result() for p in plants]
        steps = {k: sum(s[k] for _, s in parts) for k in parts[0][1]}
        check('systems with a planted real zero are never closed', not any(c for c, _ in parts) and min(steps.values()) > 0,
              '120 systems; squares, solve, eliminate and line all used')
        for r in small + edge:
            check(*r)
    print(f'\n{total - len(failed)} of {total} checks pass' + ('' if not failed else '; FAILED: ' + '; '.join(failed)))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
