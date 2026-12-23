#!/usr/bin/env python3
"""Gate for docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md: the operators of XY-weight 1 that commute with
H = sum_bonds J_b (XX + YY + ZZ) on a connected graph are the 2N sums T_c and no others if all bonds are equal,
the triangle alone excepted (8), and, on a graph in which some two sites are not joined, for any strengths under which
the weighted Laplacian has only the constants as zero modes.

The part of the operator that turns one 0 into a 1 is a table of numbers F(x, j): x the set of sites at 1,
j the site that is turned, |x| = p. The proof works from two families of linear equations on F, (1) from
matrix elements between states that differ at one site and (2) from those that differ at three. This script
checks that the two families are [H, W] = 0, then Lemmas 3, 4 and 8, each with only the equations it uses,
then the count itself, on every connected graph up to six sites. A lemma is a statement "these equations
force that combination of the F to vanish", read here as a rank: the combination adds nothing to the rank of the
equations. Ranks are taken modulo a prime. That can only lose rank, so a count of commuting operators could only
come out too high, and 2N of them are there on every graph; for the lemmas the rank is a check of the proof,
not a second proof.

A1  (1) and (2) against the commutator of integer matrices, every entry, on every connected graph with 2..5 sites,
    with equal bonds and with random strengths of both signs
B1  Lemma 3: a triangle holds no theta if a fourth site is joined to exactly two of its corners, from (2) alone
B2  Lemma 3: on four sites that are all joined, theta = 0 on one face makes it 0 on the other three, from (2) alone;
    control: with tuned strengths on the complete graphs (2) alone leaves a theta on each of them
B3  Lemma 3, equal bonds: four sites that are all joined hold no theta, from (2) alone
C1  Lemma 4: a triangle (i, j, k) holds no theta if a site m is joined to j alone and no other neighbour of m is joined
    to both i and k, from (2) and from (1) at m; control: from (2) alone some of them keep one
C2  Lemma 4 where a theta is there to be lost: the triangle with equal bonds and the square with strength 2 on its sides
    and 1 on its diagonals hold one more table for each p between 1 and N - 2, and with one more site on a single corner,
    by a bond of any of eight strengths, every p has one table
D1  Lemma 8: with (1), (2) and theta = 0 in every triangle, F is one number for each p
D2  the square of C2 has two tables at p = 1 and at p = 2, and one once theta = 0 is asked
E1  the count on every connected graph with 2..6 sites, 142 in all: 2N, and 8 on the triangle
E2  the triangle with bonds of strengths a, b, c, every choice from -4 to 4 without 0: 8 where a = b = c, 12 where
    ab + bc + ca = 0, 6 everywhere else
E3  strength 2 on the sides of a square and 1 on its diagonals: 12, where equal bonds give 8
E4  every connected graph with 3..6 sites in which some two sites are not joined, random and tuned strengths of both signs,
    and strengths searched so that the weighted Laplacian has more than one zero mode; with four sites every choice from -2
    to 2 without 0: z tables at p = 0 and at p = N - 1, z its zero modes, and one at every p between; z = 1 on the trees
E5  the ring of four, every choice of strengths from -3 to 3 without 0: 12 where the inverse strengths add up to 0,
    8 everywhere else
F1  the two operators the triangle has beyond the six sums are the x and the y part of s1 x s2 + s2 x s3 + s3 x s1

B1, B2, C1 and D1 are read with equal bonds, with random strengths of both signs, and with tuned ones: J_ab a multiple of
r_a r_b / (x_a - x_b)^2, for which equation (3) of the proof has a solution other than zero on every four joined sites, so
that on a complete graph (2) alone does not decide.

Run from the repo root: python simulations/spectral/f50_weight1_upper_bound.py (under a minute)
"""
import random
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import lcm

import numpy as np

from f50_per_weight_breakdown import CONNECTED, connected_graphs, rank_mod

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8")

FAILS = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))
    if not ok:
        FAILS.append(name)


def subsets(sites, size):
    return [sum(1 << s for s in c) for c in combinations(sites, size)] if size >= 0 else []


def exchange(x, a, b):
    return x if (x >> a & 1) == (x >> b & 1) else x ^ (1 << a) ^ (1 << b)


def unknowns(N, p):
    """The numbers F(x, j) at |x| = p, each with its column."""
    cells = [(x, j) for x in subsets(range(N), p) for j in range(N) if not x >> j & 1]
    return {cell: i for i, cell in enumerate(cells)}


def strengths(N, bonds, values=None):
    J = [[0] * N for _ in range(N)]
    for (a, b), v in zip(bonds, values or [1] * len(bonds)):
        J[a][b] = J[b][a] = v
    return J


def tuned(bonds, N):
    """Strengths r_a r_b / (x_a - x_b)^2 for random x and r, times one integer that clears the denominators."""
    x, weight = rnd.sample(range(1, 12), N), [rnd.choice((-2, -1, 1, 2)) for _ in range(N)]
    clear = lcm(*((x[a] - x[b]) ** 2 for a, b in bonds))
    return [weight[a] * weight[b] * clear // (x[a] - x[b]) ** 2 for a, b in bonds]


def one_site(N, p, J, sites):
    """(1) at the sites given: sum over l ~ j of z_l(x) (F(x, j) - F(s_jl x, l)) = 0."""
    rows = []
    for x, j in unknowns(N, p):
        if j in sites:
            row = Counter()
            for l in range(N):
                if J[j][l]:
                    z = -1 if x >> l & 1 else 1
                    row[x, j] += J[j][l] * z
                    row[exchange(x, j, l), l] -= J[j][l] * z
            rows.append(row)
    return rows


def sides(J, u, i, j, k):
    """The three members of (2) at u."""
    I, K, M = 1 << i, 1 << k, 1 << j
    return ({(u | K, j): J[k][i], (u | I, j): -J[k][i]},
            {(u | M, i): J[j][k], (u | K, i): -J[j][k]},
            {(u | I, k): J[i][j], (u | M, k): -J[i][j]})


def three_site(N, p, J):
    """(2): the three members are equal, for every three sites and every u without them."""
    rows = []
    for i, j, k in combinations(range(N), 3):
        for u in subsets([s for s in range(N) if s not in (i, j, k)], p - 1):
            first, second, third = sides(J, u, i, j, k)
            for a, b in ((first, second), (second, third)):
                row = Counter(a)
                row.subtract(b)
                rows.append(row)
    return rows


def theta(N, p, i, j, k):
    """theta(u; i, j, k) = F(u + k, j) - F(u + i, j), one row for each u."""
    return [Counter({(u | 1 << k, j): 1, (u | 1 << i, j): -1})
            for u in subsets([s for s in range(N) if s not in (i, j, k)], p - 1)]


def rank(rows, index):
    rows = [r for r in rows if any(r.values())]
    if not rows:
        return 0
    M = np.zeros((len(rows), len(index)), dtype=np.int64)
    for t, row in enumerate(rows):
        for cell, v in row.items():
            M[t, index[cell]] += v
    return rank_mod(M)


def forced(rows, wanted, index, known=None):
    """Do the equations in rows, of rank known, make every combination in wanted vanish?"""
    return rank(rows + wanted, index) == (rank(rows, index) if known is None else known)


def swap_matrix(N, a, b):
    S = np.zeros((1 << N, 1 << N), dtype=np.int64)
    for x in range(1 << N):
        S[exchange(x, a, b), x] = 1
    return S


def value(row, F):
    return sum(c * F[cell] for cell, c in row.items())


# ---------------------------------------------------------------- A1
SIGNED = [v for v in range(-5, 6) if v]
rnd = random.Random(20261223)
entries = nonzero = wrong = 0
for N, equal in product((2, 3, 4, 5), (True, False)):
    for bonds, _ in connected_graphs(N):
        chosen = [1 if equal else rnd.choice(SIGNED) for _ in bonds]
        J = strengths(N, bonds, chosen)
        F = {cell: rnd.randint(-9, 9) for p in range(N) for cell in unknowns(N, p)}
        W = np.zeros((1 << N, 1 << N), dtype=np.int64)
        for (x, j), v in F.items():
            W[x | 1 << j, x] = v
        S = sum(v * swap_matrix(N, a, b) for (a, b), v in zip(bonds, chosen))
        C = S @ W - W @ S
        predicted = np.zeros_like(C)
        for p in range(N):
            for (x, j), row in zip(unknowns(N, p), one_site(N, p, J, range(N))):
                predicted[x | 1 << j, x] = -value(row, F)
            for i, j, k in combinations(range(N), 3):
                for u in subsets([s for s in range(N) if s not in (i, j, k)], p - 1):
                    at_j, at_i, at_k = (value(side, F) for side in sides(J, u, i, j, k))
                    full = u | 1 << i | 1 << j | 1 << k
                    predicted[full ^ 1 << i, u | 1 << i] = at_k - at_j
                    predicted[full ^ 1 << j, u | 1 << j] = at_i - at_k
                    predicted[full ^ 1 << k, u | 1 << k] = at_j - at_i
        entries += C.size
        nonzero += int(np.count_nonzero(C))
        wrong += int(np.count_nonzero(C != predicted))
check("A1 the commutator with the sum of the swaps, entry by entry, is (1) and (2)", wrong == 0 and nonzero > 0,
      f"{entries} entries, {nonzero} of them not zero, {wrong} differ")

# ---------------------------------------------------------------- B1 to E1
tally = Counter()
graphs = Counter()
wrong_count = []
for N in range(2, 7):
    for bonds, _ in connected_graphs(N):
        graphs[N] += 1
        J = strengths(N, bonds)
        given = {"equal": J, "random": strengths(N, bonds, [rnd.choice(SIGNED) for _ in bonds]),
                 "tuned": strengths(N, bonds, tuned(bonds, N))}
        near = [{l for l in range(N) if J[j][l]} for j in range(N)]
        triangles = [t for t in combinations(range(N), 3) if all(J[a][b] for a, b in combinations(t, 2))]
        fours = [f for f in combinations(range(N), 4) if all(J[a][b] for a, b in combinations(f, 2))]
        total = 0
        for p in range(N):
            index = unknowns(N, p)
            total += 2 * (len(index) - rank(one_site(N, p, J, range(N)) + three_site(N, p, J), index))
            if not 1 <= p <= N - 2:
                continue
            every = [row for t in triangles for row in theta(N, p, *t)]
            for kind, J_kind in given.items():
                twos = three_site(N, p, J_kind)
                known = rank(twos, index)
                tally["D1", kind, len(index) - rank(twos + one_site(N, p, J_kind, range(N)) + every, index) == 1] += 1
                for t in triangles:
                    if any(len(near[m] & set(t)) == 2 for m in range(N) if m not in t):
                        tally["B1", kind, forced(twos, theta(N, p, *t), index, known)] += 1
                    for j in t:
                        i, k = (s for s in t if s != j)
                        for m in near[j] - near[i] - near[k] - {i, k}:
                            if not any({i, k} <= near[v] for v in near[m] - {j}):
                                wanted = theta(N, p, i, j, k)
                                tally["C1", kind, forced(twos + one_site(N, p, J_kind, {m}), wanted, index)] += 1
                                tally["C1 kept by (2) alone", kind, not forced(twos, wanted, index, known)] += 1
                for four in fours:
                    faces = [theta(N, p, *(s for s in four if s != b)) for b in four]
                    for b in range(4):
                        others = [row for c in range(4) if c != b for row in faces[c]]
                        tally["B2", kind, forced(twos + faces[b], others, index)] += 1
                    if kind == "equal" or kind == "tuned" and len(bonds) == N * (N - 1) // 2:
                        none = forced(twos, [row for face in faces for row in face], index, known)
                        tally["B3" if kind == "equal" else "B2 left by (2) alone", kind, none == (kind == "equal")] += 1
        expected = 8 if N == 3 and len(bonds) == 3 else 2 * N
        tally["E1", "equal", total == expected] += 1
        if total != expected:
            wrong_count.append((N, bonds, total))

for key, name, kinds in (
        ("B1", "B1 a fourth site joined to exactly two corners: the triangle holds no theta, from (2) alone", ("equal", "random", "tuned")),
        ("B2", "B2 four sites, all joined: theta = 0 on one face makes it 0 on the other three, from (2) alone", ("equal", "random", "tuned")),
        ("B2 left by (2) alone", "B2 control: on complete graphs (2) alone leaves a theta on every four sites", ("tuned",)),
        ("B3", "B3 the same with equal bonds: no face holds one, from (2) alone", ("equal",)),
        ("C1", "C1 a site m joined to one corner alone: none, from (2) and from (1) at m", ("equal", "random", "tuned")),
        ("D1", "D1 (1), (2) and every theta zero: one number for each p", ("equal", "random", "tuned")),
        ("E1", "E1 the count on every connected graph with 2 to 6 sites: 2N, and 8 on the triangle", ("equal",))):
    for kind in kinds:
        good, bad = tally[key, kind, True], tally[key, kind, False]
        check(name + (f", {kind} strengths of both signs" if kind != "equal" else ""), good > 0 and bad == 0,
              f"{good} cases" + (f", {bad} fail" if bad else ""))
kept = [tally["C1 kept by (2) alone", kind, True] for kind in ("equal", "random", "tuned")]
check("C1 control: from (2) alone some of these triangles keep a theta", all(kept), str(kept))
check("E1 no graph is missing", graphs == Counter({2: 1, **CONNECTED}), f"{sum(graphs.values())} graphs")
if wrong_count:
    print("  counts that differ:", wrong_count[:5])

# ---------------------------------------------------------------- C2, D2, E2 to F1
def tables(N, bonds, values):
    """How many independent tables commute with H, for each p."""
    J = strengths(N, bonds, values)
    index = [unknowns(N, p) for p in range(N)]
    return [len(index[p]) - rank(one_site(N, p, J, range(N)) + three_site(N, p, J), index[p]) for p in range(N)]


def count(N, bonds, values):
    return 2 * sum(tables(N, bonds, values))


def zero_modes(N, bonds, values):
    """Independent zero modes of the Laplacian weighted with the strengths, over the rationals."""
    L = [[Fraction(0)] * N for _ in range(N)]
    for (a, b), v in zip(bonds, values):
        L[a][a] += v
        L[b][b] += v
        L[a][b] -= v
        L[b][a] -= v
    done = 0
    for col in range(N):
        pivot = next((r for r in range(done, N) if L[r][col]), None)
        if pivot is None:
            continue
        L[done], L[pivot] = L[pivot], L[done]
        for r in range(done + 1, N):
            factor = L[r][col] / L[done][col]
            L[r] = [x - factor * y for x, y in zip(L[r], L[done])]
        done += 1
    return N - done


triangle = [(0, 1), (1, 2), (0, 2)]
square = [(0, 1), (1, 2), (2, 3), (0, 3)]
diagonals = [(0, 2), (1, 3)]
found = Counter()
for n, bonds, values in ((3, triangle, [1] * 3), (4, square + diagonals, [2] * 4 + [1] * 2)):
    found["alone", n, tuple(tables(n, bonds, values))] += 1
    for corner in range(n):
        for v in (-3, -2, -1, 1, 2, 3, 5, 7):
            found["with one more site", n, tuple(tables(n + 1, bonds + [(corner, n)], values + [v]))] += 1
check("C2 one more table for each p between 1 and N - 2 alone, one for every p with one more site on a corner",
      found == Counter({("alone", 3, (1, 2, 1)): 1, ("alone", 4, (1, 2, 2, 1)): 1,
                        ("with one more site", 3, (1,) * 4): 24, ("with one more site", 4, (1,) * 5): 32}),
      str({f"{n} sites {where}: {k}": times for (where, n, k), times in found.items()}))

found = Counter()
for a, b, c in product([v for v in range(-4, 5) if v], repeat=3):
    kind = "equal" if a == b == c else "ab + bc + ca = 0" if a * b + b * c + c * a == 0 else "other"
    found[kind, count(3, triangle, [a, b, c])] += 1
check("E2 the triangle with unequal bonds", {k: n for k, n in found} == {"equal": 8, "ab + bc + ca = 0": 12, "other": 6}
      and len(found) == 3, str({f"{k}: {n}": times for (k, n), times in found.items()}))

found = [count(4, square + diagonals, [2] * 4 + [d] * 2) for d in (1, 2)]
check("E3 a square of strength 2 with both diagonals: 12 with diagonals of strength 1, 8 with 2", found == [12, 8], str(found))

J = strengths(4, square + diagonals, [2] * 4 + [1] * 2)
found = []
for p in (1, 2):
    index, known = unknowns(4, p), one_site(4, p, J, range(4)) + three_site(4, p, J)
    quiet = known + [row for t in combinations(range(4), 3) for row in theta(4, p, *t)]
    found.append((len(index) - rank(known, index), len(index) - rank(quiet, index)))
check("D2 the same square with diagonals of strength 1: two tables at p = 1 and 2, one once theta = 0", found == [(2, 1)] * 2, str(found))

agree = Counter()
for N in range(3, 7):
    for bonds, _ in connected_graphs(N):
        if len(bonds) == N * (N - 1) // 2:
            continue
        tree = len(bonds) == N - 1
        draws = ([rnd.choice(SIGNED) for _ in bonds] for _ in range(100_000))
        chosen = [next(draws) for _ in range(3)] + [tuned(bonds, N) for _ in range(3)]
        if N == 4:
            chosen += product((-2, -1, 1, 2), repeat=len(bonds))
        if not tree:
            second = next((values for values in draws if zero_modes(N, bonds, values) > 1), None)
            agree["graphs with a ring, z > 1 found", second is not None] += 1
            chosen += [second] if second else []
        shape = "with a triangle" if any(set(combinations(t, 2)) <= set(bonds) for t in combinations(range(N), 3)) else "without"
        for values in chosen:
            z = zero_modes(N, bonds, values)
            agree[f"z = {z}, {shape}", tables(N, bonds, values) == [z if p in (0, N - 1) else 1 for p in range(N)]] += 1
            if tree:
                agree["trees, z = 1", z == 1] += 1
check("E4 some two sites not joined, any strengths: z tables at the two ends, z the zero modes of the weighted Laplacian, one between",
      not any(n for (_, ok), n in agree.items() if not ok) and agree["trees, z = 1", True]
      and all(agree[f"z = {z}, {shape}", True] for z in (1, 2) for shape in ("with a triangle", "without")),
      str({name: n for (name, _), n in sorted(agree.items())}))

ring = Counter()
for values in product([v for v in range(-3, 4) if v], repeat=4):
    ring[sum(Fraction(1, v) for v in values) == 0, count(4, square, list(values))] += 1
check("E5 the ring of four: 12 where the inverse strengths add up to 0, 8 everywhere else",
      set(ring) == {(True, 12), (False, 8)}, str({f"{'sum 0' if s else 'other'}: {n}": times for (s, n), times in ring.items()}))

letters = {"I": [[1, 0], [0, 1]], "X": [[0, 1], [1, 0]], "Y": [[0, -1j], [1j, 0]], "Z": [[1, 0], [0, -1]]}
letters = {name: np.array(m, dtype=complex) for name, m in letters.items()}


def word(names):
    """The product of these letters, the first name on site 0."""
    out = np.eye(1)
    for name in reversed(names):
        out = np.kron(out, letters[name])
    return out


def antisymmetrised(names):
    """The sum over all orders of the three letters, odd ones with a minus sign."""
    even = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    return sum((1 if order in even else -1) * word([names[order.index(site)] for site in range(3)])
               for order in permutations(range(3)))


def current(first, second):
    """One part of s1 x s2 + s2 x s3 + s3 x s1: first_j second_(j+1) - second_j first_(j+1), summed round the triangle."""
    out = np.zeros((8, 8), dtype=complex)
    for j in range(3):
        for a, b, sign in ((first, second, 1), (second, first, -1)):
            names = ["I"] * 3
            names[j], names[(j + 1) % 3] = a, b
            out += sign * word(names)
    return out


S = sum(swap_matrix(3, a, b) for a, b in triangle)
parts = {"YZI": current("Y", "Z"), "ZXI": current("Z", "X"), "XYI": current("X", "Y")}
check("F1 round the triangle the x, y and z part of the current are the antisymmetrised words of Y, Z, I, of Z, X, I and of X, Y, I,"
      " and commute with the sum of the three bonds, with none of the three",
      all((antisymmetrised(names) == part).all() and not (S @ part - part @ S).any()
          and all((swap_matrix(3, a, b) @ part - part @ swap_matrix(3, a, b)).any() for a, b in triangle)
          for names, part in parts.items()))

print("\nALL PASS" if not FAILS else f"\n{len(FAILS)} FAIL")
sys.exit(1 if FAILS else 0)
