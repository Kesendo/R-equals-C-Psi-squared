"""The strongest coupling between the two lowest rates of the XY chain under Z light (F86e): the checks behind
docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md.

H = sum_l (s+_l s-_{l+1} + h.c.) = (1/2) sum_l (X X + Y Y), J = 1.  Block (n, n+1): n excitations in the ket, n + 1 in the bra,
c = n + 1.  [S; e] = |S><S + e| is a coherence whose two sides differ at one site: S is shared, e is the extra one.  V = V_inter is
the part of [H, .] that leads from the coherences that differ at three sites to these, sigma_0 its largest singular value.

  1  the rule       V built from bit strings, V V^T against "a shared excitation steps, the extra one stands", in integers
  2  the pieces     c = 2: V V^T = the N - 2 joined walks and two zeros, entry by entry in integers
  3  the limit      3 + 3 sqrt 3: the positive vector (1, r, r t, r t^2, ...), r = sqrt 3, t = r - 1, in a + b sqrt 3
  4  every N        the middle piece carries the top, the top rises with N and stays below the limit
  5  the band edge  8 at N = 7 exactly; N - 4 levels above 8 from N = 9 on, one for each piece with both arms >= 2; short arms
  6  the approach   for N = 2m + 1 the distance to the limit lies between (1/2) and 1 times (4 - 2 sqrt 3)^m, m = 5..19
  7  the mirror     piece i goes to piece N - 1 - i; at odd N the two R-blocks entry by entry, and their largest values differ
  8  c >= 3         sigma_0(c, N)^2 < (c - 1)(sigma_0(2, N)^2 + 1e-6) and < (c - 1)(3 + 3 sqrt 3); the vector behind the lower bound;
                    where sigma_0^2 passes 8 (c - 1); c = 3 at N = 40 and 60
  9  one more       G = sum_l s+_l rho s-_l goes through V for every pair of sites, F125's W on the chain; what V V^T keeps; what a
                    bond makes of the uniform state comes up from c = 2, in integers, and is orthogonal to the top from c = 3 on
  10 the response   F86's K_b on the whole block and on the block without what the bonds make of the uniform state, c = 3

What decides is exact, but for the last check of 9 and for 10, both read in floating point.  A float computation only proposes an
integer vector u.  M is a symmetric matrix without negative entries:
  top(M) < z  is shown by a vector u > 0 with M u < z u in every entry,   top(M) > z  by u^T M u > z u^T u,
both read in integers, z a number a + b sqrt 3.  Each of the two shows nothing when its vector fails, so a wrong claim ends in FAIL.
At most one eigenvalue above 8 is shown by an elimination in fractions: M lies below 8 plus half of one square.
Exit code 1 on any failure.
"""
import itertools
import math
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

FAILS = []
LIMIT = (3, 3)                                   # 3 + 3 sqrt 3
getcontext().prec = 80
R3 = Decimal(3).sqrt()


def check(label, ok):
    print(("  ok    " if ok else "  FAIL  ") + label, flush=True)
    if not ok:
        FAILS.append(label)


# ---------------------------------------------------------------- numbers a + b sqrt 3, a and b integers or fractions
def positive(a, b):
    """a + b sqrt 3 > 0, exactly"""
    if a >= 0 and b >= 0:
        return a > 0 or b > 0
    if a <= 0 and b <= 0:
        return False
    return 3 * b * b > a * a if b > 0 else a * a > 3 * b * b


def mul(x, y):
    return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def value(z):
    a, b = Fraction(z[0]), Fraction(z[1])
    return float(Decimal(a.numerator) / a.denominator + Decimal(b.numerator) / b.denominator * R3)


# ---------------------------------------------------------------- the two certificates
def integer_vector(v, digits):
    v = np.asarray(v, dtype=float)
    return [int(round(x * digits)) for x in v / np.abs(v).max()]


def rows(M):
    M = sp.csr_matrix(M)
    return [(M.indices[M.indptr[i]:M.indptr[i + 1]].tolist(), M.data[M.indptr[i]:M.indptr[i + 1]].tolist()) for i in range(M.shape[0])]


def times(M, u):
    return [sum(int(a) * u[j] for j, a in zip(ix, da)) for ix, da in rows(M)]


def below(M, z):
    """top(M) < z: a positive integer u with M u < z u in every entry; u solves (z - M) u = 1"""
    n = M.shape[0]
    A = sp.csc_matrix(value(z) * sp.identity(n) - sp.csc_matrix(M, dtype=float))
    v = sla.spsolve(A, np.ones(n)) if n < 3000 else sla.cg(A, np.ones(n), rtol=1e-9, maxiter=20000)[0]
    if not (np.asarray(v) > 0).all():
        return False
    u = integer_vector(v, 10 ** 15)
    return min(u) > 0 and all(positive(z[0] * x - y, z[1] * x) for x, y in zip(u, times(M, u)))


def above(M, z):
    """top(M) > z: an integer u with u^T M u > z u^T u"""
    n = M.shape[0]
    if n < 3000:
        v = np.linalg.eigh(np.asarray(sp.csr_matrix(M).todense(), dtype=float))[1][:, -1]
    else:
        v = sla.eigsh(sp.csr_matrix(M, dtype=float), k=1, which="LA", ncv=60, tol=1e-9)[1][:, 0]
    u = integer_vector(v, 10 ** 12)
    nn = sum(x * x for x in u)
    return positive(sum(x * y for x, y in zip(u, times(M, u))) - z[0] * nn, -z[1] * nn)


# ---------------------------------------------------------------- V from the Hamiltonian, and the rule
def from_bit_strings(N, n):
    """V V^T on the coherences [S; e], from the hops of [H, .] on bit strings, rows with one differing site, columns with three"""
    kets = [sum(1 << i for i in q) for q in itertools.combinations(range(N), n)]
    bras = [sum(1 << i for i in q) for q in itertools.combinations(range(N), n + 1)]
    differ = {(a, b): bin(a ^ b).count("1") for a in kets for b in bras}
    one = {k: i for i, k in enumerate(k for k, d in differ.items() if d == 1)}
    three = {k: i for i, k in enumerate(k for k, d in differ.items() if d == 3)}

    def hops(x):
        return [x ^ (3 << i) for i in range(N - 1) if (x >> i) & 1 != (x >> (i + 1)) & 1]

    V = np.zeros((len(one), len(three)), dtype=np.int64)
    for (a, b), j in three.items():
        for a2 in hops(a):
            if (a2, b) in one:
                V[one[(a2, b)], j] += 1                                  # H acts on the ket
        for b2 in hops(b):
            if (a, b2) in one:
                V[one[(a, b2)], j] -= 1                                  # and with a minus on the bra
    return {(a, a ^ b): i for (a, b), i in one.items()}, V @ V.T        # key (S, e) as bit masks


def by_the_rule(N, n):
    """V V^T from the rule: the operator |T + a><T + b + c| reads the step b -> a of a shared one beside c (a next to b),
    and the step c -> a beside b (a next to c)"""
    state = {}
    for e in range(N):
        for S in itertools.combinations([i for i in range(N) if i != e], n):
            state[(sum(1 << i for i in S), 1 << e)] = len(state)
    r, k, v, row = [], [], [], 0
    for a in range(N):
        near = [x for x in (a - 1, a + 1) if 0 <= x < N]
        pairs = {(min(b, c), max(b, c)) for b in near for c in range(N) if c not in (a, b)}
        for b, c in pairs:
            steps = [(x, y) for x, y in ((b, c), (c, b)) if abs(x - a) == 1]
            for T in itertools.combinations([i for i in range(N) if i not in (a, b, c)], n - 1):
                t = sum(1 << i for i in T)
                for x, y in steps:
                    r += [row, row]
                    k += [state[(t | 1 << x, 1 << y)], state[(t | 1 << a, 1 << y)]]
                    v += [1, -1]
                row += 1
    W = sp.csr_matrix((np.array(v, dtype=np.int64), (r, k)), shape=(row, len(state)))
    return state, (W.T @ W).tocsr()


def without_signs(state, A):
    """the signs (-1)^(sum of the sites in S) turn A into a matrix without negative entries"""
    A = sp.csr_matrix(A)
    s = np.empty(A.shape[0], dtype=np.int64)
    for (S, _), i in state.items():
        s[i] = -1 if sum(j for j in range(S.bit_length()) if (S >> j) & 1) % 2 else 1
    D = sp.diags(s, dtype=np.int64)
    B = (D @ A @ D).tocsr()
    return B, bool((B.data >= 0).all())


# ---------------------------------------------------------------- one piece: two walks from site i, arms a (left) and b (right)
def piece(a, b, joined=1):
    """x_0..x_a, y_0..y_b without signs:  joined * (p + q)^2 + (2 - joined)(p^2 + q^2) + 2 (all further steps)^2, p and q the first
    steps, every step a sum of its two ends.  joined = 1 is the chain."""
    n = a + b + 2
    M = np.zeros((n, n), dtype=np.int64)
    x, y = list(range(a + 1)), list(range(a + 1, n))

    def square(sites, w):
        for i in sites:
            for j in sites:
                M[i, j] += w
    square([x[0], x[1], y[0], y[1]], joined)
    square([x[0], x[1]], 2 - joined)
    square([y[0], y[1]], 2 - joined)
    for z in (x, y):
        for k in range(1, len(z) - 1):
            square([z[k], z[k + 1]], 2)
    return M


def top(M):
    return float(np.linalg.eigvalsh(np.asarray(M, dtype=float))[-1])


def middle(N):
    return piece((N - 1) // 2, N - 1 - (N - 1) // 2)


def between(u, v):
    """a fraction halfway between two floats"""
    return (Fraction(u) + Fraction(v)) / 2, 0


def decimal_square(text):
    """the square of a decimal number, as a fraction"""
    return Fraction(text) ** 2, 0


def positive_definite(A):
    """every pivot of the elimination is positive, in fractions"""
    A = [[Fraction(int(x)) for x in row] for row in A]
    for k, pivot in enumerate(A):
        if pivot[k] <= 0:
            return False
        for row in A[k + 1:]:
            if row[k]:
                f = row[k] / pivot[k]
                for j in range(k, len(A)):
                    if pivot[j]:
                        row[j] -= f * pivot[j]
    return True


def one_level_above_8(a, b):
    """M < 8 + s s^T / 2, s the sum over the four sites of the joining operator: one square lifts one level at most"""
    s = np.zeros(a + b + 2, dtype=np.int64)
    s[[0, 1, a + 1, a + 2]] = 1
    return positive_definite(16 * np.identity(len(s), dtype=np.int64) + np.outer(s, s) - 2 * piece(a, b))


print("1. The rule: a shared excitation steps, the extra one stands still")
for N, n in ((4, 1), (6, 1), (5, 2), (6, 2), (7, 2), (7, 3)):
    s1, A1 = from_bit_strings(N, n)
    s2, A2 = by_the_rule(N, n)
    perm = [s2[k] for k in s1]
    same = set(s1) == set(s2) and (A1 == A2.toarray()[np.ix_(perm, perm)]).all()
    check(f"N = {N}, block ({n},{n + 1}): V V^T from bit strings = V V^T from the rule, {len(s1)} coherences", bool(same))

print("\n2. The pieces, c = 2")


def sum_of_pieces(N, state, joined=1):
    A = np.zeros((len(state), len(state)), dtype=np.int64)
    for i in range(1, N - 1):
        ix = [state[(1 << (i - k), 1 << (i + 1))] for k in range(i + 1)] + [state[(1 << (i + k), 1 << (i - 1))] for k in range(N - i)]
        A[np.ix_(ix, ix)] += piece(i, N - 1 - i, joined)
    return A


for N in range(3, 13):
    st, A = from_bit_strings(N, 1)
    B, nonneg = without_signs(st, A)
    B = B.toarray()
    ends = [st[(1, 2)], st[(1 << (N - 1), 1 << (N - 2))]]
    ok = nonneg and (B == sum_of_pieces(N, st)).all() and not B[ends].any()
    check(f"N = {N:2d}: {N - 2} pieces and two zeros give V V^T, every entry", bool(ok))
check("control: with the joining operator left out (N = 6) they do not", bool((without_signs(*from_bit_strings(6, 1))[0].toarray()
      != sum_of_pieces(6, from_bit_strings(6, 1)[0], joined=0)).any()))

print("\n3. The limit 3 + 3 sqrt 3, on endless walks")
t = (-1, 1)
u = [(1, 0), (0, 1)]
while len(u) < 12:
    u.append(mul(u[-1], t))


def combine(*terms):
    return (sum(w * z[0] for w, z in terms), sum(w * z[1] for w, z in terms))


rows_ok = [combine((2, u[0]), (2, u[1]), (1, u[0]), (1, u[1])) == mul(LIMIT, u[0]),
           combine((4, u[1]), (2, u[0]), (1, u[0]), (1, u[1]), (2, u[2])) == mul(LIMIT, u[1])]
rows_ok += [combine((4, u[k]), (2, u[k - 1]), (2, u[k + 1])) == mul(LIMIT, u[k]) for k in range(2, 11)]
check("u = (1, r, r t, r t^2, ...) on both walks: M u = (3 + 3 r) u, rows 0 to 10, in a + b sqrt 3", all(rows_ok))
check("0 < t < 1, so u is square summable, and 3 + 3 r > 8", positive(*t) and positive(2, -1) and positive(3 - 8, 3))
M = piece(10, 10)
Mu = [combine(*[(int(M[i, j]), (u + u)[j % 12 if j < 11 else 12 + (j - 11)]) for j in range(22) if M[i, j]]) for i in range(22)]
U = u[:11] + u[:11]
gap = [combine((1, mul(LIMIT, U[i])), (-1, Mu[i])) for i in range(22)]
check("on finite walks (arms 10, 10) M u falls short of (3 + 3 r) u at the two ends and nowhere else",
      all((positive(*gap[i]) if i in (10, 21) else gap[i] == (0, 0)) for i in range(22)))

print("\n4. Every N from 3 to 40, c = 2")
tops = {N: [top(piece(i, N - 1 - i)) for i in range(1, N - 1)] for N in range(3, 42)}
check("the middle piece carries the top: every other piece lies below a number the middle one exceeds (N = 5..40)",
      all(above(middle(N), z) and all(below(piece(i, N - 1 - i), z) for i in range(1, (N - 1) // 2))
          for N in range(5, 41) for z in [between(top(middle(N)), max(tops[N][:(N - 1) // 2 - 1]))]))
check("the top rises with every site: a number between each N and the next (N = 3..40)",
      all(below(middle(N), z) and above(middle(N + 1), z) for N in range(3, 41) for z in [between(top(middle(N)), top(middle(N + 1)))]))
check("and stays below 3 + 3 sqrt 3", all(below(middle(N), LIMIT) for N in range(3, 41)))
near = (3 - Fraction(1, 200000), 3)
check("tight: at N = 40 it exceeds 3 + 3 sqrt 3 - 1/200000", above(middle(40), near))
print("        sigma_0: " + ", ".join(f"{N}: {math.sqrt(top(middle(N))):.10f}" for N in list(range(3, 16)) + [40]))
print(f"        limit    {math.sqrt(value(LIMIT)):.10f}, 2 / sigma_0 = {2 / math.sqrt(value(LIMIT)):.10f}")
svd = max(abs(math.sqrt(top(middle(N))) - math.sqrt(top(from_bit_strings(N, 1)[1]))) for N in range(3, 13))
print(f"        against the largest singular value of V itself, N = 3..12: largest difference {svd:.1e}")

print("\n5. The band edge 8")
w = np.array([3, 5, 3, 1, 3, 5, 3, 1])
check("N = 7: M (3, 5, 3, 1 | 3, 5, 3, 1) = 8 (3, 5, 3, 1 | 3, 5, 3, 1), so sigma_0(7) = 2 sqrt 2", bool((piece(3, 3) @ w == 8 * w).all()))
check("N < 7 stays below 8", all(below(middle(N), (8, 0)) for N in range(3, 7)))
for N in (8, 9, 10, 16, 40):
    ab = [i for i in range(1, N - 1) if above(piece(i, N - 1 - i), (8, 0))]
    be = [i for i in range(1, N - 1) if below(piece(i, N - 1 - i), (8, 0))]
    want = [3, 4] if N == 8 else list(range(2, N - 2))
    one = all(one_level_above_8(i, N - 1 - i) for i in ab)
    check(f"N = {N}: above 8 are the pieces {want[0]}..{want[-1]}, {len(want)} of them, one level each; the others lie below 8",
          ab == want and sorted(ab + be) == list(range(1, N - 1)) and one)
check("a site near one end keeps a lower value: with 40 steps to the other end, two steps give 2.8367, three 2.8502",
      all(above(piece(a, 40), decimal_square(lo)) and below(piece(a, 40), decimal_square(hi))
          for a, lo, hi in ((2, "2.8367", "2.8368"), (3, "2.8502", "2.8503"))))

print("\n6. The approach, N = 2m + 1")
q, powers = (4, -2), {0: (1, 0)}
for m in range(1, 20):
    powers[m] = mul(powers[m - 1], q)
check("3 + 3 sqrt 3 - q^m < sigma_0^2 < 3 + 3 sqrt 3 - q^m / 2, q = 4 - 2 sqrt 3, m = 5..19",
      all(above(piece(m, m), (3 - powers[m][0], 3 - powers[m][1])) and
          below(piece(m, m), (3 - Fraction(powers[m][0], 2), 3 - Fraction(powers[m][1], 2))) for m in range(5, 20)))
check("control: at m = 4 the lower of the two fails", not above(piece(4, 4), (3 - powers[4][0], 3 - powers[4][1])))

print("\n7. The mirror")
for N in (6, 7):
    st, A = from_bit_strings(N, 1)
    flip = [0] * len(st)
    for (S, e), i in st.items():
        flip[i] = st[(1 << (N - 1 - (S.bit_length() - 1)), 1 << (N - 1 - (e.bit_length() - 1)))]
    left = [st[(1 << (2 - k), 1 << 3)] for k in range(3)]                       # the walk to the left from site 2
    goes = [st[(1 << (N - 3 + k), 1 << (N - 4))] for k in range(3)]             # the walk to the right from site N - 3
    check(f"N = {N}: the mirror commutes with V V^T and takes the left walk from site 2 to the right walk from site {N - 3}",
          bool((A == A[np.ix_(flip, flip)]).all()) and [flip[i] for i in left] == goes)


def folded(m, first):
    """one walk of m steps, the first with the weight `first`, the others with 2"""
    P = np.zeros((m + 1, m + 1), dtype=np.int64)
    for k in range(m):
        P[np.ix_([k, k + 1], [k, k + 1])] += first if k == 0 else 2
    return P


def odd_part(m):
    """the part of the middle piece (arms m, m) with x = -y: its first step has weight 1"""
    return folded(m, 1)


def halves(N):
    """V V^T without signs on the operators even and odd under the mirror (odd N), from V; the coherences of pieces 1..m-1, then the
    left walk of the middle piece, then the end [0; 1], each standing for itself plus or minus its mirror image"""
    st, A = from_bit_strings(N, 1)
    B, m = without_signs(st, A)[0].toarray(), (N - 1) // 2
    walk = lambda i, a, b: [(i - k, i + 1) for k in range(a + 1)] + [(i + k, i - 1) for k in range(b + 1)]
    stand = [z for i in range(1, m) for z in walk(i, i, N - 1 - i)] + walk(m, m, -1) + [(0, 1)]
    here = [st[(1 << s, 1 << e)] for s, e in stand]
    there = [st[(1 << (N - 1 - s), 1 << (N - 1 - e))] for s, e in stand]
    assert len(set(here + there)) == len(st)
    return B[np.ix_(here, here)] + B[np.ix_(here, there)], B[np.ix_(here, here)] - B[np.ix_(here, there)]


def half_from_pieces(N, middle_part):
    parts = [piece(i, N - 1 - i) for i in range(1, (N - 1) // 2)] + [middle_part, np.zeros((1, 1), dtype=np.int64)]
    return sp.block_diag(parts, dtype=np.int64).toarray()


for N in (3, 5, 7, 9, 11):
    (even, odd), m = halves(N), (N - 1) // 2
    check(f"N = {N}: each R-half of V V^T, every entry: a zero, the middle walk with the first weight 3 (even), 1 (odd)" + (", and the piece 1" if m == 2 else f", and the pieces 1..{m - 1}" if m > 2 else ""),
          bool((even == half_from_pieces(N, folded(m, 3))).all() and (odd == half_from_pieces(N, odd_part(m))).all()))
ok = True
for N in range(5, 40, 2):
    m = (N - 1) // 2
    second = max(top(piece(m - 1, m + 1)), top(odd_part(m)))
    z = between(top(piece(m, m)), second)
    ok = ok and above(piece(m, m), z) and below(piece(m - 1, m + 1), z) and below(odd_part(m), z)
check("odd N = 5..39: the largest value of the R-odd block lies below that of the R-even block", ok)


def odd_block(N):
    m = (N - 1) // 2
    return max([top(odd_part(m))] + ([top(piece(m - 1, m + 1))] if m > 1 else []))


print("        R-even, R-odd: " + ", ".join(f"{N}: {math.sqrt(top(middle(N))):.4f}, {math.sqrt(odd_block(N)):.4f}" for N in (3, 5, 7, 9, 11)))

print("\n8. The larger blocks, c >= 3")
for N, n in ((9, 2), (12, 2), (9, 3), (12, 3), (11, 4)):
    st, A = by_the_rule(N, n)
    B, nonneg = without_signs(st, A)
    z = Fraction(top(middle(N))) + Fraction(1, 10 ** 6)                         # just above sigma_0(2, N)^2
    check(f"N = {N}, c = {n + 1}: sigma_0^2 < (c - 1)(sigma_0(2, N)^2 + 1e-6) and < (c - 1)(3 + 3 sqrt 3), sigma_0 = {math.sqrt(sla.eigsh(B.astype(float), k=1, which='LA', return_eigenvectors=False)[0]):.6f}",
          nonneg and below(middle(N), (z, 0)) and below(B, (n * z, 0)) and below(B, (3 * n, 3 * n)))


def quotients(N, held, walks):
    """<psi, V V^T psi>/<psi, psi> for one shared excitation beside the extra one in the stretch `held` and one free in each stretch of
    `walks`, and the sum of the single quotients; every stretch is a pair (first site, sites)"""
    st, A = by_the_rule(N, 1)
    first, size = held
    inner = {(s, e): i for i, (s, e) in enumerate((s, e) for s in range(first, first + size) for e in range(first, first + size) if s != e)}
    block = without_signs(st, A)[0].toarray()[np.ix_(*[[st[(1 << s, 1 << e)] for s, e in inner]] * 2)]
    w = integer_vector(np.linalg.eigh(block.astype(float))[1][:, -1], 1000)
    single = [Fraction(sum(int(block[i, j]) * w[i] * w[j] for i, j in zip(*np.nonzero(block))), sum(x * x for x in w))]
    sines = []
    for f, L in walks:
        v = {f + k: round(1000 * math.sin(math.pi * (k + 1) / (L + 1))) for k in range(L)}
        steps = sum((v.get(s, 0) + v.get(s + 1, 0)) ** 2 for s in range(N - 1))
        single.append(Fraction(2 * steps, sum(x * x for x in v.values())))
        sines.append(v)
    st, A = by_the_rule(N, 1 + len(walks))
    psi = [0] * len(st)
    for (s, e), i in inner.items():
        for free in itertools.product(*[v.items() for v in sines]):
            psi[st[((1 << s) + sum(1 << k for k, _ in free), 1 << e)]] = w[i] * math.prod(x for _, x in free)
    B = without_signs(st, A)[0]
    return Fraction(sum(x * y for x, y in zip(psi, times(B, psi))), sum(x * x for x in psi)), sum(single)


for N, held, walks in ((11, (0, 5), [(7, 4)]), (13, (3, 5), [(10, 3)]), (13, (0, 5), [(7, 2), (11, 2)])):
    whole, parts = quotients(N, held, walks)
    check(f"N = {N}, c = {2 + len(walks)}: one excitation held beside the extra one, {len(walks)} free, two empty sites between: the quotients add, in fractions", whole == parts)
whole, parts = quotients(9, (0, 5), [(5, 4)])
check("control: with no empty site between the two stretches they do not", whole != parts)
for n, last, first in ((2, 17, 18), (3, 31, 32)):
    lo, hi = without_signs(*by_the_rule(last, n)), without_signs(*by_the_rule(first, n))
    check(f"c = {n + 1}: sigma_0^2 passes 8 (c - 1) = {8 * n} between N = {last} and N = {first}",
          lo[1] and hi[1] and below(lo[0], (8 * n, 0)) and above(hi[0], (8 * n, 0)))
for N, lo, hi in ((40, "4.0213", "4.0214"), (60, "4.0232", "4.0233")):
    B, nonneg = without_signs(*by_the_rule(N, 2))
    check(f"c = 3, N = {N}: {lo} < sigma_0 < {hi}, below the lower bound of the limit",
          nonneg and above(B, decimal_square(lo)) and below(B, decimal_square(hi)) and below(B, (11, 3)))
print("        bounds for the limit: " + "; ".join(
    f"c = {c}: {math.sqrt(8 * (c - 2) + value(LIMIT)):.4f} to {math.sqrt((c - 1) * value(LIMIT)):.4f}" for c in (2, 3, 4, 5)))

print("\n9. One shared excitation more")


def coherences(N, n, d):
    """|A><B| with n sites in A, n + 1 in B, differing at d sites, as bit masks"""
    A, B = ([sum(1 << i for i in q) for q in itertools.combinations(range(N), k)] for k in (n, n + 1))
    return {s: i for i, s in enumerate((a, b) for a in A for b in B if bin(a ^ b).count("1") == d)}


def hop(p, q, frm, to):
    """the part of [s+_p s-_q + h.c., .] that leads from the coherences `frm` to the coherences `to`"""
    m = 1 << p | 1 << q
    r, k, v = [], [], []
    for (a, b), i in frm.items():
        for x, sign in (((a ^ m, b), 1), ((a, b ^ m), -1)):
            if bin((a if sign == 1 else b) & m).count("1") == 1 and x in to:
                r, k, v = r + [to[x]], k + [i], v + [sign]
    return sp.csr_matrix((np.array(v, dtype=np.int64), (r, k)), shape=(len(to), len(frm)))


def fill(N, frm, to, strings):
    """rho -> sum_l s+_l rho s-_l, or with the Jordan-Wigner signs sum_l c+_l rho c_l"""
    r, k, v = [], [], []
    for (a, b), i in frm.items():
        for site in range(N):
            if not (a | b) >> site & 1:
                before = bin(a & (1 << site) - 1).count("1") + bin(b & (1 << site) - 1).count("1")
                r, k, v = r + [to[(a | 1 << site, b | 1 << site)]], k + [i], v + [(-1) ** before if strings else 1]
    return sp.csr_matrix((np.array(v, dtype=np.int64), (r, k)), shape=(len(to), len(frm)))


def zero(M):
    return abs(M).sum() == 0


def from_uniform(N, n, p, q, one):
    """[h_b, .] on the sum of all coherences that differ at one site: the part there, and the part at three"""
    u = np.ones(len(one), dtype=np.int64)
    return hop(p, q, one, one) @ u, hop(p, q, one, coherences(N, n, 3)) @ u


def joined(N, n):
    """the largest share of [h_b, |c_1>] in the top space of V V^T, over the bonds of the chain"""
    one = coherences(N, n, 1)
    V = sum(hop(l, l + 1, coherences(N, n, 3), one) for l in range(N - 1)).toarray().astype(float)
    w, U = np.linalg.eigh(V @ V.T)
    U = U[:, w > w[-1] - 1e-9]
    x = [from_uniform(N, n, l, l + 1, one)[0] for l in range(N - 1)]
    return max(np.linalg.norm(U.T @ y) / np.linalg.norm(y) for y in x)


for N, n in ((5, 2), (6, 2), (6, 3), (7, 3)):
    low, high = [[coherences(N, k, d) for d in (1, 3)] for k in (n - 1, n)]
    G, W = [[fill(N, low[j], high[j], strings) for j in (0, 1)] for strings in (False, True)]
    chain, others = [(l, l + 1) for l in range(N - 1)], [b for b in itertools.combinations(range(N), 2) if b[1] - b[0] > 1]

    def through(F, bonds):
        """V F = F V and V^T F = F V^T, bond by bond"""
        return [zero(hop(*b, high[1], high[0]) @ F[1] - F[0] @ hop(*b, low[1], low[0]))
                and zero(hop(*b, high[0], high[1]) @ F[0] - F[1] @ hop(*b, low[0], low[1])) for b in bonds]
    check(f"N = {N}, {n - 1} -> {n} shared: G goes through V and its transpose for each of the {len(chain + others)} pairs of sites by itself",
          all(through(G, chain + others)))
    check("    F125's W on the chain's bonds; control: on no other bond", all(through(W, chain)) and not any(through(W, others)))
    check("    control: past the steps of the extra excitation W goes, G does not",
          all(zero(hop(*b, high[0], high[0]) @ W[0] - W[0] @ hop(*b, low[0], low[0])) for b in chain)
          and not any(zero(hop(*b, high[0], high[0]) @ G[0] - G[0] @ hop(*b, low[0], low[0])) for b in chain))
    F = fill(N, coherences(N, n - 2, 1), low[0], False)
    check(f"    G^T G = G G^T + {N + 1 - 2 * n} on {n - 1} shared, so G is one-to-one there",
          N + 1 - 2 * n > 0 and zero(G[0].T @ G[0] - F @ F.T - (N + 1 - 2 * n) * sp.identity(len(low[0]), dtype=np.int64, format="csr")))
    V = sum(hop(*b, high[1], high[0]) for b in chain)
    extra = {i: (a ^ b).bit_length() - 1 for (a, b), i in high[0].items()}
    kept = {i: extra[i] - 2 * bin(a & (1 << extra[i]) - 1).count("1") for (a, _), i in high[0].items()}
    A = (V @ V.T).tocoo()
    entries = [(i, j) for i, j, x in zip(A.row, A.col, A.data) if x]
    check(f"    V V^T keeps e - 2 (shared to the left of e), {len(set(kept.values()))} values, and it does move e",
          all(kept[i] == kept[j] for i, j in entries) and any(extra[i] != extra[j] for i, j in entries))
    ok = True
    for p, q in chain:
        start = coherences(N, 1, 1)
        psi = np.zeros(len(start), dtype=np.int64)
        for (a, b), i in start.items():
            if a ^ b in (1 << p, 1 << q):
                psi[i] = 2 * n * (a == (1 << p | 1 << q) ^ a ^ b) - 1
        for k in range(2, n + 1):
            psi = fill(N, coherences(N, k - 1, 1), coherences(N, k, 1), False) @ psi
        at_one, at_three = from_uniform(N, n, p, q, high[0])
        ok = ok and not at_three.any() and at_one.any() and (math.factorial(n) * at_one == psi).all()
    check(f"    a bond keeps the uniform state at distance one, where it is G^{n - 1}/{n}! of a function of one shared site", ok)
B, nonneg = without_signs(*by_the_rule(5, 2))
check("sigma_0(3, 5)^2 > 3 + 3 sqrt 3, above every sigma_0(2, N)^2", nonneg and above(B, LIMIT))
far, near = {b: joined(*b) for b in ((5, 2), (6, 2), (6, 3), (7, 3))}, {b: joined(*b) for b in ((4, 1), (5, 1), (6, 1), (7, 1), (4, 2))}
print("        share of the top space in what a bond makes of the uniform state, (N, n):",
      "; ".join(f"{b}: {x:.1e}" for b, x in far.items()), "|", "; ".join(f"{b}: {x:.2f}" for b, x in near.items()))
check("from c = 3 on no bond joins the uniform state to the top; control: at c = 2 one does, (2, 3) at N = 4 among them",
      max(far.values()) < 1e-9 and min(near.values()) > 0.1)

print("\n10. The response at c = 3 without what the bonds make of the uniform state")


def response(N, n, Q, taken_from=None, g=0.05):
    """the largest |K_b| for t between 0.2 and 2.4 times 1/(4 g), K_b = 2 Re <rho| S |d rho / d J_b>, for every bond of the chain; on the
    whole block, or on the block without the directions [h_b, .]|c_k>, k = taken_from the number of sites where the two sides differ;
    and the number of directions taken out"""
    st = {s: i for i, s in enumerate(sorted(x for d in range(1, 2 * n + 2, 2) for x in coherences(N, n, d)))}
    d = np.array([bin(a ^ b).count("1") for a, b in st])
    M = [-1j * hop(l, l + 1, st, st).toarray() for l in range(N - 1)]
    reads = np.array([[a ^ b == 1 << e for a, b in st] for e in range(N)], dtype=float)
    B, count = np.eye(len(st)), 0
    if taken_from:
        c = (d == taken_from) / math.sqrt((d == taken_from).sum())
        X = np.stack([x @ c - c * (c @ x @ c) for x in M], axis=1)
        U, s, _ = np.linalg.svd(X)
        count = int((s > 1e-10).sum())
        B = U[:, count:]
    H = B.conj().T
    lam, R = np.linalg.eig(H @ (np.diag(-2 * g * d) + Q * g * sum(M)) @ B)
    Ri = np.linalg.inv(R)
    start, gap = Ri @ H @ np.ones(len(st)) / (2 * math.sqrt(len(st))), lam[None, :] - lam[:, None]
    same = np.abs(gap) < 1e-9
    top = np.zeros(N - 1)
    for t in np.linspace(0.2, 2.4, 23) / (4 * g):
        e = np.exp(lam * t)
        kernel = np.where(same, t * e[:, None], (e[None, :] - e[:, None]) / np.where(same, 1, gap))
        rho = reads @ B @ R @ (e * start)
        for b, x in enumerate(M):
            change = reads @ B @ R @ ((Ri @ H @ x @ B @ R * kernel) @ start)
            top[b] = max(top[b], abs(4 * np.real(rho.conj() @ change)))
    return top, count


for N in (5, 6):
    left, other, counts = [], [], set()
    for Q in (0.5, 1.5, 3.0):
        whole = response(N, 2, Q)[0]
        for k, shares, pick in ((1, left, max), (3, other, min)):
            part, count = response(N, 2, Q, k)
            shares.append(pick(part / whole))
            counts.add(count)
    check(f"c = 3, N = {N}, Q = 0.5, 1.5, 3: without these {N - 1} directions at most {', '.join(f'{100 * x:.2g}' for x in left)} per cent of the response is left; "
          f"control: without as many made of the uniform state at distance three, at least {100 * min(other):.0f} per cent", max(left) < 0.013 and min(other) > 1 and counts == {N - 1})

print()
print(f"{'ALL CHECKS PASS' if not FAILS else str(len(FAILS)) + ' FAILED: ' + '; '.join(FAILS)}")
sys.exit(1 if FAILS else 0)
