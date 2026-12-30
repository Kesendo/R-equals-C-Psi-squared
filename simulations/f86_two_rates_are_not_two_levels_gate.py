"""Two decay rates are not two levels: what the c = 2 block of the XY chain does with F86's two-level form, and what the four-mode
polynomial shows.  The checks behind PROOF_F86A_EP_MECHANISM.md (the reduction) and PROOF_F86B_OBSTRUCTION.md (route L1).

Block (1, 2): one excitation in the ket, two in the bra; gamma_0 = 1, J = Q; L = -i Q [H, .] - 2 HD, H the hopping between
neighbours with amplitude 1.  HD, the number of sites where ket and bra differ, is 1 or 3: two rates, on a space of dimension
N * N (N - 1) / 2.  |c1>, |c3> are the equal sums over HD = 1 and HD = 3; |u0>, |v0> the top singular pair of the part of [H, .]
between the two.  "even", "odd": the sign under the reflection of the chain.

  1  <c1|[H, .]|c3> = 0, in integers: on the two equal sums the rates are not coupled at all
  2  on a top pair (u0, v0) whose sites flipped in u0 are all even or all odd, L is F86's 2 x 2; and H leads the pair out of its own
     plane, by 1.62 to 2.11 in units of J, more than half of sigma_0
  3  at Q = 2 / sigma_0 the 2 x 2 has both its eigenvalues at -4; the block's nearest one is 1.18 or more away
  4  the four modes (c1, c3, u0, v0) couple out of their space as well.  Their polynomial on the even pair: as Q runs around its
     branch points the four roots are carried into one another, so it has no factor with coefficients rational in Q, whatever
     numbers stand in them.  On the axis no two of the four meet at a Q > 0: the point where the two near -4 do lies beside it
  5  the odd pair does not couple to c1, c3: its polynomial splits, and the coefficient of x in it has a cubic term in Q all the same.
     The even pair has the sigma_0 of the whole block, the odd one has it at even N only
  6  Heisenberg bonds under equal light: the probe and the rates are unchanged by every exchange of two sites, in integers, so F86's
     derivative is zero there; with another rate at one site the rates are not
  7  the Petermann factor K on a grid of Q: the rows LocalGlobalEpLink.cs holds, read from that file, are what comes out.  Its tallest
     maxima stand beside exceptional points, on the real axis at N = 5 and 7, beside it at N = 6 and 8.  K grows as one over the distance to them, so its height says how near a grid point lies; and a pair that meets
     there parts so fast that half a grid step away another level is nearer than the partner
  8  what holds such a point on the real axis: a mirror with complex conjugation that keeps a reflection half of the block.  At odd N it is
     the sign (-1)^(sum of the occupied sites), at N = 4 the palindrome; at N = 6 and 8 neither keeps a half.  A ZZ term breaks the sign
     and keeps the palindrome, a loss at the two ends the other way round, and the points of N = 4, 5, 7 stay or leave accordingly.  A mirror
     holds one point: two of N = 4 that run together under a larger ZZ term leave the axis as a conjugate pair
  9  at N = 3 the block does hold two such levels, though not on its top pair: the half that the reflection turns is, exactly, two modes at the
     rate -2 at every Q and a 2 x 2 with the rates -2 and -6 and the coupling sqrt 2.  Its two levels meet at Q = sqrt 2, not at 2 / sigma_0;
     the palindrome carries the point to block (1, 1), where it is the coherence horizon

Exit code 1 on any failure.
"""
import itertools
import os
import re
import sys

import numpy as np

FAILS = []


def check(label, ok):
    print(("  ok    " if ok else "  FAIL  ") + label, flush=True)
    if not ok:
        FAILS.append(label)


def block(N):
    """the (1,2) block: [H, .] in integers, the number of differing sites, the reflection, the differing site where it is one"""
    kets, bras = [(i,) for i in range(N)], list(itertools.combinations(range(N), 2))

    def hop(states):
        at = {s: k for k, s in enumerate(states)}
        M = np.zeros((len(states),) * 2, dtype=np.int64)
        for s in states:
            for p in s:
                for q in (p - 1, p + 1):
                    if 0 <= q < N and q not in s:
                        M[at[tuple(sorted(set(s) - {p} | {q}))], at[s]] += 1
        return M
    A, B = hop(kets), hop(bras)
    C = np.kron(A, np.eye(len(bras), dtype=np.int64)) - np.kron(np.eye(len(kets), dtype=np.int64), B.T)
    pairs = [(a, b) for a in kets for b in bras]
    at = {p: k for k, p in enumerate(pairs)}
    flip = [at[((N - 1 - a[0],), tuple(sorted(N - 1 - x for x in b)))] for a, b in pairs]
    hd = np.array([len(set(a) ^ set(b)) for a, b in pairs])
    return C, hd, flip, np.array([sum(set(a) ^ set(b)) if h == 1 else -1 for (a, b), h in zip(pairs, hd)])


def top_pair(C, hd, flip, sign):
    """the top singular pair of the part of C from HD = 3 to HD = 1, inside one reflection sector"""
    n = len(hd)
    P = (np.eye(n) + sign * np.eye(n)[flip]) / 2
    U, s, Vt = np.linalg.svd(np.diag((hd == 1) * 1.0) @ P @ C @ P @ np.diag((hd == 3) * 1.0))
    return s[0], U[:, 0], Vt[0]


def site_pair(C, hd, site):
    """the top singular pair of the part of C from HD = 3 to HD = 1 among the pairs whose sites flipped in u0 are all even or all odd"""
    found = []
    for parity in (0, 1):
        U, s, Vt = np.linalg.svd(np.diag(((hd == 1) & (site % 2 == parity)) * 1.0) @ C @ np.diag((hd == 3) * 1.0))
        found.append((s[0], U[:, 0], Vt[0]))
    return max(found, key=lambda x: x[0])


def from_minus_four(rates, M, Q):
    """how far the nearest eigenvalue of rates - i Q M lies from -4"""
    return np.abs(np.linalg.eigvals(np.diag(rates) - 1j * Q * M) + 4).min()


def four_modes(C, hd, flip, sign):
    """[H, .] and the rates on the four modes, and how far H leads each of them out of their space"""
    c1, c3 = [(hd == k) / np.sqrt((hd == k).sum()) for k in (1, 3)]
    _, u, v = top_pair(C, hd, flip, sign)
    B = np.stack([c1, c3, u, v], axis=1)
    M = B.T @ C @ B
    return M, B.T @ (-2.0 * hd[:, None] * B), np.linalg.norm(C @ B - B @ M, axis=0)


RATES = np.diag([-2.0, -6.0, -2.0, -6.0])


def polynomial(M, Q):
    """the four roots at Q"""
    return np.linalg.eigvals(RATES - 1j * Q * M)


def cubic_term(M):
    """the coefficient of Q^3 in the coefficient of x of the polynomial whose roots are the four values"""
    q = np.exp(2j * np.pi * np.arange(5) / 5)
    return sum(np.poly(polynomial(M, z))[3] * z ** -3 for z in q) / 5


def branch_points(M):
    """the zeros of the discriminant away from Q = 0, from its values on a circle.  Its degree is at most 12, and Q = 0 is a zero of
    order 4: there the two rates are doubled, and each double parts in proportion to Q"""
    z = 2.0 * np.exp(2j * np.pi * np.arange(16) / 16)
    d = [np.prod([(a - b) ** 2 for a, b in itertools.combinations(polynomial(M, q), 2)]) for q in z]
    coeff = np.fft.fft(d) / 16 / 2.0 ** np.arange(16)
    large = [k for k in range(16) if abs(coeff[k]) > 1e-9 * np.abs(coeff).max()]
    assert min(large) >= 4, "the zero at Q = 0 has a lower order"
    return np.roots(coeff[max(large):3:-1])


def carried(M, path):
    """follow the four roots along a path of Q values; returns how the start roots sit at the end"""
    start = now = polynomial(M, path[0])
    for q in path[1:]:
        new = polynomial(M, q)
        order = min(itertools.permutations(range(4)), key=lambda p: sum(abs(new[p[k]] - now[k]) for k in range(4)))
        now = new[list(order)]
    return tuple(int(np.argmin(np.abs(start - x))) for x in now)


def one_family(M, base=0.137 + 0.061j):
    """are all four roots carried into one another by loops around the branch points?"""
    zeros = branch_points(M)
    distinct = [z for k, z in enumerate(zeros) if all(abs(z - w) > 1e-4 for w in zeros[:k])]
    reach = {0}
    moves = []
    for z in distinct:
        r = 0.25 * min([abs(z - w) for w in distinct if w is not z] + [abs(z - base)])
        d = (z - base) / abs(z - base)
        there = base + d * np.linspace(0, abs(z - base) - r, 900)
        around = z - d * r * np.exp(1j * np.linspace(0, 2 * np.pi, 240))
        moves.append(carried(M, np.concatenate([there, around, there[::-1]])))
    while True:
        more = reach | {m[k] for m in moves for k in reach}
        if more == reach:
            return len(reach) == 4, len(distinct), sum(m != (0, 1, 2, 3) for m in moves)
        reach = more


print("1. to 5. the block (1, 2), N = 5 to 8")
for N in (5, 6, 7, 8):
    C, hd, flip, site = block(N)
    one, three = hd == 1, hd == 3
    check(f"N = {N}: dimension {len(hd)}; between the equal sums of the two rates [H, .] is 0", int(C[np.ix_(one, three)].sum()) == 0)
    s0, u, v = site_pair(C, hd, site)
    pair = np.stack([u, v], axis=1)
    M2 = pair.T @ C @ pair
    out = [np.linalg.norm(C @ w - pair @ (pair.T @ C @ w)) for w in (u, v)]
    check(f"N = {N}: on the top pair whose flipped sites have one parity [H, .] is sigma_0 = {s0:.6f} between the two and nothing on either; it leads "
          f"them out of their plane by {out[0]:.3f} and {out[1]:.3f}", np.abs(M2 - s0 * np.eye(2)[::-1]).max() < 1e-13 and s0 / 2 < 1.615 < min(out) and max(out) < 2.115)
    two, near = from_minus_four([-2.0, -6.0], M2, 2 / s0), from_minus_four(-2.0 * hd, C, 2 / s0)
    check(f"N = {N}: at Q = 2/sigma_0 the 2 x 2 is at -4, the block's nearest eigenvalue is {near:.3f} away", two < 1e-6 and near > 1.18)
    s, M = {}, {}
    for sign, name in ((1, "even"), (-1, "odd")):
        M[sign], rates, leak = four_modes(C, hd, flip, sign)
        s[sign] = top_pair(C, hd, flip, sign)[0]
        check(f"N = {N}, {name} pair, sigma_0 = {s[sign]:.6f}: H leads the four modes out of their space by " + ", ".join(f"{x:.2f}" for x in leak)
              + "; their rates are -2, -6, -2, -6", leak.min() > 0.5 and np.abs(rates - RATES).max() < 1e-13)
    whole, points, moving = one_family(M[1])
    check(f"N = {N}, even pair: {points} branch points, each exchanges two roots, and together they join all four", whole and points == moving == 8)
    beside = min((z for z in branch_points(M[1]) if z.real > 0), key=lambda z: abs(z.imag))
    a, b = min(itertools.combinations(polynomial(M[1], beside.real), 2), key=lambda p: abs(p[0] - p[1]))
    check(f"N = {N}, even pair: the branch point nearest to the axis is Q = {beside:.6f}; on the axis two of the four come within {abs(a - b):.3f} there, "
          f"around {(a + b).real / 2:.3f}", 1e-4 < abs(beside.imag) < 2e-3 and abs(a - b) > 0.05 and abs((a + b).real / 2 + 4) < 0.05)
    rest = np.abs(M[-1][:2, 2:]).max()
    cubic = {sign: cubic_term(M[sign]) for sign in (1, -1)}
    check(f"N = {N}, odd pair: coupling to c1 and c3 {rest:.0e}; its four roots fall into separate families, and the coefficient of x has the cubic "
          f"term {cubic[-1].imag:.2f} i Q^3 (even pair: {cubic[1].imag:.2f})", rest < 1e-13 and not one_family(M[-1])[0] and min(abs(c) for c in cubic.values()) > 1)
    check(f"N = {N}: the even pair has the sigma_0 of the whole block, the odd one " + ("too" if N % 2 == 0 else "a smaller one"),
          abs(s[1] - s0) < 1e-12 and (abs(s[-1] - s0) < 1e-12) == (N % 2 == 0))



def light(N, last):
    """the rate of |x><y| in units of -2 gamma_0: the sites where the two differ, the last site counted `last` times"""
    x = np.arange(2 ** N)
    bits = (x[:, None] ^ x[None, :])[..., None] >> np.arange(N) & 1
    return bits @ np.array([1] * (N - 1) + [last])


print("\n6. Heisenberg bonds")
for N in (4, 5, 6):
    for n in range(1, N - 1):
        up = [sum(1 << i for i in q) for q in itertools.combinations(range(N), n)]
        dn = [sum(1 << i for i in q) for q in itertools.combinations(range(N), n + 1)]
        probe = np.zeros((2 ** N,) * 2, dtype=np.int64)
        probe[np.ix_(up, dn)] = 1

        def exchange(i, j):
            return [x ^ ((1 << i) | (1 << j)) if (x >> i) & 1 != (x >> j) & 1 else x for x in range(2 ** N)]
        still = all((M[np.ix_(p, p)] == M).all() for M in (probe, light(N, 1)) for i, j in itertools.combinations(range(N), 2) for p in [exchange(i, j)])
        uneven = any((light(N, 2)[np.ix_(p, p)] != light(N, 2)).any() for p in [exchange(0, N - 1)])
        hop = np.zeros((2 ** N,) * 2, dtype=np.int64)
        for x in range(2 ** N):
            if (x & 3) in (1, 2):
                hop[x ^ 3, x] = 1                                                             # an XY bond on the first two sites
        moves = (hop @ probe != probe @ hop).any()
        check(f"N = {N}, n = {n}: the probe |D_n><D_n+1| and equal light on every site are unchanged by every exchange of two sites; an XY bond "
              "changes the probe, and light twice as strong on the last site is changed by an exchange", bool(still and moves and uneven))



def generator(N):
    """L(Q) of the block (1, 2) as a function of Q"""
    C, hd, _, _ = block(N)
    return lambda Q: np.diag(-2.0 * hd) - 1j * Q * C


def real_levels(N):
    """the number of real levels as a function of Q, without those that stay at -6.  In the gauge i^(sum of the occupied sites) L is a
    real matrix, and there the eigensolver returns a real level with imaginary part 0"""
    C, hd, _, _ = block(N)
    parity = np.array([(a + sum(b)) % 2 for a in range(N) for b in itertools.combinations(range(N), 2)])
    turned = C * (parity[None, :] - parity[:, None])
    assert (abs(turned) == abs(C)).all(), "a hop that keeps the parity of the occupied sites"

    def count(Q):
        w = np.linalg.eigvals(np.diag(-2.0 * hd) + Q * turned)
        return int(((w.imag == 0) & (abs(w + 6) > 1e-6)).sum())
    return count


def petermann(L):
    """K of every level: the squared product of the lengths of its right and left vector, their overlap set to 1"""
    w, R = np.linalg.eig(L)
    return w, R, (np.linalg.norm(R, axis=0) * np.linalg.norm(np.linalg.inv(R), axis=1)) ** 2


def follow(L, Q, pair):
    """the two levels at Q that continue a pair of neighbouring Q"""
    w = np.linalg.eigvals(L(Q))
    a, b = [np.argsort(abs(w - p))[:4] for p in pair]
    i, j = min(((i, j) for i in a for j in b if i != j), key=lambda ij: abs(w[ij[0]] - pair[0]) + abs(w[ij[1]] - pair[1]))
    return np.array([w[i], w[j]])


def settle(L, q, pair):
    """from two levels near the place where they meet to the place itself: the zero of their squared distance, which is analytic in Q"""
    q2, step = q + 1e-4, 1.0
    pair2 = follow(L, q2, pair)
    while abs(step) > 1e-12:
        g, g2 = (pair[0] - pair[1]) ** 2, (pair2[0] - pair2[1]) ** 2
        if g == g2:
            break
        step = -g2 * (q2 - q) / (g2 - g)
        step *= min(1, 0.02 / max(abs(step), 1e-300))
        q, pair, q2 = q2, pair2, q2 + step
        pair2 = follow(L, q2, pair2)
    return q2, pair2


def meeting_point(L, Q):
    """from a spike at Q to the place where the level that carries it meets the level whose right vector is most nearly its own"""
    w, R, K = petermann(L(Q))
    k = K.argmax()
    near = abs(R[:, k].conj() @ R)
    near[k] = 0
    q, pair = settle(L, complex(Q), np.array([w[k], w[near.argmax()]]))
    return q, pair.mean()


def two_nearest(L, Q, level):
    w = np.linalg.eigvals(L(Q))
    return w[np.argsort(abs(w - level))[:2]]


def parts_as_a_root(L, Q, level):
    """squared distance of the two levels over the distance from Q, at 1e-6, 1e-5 and 1e-4: constant where the pair parts as a square
    root, tenfold from step to step where two independent levels cross.  And: does a small loop around Q exchange the two?"""
    ratio = [abs(np.subtract(*two_nearest(L, Q + h, level))) ** 2 / h for h in (1e-6, 1e-5, 1e-4)]
    start = now = two_nearest(L, Q + 1e-4, level)
    for turn in np.exp(2j * np.pi * np.arange(1, 65) / 64):
        new = two_nearest(L, Q + 1e-4 * turn, level)
        now = new if abs(new - now).sum() < abs(new[::-1] - now).sum() else new[::-1]
    return max(ratio) / min(ratio) < 1.01, abs(now - start[::-1]).sum() < abs(now - start).sum(), ratio[1]


print("\n7. the Petermann factor on 121 points over Q = 0.5 to 4")
GRID = np.linspace(0.5, 4, 121)
CENSUS = {5: (0.620878, 0.643037, 1.077615), 7: (0.538696, 0.600379, 0.723553, 0.924107, 1.514833, 1.590852)}                  # F89's q* = Q*/2
OFF = {6: (0.9375,), 8: (2.0458, 1.9875)}
LINK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "compute", "RCPsiSquared.Core", "F86", "LocalGlobalEpLink.cs")
TABLE = {int(row[0]): [float(x) for x in row[1:]] for row in re.findall(
    r"PetermannSpikeWitness\(N: (\d+), BlockDim: (\d+),\s*MaxKGlobal:\s*([\d.]+), ArgMaxQ:\s*([\d.]+),\s*MaxKBelowQ2:\s*([\d.]+), MaxKFromQ2:\s*([\d.]+)\)",
    open(LINK, encoding="utf-8").read())}
check(f"LocalGlobalEpLink.cs holds a row for N = {sorted(TABLE)}", sorted(TABLE) == [5, 6, 7, 8])
for N in (5, 6, 7, 8):
    L, count = generator(N), real_levels(N)
    K = np.array([petermann(L(Q))[2].max() for Q in GRID])
    row = (len(L(1.0)), K.max(), GRID[K.argmax()], K[GRID < 2].max(), K[GRID >= 2].max())
    check(f"N = {N}: dimension {row[0]}, largest K {row[1]:.1f} at Q = {row[2]:.4f}; below Q = 2 it reaches {row[3]:.1f}, from there on {row[4]:.1f}: that file's row",
          all(abs(a - b) < half for a, b, half in zip(row, TABLE[N], (0.5, 0.051, 0.00051, 0.051, 0.051))))
    tall = sorted((k for k in range(1, 120) if K[k - 1] < K[k] >= K[k + 1]), key=lambda k: -K[k])
    n = [count(Q) for Q in GRID]
    meet = []
    for lo, hi, a, b in zip(GRID, GRID[1:], n, n[1:]):
        if a != b:
            while hi - lo > 1e-10:
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if count(mid) == a else (lo, mid)
            meet.append(lo)
    if N % 2:
        check(f"N = {N}: two real levels meet at Q* = " + ", ".join(f"{q:.6f}" for q in meet) + ", twice F89's q*",
              len(meet) == len(CENSUS[N]) and np.abs(np.array(meet) / 2 - CENSUS[N]).max() < 2e-6)
        beside = sorted((int(abs(GRID - q).argmin()), q) for q in meet)
        check(f"N = {N}: the {len(meet)} tallest maxima of K are the grid points next to them: "
              + ", ".join(f"{K[k]:.1f} at {GRID[k]:.4f}, {abs(GRID[k] - q):.4f} away" for k, q in sorted(beside, key=lambda kq: -K[kq[0]])),
              sorted(tall[:len(meet)]) == [k for k, _ in beside])
    else:
        check(f"N = {N}: the number of real levels is the same at every grid point ({n[0]} apart from those at -6)", len(set(n)) == 1)
        for k, Q in zip(tall, OFF[N]):
            q, level = meeting_point(L, GRID[k])
            root, exchanged, _ = parts_as_a_root(L, q, level)
            check(f"N = {N}: the maximum {K[k]:.1f} at {GRID[k]:.4f} stands {abs(GRID[k] - q):.4f} from Q* = {q:.6f}, level {level:.4f}, where two levels part as "
                  "a square root and a loop exchanges them", root and exchanged and abs(GRID[k] - Q) < 1e-4 and 1e-4 < abs(q.imag) and abs(GRID[k] - q) < 0.0146)
for N, q in ((5, 1.077615), (9, 0.849011)):
    L, count = generator(N), real_levels(N)
    lo, hi = 2 * q - 1e-5, 2 * q + 1e-5
    a = count(lo)
    real = a != count(hi)
    while real and hi - lo > 1e-12:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if count(mid) == a else (lo, mid)
    w, R, K = petermann(L(lo))
    level = w[K.argmax()]
    root, exchanged, c = parts_as_a_root(L, lo, level)
    products = [petermann(L(lo + h))[2].max() * h for h in (1e-3, 1e-4)]
    pair = two_nearest(L, lo + 1e-4, level)
    for h in np.geomspace(1e-4, 0.0146, 12)[1:]:
        pair = follow(L, lo + h, pair)
    w = np.linalg.eigvals(L(lo + 0.0146))
    others = np.sort(abs(w - pair[0]))
    apart = abs(pair[0] - pair[1])
    check(f"N = {N}, Q* = {lo:.6f}, level {level.real:.4f}: the pair parts as a square root, a loop exchanges it, and K |Q - Q*| settles at {products[1]:.2f}",
          real and root and exchanged and abs(products[0] / products[1] - 1) < 0.05)
    check(f"N = {N}: half a grid step from there, at 0.0146, the pair is {apart:.3f} apart and another level is {others[1]:.3f} away from one of the two",
          others[1] < apart and abs(apart ** 2 / 0.0146 / c - 1) < 0.1)


def with_extra(N, zz=0.0, loss=0.0):
    """L(Q) of the block with hopping and a ZZ term in the ratio 1 : zz, as in the XXZ chain, and a loss at rate loss on the two end sites"""
    C, hd, _, _ = block(N)
    states = [(a, b) for a in range(N) for b in itertools.combinations(range(N), 2)]

    def aligned(s):
        return sum((-1) ** ((k in s) + (k + 1 in s)) for k in range(N - 1))
    energy = np.array([aligned((a,)) - aligned(b) for a, b in states]) / 2
    ends = np.array([sum((k == a) + (k in b) for k in (0, N - 1)) for a, b in states]) / 2
    return lambda Q: np.diag(-2.0 * hd - loss * ends - 1j * Q * zz * energy) - 1j * Q * C


print("\n8. what holds a meeting point on the real axis")
EXTRAS = {"nothing added": {}, "a ZZ term": {"zz": 0.1}, "a loss at the ends": {"loss": 0.1}}
for N in (4, 5, 6, 7, 8):
    states = [(a, b) for a in range(N) for b in itertools.combinations(range(N), 2)]
    sign, flip, Q = np.array([(-1) ** (a + sum(b)) for a, b in states]), block(N)[2], 1.3
    kept = [name for name, extra in EXTRAS.items() for M in [with_extra(N, **extra)(Q)] if (sign[:, None] * M.conj() * sign == M).all()]
    check(f"N = {N}: the sign with conjugation maps L to itself with {', '.join(kept)}; it {'keeps' if N % 2 else 'exchanges'} the two reflection halves",
          kept == ["nothing added", "a loss at the ends"] and (sign[flip] == (-1) ** (N - 1) * sign).all())
at = {s: k for k, s in enumerate((a, b) for a in range(4) for b in itertools.combinations(range(4), 2))}
turned, flip = [at[a, tuple(k for k in range(4) if k not in b)] for a, b in at], block(4)[2]
kept = [name for name, extra in EXTRAS.items() for M in [with_extra(4, **extra)(1.3)] if (M.conj()[np.ix_(turned, turned)] == -M - 8 * np.eye(24)).all()]
check(f"N = 4: |a><b| to |a><b with every spin turned|, with conjugation, maps L to -L - 8 with {', '.join(kept)}; it keeps the halves",
      kept == ["nothing added", "a ZZ term"] and [turned[k] for k in flip] == [flip[k] for k in turned])


def one_half(L, flip, parity):
    """the block on the vectors that the reflection keeps (1) or turns (-1)"""
    w, V = np.linalg.eigh((np.eye(len(flip)) + parity * np.eye(len(flip))[flip]) / 2)
    B = V[:, w > 0.5]
    return lambda Q: B.T @ L(Q) @ B


def carried_along(N, parity, start, level, extra):
    """where a meeting point goes while the extra term is switched on in four steps, and whether two levels still part there as a root"""
    def at_share(t):
        return one_half(with_extra(N, **{k: t * x for k, x in extra.items()}), block(N)[2], parity)
    q, pair = settle(at_share(0), complex(start), two_nearest(at_share(0), start, level))
    here = abs(q - start) < 2e-6
    for t in (0.25, 0.5, 0.75, 1.0):
        q, pair = settle(at_share(t), q, pair)
    return q, here and parts_as_a_root(at_share(1), q, pair.mean())[:2] == (True, True)


KNOWN = {4: ((-1, 0.920424, -4 + 1.6333j), (-1, 1.708876, -4 + 1.2394j), (-1, 1.714915, -4 + 1.5655j), (-1, 3.476362, -4 - 9.1358j)),
         5: ((1, 1.241756, -4.6189), (1, 2.155230, -3.7917), (-1, 1.286074, -3.8196), (-1, 5.609776, -4.4882)),
         7: ((1, 1.077392, -3.9816), (1, 1.848214, -4.6615), (1, 3.029666, -4.8846), (-1, 1.200758, -4.9228), (-1, 1.447106, -4.8609), (-1, 3.181704, -3.8998))}
for N, stays in ((4, "a ZZ term"), (5, "a loss at the ends"), (7, "a loss at the ends")):
    for name in ("a ZZ term", "a loss at the ends"):
        found = [carried_along(N, *point, {k: x / 10 for k, x in EXTRAS[name].items()}) for point in KNOWN[N]]
        off = [abs(q.imag) for q, _ in found]
        check(f"N = {N}, {name}, a hundredth: the points go to Q = " + ", ".join(f"{q:.6f}" for q, _ in found) + (": they stay" if name == stays else ": they leave"),
              all(root for _, root in found) and (max(off) < 1e-9 if name == stays else min(off) > 1e-5))
# a mirror holds one point; two of one half that meet on the axis can leave it together
steps = {}
for zz in (0, 0.04, 0.05):
    L, grid = one_half(with_extra(4, zz=zz), block(4)[2], -1), np.arange(1.6, 1.76, 0.0002)
    count = np.array([(abs(np.linalg.eigvals(L(Q)).real + 4) < 1e-7).sum() for Q in grid])
    steps[zz] = [(round(float(grid[k + 1]), 4), int(count[k + 1] - count[k])) for k in np.flatnonzero(np.diff(count))]
away = sorted((settle(L, 1.68 + side * 0.003j, two_nearest(L, 1.68 + side * 0.003j, -4 + 1.4j)) for side in (1, -1)), key=lambda t: -t[0].imag)
check(f"N = 4, one half, Q = 1.6 to 1.76: the number of levels on the line Re = -4 changes at {steps[0]} with nothing added, at {steps[0.04]} with a ZZ term of 0.04, "
      f"and nowhere at 0.05: the two points have become {away[0][0]:.6f} and {away[1][0]:.6f}",
      [[c for _, c in steps[zz]] for zz in (0, 0.04, 0.05)] == [[2, -2], [2, -2], []] and abs(away[0][0] - away[1][0].conjugate()) < 1e-9
      and away[0][0].imag > 5e-5 and all(parts_as_a_root(L, q, pair.mean())[1] for q, pair in away))

print("\n9. three sites, where the block does hold two such levels")
C, hd, flip, _ = block(3)
half = [a for a, b in enumerate(flip) if a < b]                                          # |a> - |its mirror image> for these spans what the reflection turns


def on_half(Q):
    M = np.diag(-2.0 * hd) - 1j * Q * C
    return M[np.ix_(half, half)] - M[np.ix_(half, [flip[a] for a in half])]


def determinant(M):
    """by the sum over permutations: exact for small whole entries"""
    return sum((-1) ** sum(p[i] > p[j] for i, j in itertools.combinations(range(len(M)), 2)) * np.prod([M[i, k] for i, k in enumerate(p)])
               for p in itertools.permutations(range(len(M))))


check(f"N = 3: on the {len(half)} vectors that the reflection turns det(x - L) = ((x + 2)^2 + 2 Q^2)((x + 2)(x + 6) + 2 Q^2), equal at 5 x 5 whole x and Q, "
      "as many as fix a polynomial of degree 4 in each",
      len(half) == 4 and all(determinant(x * np.eye(4) - on_half(Q)) == ((x + 2) ** 2 + 2 * Q * Q) * ((x + 2) * (x + 6) + 2 * Q * Q)
                             for x in range(-3, 2) for Q in range(5)))
s0, root = top_pair(C, hd, flip, 1)[0], parts_as_a_root(on_half, 2 ** 0.5, -4)
check(f"N = 3: the second factor's two levels meet at Q = sqrt 2 = {2 ** 0.5:.4f} and part there as a square root; sigma_0^2 = {s0 ** 2:.6f}, so 2/sigma_0 is {2 / s0:.4f}",
      root[:2] == (True, True) and abs(s0 ** 2 - 6) < 1e-12)
path = np.diag([1, 1], 1) + np.diag([1, 1], -1)
with_one = np.diag([-4.0 * (a != c) for a in range(3) for c in range(3)]) - 1.3j * (np.kron(path, np.eye(3)) - np.kron(np.eye(3), path))
at = {(a, *b): k for k, (a, b) in enumerate((a, b) for a in range(3) for b in itertools.combinations(range(3), 2))}
turned = [at[(a, *(k for k in range(3) if k != c))] for a in range(3) for c in range(3)]
check("N = 3: |a><b| to |a><b with every spin turned|, with conjugation, maps L on block (1, 2) to -L - 6 on block (1, 1); so the level -4 goes to -2",
      (generator(3)(1.3).conj()[np.ix_(turned, turned)] == -with_one - 6 * np.eye(9)).all())

print()
print("ALL CHECKS PASS" if not FAILS else f"{len(FAILS)} FAILED: " + "; ".join(FAILS))
sys.exit(1 if FAILS else 0)
