"""The centre line across the light: gates for experiments/spectral/THE_CENTRE_LINE_ACROSS_THE_LIGHT.md.

The centre line is Re(lambda) = -sigma, sigma = N*gamma, of L = -i[H, .] + gamma * sum_l (Z_l . Z_l - .) on the
open chain H = J * sum_b (X X + Y Y + Delta Z Z) (Pauli convention, J = 1). Every count is taken per joint-popcount
block (p, q): kets of popcount p, bras of popcount q.

Sections (the numbers of the page's tables, its staircase and its anatomy are computed here and compared with
literals):
  (A) exact line and point counts, N = 2, 3, 4: charpoly of the block over Z[i], p(iy) = A(y) + i B(y), the line
      count = real roots of gcd(A, B) with multiplicity (Sturm), the point count = order of the root 0. No
      eigensolver. Around gamma = 1 the block (2,2) is split into its halves even and odd under the flip of both
      sides, and the geometric multiplicity at the point is read from an exact rank. Control: the same door fed the
      anticommutator instead of the commutator must not give 152/14.
  (B) the exact staircase of the blocks (1,2) and (2,2) at N = 4, Delta = 1: exact counts on a rational log grid
      (20 per decade, 1e-3 to 1e3), every change bisected to a relative width 1e-5.
  (C) the grey room at the mid height k = N/2 (the largest ad_H-invariant subspace inside the Hamming plane k = N/2):
      exact over Q at N = 2, 4; over GF(p) at two primes at N = 6, an upper bound met over Q in (G).
  (D) the weak end: the zeros of Pi_Omega D Pi_Omega + sigma over every Bohr cluster Omega of every block (F122's
      compression) bound the line from above; they equal the eigenvalues within 0.3 of the smallest first-order
      distance at gamma = 1e-4. Which of them stay: every zero sits at the rounding floor 100 eps ||L|| at 1e-4 and
      none above it within the window at 1e-3 (seven cases); on the XY chain at N = 6 the line is read at the floor
      at 1e-3 and 1e-2 and the 220 above it must grow as gamma^3. The exact door checks the XY block (1,3) at N = 6.
      Control: a dissipator that ignores one site must break the agreement.
  (E) the strong end: the zeros of C = P ad Q- ad P - P ad Q+ ad P compressed onto each eigenspace of P ad P
      (Q+- = heights N/2 +- 2), against the eigensolver count at large gamma, with none above the floor near the
      line; the sign of C read on the block (1,1), which the fold does not map to itself. Control: dropping the Q-
      term must break the agreement.
  (F) the measured staircase at N = 6, Delta = 1 on a grid of 20 per decade over [1e-3, 1e3], with the separation
      of counted from uncounted at every point, the per-block counts under weak light and the point's blocks.
  (G) the departures under weak light read on the Bohr spectrum (Heisenberg chain, N = 4 and 6), and the 16 orbit
      sums at N = 6 that are the modes at the point and settle the room over Q.

Run: python simulations/centre_line_across_the_light.py   (about twelve minutes)
Writes simulations/results/centre_line_across_the_light.txt; its last line is the VERDICT line, and a file whose
last line is not one was cut off, not green.
"""
import os
import sys
from fractions import Fraction
from itertools import combinations

import numpy as np
from sympy import Poly, symbols, ZZ, Matrix, zeros, eye, sqrt, simplify
from sympy.polys.domains import ZZ_I, QQ_I
from sympy.polys.matrices import DomainMatrix

try:
    sys.stdout.reconfigure(encoding='utf-8')
except Exception:
    pass

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'centre_line_across_the_light.txt')
LINES = []
FAILS = []
y = symbols('y')


def say(s=''):
    print(s)
    LINES.append(s)


def check(name, ok, detail=''):
    say(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ''))
    if not ok:
        FAILS.append(name)


# ---------------------------------------------------------------- the chain, shared by every section

def configs(n, p):
    return [sum(1 << i for i in c) for c in combinations(range(n), p)]


def h_act(x, n, delta):
    """H|x> as {x': coefficient}, H = sum_b (XX + YY + delta ZZ) on the open chain, J = 1."""
    out = {}
    diag = 0
    for a in range(n - 1):
        b = a + 1
        za = 1 - 2 * ((x >> a) & 1)
        zb = 1 - 2 * ((x >> b) & 1)
        diag += delta * za * zb
        if za != zb:
            x2 = x ^ ((1 << a) | (1 << b))
            out[x2] = out.get(x2, 0) + 2
    out[x] = out.get(x, 0) + diag
    return out


def h_sector(n, p, delta):
    ks = configs(n, p)
    ix = {x: i for i, x in enumerate(ks)}
    H = np.zeros((len(ks), len(ks)))
    for x in ks:
        for x2, h in h_act(x, n, delta).items():
            H[ix[x2], ix[x]] += h
    return H, ks


def hamming(kp, kq):
    return np.array([[bin(a ^ b).count('1') for b in kq] for a in kp])


# ---------------------------------------------------------------- (A) exact counts

def exact_block(n, p, q, g, delta, anticommutator=False):
    """s * (L + sigma) on block (p, q) over Z[i], gamma = g = r/s, delta an integer."""
    r, s = g.numerator, g.denominator
    kets, bras = configs(n, p), configs(n, q)
    idx = {(a, b): i for i, (a, b) in enumerate((a, b) for a in kets for b in bras)}
    d = len(idx)
    M = [[ZZ_I(0) for _ in range(d)] for _ in range(d)]
    sign = -1 if anticommutator else 1
    for (a, b), col in idx.items():
        k = bin(a ^ b).count('1')
        M[col][col] += ZZ_I(r * (n - 2 * k))
        for a2, h in h_act(a, n, delta).items():
            M[idx[(a2, b)]][col] += ZZ_I(0, -s * h)
        for b2, h in h_act(b, n, delta).items():
            M[idx[(a, b2)]][col] += ZZ_I(0, sign * s * h)
    return M, d


def exact_count(M, d):
    coeffs = DomainMatrix(M, (d, d), ZZ_I).charpoly()
    deg = len(coeffs) - 1
    point = 0
    for c in reversed(coeffs):
        if c == ZZ_I(0):
            point += 1
        else:
            break
    A = [0] * (deg + 1)
    B = [0] * (deg + 1)
    for j, c in enumerate(coeffs):
        k = deg - j
        re, im = int(c.x), int(c.y)
        i0, i1 = [(1, 0), (0, 1), (-1, 0), (0, -1)][k % 4]
        A[deg - k] += re * i0 - im * i1
        B[deg - k] += re * i1 + im * i0
    PA, PB = Poly(A, y, domain=ZZ), Poly(B, y, domain=ZZ)
    G = PA if PB.is_zero else (PB if PA.is_zero else PA.gcd(PB))
    line = 0
    if G.degree() > 0:
        for f, m in G.sqf_list()[1]:
            line += m * int(f.count_roots())
    return line, point


def exact_totals(n, g, delta, anticommutator=False):
    tl = tp = 0
    per = {}
    for p in range(n + 1):
        for q in range(n + 1):
            l, pt = exact_count(*exact_block(n, p, q, g, delta, anticommutator))
            per[(p, q)] = (l, pt)
            tl += l
            tp += pt
    return tl, tp, per


def x_split_counts(n, p, q, g, delta):
    """Exact (line, point) counts on the halves even and odd under the flip |x><y| -> |x-bar><y-bar|."""
    M, d = exact_block(n, p, q, g, delta)
    kets, bras = configs(n, p), configs(n, q)
    cells = [(a, b) for a in kets for b in bras]
    idx = {c: i for i, c in enumerate(cells)}
    full = (1 << n) - 1
    reps, seen = [], set()
    for c in cells:
        if c in seen:
            continue
        f = (c[0] ^ full, c[1] ^ full)
        seen.update((c, f))
        reps.append((idx[c], idx[f]))
    out = {}
    for sgn in (1, -1):
        R = len(reps)
        Ms = [[M[i][j] + M[i][fj] if sgn == 1 else M[i][j] - M[i][fj] for (j, fj) in reps] for (i, fi) in reps]
        out[sgn] = exact_count(Ms, R)
    return out


def section_A():
    say('(A) exact centre-line counts (Z[i] charpoly, Sturm; no eigensolver)')
    t = exact_totals(2, Fraction(1, 10), 1)
    check('N=2 Heisenberg gamma=1/10: line 10, point 4', t[:2] == (10, 4), f'{t[:2]}')
    t = exact_totals(2, Fraction(1, 10), 0)
    check('N=2 XY gamma=1/10: line 10, point 0', t[:2] == (10, 0), f'{t[:2]}')
    t = exact_totals(3, Fraction(1, 20), 1)
    check('N=3 Heisenberg gamma=1/20: line 0, point 0', t[:2] == (0, 0), f'{t[:2]}')
    t = exact_totals(4, Fraction(1, 10), 0)
    check('N=4 XY gamma=1/10 (MAJORANA_AXIS_MODES: J/2 per term, gamma=0.05): line 94, point 18', t[:2] == (94, 18),
          f'{t[:2]}')
    tl, tp, per = exact_totals(4, Fraction(1, 20), 1)
    check('N=4 Heisenberg gamma=1/20: line 152, point 14', (tl, tp) == (152, 14), f'{(tl, tp)}')
    want = {(0, 2): (6, 1), (2, 0): (6, 1), (2, 4): (6, 1), (4, 2): (6, 1),
            (1, 1): (2, 2), (1, 3): (2, 2), (3, 1): (2, 2), (3, 3): (2, 2),
            (1, 2): (22, 0), (2, 1): (22, 0), (2, 3): (22, 0), (3, 2): (22, 0), (2, 2): (32, 2)}
    got = {k: v for k, v in per.items() if v != (0, 0)}
    per3 = exact_totals(4, Fraction(1, 1000), 1)[2]
    got3 = {k: v for k, v in per3.items() if v != (0, 0)}
    check('N=4 gamma=1/20 and 1/1000 per block: pinned 6/1 x4, corner 2/2 x4, (1,2)-type 22/0 x4, (2,2) 32/2, others 0',
          got == want and got3 == want, f'{sorted(got.items())}')
    for g, want_t in [(Fraction(1, 1000), (152, 14)), (Fraction(1, 10), (132, 14)), (Fraction(2, 5), (124, 14)),
                      (Fraction(9, 10), (96, 14)), (Fraction(1), (90, 20)), (Fraction(11, 10), (86, 14)),
                      (Fraction(5), (46, 14)), (Fraction(50), (50, 14))]:
        t = exact_totals(4, g, 1)
        check(f'N=4 Heisenberg gamma={g}: line/point {want_t}', t[:2] == want_t, f'{t[:2]}')
    for g, want_t in [(Fraction(3, 4), (116, 8)), (Fraction(4, 5), (116, 10)), (Fraction(17, 20), (98, 8))]:
        t = exact_totals(4, g, 2)
        check(f'N=4 Delta=2 gamma={g}: line/point {want_t} (centre rung 2*Delta/(1+Delta^2) = 4/5)',
              t[:2] == want_t, f'{t[:2]}')
    for g, want_h in [(Fraction(9, 10), {1: (14, 2), -1: (10, 0)}), (Fraction(1), {1: (14, 4), -1: (12, 4)}),
                      (Fraction(11, 10), {1: (12, 2), -1: (10, 0)})]:
        h = x_split_counts(4, 2, 2, g, 1)
        check(f'N=4 (2,2) at gamma={g}, exact per X-parity half (line, point): even {want_h[1]}, odd {want_h[-1]}',
              h == want_h, f'{h}')
    M, d = exact_block(4, 2, 2, Fraction(1), 1)
    nullity = d - DomainMatrix(M, (d, d), ZZ_I).convert_to(QQ_I).rank()
    check('N=4 (2,2) at gamma=1: the 8 at the point have a geometric multiplicity of 4 (an exceptional point)',
          nullity == 4, f'{nullity}')
    t = exact_totals(4, Fraction(1, 20), 1, anticommutator=True)
    check('control: the anticommutator through the same builder does not give 152/14', t[:2] != (152, 14), f'{t[:2]}')


# ---------------------------------------------------------------- (B) exact staircase

def staircase(n, p, q, delta):
    cache = {}

    def cnt(g):
        if g not in cache:
            cache[g] = exact_count(*exact_block(n, p, q, g, delta))[0]
        return cache[g]
    grid = [Fraction(10 ** (-3 + i / 20)).limit_denominator(10 ** 6) for i in range(121)]
    vals = [cnt(g) for g in grid]
    events = []
    for a, b, va, vb in zip(grid, grid[1:], vals, vals[1:]):
        if va == vb:
            continue
        lo, hi = a, b
        while (hi - lo) / lo > Fraction(1, 10 ** 5):
            m = Fraction((lo + hi) / 2).limit_denominator(10 ** 9)
            if m <= lo or m >= hi:
                break
            if cnt(m) == va:
                lo = m
            else:
                hi = m
        events.append((float(lo), float(hi), va, cnt(hi)))
    return vals[0], vals[-1], events


def section_B():
    say('(B) exact staircase at N=4, Delta=1 (grid 20/decade on [1e-3, 1e3], bisection to 1e-5)')
    s, e, ev = staircase(4, 1, 2, 1)
    say(f'  (1,2): start {s}, end {e}, ' + '; '.join(f'[{l:.6g}, {h:.6g}] {a}->{b}' for l, h, a, b in ev))
    check('(1,2): 22 -> 0 in eleven steps of 2, monotone, the events chaining', s == 22 and e == 0 and len(ev) == 11
          and all(a - b == 2 for _, _, a, b in ev) and all(ev[i][2] == ev[i - 1][3] for i in range(1, len(ev))),
          f'{len(ev)} events')
    check('(1,2): first step in [0.06976, 0.06977], last in [2.2368, 2.2369]',
          0.06976 < ev[0][0] < ev[0][1] < 0.06977 and 2.2368 < ev[-1][0] < ev[-1][1] < 2.2369,
          f'{ev[0][:2]}, {ev[-1][:2]}')
    s, e, ev = staircase(4, 2, 2, 1)
    say(f'  (2,2): start {s}, end {e}, ' + '; '.join(f'[{l:.6g}, {h:.6g}] {a}->{b}' for l, h, a, b in ev))
    seq = [s] + [b for _, _, _, b in ev]
    check('(2,2): 32 -> 28 -> 24 -> 26 -> 22 -> 18 -> 14 -> 18', seq == [32, 28, 24, 26, 22, 18, 14, 18], f'{seq}')
    check("(2,2): the first step brackets THE_PAIRING_CONDITION's gamma* = 0.06358514",
          ev[0][0] <= 0.06358514 <= ev[0][1], f'{ev[0][:2]}')
    check('(2,2): the bump 24 -> 26 -> 22 sits at gamma = 1 exactly (exact count at 1 is 26)',
          ev[2][1] == 1.0 and ev[3][0] == 1.0 and exact_count(*exact_block(4, 2, 2, Fraction(1), 1))[0] == 26,
          f'{ev[2][:2]}, {ev[3][:2]}')
    check('(2,2): the return 14 -> 18 lies in [6.854, 6.855]', 6.854 < ev[-1][0] < ev[-1][1] < 6.855, f'{ev[-1][:2]}')
    cont = all(ev[i][2] == ev[i - 1][3] for i in range(1, len(ev))) and ev[0][2] == s and ev[-1][3] == e
    check('(2,2): the events chain (each step starts where the last ended)', cont, '')
    mids = [round((ev[i][0] + ev[i][1]) / 2, d) for i, d in zip((0, 1, 4, 5, 6), (6, 5, 5, 5, 4))]
    check('(2,2): the steps away from gamma = 1 sit at 0.063585, 0.55628, 1.21226, 1.36387, 6.8549 (bracket midpoints)',
          mids == [0.063585, 0.55628, 1.21226, 1.36387, 6.8549], f'{mids}')
    grid = [Fraction(10 ** (-3 + i / 20)).limit_denominator(10 ** 6) for i in range(121)]
    corner = [exact_count(*exact_block(4, 1, 1, g, 1)) for g in grid]
    check('corner (1,1): 2 on the line and 2 at the point at every grid point (F140), the totals of the staircase',
          all(c == (2, 2) for c in corner), f'{sorted(set(corner))}')


# ---------------------------------------------------------------- (C) grey room at the mid height

def ad_exact(n, p, q, delta):
    kp, kq = configs(n, p), configs(n, q)
    cells = [(a, b) for a in kp for b in kq]
    idx = {c: i for i, c in enumerate(cells)}
    A = zeros(len(cells), len(cells))
    for (a, b), col in idx.items():
        for a2, h in h_act(a, n, delta).items():
            A[idx[(a2, b)], col] += h
        for b2, h in h_act(b, n, delta).items():
            A[idx[(a, b2)], col] -= h
    return A, cells


def room_exact(n, p, q, delta):
    A, cells = ad_exact(n, p, q, delta)
    d = len(cells)
    off = [i for i, (a, b) in enumerate(cells) if 2 * bin(a ^ b).count('1') != n]
    if len(off) == d:
        return 0, None
    if not off:
        R = eye(d)
    else:
        C = zeros(len(off), d)
        for r, i in enumerate(off):
            C[r, i] = 1
        rows, cur, rank = C, C, C.rank()
        while True:
            cur = cur * A
            rows = rows.col_join(cur)
            r2 = rows.rank()
            if r2 == rank:
                break
            rank = r2
        ns = rows.nullspace()
        if not ns:
            return 0, None
        R = Matrix.hstack(*ns)
    B = (R.T * R).inv() * R.T * A * R
    return R.shape[1], {simplify(e): m for e, m in B.eigenvals().items()}


PRIMES = (1000000007, 998244353)


def room_modp(n, p, q, delta, P):
    kp, kq = configs(n, p), configs(n, q)
    cells = [(a, b) for a in kp for b in kq]
    idx = {c: i for i, c in enumerate(cells)}
    d = len(cells)
    A = np.zeros((d, d), dtype=np.int64)
    for (a, b), col in idx.items():
        for a2, h in h_act(a, n, delta).items():
            A[idx[(a2, b)], col] += h
        for b2, h in h_act(b, n, delta).items():
            A[idx[(a, b2)], col] -= h
    A %= P
    off = [i for i, (a, b) in enumerate(cells) if 2 * bin(a ^ b).count('1') != n]
    piv = {}

    def add(v):
        v = v % P
        for c, r in piv.items():
            if v[c]:
                v = (v - v[c] * r) % P
        nz = np.flatnonzero(v)
        if nz.size == 0:
            return None
        c = nz[0]
        v = (v * pow(int(v[c]), P - 2, P)) % P
        for c2 in list(piv):
            if piv[c2][c]:
                piv[c2] = (piv[c2] - piv[c2][c] * v) % P
        piv[c] = v
        return v
    frontier = []
    for i in off:
        e = np.zeros(d, dtype=np.int64)
        e[i] = 1
        if add(e) is not None:
            frontier.append(e)
    while frontier:
        nxt = []
        for v in frontier:
            w = (v @ A) % P
            if add(w.copy()) is not None:
                nxt.append(w)
        frontier = nxt
    return d - len(piv)


def section_C():
    say('(C) the grey room at the mid height k = N/2')
    tot = sum(room_exact(2, p, q, 1)[0] for p in range(3) for q in range(3))
    check('N=2 Heisenberg: room 8 over Q (the closed weight-1 sector of STANDING_WAVE_THEORY)', tot == 8, f'{tot}')
    tot = sum(room_exact(2, p, q, 0)[0] for p in range(3) for q in range(3))
    check('N=2 XY: room 8 over Q', tot == 8, f'{tot}')
    rooms = {(p, q): room_exact(4, p, q, 1) for p in range(5) for q in range(5)}
    dims = {k: v[0] for k, v in rooms.items() if v[0]}
    want = {(0, 2): 6, (2, 0): 6, (2, 4): 6, (4, 2): 6, (1, 1): 2, (1, 3): 2, (3, 1): 2, (3, 3): 2, (2, 2): 5}
    check('N=4 Heisenberg over Q: room 37 = 4x6 pinned + 4x2 corner + 5 in (2,2)', dims == want, f'{sorted(dims.items())}')
    spec22 = rooms[(2, 2)][1]
    check('N=4 Heisenberg (2,2) room: ad_H spectrum {0: 1, 2*sqrt(2): 2, -2*sqrt(2): 2}',
          spec22 == {0: 1, 2 * sqrt(2): 2, -2 * sqrt(2): 2}, f'{spec22}')
    corner = rooms[(1, 1)][1]
    check('N=4 Heisenberg corner room (1,1): ad_H spectrum {0: 2}', corner == {0: 2}, f'{corner}')
    xy = {(p, q): room_exact(4, p, q, 0)[0] for p in range(5) for q in range(5)}
    check('N=4 XY over Q: room 56, (1,1) = C(4,2) = 6, (2,2) = 6 + 2',
          sum(xy.values()) == 56 and xy[(1, 1)] == 6 and xy[(2, 2)] == 8, f'{sum(xy.values())}, {xy[(1, 1)]}, {xy[(2, 2)]}')
    per6 = {}
    for p in range(7):
        for q in range(7):
            if (p + q) % 2 == 1:
                ds = [room_modp(6, p, q, 1, P) for P in PRIMES]
                if ds[0] or ds[1]:
                    per6[(p, q)] = ds
    tot6 = [sum(v[i] for v in per6.values()) for i in (0, 1)]
    check('N=6 Heisenberg over GF(p), two primes: room 92 at both (an upper bound over Q)', tot6 == [92, 92], f'{tot6}')
    pinned = [per6.get(k, [0])[0] for k in [(0, 3), (3, 0), (3, 6), (6, 3)]]
    check('N=6: the pinned blocks hold 20 each (whole block on the plane: the lower bound 80 over Q)',
          pinned == [20, 20, 20, 20], f'{pinned}')
    others = sorted((k, v[0]) for k, v in per6.items() if k not in [(0, 3), (3, 0), (3, 6), (6, 3)])
    check('N=6: one each in the four (2,3)-type and the eight (1,2)-type blocks',
          len(others) == 12 and all(v == 1 for _, v in others), f'{others}')


# ---------------------------------------------------------------- (D) weak end and (E) strong end

def float_blocks(n, delta):
    sec = {p: h_sector(n, p, delta) for p in range(n + 1)}
    out = {}
    for p in range(n + 1):
        for q in range(n + 1):
            Hp, kp = sec[p]
            Hq, kq = sec[q]
            ad = np.kron(Hp, np.eye(len(kq))) - np.kron(np.eye(len(kp)), Hq.T)
            out[(p, q)] = (Hp, Hq, ad, hamming(kp, kq).ravel())
    return out


def measure(blocks, n, g):
    per = {}
    worst_in, best_out, normL = 0.0, np.inf, 0.0
    for k, (_, _, ad, ham) in blocks.items():
        L = -1j * ad + np.diag(-2 * g * ham + n * g)
        normL = max(normL, np.linalg.norm(L, 2))
        ev = np.linalg.eigvals(L)
        re = np.abs(ev.real)
        on = re < 1e-9
        if on.any():
            worst_in = max(worst_in, re[on].max())
        if (~on).any():
            best_out = min(best_out, re[~on].min())
        per[k] = int(on.sum())
    return per, worst_in, best_out, normL


def weak_prediction(blocks, n, ham_override=None):
    per, minnz = {}, np.inf
    for k, (Hp, Hq, _, ham) in blocks.items():
        if ham_override is not None:
            ham = ham_override(k, ham)
        Ep, Up = np.linalg.eigh(Hp)
        Eq, Uq = np.linalg.eigh(Hq)
        w = (Eq[None, :] - Ep[:, None]).ravel()
        o = np.argsort(w, kind='stable')
        cuts = np.flatnonzero(np.diff(w[o]) > 1e-8) + 1
        z = 0
        for grp in np.split(o, cuts):
            W = np.column_stack([np.kron(Up[:, i // len(Eq)], Uq[:, i % len(Eq)]) for i in grp])
            e = np.linalg.eigvalsh(W.T @ (-2.0 * ham[:, None] * W) + n * np.eye(len(grp)))
            z += int((np.abs(e) < 1e-9).sum())
            nz = np.abs(e)[np.abs(e) >= 1e-9]
            if nz.size:
                minnz = min(minnz, nz.min())
        per[k] = z
    return per, minnz


def strong_prediction(blocks, n, drop_minus=False):
    per, minnz = {}, np.inf
    for k, (_, _, ad, ham) in blocks.items():
        P = np.flatnonzero(2 * ham == n)
        if not P.size:
            per[k] = 0
            continue
        Qp = np.flatnonzero(2 * ham == n + 4)
        Qm = np.flatnonzero(2 * ham == n - 4)
        C = -ad[np.ix_(P, Qp)] @ ad[np.ix_(Qp, P)]
        if not drop_minus:
            C = C + ad[np.ix_(P, Qm)] @ ad[np.ix_(Qm, P)]
        w, U = np.linalg.eigh(ad[np.ix_(P, P)])
        o = np.argsort(w, kind='stable')
        cuts = np.flatnonzero(np.diff(w[o]) > 1e-8) + 1
        z = 0
        for grp in np.split(o, cuts):
            e = np.linalg.eigvalsh(U[:, grp].T @ C @ U[:, grp])
            z += int((np.abs(e) < 1e-9).sum())
            nz = np.abs(e)[np.abs(e) >= 1e-9]
            if nz.size:
                minnz = min(minnz, nz.min())
        per[k] = z
    return per, minnz


EPS = np.finfo(float).eps


def near_line(blocks, n, g, window):
    """Per block: eigenvalues within `window` of the line, and those of them at the rounding floor
    100 eps ||L||; plus the |Re mu| of the ones within the window above the floor."""
    within, floor_ct, above = {}, {}, []
    nl = 0.0
    evs = {}
    for k, (_, _, ad, ham) in blocks.items():
        L = -1j * ad + np.diag(-2 * g * ham + n * g)
        nl = max(nl, np.linalg.norm(L, 2))
        evs[k] = np.linalg.eigvals(L)
    floor = 100 * EPS * nl
    for k, ev in evs.items():
        re = np.abs(ev.real)
        w = re < window
        f = re <= floor
        within[k] = int(w.sum())
        floor_ct[k] = int(f.sum())
        above += list(re[w & ~f])
    return within, floor_ct, np.array(above), floor


def section_D():
    say("(D) the weak end: F122's compression bounds the line; which of its zeros stay")
    zeros_want = {(4, 0): 94, (4, 0.5): 158, (4, 1): 152, (4, 2): 158,
                  (6, 0): 948, (6, 0.5): 1966, (6, 1): 2100, (6, 2): 2140}
    line_want = dict(zeros_want)
    line_want[(6, 0)] = 728
    for (n, delta), zw in zeros_want.items():
        blocks = float_blocks(n, delta)
        pred, minnz = weak_prediction(blocks, n)

        def win(g):
            return 0.3 * minnz * g   # a fixed fraction of the smallest first-order distance
        within, floor4, _, _ = near_line(blocks, n, 1e-4, win(1e-4))
        check(f'N={n} Delta={delta}: {zw} zeros of P D P + sigma = eigenvalues within 0.3 of the smallest first-order '
              f'distance at gamma=1e-4, every block', sum(pred.values()) == zw and within == pred,
              f'{sum(pred.values())}/{sum(within.values())}')
        lw = line_want[(n, delta)]
        nh = zw - lw
        if nh == 0:
            _, floor3, above3, _ = near_line(blocks, n, 1e-3, win(1e-3))
            still = (n, delta) != (6, 2)
            check(f'N={n} Delta={delta}: line under weak light {lw}: every zero at the rounding floor at gamma=1e-4, '
                  f'block by block, at 1e-3 none above the floor within that window'
                  + (', and every zero still at the floor at 1e-3' if still else ''),
                  floor4 == pred and len(above3) == 0 and (floor3 == pred) == still,
                  f'at the floor {sum(floor4.values())}, at 1e-3 {sum(floor3.values())}; above it at 1e-3: {len(above3)}')
        else:
            rows = []
            for g in (1e-3, 1e-2):
                _, fl, above, _ = near_line(blocks, n, g, win(g))
                rows.append((sum(fl.values()), above, win(g)))
            rmax = rows[1][1].max() / rows[0][1].max()
            rmin = rows[1][1].min() / rows[0][1].min()
            ok = (all(r[0] == lw for r in rows) and all(len(r[1]) == nh for r in rows)
                  and 800 < rmax < 1250 and 800 < rmin < 1250 and all(r[1].max() < 0.01 * r[2] for r in rows))
            check(f'N={n} Delta={delta}: line under weak light {lw}: at the floor at gamma=1e-3 and 1e-2, and {nh} zeros '
                  f'above it, far inside the window, growing as gamma^3', ok,
                  f'at the floor {rows[0][0]}, {rows[1][0]}; above {len(rows[0][1])}, {len(rows[1][1])}; '
                  f'growth {rmax:.0f}x, {rmin:.0f}x per decade')
    b = float_blocks(6, 2)
    f2 = sum(near_line(b, 6, 2e-4, 1.0)[1].values())
    f5 = sum(near_line(b, 6, 5e-4, 1.0)[1].values())
    check('N=6 Delta=2: the staircase starts early, 2140 at the floor at gamma=2e-4, 2130 at 5e-4', (f2, f5) == (2140, 2130),
          f'{f2}, {f5}')
    bx = float_blocks(6, 0)
    _, flx, _, flr = near_line(bx, 6, 1e-3, 1.0)
    t22 = [flx[k] for k in [(2, 2), (2, 4), (4, 2), (4, 4)]]
    ims = []
    for k in [(1, 3), (2, 2)]:
        L = -1j * bx[k][2] + np.diag(-2e-3 * bx[k][3] + 6e-3)
        ev = np.linalg.eigvals(L)
        ims.append(np.sort(ev[np.abs(ev.real) <= flr].imag))
    same = len(ims[0]) == len(ims[1]) and np.abs(ims[0] - ims[1]).max() < 1e-12
    predx, _ = weak_prediction(bx, 6)
    dep = {k: predx[k] - flx[k] for k in bx if predx[k] != flx[k]}
    dsf = sum(v for k, v in dep.items() if 3 in k)
    d22 = [dep.get(k, 0) for k in [(2, 2), (2, 4), (4, 2), (4, 4)]]
    check('XY N=6: of the 220 departures 172 sit in self-folded blocks and 48 in the four of the type (2,2), 12 each',
          dsf == 172 and d22 == [12, 12, 12, 12] and sum(dep.values()) == 220, f'{dsf}, {d22}, {sum(dep.values())}')
    check('XY N=6: each block of the type (2,2) holds 24 line modes, at the frequencies of the line modes of (1,3)',
          t22 == [24, 24, 24, 24] and same, f'{t22}, max frequency difference '
          f'{np.abs(ims[0] - ims[1]).max() if len(ims[0]) == len(ims[1]) else None}')
    f01 = sum(near_line(float_blocks(6, 0), 6, 0.1, 1.0)[1].values())
    check('XY N=6 at gamma=0.1 (MAJORANA_AXIS_MODES: J/2 per term, gamma=0.05): 728 at the floor', f01 == 728, f'{f01}')
    m, d = exact_block(6, 1, 3, Fraction(1, 1000), 0)
    ln, _ = exact_count(m, d)
    pz, _ = weak_prediction({(1, 3): float_blocks(6, 0)[(1, 3)]}, 6)
    check('XY N=6 block (1,3), exact at gamma=1/1000: line 24 of its 36 zeros', ln == 24 and pz[(1, 3)] == 36,
          f'exact {ln}, zeros {pz[(1, 3)]}')
    blocks = float_blocks(4, 1)
    wrong, _ = weak_prediction(blocks, 4, ham_override=lambda k, h: np.array(
        [bin((a ^ bb) & 0b0111).count('1') for a in configs(4, k[0]) for bb in configs(4, k[1])]))
    meas, _, _, _ = measure(blocks, 4, 1e-4)
    check('control: a dissipator blind to one site breaks the per-block agreement (N=4, Delta=1)', wrong != meas,
          f'{sum(wrong.values())} vs {sum(meas.values())}')
    Hp, Hq, ad, ham = float_blocks(4, 0)[(2, 2)]
    pulls, moved = [], []
    for g in (0.1, 0.01, 0.001):
        L = -1j * ad + np.diag(-2 * g * ham + 4 * g)
        ev = np.linalg.eigvals(L)
        fl = 100 * EPS * np.linalg.norm(L, 2)
        on = ev[np.abs(ev.real) <= fl]
        dd = np.abs(np.abs(on.imag) - 2 * np.sqrt(5))
        mv = on[(dd < 0.1) & (dd > 1e-9)]   # the cluster at 2*sqrt(5) also holds exact room modes, at distance 0
        moved.append(mv)
        pulls.append(np.abs(np.abs(mv.imag) - 2 * np.sqrt(5)).max())
    pair = all(len(mv) == 2 and abs(mv[0].imag + mv[1].imag) < 1e-9 for mv in moved)
    r1, r2 = pulls[0] / pulls[1], pulls[1] / pulls[2]
    check('XY N=4 (2,2): one conjugate pair of line modes in the cluster at 2*sqrt(5) is pulled, 0.0233 at gamma=0.1 and '
          '0.000229 at 0.01, a hundredfold per decade (second order)',
          pair and f'{pulls[0]:.3g}' == '0.0233' and f'{pulls[1]:.3g}' == '0.000229' and 90 < r1 < 110 and 90 < r2 < 110,
          f'{pulls[0]:.6f}, {pulls[1]:.7f}, {pulls[2]:.3e}; ratios {r1:.1f}, {r2:.1f}')


def section_E():
    say('(E) the strong end: zeros of the second-order term on the mid plane against the measured line')
    want = {(4, 0): (58, (50, 500)), (4, 0.5): (52, (50, 500)), (4, 1): (50, (50, 500)), (4, 2): (52, (50, 500)),
            (6, 0): (384, (50, 500)), (6, 0.5): (464, (500, 5000)), (6, 1): (472, (50, 500)), (6, 2): (480, (2000, 5000))}
    for (n, delta), (w, gs) in want.items():
        blocks = float_blocks(n, delta)
        pred, minnz = strong_prediction(blocks, n)
        ok = sum(pred.values()) == w
        hs = []
        for g in gs:
            meas, _, _, _ = measure(blocks, n, g)
            ok = ok and meas == pred
            _, _, above, _ = near_line(blocks, n, g, 1e-3 * minnz / (4 * g))
            hs.append(len(above))
        check(f'N={n} Delta={delta}: predicted {w} = measured at gamma {gs}, every block; none above the floor within '
              f'1e-3 of the smallest compressed value over 4 gamma', ok and hs == [0, 0], f'above the floor {hs}')
    meas, _, _, _ = measure(float_blocks(6, 2), 6, 500)
    check('N=6 Delta=2 at gamma=500, short of the strong end: line 464', sum(meas.values()) == 464, f'{sum(meas.values())}')
    # the second-order term with its sign, on a block the fold does not map to itself
    Hp, Hq, ad, ham = float_blocks(4, 1)[(1, 1)]
    P = np.flatnonzero(2 * ham == 4)
    Qp, Qm = np.flatnonzero(2 * ham == 8), np.flatnonzero(2 * ham == 0)
    Cp = ad[np.ix_(P, Qm)] @ ad[np.ix_(Qm, P)] - ad[np.ix_(P, Qp)] @ ad[np.ix_(Qp, P)]
    w_, U = np.linalg.eigh(ad[np.ix_(P, P)])
    o = np.argsort(w_, kind='stable')
    cuts = np.flatnonzero(np.diff(w_[o]) > 1e-8) + 1
    base = np.sort(np.concatenate([np.linalg.eigvalsh(U[:, grp].T @ Cp @ U[:, grp]) for grp in np.split(o, cuts)]))
    devs, flips = [], []
    for gg in (500.0, 1000.0, 2000.0, 4000.0):
        ev = np.linalg.eigvals(-1j * ad + np.diag(-2 * gg * ham + 4 * gg))
        near = np.sort(ev.real[np.abs(ev.real) < 0.5 * gg])
        devs.append(np.abs(near - base / (4 * gg)).max() if len(near) == len(base) else np.inf)
        flips.append(np.abs(near - np.sort(-base) / (4 * gg)).max() if len(near) == len(base) else np.inf)
    ratios = [devs[i] / devs[i + 1] for i in range(3)]
    check('N=4 (1,1): the real parts of the 12 plane modes are the compressed values over 4 gamma, sign included, the '
          'deviation falling eightfold per doubling of gamma (1/gamma^3); the flipped sign misses',
          all(7 < r < 9 for r in ratios) and min(flips) > 100 * max(devs),
          f'deviations {", ".join(f"{d:.2e}" for d in devs)}; ratios {", ".join(f"{r:.2f}" for r in ratios)}; '
          f'flipped at least {min(flips):.1e}')
    blocks = float_blocks(4, 1)
    wrong, _ = strong_prediction(blocks, 4, drop_minus=True)
    meas, _, _, _ = measure(blocks, 4, 500)
    check('control: dropping the Q- term breaks the agreement (N=4, Delta=1, gamma=500)', wrong != meas,
          f'{sum(wrong.values())} vs {sum(meas.values())}')


def section_F():
    say('(F) the measured staircase at N=6, Delta=1 (eigensolver; grid 20/decade on [1e-3, 1e3])')
    blocks = float_blocks(6, 1)
    for g, w in [(0.05, 1836), (10 ** -1.3, 1828)]:
        per, wi, bo, _ = measure(blocks, 6, g)
        check(f'N=6 gamma={g:.5g}: line {w}', sum(per.values()) == w,
              f'{sum(per.values())}; counted max {wi:.1e}, not counted min {bo:.1e}')
    grid = [10 ** (-3 + i / 20) for i in range(121)]
    rows = []
    agree = True
    for g in grid:
        per, wi, bo, nl = measure(blocks, 6, g)
        _, fl, _, floor = near_line(blocks, 6, g, 1.0)
        agree = agree and fl == per
        rows.append((g, per, sum(per.values()), bo / floor))
    tot = [r[2] for r in rows]
    i = int(np.argmin(tot))
    check('N=6 grid: 2100 at gamma=1e-3, low 328 at gamma=10^0.45, 472 at every grid point from 10^1.7 to 1e3',
          tot[0] == 2100 and tot[i] == 328 and abs(rows[i][0] - 10 ** 0.45) < 1e-12 and all(t == 472 for t in tot[94:])
          and tot[93] != 472, f'{tot[0]}, {tot[i]} at {rows[i][0]:.4g}, {tot[93]} at 10^1.65, {sorted(set(tot[94:]))}')
    check('N=6 grid: at every point the count at |Re| < 1e-9 is the count at the rounding floor, and nothing else '
          'comes within ten floors of the line', agree and min(r[3] for r in rows) > 10,
          f'smallest uncounted / floor {min(r[3] for r in rows):.1e}')
    rising = any(tot[j + 1] > tot[j] for j in range(i))
    check('N=6 grid: the fall to the low is not monotone', rising, '')
    p0 = rows[0][1]
    want = {}
    for k in p0:
        p, q = k
        if (p, q) in [(0, 3), (3, 0), (3, 6), (6, 3)]:
            want[k] = 20
        elif 3 in k and (p + q) % 2 == 0 and k != (3, 3):
            want[k] = 118
        elif 3 in k and k != (3, 3):
            want[k] = 290
        elif k == (3, 3):
            want[k] = 380
        elif (p + q) % 2 == 1 and set(k) <= {1, 2, 4, 5}:
            want[k] = 1
        else:
            want[k] = 0
    check('N=6 gamma=1e-3 per block: pinned 20, (1,3)-type 118, (2,3)-type 290, (3,3) 380, the eight (1,2)-type 1, '
          'others 0', p0 == want, f'{sorted((k, v) for k, v in p0.items() if v)}')
    pts = {}
    for k, (_, _, ad, ham) in blocks.items():
        ev = np.linalg.eigvals(-1j * ad + np.diag(-2e-3 * ham + 6e-3))
        c = int((np.abs(ev) < 1e-9).sum())
        if c:
            pts[k] = c
    want_pts = {k: 1 for k, v in want.items() if v in (20, 290, 1)}
    check('N=6 gamma=1e-3: the 16 at the point sit one in each pinned block, each (2,3)-type and each (1,2)-type',
          pts == want_pts and sum(pts.values()) == 16, f'{sum(pts.values())} in {sorted(pts)}')
    j25, j94 = 65, 94
    t23 = [rows[j25][1][(2, 3)]] + sorted({rows[j][1][(2, 3)] for j in range(j94, 121)})
    check('N=6 (2,3)-type blocks: 48 each at gamma=10^0.25, 96 each at every grid point from 10^1.7', t23 == [48, 96], f'{t23}')
    lowb = rows[i][1]
    check('N=6 at the low 328: 60 in each (2,3)-type block, the (1,3)- and (3,3)-type blocks empty',
          lowb[(2, 3)] == 60 and lowb[(1, 3)] == 0 and lowb[(3, 3)] == 0, f'{lowb[(2, 3)]}, {lowb[(1, 3)]}, {lowb[(3, 3)]}')


# ---------------------------------------------------------------- (G) the Bohr reading and the orbit sums

def section_G():
    say('(G) the weak-light departures read on the Bohr spectrum, and the modes at the point as orbit sums')
    for n, want in [(4, {(1, 2): (16, 2, 4), (2, 2): (26, 2, 6)}),
                    (6, {(1, 3): (None, 4, 6), (2, 3): (None, 5, 15), (3, 3): (None, 0, 20)})]:
        blocks = float_blocks(n, 1)
        tot_simple = tot_simple_kept = 0
        rep_ok = True
        got = {}
        for k, (Hp, Hq, ad, ham) in blocks.items():
            if not (2 * k[0] == n or 2 * k[1] == n):
                continue
            Ep = np.linalg.eigvalsh(Hp)
            Eq = np.linalg.eigvalsh(Hq)
            w = np.sort((Eq[None, :] - Ep[:, None]).ravel())
            cuts = np.flatnonzero(np.diff(w) > 1e-8) + 1
            groups = np.split(w, cuts)
            centres = np.array([gr.mean() for gr in groups])
            mult = np.array([len(gr) for gr in groups])
            L = -1j * ad + np.diag(-2e-4 * ham + n * 1e-4)
            ev = np.linalg.eigvals(L)
            on = ev[np.abs(ev.real) <= 100 * EPS * np.linalg.norm(L, 2)]
            kept = np.zeros(len(groups), dtype=int)
            for z in on:
                kept[int(np.argmin(np.abs(centres - z.imag)))] += 1
            simple = mult == 1
            tot_simple += int(simple.sum())
            tot_simple_kept += int(kept[simple].sum())
            nonzero_rep = (mult > 1) & (np.abs(centres) > 1e-8)
            rep_ok = rep_ok and bool(np.all(kept[nonzero_rep] == mult[nonzero_rep]))
            z0 = np.flatnonzero(np.abs(centres) < 1e-8)
            got[k] = (int(simple.sum()), int(kept[z0].sum()) if z0.size else 0, int(mult[z0].sum()) if z0.size else 0)
        ok = tot_simple == tot_simple_kept and rep_ok
        for k, (s, k0, m0) in want.items():
            ok = ok and got[k][1:] == (k0, m0) and (s is None or got[k][0] == s)
        check(f'Heisenberg N={n}: every simple Bohr frequency of a self-folded block keeps its mode ({tot_simple_kept} of '
              f'{tot_simple}), every repeated one other than 0 keeps all; at 0 kept/multiplicity as the page states',
              ok, f'{ {k: got[k] for k in want} }')
    # XY (2,2) at N=4 under weak light, exact: 14 of 36
    ln, _ = exact_count(*exact_block(4, 2, 2, Fraction(1, 1000), 0))
    check('XY N=4 (2,2), exact at gamma=1/1000: line 14 of 36', ln == 14, f'{ln}')
    # the 16 orbit sums with three X/Y letters at N=6 commute with H and span the point
    n = 6
    I2 = np.eye(2)
    Pm = {'I': I2, 'X': np.array([[0, 1], [1, 0]], dtype=complex), 'Y': np.array([[0, -1j], [1j, 0]]),
          'Z': np.diag([1.0, -1.0]).astype(complex)}

    def string(s):
        m = np.array([[1.0 + 0j]])
        for ch in reversed(s):   # site 0 is the lowest bit
            m = np.kron(m, Pm[ch])
        return m
    from itertools import permutations
    H = np.zeros((2 ** n, 2 ** n), dtype=complex)
    for a in range(n - 1):
        for c in 'XYZ':
            s = ['I'] * n
            s[a] = s[a + 1] = c
            H += string(''.join(s))
    Ts = []
    for xy in ['XXX', 'XXY', 'XYY', 'YYY']:
        for iz in ['III', 'IIZ', 'IZZ', 'ZZZ']:
            T = np.zeros_like(H)
            for perm in set(permutations(xy + iz)):
                T += string(''.join(perm))
            Ts.append(T)
    comm = max(np.abs(H @ T - T @ H).max() for T in Ts)
    rank = np.linalg.matrix_rank(np.array([T.ravel() for T in Ts]))
    blocks_hit = set()
    pop = [bin(x).count('1') for x in range(2 ** n)]
    for T in Ts:
        for x, y in zip(*np.nonzero(np.abs(T) > 0)):
            blocks_hit.add((pop[x], pop[y]))
    check('N=6: the 16 orbit sums of letter multisets with three X or Y letters commute with H exactly and are '
          'independent, so they are the 16 modes at the point; they reach 16 blocks, 12 beyond the pinned four, '
          'whose rooms are therefore at least one over Q each: the room is 92 over Q',
          comm == 0.0 and rank == 16 and len(blocks_hit) == 16, f'[H,T] max {comm}, rank {rank}, blocks {len(blocks_hit)}')


def main():
    say('The centre line across the light (experiments/spectral/THE_CENTRE_LINE_ACROSS_THE_LIGHT.md)')
    for sec in (section_A, section_B, section_C, section_D, section_E, section_F, section_G):
        sec()
    n_checks = sum(1 for s in LINES if s.startswith('  [PASS]') or s.startswith('  [FAIL]'))
    say(f'VERDICT: {"ALL PASS" if not FAILS else "FAIL"} ({n_checks - len(FAILS)}/{n_checks})')
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    sys.exit(0 if not FAILS else 1)


if __name__ == '__main__':
    main()
