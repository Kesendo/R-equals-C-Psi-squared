#!/usr/bin/env python3
"""Every meeting of two levels of the (1, 2) block near the real axis: counted by winding numbers, then found one by one.

The chain's (1, 2) block (one flipped site in the ket, two in the bra) under uniform Z-dephasing, in F89's units:
A(q) = -2iq C - R, C the hopping of ket minus bra, R the rates 2 and 6; Q = 2q is the coupling of the F86 pages. Both C and
R are real symmetric. Levels held at a rate are common eigenvectors of C and R, a subspace that does not move with q; it is
split off, and the rest keeps its own spectrum exactly. In the rest, per reflection sector,

    D(q) = prod_{i<j} (l_i - l_j)^2

is a polynomial in q. Two levels that meet in ONE eigenvector (a defective point, the branch point of a square root) give it
a simple zero, two that cross with two eigenvectors a double one. The winding of D around a box is therefore
(defective points) + 2 (crossings) inside, a whole number, and it says when a search is finished: here a Newton search from
a grid of starts lists the points of each box, and the list has to add up to the box's winding.

Checks that can fail: every box adds up, and the boxes together hold what one walk around the whole region counts; the order of
D at q = 0 is that of the exact certificates (154 and 138 at N = 5, 536 at N = 6, 3730 at N = 8) and its degree at N = 6, read
as its winding far outside, theirs (926); at N = 5 and 6 the crossings are the exact Route B inventory's, position and level;
the defective points on the axis are the recorded ones (N = 4: ReferenceDefectiveLoci, N = 5, 7, 9: RealDefectiveSeeds, N = 6,
8: none, and no crossing either, FoldResultantCertificate.CertifyDiscReImGcd); at N = 6 and 8 the two reflection sectors are
complex conjugates of each other, point by point.

Beside them the sweep of the Petermann factor on 121 points of Q from 0.5 to 4 (`f86_two_rates_are_not_two_levels_gate.py`,
section 7), read per sector: which defective point stands beside each of its maxima.

Two further counts, each by its first word:
  axis   how many levels are real at each real q from 0.1 to 60, at odd N. Where the number changes two of them come or go, and the
         script reads that the two share one eigenvector there: a defective point. Two opposite changes between neighbouring q
         (0.002 apart up to 3.2, then 0.4 %) would be missed.
         Beyond the strip N = 7 and 9 have one more each and N = 11 has two. Inside it N = 11 has two that lie 0.0033 apart, and the
         census of RealDefectiveSeeds, in steps of 0.01, passes over them. The changes add up to N - 1.
  box    the points of the wide box 0.2 <= re q <= 3, |im q| <= 1.5 of F89's scans, by the same winding numbers; at N = 5 and 6 the
         crossings are the exact inventory's.

The count is numerical: floating-point levels, phases followed in steps that the slope of log D allows, no interval arithmetic.

Usage:  python simulations/f89_near_axis_count.py [N ...]         default 4 5 6 (10 s on 20 cores); 7 8 9 take four and a half minutes
        python simulations/f89_near_axis_count.py axis [N ...]    default 5 7 9 11 (a quarter of a minute)
        python simulations/f89_near_axis_count.py box [N ...]     default 5 6 (half a minute); 7 takes two and a half
"""
import itertools
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import numpy as np  # noqa: E402

RE, IM, WIDTH = (0.2, 3.0), 0.025, 0.02          # the strip of F89's scans, and the width of a box
KNOWN = {4: [0.460212, 0.854438, 0.857458, 1.738181],                                               # defective, on the axis
         5: [0.620878, 0.643037, 1.077615, 2.804888],
         6: [],
         7: [0.538696, 0.600379, 0.723553, 0.924107, 1.514833, 1.590852],
         8: [],
         9: [0.511958, 0.591760, 0.659767, 0.675374, 0.849011, 2.137549, 2.761985]}
CERTIFIED = {(5, 1): 154, (5, -1): 138, (6, 1): 536, (6, -1): 536, (8, 1): 3730, (8, -1): 3730}     # order of D at q = 0
AXIS = {5: [(0.620878, -2), (0.643037, -2), (1.077615, -2), (2.804888, 2)],                         # real levels lost or won there
        7: [(0.538696, -2), (0.600379, -2), (0.723553, -2), (0.924107, -2), (1.514833, 2), (1.590852, -2), (5.677575, 2)],
        9: [(0.511958, -2), (0.591760, -2), (0.659767, -2), (0.675374, -2), (0.849011, -2), (2.137549, -2), (2.761985, 2), (9.335431, 2)],
        11: [(0.502123, -2), (0.587252, -2), (0.598253, -2), (0.631587, -2), (0.727968, -2), (0.812457, -2), (1.010462, -2),
             (1.414737, 2), (1.418050, -2), (1.902993, 2), (2.700712, -2), (4.162547, 2), (13.797324, 2)]}
WIDE = {(5, 1): (10, 26), (5, -1): (7, 28), (6, 1): (36, 57), (6, -1): (36, 57), (7, 1): (111, 99), (7, -1): (101, 99)}   # crossings, defective
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
SPIKE = 52.0


class Sector:
    """the part of one reflection sector of the block that moves with q, without the levels held at a rate"""

    def __init__(self, N, sign):
        kets, bras = [(i,) for i in range(N)], list(itertools.combinations(range(N), 2))

        def hop(states):
            at = {s: k for k, s in enumerate(states)}
            M = np.zeros((len(states),) * 2)
            for s in states:
                for p in s:
                    for t in (p - 1, p + 1):
                        if 0 <= t < N and t not in s:
                            M[at[tuple(sorted(set(s) - {p} | {t}))], at[s]] += 1
            return M

        C = np.kron(hop(kets), np.eye(len(bras))) - np.kron(np.eye(len(kets)), hop(bras))
        pairs = [(a, b) for a in kets for b in bras]
        at = {p: k for k, p in enumerate(pairs)}
        rate = np.array([2.0 * len(set(a) ^ set(b)) for a, b in pairs])
        columns = []
        for k, (a, b) in enumerate(pairs):
            m = at[tuple(N - 1 - x for x in a), tuple(sorted(N - 1 - x for x in b))]
            if k < m or (k == m and sign == 1):
                v = np.zeros(len(pairs))
                v[m] = sign
                v[k] = 1
                columns.append(v / np.linalg.norm(v))
        U = np.array(columns).T
        C, r = U.T @ C @ U, np.rint(np.diag(U.T @ (rate[:, None] * U)))
        held = []
        for s in (2.0, 6.0):                      # the largest subspace of the rate-s states that C maps into itself
            V = np.eye(len(r))[:, r == s]
            while V.shape[1]:
                W = np.vstack([(C @ V)[r != s], C @ V - V @ (V.T @ C @ V)])
                _, w, vt = np.linalg.svd(W, full_matrices=True)
                rank = int((w > 1e-9).sum())
                if rank == 0:
                    break
                V = V @ vt[rank:].T
            held.append(V)
        self.size, self.held = len(r), sum(V.shape[1] for V in held)
        self.still = sum(int((np.abs(np.linalg.eigvalsh(V.T @ C @ V)) < 1e-9).sum()) for V in held)     # held and real at every real q
        B = np.linalg.svd(np.hstack(held), full_matrices=True)[0][:, self.held:]
        self.C, self.R = B.T @ C @ B, B.T @ (r[:, None] * B)
        self.upper = np.triu_indices(len(self.C), 1)
        z = 1e-3 * (1 + 0.3j)
        self.order = int(round((self.raw(2 * z) - self.raw(z)).real / np.log(2)))

    def matrix(self, q):
        return -2j * q * self.C - self.R

    def levels(self, q):
        return np.linalg.eigvals(self.matrix(q))

    def raw(self, q):
        w = self.levels(q)
        return 2 * np.log(w[self.upper[0]] - w[self.upper[1]]).sum()

    def log(self, q):
        """log D without its zero at the origin, where all levels fall together at the two rates"""
        return self.raw(q) - self.order * np.log(q)

    def slope(self, q, f, along):
        """|d log D / dq|, from a step too small to turn the phase"""
        d = (self.log(q + 1e-8 * along) - f) / 1e-8
        return abs(complex(d.real, ((d.imag * 1e-8 + np.pi) % (2 * np.pi) - np.pi) / 1e-8))

    def turn(self, a, b, step):
        """phase of D gained from a to b: a step is taken when neither of its ends sees a zero nearer than about two steps"""
        n = max(4, int(np.ceil(abs(b - a) / step)))
        along = (b - a) / abs(b - a)

        def sample(q):
            f = self.log(q)
            return q, f, self.slope(q, f, along)

        points = [sample(a + (b - a) * k / n) for k in range(n + 1)]
        stack, total = [(points[k], points[k + 1], 0) for k in range(n)], 0.0
        while stack:
            p, s, depth = stack.pop()
            if max(p[2], s[2]) * abs(s[0] - p[0]) > 0.8:
                if depth > 40:
                    raise ArithmeticError(f"a zero of D sits on the edge at {p[0]}")
                m = sample((p[0] + s[0]) / 2)
                stack += [(p, m, depth + 1), (m, s, depth + 1)]
            else:
                total += ((s[1] - p[1]).imag + np.pi) % (2 * np.pi) - np.pi
        return total

    def winding(self, x0, x1, y0, y1, step):
        c = [complex(x0, y0), complex(x1, y0), complex(x1, y1), complex(x0, y1)]
        t = sum(self.turn(c[k], c[(k + 1) % 4], step) for k in range(4)) / (2 * np.pi)
        assert abs(t - round(t)) < 1e-6, t
        return round(t)

    def meet(self, q, pair):
        """secant on (l_i - l_j)^2 for the pair that starts at the two given levels"""
        def gap2(q, pair):
            w = self.levels(q)
            i = np.argmin(np.abs(w - pair[0]))
            d = np.abs(w - pair[1])
            d[i] = np.inf
            return (w[i] - w[np.argmin(d)]) ** 2, (w[i], w[np.argmin(d)])

        a, (ga, pa) = q, gap2(q, pair)
        b = q + 1e-6
        for _ in range(80):
            gb, pb = gap2(b, pa)
            if abs(gb) < 1e-15 or gb == ga:
                break
            step = -gb * (b - a) / (gb - ga)
            if abs(step) > 4e-3:
                step *= 4e-3 / abs(step)
            a, ga, pa, b = b, gb, pb, b + step
            if abs(step) < 1e-13:
                break
        return b, 0.5 * (pb[0] + pb[1]), abs(gb) ** 0.5

    def points(self, box, density):
        """(q*, level, vectors) of the meetings in a box: from each start all pairs whose straight-line forecast lies near it"""
        x0, x1, y0, y1 = box
        found = []
        for x in np.linspace(x0, x1, 2 * density + 1)[1::2]:
            for y in np.linspace(y0, y1, 5 * density + 1)[1::2]:
                q = complex(x, y)
                w, V = np.linalg.eig(self.matrix(q))
                dw = np.einsum("ij,ji->i", np.linalg.solve(V, -2j * self.C), V)
                i, j = self.upper
                with np.errstate(all="ignore"):
                    s = -(w[i] - w[j]) / (2 * (dw[i] - dw[j]))
                near = np.nonzero(np.abs(s) < 1.5 * (x1 - x0) / density)[0]
                for k in near[np.argsort(np.abs(s[near]))]:
                    forecast = 0.5 * (w[i[k]] + w[j[k]] + s[k] * (dw[i[k]] + dw[j[k]]))
                    if any(abs(q + s[k] - p[0]) < 0.2 * abs(s[k]) and abs(forecast - p[1]) < 0.2 * abs(s[k]) for p in found):
                        continue                  # this start only sees a point that is already listed
                    z, level, gap = self.meet(q, (w[i[k]], w[j[k]]))
                    if gap > 1e-5:
                        continue
                    sv = np.linalg.svd(self.matrix(z) - level * np.eye(len(self.C)), compute_uv=False)
                    vectors = int((sv < 1e-4).sum())
                    if vectors == 2:
                        z = self.crossing(z, level)
                    if not (x0 <= z.real < x1 and y0 <= z.imag <= y1):
                        continue
                    if any(abs(z - p[0]) < 1e-6 and abs(level - p[1]) < 1e-3 for p in found):
                        continue
                    found.append((z, level, vectors))
        return found

    def crossing(self, z, level):
        """two levels that cross part linearly: the zero of their difference, read from two places beside it"""
        def difference(q):
            w = self.levels(q)
            i, j = np.argsort(np.abs(w - level))[:2]
            return w[i] - w[j]

        a, b = z + 1e-5, z + 2e-5
        da, db = difference(a), difference(b)
        if abs(db + 2 * da) < abs(db - 2 * da):        # the order in which the two levels were picked
            db = -db
        return a - da * (b - a) / (db - da)

    def touch(self, q, level):
        """what the two levels of a crossing on the axis do beside it"""
        w = self.levels(q + 1e-3)
        a, b = w[np.argsort(np.abs(w - level))[:2]]
        if max(abs(a.imag), abs(b.imag)) < 1e-9:
            return "two real levels cross"
        return "a conjugate pair touches the axis" if abs(a - b.conjugate()) < 1e-9 else "two complex levels cross"

    def petermann(self, Q):
        w, V = np.linalg.eig(self.matrix(Q / 2))
        k = (np.linalg.norm(V, axis=0) * np.linalg.norm(np.linalg.inv(V), axis=1)) ** 2
        return k.max(), w[k.argmax()]


def inventory(N, sign, height=IM):
    """(q, level) of the exact Route B inventory of all crossings of a sector, those with |im q| up to the given height"""
    with open(os.path.join(RESULTS, f"route_b_a2_n{N}.json"), encoding="utf-8-sig") as f:
        data = json.load(f)
    parity = "E" if sign == 1 else "O"
    if N == 5:
        rows = []
        for s in data["sectors"]:
            for root in s["a2Roots"] if s["parity"] == parity else []:
                level = complex(float(root["lambdaSeed"]["real"]), float(root["lambdaSeed"]["imag"]))
                for locus in root["qLoci"]:
                    b = locus["qPhysicalCSharpBox"]
                    q = [float(sum(Fraction(int(b[k + e]["numerator"]), int(b[k + e]["denominator"])) for e in ("Lo", "Hi")) / 2) for k in ("re", "im")]
                    rows.append((complex(*q), level))
    else:
        rows = [tuple(complex(float(r[k]["real"]), float(r[k]["imag"])) for k in ("qPhysicalCSharpSeed", "lambdaPhysicalSeed"))
                for r in data["loci"] if r["parity"] == parity]
    return [(q, level) for q, level in rows if RE[0] <= q.real <= RE[1] and abs(q.imag) <= height]


SECTORS = {}


def sector(N, sign):
    if (N, sign) not in SECTORS:
        SECTORS[N, sign] = Sector(N, sign)
    return SECTORS[N, sign]


def edge(task):
    """phase of D gained along a stretch, for the outline of a whole region"""
    N, sign, a, b, step = task
    return sector(N, sign).turn(a, b, step)


def outline(pool, N, sign, x, y, step):
    """the winding of D once around the region x[0]..x[-1], y[0]..y[-1], walked in the given pieces: what the boxes together must hold"""
    path = [complex(a, y[0]) for a in x] + [complex(x[-1], b) for b in y[1:]] + [complex(a, y[-1]) for a in x[-2::-1]] + [complex(x[0], b) for b in y[-2::-1]]
    t = sum(pool.map(edge, [(N, sign, a, b, step) for a, b in zip(path, path[1:])])) / (2 * np.pi)
    assert abs(t - round(t)) < 1e-6, t
    return round(t)


def work(task):
    N, sign, box, step = task
    s = sector(N, sign)
    w = s.winding(*box, step=step)
    for density in (2, 4, 8, 16):
        found = s.points(box, density) if w else []
        if sum(p[2] for p in found) == w:
            break
    return w, found


def real_levels(task):
    """the levels of a sector that are real at a real q, the held ones among them included"""
    N, sign, q = task
    s = sector(N, sign)
    w = s.levels(q)
    return s.still + int((np.abs(w.imag) < 1e-6 * max(1, q)).sum()), w


def change(task):
    """where the number of real levels changes between two neighbouring q, by how much, and the level at which two come or go"""
    N, sign, a, b, na, nb = task
    while b - a > 1e-11 * b:
        m = (a + b) / 2
        if real_levels((N, sign, m))[0] == na:
            a = m
        else:
            b = m
    q = b if nb > na else a
    w = real_levels((N, sign, q))[1]
    w = np.sort(w.real[np.abs(w.imag) < 1e-6 * max(1, q)])
    k = np.argmin(np.diff(w))
    return (a + b) / 2, nb - na, (w[k] + w[k + 1]) / 2


def shared(task):
    """the gap of the two levels that come or go, and the second smallest singular value of A(q) - level, 1e-6 and 1e-8 beside the place"""
    N, sign, q, d, level = task
    s, read = sector(N, sign), []
    for step in (1e-6, 1e-8):
        p = q * (1 + step * np.sign(d))                    # the side on which both are real
        w = s.levels(p)
        w = w[np.argsort(np.abs(w - level))[:2]]
        read.append((abs(w[0] - w[1]), np.linalg.svd(s.matrix(p) - w.mean() * np.eye(len(s.C)), compute_uv=False)[-2]))
    return read


def axis(sizes, pool, check):
    grid = list(np.arange(0.1, 3.2, 0.002)) + list(np.geomspace(3.2, 60, 800))
    for N in sizes:
        points, ends, pairs = [], np.zeros(2, dtype=int), []
        for sign in (1, -1):
            n = [k for k, _ in pool.map(real_levels, [(N, sign, q) for q in grid], chunksize=16)]
            found = list(pool.map(change, [(N, sign, *grid[i:i + 2], *n[i:i + 2]) for i in range(len(n) - 1) if n[i] != n[i + 1]]))
            points += found
            pairs += pool.map(shared, [(N, sign, *f) for f in found])
            ends += n[0], n[-1]
            print(f"N = {N}, R-{'even' if sign == 1 else 'odd'}: {n[0]} real levels at q = {grid[0]:.1f}, {n[-1]} at q = {grid[-1]:.0f}; two come or go at  "
                  + ", ".join(f"{q:.6f} ({level:.4f}, {d:+d})" for q, d, level in found), flush=True)
        print(f"  {len(points)} changes, {sum(RE[0] <= p[0] <= RE[1] for p in points)} of them with {RE[0]} <= q <= {RE[1]}; real levels {ends[0]} -> {ends[1]}")
        check(f"N = {N}: these are the {len(AXIS[N])} recorded places, each with its sign",
              len(points) == len(AXIS[N]) and all(abs(p[0] - q) < 6e-7 and p[1] == d for p, (q, d) in zip(sorted(points), AXIS[N])))
        check(f"N = {N}: the number of real levels falls by N - 1 = {N - 1}", ends[0] - ends[1] == N - 1)
        check(f"N = {N}: at each the two share one eigenvector: a hundred times nearer the gap is a tenth ({min(b[0] / a[0] for a, b in pairs):.3f} to "
              f"{max(b[0] / a[0] for a, b in pairs):.3f}) and the second smallest singular value of A - level stays ({min(b[1] / a[1] for a, b in pairs):.3f} "
              f"to {max(b[1] / a[1] for a, b in pairs):.3f} of itself, never under {min(b[1] for _, b in pairs):.1e}); with two it falls as the gap does",
              all(b[0] < a[0] / 5 and b[1] > a[1] / 2 for a, b in pairs))


def box(sizes, pool, check):
    x, y = np.linspace(*RE, 71), np.linspace(-1.5, 1.5, 42)
    for N in sizes:
        for sign in (1, -1):
            got = list(pool.map(work, [(N, sign, (*x[i:i + 2], *y[j:j + 2]), 5e-3) for i in range(70) for j in range(41)], chunksize=8))
            pts = [p for _, f in got for p in f]
            one, two = [p for p in pts if p[2] == 1], [p for p in pts if p[2] == 2]
            deep = sorted({(round(p[0].real, 4), round(abs(p[0].imag), 4), round(p[1].real, 4)) for p in one if p[1].real < -6})
            name = f"N = {N}, R-{'even' if sign == 1 else 'odd'}"
            print(f"{name}: in the box winding {sum(w for w, _ in got)} = {len(one)} defective + 2 x {len(two)} crossings; "
                  f"defective below re level -6: {', '.join(f'{a} +- {b}i ({c})' for a, b, c in deep) or 'none'}", flush=True)
            check(f"{name}: the points found add up to the winding in every one of the {len(got)} boxes", all(w == sum(p[2] for p in f) for w, f in got))
            check(f"{name}: the boxes hold what one walk around the whole region counts",
                  sum(w for w, _ in got) == outline(pool, N, sign, np.linspace(*RE, 48), np.linspace(-1.5, 1.5, 50), 5e-3))
            check(f"{name}: these are the recorded {WIDE[N, sign][0]} crossings and {WIDE[N, sign][1]} defective points", (len(two), len(one)) == WIDE[N, sign])
            if N in (5, 6):
                known = inventory(N, sign, 1.5)
                check(f"{name}: the crossings are the {len(known)} of the exact inventory (route_b_a2_n{N}.json)",
                      len(two) == len(known) and all(any(abs(z - q) < 1e-6 and abs(level - m) < 1e-5 for q, m in known) for z, level, _ in two))


def main(sizes, count=None):
    sys.stdout.reconfigure(encoding="utf-8")
    bad = []

    def check(label, ok):
        print(f"  [{'PASS' if ok else 'FAIL'}] {label}", flush=True)
        if not ok:
            bad.append(label)

    if count:
        with ProcessPoolExecutor(max(1, (os.cpu_count() or 2) - 4)) as pool:
            count(sizes, pool, check)
        print(f"{len(bad)} FAILED" if bad else "ALL CHECKS PASS")
        return 1 if bad else 0

    n = round((RE[1] - RE[0]) / WIDTH)
    edges = [RE[0] + WIDTH * k for k in range(n + 1)]
    lists = {}
    with ProcessPoolExecutor(max(1, (os.cpu_count() or 2) - 4)) as pool:
        for N in sizes:
            for sign in (1, -1):
                s = sector(N, sign)
                name = f"N = {N}, R-{'even' if sign == 1 else 'odd'}"
                print(f"{name}: {s.size} states, {s.held} held at a rate, {len(s.C)} left; D has a zero of order {s.order} at q = 0")
                tasks = [(N, sign, (edges[k], edges[k + 1], -IM, IM), 1e-3 if N < 7 else 4e-4) for k in range(n)]
                got = list(pool.map(work, tasks, chunksize=1))
                total = sum(w for w, _ in got)
                pts = sorted((p for _, f in got for p in f), key=lambda p: (p[0].real, p[0].imag))
                one, two = [p for p in pts if p[2] == 1], [p for p in pts if p[2] == 2]
                lists[N, sign] = one, two
                real = [p for p in one if abs(p[0].imag) < 1e-9]
                print(f"  in the strip {RE[0]} <= re q <= {RE[1]}, |im q| <= {IM}: winding {total} = {len(one)} defective + 2 x {len(two)} crossings; "
                      f"on the axis {len(real)} and {sum(abs(p[0].imag) < 1e-9 for p in two)}")
                check(f"{name}: the points found add up to the winding in every one of the {n} boxes", all(w == sum(p[2] for p in f) for w, f in got))
                check(f"{name}: the boxes hold what one walk around the whole strip counts",
                      total == outline(pool, N, sign, np.linspace(*RE, 100), (-IM, IM), 1e-3 if N < 7 else 4e-4))
                for z, level, _ in one:
                    print(f"    defective  q* = {z.real:.6f} {z.imag:+.6f}i   Q* = {2 * z.real:.6f} {2 * z.imag:+.6f}i   level {level.real:.4f} {level.imag:+.4f}i")
                print("    crossings  " + ", ".join(f"{z.real:.4f}{z.imag:+.4f}i" for z, _, _ in two))
                for z, level, _ in two:
                    if abs(z.imag) < 1e-9:
                        print(f"    on the axis  q* = {z.real:.6f}   level {level.real:.4f} {level.imag:+.4f}i: {s.touch(z.real, level)}")
                if (N, sign) in CERTIFIED:
                    check(f"{name}: the order at the origin is the exact certificate's {CERTIFIED[N, sign]}", s.order == CERTIFIED[N, sign])
                if N == 6:
                    c = s.winding(-60, 60, -60, 60.5, step=0.05) + s.order
                    check(f"{name}: the degree of D, its winding far outside, is {c}, the exact certificate's 926", c == 926)
                if N in (5, 6):
                    known = inventory(N, sign)
                    check(f"{name}: the {len(two)} crossings are the {len(known)} of the exact inventory (route_b_a2_n{N}.json)",
                          len(two) == len(known) and all(any(abs(z - q) < 1e-6 and abs(level - m) < 1e-5 for q, m in known) for z, level, _ in two))
                grid = np.linspace(0.5, 4, 121)
                sweep = [s.petermann(Q) for Q in grid]
                k = np.array([a for a, _ in sweep])
                peaks = [i for i in range(1, 120) if k[i] > k[i - 1] and k[i] > k[i + 1]]
                rows = []
                for i in sorted(peaks, key=lambda i: -k[i]):
                    d = [(abs(2 * z - grid[i]), abs(level - sweep[i][1]), 2 * z) for z, level, _ in one]
                    near = min(d, key=lambda t: (round(t[0], 9), t[1])) if d else (np.inf, np.inf, np.nan)
                    rows.append((k[i], grid[i], near))
                print("    Petermann maxima (distance of the nearest Q*, of its level): "
                      + "; ".join(f"{a:.1f} at {Q:.4f} ({t[0]:.4f}, {t[1]:.2f})" for a, Q, t in rows))
                tall = [t[0] for a, Q, t in rows if a > SPIKE]
                check(f"{name}: {len(tall)} of {len(rows)} maxima exceed {SPIKE:.0f}, and each of them has a defective point within 0.05 of it in Q; "
                      f"the farthest is {max(tall, default=0):.4f} away", len(tall) > 0 and max(tall) < 0.05)
            if N in KNOWN:
                real = sorted(p[0].real for sg in (1, -1) for p in lists[N, sg][0] if abs(p[0].imag) < 1e-9)
                want = sorted(KNOWN[N] * (2 if N == 4 else 1))
                check(f"N = {N}: the defective points on the axis are the {len(want)} recorded ones",
                      len(real) == len(want) and max((abs(a - b) for a, b in zip(real, want)), default=0) < 6e-7)
            if N in (6, 8):
                check(f"N = {N}: no crossing on the axis", all(abs(p[0].imag) > 1e-9 for sg in (1, -1) for p in lists[N, sg][1]))
                a, b = ([(p[0], p[1], p[2]) for sort in lists[N, sg] for p in sort] for sg in (1, -1))
                check(f"N = {N}: R-odd is the complex conjugate of R-even, point by point",
                      len(a) == len(b) and all(any(abs(z.conjugate() - y) < 1e-6 and abs(l.conjugate() - m) < 1e-5 and v == u for y, m, u in b) for z, l, v in a))
    print(f"{len(bad)} FAILED" if bad else "ALL CHECKS PASS")
    return 1 if bad else 0


if __name__ == "__main__":
    if sys.argv[1:2] in (["axis"], ["box"]):
        sys.exit(main([int(a) for a in sys.argv[2:]] or {"axis": [5, 7, 9, 11], "box": [5, 6]}[sys.argv[1]], {"axis": axis, "box": box}[sys.argv[1]]))
    sys.exit(main([int(a) for a in sys.argv[1:]] or [4, 5, 6]))
