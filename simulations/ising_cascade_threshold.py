"""Gate for experiments/mirror/THE_THRESHOLD_ON_THE_CASCADE.md

The chain, the strings S_k, T_k and the operator W are those of ising_cascade_one_lit_end.py, with equal couplings
J = 1 and h, an end field a, one light Y_0 = T_0 at rate gamma, and one weak field Z_s at s = N-1-n. r_s is the
second-order shift per share of W behind the field, called the leak. A is the hopping chain without light, M = -A^2/4 on the places T_k.

Stages (each can be run alone: python simulations/ising_cascade_threshold.py A):
  A   exact, in fractions: the band of the chain as a sum of squares, the inverse of M - e^2 in closed form,
      where x reaches 1
  B   the steps of Theorem 1 on finite chains: the sums of 2n frequencies stay off the band, the two sizes of step 6, the fall
      at the largest sum in the gap against x for n = 1, 2, 3, and the weak-light value as an upper bound of the leak
  C   the rate for n = 1: the leak at weak light, up to N = 400, over x^(2(s+1)), with two wrong x beside it
  D1  above the threshold next to the last site: the lit chain at every length from 22 to 38, 44 to 76 and 84 to 116 against the
      chain without light, at h/J = 0.42 and three strengths of the light; stage D3 is the same at 0.34, 0.35, 0.6 and 0.8
  D2  the same inside the chain, both at the same n
  D4  both sides of 1/3 without light; and h > J, where the count closes again at h/J = 2n+1
  E   a weaker end field: the state outside the band, the sums of three frequencies in Theorem 2, and the threshold it moves at
      h/J = 0.15; stage F is the same at 0.2
  G   the first and the last sites of the chain without light mirror each other, exact in whole numbers; the same integral for the edge mode of
      arXiv:2305.11325 against the number printed there
PASS lines are checks, indented lines are readings. Without an argument all stages run at the same time
and the output goes to simulations/results/ising_cascade_threshold.txt (about half a minute)
"""
import itertools
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.linalg import null_space
from scipy.special import erfc

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ising_cascade_one_lit_end as I

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
show = lambda v, f=".1e": " ".join(format(u, f) for u in v)


def check(text, ok):
    print(("PASS  " if ok else "FAIL  ") + text, flush=True)
    if not ok:
        raise SystemExit(1)


def x_of(h, n, c=None):
    """x + 1/x = (J^2 - (4n^2-1) h^2)/(J h) at J = 1; c replaces 4n^2 - 1 (the wrong ones of stage C)"""
    v = (1 - (4 * n * n - 1 if c is None else c) * h * h) / h
    return (v - np.sqrt(v * v - 4)) / 2


def free(N, h, a):
    """the hopping chain without light"""
    A = I.chain([1.] * (N - 1), [h] * N, a); A[1, 1] = 0; assert (A == -A.T).all()
    return A


def leak(N, h, a, n, how=I.by_solve):
    v = ([1.] * (N - 1), [h] * N, a)
    return how(*v, N - 1 - n) / I.weight(*v, N - 1 - n)


def block(N, h, a, s):
    """orthonormal columns across W on the places from T_s on: first the n+1 places T, then n combinations of places S"""
    c = np.array([a * h ** i for i in range(N - s - 1)] + [h ** (N - s - 1)])      # formula (2) of the cascade page from S_{s+1} on, over its common factor h^(s+1)
    T, S = np.eye(2 * N + 1)[:, 2 * s + 1::2], np.zeros((2 * N + 1, N - s - 1))
    S[2 * s + 2::2] = null_space(c[None, :])
    return T, S


# ---- A: exact ----
def hops(N, J, h, a):
    """the hopping matrix in whole numbers or fractions, place by place, and -A^2/4 on the places T"""
    A, b = [[0] * (2 * N + 1) for _ in range(2 * N + 1)], [J] * (N - 1) + [a]
    for k in range(N):
        A[2 * k + 1][2 * k], A[2 * k][2 * k + 1] = -2 * h, 2 * h
        A[2 * k + 2][2 * k + 1], A[2 * k + 1][2 * k + 2] = -2 * b[k], 2 * b[k]
    t = range(1, 2 * N + 1, 2)
    return [[F(-sum(A[i][l] * A[l][j] for l in range(2 * N + 1)), 4) for j in t] for i in t]


def solve_exact(M, y):
    n = len(M); R = [row[:] + [v] for row, v in zip(M, y)]
    for i in range(n):
        p = next(r for r in range(i, n) if R[r][i] != 0); R[i], R[p] = R[p], R[i]
        R[i] = [v / R[i][i] for v in R[i]]
        for r in range(n):
            if r != i and R[r][i] != 0: R[r] = [u - R[r][i] * v for u, v in zip(R[r], R[i])]
    return [R[i][n] for i in range(n)]


def stage_A():
    ok = wrong = 0
    for N, (J, h) in itertools.product(range(2, 11), ((3, 1), (7, 2), (5, 4), (1, 1), (2, 3))):
        for a in range(0, 2 * J + 1):
            M = hops(N, J, h, a); sg = 1 if M[0][1] > 0 else -1
            for side, edge in ((1, (J - h) ** 2), (-1, (J + h) ** 2)):  # side * (M - edge) = J h (sum of squares) + (J h + side (a^2 - J^2)) t_last^2
                Q = [[F(0)] * N for _ in range(N)]; Q[0][0] += J * h; Q[N - 1][N - 1] += J * h + side * (a * a - J * J)
                for k in range(N - 1):
                    for i, j in ((k, k), (k + 1, k + 1)): Q[i][j] += J * h
                    Q[k][k + 1] += side * sg * J * h; Q[k + 1][k] += side * sg * J * h
                same = all(side * (M[i][j] - (edge if i == j else 0)) == Q[i][j] for i in range(N) for j in range(N))
                ok += same; wrong += not same
    check(f"A1 M - (J-h)^2 and (J+h)^2 - M as sums of squares with the last weight J h +- (a^2 - J^2): {ok} exact identities, {wrong} failures", wrong == 0 and ok > 0)
    n_ok = bad = moved = 0
    for N, (J, h, a) in itertools.product(range(2, 9), ((F(1), F(1, 5), F(1)), (F(1), F(1, 5), F(9, 10)), (F(1), F(2, 7), F(11, 10)), (F(3), F(1, 2), F(3)))):
        M = hops(N, J, h, a); c = (a * a - J * J) / (J * h)
        if J == 1: A = free(N, float(h), float(a)); assert np.abs(-(A @ A)[1::2, 1::2] / 4 - np.array(M, float)).max() < 1e-15 * 8        # the chain of the other stages
        for e in (F(0), (J - h) / 3, (J - h) * F(9, 10), (J + h) * F(11, 10), 3 * J):
            col = solve_exact([[M[i][j] - (e * e if i == j else 0) for j in range(N)] for i in range(N)], [F(int(i == 0)) for i in range(N)])
            two = abs(e * e - J * J - h * h) / (J * h); sg = 1 if e < J else -1; U = [F(0), F(1)]
            for _ in range(N): U.append(two * U[-1] - U[-2])             # U[m+1] = sinh((m+1) th)/sinh th, 2 cosh th = two
            top = lambda k, d: U[N - k] + sg * d * U[N - k - 1]
            for k in range(N):
                n_ok += abs(col[k]) == abs(top(k, c) / (J * h * top(-1, c))); bad += abs(col[k]) != abs(top(k, c) / (J * h * top(-1, c)))
                moved += abs(col[k]) != abs(top(k, c + 1) / (J * h * top(-1, c + 1)))
    check(f"A2 the first column of (M - e^2)^-1 in closed form, e in the gap and above the band: {n_ok} exact, {bad} not; with another last weight {moved} of them break",
          bad == 0 and moved > .5 * n_ok)
    rows, past = [], []
    for n, k in itertools.product(range(1, 7), range(0, 7)):
        J, h = F(2 * n + 1 + k, 2), F(1, 2); gap = (J * J - (4 * n * n - 1) * h * h) / (J * h)      # J - (2n+1) h = k h
        above = ((2 * J - 2 * n * h) ** 2 - J * J - h * h) / (J * h)
        rows.append(above - gap == 2 * (J - (2 * n - 1) * h) * (J - (2 * n + 1) * h) / (J * h)); past.append((above > gap) == (k > 0) and (above == gap) == (k == 0))
    edge = [(F((2 * n + 1) ** 2) - (4 * n * n - 1)) / (2 * n + 1) for n in range(1, 50)]
    check(f"A3 of the two sums nearest to the band, 2nh in the gap and 2J - 2nh above it, the one in the gap has the smaller cosh theta for J > (2n+1) h, both the same at J = (2n+1) h ({sum(past)} of {len(past)}; "
          f"the difference as in step 6 in {sum(rows)}); x + 1/x = 2 at J = (2n+1) h for n = 1..49", all(rows) and all(past) and set(edge) == {F(2)})


# ---- B: the steps on finite chains ----
def stage_B():
    worst, near, seen = [[], [], []], np.inf, 0
    for n, Ns in ((1, (3, 5, 8, 12)), (2, (4, 6, 8)), (3, (5, 6))):
        for f, end in itertools.product((.2, .5, .8, .95, .99), (0, 1, 2)):
            h = f / (2 * n + 1); a = (np.sqrt(1 - h), 1., np.sqrt(1 + h))[end]; x = x_of(h, n)
            for N in Ns:
                s = N - 1 - n; A = free(N, h, a); w, V = np.linalg.eigh(1j * A); null = np.argmin(np.abs(w)); w = np.delete(w, null)
                E = np.unique(np.round([sum(c) for c in itertools.combinations(w, 2 * n)], 10)); seen += len(E)
                near = min(near, np.abs(np.abs(E)[:, None] - np.abs(w)[None, :]).min() / (1 - (2 * n + 1) * h))
                T, S = block(N, h, a, s); keep = np.outer(V[:, null], V[:, null].conj())
                R = np.linalg.inv(A[None] + 1j * E[:, None, None] * np.eye(2 * N + 1) + 1e3 * keep)[:, 1]      # 1e3: W out of the way, across W nothing changes
                edge = 2 * x ** (s + 1) / h
                worst[0].append(np.abs(R @ T).max() / edge)
                worst[1].append(np.abs(R @ np.linalg.svd(S, full_matrices=False)[0]).max() / (edge * 2 / 3 * np.sqrt(n + 1)))
                if n < 3 and N < 9:
                    K = (n + 1) + 2 / 3 * n * np.sqrt(n + 1)
                    worst[2].append(leak(N, h, a, n) / (32 * I.G * K ** 2 * x ** (2 * (s + 1)) / h ** 2))
    check(f"B1 {seen} sums of 2n frequencies, n = 1, 2, 3, h up to 0.99 of the threshold, end field at both edges of its window and at J: the smallest distance "
          f"to a frequency of the chain is {near:.2f} times J - (2n+1) h (2 in the proof)", near >= 2)
    worst = [np.max(v) for v in worst]                                     # np.max keeps a nan, and a nan fails
    check(f"B2 the two sizes of step 6 over their bounds, largest: T {worst[0]:.3f}, S {worst[1]:.3f}", 0 < worst[0] <= 1 and 0 < worst[1] <= 1)
    print(f"      the leak over the bound of Theorem 1, n = 1, 2, N up to 8: at most {worst[2]:.1e}; far below, so this does not test the constant", flush=True)
    assert worst[2] <= 1                                                   # a violation would stop the run
    dev = []
    for n, f in itertools.product((1, 2, 3), (.3, .6, .9)):
        h = f / (2 * n + 1); N = 300; A = free(N, h, 1.); M = -(A @ A)[1::2, 1::2] / 4; e = 2 * n * h
        g = np.abs(np.linalg.solve(M - e * e * np.eye(N), np.eye(N)[0])); dev.append(np.abs(g[1:9] / g[:8] / x_of(h, n) - 1).max())
    check(f"B3 at the largest sum in the gap, 4nh, the chain of 300 sites falls by the x of Theorem 1 from place to place, n = 1, 2, 3 at .3, .6, .9 of the threshold: worst relative distance {max(dev):.0e}", max(dev) < 1e-12)
    rows, least = [], np.inf
    for n, end, h in itertools.product((1, 2), (0, 1, 2), (.5, .9)):
        h /= 2 * n + 1; a = (np.sqrt(1 - h), 1., np.sqrt(1 + h))[end]; row = []
        for I.G in (.001, .02, .04, .5, 20.): row.append(leak(7, h, a, n) / I.G)
        slope = (4 * row[1] - row[2]) / 3; off = [1 - v / slope for v in row]; rows.append((1 - row[2] / row[0]) / (1 - row[1] / row[0])); least = min(least, *off[3:])
        if end == 1: print(f"      n = {n}, h = {h:.3f}, a = J, N = 7: one minus leak/(gamma x its slope at gamma = 0), gamma = .02 .04 .5 20: {show(off[1:])}", flush=True)
    I.G = .5
    check(f"B4 stronger light stays below the slope at gamma = 0, n = 1, 2, both edges of the window and J: at gamma = .5 and 20 by at least {least:.1e} of it, and the shortfall starts "
          f"as gamma^2, from .02 to .04 by factors {min(rows):.2f} to {max(rows):.2f}", least > 0 and 3.9 < min(rows) and max(rows) < 4.1)


# ---- C: the rate ----
def weak(N, h, x=None):
    """n = 1, a = J: leak/gamma for gamma -> 0 over x^(2(s+1)), as a double sum over the two modes that stay behind; nothing small is
    subtracted from anything large, so it goes to any length"""
    s, d = N - 2, 2 * N + 1; A = free(N, h, 1.); w, V = np.linalg.eigh(1j * A); keep = np.arange(d) != np.argmin(np.abs(w)); w, V = w[keep], V[:, keep]
    T, S = block(N, h, 1., s); E = np.column_stack([T, S]); c = V.conj().T @ E
    e = -(w[:, None] + w[None, :]) / 2; C = (e * e - 1 - h * h) / (2 * h); th = np.arccosh(np.abs(C)); sg = np.sign(-(A @ A)[1, 3])
    lx = np.log(x_of(h, 1) if x is None else x)

    def inv(k):                                                           # (e^2 - M)^-1 between T_0 and T_k over x^(s+1): one sign above the band, alternating in the gap
        return np.exp(-(k + 1) * th - (s + 1) * lx) * np.expm1(-2 * (N - k) * th) / np.expm1(-2 * (N + 1) * th) / h * np.where(C > 0, sg ** k, -(-sg) ** k)
    y = A @ S[:, 0]; g = -.5j * e * inv(s), -.5j * e * inv(N - 1), (y[2 * s + 1] * inv(s) + y[2 * N - 1] * inv(N - 1)) / 4
    tot = sum(g[i] * (c[:, None, j] * c[None, :, k] - c[:, None, k] * c[None, :, j]) for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)))
    return 4 * np.abs(tot) ** 2


def stage_C():
    dev = []
    for h, N in itertools.product((.1, .2, .3, .33), (4, 6, 8, 10)):
        top = weak(N, h).sum() * x_of(h, 1) ** (2 * (N - 1)); d = []
        for I.G in (.01, .02): d.append(1 - leak(N, h, 1., 1) / I.G / top)
        dev.append((d[1] / d[0], d[0]))
    I.G = .5; q = [v for v, _ in dev]
    check(f"C1 the solve goes to the double sum as gamma^2, h/J = .1, .2, .3, .33, N = 4, 6, 8, 10: the distance at gamma = .01 is at most {max(v for _, v in dev):.0e}, at .02 it is {min(q):.3f} to {max(q):.3f} times that",
          3.95 < min(q) and max(q) < 4.05)
    Ns = (50, 100, 200, 400); off = {}
    powers = lambda h, c=None: [np.log2(q / p) for p, q in itertools.pairwise(weak(N, h, x_of(h, 1, c)).sum() for N in Ns)]
    for h in (.1, .2, .3, .33):
        off[h] = [p + 3 for p in powers(h)]
        print(f"      h/J = {h}: x^2 = {x_of(h, 1) ** 2:.4f}; the leak at weak light over x^(2(s+1)), local powers of N between {Ns}: {show([p - 3 for p in off[h]], '.2f')}", flush=True)
    check("C2 what x leaves over is a power of N that goes to -3: at h/J = .2, .3, .33 the distance from -3 halves with every doubling of N, by factors "
          + "; ".join(f"{off[h][0] / off[h][1]:.2f} {off[h][1] / off[h][2]:.2f}" for h in (.2, .3, .33)) + f"; at .1 it is {off[.1][-1]:.3f} at the longest pair",
          all(1.8 < off[h][i] / off[h][i + 1] < 2.2 for h in (.2, .3, .33) for i in (0, 1)) and abs(off[.1][-1]) < .01)
    wrong = {(h, c): powers(h, c) for h in (.2, .3) for c in (2, 4)}
    twice = [(v[2] + 3) / (v[1] + 3) for v in wrong.values()]
    check("C3 with c h^2 in place of 3 h^2 in x no power is left, the local one, less the -3, doubles with N: " + "; ".join(f"h/J = {h}, c = {c}: {show(v, '.0f')}" for (h, c), v in wrong.items())
          + f"; last factors {min(twice):.2f} to {max(twice):.2f}", all(1.8 < v < 2.2 for v in twice))


# ---- D: above the threshold ----
def dark(N, h, s, T, dt, soft=False):
    """the leak on the chain without light at a = J, the integral of (1) on the page stopped at T; nothing comes back from the other end before 2N/(2h)"""
    E = np.column_stack(block(N, h, 1., s)); E[:, N - s:] = np.linalg.svd(E[:, N - s:], full_matrices=False)[0]
    return over_time(E, free(N, h, 1.), T, dt, soft)


def over_time(E, A, T, dt, soft=False):
    """4 int_0^T det[E^T e^{At} E] dt by Simpson, A antisymmetric; soft: ended by an error function of width T/11 around 0.55 T in place
    of a cut at T, so that total frequencies away from zero drop out as a Gaussian and not as a power: needed where the weight at zero is tiny
    beside the rest. The width keeps the function flat at t = 0 to the last digit; a wider one adds a constant"""
    w, V = np.linalg.eigh(1j * A); c = V.conj().T @ E; t = np.arange(0, T + dt / 2, dt); D = []
    for i in range(0, len(t), 200):
        D.append(np.linalg.det(np.einsum("ka,tk,kb->tab", c.conj(), np.exp(-1j * np.outer(t[i:i + 200], w)), c, optimize=True)).real)
    f = np.ones(len(t)); f[1:-1:2] = 4; f[2:-1:2] = 2
    return 4 * dt / 3 * ((f * erfc((t - .55 * T) / (T / 11)) / 2 if soft else f) @ np.concatenate(D))


def lit(N, h, a=1.):
    """the leak at n = 1 as a sum over triples of modes, as I.by_modes, by matrix products: with p[b, c] the overlaps of column b on the left and
    column c on the right in each mode, the sum over i, j, k and the six orders of 3 columns of p p p / (minus the three eigenvalues)"""
    C = I.chain([1.] * (N - 1), [h] * N, a); T, S = block(N, h, a, N - 2); E = np.column_stack([T, S / np.linalg.norm(S)])
    ev, R = np.linalg.eig(C); L = np.linalg.inv(R) @ E; keep = np.arange(2 * N + 1) != np.argmin(np.abs(ev)); ev = ev[keep]
    p = (E.T @ R)[:, None, keep] * L.T[None, :, keep]; pair = ev[:, None] + ev[None, :]
    M = np.array([p[1] @ (1 / (v + pair)) @ p[2].T for v in ev])                     # M[i][c, d]
    sign = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
    return -4 * sum(q * (p[0, b] @ M[:, c, d]) for (b, c, d), q in sign.items()).real


def ranges(h, gammas):
    v, u = dark(260, h, 258, 600, .05, True), dark(230, h, 228, 520, .05, True); assert abs(u / v - 1) < 1e-2
    for I.G in gammas:
        old = max(abs(lit(N, h) / leak(N, h, 1., 1, I.by_modes) - 1) for N in (22, 38)); assert old < 1e-6
        off = [[lit(N, h) / v - 1 for N in range(lo, hi + 1)] for lo, hi in ((22, 38), (44, 76), (84, 116))]; far = [max(map(abs, w)) for w in off]
        check(f"D{1 if h == .42 else 3} s = N-2, h/J = {h}, gamma = {I.G}: without light {v:.4e} (another length and end: {abs(u / v - 1):.0e} off); the largest distance of the lit chain from it "
              f"over every N from 22 to 38, 44 to 76, 84 to 116: {', '.join(f'{q:.2%}' for q in far)}; it falls from range to range, and in each range there are lengths on both sides",
              far[0] > far[1] > far[2] and all(min(w) < 0 < max(w) for w in off))
    I.G = .5


def stage_D1(): ranges(.42, (.1, .5, 2.))


def stage_D3():
    for h in (.34, .35, .6, .8): ranges(h, (.5,))


def stage_D4():
    v = {h: dark(260, h, 258, 600, .05, True) for h in (.3, .32, .33, .335, .34)}
    check(f"D4 without light, n = 1, h/J = .3, .32, .33 | .335, .34: {show(list(v.values())[:3])} | {show(list(v.values())[3:], '.2e')}: below 1/3 all are smaller than a hundredth of the first value above it",
          max(abs(v[h]) for h in (.3, .32, .33)) < .01 * v[.335] < .01 * v[.34])
    for n, Ns, ups, downs in ((1, (6, 10, 14, 18, 22), (2., 2.5), (3.1, 3.5)), (2, (6, 8, 10, 12), (3.5,), (5.5,))):
        for h in ups + downs:
            r = [leak(N, h, 1., n) for N in Ns]; falls = all(q < p / 5 for p, q in zip(r, r[1:]))
            check(f"D4 h > J, n = {n}, h/J = {h}, {'below' if h in ups else 'above'} {2 * n + 1}: lit, N = {', '.join(map(str, Ns))}: {show(r)}; it {'falls' if h in downs else 'does not fall'} by more than a factor 5 at every step", falls == (h in downs))


def stage_D2():
    for h in (.3, .6, .8):
        for N, s in ((10, 5), (14, 7), (18, 9)):
            n = N - 1 - s; T = 30 if h > .5 else 60; v = dark(60, h, 59 - n, T, .05); assert abs(dark(50, h, 49 - n, .8 * T, .05) / v - 1) < 1e-9
            q = I.integral([1.] * (N - 1), [h] * N, 1., s, tol=1e-7); d = abs(q[0] / q[1] / v - 1); print(f"      h/J = {h}, n = {n}: without light {v:.5e}; lit, N = {N}, s = {s}: {q[0] / q[1]:.5e}, {d:.0e} from it", flush=True)
            ds = [d] if N == 10 else ds + [d]
        v = dark(60, h, 30, 28, .05)
        check(f"D2 inside, the same n on both, h/J = {h}: with s and n from 4 to 8 the distance falls at every step by more than a hundred times: {show(ds, '.0e')}; without light at n = 29: {v:.3e}",
              ds[1] < ds[0] / 100 and ds[2] < ds[1] / 100)


# ---- E: a weaker end field ----
def pair(h, a): return 2 * a * np.sqrt((1 - h * h - a * a) / (1 - a * a))


def stage_E():
    dev, seen = [], 0
    for h, a in itertools.product((.1, .2, .3), (.1, .3, .5, .7)):
        w = np.sort(np.abs(np.linalg.eigvalsh(1j * free(60, h, a))))[1:]; dev.append(abs(w[0] / pair(h, a) - 1)); seen += w[2] >= 2 * (1 - h) and w[-1] <= 2 * (1 + h)
    check(f"E1 the frequency in the gap against 2a sqrt((J^2-h^2-a^2)/(J^2-a^2)), N = 60, 12 settings: worst relative distance {max(dev):.0e}; in {seen} of them all others lie in the band",
          max(dev) < 1e-12 and seen == 12)
    dev, seen = [], 0
    for h, a in itertools.product((.1, .2, .3), (1.2, 1.4, 2.)):           # above the window
        w = np.sort(np.abs(np.linalg.eigvalsh(1j * free(60, h, a))))[1:]; dev.append(abs(w[-1] / pair(h, a) - 1)); seen += w[-3] <= 2 * (1 + h) and w[0] >= 2 * (1 - h)
    check(f"E1 the same formula above the window, a^2 > J(J+h), 9 settings: a pair above the band, worst relative distance {max(dev):.0e}; in {seen} of them all others lie in the band", max(dev) < 1e-12 and seen == 9)
    low, high, count = [], [], 0
    for h, a in ((.1, .3), (.1, .8), (.15, .344), (.2, .45), (.2, .7), (.3, .8)):
        g = min(2 * (1 - 3 * h), pair(h, a) - 4 * h); assert g > 0 and a * a < 1 - h
        for N in (3, 6, 12, 20):
            w = np.linalg.eigvalsh(1j * free(N, h, a)); w = np.delete(w, np.argmin(np.abs(w))); q = np.abs([sum(c) for c in itertools.combinations(w, 3)]); count += len(q)
            low.append(q.min() / g); high.append(q.max() / (6 * (1 + h)))
    check(f"E3 {count} sums of three frequencies under the conditions of Theorem 2, N = 3 to 20: none smaller than {min(low):.3f} g, none larger than {max(high):.3f} Q", 1 <= min(low) < 1.1 and max(high) <= 1)
    moved(.15)


def stage_F(): moved(.2)


def moved(h):
    b = 1 + 3 * h * h; ac = np.sqrt((b - np.sqrt(b * b - 16 * h * h)) / 2); Ns = (6, 10, 14, 18, 22, 26, 30); name = "E2" if h < .2 else "F"
    w = np.sort(np.abs(np.linalg.eigvalsh(1j * free(60, h, ac))))[1]
    check(f"{name} h/J = {h}: at a/J = {ac:.4f} the lowest frequency of the chain of 60 sites is 4h, relative distance {abs(w / (4 * h) - 1):.0e}", abs(w / (4 * h) - 1) < 1e-12)
    for d in (-.1, -.04, .04, .1):
        a = round(ac + d, 2); r = [leak(N, h, a, 1) for N in Ns]; text = f"{name} h/J = {h}, a/J = {a}: the leak at N = 6, 10, .., 30: {show(r)}"
        if d > 0:
            g = min(2 * (1 - 3 * h), pair(h, a) - 4 * h); over = max(q / (32 * I.G / g ** 2 * ((6 * (1 + h) - g) / (6 * (1 + h) + g)) ** (2 * (N - 2))) for q, N in zip(r, Ns))
            check(f"{text}; it falls at every step, and faster than the bound of Theorem 2, which it stays under (largest ratio {over:.0e})", over <= 1 and all(q < p * ((6 * (1 + h) - g) / (6 * (1 + h) + g)) ** 8 for p, q in zip(r, r[1:])))
        else:
            check(f"{text}; at N = 30 it is still {r[-1] / r[0]:.1f} times what it is at N = 6", r[-1] > r[0])


# ---- G: the first and the last sites, and a published number ----
def products(E, A, most):
    """E^T A^k E for k = 0..most, in whole numbers"""
    X, out = [v[:] for v in E], []
    for _ in range(most + 1):
        out.append([[sum(p * q for p, q in zip(u, v)) for v in X] for u in E])
        X = [[sum(A[i][j] * v[j] for j in (i - 1, i + 1) if 0 <= j < len(v)) for i in range(len(v))] for v in X]
    return out


def ends(N, J, h, a, n):
    """the block at the first site and the one at the last: n+1 places T, and the images of n of them, which span the places S of the block across the mode at zero"""
    d = 2 * N + 1; A = [[0] * d for _ in range(d)]
    for i in range(d - 1): A[i][i + 1] = h if i % 2 == 0 else (a if i == d - 2 else J); A[i + 1][i] = -A[i][i + 1]
    out = []
    for T in ([2 * k + 1 for k in range(n + 1)], [2 * (N - 1 - k) + 1 for k in range(n + 1)]):
        E = [[int(i == t) for i in range(d)] for t in T] + [[A[i][t] for i in range(d)] for t in T[:n]]
        room = range(2 * n + 2) if T[0] == 1 else range(2 * (N - 1 - n) + 1, d); assert all(u[i] == 0 for u in E for i in range(d) if i not in room)
        zero = [h ** k * J ** (N - k) * a if k < N else h ** N * J for k in range(N + 1)]                 # over a common factor
        assert all(sum(u[2 * k] * zero[k] for k in range(N + 1)) == 0 for u in E); out.append(products(E, A, d))
    return out


def stage_G():
    """The zero mode at the first site of the endless chain without light, perturbed by J_z times the product of the first four strings
    (arXiv:2305.11325, their a_1..a_4 our S_0, T_0, S_1, T_1, their g our h/J): the commutator is 2 J_z sqrt((1-g^2)(1+g^2)) times the product
    of T_0, T_1 and the direction of S_0, S_1 across the zero mode"""
    sets = [(N, J, h, n) for N, J, h in ((4, 7, 2), (7, 5, 3), (8, 3, 5), (6, 1, 1)) for n in (1, 2, 3)]
    same = [p == q for p, q in (ends(N, J, h, J, n) for N, J, h, n in sets)]; other = [p == q for p, q in (ends(N, J, h, J + 1, n) for N, J, h, n in sets)]
    check(f"G1 without light and at a = J the block at the first site (it belongs to X_0..X_n) and the block at the last (to Z_s) have the same E^T A^k E for every k, n = 1, 2, 3, in whole numbers: {sum(same)} of {len(same)}; at a = J + 1: {sum(other)}",
          all(same) and not any(other))

    def rate(g, N, T):
        A = free(N, g, 1.); c = np.zeros(2 * N + 1); c[::2] = [g ** k for k in range(N + 1)]; E = np.zeros((2 * N + 1, 3)); E[1, 0] = E[3, 1] = 1
        E[[0, 2], 2] = np.array([-g, 1]) / np.hypot(1, g); assert np.abs(A @ c).max() < 1e-12 and abs(E[:, 2] @ c) < 1e-12
        return over_time(E, A, T, .04), (c[0] ** 2 + c[2] ** 2) / (c @ c)
    (v, share), (u, _) = rate(.6, 260, 150), rate(.6, 200, 110)
    check(f"G2 g = 0.6: the integral {v:.4f} (another length and cut: {abs(u / v - 1):.0e} off) times the share {share:.4f} of the zero mode is {v * share:.4f}, printed there as 0.16",
          round(v * share, 2) == .16 and abs(u / v - 1) < 1e-6 and abs(share - (1 - .6 ** 4)) < 1e-12)


STAGES = {"A": stage_A, "B": stage_B, "C": stage_C, "D1": stage_D1, "D2": stage_D2, "D3": stage_D3, "D4": stage_D4, "E": stage_E, "F": stage_F, "G": stage_G}

if __name__ == "__main__":
    if len(sys.argv) > 1:
        for name in sys.argv[1:]:
            STAGES[name]()
        raise SystemExit
    running = {n: subprocess.Popen([sys.executable, __file__, n], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                                   env={**os.environ, "PYTHONIOENCODING": "utf-8"}) for n in STAGES}
    out = {n: p.communicate()[0] for n, p in running.items()}; failed = any(p.returncode for p in running.values())
    text = "\n".join(f"== Stage {n}\n{out[n].rstrip()}" for n in sorted(out)) + f"\n\n{'FAILED' if failed else 'ALL PASS'}\n"
    path = Path(__file__).resolve().parent / "results" / "ising_cascade_threshold.txt"
    path.write_text(text, encoding="utf-8", newline="\n")
    print(text)
    raise SystemExit(1 if failed else 0)
