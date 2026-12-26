"""Three light meters of a running chain: one string, a volume, and the volume of 2N strings.

Pages: experiments/gamma/THE_LIGHT_METER_OF_A_RUNNING_CHAIN.md (exact, string, volume, strings, the last lines of slow)
       experiments/gamma/WHAT_A_RUNNING_CHAIN_PAYS_FOR_LIGHT_THAT_LASTS.md (slow)

  python simulations/gamma/light_meter.py exact     the three laws in rational numbers, on full density matrices, with controls
  python simulations/gamma/light_meter.py string    the string X...X on an imitated chip, random Paulis drawn, two ways to build the bond
  python simulations/gamma/light_meter.py volume    the N x N table on the same chip and on chips with one kind of error at a time
  python simulations/gamma/light_meter.py strings   the 2N x 2N table on the same chip, random Paulis drawn, two ways to build the bond
  python simulations/gamma/light_meter.py slow      light that is not new at every step, read by the volume and by the string
  python simulations/gamma/light_meter.py all       everything, in this order (about a minute and a half)

The output of `all` is stored in simulations/results/gamma/light_meter.txt.

Seats are numbered from 1 in the text and from 0 in the code; seat a is bit a of the basis index, |1> the excited state.
A bond of angle th is exp(-i th/2 (XX+YY)).
"""
import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import random
import sys
from fractions import Fraction as F
from math import comb
from multiprocessing import Pool

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")


# ------------------------------------------------------------------------------------------------------------------ exact
class Gr:
    """A Gaussian rational."""
    __slots__ = ("r", "i")

    def __init__(s, r=0, i=0): s.r, s.i = F(r), F(i)
    def __add__(a, b): return Gr(a.r + b.r, a.i + b.i)
    def __sub__(a, b): return Gr(a.r - b.r, a.i - b.i)
    def __mul__(a, b): return Gr(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r)
    def conj(a): return Gr(a.r, -a.i)
    def zero(a): return a.r == 0 and a.i == 0
    def inv(a): n = a.r ** 2 + a.i ** 2; return Gr(a.r / n, -a.i / n)
    def sq(a): return a.r ** 2 + a.i ** 2


def det(M):
    M, d = [r[:] for r in M], Gr(1)
    for c in range(len(M)):
        q = next((i for i in range(c, len(M)) if not M[i][c].zero()), None)
        if q is None:
            return Gr(0)
        if q != c:
            M[c], M[q], d = M[q], M[c], d * Gr(-1)
        d, iv = d * M[c][c], M[c][c].inv()
        for i in range(c + 1, len(M)):
            f = M[i][c] * iv
            M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return d


def _left(rho, col):
    d = len(rho)
    out = [[Gr() for _ in range(d)] for _ in range(d)]
    for x in range(d):
        for y, a in col[x]:
            for z in range(d):
                if not rho[x][z].zero():
                    out[y][z] = out[y][z] + a * rho[x][z]
    return out


def _dag(rho):
    d = len(rho)
    return [[rho[j][i].conj() for j in range(d)] for i in range(d)]


def pauli_action(N, word, x):
    """word|x> = phase |y>."""
    y, ph = x, Gr(1)
    for a, c in enumerate(word):
        b = x >> a & 1
        if c in "XY":
            y ^= 1 << a
        if c == "Y":
            ph = ph * Gr(0, -1 if b else 1)
        if c == "Z" and b:
            ph = ph * Gr(-1)
    return y, ph


def exact_apply(rho, s, N):
    d = 2 ** N
    if s[0] == "turn":        # exp(-i a W) for a Pauli word W, the angle given as (cos a, sin a)
        _, w, (c, sn) = s
        col = [[(x, Gr(c)), (y, Gr(0, -sn) * ph)] for x in range(d) for y, ph in (pauli_action(N, w, x),)]
        col = [[(x[0][0], x[0][1] + x[1][1])] if x[0][0] == x[1][0] else x for x in col]
        return _dag(_left(_dag(_left(rho, col)), col))
    if s[0] == "light":       # Z dephasing: the coherence factor f at seat a
        _, a, f = s
        return [[rho[x][y] * Gr(f) if (x ^ y) >> a & 1 else rho[x][y] for y in range(d)] for x in range(d)]
    if s[0] in ("decay", "heat"):       # |1> -> |0| (or the reverse) with probability 1 - k^2, coherence factor k
        _, a, k = s
        up = s[0] == "heat"
        e = [(x >> a & 1) ^ up for x in range(d)]
        new = [[rho[x][y] * Gr(k ** (e[x] + e[y])) for y in range(d)] for x in range(d)]
        m = 1 << a
        for x in range(d):
            for y in range(d):
                if e[x] and e[y]:
                    new[x ^ m][y ^ m] = new[x ^ m][y ^ m] + rho[x][y] * Gr(1 - k * k)
        return new
    if s[0] == "pauli":       # a mixture of Pauli words: {word: probability}
        new = [[Gr() for _ in range(d)] for _ in range(d)]
        for w, p in s[1].items():
            act = [pauli_action(N, w, x) for x in range(d)]
            for x in range(d):
                for y in range(d):
                    if not rho[x][y].zero():
                        (x2, a), (y2, b) = act[x], act[y]
                        new[x2][y2] = new[x2][y2] + a * rho[x][y] * b.conj() * Gr(p)
        return new
    raise ValueError(s[0])


def exact_start(N, l, ph):
    v = [Gr() for _ in range(2 ** N)]
    v[0], v[1 << l] = Gr(1), ph
    return [[a * b.conj() * Gr(F(1, 2)) for b in v] for a in v]


def expect(rho, N, word):
    t = Gr()
    for x in range(2 ** N):
        y, ph = pauli_action(N, word, x)
        t = t + ph * rho[x][y]     # Tr(word rho) = sum_x <y|word|x> rho[x][y]
    return t


def single(N, j, c): return "I" * j + c + "I" * (N - 1 - j)
def string(N, j, c): return "Z" * j + c + "I" * (N - 1 - j)
def pair(N, a, b, c): return "".join(c if q in (a, b) else "I" for q in range(N))
def strings(N): return [string(N, j, c) for j in range(N) for c in "XY"]


def run(rho, steps, N):
    for s in steps:
        rho = exact_apply(rho, s, N)
    return rho


def first_matrix(N, steps):
    M = [[None] * N for _ in range(N)]
    for l in range(N):
        rho = run(exact_start(N, l, Gr(1)), steps, N)
        for j in range(N):
            M[j][l] = expect(rho, N, single(N, j, "X")) + Gr(0, 1) * expect(rho, N, single(N, j, "Y"))
    return M


def second_matrix(N, steps):
    rows = []
    for l in range(N):
        for ph in (Gr(1), Gr(0, 1)):
            rho = run(exact_start(N, l, ph), steps, N)
            rows.append([expect(rho, N, g) for g in strings(N)])
    return [list(r) for r in zip(*rows)]


def circle(rng):
    m, n = rng.randint(1, 9), rng.randint(1, 9)
    return F(m * m - n * n, m * m + n * n), F(2 * m * n, m * m + n * n)


def anticommute(u, w): return sum(a != b and "I" not in (a, b) for a, b in zip(u, w)) % 2 == 1
def eigenvalue(chan, g): return sum((-p if anticommute(w, g) else p) for w, p in chan.items())


def random_pauli_channel(rng, N, seats, weight):
    words = set()
    while len(words) < 3:
        w = ["I"] * N
        for a in seats:
            w[a] = rng.choice("IXYZ")
        if any(c != "I" for c in w):
            words.add("".join(w))
    ch = {w: F(rng.randint(1, 9), weight) for w in sorted(words)}
    ch["I" * N] = 1 - sum(ch.values())
    return ch


def bond(N, a, b, xx, yy=None, zz=None):
    return [("turn", pair(N, a, b, c), t) for c, t in (("X", xx), ("Y", yy or xx), ("Z", zz)) if t]


def times(steps, words):
    """The product over the Pauli channels in `steps` of their numbers on `words`."""
    p = F(1)
    for s in steps:
        if s[0] == "pauli":
            for g in words:
                p *= eigenvalue(s[1], g)
    return p


def part_exact():
    rng = random.Random(4)
    print("PART exact. Rational numbers, full density matrices; every 'of' below counts equalities, no tolerance.")

    def law0(N, n, field=False):
        st, f = [], F(1)
        for _ in range(n):
            for a in range(N):
                for b in range(a + 1, N):
                    if rng.random() < .7:
                        st += bond(N, a, b, circle(rng), circle(rng), circle(rng))
                        st.append(("pauli", random_pauli_channel(rng, N, (a, b), 100)))
            for a in range(N):
                for kind in ("light", "decay", "heat"):
                    k = F(rng.randint(70, 99), 100)
                    st.append((kind, a, k)); f *= k
                if field:
                    st.append(("turn", single(N, a, "Z"), (F(40, 41), F(9, 41))))
        rho = [[Gr(F(1, 2 ** N)) for _ in range(2 ** N)] for _ in range(2 ** N)]
        return expect(run(rho, st, N), N, "X" * N), f * times(st, ["X" * N])

    ok = tot = 0
    for N, n in ((2, 3), (3, 2), (3, 3), (4, 1)):
        for _ in range(4):
            v, want = law0(N, n)
            ok += v.i == 0 and v.r == want
            tot += 1
    print(f"  the string: <X...X> = product of its factors: {ok} of {tot} random circuits, 2 to 4 seats, random graphs, XX, YY and ZZ"
          " at unequal angles, a random two-seat Pauli channel after every bond, Z light, decay and heating at every seat")
    assert ok == tot == 16
    red = [float(v.r / w) for v, w in (law0(3, 2, True) for _ in range(4))]
    print("    control, a field along Z at every seat (angle 0.44 per step): <X...X> / product =", " ".join(f"{x:.3f}" for x in red))
    assert all(abs(x - 1) > .05 for x in red)

    def law1(N, n, zz=False, decay=True, flip=False, graph=False):
        st, prod = [], F(1)
        for _ in range(n):
            order = [(a, b) for a in range(N) for b in range(a + 1, N) if graph or b == a + 1]; rng.shuffle(order)
            for a, b in order:
                st += bond(N, a, b, circle(rng), None, circle(rng) if zz else None)
            for a in range(N):
                f, k = F(rng.randint(70, 99), 100), F(rng.randint(70, 99), 100) if decay else F(1)
                st += [("turn", single(N, a, "Z"), circle(rng)), ("light", a, f), ("decay", a, k)]
                prod *= f * k
                if flip:
                    st.append(("pauli", {"I" * N: F(49, 50), single(N, a, "X"): F(1, 50)}))
        return st, prod

    ok = tot = 0
    for N, n in ((2, 3), (3, 2), (3, 3), (4, 2)):
        for zz in (False, True):
            for _ in range(3):
                st, prod = law1(N, n, zz, graph=zz)
                ok += det(first_matrix(N, st)).sq() == prod ** 2
                tot += 1
    print(f"  the volume: |det M|^2 = (product of the fading factors of all seats and steps)^2: {ok} of {tot} random circuits,"
          " 2 to 4 seats, XX+YY bonds in random order, on a line and, with ZZ phases, between all pairs; fields along Z, Z light and decay at unequal strengths")
    assert ok == tot == 24
    red = [float(det(first_matrix(3, st)).sq()) ** .5 / float(p) for st, p in (law1(3, 2, flip=True) for _ in range(4))]
    st, p = law1(3, 2, flip=True)
    rest = det(first_matrix(3, [q for q in st if q[0] != "turn"])).sq() == p ** 2
    print("    control, 2 % X flips added after every seat: |det M| / product =", " ".join(f"{x:.3f}" for x in red), "| the same flips without any turn: product met exactly:", rest)
    assert rest
    assert all(abs(x - 1) > .05 for x in red)

    ok = tot = 0
    for N, n in ((2, 3), (3, 2), (3, 3), (4, 1)):
        for _ in range(4):
            st = []
            for _ in range(n):
                for b in range(N - 1):
                    for c in "XY":
                        st += [("turn", pair(N, b, b + 1, c), circle(rng)), ("pauli", random_pauli_channel(rng, N, (b, b + 1), 100))]
                st += [("turn", single(N, a, "Z"), circle(rng)) for a in range(N)]
            D = det(second_matrix(N, st))
            ok += D.i == 0 and D.r == times(st, strings(N))
            tot += 1
    print(f"  the 2N strings: det K = product of their factors: {ok} of {tot} random circuits, 2 to 4 seats in a line, XX and YY at"
          " unequal angles, a random two-seat Pauli channel after each of them, fields along Z")
    assert ok == tot == 16

    N = 4
    for c, want in (("Z", [2, 2, 2, 2]), ("X", [7, 5, 3, 1]), ("Y", [7, 5, 3, 1])):
        got = [sum(anticommute(single(N, a, c), g) for g in strings(N)) for a in range(N)]
        assert got == want
        print(f"    N = 4, one {c} flip at seat 1, 2, 3, 4 shrinks {got} of the 8 strings")

    N, an, zz = 3, (F(4, 5), F(3, 5)), (F(40, 41), F(9, 41))
    def body(zzph, ring, c, p, yy=None):
        st = []
        for _ in range(3):
            for b in range(N - 1):
                st += bond(N, b, b + 1, an, yy, zzph)
            if ring:
                st += bond(N, N - 1, 0, an, yy)
            st += [("pauli", {"I" * N: 1 - p, single(N, a, c): p}) for a in range(N)]
        return st
    x, z, un = ("X", F(3, 50)), ("Z", F(1, 50)), (F(3, 5), F(4, 5))
    for name, st, holds in (("open line, 6 % X flips", body(None, False, *x), True), ("ZZ phase, 2 % Z flips", body(zz, False, *z), True),
                            ("ZZ phase, 6 % X flips", body(zz, False, *x), False), ("ring bond, 2 % Z flips", body(None, True, *z), True),
                            ("ring bond, 6 % X flips", body(None, True, *x), False), ("XX and YY unequal, open line, 6 % X flips", body(None, False, *x, un), True),
                            ("XX and YY unequal, ZZ phase, 2 % Z flips", body(zz, False, *z, un), False), ("XX and YY unequal, ZZ phase, no flips", body(zz, False, "Z", F(0), un), False),
                            ("XX and YY unequal, ring bond, 2 % Z flips", body(None, True, *z, un), False), ("XX and YY unequal, ring bond, no flips", body(None, True, "Z", F(0), un), False)):
        q = det(second_matrix(N, st)).r / times(st, strings(N))
        print(f"    det K / product, N = 3, three steps, {name}: {'1' if q == 1 else f'{float(q):.4f}'}")
        assert (q == 1) == holds
    k = F(9, 10)
    st = bond(3, 0, 1, an) + bond(3, 1, 2, an) + [("decay", a, k) for a in range(3)]
    D = det(second_matrix(3, st)).r
    print(f"    decay not turned into a Pauli channel, N = 3, one step, coherence factor k = 9/10 at every seat: det K = k^6: {D == k ** 6}"
          f"; the Pauli channel with the same X, Y, Z factors gives k^18: {float(k ** 18):.4f} against {float(D):.4f}")
    assert D == k ** 6
    st, prod = law1(3, 3, decay=False)
    a, b = det(first_matrix(3, st)).sq(), det(second_matrix(3, st))
    print(f"    Z light alone: det K = |det M|^2: {b.i == 0 and b.r == a}")
    assert b.i == 0 and b.r == a


# --------------------------------------------------------------------------------------------------- the imitated chip
N, d = 5, 32
P1 = [np.eye(2, dtype=complex), np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1. + 0j, -1])]
P2 = [np.kron(a, b) for a in P1 for b in P1]
CX = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], complex)     # control is the first seat
bits = np.array([[x >> a & 1 for a in range(N)] for x in range(d)])
sign = 1 - 2 * bits
differ = bits[:, None, :] != bits[None, :, :]


def expi(A):
    w, V = np.linalg.eigh(A)
    return (V * np.exp(-1j * w)) @ V.conj().T


def RX(t): return expi(t / 2 * P1[1])
def RZ(t): return expi(t / 2 * P1[3])


def op(rho, U, qs):
    """U rho U^dagger, U on the seats qs; rho has a batch axis in front."""
    B, k = rho.shape[0], len(qs)
    t = rho.reshape([B] + [2] * (2 * N))
    for V, off in ((U, 0), (U.conj(), N)):
        ax = [1 + off + N - 1 - q for q in qs]
        t = np.moveaxis(np.tensordot(V.reshape([2] * (2 * k)), t, (list(range(k, 2 * k)), ax)), list(range(k)), ax)
    return t.reshape(B, d, d)


def depolarize(rho, qs, lam):
    if lam == 0:
        return rho
    t = rho.reshape([rho.shape[0]] + [2] * (2 * N))
    lab = list("zabcdefghij"); tr = lab[:]
    for q in qs:
        tr[1 + N + N - 1 - q] = tr[1 + N - 1 - q]
    gone = {1 + o + N - 1 - q for q in qs for o in (0, N)}
    red = "".join(c for m, c in enumerate(lab) if m not in gone)
    eyes = ",".join(lab[1 + N - 1 - q] + lab[1 + N + N - 1 - q] for q in qs)
    full = np.einsum(red + "," + eyes + "->" + "".join(lab), np.einsum("".join(tr) + "->" + red, t), *([np.eye(2) / 2] * len(qs)))
    return ((1 - lam) * t + lam * full).reshape(rho.shape)


def fade(rho, ex): return rho * np.exp(-(differ * ex).sum(-1))


def idle(rho, t, W):
    """T1 decay, the rest of T2 as Z light, the neighbours' ZZ phase and a detuning, for the time t in microseconds."""
    if t == 0:
        return rho
    for a in range(N):
        p = 1 - np.exp(-t / W["T1"][a]); b = bits[:, a]
        out = rho * (np.sqrt(1 - p) ** (b[:, None] + b[None, :]))
        i1 = np.where(b == 1)[0]; i0 = i1 ^ (1 << a)
        out[:, i0[:, None], i0[None, :]] += p * rho[:, i1[:, None], i1[None, :]]
        rho = out
    rho = fade(rho, t * (1 / W["T2"] - .5 / W["T1"]))
    ph = t * (W["zz"] * sum(sign[:, a] * sign[:, a + 1] for a in range(N - 1)) + bits @ W["detuning"])
    return rho * np.exp(-1j * (ph[:, None] - ph[None, :]))


KINDS = ("Z light and decay only", "Z light and decay only, angle light", "random gate errors only", "tilts only",
         "chip", "chip, angle light", "chip, slow light")


def chip(kind):
    """One drawn chip, whole or with one kind of error only."""
    assert kind in KINDS
    r = np.random.default_rng(1)
    def tilt(): return expi(sum(r.normal(0, .01) * p for p in P2) / 2)
    over, e0, e1 = r.normal(0, .03, N - 1), r.uniform(.004, .02, N), r.uniform(.01, .05, N)
    bad = [(tilt(), tilt()) for _ in range(N - 1)]
    W = dict(T1=np.full(N, 1e9), T2=np.full(N, 1e9), lam=np.zeros(N - 1), lam1=0., kappa=0., over=np.zeros(N - 1), zz=0.,
             layer=.25, e0=np.zeros(N), e1=np.zeros(N), bad=[(np.eye(4), np.eye(4))] * (N - 1), detuning=np.zeros(N), spread=0.)
    if kind.startswith(("chip", "Z light")):     # the five qubits of the April 2026 chain on ibm_kingston, data/ibm_chain_gamma0_april2026
        W["T1"], W["T2"] = np.array([344., 387, 303, 323, 315]), np.array([319., 508, 397, 297, 248])
    if kind.startswith(("chip", "random")):
        W["lam"], W["lam1"] = np.array([.0025, .0035, .002, .003]), 4e-4
    if kind.startswith(("chip", "tilts")):
        W["bad"] = bad
    if kind.startswith("chip"):
        W["over"], W["zz"], W["e0"], W["e1"] = over, .01, e0, e1
    if kind.endswith("angle light"):
        W["kappa"] = .004
    if kind.endswith("slow light"):
        W["spread"] = .05        # rad per us, drawn once per sequence and seat
    return W


VV = np.kron(RX(np.pi / 2), RX(np.pi / 2))


def two_seat_gate(rho, U, bad, b, W, rng, commuting):
    """bad·U on seats b, b+1, then depolarizing. rng draws the Pauli in front; `commuting` keeps to the ones that commute with U."""
    q = (b, b + 1)
    if rng is None:
        return depolarize(op(rho, bad @ U, q), q, W["lam"][b])
    ps = [p for p in P2 if not commuting or np.allclose(p @ U, U @ p)]
    p = ps[rng.integers(len(ps))]
    return op(depolarize(op(op(rho, p, q), bad @ U, q), q, W["lam"][b]), (U @ p @ U.conj().T).conj().T, q)


def step(rho, th, wait, W, rng=None, native=False):
    for layer in ((0, 2), (1, 3)):
        for b in layer:
            q, t = (b, b + 1), th * (1 + W["over"][b])
            if native:
                for G, bad in ((np.kron(P1[1], P1[1]), W["bad"][b][0]), (np.kron(P1[2], P1[2]), W["bad"][b][1])):
                    rho = two_seat_gate(rho, expi(t / 2 * G), bad, b, W, rng, True)
            else:                      # RX(pi/2) on both turns YY into ZZ; CX turns XX, ZZ into XI, IZ
                rho = two_seat_gate(op(rho, VV, q), CX, W["bad"][b][0], b, W, rng, False)
                rho = op(rho, np.kron(RX(t), RZ(t)), q)
                for a in q:
                    rho = depolarize(rho, (a,), W["lam1"])
                rho = op(two_seat_gate(rho, CX, W["bad"][b][1], b, W, rng, False), VV.conj().T, q)
            for a in q:
                rho = depolarize(rho, (a,), W["lam1"])
            ex = np.zeros(N); ex[[b, b + 1]] = W["kappa"] * abs(th)
            rho = fade(rho, ex)
        rho = pause(rho, W["layer"], W, rng)
    return pause(rho, wait, W, rng)


def pause(rho, t, W, rng):
    if rng is None or t == 0:
        return idle(rho, t, W)
    Q = np.eye(1)
    for a in range(N):
        Q = np.kron(P1[rng.integers(4)], Q)
    return Q.conj().T @ idle(Q @ rho @ Q.conj().T, t, W) @ Q


def starts(phases):
    out = []
    for l in range(N):
        for ph in phases:
            v = np.zeros(d, complex); v[0], v[1 << l] = 2 ** -.5, ph * 2 ** -.5
            out.append(np.outer(v, v.conj()))
    return np.array(out)


TO_Z = {"X": np.array([[1, 1], [1, -1]]) / 2 ** .5, "Y": np.array([[1, -1j], [1, 1j]]) / 2 ** .5, "Z": np.eye(2)}


def outcomes(rho, letters, W, flips=None):
    """Probabilities of the 32 outcomes in the given letter basis, readout errors in; `flips`: seats flipped before and undone after."""
    for a, c in enumerate(letters):
        if c != "Z":
            rho = op(rho, TO_Z[c], (a,))
    p = np.real(np.einsum("bii->bi", rho)).reshape([-1] + [2] * N)
    for a in range(N):
        A = np.array([[1 - W["e0"][a], W["e1"][a]], [W["e0"][a], 1 - W["e1"][a]]])
        if flips is not None and flips[a]:
            A = A[::-1, ::-1]
        p = np.moveaxis(np.tensordot(A, p, (1, 1 + N - 1 - a)), 0, 1 + N - 1 - a)
    p = np.clip(p.reshape(-1, d), 0, None)
    return p / p.sum(1, keepdims=True)


SETTINGS = [(.2, 0.), (.5, 0.), (.9, 0.), (.5, 3.)]           # bond angle, extra wait per step in microseconds


def fit(y, w, depths): return -np.linalg.lstsq(np.c_[np.ones(len(depths)), depths] * w[:, None], y * w, rcond=None)[0][1]


# ------------------------------------------------------------------------------------------------------------- the string
def per_angle(r, k): return (r[2][k] - r[0][k]) / .7


def string_job(a):
    kind, th, wait, seed, native = a
    W, depths, R, rng = chip(kind), [0, 5, 10, 15, 20], 150, np.random.default_rng(seed)
    v, parity = np.zeros((R, len(depths))), sign.prod(1)
    for r in range(R):
        rho = np.full((1, d, d), 1 / d, complex)
        W["detuning"] = rng.normal(0, W["spread"], N)
        for n in range(depths[-1] + 1):
            if n in depths:
                v[r, depths.index(n)] = outcomes(rho, "X" * N, W, rng.integers(0, 2, N))[0] @ parity
            if n < depths[-1]:
                rho = step(rho, th, wait, W, rng, native)

    def pick(m): return np.take_along_axis(v, rng.integers(0, R, (m, len(depths))), 0)
    Y = np.array([np.log((2 * rng.binomial(500, np.clip((1 + pick(20)) / 2, 0, 1)) / 500 - 1).mean(0)) for _ in range(400)])
    w = 1 / Y.std(0); sl = [fit(y, w, depths) for y in Y]
    again = [fit(np.log(pick(R).mean(0)), w, depths) for _ in range(100)]
    y = np.log(v.mean(0))
    return fit(y, w, depths), np.mean(sl), np.std(sl), np.std(again), np.exp(y[0]), np.exp(y[-1])


def readout_job(a):
    """Z light and decay only, the chip's readout errors, no random Paulis in the circuit; the readout as it is, or its mean over all 32 flips."""
    th, flipped = a
    W, C, depths, y, rho = chip("Z light and decay only"), chip("chip"), [0, 5, 10, 15, 20], [], np.full((1, d, d), 1 / d, complex)
    W["e0"], W["e1"] = C["e0"], C["e1"]
    for n in range(depths[-1] + 1):
        if n in depths:
            y.append(np.log(np.mean([outcomes(rho, "X" * N, W, f)[0] @ sign.prod(1) for f in (bits if flipped else [bits[0]])])))
        rho = step(rho, th, 0., W)
    return fit(np.array(y), np.ones(5), depths)


def part_string(pool):
    print("PART string. Five seats in |+>, <X X X X X> read; a random Pauli drawn around every two-seat gate, every pause and the readout;"
          " depths 0, 5, 10, 15, 20; 'per step': the mean over 150 drawn sequences, no shot noise; one experiment: at every setting and"
          " depth 20 sequences of 500 shots, 400 circuits and 200000 shots for the four settings")
    slow = [(.5, 0.), (.5, 1.5), (.5, 3.)]
    jobs = [(k, th, w, 500 + 10 * i + j, nat) for i, (k, nat) in enumerate((("chip", False), ("chip, angle light", False),
            ("chip", True), ("chip, angle light", True))) for j, (th, w) in enumerate(SETTINGS)]
    jobs += [(k, th, w, 600 + 10 * i + j, False) for i, k in enumerate(("chip", "chip, slow light")) for j, (th, w) in enumerate(slow)]
    res = pool.map(string_job, jobs, 1)
    for i in range(4):
        kind, native, r = jobs[4 * i][0], jobs[4 * i][4], res[4 * i:4 * i + 4]
        W = chip(kind)
        print(f"  {kind}, bond from {'gates whose angle sits in the pulse' if native else 'two CX'}: put in {8 * W['kappa']:.4f} per unit of angle")
        for (th, w), (s, m, sd, sq, y0, y1) in zip(SETTINGS, r):
            print(f"    angle {th}, wait {w}: per step {s:.4f} +- {sq:.4f}; the signal falls from {y0:.2f} to {y1:.2f}; one experiment {m:.4f} +- {sd:.4f}")
        er = np.hypot(r[2][2], r[0][2])
        print(f"    read: {per_angle(r, 0):+.4f} +- {np.hypot(r[2][3], r[0][3]) / .7:.4f} per unit of angle; one experiment {per_angle(r, 1):+.4f} +- {er / .7:.4f};"
              f" three times the scatter of the difference between the angles 0.9 and 0.2 is {100 * 3 * er / r[0][0]:.0f} % of the smaller reading")
        print(f"    read: {(r[3][0] - r[1][0]) / 3:.4f} +- {np.hypot(r[3][3], r[1][3]) / 3:.4f} per us of waiting; the sum of 1/T2 is {np.sum(1 / W['T2']):.4f}")
    for i, k in enumerate(("chip", "chip, slow light")):
        r, sp = res[16 + 3 * i:19 + 3 * i], chip(k)["spread"]
        print(f"  {k} (a detuning of spread {sp} rad/us, kept for a run), angle 0.5: waits 0, 1.5, 3 us: per step", " ".join(f"{x[0]:.4f}" for x in r),
              f"| per us from 0 to 1.5: {(r[1][0] - r[0][0]) / 1.5:.4f}, from 1.5 to 3: {(r[2][0] - r[1][0]) / 1.5:.4f}"
              f" +- {np.hypot(r[2][3], r[1][3]) / 1.5:.4f}; sum of 1/T2 plus N s^2 (t1 + t2)/2: {np.sum(1 / chip(k)['T2']) + N * sp ** 2 * .75:.4f}, {np.sum(1 / chip(k)['T2']) + N * sp ** 2 * 2.25:.4f}")
    r = pool.map(readout_job, [(t, f) for f in (False, True) for t in (.2, .5, .9)], 1)
    print("  Z light and decay only, with the chip's readout errors, slopes at angle 0.2, 0.5, 0.9: read as it is", " ".join(f"{x:.5f}" for x in r[:3]),
          "| a random flip before the readout", " ".join(f"{x:.5f}" for x in r[3:]), f"| put in {np.sum(1 / chip('chip')['T2']) / 2:.5f}")


# ------------------------------------------------------------------------------------------------------------- the volume
def volume_job(a):
    kind, th, wait, seed = a
    W, depths, shots, rng = chip(kind), [0, 5, 10, 15, 20, 30], 1000, np.random.default_rng(seed)
    rho, pr = starts((1, -1)), []
    for n in range(depths[-1] + 1):
        if n in depths:
            pr.append([outcomes(rho, c * N, W) for c in "XY"])
        if n < depths[-1]:
            rho = step(rho, th, wait, W)

    def volume(e):
        z = e[0] + 1j * e[1]
        return np.linalg.slogdet((z[0::2] - z[1::2]).T / 2)[1]
    y = np.array([volume([p @ sign for p in q]) for q in pr])
    Y = np.array([[volume([rng.multinomial(shots, p) / shots @ sign for p in q]) for q in pr] for _ in range(200)])
    one = np.ones(len(depths)); s = fit(y, one, depths)
    line = np.polyval(np.polyfit(depths, y, 1), depths)
    sl = [fit(v, 1 / Y.std(0), depths) for v in Y]
    return s, np.abs(y - line).max(), np.mean(sl), np.std(sl)


def part_volume(pool):
    print("PART volume. Five seats, bonds built from two CX; starts |+> and |-> at one seat, <X_j>, <Y_j> of all seats; no random Paulis;"
          " depths 0, 5, 10, 15, 20, 30; 1000 shots per circuit")
    kinds = KINDS[:6]
    res = pool.map(volume_job, [(k, th, w, 100 + 10 * i + j) for i, k in enumerate(kinds) for j, (th, w) in enumerate(SETTINGS)], 1)
    for i, k in enumerate(kinds):
        W, r = chip(k), res[4 * i:4 * i + 4]
        o = float(np.sum(1 / W["T2"])) if W["T2"][0] < 1e8 else 0.
        print(f"  {k}: put in {o:.5f} per us of waiting, {8 * W['kappa']:.4f} per unit of angle")
        for (th, w), (s, bend, m, sd) in zip(SETTINGS, r):
            print(f"    angle {th}, wait {w}: per step {s:.5f}, largest distance from a straight line {bend:.1e}; with shots {m:.4f} +- {sd:.4f}")
        print(f"    read without shot noise: {(r[3][0] - r[1][0]) / 3:.5f} per us, {(r[2][0] - r[0][0]) / .7:+.4f} per unit of angle"
              f"; with shots {(r[2][2] - r[0][2]) / .7:+.4f} +- {np.hypot(r[2][3], r[0][3]) / .7:.4f} per unit of angle")


# ----------------------------------------------------------------------------------------------------------- the 2N strings
def strings_job(a):
    kind, th, wait, seed, native = a
    W, depths, R, rng = chip(kind), [0, 4, 8, 12, 18], 60, np.random.default_rng(seed)
    letters = ["Z" * j + c + "Z" * (N - 1 - j) for j in range(N) for c in "XY"]
    parity = [sign[:, :j + 1].prod(1) for j in range(N) for _ in "XY"]
    pr = np.zeros((R, len(depths), 2 * N, 2 * N))
    for r in range(R):
        rho = starts((1, 1j))
        for n in range(depths[-1] + 1):
            if n in depths:
                f = rng.integers(0, 2, (2 * N, N))
                pr[r, depths.index(n)] = [(1 + outcomes(rho, letters[s], W, f[s]) @ parity[s]) / 2 for s in range(2 * N)]
            if n < depths[-1]:
                rho = step(rho, th, wait, W, rng, native)

    def volume(p): return np.array([np.linalg.slogdet(2 * k - 1)[1] for k in p])
    Y = np.array([volume(rng.binomial(25, np.clip(pr[rng.integers(0, R, 20)], 0, 1)).mean(0) / 25) for _ in range(200)])
    w = 1 / Y.std(0); sl = [fit(v, w, depths) for v in Y]
    again = [fit(volume(pr[rng.integers(0, R, R)].mean(0)), w, depths) for _ in range(100)]
    return fit(volume(pr.mean(0)), w, depths), np.mean(sl), np.std(sl), np.std(again)


def table(pool, native, kinds, settings, seed):
    res = pool.map(strings_job, [(k, th, w, seed + 10 * i + j, native) for i, k in enumerate(kinds) for j, (th, w) in enumerate(settings)], 1)
    for i, k in enumerate(kinds):
        W, r = chip(k), res[len(settings) * i:len(settings) * (i + 1)]
        print(f"  {k}: put in {16 * W['kappa']:.4f} per unit of angle")
        for (th, w), (s, m, sd, sq) in zip(settings, r):
            print(f"    angle {th}, wait {w}: per step {s:.4f} +- {sq:.4f}; one experiment {m:.4f} +- {sd:.4f}")
        er = np.hypot(r[2][2], r[0][2])
        print(f"    read: {(r[2][0] - r[0][0]) / .7:+.4f} +- {np.hypot(r[2][3], r[0][3]) / .7:.4f} per unit of angle; one experiment {(r[2][1] - r[0][1]) / .7:+.4f} +- {er / .7:.4f};"
              f" three times the scatter of the difference between the angles 0.9 and 0.2 is {100 * 3 * er / r[0][0]:.0f} % of the smaller reading")
        if len(settings) > 3:
            o = 2 * np.sum(1 / W["T2"]) + sum(2 * (N - 1 - a) / W["T1"][a] for a in range(N))
            z = 16 * -np.log(1 - 2 * np.sin(3 * W["zz"]) ** 2) / 3
            print(f"    read: {(r[3][0] - r[1][0]) / 3:.4f} per us of waiting; put in {o:.4f} from T1 and T2 and {z:.4f} from the ZZ phase over 3 us")


def part_strings(pool):
    print("PART strings. The same chips; the 2N strings; a random Pauli drawn around every CX, every pause and every readout;"
          " depths 0, 4, 8, 12, 18; 'per step': the mean over 60 drawn sequences, no shot noise; one experiment: 20 sequences, 25 shots each,"
          " 40000 circuits and 1000000 shots for the four settings")
    table(pool, False, ["chip", "chip, angle light"], SETTINGS, 200)


    print("  The same with bonds exp(-i th/2 XX) exp(-i th/2 YY) whose angle sits in the pulse;"
          " only the eight Paulis that commute with the gate are drawn around it")
    table(pool, True, ["chip", "chip, angle light"], SETTINGS[:3], 300)


# ------------------------------------------------------------------------------------------------------------- slow light
def hopping(m, th): return expi(th * (np.diag(np.ones(m - 1), 1) + np.diag(np.ones(m - 1), -1)))


def returns(U, n, C=None, lasts=lambda m: 1.):
    """Sum over seats j, l and steps t, t' = 1..n of C_jl lasts(t-t') |<j|U^(t-t')|l>|^2; C = 1 when the seats are independent."""
    C, P, tot = np.eye(len(U)) if C is None else C, np.eye(len(U), dtype=complex), 0.
    for m in range(n):
        tot += (2 if m else 1) * (n - m) * lasts(m) * (C * abs(P) ** 2).sum()
        P = U @ P
    return tot


def zz_memory(U, n):
    """Sum over seats j and steps t, t' = 1..n of Re <Z_j(t) Z_j(t')> in |+...+>, U a unitary on all 32 states."""
    psi, back, tot = np.full(d, d ** -.5, complex), np.eye(d), np.zeros((d, N), complex)
    for _ in range(n):
        psi, back = U @ psi, back @ U.conj().T
        tot += back @ (sign * psi[:, None])
    return float((abs(tot) ** 2).sum())


def hopping_all(th):
    """The same chain on all 32 states."""
    H, x = np.zeros((d, d)), np.arange(d)
    for b in range(N - 1):
        hop = np.isin(x & 3 << b, (1 << b, 2 << b))
        H[x[hop] ^ 3 << b, x[hop]] = 1
    return expi(th * H)


def phases(rng, dl, s, mode):
    return dl if mode == "kept" else rng.normal(0, s, dl.shape) if mode == "new" else dl * rng.choice([-1, 1], dl.shape)


def slow_string_job(a):
    """<X...X> on state vectors, started in |+> at every seat."""
    th, s, mode, seed = a
    depths, R, rng = [0, 4, 8, 12, 18], 20000, np.random.default_rng(seed)
    U, psi, dl, y = hopping_all(th), np.full((R, d), d ** -.5, complex), rng.normal(0, s, (R, N)), []
    for n in range(depths[-1] + 1):
        if n in depths:
            X = np.real((psi.conj() * psi[:, ::-1]).sum(1))
            if X.mean() < 4 * X.std() / R ** .5:
                return None                     # the signal is lost in the scatter of the runs
            y.append(np.log(X.mean()))
        psi = (psi @ U.T) * np.exp(1j * (phases(rng, dl, s, mode) @ bits.T))
    return fit(np.array(y), np.ones(5), depths)


def slow_job(a):
    th, s, mode, seed = a
    depths, R, rng = [0, 4, 8, 12, 18], 40000, np.random.default_rng(seed)
    U = hopping(N, th)
    K, dl, y = np.tile(np.eye(N, dtype=complex), (R, 1, 1)), rng.normal(0, s, (R, N)), []
    for n in range(depths[-1] + 1):
        if n in depths:
            y.append(np.linalg.slogdet(K.mean(0))[1])
        K = np.exp(1j * phases(rng, dl, s, mode))[:, :, None] * (U @ K)
    return fit(np.array(y), np.ones(5), depths), np.abs(np.array(y) - np.polyval(np.polyfit(depths, y, 1), depths)).max()


def shared_job(a):
    """A phase new at every step, shared by two seats; string on state vectors, volume in the one-excitation picture, no random Paulis."""
    th, sg = a
    R, rng, U, u = 20000, np.random.default_rng(700 + sg), hopping_all(th), hopping(N, th)
    psi, K = np.full((R, d), d ** -.5, complex), np.tile(np.eye(N, dtype=complex), (R, 1, 1))
    for _ in range(18):
        dl = rng.normal(0, .2, (R, 1)) * np.array([0, 1, sg, 0, 0])
        psi, K = (psi @ U.T) * np.exp(1j * (dl @ bits.T)), np.exp(1j * dl)[:, :, None] * (u @ K)
    return -np.log(np.mean(np.real((psi.conj() * psi[:, ::-1]).sum(1)))), -np.linalg.slogdet(K.mean(0))[1]


def kept_job(a):
    """Light kept for a run, each seat its own, normal with spread s: string and volume averaged by quadrature over the five phases, no drawing."""
    th, s, q = a
    x, w = np.polynomial.hermite_e.hermegauss(q)
    grid = np.array(np.meshgrid(*[x] * N, indexing="ij")).reshape(N, -1).T
    W = np.prod(np.array(np.meshgrid(*[w / w.sum()] * N, indexing="ij")).reshape(N, -1), 0)
    keep = grid[:, 0] >= 0                                          # d and -d give complex conjugate tables and equal strings
    grid, W = s * grid[keep], (W * np.where(grid[:, 0] > 0, 2, 1))[keep]
    depths, U, u = [0, 4, 8, 12, 18], hopping_all(th), hopping(N, th)
    flip = np.diag((-1.) ** np.arange(N))                           # conj(u) = flip u flip
    X, M = np.zeros(5), np.zeros((5, N, N), complex)
    for part in np.array_split(np.arange(len(W)), max(1, len(W) // 20000)):
        g, wt = grid[part], W[part]
        psi, K = np.full((len(g), d), d ** -.5, complex), np.tile(np.eye(N, dtype=complex), (len(g), 1, 1))
        pp, pk = np.exp(1j * (g @ bits.T)), np.exp(1j * g)[:, :, None]
        for n in range(depths[-1] + 1):
            if n in depths:
                i = depths.index(n)
                X[i] += wt @ np.real((psi.conj() * psi[:, ::-1]).sum(1))
                T = np.tensordot(wt, K, 1)
                M[i] += (T + flip @ T.conj() @ flip) / 2
            psi, K = (psi @ U.T) * pp, pk * (u @ K)
    return fit(np.log(X), np.ones(5), depths), fit(np.array([np.linalg.slogdet(m)[1] for m in M]), np.ones(5), depths)


def forgetting_job(a):
    """Loss of the volume per step between steps 40 and 80 under normal phases with C(m) = 0.01 exp(-m/5), each seat its own."""
    th, seed = a
    R, rng, u, q = 40000, np.random.default_rng(seed), hopping(N, th), np.exp(-1 / 5)
    K, dl, y = np.tile(np.eye(N, dtype=complex), (R, 1, 1)), rng.normal(0, .1, (R, N)), {}
    for n in range(1, 81):
        K = np.exp(1j * dl)[:, :, None] * (u @ K)
        dl = q * dl + np.sqrt(1 - q * q) * rng.normal(0, .1, (R, N))
        if n in (40, 80):
            y[n] = np.linalg.slogdet(K.mean(0))[1]
    return (y[40] - y[80]) / 40


def forgetting_string_job(th):
    """Loss of the string after 40 steps under normal phases with C(m) = 0.01 exp(-m/5), each seat its own: 40000 drawn runs, its scatter, and the formula."""
    R, rng, U, q, n = 40000, np.random.default_rng(int(950 + 10 * th)), hopping_all(th), np.exp(-1 / 5), 40
    psi, dl = np.full((R, d), d ** -.5, complex), rng.normal(0, .1, (R, N))
    one, back, v = np.full(d, d ** -.5, complex), np.eye(d), []
    for _ in range(n):
        psi = (psi @ U.T) * np.exp(1j * (dl @ bits.T))
        dl = q * dl + np.sqrt(1 - q * q) * rng.normal(0, .1, (R, N))
        one, back = U @ one, back @ U.conj().T
        v.append(back @ (sign * one[:, None]))
    X, v = np.real((psi.conj() * psi[:, ::-1]).sum(1)), np.array(v).reshape(n, -1)
    m = np.arange(n)
    return -np.log(X.mean()), X.std() / R ** .5 / X.mean(), .005 * (q ** abs(m[:, None] - m) * (v.conj() @ v.T).real).sum()


def lorentz_string_job(th):
    """Loss of the string after 18 steps under offsets that follow a Lorentz curve of width 0.02, each seat its own, kept for a run: 40000 drawn runs."""
    R, rng, U = 40000, np.random.default_rng(int(970 + 10 * th)), hopping_all(th)
    p, psi = np.exp(.02j * (np.tan(np.pi * (rng.random((R, N)) - .5)) @ bits.T)), np.full((R, d), d ** -.5, complex)
    for _ in range(18):
        psi = (psi @ U.T) * p
    X = np.real((psi.conj() * psi[:, ::-1]).sum(1))
    return -np.log(X.mean()), X.std() / R ** .5 / X.mean()


def second_order():
    """Both second-order formulas against averages taken by quadrature: 3 seats, 5 steps, phases d_j(t) = s sum_a B_a(t, j) x_a with a random B
    and three normal numbers x_a, so light that changes from step to step and is shared between seats; a random U commuting with XXX for the string,
    a random 3 x 3 unitary for the volume. The gap must close as s^2; with the seats of the return probability exchanged it must not."""
    rng, n = np.random.default_rng(2), 5
    b3 = np.array([[x >> a & 1 for a in range(3)] for x in range(8)])
    def word(w): return np.kron(np.kron(P1["IXYZ".index(w[0])], P1["IXYZ".index(w[1])]), P1["IXYZ".index(w[2])])
    U = expi(.6 * sum(rng.normal() * word(w) for w in ("XXI", "YYI", "ZZI", "IXX", "IYY", "IZZ", "YIZ", "ZIY", "XII", "IYZ")))
    A, B = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)), rng.normal(size=(n, 3, 3))
    u, C = expi(.4 * (A + A.conj().T)), np.einsum("tja,sla->tjsl", B, B)
    psi0, v = np.full(8, 8 ** -.5, complex), []
    P = [np.linalg.matrix_power(U, t + 1) for t in range(n)]
    for t in range(n):
        v.append(P[t].conj().T @ ((1 - 2 * b3) * (P[t] @ psi0)[:, None]))
    ret = [[abs(np.linalg.matrix_power(u if t >= q else u.conj().T, abs(t - q))) ** 2 for q in range(n)] for t in range(n)]
    by_z = sum((C[t, :, q] * (v[t].conj().T @ v[q]).real).sum() for t in range(n) for q in range(n)) / 2
    by_return, wrong = (sum((C[t, :, q] * (ret[t][q] if ok else ret[t][q].T)).sum() for t in range(n) for q in range(n)) / 2 for ok in (True, False))
    x, w = np.polynomial.hermite_e.hermegauss(15)
    X = np.array(np.meshgrid(x, x, x, indexing="ij")).reshape(3, -1).T
    Q = np.prod(np.array(np.meshgrid(w, w, w, indexing="ij")).reshape(3, -1), 0) / w.sum() ** 3
    got = []
    for s in (.04, .02, .01):
        psi, K = np.tile(psi0, (len(X), 1)), np.tile(np.eye(3, dtype=complex), (len(X), 1, 1))
        for t in range(n):
            dl = s * X @ B[t].T
            psi, K = (psi @ U.T) * np.exp(1j * (dl @ b3.T)), np.exp(1j * dl)[:, :, None] * (u @ K)
        got.append((-np.log(Q @ np.real((psi.conj() * psi[:, ::-1]).sum(1))) / s ** 2, -np.linalg.slogdet(np.tensordot(Q, K, 1))[1] / s ** 2))
    for name, k, want in (("string", 0, by_z), ("volume", 1, by_return)):
        g = [(q[k] - want) / s ** 2 for q, s in zip(got, (.04, .02, .01))]
        print(f"  the formula for the {name}, 3 seats, 5 steps, light that changes from step to step and is shared, random U: loss / s^2 = {want:.5f};"
              " (average by quadrature - formula) / s^4 at s = 0.04, 0.02, 0.01:", " ".join(f"{q:.3f}" for q in g))
        assert abs(g[1] / g[2] - 1) < .05 and abs(g[0] / g[2] - 1) < .1
    g = [(q[1] - wrong) / s ** 2 for q, s in zip(got, (.04, .02, .01))]
    print("    control, the volume with the two seats of the return probability exchanged:", " ".join(f"{q:.3f}" for q in g))
    assert abs(g[2] / g[0]) > 4


def limits():
    """Where the two second-order formulas stop, on averages worked out without drawing."""
    def normal(m, th, s, n, q):
        x, w = np.polynomial.hermite_e.hermegauss(q)
        g = np.array(np.meshgrid(*[x] * m, indexing="ij")).reshape(m, -1).T
        W = np.prod(np.array(np.meshgrid(*[w / w.sum()] * m, indexing="ij")).reshape(m, -1), 0)
        return -np.linalg.slogdet(np.tensordot(W, np.linalg.matrix_power(np.exp(1j * s * g)[:, :, None] * hopping(m, th), n), 1))[1]
    for m, th, s, n, q in ((2, .9, .01, 300, 60), (3, .9, .05, 60, 40), (2, .025, .05, 40, 80), (2, .025, .05, 60, 80)):
        got = normal(m, th, s, n, q)
        assert abs(got - normal(m, th, s, n, q + 10)) < 1e-9
        print(f"  the volume, normal offsets kept for a run, {m} seats, angle {th}, s = {s}, {n} steps: exact {got:.4f}, by the formula {s * s / 2 * returns(hopping(m, th), n):.4f}")
    print(f"  the volume, offsets of +0.02 or -0.02 kept for a run, two seats at rest, 78 steps: exact {-2 * np.log(abs(np.cos(78 * .02))):.4f}, by the formula {.02 ** 2 * 78 ** 2:.4f}")
    y = [-np.log(abs(np.linalg.det(sum(np.linalg.matrix_power(np.diag(np.cos([a, b])) @ hopping(2, t), 100) for a in (0, .3) for b in (0, .3)) / 4))) for t in (0, .2, .5)]
    print("  the volume, offsets of size 0 or 0.3 kept for a run with a random sign at every step (flat spectrum), two seats, 100 steps, angle 0, 0.2, 0.5: exact", " ".join(f"{v:.4f}" for v in y), "| by the formula 4.5000 at every angle")
    x, w = np.polynomial.hermite_e.hermegauss(60)
    print(f"  one normal phase common to all five seats, s = 0.1, kept for 18 steps: string {-np.log(w / w.sum() @ np.cos(1.8 * x) ** 5):.4f} at every angle, volume {5 * 1.8 ** 2 / 2:.4f}")
    for m in range(2, 10):
        _, V = np.linalg.eigh(np.diag(np.ones(m - 1), 1) + np.diag(np.ones(m - 1), -1))
        assert abs((V ** 4).sum() - (3 * m + m % 2) / (2 * (m + 1))) < 1e-12
    print("  the sum over seats and modes of |phi_k(j)|^4 is 3N/(2(N+1)) for even N and (3N+1)/(2(N+1)) for odd N: met for N = 2 to 9")


def part_slow(pool):
    print("PART slow. Every seat's phase per step is drawn with spread s; all bonds at once; no random Paulis but the signs named; depths 0, 4, 8, 12, 18."
          " The volume: the table averaged over 40000 runs in the one-excitation picture. The string: 20000 runs, state vectors")
    angles, modes = (0., .2, .5, .9), (("new", "drawn anew at every step"), ("kept", "kept for a whole run"), ("flipped", "kept, sign flipped at random at every step"))
    jobs = [(t, s, m, 400 + i) for i, (s, m, t) in enumerate((s, m, t) for s in (.05, .1) for m, _ in modes for t in angles)]
    res = iter(pool.map(slow_job, jobs, 1))
    by_string = iter(pool.map(slow_string_job, jobs, 1))
    depths = [0, 4, 8, 12, 18]
    print("  seats that pay as if at rest, the sum over seats and pairs of steps of the return probability, divided by n^2; independent seats, all bonds at once at angle 0.9")
    print("    N = 5, n = 1, 2, 4, 8, 18, 2000:", " ".join(f"{returns(hopping(5, .9), n) / n ** 2:.3f}" for n in (1, 2, 4, 8, 18, 2000)),
          "| n = 18, N = 10, 20, 40:", " ".join(f"{returns(hopping(m, .9), 18) / 324:.3f}" for m in (10, 20, 40)),
          f"| N = 5, n = 18, one phase common to all seats: {returns(hopping(5, .9), 18, np.ones((5, 5))) / 324:.3f}")
    def forget(m): return .01 * np.exp(-m / 5)
    def by_spectrum(t):
        w, V = np.linalg.eigh(t * (np.diag(np.ones(N - 1), 1) + np.diag(np.ones(N - 1), -1)))
        q = np.exp(-1 / 5)
        return ((.01 * (1 - q * q) / (1 - 2 * q * np.cos(w[:, None] - w) + q * q)) * ((V ** 2).T @ V ** 2)).sum() / 2
    by_time, by_level = [(returns(hopping(N, t), 4001, None, forget) - returns(hopping(N, t), 4000, None, forget)) / 2 for t in angles], [by_spectrum(t) for t in angles]
    assert np.allclose(by_time, by_level, rtol=1e-8)
    print("  light that forgets, C(m) = 0.01 exp(-m/5), long run, loss of the volume per step at angle 0, 0.2, 0.5, 0.9: by the return probability",
          " ".join(f"{v:.4f}" for v in by_time), "| by its spectrum at the differences of the chain's levels", " ".join(f"{v:.4f}" for v in by_level))
    def swing(m): return .0025 * np.cos(m)
    print("  light that swings, C(m) = 0.0025 cos(m), two seats, 18 steps, loss of the volume: at rest"
          f" {returns(np.eye(2), 18, None, swing) / 2:.4f}, at angle 0.5, where the two levels differ by 1: {returns(hopping(2, .5), 18, None, swing) / 2:.4f}")
    opposed = [returns(hopping(2, .5), n, np.array([[1, -1], [-1, 1]])) / 200 for n in range(1, 7)]
    x, w = np.polynomial.hermite_e.hermegauss(40)
    K, exact = np.tile(np.eye(2, dtype=complex), (40, 1, 1)), []
    for _ in range(6):
        K = np.exp(.1j * np.outer(x, [1, -1]))[:, :, None] * (hopping(2, .5) @ K)
        exact.append(-np.linalg.slogdet(np.tensordot(w / w.sum(), K, 1))[1])
    print("  kept for a run, s = 0.1, opposite at two seats, angle 0.5, loss of the volume after 1 to 6 steps: by the formula", " ".join(f"{x:.4f}" for x in opposed),
          "| averaged by quadrature", " ".join(f"{x:.4f}" for x in exact))
    second_order()
    limits()
    r = np.array(pool.map(forgetting_job, [(t, 900 + i) for i, t in enumerate(np.repeat(angles[1:], 8))], 1)).reshape(3, 8)
    print("  the same light that forgets, 8 times 40000 drawn runs, loss of the volume per step between steps 40 and 80, at angle 0.2, 0.5, 0.9:",
          " ".join(f"{x.mean():.4f} +- {x.std(ddof=1) / 8 ** .5:.4f}" for x in r))
    r = pool.map(forgetting_string_job, angles[1:], 1)
    print("  the same light, loss of the string after 40 steps at angle 0.2, 0.5, 0.9: 40000 drawn runs", " ".join(f"{a:.2f} +- {b:.2f}" for a, b, _ in r),
          "| by the formula", " ".join(f"{c:.2f}" for *_, c in r))
    r = pool.map(lorentz_string_job, angles, 1)
    print("  offsets on a Lorentz curve of width 0.02, each seat its own, kept for 18 steps, loss of the string at angle 0, 0.2, 0.5, 0.9:", " ".join(f"{a:.3f} +- {b:.3f}" for a, b in r),
          f"| of the volume, by e^(-gn) U^n: {N * .02 * 18:.2f} at every angle")
    print(f"  two seats at rest that share a phase new at every step, s = 0.2, 18 steps, loss of the string: exact {-np.log((1 + np.exp(-2 * 18 * .04)) / 2):.4f}, by the formula {18 * .04:.4f}")
    def fades(s, t, n):         # the mean of (cos^2(s x/4) cos(s t x))^n over a normal x, as its finite sum of Gaussians
        return sum(comb(2 * n, k) * comb(n, j) / 8 ** n * np.exp(-(s * ((n - k) / 2 + (n - 2 * j) * t)) ** 2 / 2) for k in range(2 * n + 1) for j in range(n + 1))
    for s in (.05, .1, .2):
        y = [N * fit(np.array([np.log(fades(s, t, n)) for n in (0, 5, 10, 15, 20)]), np.ones(5), [0, 5, 10, 15, 20]) for t in (0, 1.5, 3, 4.5, 6)]
        print(f"  the string with random flips, a detuning of spread {s} rad/us kept for a run and nothing else, waits 0, 1.5, 3, 4.5, 6 us, depths 0 to 20: per us from one wait to the next", " ".join(f"{(b - a) / 1.5:.4f}" for a, b in zip(y, y[1:])),
              "| loss after 20 steps at waits 0, 1.5, 3 us:", " ".join(f"{-N * np.log(fades(s, t, 20)):.2f}" for t in (0, 1.5, 3)))
    for s in (.05, .1):
        q = pool.map(kept_job, [(t, s, 11) for t in angles], 1)
        print(f"  kept for a whole run, s = {s}, averaged by quadrature, no drawing, slopes at angle 0, 0.2, 0.5, 0.9: string", " ".join(f"{a:.4f}" for a, _ in q), "| volume", " ".join(f"{b:.4f}" for _, b in q))
    print("    s = 0.1, angle 0.5, with 9 points for each phase in place of 11: string {:.4f}, volume {:.4f}".format(*kept_job((.5, .1, 9))))
    r = pool.map(shared_job, [(t, sg) for sg in (1, -1) for t in (0., .5, .9)], 1)
    for sg, q in (("the same", r[:3]), ("opposite", r[3:])):
        print(f"  new at every step but {sg} at seats 2 and 3, s = 0.2, no flips, loss after 18 steps at angle 0, 0.5, 0.9: string", " ".join(f"{a:.3f}" for a, _ in q),
              "| volume", " ".join(f"{b:.3f}" for _, b in q))
    r = pool.map(slow_string_job, [(t, .01, "kept", 480 + i) for i, t in enumerate(angles)], 1)
    print("  string, s = 0.01, kept for a whole run, angle 0, 0.2, 0.5, 0.9:", " ".join(f"{x:.5f}" for x in r), "| by the correlation of the Z's",
          " ".join(f"{-fit([5e-5 * zz_memory(hopping_all(t), n) for n in depths], np.ones(5), depths):.5f}" for t in angles))
    for s in (.05, .1):
        print(f"  string, s = {s}, by the correlation of the Z's:", " ".join(f"{-fit([s * s / 2 * zz_memory(hopping_all(t), n) for n in depths], np.ones(5), depths):.4f}" for t in angles))
    for s in (.05, .1):
        by_formula = [fit([s * s / 2 * returns(hopping(N, t), n) for n in depths], np.ones(5), depths) for t in angles]
        print(f"  s = {s}: drawn anew N s^2/2 = {N * s * s / 2:.5f} per step; kept, slopes by the return probability at angle 0, 0.2, 0.5, 0.9:", " ".join(f"{-x:.4f}" for x in by_formula))
        for m, name in modes:
            r = [next(res) for _ in angles]
            print(f"    volume, {name}: angle 0, 0.2, 0.5, 0.9:", " ".join(f"{a:.4f}" for a, _ in r), "| largest distance from a line:", " ".join(f"{b:.3f}" for _, b in r))
            print(f"    string, {name}: angle 0, 0.2, 0.5, 0.9:", " ".join("(lost in the scatter)" if v is None else f"{v:.4f}" for v in (next(by_string) for _ in angles)))


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "exact"
    parts = {"string": part_string, "volume": part_volume, "strings": part_strings, "slow": part_slow}
    if what not in ("exact", "all", *parts):
        sys.exit(__doc__)
    if what in ("exact", "all"):
        part_exact()
    if what != "exact":
        with Pool(min(8, os.cpu_count() or 1)) as pool:
            for name, f in parts.items():
                if what in (name, "all"):
                    f(pool)
                    sys.stdout.flush()
