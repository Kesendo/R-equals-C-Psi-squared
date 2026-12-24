#!/usr/bin/env python3
"""Gate for docs/proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md: sites and the lights they meet, all of them written out.

A light is one more qubit. A meeting is U = exp(-i theta Z(site) Z(light)), f = cos 2theta, s = sin 2theta. No dissipator is
used: states and unitaries are written out in full, the lights are left out only at the end (partial trace), and what is
left at the sites is compared with the page. Every comparison is between whole numbers or fractions, with ==. The angles
have cos theta : sin theta = p : q in whole numbers, so f and s are fractions; one of the four has f < 0. What is run here
are examples; what the page states for every case it proves in the text.

A1  one meeting, any site and any light: x + iy times f + i m s, z stays; the light's a + ib times f + i z s, m stays; and
    |f + i m s|^2 = 1 - s^2 (1 - m^2) (symbolic)
A2  Lemma 1 on a partner with three levels: the poles stay, x + iy takes Tr(V1 w V0^dag), of size at most 1; control: a
    meeting along X moves a pole
A3  the same meeting told in two ways: read along Z an undecided light says left or right, one half each; read along X it says
    left alone, with the chance (1 + f)/2, or turned by 180 degrees
B1  Theorem (a): two sites, three lights in a random joint state, four meetings, one light met by both sites; in between
    random turns, a bond, and one reading of a site along X of which a single outcome is kept: the sites come out the same
    if everything but the lights' Z diagonal is dropped, and also if the lights turn about Z and touch along Z in between;
    controls: two entries of that diagonal exchanged; a light turned about X in between
B2  Theorem (b): the site set to |+> before each meeting and read along Y after it: for every set S of meetings the product
    of the readings has the mean <c_S> times the product of the s_j; three lights in random joint states, each met once, and
    one of them met twice; control: read along X the products tell nothing of the lights
B3  Theorem (c): random moves of a site in between and one reading along X of which one outcome is kept, and three new
    lights that are undecided, coins or joined in a graph state: each meeting is the dephasing map; controls: a cat state
    and leaning lights; three lights of which every two are independent give f^3 - i s^3; one fair light met twice does
    not give f^2; one light met by two sites takes cos 4 theta from |11><00| and nothing from |10><01|; a coin that is read
    before it comes, the site being turned by what it said, takes nothing
B4  the table: eight outsides, four meetings, without and with the site turned over in the middle
B5  one partner with three levels that stays gives f and f^2 in a free run, as two new lights do, and with the site turned
    over everything is back
C1  the size: k fresh sites in |+>, each sent into one meeting of the rule, come out as the product of (1 + f_j X)/2, of rank
    2^k, and an outside that started in one vector has the same eigenvalues, k = 1, 2, 3; controls: one light that stays
    leaves them in rank 2; one light set back to |+> after every meeting keeps the rule with two levels of its own
C2  d r = 2^k is reached, d the dimensions of the outside and r the rank of its first state: by one and two undecided lights
    (r = 1), by one and two coins, each met once along Z and once along X (r = d), and by a coin beside an undecided light
    (d = 4, r = 2, three meetings); so it is for one coin and one site with a turn and a reading in between; control: a coin met
    along Z twice, rank 2
C3  nearly: the d likeliest rows of "left alone" and "turned by 180 degrees" leave three fresh sites at the distance
    1 - (sum of the d largest eigenvalues) from the rule, for every d; and for f = 1 - 2/k and an error of 1/100 the rows
    needed fill 22, 35 and 48 qubits at k = 100, 1000 and 10000; control: at f = 0 it takes 1014 of the 1024 rows
D1  what x^2 + y^2 loses at the site stands on the strings with X or Y there and Z at one or more lights, C(k, j) f^(2(k-j))
    s^(2j) at j lights at once, for sites on the surface of the ball and inside and for new lights that keep the rule, each
    met once: undecided, coins, in between or joined in a graph state; with only m of the lights at hand the strings that
    reach no others carry f^(2(k-m)) of it; and sorted by what the lights read along Z, whatever state they are in, every
    group has the x^2 + y^2 of the start; control: a turn of the site in between spreads it otherwise
D2  a site on the surface of its ball and k new undecided lights: 1 - l^2 = (1 - z^2)(1 - f^(2k)), l the length of the site's
    vector afterwards, and the lights together have the site's Tr rho^2; control: coins leave the same site, and their own
    Tr rho^2 is another
D3  whether the lights can tell the two poles of the site: undecided ones are two different vectors for them, with the
    overlap f^k, so V^2 + D^2 = 1 for V = |f|^k and D their trace distance; coins by themselves are the same for both poles,
    D = 0; coins and what saw them fall, together in one vector, have the overlap f^k again, and any three lights that are one
    vector have the overlap that x + iy is multiplied by; control: a coin and a note of how it fell, drawn and not in one
    vector, are the same for both poles; and one light in any state has V^2 + D^2 = 1 - s^2 (1 - a^2 - b^2 - m^2)
D4  Y at the light times Z at its site has the mean s for a light in |+>; control: 0 for a coin
E1  a chain of N = 1, 2, 3 sites, one step = bonds, then a new light at every site: F M F^-1 = p (M^T)^-1 for the step M, F
    the multiplication by X on every site and p the product of all f, for XX + YY and ZZ bonds and for turns about words like
    X, YZ and XXX, which commute with F and keep no number of excitations; controls: with one light that leans it fails, (det M)^2
    is the product of all |f_l + i m_l s_l|^2 to the power 4^N/2 instead of p^(4^N), and at N = 1, 2 the eigenvalues pair for no
    number at all; two lights at every site that lean opposite ways take as much and turn nothing, and it holds again, with the
    product of all |f_l + i m_l s_l|^2 for p; two lights in a Bell pair, each of them fair, break it too
F1  half a meeting, the site turned over, the other half, turned back: nothing has happened; and three lights in any joint
    state that all come back once, the site turned over, undo what they did; control: not without the turning over

Run from the repo root: python simulations/foundations/the_outside_written_down.py (a few seconds)
"""
import itertools
import random
import sys
from fractions import Fraction as Fr
from math import comb, prod

import numpy as np
import sympy as sp

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8")

FAILS = []
random.seed(20261224)


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))
    if not ok:
        FAILS.append(name)


# ---- exact complex matrices: a pair (real part, imaginary part) of arrays of whole numbers ----------------------------

def mat(re, im=None):
    re = np.array(re, dtype=object)
    return re, (np.zeros_like(re) if im is None else np.array(im, dtype=object))


def dot(a, b):
    return a[0].dot(b[0]) - a[1].dot(b[1]), a[0].dot(b[1]) + a[1].dot(b[0])


def dag(a):
    return a[0].T, -a[1].T


def around(g, m):
    return dot(dot(g, m), dag(g))


def kron(*ms):
    out = mat([[1]])
    for m in ms:
        out = (np.kron(out[0], m[0]) - np.kron(out[1], m[1]), np.kron(out[0], m[1]) + np.kron(out[1], m[0]))
    return out


def whole(v):
    assert v == int(v), "a fraction where a whole number is expected"
    return int(v)


def tr(a):
    return whole(np.trace(a[0])), whole(np.trace(a[1]))


def scale(a, s):
    return a[0] * s, a[1] * s


def same(a, b):
    return bool((a[0] == b[0]).all() and (a[1] == b[1]).all())


def leave_out(m, d):
    """Partial trace over the last factor, of dimension d."""
    n = m[0].shape[0] // d
    return tuple(np.einsum("iaja->ij", part.reshape(n, d, n, d)) for part in m)


def keep_last(m, d):
    """Partial trace over everything but the last factor, of dimension d."""
    n = m[0].shape[0] // d
    return tuple(np.einsum("aiaj->ij", part.reshape(n, d, n, d)) for part in m)


def times(*zs):
    """Product of complex numbers given as pairs."""
    a, b = Fr(1), Fr(0)
    for c, d in zs:
        a, b = a * c - b * d, a * d + b * c
    return a, b


I, X, Z = mat([[1, 0], [0, 1]]), mat([[0, 1], [1, 0]]), mat([[1, 0], [0, -1]])
Y = mat([[0, 0], [0, 0]], [[0, -1], [1, 0]])
LETTER = {"I": I, "X": X, "Y": Y, "Z": Z}
P0, P1, E10 = mat([[1, 0], [0, 0]]), mat([[0, 0], [0, 1]]), mat([[0, 0], [1, 0]])          # E10 carries x + iy
ANGLES = ((4, 3), (12, 5), (5, 12), (15, 8))                       # f = 7/25, 119/169, -119/169, 161/289


def f_and_s(angle):
    p, q = angle
    return Fr(p * p - q * q, p * p + q * q), Fr(2 * p * q, p * p + q * q)


def meet(m, norm, qubits, site, light, angle):
    """The state m / norm after exp(-i theta Z Z) on two of its qubits (qubit 0 the leftmost)."""
    p, q = angle
    idx = np.arange(2 ** qubits)
    zs, zl = (1 - 2 * ((idx >> (qubits - 1 - j)) & 1) for j in (site, light))
    re = np.array([p] * len(idx), dtype=object)
    im = np.array([-q * int(a * b) for a, b in zip(zs, zl)], dtype=object)
    a = (re[:, None] * m[0] - im[:, None] * m[1], re[:, None] * m[1] + im[:, None] * m[0])
    return (a[0] * re + a[1] * im, a[1] * re - a[0] * im), norm * (p * p + q * q)


def reading(m, norm, op):
    re, im = m[0] * op[0].T - m[1] * op[1].T, m[0] * op[1].T + m[1] * op[0].T          # Tr(m op), entry by entry
    assert im.sum() == 0
    return Fr(whole(re.sum()), norm)


def purity(m, norm):
    return Fr(whole((m[0] ** 2).sum() + (m[1] ** 2).sum()), norm * norm)


def z_string(marks):
    return kron(*[Z if one else I for one in marks])


def random_state(qubits):
    d = 2 ** qubits
    a = mat(*([[random.randint(-3, 3) for _ in range(d)] for _ in range(d)] for _ in range(2)))
    r = dot(a, dag(a))
    return r, tr(r)[0]


def random_turn():
    """A unitary of one qubit as (matrix of whole numbers, its norm squared)."""
    a, b, c, d = random.randint(1, 4), *(random.randint(-4, 4) for _ in range(3))
    return mat([[a, -c], [c, a]], [[b, d], [d, -b]]), a * a + b * b + c * c + d * d


def bond(n, left, c, s, h, u, v, g):
    """exp(-i alpha (XX + YY)/2 - i beta ZZ) on two neighbours, up to a phase of the whole, with its norm squared:
    cos alpha = c/h, sin alpha = s/h, e^{2 i beta} = (u + i v)/g."""
    block = dot(mat([[c, 0], [0, c]], [[0, -s], [-s, 0]]), mat([[u, 0], [0, u]], [[v, 0], [0, v]]))
    re, im = np.zeros((4, 4), dtype=object), np.zeros((4, 4), dtype=object)
    re[0, 0] = re[3, 3] = h * g
    re[1:3, 1:3], im[1:3, 1:3] = block
    return kron(*[I] * left, (re, im), *[I] * (n - left - 2)), (h * g) ** 2


def product(state, k):
    return kron(*[state[0]] * k), state[1] ** k


# states as (matrix of whole numbers, trace)
PLUS, COIN = (mat([[1, 1], [1, 1]]), 2), (I, 2)
BETWEEN = (mat([[2, 1], [1, 2]], [[0, 1], [-1, 0]]), 4)            # m = 0, neither pure nor a coin
EDGE = (mat([[10, 2], [2, 4]], [[0, -6], [6, 0]]), 14)             # (x, y, z) = (2, 6, 3)/7, r = 1
INSIDE = (mat([[9, 2], [2, 3]]), 12)                               # (x, y, z) = (1/3, 0, 1/2), r < 1
LEANING = (mat([[4, 2], [2, 1]]), 5)                               # (a, b, m) = (4/5, 0, 3/5)
KNOWN = (P0, 1)                                                    # m = 1


def graph_state(k):
    """|+>^k with a controlled sign between neighbours: joined, and every string of Z letters reads zero."""
    signs = np.array([(-1) ** sum(b & c for b, c in zip(w, w[1:])) for w in itertools.product((0, 1), repeat=k)], dtype=object)
    return mat(np.outer(signs, signs)), 2 ** k


def cat_state(k):
    v = np.array([1] + [0] * (2 ** k - 2) + [1], dtype=object)
    return mat(np.outer(v, v)), 2


# ---- A: one meeting -----------------------------------------------------------------------------------------------------

x, y, z, a, b, m_, co, si = sp.symbols("x y z a b m co si", real=True)          # cos theta, sin theta, co^2 + si^2 = 1
SX, SY, SZ = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1)
ZZ = sp.kronecker_product(SZ, SZ)
W = ((co * sp.eye(4) - sp.I * si * ZZ)
     * sp.kronecker_product((sp.eye(2) + x * SX + y * SY + z * SZ) / 2, (sp.eye(2) + a * SX + b * SY + m_ * SZ) / 2)
     * (co * sp.eye(4) + sp.I * si * ZZ))
AT_SITE = sp.Matrix(2, 2, lambda i, j: sum(W[2 * i + k, 2 * j + k] for k in range(2)))
AT_LIGHT = sp.Matrix(2, 2, lambda i, j: sum(W[2 * k + i, 2 * k + j] for k in range(2)))
f_, s_ = co ** 2 - si ** 2, 2 * co * si
xs, ys, zs_ = ((P * AT_SITE).trace() for P in (SX, SY, SZ))
xl, yl, zl_ = ((P * AT_LIGHT).trace() for P in (SX, SY, SZ))
check("A1 one meeting: x + iy times f + i m s, z stays; the light's a + ib times f + i z s, m stays",
      all(sp.expand(sp.expand(e).subs(si ** 2, 1 - co ** 2)) == 0
          for e in (xs - (f_ * x - m_ * s_ * y), ys - (f_ * y + m_ * s_ * x), zs_ - z,
                    xl - (f_ * a - z * s_ * b), yl - (f_ * b + z * s_ * a), zl_ - m_,
                    f_ ** 2 + m_ ** 2 * s_ ** 2 - (1 - s_ ** 2 * (1 - m_ ** 2)))))

# A2: V1 a unitary of the partner, V0 = V1 R diag(e^{-i phi}) R^T, R rational orthogonal, the phases rational; then
# Tr(V1 w V0^dag) is the mean of e^{i phi} over the diagonal of R^T w R
R3 = mat([[1, 2, 2], [2, 1, -2], [2, -2, 1]])                      # /3
TURNS = mat(np.diag([3, 5, 4]), np.diag([-4, 0, 3]))               # e^{-i phi}, /5
V1 = dot(mat(np.diag([5, 4, 3]), np.diag([0, 3, 4])), mat([[0, 1, 0], [0, 0, 1], [1, 0, 0]]))                  # /5
V0 = dot(V1, around(R3, TURNS))                                    # /225
U3 = tuple(u + 45 * v for u, v in zip(kron(P0, V0), kron(P1, V1)))
PARTNER = mat([[3, 1, 0], [1, 2, 0], [0, 0, 1]], [[0, 1, 0], [-1, 0, 0], [0, 0, 0]])                            # /6
assert same(dot(U3, dag(U3)), scale(mat(np.eye(6, dtype=int)), 225 ** 2))
share = around(dag(R3), PARTNER)[0]                                # /54
mean_turn = (sum(Fr(int(share[j, j]), 54) * Fr(int(TURNS[0][j, j]), 5) for j in range(3)),
             -sum(Fr(int(share[j, j]), 54) * Fr(int(TURNS[1][j, j]), 5) for j in range(3)))
after = [leave_out(around(U3, kron(e, PARTNER)), 3) for e in (E10, P0, P1)]
check("A2 Lemma 1 on a partner with three levels: the poles stay, x + iy takes Tr(V1 w V0^dag)",
      tuple(Fr(int(after[0][part][1, 0]), 6 * 225 ** 2) for part in (0, 1)) == mean_turn
      and mean_turn[0] ** 2 + mean_turn[1] ** 2 <= 1
      and same(after[1], scale(P0, 6 * 225 ** 2)) and same(after[2], scale(P1, 6 * 225 ** 2)),
      f"{mean_turn[0]} + {mean_turn[1]} i")
along_x = tuple(4 * u + 3 * v for u, v in zip(kron(I, I), dot(kron(X, X), mat(np.zeros((4, 4), int), -np.eye(4, dtype=int)))))
check("A2 control: a meeting along X takes a site from z = 1 to z = 7/25",
      reading(leave_out(around(along_x, kron(P0, P0)), 2), 25, Z) == Fr(7, 25))

ok = True
for angle in ANGLES:
    (p, q), f = angle, f_and_s(angle)[0]
    left = mat([[p, 0], [0, p]], [[-q, 0], [0, q]])                # exp(-i theta Z), up to its length
    for site in (EDGE, INSIDE):
        m, norm = meet(kron(site[0], PLUS[0]), site[1] * PLUS[1], 2, 0, 1, angle)
        for light, chance, turn, length in ((P0, Fr(1, 2), left, p * p + q * q), (P1, Fr(1, 2), dag(left), p * p + q * q),
                                            (scale(PLUS[0], Fr(1, 2)), (1 + f) / 2, I, 1),
                                            (scale(mat([[1, -1], [-1, 1]]), Fr(1, 2)), (1 - f) / 2, Z, 1)):
            seen = scale(leave_out(dot(kron(I, light), m), 2), Fr(1, norm))
            ok &= same(seen, scale(around(turn, site[0]), chance / length / site[1]))
check("A3 read along Z the light says left or right, a half each; read along X, left alone or turned by 180 degrees", ok)

# ---- B: what the sites can see of the lights ------------------------------------------------------------------------------


def z_diagonal(omega):
    return mat(np.diag(np.diag(omega[0])))


ok, exchanged, turned_x = True, True, True
KEEP = kron(mat([[1, 1], [1, 1]]), I, I, I, I)                    # twice the projector on x = +1 at the first site
ABOUT_Z = kron(I, I, mat([[4, 0], [0, 4]], [[-3, 0], [0, 3]]), I, I)                   # a turn of the first light about Z, /5
ABOUT_X = kron(I, I, mat([[4, 0], [0, 4]], [[0, -3], [-3, 0]]), I, I)                  # the same about X, /5
for _ in range(3):
    start, (omega, trace) = random_state(2), random_state(3)
    moves = [(random_turn(), random_turn()) for _ in range(5)]
    g_, h_ = bond(2, 0, 3, 4, 5, 5, 12, 13)
    swapped = z_diagonal(omega)
    swapped[0][0, 0], swapped[0][7, 7] = swapped[0][7, 7], swapped[0][0, 0]
    ends = []
    for lights, touch in ((omega, None), (z_diagonal(omega), None), (omega, ABOUT_Z), (swapped, None), (omega, ABOUT_X)):
        m, norm = kron(start[0], lights), start[1] * trace
        for j, ((g0, h0), (g1, h1)) in enumerate(moves):
            m, norm = around(kron(dot(g_, kron(g0, g1)), I, I, I), m), norm * h0 * h1 * h_
            if j == 2:
                m = around(KEEP, m)
            if j < 4:
                m, norm = meet(m, norm, 5, *((0, 2), (1, 3), (0, 4), (1, 2))[j], ANGLES[j])
            if j == 1 and touch is not None:
                m, norm = around(touch, m), norm * 25
                if touch is ABOUT_Z:                               # and the lights touch one another along Z
                    m, norm = meet(*meet(m, norm, 5, 2, 4, (4, 3)), 5, 3, 4, (12, 5))
        ends.append(scale(leave_out(m, 8), Fr(1, norm)))
    ok &= same(ends[0], ends[1]) and same(ends[0], ends[2])
    exchanged &= not same(ends[0], ends[3])
    turned_x &= not same(ends[0], ends[4])
check("B1 only the lights' Z diagonal reaches the sites, whatever is done to them, and the lights may touch along Z", ok)
check("B1 control: exchange two entries of that diagonal and the sites come out different", exchanged)
check("B1 control: turn a light about X before it comes again and the sites come out different", turned_x)


def run(outside, lights, meetings, pattern=None, sites=1):
    """What x + iy is multiplied by (for two sites the corner |11><00|): meetings = ((site, light, angle), ...), the site
    turned over (X) before and after every meeting whose sign in the pattern is -1."""
    n = sites + lights
    m, norm = kron(*[E10] * sites, outside[0]), outside[1]
    for (site, light, angle), sign in zip(meetings, pattern or (1,) * len(meetings)):
        over = kron(*[X if j == site else I for j in range(n)])
        m = around(over, m) if sign < 0 else m
        m, norm = meet(m, norm, n, site, sites + light, angle)
        m = around(over, m) if sign < 0 else m
    left = leave_out(m, 2 ** lights)
    return Fr(whole(left[0][-1, 0]), norm), Fr(whole(left[1][-1, 0]), norm)


def read_products(outside, met, letter):
    """{S: mean of the product over S of the readings along the letter}: before every meeting the site is set to |+>, after it
    the site is read. met = the lights in their order; which site it is does not matter, since every one is set anew."""
    out = {}
    for S in itertools.product((0, 1), repeat=len(met)):
        rest, norm = outside
        lights = rest[0].shape[0].bit_length() - 1
        for light, angle, read in zip(met, ANGLES, S):
            m, norm = meet(kron(PLUS[0], rest), norm * PLUS[1], lights + 1, 0, light + 1, angle)
            rest = keep_last(dot(kron(letter if read else I, mat(np.eye(2 ** lights, dtype=int))), m), 2 ** lights)
        assert tr(rest)[1] == 0
        out[S] = Fr(tr(rest)[0], norm)
    return out


ok, control = True, True
for met in ((0, 1, 2), (0, 1, 0, 2)):
    for _ in range(3):
        outside, fs = random_state(3), [f_and_s(angle) for angle in ANGLES]
        along_y, along_x_ = read_products(outside, met, Y), read_products(outside, met, X)
        for S in along_y:
            marks = [sum(one for one, light in zip(S, met) if light == j) % 2 for j in range(3)]
            ok &= along_y[S] == prod(s for (_, s), one in zip(fs, S) if one) * reading(*outside, z_string(marks))
            control &= along_x_[S] == prod(f for (f, _), one in zip(fs, S) if one)
check("B2 set to |+>, read along Y: the products give back every <c_S> of the lights", ok)
check("B2 control: read along X they give the f_j and nothing of the lights", control)

OUTSIDES = {"undecided": product(PLUS, 3), "coins": product(COIN, 3), "graph state": graph_state(3),
            "cat state": cat_state(3), "leaning": product(LEANING, 3)}
keeps = {name: True for name in OUTSIDES}
for _ in range(4):
    start, turns = random_state(1), [random_turn() for _ in range(4)]
    rule = scale(start[0], Fr(1, start[1]))
    for j, (g, h) in enumerate(turns):
        rule = scale(around(g, rule), Fr(1, h))
        rule = around(PLUS[0], rule) if j == 2 else rule
        if j < 3:
            f = f_and_s(ANGLES[j])[0]
            rule = tuple(part * np.array([[1, f], [f, 1]], dtype=object) for part in rule)
    for name, (omega, trace) in OUTSIDES.items():
        m, norm = kron(start[0], omega), start[1] * trace
        for j, (g, h) in enumerate(turns):
            m, norm = around(kron(g, I, I, I), m), norm * h
            m = around(kron(PLUS[0], I, I, I), m) if j == 2 else m
            if j < 3:
                m, norm = meet(m, norm, 4, 0, j + 1, ANGLES[j])
        keeps[name] &= same(scale(leave_out(m, 8), Fr(1, norm)), rule)
check("B3 new lights, undecided or coins or joined in a graph state: each meeting is the dephasing map, whatever is done",
      all(keeps[name] for name in ("undecided", "coins", "graph state")))
check("B3 control: a cat state and leaning lights do not give it", not keeps["cat state"] and not keeps["leaning"])
even = np.array([1 - sum(w) % 2 for w in itertools.product((0, 1), repeat=3)], dtype=object)
BY_TWOS = mat(np.outer(even, even)), 4                             # (|000> + |011> + |101> + |110>)/2
three, two_of_them, twice = True, True, True
for angle in ANGLES[:3]:
    f, s = f_and_s(angle)
    three &= run(BY_TWOS, 3, [(0, j, angle) for j in range(3)]) == (f ** 3, -s ** 3)
    two_of_them &= all(run(BY_TWOS, 3, [(0, i, angle), (0, j, angle)]) == (f ** 2, 0) for i, j in ((0, 1), (0, 2), (1, 2)))
    twice &= run(PLUS, 1, [(0, 0, angle)] * 2) == (2 * f ** 2 - 1, 0) != (f ** 2, 0)
check("B3 control: three lights of which every two are independent: f^2 with any two, f^3 - i s^3 with all three",
      three and two_of_them)
check("B3 control: one fair light met twice gives cos 4 theta, not f^2", twice)
shared, told = True, True
for angle in ANGLES[:3]:
    (p, q), f = angle, f_and_s(angle)[0]
    for corner, by_one in ((kron(E10, E10), 2 * f ** 2 - 1), (kron(E10, dag(E10)), 1)):                         # |11><00|, |10><01|
        for lights, second, factor in ((PLUS, 2, by_one), (product(PLUS, 2), 3, f ** 2)):
            m, norm = meet(*meet(kron(corner, lights[0]), lights[1], second + 1, 0, 2, angle), second + 1, 1, second, angle)
            shared &= same(leave_out(m, 2 ** (second - 1)), scale(corner, factor * norm))
    total = mat([[0, 0], [0, 0]])
    for fell, c in ((P0, 1), (P1, -1)):
        undo = mat([[p, 0], [0, p]], [[c * q, 0], [0, -c * q]])                                                # turns by -2 theta c
        m, norm = meet(kron(around(undo, E10), fell), COIN[1] * (p * p + q * q), 2, 0, 1, angle)
        total = tuple(u + v for u, v in zip(total, leave_out(m, 2)))
    told &= same(total, scale(E10, norm))
check("B3 control: one light for two sites takes cos 4 theta from |11><00| and nothing from |10><01|", shared)
check("B3 control: a coin read before it comes, and the site turned by what it said: nothing fades", told)

ok = True
for angle in ANGLES[:3]:
    f, s = f_and_s(angle)
    turned = [(Fr(1), Fr(0))]                                      # (cos, sin) of 2 k theta
    for _ in range(4):
        turned.append(times(turned[-1], (f, s)))
    new, stays, lean = [(0, j, angle) for j in range(4)], [(0, 0, angle)] * 4, (f, Fr(3, 5) * s)
    for name, outside, lights, meetings, free, half in (
            ("new, undecided", product(PLUS, 4), 4, new, (f ** 4, 0), (f ** 4, 0)),
            ("new, coins", product(COIN, 4), 4, new, (f ** 4, 0), (f ** 4, 0)),
            ("new, joined in a graph state", graph_state(4), 4, new, (f ** 4, 0), (f ** 4, 0)),
            ("one that stays", PLUS, 1, stays, (turned[4][0], 0), (1, 0)),
            ("new, joined in a cat state", cat_state(4), 4, new, (turned[4][0], 0), (1, 0)),
            ("two, twice round", product(PLUS, 2), 2, [(0, j % 2, angle) for j in range(4)], (turned[2][0] ** 2, 0), (1, 0)),
            ("new, leaning", product(LEANING, 4), 4, new, times(lean, lean, lean, lean),
             ((lean[0] ** 2 + lean[1] ** 2) ** 2, 0)),
            ("new, known", product(KNOWN, 4), 4, new, turned[4], (1, 0))):
        good = run(outside, lights, meetings) == free and run(outside, lights, meetings, (1, 1, -1, -1)) == half
        ok &= good
        if not good:
            print("   ", name, angle)
check("B4 the table: eight outsides, four meetings, without and with the site turned over in the middle", ok)

ok = True
for p, q, h in ((3, 4, 5), (5, 12, 13), (7, 24, 25)):              # the levels turn by 0, +phi, -phi with cos phi = -p/h
    f, parts = 1 - Fr(2 * p, h), (h - p, p, p)                     # weights (1 + f)/(3 - f) and twice (1 - f)/(3 - f)
    levels = mat(np.diag(parts))
    turn = tuple(h * u + v for u, v in zip(kron(P0, mat(np.eye(3, dtype=int))),
                                           kron(P1, mat(np.diag([h, -p, -p]), np.diag([0, q, -q])))))
    over = kron(X, mat(np.eye(3, dtype=int)))
    m, norm, seen = kron(E10, levels), sum(parts), []
    for _ in range(2):
        m, norm = around(turn, m), norm * h * h
        left = leave_out(m, 3)
        seen.append((Fr(int(left[0][1, 0]), norm), Fr(int(left[1][1, 0]), norm)))
    back = around(over, around(turn, around(over, around(turn, kron(E10, levels)))))
    ok &= seen == [(f, 0), (f * f, 0)] and same(leave_out(back, 3), scale(E10, sum(parts) * h ** 4))
check("B5 one partner with three levels that stays: f, then f^2 in a free run, and with the site turned over all is back", ok)

# ---- C: the size the rule needs ------------------------------------------------------------------------------------------


def rank(m):
    """Rank of an exact complex matrix, from the real one of twice the size."""
    rows = [[Fr(v) for v in row] for row in np.block([[m[0], -m[1]], [m[1], m[0]]])]
    r = 0
    for c in range(len(rows)):
        piv = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(r + 1, len(rows)):
            q = rows[i][c] / rows[r][c]
            rows[i] = [u - q * v for u, v in zip(rows[i], rows[r])]
        r += 1
    return r // 2


def powers(m, norm, count):
    """Tr rho^n for n = 1 ... count: they fix the eigenvalues that are not zero, if there are at most count of them."""
    out, now = [], m
    for n in range(1, count + 1):
        t = tr(now)
        assert t[1] == 0
        out.append(Fr(t[0], norm ** n))
        now = dot(now, m)
    return out


def fresh_sites(outside, lights, met, angles, back=False):
    """k fresh sites in |+>, the j-th sent into meeting j with the light met[j]; back: that light is then set back to |+>.
    Returns the state of the k sites and the state of the lights."""
    k = len(met)
    m, norm = kron(*[PLUS[0]] * k, outside[0]), 2 ** k * outside[1]
    for j, (light, angle) in enumerate(zip(met, angles)):
        m, norm = meet(m, norm, k + lights, j, k + light, angle)
        if back:
            assert lights == 1
            m, norm = kron(leave_out(m, 2), PLUS[0]), norm * 2
    return (leave_out(m, 2 ** lights), norm), (keep_last(m, 2 ** lights), norm)


def by_rule(angles):
    """The product of (1 + f_j X)/2."""
    out, norm = mat([[1]]), 1
    for p, q in angles:
        one, f = p * p + q * q, p * p - q * q
        out, norm = kron(out, mat([[one, f], [f, one]])), norm * 2 * one
    return out, norm


def alike(a, b):
    return same(scale(a[0], b[1]), scale(b[0], a[1]))


ok, stays, set_back = True, True, True
for k in (1, 2, 3):
    rule = by_rule(ANGLES[:k])
    for outside, vector in ((product(PLUS, k), True), (graph_state(k), True), (product(COIN, k), False)):
        sites, lights = fresh_sites(outside, k, range(k), ANGLES)
        ok &= alike(sites, rule) and rank(sites[0]) == 2 ** k
        ok &= not vector or powers(*sites, 2 ** k) == powers(*lights, 2 ** k)
    sites, lights = fresh_sites(PLUS, 1, [0] * k, ANGLES)
    stays &= rank(sites[0]) == 2 and (k == 1 or not alike(sites, rule))
    set_back &= alike(fresh_sites(PLUS, 1, [0] * k, ANGLES, back=True)[0], rule)
check("C1 the size: k fresh sites sent through the rule have rank 2^k, an outside in one vector the same eigenvalues", ok)
check("C1 control: one light that stays leaves them in rank 2", stays)
check("C1 control: one light set back after every meeting keeps the rule, with two levels of its own", set_back)

HALF = mat([[1, 1], [1, -1]])                                      # carries Z to X and back, times the root of 2


def along(outside, lights, met):
    """Fresh sites, the j-th sent to the light and along the axis named in met[j]: the state of the sites at the end."""
    k = len(met)
    m, norm = kron(*[PLUS[0]] * k, outside[0]), 2 ** k * outside[1]
    for site, ((light, axis), angle) in enumerate(zip(met, ANGLES)):
        across = kron(*[I] * (k + light), HALF, *[I] * (lights - light - 1))
        if axis == "X":
            m, norm = around(across, m), norm * 2
        m, norm = meet(m, norm, k + lights, site, k + light, angle)
        if axis == "X":
            m, norm = around(across, m), norm * 2
    return leave_out(m, 2 ** lights), norm


reached = []
for outside, lights, met in ((PLUS, 1, ((0, "Z"),)), (product(PLUS, 2), 2, ((0, "Z"), (1, "Z"))),
                             (COIN, 1, ((0, "Z"), (0, "X"))), (product(COIN, 2), 2, ((0, "Z"), (1, "X"), (0, "X"), (1, "Z"))),
                             ((kron(COIN[0], PLUS[0]), 4), 2, ((0, "Z"), (1, "Z"), (0, "X")))):
    sites, k = along(outside, lights, met), len(met)
    reached.append(alike(sites, by_rule(ANGLES[:k])) and rank(sites[0]) == 2 ** k == 2 ** lights * rank(outside[0]))
check("C2 d r = 2^k is reached: undecided lights, coins met once along Z and once along X, and a coin beside a light", all(reached))
ok, (f0, f1) = True, (f_and_s(angle)[0] for angle in ANGLES[:2])
for axis in "XZ":
    for _ in range(3):
        start, (g, h) = random_state(1), random_turn()
        rule = scale(tuple(part * np.array([[1, f0], [f0, 1]], dtype=object) for part in start[0]), Fr(1, start[1]))
        rule = tuple(part * np.array([[1, f1], [f1, 1]], dtype=object) for part in around(dot(PLUS[0], g), rule))
        m, norm = meet(kron(start[0], COIN[0]), start[1] * COIN[1], 2, 0, 1, ANGLES[0])
        m = around(kron(dot(PLUS[0], g), HALF if axis == "X" else I), m)
        m, norm = meet(m, norm * (2 if axis == "X" else 1), 2, 0, 1, ANGLES[1])
        ok &= same(scale(leave_out(m, 2), Fr(1, norm)), rule) == (axis == "X")
check("C2 one coin and one site, turned and read in between: the rule both times; not if both are along Z", ok)
check("C2 control: one coin met along Z twice, rank 2", rank(along(COIN, 1, ((0, "Z"), (0, "Z")))[0]) == 2)

ok, k = True, 3
rule, (across, h) = by_rule(ANGLES[:k]), (kron(*[HALF] * k), 2 ** k)
rows = sorted(((prod((1 - f if one else 1 + f) / 2 for (f, _), one in zip(map(f_and_s, ANGLES), row)), row)
               for row in itertools.product((0, 1), repeat=k)), reverse=True)
seen = around(across, rule[0])                                     # the rule's state in the basis of X
largest = sorted((Fr(int(v), rule[1] * h) for v in np.diag(seen[0])), reverse=True)
ok &= same(seen, mat(np.diag(np.diag(seen[0]))))
for d in range(1, 2 ** k + 1):
    total = sum(weight for weight, _ in rows[:d])
    left = scale(rule[0], Fr(-1, rule[1]))
    for weight, row in rows[:d]:                                   # the sites, turned by 180 degrees where the row says so
        turned_row = around(z_string(row), kron(*[PLUS[0]] * k))
        left = tuple(u + v for u, v in zip(left, scale(turned_row, weight / total / 2 ** k)))
    left = scale(around(across, left), Fr(1, h))                   # in the basis of X the difference is diagonal
    entries = np.diag(left[0])
    ok &= same(left, mat(np.diag(entries))) and sum(abs(v) for v in entries) / 2 == 1 - sum(largest[:d])
check("C3 nearly: the d likeliest rows miss the rule by 1 - (sum of the d largest eigenvalues), for every d", ok)


def rows_needed(k, turned_one_in):
    """The smallest number of rows of k steps whose weights add up to 99/100, a step being turned with 1/turned_one_in."""
    n = turned_one_in
    goal, got, d, weight = 99 * n ** k, 0, 0, (n - 1) ** k         # weights in units of n^-k; the fewer turns the likelier
    for j in range(k + 1):
        many = comb(k, j)
        if 100 * (got + many * weight) >= goal:
            return d - (100 * got - goal) // (100 * weight)
        got, d, weight = got + many * weight, d + many, weight // (n - 1)


def qubits(d):
    return (d - 1).bit_length()


check("C3 f = 1 - 2/k, an error of 1/100: 22, 35 and 48 qubits for 100, 1000 and 10000 meetings",
      [qubits(rows_needed(k, k)) for k in (100, 1000, 10000)] == [22, 35, 48])
check("C3 control: at f = 0 nothing is saved, 1014 of the 1024 rows for ten meetings", rows_needed(10, 2) == 1014)

# ---- D: where the missing part stands -------------------------------------------------------------------------------------

ok, at_hand = True, True
for angle in ANGLES[:3]:
    f, s = f_and_s(angle)
    for site in (EDGE, INSIDE):
        x0, y0, z0 = (reading(*site, P) for P in (X, Y, Z))
        for k in (1, 2, 3):
            for lights in (product(PLUS, k), product(COIN, k), product(BETWEEN, k), graph_state(k)):
                m, norm = kron(site[0], lights[0]), site[1] * lights[1]
                for j in range(k):
                    m, norm = meet(m, norm, k + 1, 0, j + 1, angle)
                found = {marks: sum(reading(m, norm, kron(P, z_string(marks))) ** 2 for P in (X, Y))
                         for marks in itertools.product((0, 1), repeat=k)}
                shares = [sum(v for marks, v in found.items() if sum(marks) == j) for j in range(k + 1)]
                for held in itertools.product((0, 1), repeat=k):
                    there = sum(v for marks, v in found.items() if all(a <= b for a, b in zip(marks, held)))
                    at_hand &= there == f ** (2 * (k - sum(held))) * (x0 ** 2 + y0 ** 2) > 0
                left = leave_out(m, 2 ** k)
                ok &= shares == [(x0 ** 2 + y0 ** 2) * comb(k, j) * f ** (2 * (k - j)) * s ** (2 * j) for j in range(k + 1)]
                ok &= x0 ** 2 + y0 ** 2 + z0 ** 2 - sum(reading(left, norm, P) ** 2 for P in (X, Y, Z)) == sum(shares[1:]) > 0
check("D1 what x^2 + y^2 loses stands on the strings that reach the lights, by the number of lights they reach", ok)
check("D1 with only m of the k lights at hand, the strings that reach no others carry f^(2(k-m)) of it", at_hand)

ok = True
for angle in ANGLES[:3]:
    for site, lights in itertools.product((EDGE, INSIDE), (random_state(2), product(PLUS, 2))):
        m, norm = meet(*meet(kron(site[0], lights[0]), site[1] * lights[1], 3, 0, 1, angle), 3, 0, 2, angle)
        for marks in itertools.product((P0, P1), repeat=2):
            x1, y1, weight = (reading(m, norm, kron(P, *marks)) for P in (X, Y, I))
            ok &= x1 ** 2 + y1 ** 2 == weight ** 2 * sum(reading(*site, P) ** 2 for P in (X, Y)) > 0
check("D1 sorted by what the lights read along Z, every group has the x^2 + y^2 of the start", ok)

control = True
for angle in ANGLES[:3]:
    f, s = f_and_s(angle)
    m, norm = meet(kron(EDGE[0], PLUS[0], PLUS[0]), EDGE[1] * 4, 3, 0, 1, angle)
    m, norm = meet(around(kron(HALF, I, I), m), norm * 2, 3, 0, 2, angle)
    shares = [sum(reading(m, norm, kron(P, z_string(marks))) ** 2 for P in (X, Y) for marks in ((0, 1), (1, 0), (1, 1), (0, 0))
                  if sum(marks) == j) for j in range(3)]
    x0, y0 = (reading(*EDGE, P) for P in (X, Y))
    control &= shares != [(x0 ** 2 + y0 ** 2) * comb(2, j) * f ** (2 * (2 - j)) * s ** (2 * j) for j in range(3)]
check("D1 control: a turn of the site in between spreads it otherwise", control)

ok, control = True, True
for angle in ANGLES[:3]:
    f, s = f_and_s(angle)
    for site in ((mat([[1, 1], [1, 1]]), 2), EDGE):
        z0 = reading(*site, Z)
        for k in range(1, 5):
            home, out = {}, {}
            for name, light in (("undecided", PLUS), ("coins", COIN)):
                m, norm = kron(site[0], *[light[0]] * k), site[1] * light[1] ** k
                for j in range(k):
                    m, norm = meet(m, norm, k + 1, 0, j + 1, angle)
                home[name], out[name] = scale(leave_out(m, 2 ** k), Fr(1, norm)), purity(keep_last(m, 2 ** k), norm)
            here = 2 * sum((home["undecided"][part] ** 2).sum() for part in (0, 1)) - 1
            ok &= 1 - here == (1 - z0 ** 2) * (1 - f ** (2 * k)) and out["undecided"] == (1 + here) / 2
            control &= same(home["coins"], home["undecided"]) and out["coins"] == Fr(1, 2 ** k) != (1 + here) / 2
check("D2 a site on the surface, new undecided lights: 1 - l^2 = (1 - z^2)(1 - f^(2k)), the lights have its Tr rho^2", ok)
check("D2 control: coins leave the same site, and their own Tr rho^2 is another", control)

ok, control = True, True
for angle in ANGLES[:3]:
    f = f_and_s(angle)[0]
    for k in range(1, 5):
        gone = {}
        for name, light in (("undecided", PLUS), ("coins", COIN)):
            for pole, at in (("north", P0), ("south", P1)):
                m, norm = kron(at, *[light[0]] * k), light[1] ** k
                for j in range(k):
                    m, norm = meet(m, norm, k + 1, 0, j + 1, angle)
                gone[name, pole] = keep_last(m, 2 ** k), norm
        (u, nu), (v, nv) = gone["undecided", "north"], gone["undecided", "south"]
        ok &= purity(u, nu) == purity(v, nv) == 1 and reading(u, nu * nv, v) == f ** (2 * k) < 1
        control &= same(scale(gone["coins", "north"][0], gone["coins", "south"][1]),
                        scale(gone["coins", "south"][0], gone["coins", "north"][1]))
check("D3 undecided lights go away as two vectors with the overlap f^k, one for each pole: V^2 + D^2 = 1", ok)
check("D3 coins by themselves go away the same from both poles, D = 0", control)

ok = True
for angle in ANGLES[:3]:
    f = f_and_s(angle)[0]
    for k in (1, 2):                                               # the first k qubits outside are coins, the others saw them fall
        both = np.array([int(w[:k] == w[k:]) for w in itertools.product((0, 1), repeat=2 * k)], dtype=object)
        gone = []
        for at in (P0, P1):
            m, norm = kron(at, mat(np.outer(both, both))), 2 ** k
            for j in range(k):
                m, norm = meet(m, norm, 2 * k + 1, 0, j + 1, angle)
            gone.append((keep_last(m, 4 ** k), norm))
        (u, nu), (v, nv) = gone
        ok &= purity(u, nu) == purity(v, nv) == 1 and reading(u, nu * nv, v) == f ** (2 * k)
        ok &= same(scale(leave_out(u, 2 ** k), nv), scale(leave_out(v, 2 ** k), nu))
for _ in range(4):
    vector = mat(*([[random.randint(-3, 3)] for _ in range(8)] for _ in range(2)))
    omega = dot(vector, dag(vector))
    w = run((omega, tr(omega)[0]), 3, [(0, j, ANGLES[j]) for j in range(3)])
    gone = []
    for at in (P0, P1):
        m, norm = kron(at, omega), tr(omega)[0]
        for j in range(3):
            m, norm = meet(m, norm, 4, 0, j + 1, ANGLES[j])
        gone.append((keep_last(m, 8), norm))
    ok &= reading(gone[0][0], gone[0][1] * gone[1][1], gone[1][0]) == w[0] ** 2 + w[1] ** 2 < 1
check("D3 coins and what saw them fall in one vector: the overlap f^k again; any outside in one vector: what x + iy is left with", ok)

control = True
for angle in ANGLES:
    noted, gone = (mat(np.diag([1, 0, 0, 1]).astype(object)), 2), []                # the coin and the note agree, drawn
    for at in (P0, P1):
        m, norm = meet(kron(at, noted[0]), noted[1], 3, 0, 1, angle)
        gone.append(keep_last(m, 4))
    control &= same(*gone) and run(noted, 2, [(0, 0, angle)]) == (f_and_s(angle)[0], 0)
check("D3 control: a coin and a note of how it fell, drawn and not in one vector: the same from both poles", control)

ok, below = True, 0
for angle in ANGLES:
    f, s = f_and_s(angle)
    for light in (PLUS, COIN, BETWEEN, LEANING, KNOWN, EDGE, INSIDE, *(random_state(1) for _ in range(6))):
        a_, b_, m_z = (reading(*light, P) for P in (X, Y, Z))
        two = []
        for at in (P0, P1):
            m, norm = meet(kron(at, light[0]), light[1], 2, 0, 1, angle)
            two.append(keep_last(m, 2))
        apart = tuple(u - v for u, v in zip(*two))
        re, im = run(light, 1, [(0, 0, angle)])
        trade = re ** 2 + im ** 2 + purity(apart, norm) / 2                         # V^2 + D^2
        ok &= trade == 1 - s ** 2 * (1 - a_ ** 2 - b_ ** 2 - m_z ** 2) <= 1
        below += trade < 1
check("D3 one light in any state: V^2 + D^2 = 1 - s^2 (1 - a^2 - b^2 - m^2), below 1 unless it is one vector", ok and below > 0)

ok, control = True, True
for angle in ANGLES:
    for site in (EDGE, INSIDE):
        told = {}
        for name, light in (("undecided", PLUS), ("coins", COIN)):
            m, norm = meet(kron(site[0], light[0]), site[1] * light[1], 2, 0, 1, angle)
            told[name] = reading(m, norm, kron(Z, Y))
        ok &= told["undecided"] == f_and_s(angle)[1] != 0
        control &= told["coins"] == 0
check("D4 Y at the light times Z at its site has the mean s for a light in |+>", ok)
check("D4 control: 0 for a coin", control)

# ---- E: a chain, bonds and lights -----------------------------------------------------------------------------------------


def step(n, bonds, angles, lights):
    """The step as a matrix on the 4^n strings: bonds, then every site meets its own new light, then the lights go.
    lights: their joint state."""
    names = ["".join(w) for w in itertools.product("IXYZ", repeat=n)]
    strings = [kron(*[LETTER[ch] for ch in w]) for w in names]
    out = np.empty((4 ** n, 4 ** n), dtype=object)
    for j, string in enumerate(strings):
        m, norm = string, 2 ** n
        for g, h2 in bonds:
            m, norm = around(g, m), norm * h2
        m, norm = kron(m, lights[0]), norm * lights[1]
        for site, angle in enumerate(angles):
            m, norm = meet(m, norm, 2 * n, site, n + site, angle)
        m = leave_out(m, 2 ** n)
        for i, row in enumerate(strings):
            out[i, j] = reading(m, norm, row)
    return names, out


def mirrors(names, m, p):
    """F M F^-1 M^T = p for F the multiplication by X on every site."""
    move = {"I": ("X", 0), "X": ("I", 0), "Y": ("Z", 1), "Z": ("Y", 3)}         # XI = X, XX = 1, XY = iZ, XZ = -iY
    pos = {w: i for i, w in enumerate(names)}
    to = [(pos["".join(move[ch][0] for ch in w)], sum(move[ch][1] for ch in w)) for w in names]
    turned = np.full(m.shape, Fr(0), dtype=object)
    for i, (ti, pi) in enumerate(to):
        for j, (tj, pj) in enumerate(to):
            if m[i, j] != 0:
                if (pi - pj) % 2:                                  # an imaginary entry, where M^T has none
                    return False
                turned[ti, tj] = m[i, j] * (1 if (pi - pj) % 4 == 0 else -1)
    turned = turned.dot(m.T)
    return all(turned[i, j] == (p if i == j else 0) for i in range(len(m)) for j in range(len(m)))


def pairs_for_some_p(m):
    """Whether lambda <-> p/lambda can hold for any p: it needs Tr M = p Tr M^-1 and Tr M^2 = p^2 Tr M^-2."""
    big = sp.Matrix(len(m), len(m), lambda i, j: sp.Rational(m[i, j].numerator, m[i, j].denominator))
    inv = big.inv(method="LU")
    t1, i1, t2, i2 = big.trace(), inv.trace(), (big * big).trace(), (inv * inv).trace()
    assert i1 != 0
    return t2 * i1 ** 2 == t1 ** 2 * i2


def det(m):
    rows, out = [list(row) for row in m], Fr(1)
    for c in range(len(rows)):
        piv = next((i for i in range(c, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != c:
            rows[c], rows[piv], out = rows[piv], rows[c], -out
        out *= rows[c][c]
        for i in range(c + 1, len(rows)):
            q = rows[i][c] / rows[c][c]
            rows[i] = [u - q * v for u, v in zip(rows[i], rows[c])]
    return out


B2_, B3_, B4_ = bond(2, 0, 3, 4, 5, 5, 12, 13), bond(3, 0, 3, 4, 5, 5, 12, 13), bond(3, 1, 5, 12, 13, 15, 8, 17)


def about(word):
    """exp(-i alpha W) for a string W, cos alpha = 3/5, with its norm squared."""
    w = kron(*[LETTER[ch] for ch in word])
    return (3 * np.eye(len(w[0]), dtype=int).astype(object) + 4 * w[1], -4 * w[0]), 25


ok, leans, larger = True, True, True
for n, bonds, angles in ((1, (), ANGLES[:1]), (1, (), ANGLES[2:3]), (2, (B2_,), ANGLES[:2]), (2, (B2_,), ANGLES[1:3]),
                         (3, (B3_, B4_), ANGLES[:3]), (1, (about("X"),), ANGLES[:1]), (2, (about("YZ"), about("XI")), ANGLES[:2]),
                         (3, (about("YZI"), about("IZZ"), about("XXX")), ANGLES[1:4])):
    price = prod(f_and_s(angle)[0] for angle in angles)
    for light in (PLUS, COIN):
        names, m = step(n, bonds, angles, product(light, n))
        ok &= mirrors(names, m, price) and (n > 2 or pairs_for_some_p(m))
    others = product(PLUS, n - 1) if n > 1 else (mat([[1]]), 1)
    names, m = step(n, bonds, angles, (kron(LEANING[0], others[0]), LEANING[1] * others[1]))
    leans &= not mirrors(names, m, price) and (n > 2 or not pairs_for_some_p(m))
    if n < 3:
        f, s = f_and_s(angles[0])
        size2 = (f * f + Fr(9, 25) * s * s) * prod(f_and_s(angle)[0] ** 2 for angle in angles[1:])
        larger &= det(m) ** 2 == size2 ** (4 ** n // 2) > (price ** 2) ** (4 ** n // 2)
check("E1 one step with bonds: F M F^-1 = p (M^T)^-1, p the product of all f, N = 1, 2, 3", ok)
check("E1 control: with one leaning light it fails, and at N = 1, 2 the eigenvalues pair for no number", leans)
check("E1 control: its determinant is the larger one that |f + i m s| gives, N = 1, 2", larger)
ok, back = True, (around(X, LEANING[0]), LEANING[1])               # it leans the other way: m = -3/5
for n, bonds, angles in ((1, (), ANGLES[:1]), (1, (about("X"),), ANGLES[2:3]), (2, (B2_,), ANGLES[:2]), (2, (about("YZ"), about("XI")), ANGLES[1:3])):
    names, first = step(n, bonds, angles, product(LEANING, n))
    second = step(n, (), angles, product(back, n))[1]
    taken = prod(f * f + Fr(9, 25) * s * s for f, s in map(f_and_s, angles))
    ok &= mirrors(names, second.dot(first), taken) and not mirrors(names, first, taken)
check("E1 two lights at every site that lean opposite ways: it holds again, with |f + i m s|^2 for f, N = 1, 2", ok)
names, m = step(2, (B2_,), ANGLES[:2], cat_state(2))
check("E1 control: two lights in a Bell pair, each of them fair, break it too",
      not mirrors(names, m, f_and_s(ANGLES[0])[0] * f_and_s(ANGLES[1])[0]) and not pairs_for_some_p(m))

# ---- F: turning the site over ---------------------------------------------------------------------------------------------

ok, control = True, True
for angle in ANGLES:
    for light in (PLUS, COIN, LEANING, random_state(1)):
        ok &= run(light, 1, [(0, 0, angle)] * 2, (1, -1)) == (1, 0)
        control &= run(light, 1, [(0, 0, angle)] * 2) != (1, 0)
for _ in range(4):
    lights, there = random_state(3), [(0, j, ANGLES[j]) for j in range(3)]
    ok &= run(lights, 3, there + there[1:] + there[:1], (1, 1, 1, -1, -1, -1)) == (1, 0)
    control &= run(lights, 3, there + there[1:] + there[:1]) != (1, 0)
check("F1 a meeting turned over in its middle is undone; and lights that all come back to a site turned over undo theirs", ok)
check("F1 control: not without the turning over", control)

print("\nALL PASS" if not FAILS else f"\n{len(FAILS)} FAIL")
sys.exit(1 if FAILS else 0)
