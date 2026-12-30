"""Who sits on the quarter: the checks of experiments/crossing/WHO_SITS_ON_THE_QUARTER.md.

T(rho) = Z^N rho Z^N turns every qubit half way round about Z. Sort the entries |a><b| of
rho by height, the number of qubits in which a and b differ, and let even and odd be the
summed |rho_ab|^2 at even and at odd heights. Then

    Tr rho^2 = even + odd,     Tr(rho T(rho)) = even - odd,

and every block between n and n+1 excitations lies at odd heights.

Sections 1 to 4 are exact (integers, fractions, sympy). In section 5 the comparison of slopes with
the bound 2 gamma_min is in floats; its two single states, the slope of any pure state, the state the
pump holds and the turn without light are exact; the pump rate on the level is a numerical root.
Section 6 prints the page's table from the stored Kingston run; its shot noise is simulated.

Run: python simulations/who_sits_on_the_quarter.py      (a few seconds)
"""
import json
import os
import random
import sys
from fractions import Fraction as F
from itertools import product
from math import comb

import numpy as np
import sympy as sp

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.join(HERE, "..", "data", "ibm_block_cpsi_saturation_may2026",
                   "block_cpsi_saturation_hardware_ibm_kingston_20260508T032749Z.json")


def check(label, ok):
    print(("  ok    " if ok else "  FAIL  ") + label)
    if not ok:
        raise SystemExit(1)


def pop(a):
    return bin(a).count("1")


def heights(sq, N):
    """Weight on each height 0..N from the table of |rho_ab|^2."""
    out = [0] * (N + 1)
    for a, b in product(range(2 ** N), repeat=2):
        out[pop(a ^ b)] += sq[a][b]
    return out


def block(sq, N, n):
    """C_block between n and n+1 excitations, from the table of |rho_ab|^2."""
    return sum(sq[a][b] for a, b in product(range(2 ** N), repeat=2) if pop(a) == n and pop(b) == n + 1)


def pure(pops):
    """|rho_ab|^2 = p_a p_b for a pure state with populations p."""
    return [[p * q for q in pops] for p in pops]


def string(letter, N):
    out = np.array([[1]], dtype=complex)
    for _ in range(N):
        out = np.kron(out, letter)
    return out


print("1. Two sums over the heights, on random unnormalised mixed states with integer entries")
X, Z = np.array([[0, 1], [1, 0]], complex), np.diag([1, -1]).astype(complex)
rng = np.random.default_rng(20261230)
bad = bad_x = total = 0
nearest = F(0)
for N in (1, 2, 3, 4):
    TZ, TX = string(Z, N), string(X, N)
    for _ in range(20):
        A = rng.integers(-3, 4, (2 ** N, 2)) + 1j * rng.integers(-3, 4, (2 ** N, 2))
        m = A @ A.conj().T                                   # rank <= 2; small integers, exact in floats
        trace, purity = int(np.trace(m).real), int(np.trace(m @ m).real)
        overlap = int(np.trace(m @ (TZ @ m @ TZ)).real)      # the turn done as a matrix product
        overlap_x = int(np.trace(m @ (TX @ m @ TX)).real)
        sq = [[int(q.real) ** 2 + int(q.imag) ** 2 for q in row] for row in m]
        h = heights(sq, N)
        even, odd = sum(h[0::2]), sum(h[1::2])
        blocks = [block(sq, N, n) for n in range(N)]
        misses = [even + odd != purity, even - odd != overlap, overlap < 0, purity > trace ** 2, 4 * sum(blocks) > purity]
        for n, c in enumerate(blocks):
            Pn, Pn1 = (np.diag([float(pop(a) == k) for a in range(2 ** N)]) for k in (n, n + 1))
            misses += [c != int(np.trace(Pn @ m @ Pn1 @ m).real), 2 * c > odd]       # the block by projectors
        bad += any(misses)
        bad_x += even - odd != overlap_x
        nearest = max(nearest, F(4 * sum(blocks), purity))
        total += 1
check(f"even + odd = purity, even - odd = overlap >= 0, 2 C_block <= odd, 4 * (sum of all C_block) <= purity: {bad} misses in {total}", bad == 0)
check(f"the turn about X in place of the turn about Z: {bad_x} misses in {total}, so the check can fail", bad_x > 0)
print(f"        (the last bound is not idle: the sum reaches {float(nearest):.3f} of the purity)")
amps = [rng.integers(-3, 4, 2 ** N) + 1j * rng.integers(-3, 4, 2 ** N) for N in (1, 2, 3, 4) for _ in range(10)]
bad = 0
for v in amps:                                               # odd = (1 - <Z^N>^2)/2 for a pure state, times trace^2
    p = [int(abs(q.real) ** 2 + abs(q.imag) ** 2) for q in v]
    turn = sum(q * (-1) ** pop(a) for a, q in enumerate(p))
    bad += 2 * sum(heights(pure(p), pop(len(p) - 1))[1::2]) != sum(p) ** 2 - turn ** 2
check(f"pure states: odd = (1 - <Z^N>^2)/2: {bad} misses in {len(amps)}", bad == 0)
print("   each of the three conditions is needed")
two = [[F(0)] * 8 for _ in range(8)]                          # equal mixture of (|001>+|011>)/sqrt2 and (|010>+|110>)/sqrt2
for pair in ((1, 3), (2, 6)):
    for a, b in product(pair, repeat=2):
        two[a][b] = F(1, 16)
h = heights(two, 3)
check(f"not pure: purity {sum(h)}, overlap {h[0] + h[2] - h[1] - h[3]}, all of odd in one block and its transpose, C_block = {block(two, 3, 1)}",
      (sum(h), h[0] + h[2] - h[1] - h[3], h[1] + h[3] - 2 * block(two, 3, 1), block(two, 3, 1)) == (F(1, 2), 0, 0, F(1, 8)))
uneven = pure([F(3, 4), F(1, 4)])
h = heights(uneven, 1)
check(f"not orthogonal: pure, overlap {h[0] - h[1]}, C_block = {block(uneven, 1, 0)}", (h[0] - h[1], block(uneven, 1, 0)) == (F(1, 4), F(3, 16)))
ghz = pure([F(1, 2), 0, 0, 0, 0, 0, 0, F(1, 2)])
h = heights(ghz, 3)
check(f"odd elsewhere, (|000>+|111>)/sqrt2: purity {sum(h)}, overlap {sum(h[0::2]) - sum(h[1::2])}, blocks {[int(block(ghz, 3, n)) for n in range(3)]}",
      sum(h) == 1 and sum(h[0::2]) == sum(h[1::2]) and all(block(ghz, 3, n) == 0 for n in range(3)))

print("2. Pure states on the counts n and n+1, weight p on the one and 1 - p on the other")
u = sp.symbols("u")
rnd = random.Random(5)
for N, n, p in [(1, 0, F(1, 4)), (3, 1, F(9, 13)), (3, 1, F(1, 2)), (4, 2, F(13, 15))]:
    pops = [F(0)] * 2 ** N
    for k, w in ((n, p), (n + 1, 1 - p)):
        cells = [a for a in range(2 ** N) if pop(a) == k]
        parts = [rnd.randint(1, 9) for _ in cells]
        for a, q in zip(cells, parts):
            pops[a] = w * F(q, sum(parts))
    sq = pure(pops)
    h, c = heights(sq, N), block(sq, N, n)
    over = sum(h[0::2]) - sum(h[1::2])
    roots = {F(int(r.p), int(r.q)) for r in sp.solve(u ** 2 - u + sp.Rational(c.numerator, c.denominator), u)}
    check(f"N={N}, n={n}, p={p}: C_block = {c} = p(1-p), overlap {over} = (1-2p)^2 = 1 - 4 C_block, roots {sorted(map(str, roots))}",
          c == p * (1 - p) and over == (1 - 2 * p) ** 2 == 1 - 4 * c and roots == {p, 1 - p})

print("   the turn by any angle: overlap = sum over d of W_d cos(d theta), d the difference of the two counts")


def overlap_turned(m, N, theta):
    """Tr(m U m U+) with U = diag(1, e^(i theta)) on every qubit, as a product of matrices."""
    U = sp.eye(1)
    for _ in range(N):
        U = sp.kronecker_product(U, sp.diag(1, sp.exp(sp.I * theta)))
    return sp.simplify(sp.expand((m * U * m * U.H).trace(), complex=True))


def by_label(sq, N, label):
    out = [0] * (N + 1)
    for a, b in product(range(2 ** N), repeat=2):
        out[label(a, b)] += sq[a][b]
    return out


draw = np.random.default_rng(60)                             # a generator of its own, the draws of section 5 stay as they are
bad = bad_h = 0
for N in (1, 2, 2, 3):                                       # mixed states with integer entries, a turn by 60 degrees
    A = draw.integers(-2, 3, (2 ** N, 2)) + 1j * draw.integers(-2, 3, (2 ** N, 2))
    m = sp.Matrix(2 ** N, 2 ** N, lambda a, b: sum((int(q.real) + sp.I * int(q.imag)) for q in (A[a] * A[b].conj())))
    sq = [[int(sp.expand(m[a, b] * sp.conjugate(m[a, b]))) for b in range(2 ** N)] for a in range(2 ** N)]
    direct = overlap_turned(m, N, sp.pi / 3)
    by_count, by_height = (sum(w * sp.cos(d * sp.pi / 3) for d, w in enumerate(by_label(sq, N, label)))
                           for label in (lambda a, b: abs(pop(a) - pop(b)), lambda a, b: pop(a ^ b)))
    bad += sp.simplify(direct - by_count) != 0
    bad_h += sp.simplify(direct - by_height) != 0
check(f"four mixed states turned by 60 degrees: {bad} misses; with the height in the place of d {bad_h} misses, so the check can fail", bad == 0 and bad_h > 0)
r2, r3, r6 = (1 / sp.sqrt(k) for k in (2, 3, 6))
for name, N, v, want in [                                    # overlaps at 60, 90 and 180 degrees, on the ceiling 3/4, 1/2, 0
        ("on the ceiling, (|001> + (|011> + i sqrt2 |110>)/sqrt3)/sqrt2", 3, {1: r2, 3: r6, 6: sp.I * r3}, ("3/4", "1/2", "0")),
        ("(|000>+|111>)/sqrt2", 3, {0: r2, 7: r2}, ("0", "1/2", "0")),
        ("(|00>+|11>)/sqrt2", 2, {0: r2, 3: r2}, ("1/4", "0", "1")),
        ("two qubits along X", 2, {a: sp.Rational(1, 2) for a in range(4)}, ("9/16", "1/4", "0"))]:
    vec = sp.Matrix([v.get(a, 0) for a in range(2 ** N)])
    got = [overlap_turned(vec * vec.H, N, sp.pi / k) for k in (3, 2, 1)]
    check(f"{name}: {', '.join(map(str, got))} at 60, 90, 180 degrees", got == [sp.Rational(w) for w in want])

print("3. The level: two pure states with CPsi = purity * (sum of moduli)/3 = 1/4")
co, si = sp.sqrt((1 + sp.sqrt(7) / 4) / 2), sp.sqrt((1 - sp.sqrt(7) / 4) / 2)      # sin 2a = 3/4
for name, v, conc_want, over_want in [("|00>, |10>", (co, 0, si, 0), 0, sp.Rational(7, 16)),
                                      ("|00>, |11>", (co, 0, 0, si), sp.Rational(3, 4), 1)]:
    r, T = sp.Matrix(4, 4, lambda a, b: v[a] * v[b]), sp.diag(1, -1, -1, 1)
    cpsi = sp.simplify((r * r).trace() * sum(r[a, b] for a in range(4) for b in range(4) if a != b) / 3)
    conc, over = sp.simplify(2 * sp.Abs(v[0] * v[3] - v[1] * v[2])), sp.simplify((r * T * r * T).trace())
    check(f"{name}: CPsi = {cpsi}, concurrence {conc}, overlap with the turned copy {over}",
          sp.simplify(cpsi - sp.Rational(1, 4)) == 0 and sp.simplify(conc - conc_want) == 0 and sp.simplify(over - over_want) == 0)

print("4. Even against odd heights, and height k against height N - k")
x, y, z = sp.symbols("x y z", real=True)
r = (sp.eye(2) + x * sp.Matrix([[0, 1], [1, 0]]) + y * sp.Matrix([[0, -sp.I], [sp.I, 0]]) + z * sp.diag(1, -1)) / 2
sq = sp.Matrix(2, 2, lambda a, b: sp.expand(r[a, b] * sp.conjugate(r[a, b])))
check("one qubit: height 0 minus height 1 = (1 - 4 C_block)/2 + z^2/2",
      sp.expand(sq[0, 0] + sq[1, 1] - sq[0, 1] - sq[1, 0] - (1 - 4 * sq[0, 1]) / 2 - z ** 2 / 2) == 0)


def dicke_pair(N, n):
    return pure([F(1, 2 * comb(N, pop(a))) if pop(a) in (n, n + 1) else F(0) for a in range(2 ** N)])


symmetric, on = [], []
for N in range(1, 7):
    for n in range(N):
        sq = dicke_pair(N, n)
        h = heights(sq, N)
        on.append(block(sq, N, n) == F(1, 4))
        if h == h[::-1]:
            symmetric.append((N, n))
for N, n in ((2, 0), (3, 1)):
    print(f"        heights of (|D{n}>+|D{n + 1}>)/sqrt2 at N={N}: {[str(q) for q in heights(dicke_pair(N, n), N)]}")
check(f"(|D_n>+|D_n+1>)/sqrt2 has C_block = 1/4 for every n, N = 1..6; its heights are symmetric exactly at (N, n) = {symmetric}",
      all(on) and symmetric == [(1, 0), (3, 1), (5, 2)])
h = heights(pure([F(1, 2), 0, 0, F(1, 2)]), 2)
check(f"(|00>+|11>)/sqrt2: heights {[str(q) for q in h]}, overlap with the turned copy {h[0] - h[1] + h[2]}", h == [F(1, 2), 0, F(1, 2)])

print("5. Nobody stays: the slope of the purity on the ceiling")


def slope(rho, H, rates, jumps=()):
    """d/dt Tr rho^2 under -i[H, rho] + sum_l g_l (Z_l rho Z_l - rho) + sum_J (J rho J+ - {J+J, rho}/2)."""
    d = len(rho)
    out = -1j * (H @ rho - rho @ H)
    for l, g in enumerate(rates):
        s = np.array([1 - 2 * (a >> l & 1) for a in range(d)])
        out = out + g * (rho * np.outer(s, s) - rho)
    for J in jumps:
        K = J.conj().T @ J
        out = out + J @ rho @ J.conj().T - (K @ rho + rho @ K) / 2
    return 2 * float(np.trace(rho @ out).real)


half, none = np.zeros((4, 4), complex), np.zeros((4, 4))
half[:2, :2] = 0.5                                           # (|00> + |01>)/sqrt2: the terms differ in bit 0
check(f"(|00>+|01>)/sqrt2, rate 0.25 where the terms differ: slope {slope(half, none, (0.25, 0.5))}, on the bound -2 * 0.25",
      slope(half, none, (0.25, 0.5)) == -0.5)
check(f"the same with that qubit dark: slope {slope(half, none, (0.0, 0.5))}, it stays", slope(half, none, (0.0, 0.5)) == 0)
bad = swapped = 0
rates = (F(1, 7), F(2, 5), F(3, 11))
for _ in range(60):                                          # any pure state of three qubits, integer amplitudes
    v = [(int(a), int(b)) for a, b in draw.integers(-3, 4, (8, 2))]
    p = [a * a + b * b for a, b in v]
    entries = sum(2 * g * ((-1) ** ((a ^ b) >> l & 1) - 1) * p[a] * p[b] for l, g in enumerate(rates) for a in range(8) for b in range(8))
    z = [sum(q * (-1) ** (a >> l & 1) for a, q in enumerate(p)) for l in range(3)]
    formula = [-2 * sum(g * (sum(p) ** 2 - w * w) for g, w in zip(order, z)) for order in (rates, rates[::-1])]
    bad += entries != formula[0]
    swapped += entries != formula[1]
check(f"any pure state, light alone: slope = -2 sum_l gamma_l (1 - <Z_l>^2): {bad} misses in 60; with the rates in the wrong order {swapped}",
      bad == 0 and swapped > 0)
pair = np.zeros((4, 4), complex)
pair[np.ix_([0, 3], [0, 3])] = 0.5
check(f"(|00>+|11>)/sqrt2, not on the ceiling, rates 0.25 and 0.5: slope {slope(pair, none, (0.25, 0.5))}", slope(pair, none, (0.25, 0.5)) == -1.5)
worst = -np.inf
for trial in range(2000):
    N = 1 + trial % 3
    d, n = 2 ** N, int(rng.integers(0, N))
    v = np.zeros(d, complex)
    for k in (n, n + 1):
        cells = [a for a in range(d) if pop(a) == k]
        q = rng.normal(size=len(cells)) + 1j * rng.normal(size=len(cells))
        v[cells] = q / np.linalg.norm(q) / np.sqrt(2)
    rates = rng.uniform(0.02, 1, N)
    A, B = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)) for _ in range(2))
    pump = np.outer(v, rng.normal(size=d))                   # a jump that throws everything into the state itself
    worst = max(worst, slope(np.outer(v, v.conj()), A + A.conj().T, rates, (0.3 * B, pump)) / (2 * rates.min()))
check(f"2000 states on the ceiling, random H, a random jump, a pump into the state: slope / (2 gamma_min) at most {worst:.3f}", worst < -1)
# (at one qubit the light alone gives exactly -1; the random jump makes it strictly less)
g, kap = sp.symbols("gamma kappa", positive=True)
rest = kap / (kap + 2 * g)
sX, sZ, J = sp.Matrix([[0, 1], [1, 0]]), sp.diag(1, -1), sp.Matrix([[1, -1], [1, -1]]) / 2      # J = |+><-|
sY, (x, y, z) = sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.symbols("x y z", real=True)
r = (sp.eye(2) + x * sX + y * sY + z * sZ) / 2
drift = g * (sZ * r * sZ - r) + kap * (J * r * J.T - (J.T * J * r + r * J.T * J) / 2)
moves = [sp.expand((drift * s).trace()) for s in (sX, sY, sZ)]
check("one qubit under light gamma and the jump |+><-| at rate kappa: x' = kappa (1 - x) - 2 gamma x, y and z only fade",
      [sp.expand(a - b) for a, b in zip(moves, (kap * (1 - x) - 2 * g * x, -(2 * g + kap / 2) * y, -kap / 2 * z))] == [0, 0, 0])
check(f"at rest at x = {rest}", sp.simplify(moves[0].subs(x, rest)) == 0)
still = r.subs({x: rest, y: 0, z: 0})
cpsi = sp.simplify((still * still).trace() * (still[0, 1] + still[1, 0]))       # the coherences of one qubit add up to 1 at most
q = sp.symbols("q", positive=True)                           # q = kappa/gamma
on_level = [w for w in sp.Poly(sp.numer(sp.together(cpsi.subs(kap, q * g) - sp.Rational(1, 4))), q).nroots() if w.is_real and w > 0]
check(f"at rest: C_block = x^2/4, CPsi = x (1 + x^2)/2; CPsi = 1/4 at one pump only, kappa/gamma = {on_level[0]:.5f}, x = {on_level[0] / (on_level[0] + 2):.5f}",
      sp.simplify(still[0, 1] ** 2 - rest ** 2 / 4) == 0 and sp.simplify(cpsi - rest * (1 + rest ** 2) / 2) == 0 and len(on_level) == 1
      and [f"{on_level[0]:.3f}", f"{on_level[0] / (on_level[0] + 2):.3f}"] == ["1.471", "0.424"])
start = sp.Matrix([1, sp.I]) / sp.sqrt(2)                    # along +Y, on the ceiling
back = []
for t in (sp.pi / 4, sp.pi / 2):
    v = (sp.cos(t) * sp.eye(2) - sp.I * sp.sin(t) * sX) * start
    back.append(sp.simplify(4 * sp.Abs(v[0]) ** 2 * sp.Abs(v[1]) ** 2))
check(f"no light, H = X, a start along Y: 4 C_block goes 1, {back[0]}, {back[1]}", back == [0, 1])

print("6. Kingston, 2026-05-08, qubits 13 and 14")
P = {"I": np.eye(2), "X": X, "Y": np.array([[0, -1j], [1j, 0]]), "Z": Z}
WORDS = ["".join(w) for w in product("IXYZ", repeat=2)]
SHOTS = 4096


def word_heights(e):
    """Weight on the heights 0, 1, 2 from the 16 expectations: a word sits at its number of letters X, Y."""
    out = [0, 0, 0]
    for w in WORDS:
        out[sum(c in "XY" for c in w)] += e[w] * e[w] / 4
    return out


def resample(rho, gen):
    """One simulated tomography, nine settings of 4096 shots. A one-letter word is
    read from the setting with Z in the empty place: the counts of the stored ZZ words come out whole
    that way at all five delays, those of XX with XI and IX at none."""
    got = {"II": 1.0}
    for s in product("XYZ", repeat=2):
        probs = [max(0.0, float(np.trace(rho @ np.kron((P["I"] + i * P[s[0]]) / 2, (P["I"] + j * P[s[1]]) / 2)).real))
                 for i in (1, -1) for j in (1, -1)]
        n = gen.multinomial(SHOTS, np.array(probs) / sum(probs)) / SHOTS
        got[s[0] + s[1]] = n[0] - n[1] - n[2] + n[3]
        if s[1] == "Z":
            got[s[0] + "I"] = n[0] + n[1] - n[2] - n[3]
        if s[0] == "Z":
            got["I" + s[1]] = n[0] - n[1] + n[2] - n[3]
    return got


with open(RUN, encoding="utf-8") as fh:
    shots = json.load(fh)["t_snapshots"]
print("    | t | height 0 | height 1 | height 2 | purity lacking | overlap | distance |    4 C_block(0,1), 4 C_block(1,2), population of |00>")
gen, noise, apart, same = np.random.default_rng(7), [], 0.0, True
for s in shots:
    e = {k.replace(",", ""): F(v) for k, v in s["expectations"].items()}
    h = word_heights(e)
    lack, over, dist = 1 - sum(h), h[0] - h[1] + h[2], 1 - 2 * h[1]
    rho4 = [[[sum(e[w] * int(part(np.kron(P[w[0]], P[w[1]])[a, b])) for w in WORDS) for part in (np.real, np.imag)]
             for b in range(4)] for a in range(4)]           # 4 rho in fractions, real and imaginary part
    table = [[(re * re + im * im) / 16 for re, im in row] for row in rho4]
    same &= heights(table, 2) == h                           # the cells of rho against the words, exactly
    c01, c12 = block(table, 2, 0), block(table, 2, 1)
    apart = max(apart, abs(float(c01) - s["C_block_n0"]), abs(float(c12) - s["C_block_n1"]), abs(float(sum(h)) - s["purity_rho"]))
    vals, vecs = np.linalg.eigh(np.array([[complex(re, im) for re, im in row] for row in rho4]) / 4)
    vals = np.clip(vals, 0, None)
    fit = (vecs * (vals / vals.sum())) @ vecs.conj().T
    sim = np.array([word_heights(resample(fit, gen)) for _ in range(400)])
    noise.append([*sim.std(axis=0), sim.sum(axis=1).std(), (sim[:, 0] - sim[:, 1] + sim[:, 2]).std(), 2 * sim[:, 1].std()])
    print(f"    | {s['t_us']:.0f} | " + " | ".join(f"{float(q):.3f}" for q in (*h, lack, over, dist))
          + f" |    {float(4 * c01):.4f}, {float(4 * c12):.6f}, {float(rho4[0][0][0] / 4):.3f}")
check("the cells of rho give the same heights as the words, exactly", same)
check(f"C_block and purity as the file recorded them on the day, largest difference {apart:.0e}", apart < 8 * np.finfo(float).eps)
print("    simulated shot noise per column, row by row:")
for s, row in zip(shots, noise):
    print(f"      {s['t_us']:4.0f}  " + "  ".join(f"{q:.3f}" for q in row))
print("done")
