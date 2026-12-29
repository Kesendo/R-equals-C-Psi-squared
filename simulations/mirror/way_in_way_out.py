"""Gate for the section "In, through the mirror, and out" of experiments/mirror/PI_AS_TIME_REVERSAL.md and for what
reflections/ON_HAVING_A_COAT_TURNED.md and reflections/ON_THE_SECOND_VIOLIN.md say of it

A run of length t under L (bonds of XX, YY, ZZ; each bit under a light of its own along Z), the mirror
Pi: M -> M^T X^(xN) (I -> X, X -> I, Y -> iZ, Z -> iY on every bit), sigma the sum of the lights:

    exp(Lt) Pi exp(Lt) = exp(-2 sigma t) Pi,    (Pi exp(Lt))^2 = exp(-2 sigma t) Pi^2,    (Pi exp(Lt))^4 = exp(-4 sigma t)
    exp(Lb) Pi exp(La) = exp(-2 sigma a) exp(L(b - a)) Pi, two runs of unequal length

Everything is exact, in whole numbers and fractions; the one float is the number printed for the run of March 2026.
  1  the mirror and the light on the 64 words of three bits: no word stays where it is, and what the light takes
     from a word and from its image adds up to the same for all
  2  the rule behind the walk, Pi L = -(L + 2 sigma) Pi, on every cell |a><b|, and what breaks it; it gives the
     lines above for all times
  3  the walk itself on random starts, order by order in t: a second route, with the controls that must fail
  4  the run of March 2026: what simulations/disprove_gamma_is_time.py measured as 0.388435
  5  without the mirror: which numbers outlast a light on every bit
PASS lines are checks. Output: simulations/results/way_in_way_out.txt (a few seconds)
"""
import itertools
import math
import random
import re
import sys
from fractions import Fraction as F
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
RESULTS = Path(__file__).resolve().parents[1] / "results"
LINES, FAILED = [], []


def say(text):
    print(text)
    LINES.append(text)


def check(text, ok):
    say(f"{'PASS' if ok else 'FAIL'}  {text}")
    if not ok:
        FAILED.append(text)


# ---- pages: d x d tables of (real, imaginary) pairs, whole numbers or fractions ----
def hamiltonian(n, bonds, field=()):             # bonds (s, t, x, y, z): x XX + y YY + z ZZ; field: a Z on each bit named
    d = 1 << n
    h = [[sum(1 - 2 * ((a >> s) & 1) for s in field) if a == b else 0 for b in range(d)] for a in range(d)]
    for s, t, x, y, z in bonds:
        for a in range(d):
            alike = ((a >> s) ^ (a >> t)) & 1 == 0
            h[a][a] += z if alike else -z
            h[a ^ (1 << s) ^ (1 << t)][a] += x - y if alike else x + y
    return [[(k, v) for k, v in enumerate(row) if v] for row in h]


def law(m, h, light):                            # L(M) = -i[H, M] + sum_l light_l (Z_l M Z_l - M)
    d = len(m)
    out = []
    for a in range(d):
        row = []
        for b in range(d):
            re_, im = 0, 0
            for k, v in h[a]:
                re_ += v * m[k][b][0]
                im += v * m[k][b][1]
            for k, v in h[b]:
                re_ -= v * m[a][k][0]
                im -= v * m[a][k][1]
            fade = 2 * sum(g for s, g in enumerate(light) if ((a ^ b) >> s) & 1)
            row.append((im - fade * m[a][b][0], -re_ - fade * m[a][b][1]))
        out.append(row)
    return out


def flip(m, s):                                  # X_s M X_s
    return [[m[a ^ (1 << s)][b ^ (1 << s)] for b in range(len(m))] for a in range(len(m))]


def cell(d, *where):
    return [[(int((a, b) in where), 0) for b in range(d)] for a in range(d)]


def swap(m):
    return [list(r) for r in zip(*m)]


def turn(m):
    return [r[::-1] for r in m]


def mirror(m):                                   # M^T X^(xN)
    return turn(swap(m))


def flip_every_bit(m):                           # X^(xN) M X^(xN)
    return [r[::-1] for r in m[::-1]]


def scale(m, c):
    return [[(c * x, c * y) for x, y in r] for r in m]


def plus(a, b):
    return [[(x[0] + y[0], x[1] + y[1]) for x, y in zip(r, s)] for r, s in zip(a, b)]


def prices(p, moves, d):                         # the numbers c with p L = -(L + c) p, cell by cell; None where there is none
    out = set()
    for a in range(d):
        for b in range(d):
            c = cell(d, (a, b))
            rest = plus(p(moves(c)), moves(p(c)))
            i, j = next((i, j) for i in range(d) for j in range(d) if p(c)[i][j] == (1, 0))
            x = rest[i][j]
            alone = all(v == (0, 0) for k, r in enumerate(rest) for q, v in enumerate(r) if (k, q) != (i, j))
            out.add((-x[0], -x[1]) if alone else None)
    return out


def run(series, h, light, order):                # series[n] is the coefficient of t^n; multiply by exp(Lt)
    zero = scale(series[0], 0)
    out = [zero] * (order + 1)
    for j, p in enumerate(series):
        for k in range(order - j + 1):
            out[j + k] = plus(out[j + k], scale(p, F(1, math.factorial(k))))
            if k < order - j:
                p = law(p, h, light)
    return out


def powers(m, h, light, order):                  # M, L(M), L(L(M)), ...
    out = [m]
    for _ in range(order):
        out.append(law(out[-1], h, light))
    return out


def in_and_out(m, h, light, order):              # exp(Lb) Pi exp(La) M: [j, k] is the coefficient of a^j b^k
    return {(j, k): scale(p, F(1, math.factorial(j) * math.factorial(k)))
            for j, seen in enumerate(powers(m, h, light, order))
            for k, p in enumerate(powers(mirror(seen), h, light, order - j))}


def difference_left(m, h, light, order, rate):   # exp(-rate a) exp(L(b - a)) M, the same way
    out = {(j, k): scale(m, 0) for j in range(order + 1) for k in range(order + 1 - j)}
    for n, p in enumerate(powers(m, h, light, order)):
        for i in range(order + 1 - n):
            for r in range(n + 1):
                c = F((-rate) ** i * (-1) ** r * math.comb(n, r), math.factorial(i) * math.factorial(n))
                out[i + r, n - r] = plus(out[i + r, n - r], scale(p, c))
    return out


def is_faded(series, m, rate):                   # series == exp(-rate t) * m, order by order
    return all(c == scale(m, F((-rate) ** n, math.factorial(n))) for n, c in enumerate(series))


def bonds_of(kind, pairs, rng):
    out = []
    for s, t in pairs:
        x = rng.choice((1, 2, 3, -1, -2))
        z = rng.choice((-3, 4, 5))
        out.append((s, t, x, -7 if kind == "XYZ" else x, {"XY": 0, "Heisenberg": x}.get(kind, z)))
    return out


def systems(rng):
    for n, pairs in ((1, []), (2, [(0, 1)]), (3, [(0, 1), (1, 2)]), (3, [(0, 1), (1, 2), (0, 2)])):
        for kind in ("XY", "Heisenberg", "XXZ", "XYZ") if pairs else ("no bond",):
            bonds = bonds_of(kind, pairs, rng) if pairs else []
            yield n, kind, len(pairs), hamiltonian(n, bonds), [rng.choice((1, 2, 3, 5)) for _ in range(n)]


def section_1():
    say("1  The mirror on the words of three bits")
    one = {"I": ((1, 0), (0, 1)), "X": ((0, 1), (1, 0)), "Y": ((0, -1j), (1j, 0)), "Z": ((1, 0), (0, -1))}

    def page(word):
        m = [[1]]
        for c in word:
            m = [[x * y for x in r for y in s] for r in m for s in one[c]]
        return [[(int(complex(x).real), int(complex(x).imag)) for x in r] for r in m]

    words = ["".join(w) for w in itertools.product("IXYZ", repeat=3)]
    pages = {w: page(w) for w in words}
    units = ((1, 0), (0, 1), (-1, 0), (0, -1))
    image = {}
    for w in words:
        got = mirror(pages[w])
        hits = [v for v in words for u in units
                if got == [[(u[0] * x - u[1] * y, u[0] * y + u[1] * x) for x, y in r] for r in pages[v]]]
        image[w] = hits[0] if len(hits) == 1 else None

    check("each of the 64 words goes to one other word, up to a phase", None not in image.values()
          and len(set(image.values())) == 64 and all(image[w] != w for w in words))
    light, dark = [1, 2, 5], [[] for _ in range(8)]                # three unequal lights, no bond
    taken = {}
    for w in words:
        faded = law(pages[w], dark, light)
        taken[w] = next((c for c in range(2 * sum(light) + 1) if faded == scale(pages[w], -c)), None)
    check("the light alone only makes a word fade; from a word and from its image it takes twice the sum of the lights together",
          None not in taken.values() and all(taken[w] + taken[image[w]] == 2 * sum(light) for w in words))
    check("from 8 of the 64 words it takes nothing, the words of I and Z alone",
          [w for w in words if taken[w] == 0] == [w for w in words if set(w) <= {"I", "Z"}]
          and sum(taken[w] == 0 for w in words) == 8)


def section_2(rng):
    say("\n2  Pi L = -(L + c) Pi, with c found on every cell |a><b|")
    whole, half, count = True, True, 0
    for n, _, pairs, h, light in systems(rng):
        d, two_sigma = 1 << n, {(2 * sum(light), 0)}

        def moves(m):
            return law(m, h, light)

        whole &= prices(mirror, moves, d) == two_sigma
        count += d * d
        if pairs:
            half &= prices(swap, moves, d) != two_sigma and prices(turn, moves, d) != two_sigma
    check(f"c is 2 sigma on every one of the {count} cells of 13 systems (one to three bits; XY, Heisenberg, XXZ, XYZ; open chain and ring)", whole)
    check("either half of the mirror alone misses it in each of the 12 where bits are coupled", half)
    chain, light = [(0, 1, 1, 1, 1), (1, 2, 1, 1, 1)], [1, 2, 3]
    h, bent = hamiltonian(3, chain), hamiltonian(3, chain, field=[0])
    in_a_field = prices(mirror, lambda m: law(m, bent, light), 8)
    across = prices(mirror, lambda m: plus(law(m, h, light), plus(flip(m, 0), scale(m, -1))), 8)
    check("with a field along Z on one bit every cell has a c, but not all have the same", len(in_a_field) > 1 and None not in in_a_field)
    check("with a light along X on one bit there is no c at all", across == {None})


def section_3(rng):
    say("\n3  The walk itself, on random starts, order by order in t (up to t^6 for one and two bits, t^4 for three)")
    seen = {"one": True, "two": True, "four": True, "unequal": True}
    controls = {"no mirror": [], "only the halves swapped": []}
    for n, kind, pairs, h, light in systems(rng):
        d, order, sigma = 1 << n, 6 if n < 3 else 4, sum(light)
        start = [[(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(d)] for _ in range(d)]
        first = [start] + [scale(start, 0)] * order
        out = run([mirror(c) for c in run(first, h, light, order)], h, light, order)
        seen["one"] &= is_faded(out, mirror(start), 2 * sigma)
        seen["unequal"] &= in_and_out(start, h, light, order) == difference_left(mirror(start), h, light, order, 2 * sigma)
        series = first
        for look in range(1, 5):
            series = [mirror(c) for c in run(series, h, light, order)]
            if look == 2:
                seen["two"] &= is_faded(series, flip_every_bit(start), 2 * sigma)
            elif look == 4:
                seen["four"] &= is_faded(series, start, 4 * sigma)
        if pairs:
            for name, p in (("no mirror", lambda m: m), ("only the halves swapped", swap)):
                series = first
                for _ in range(4):
                    series = [p(c) for c in run(series, h, light, order)]
                controls[name].append(is_faded(series, start, 4 * sigma))
    check("in, the mirror, out: the mirror image of the start times exp(-2 sigma t)", seen["one"])
    check("in for a, the mirror, out for b: the mirror image of the start run on for b - a, times exp(-2 sigma a)", seen["unequal"])
    check("a run and a look, twice: the start with every bit turned over, times exp(-2 sigma t)", seen["two"])
    check("a run and a look, four times: the start itself, times exp(-4 sigma t)", seen["four"])
    check(f"four runs do not give it back with {' or with '.join(controls)} in place of the mirror",
          not any(any(v) for v in controls.values()))


def section_4():
    say("\n4  The run of March 2026: three bits, Heisenberg bonds of strength 1, a light of 0.05 on each, five units in and five out")
    h, light = hamiltonian(3, [(0, 1, 1, 1, 1), (1, 2, 1, 1, 1)]), [F(1, 20)] * 3
    sigma, t = sum(light), 5
    quiet, far = cell(8, (0, 0), (7, 7)), cell(8, (0, 7), (7, 0))
    cat = plus(quiet, far)                       # times one half
    check("the start is the cat state, and the mirror gives it back at the first look", mirror(cat) == cat)
    check("its quiet half stands still and its far half fades at 2 sigma; the mirror exchanges the two",
          law(quiet, h, light) == scale(cat, 0) and law(far, h, light) == scale(far, -2 * sigma)
          and mirror(quiet) == far and mirror(far) == quiet)
    fade = math.exp(-float(2 * sigma * t))       # so in, mirror, out is: quiet * fade + far * fade
    say(f"      so what comes out is the start times exp(-2 sigma t) = exp(-{2 * sigma * t}) = {fade:.4f}")
    text = (RESULTS / "disprove_gamma_is_time.txt").read_text(encoding="utf-8")
    recorded = re.search(r"D\(rho\(t=10\), rho\(t=0\)\) = ([0-9.]+)", text).group(1)
    check(f"the distance recorded then, {recorded}, is (1 - exp(-3/2))/2 = {(1 - fade) / 2:.6f}", recorded == f"{(1 - fade) / 2:.6f}")
    dark = [0] * 3
    check("this start tests the light's half of the mirror only: the bonds move nothing in either half of it, and turning over one half alone exchanges the two as well",
          law(quiet, h, dark) == law(far, h, dark) == scale(cat, 0) and turn(quiet) == far and turn(far) == quiet)


def section_5():
    say("\n5  Without the mirror: three bits in a row, Heisenberg bonds, a light on each")
    n, d, p = 3, 8, 1_000_000_009                # p = 1 mod 4, so there is a root of -1
    pair = hamiltonian(2, [(0, 1, 1, 1, 1)])
    check("a bond XX + YY + ZZ is twice the exchange of its two bits, less one",
          [dict(row) for row in pair] == [{0: 1}, {1: -1, 2: 2}, {1: 2, 2: -1}, {3: 1}])
    h, light = hamiltonian(n, [(0, 1, 1, 1, 1), (1, 2, 1, 1, 1)]), [1, 2, 3]
    root = next(r for r in (pow(x, (p - 1) // 4, p) for x in range(2, 50)) if r * r % p == p - 1)
    rows = [[(x + root * y) % p for r in law(cell(d, (a, b)), h, light) for x, y in r] for a in range(d) for b in range(d)]
    still = all(law(m, h, light) == scale(m, 0) for up in range(n + 1)
                for m in [cell(d, *((a, a) for a in range(d) if bin(a).count("1") == up))])
    rank = 0
    for col in range(d * d):
        pivot = next((r for r in range(rank, len(rows)) if rows[r][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = pow(rows[rank][col], -1, p)
        for r in range(rank + 1, len(rows)):
            if rows[r][col]:
                c = rows[r][col] * inv % p
                rows[r] = [(x - c * y) % p for x, y in zip(rows[r], rows[rank])]
        rank += 1
    check("the evenly filled states with 0, 1, 2 and 3 bits up stand still", still)
    check(f"and nothing else does: 64 - {rank} = {64 - rank}", rank == 60)
    no_bond = [[] for _ in range(d)]
    spared = [(a, b) for a in range(d) for b in range(d) if law(cell(d, (a, b)), no_bond, light) == scale(cell(d), 0)]
    check("the light spares the cells |a><a| alone", spared == [(a, a) for a in range(d)])
    say("      so nothing turns for ever without fading either: what never fades lies on those cells, and -i[H, M] of such an M has nothing on them")


if __name__ == "__main__":
    section_1()
    section_2(random.Random(1225))
    section_3(random.Random(2026))
    section_4()
    section_5()
    say(f"\n{'FAILED: ' + '; '.join(FAILED) if FAILED else 'ALL PASS'}")
    (RESULTS / "way_in_way_out.txt").write_text("\n".join(LINES) + "\n", encoding="utf-8", newline="\n")
    raise SystemExit(1 if FAILED else 0)
