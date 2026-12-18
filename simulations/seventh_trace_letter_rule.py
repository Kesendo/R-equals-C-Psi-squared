"""Gate: why a bond counts by its letter, the touch rule read on the letter cube
(docs/proofs/PROOF_TOUCH_RULE_LETTERS.md). Every comparison exact.

A Pauli term g*P_m*Q_q of H, m a site of the triangle, q off it and touched by nothing else, taken twice on the time
circle of the seventh trace's proof (its section 2): q traced gives 1 on one side and 0 across sides; at m the two
insertions of P pass a change sigma^(+-) of m's state with eps(P) = (chi_X(P) + chi_Y(P))/2, the eigenvalue of the
height map on P (1, 0, 0, -1 for I, X, Y, Z), since the height map is (Ad_X + Ad_Y)/2 on one site and
P sigma^(+-) P = eps(P) sigma^(+-) + (chi_X - chi_Y)/2 sigma^(-+). On a side: no change 1/2, two changes with stretches
l1, l2: (l1^2 + l2^2)/2 + eps*l1*l2 = 1/2 - k(P)*l1*l2, k = k_X + k_Y.

  (A) one site: the loop's two hops at m in their eight placements and the site without them, four positions, two rate
      points; each letter's two insertions on each side against 1/2, (x^2 + (1-x)^2)/2 + eps*x*(1-x) and, where the site
      jumps, 1/3 + eps/6; on each side X with Y, X with Z, Y with Z nothing; on each side a hopping bond's share (X + Y)/4
      against the circle's hop ladders, and a ZZ bond's Z/4 against the closed (closed z)^2/8; the height map (Ad_X + Ad_Y)/2
  (B) the circle at N = 4, q = 3, the loop 1, 1, i on (0, 1, 2), m = 0, 1, 2: all nine P_m Q_q equal
      (k/2)*R(Z_m Z_q) + (1 - k/2)*R(Z_q) as polynomials in the rates, on the part in which q holds no rate, every
      monomial a height and an arrow at two different sites; the hopping bond R(ZZ) + R(Z_q); the hopping bond with DM
      at four (J, D) equal to (J^2 + D^2) times that, its cross terms included
  (C) the generator: the part of Tr((L + c/2)^7) of second degree in the rates, by the CRT, at two rate points with
      q's rates zero: the nine terms against the rule, the circle equal to it for all ten terms, the first and third
      centred traces zero for all ten, g^2 alone
  controls that must fail: the k = 1 rule on Z_m X_q, the ZZ value on X_m Z_q, (A) with eps(Z) set to 0
"""
import itertools
import math
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import seventh_moment_degree_four as G  # noqa: E402

g = G.g
FAILS = []


def check(label, ok, detail=""):
    print(("[PASS] " if ok else "[FAIL] ") + label + (f"  ({detail})" if detail else ""))
    if not ok:
        FAILS.append(label)


LET = {"I": np.eye(2, dtype=complex), "X": np.array([[0, 1], [1, 0]], dtype=complex),
       "Y": np.array([[0, -1j], [1j, 0]], dtype=complex), "Z": np.diag([1, -1]).astype(complex)}
EPS = {"I": 1, "X": 0, "Y": 0, "Z": -1}
K = {"I": 0, "X": 1, "Y": 1, "Z": 2}
HALF = Fraction(1, 2)


# ---- (A) one site ----------------------------------------------------------------------------------------------

def free_c(at0, atw, free_ops, w):
    """G.circ_free summing complex terms (a cross pair X, Y has imaginary orders that cancel): (re, im)."""
    k = len(free_ops)
    arcs = [w, 1 - w] if at0 is not None else [Fraction(1)]
    re = im = Fraction(0)
    for assign in itertools.product(range(len(arcs)), repeat=k):
        groups = [[i for i in range(k) if assign[i] == a] for a in range(len(arcs))]
        for perms in itertools.product(*[list(itertools.permutations(g_)) for g_ in groups]):
            vol = math.prod((arcs[a] ** len(perms[a]) / math.factorial(len(perms[a])) for a in range(len(arcs))), start=Fraction(1))
            seq = ([at0] if at0 is not None else []) + [free_ops[i] for i in perms[0]]
            if at0 is not None:
                seq += [atw] + [free_ops[i] for i in perms[1]]
            M = np.eye(4, dtype=complex)
            for O in seq:
                M = O @ M
            tr = np.trace(M)
            re += vol * Fraction(tr.real)
            im += vol * Fraction(tr.imag)
    return re, im


def one_site(eps):
    Lm, Lp = G.circ_left(G.CIRC_LOSS), G.circ_left(G.CIRC_GAIN)
    Rm, Rp = G.circ_right(G.CIRC_LOSS), G.circ_right(G.CIRC_GAIN)
    L = {P: G.circ_left(LET[P]) for P in LET}
    R = {P: G.circ_right(LET[P]) for P in LET}
    words = [(None, None, None), (Lm, Lp, "ket"), (Lp, Lm, "ket"), (Rm, Rp, "bra"), (Rp, Rm, "bra"),
             (Lm, Rp, "jump"), (Rm, Lp, "jump"), (Lp, Rm, "jump"), (Rp, Lm, "jump")]
    ok_letters, ok_cross, ok_bonds, n = True, True, True, 0
    for (gd, gu), w in itertools.product(((5, 1), (2, 7)), (Fraction(1, 3), Fraction(2, 7), Fraction(5, 11), Fraction(3, 4))):
        Gm = G.circ_site_rates(gd, gu)
        for a0, aw, kind in words:
            jump = [Gm] if kind == "jump" else []
            lead = G.circ_free(a0, aw, jump, w)
            hop = {"ket": HALF * G.circ_free(a0, aw, jump + [Lm, Lp], w) / lead,     # the far site's 1/2 included
                   "bra": HALF * G.circ_free(a0, aw, jump + [Rm, Rp], w) / lead}
            # a ZZ bond per side, the seventh trace's (closed z)^2/8: 1/8 unchanged, (2w - 1)^2/8 changed, 1/24 where it jumps
            zz_changed = (2 * w - 1) ** 2 / 8
            zz = {side: (Fraction(1, 24) if kind == "jump" else zz_changed if kind == side else Fraction(1, 8))
                  for side in ("ket", "bra")}
            for side, Ops in (("ket", L), ("bra", R)):
                for P in "IXYZ":
                    val = HALF * G.circ_free(a0, aw, jump + [Ops[P], Ops[P]], w) / lead
                    if kind == "jump":
                        pred = Fraction(1, 3) + Fraction(eps[P], 6)
                    elif kind == side:
                        pred = HALF * (w * w + (1 - w) * (1 - w)) + eps[P] * w * (1 - w)
                    else:
                        pred = HALF
                    ok_letters &= val == pred
                    n += 1
                for A, B in (("X", "Y"), ("X", "Z"), ("Y", "Z")):
                    ok_cross &= free_c(a0, aw, jump + [Ops[A], Ops[B]], w) == (0, 0)
                x = HALF * G.circ_free(a0, aw, jump + [Ops["X"], Ops["X"]], w) / lead
                y = HALF * G.circ_free(a0, aw, jump + [Ops["Y"], Ops["Y"]], w) / lead
                z = HALF * G.circ_free(a0, aw, jump + [Ops["Z"], Ops["Z"]], w) / lead
                ok_bonds &= (x + y) / 4 == hop[side] and z / 4 == zz[side] and x + y - z == HALF
    return ok_letters, ok_cross, ok_bonds, n


# ---- (B) the circle ------------------------------------------------------------------------------------------------

def term_parts(ops, g_=1.0):
    """a Pauli term g * prod ops[site] in -i*ad_H: -i*g from the left, +i*g from the right."""
    return [(-1j * g_, {s: G.circ_left(LET[p]) for s, p in ops.items()}),
            (1j * g_, {s: G.circ_right(LET[p]) for s, p in ops.items()})]


def circle_parts(N, deg, parts):
    """G.circle for arbitrary parts: parts[k] = [(coef, {site: map}) on the ket, on the bra]; one part at 0, the others
    in every order, a side per part; the part of degree deg in the rates as {monomial: (re, im)}."""
    P = G.circ_powers(deg)
    n = len(parts)
    total = {}
    for rest in itertools.permutations(range(1, n)):
        order = (0,) + rest
        pos = {k: i for i, k in enumerate(order)}
        for sides in itertools.product(range(2), repeat=n):
            coef = (Fraction(1), Fraction(0))
            ops = []
            for k in range(n):
                c, o = parts[k][sides[k]]
                coef = G.circ_gmul(coef, G.circ_fr(complex(c)))
                ops.append(o)
            acc = [((0,) * (2 * N), [], (Fraction(1), Fraction(0)))]
            for l in range(N):
                t = sorted((pos[k], k) for k in range(n) if l in ops[k])
                seq = [ops[k][l] for _, k in t]
                if not t:
                    arcs = [frozenset(range(n))]
                else:
                    arcs = []
                    for i in range(len(t)):
                        p, q = t[i][0], t[(i + 1) % len(t)][0]
                        arcs.append(frozenset(range(p, q)) if q > p else frozenset(list(range(p, n)) + list(range(0, q))))
                terms = []
                r = len(arcs)
                for ks in itertools.product(range(deg + 1), repeat=r):
                    if sum(ks) > deg:
                        continue
                    for pick in itertools.product(*[list(P[k].items()) for k in ks]):
                        M = np.eye(4, dtype=complex)
                        jt = 0
                        for i in range(r):
                            j, Gk = pick[i]
                            jt += j
                            M = Gk @ seq[i] @ M if seq else Gk @ M
                        tr = np.trace(M)
                        if tr == 0:
                            continue
                        e = [0] * (2 * N)
                        e[l], e[N + l] = sum(ks) - jt, jt
                        wt = Fraction(1, math.prod(math.factorial(k) for k in ks))
                        terms.append((tuple(e), ks, (wt * Fraction(tr.real), wt * Fraction(tr.imag))))
                new = []
                for m0, af, v0 in acc:
                    for m1, ks, v1 in terms:
                        if sum(m0) + sum(m1) <= deg:
                            new.append((tuple(a + b for a, b in zip(m0, m1)),
                                        af + [(arcs[i], ks[i]) for i in range(r) if ks[i]], G.circ_gmul(v0, v1)))
                acc = new
            val = {}
            for mm, af, v in acc:
                if sum(mm) == deg:
                    wgt = G.circ_integrate(af, n)
                    val[mm] = G.circ_gadd(val.get(mm, (Fraction(0), Fraction(0))), (wgt * v[0], wgt * v[1]))
            for k, v in val.items():
                total[k] = G.circ_gadd(total.get(k, (Fraction(0), Fraction(0))), G.circ_gmul(coef, v))
    return {k: v for k, v in total.items() if v != (0, 0)}


def lin(*pairs):
    out = {}
    for w, poly in pairs:
        for k, v in poly.items():
            out[k] = G.circ_gadd(out.get(k, (Fraction(0), Fraction(0))), (w * v[0], w * v[1]))
    return {k: v for k, v in out.items() if v != (0, 0)}


N, Q_SITE = 4, 3
M_SITE = 0          # the site of the triangle the term hangs at; (B) also runs m = 1 and 2
LOOP = [(0, 1), (1, 2), (2, 0)]


def no_q(poly):
    return {k: v for k, v in poly.items() if k[Q_SITE] == 0 and k[N + Q_SITE] == 0}


def circ_term(P, Q, full=False, m=None):
    """the term g = 1 taken twice (the same term in two labelled positions meets each word twice: half)"""
    m = M_SITE if m is None else m
    ops = {Q_SITE: Q} if P == "I" else {m: P, Q_SITE: Q}
    tp = term_parts(ops)
    poly = lin((HALF, circle_parts(N, 2, [G.circ_hop_parts(a, b) for a, b in LOOP] + [tp, tp])))
    return poly if full else no_q(poly)


def circ_sum(terms):
    """two insertions of a sum of terms (g, ops): every ordered pair of terms"""
    loop = [G.circ_hop_parts(a, b) for a, b in LOOP]
    parts = [term_parts(o, c) for c, o in terms]
    pieces = []
    for a in range(len(parts)):
        pieces.append((HALF, circle_parts(N, 2, loop + [parts[a], parts[a]])))
        for b in range(a + 1, len(parts)):
            pieces.append((Fraction(1), circle_parts(N, 2, loop + [parts[a], parts[b]])))
    return no_q(lin(*pieces))


# ---- (C) the generator ----------------------------------------------------------------------------------------------

HOP3 = {(0, 1): 1 + 0j, (1, 2): 1 + 0j, (2, 0): 1j}


def gen_term(P, Q):
    return g.site(LET[P], M_SITE, N) @ g.site(LET[Q], Q_SITE, N)


def deg2(H, gd, gu):
    return G.all_rate_degrees(N, H, gd, gu, 7)[2]


def main():
    t0 = time.time()
    ok_l, ok_x, ok_b, n = one_site(EPS)
    check(f"(A) every letter's two insertions on each side at each position of the loop's hops (a jump averaged over its position), {n} readings", ok_l)
    check("(A) on each side X with Y, X with Z and Y with Z: nothing", ok_x)
    check("(A) on each side a hopping bond's share (X + Y)/4, a ZZ bond's Z/4, and the letters X and Y less Z give 1/2", ok_b)
    adx = G.circ_left(LET["X"]) @ G.circ_right(LET["X"])
    ady = G.circ_left(LET["Y"]) @ G.circ_right(LET["Y"])
    Hm = G.circ_site_rates(1, 1) - G.circ_site_rates(0, 0)
    check("(A) the height map is (Ad_X + Ad_Y)/2 on the letters", np.array_equal(Hm, (adx + ady) / 2))
    bad_l, _, _, _ = one_site({**EPS, "Z": 0})
    check("(A) control: with eps(Z) = 0 the readings fail", not bad_l)

    def one_height_one_arrow(poly):
        """every monomial a height and an arrow at two different sites"""
        for e in poly:
            sh, ar = e[:N], e[N:]
            if sum(sh) != 1 or sum(ar) != 1 or sh.index(1) == ar.index(1):
                return False
        return True
    ok, ok_mono = True, True
    for m in range(3):
        R_zz_m, R_far_m = circ_term("Z", "Z", m=m), circ_term("I", "Z", m=m)
        ok_mono &= one_height_one_arrow(R_zz_m) and one_height_one_arrow(R_far_m)
        for P, Q in itertools.product("XYZ", "XYZ"):
            k = K[P]
            got = circ_term(P, Q, m=m)
            ok &= got == lin((Fraction(k, 2), R_zz_m), (Fraction(2 - k, 2), R_far_m))
            ok_mono &= one_height_one_arrow(got)
    check("(B) all nine P_m Q_q on the circle = (k/2) R(Z_m Z_q) + (1 - k/2) R(Z_q), at m = 0, 1, 2", ok, f"{time.time() - t0:.0f} s")
    check("(B) every monomial of these parts is a height and an arrow at two different sites", ok_mono)
    R_zz, R_far = circ_term("Z", "Z"), circ_term("I", "Z")
    hop = no_q(circle_parts(N, 2, [G.circ_hop_parts(a, b) for a, b in LOOP]
                            + [G.circ_hop_parts(M_SITE, Q_SITE), G.circ_hop_parts(Q_SITE, M_SITE)]))
    base = lin((Fraction(1), R_zz), (Fraction(1), R_far))
    check("(B) the hopping bond = R(Z_m Z_q) + R(Z_q)", hop == base)
    ok = True
    for J, D in [(1, 0), (0, 1), (2, 3), (3, -1)]:
        terms = [(J, {M_SITE: "X", Q_SITE: "X"}), (J, {M_SITE: "Y", Q_SITE: "Y"}),
                 (D, {M_SITE: "X", Q_SITE: "Y"}), (-D, {M_SITE: "Y", Q_SITE: "X"})]
        ok &= circ_sum([(float(c), o) for c, o in terms if c]) == lin((Fraction(J * J + D * D), base))
    check("(B) hopping bonds with DM at four (J, D): (J^2 + D^2) times the hop, cross terms included", ok)
    full = circ_term("X", "X", full=True)
    check("(B) where both ends change, the part with q's rates is not zero (out of scope, read as such)",
          any(k[Q_SITE] or k[N + Q_SITE] for k in full))
    check("(B) control: Z_m X_q is not the k = 1 rule",
          circ_term("Z", "X") != lin((HALF, R_zz), (HALF, R_far)))

    rr = random.Random(20261218)
    points = []
    while len(points) < 2:
        gd = [rr.randint(1, 6) for _ in range(3)] + [0]
        gu = [rr.randint(0, 6) for _ in range(3)] + [0]
        if any(x != y for x, y in zip(gd[:3], gu[:3])):
            points.append((gd, gu))
    H_loop = g.hamiltonian(N, HOP3, {})
    Lv = (Fraction(1), Fraction(0))
    for e_ in LOOP:
        Lv = G.circ_gmul(Lv, tuple(G.gauss_t(HOP3, *e_)))
    ok_rule = ok_circ = ok_c2 = ok_ctrl = ok_mu = True
    for gd, gu in points:
        b0 = deg2(H_loop, gd, gu)
        Dv = {(P, Q): deg2(H_loop + gen_term(P, Q), gd, gu) - b0 for P, Q in list(itertools.product("XYZ", "XYZ")) + [("I", "Z")]}
        for P, Q in itertools.product("XYZ", "XYZ"):
            k = K[P]
            ok_rule &= Dv[(P, Q)] == Fraction(k, 2) * Dv[("Z", "Z")] + Fraction(2 - k, 2) * Dv[("I", "Z")]
        s_ = [Fraction(x + y, 2) for x, y in zip(gd, gu)]
        d_ = [Fraction(x - y, 2) for x, y in zip(gd, gu)]
        for P, Q in Dv:
            c = G.circ_eval(circ_term(P, Q), N, s_, d_)
            v = G.circ_gadd(G.circ_gmul(c, Lv), G.circ_gmul((-c[0], -c[1]), (Lv[0], -Lv[1])))
            ok_circ &= v[1] == 0 and 5040 * v[0] == Dv[(P, Q)]
        for P, Q in Dv:      # the first and third centred traces vanish, so the seventh cumulant is mu7 - 21 mu5 mu2
            Hpq = H_loop + gen_term(P, Q)
            ok_mu &= G.field_trace(N, Hpq, gd, gu, 1) == 0 and G.field_trace(N, Hpq, gd, gu, 3) == 0
        for P, Q in [("X", "Y"), ("Z", "X")]:
            ok_c2 &= deg2(H_loop + 2 * gen_term(P, Q), gd, gu) - b0 == 4 * Dv[(P, Q)]
        ok_ctrl &= Dv[("Z", "X")] != HALF * (Dv[("Z", "Z")] + Dv[("I", "Z")]) and Dv[("X", "Z")] != Dv[("Z", "Z")]
    check("(C) the generator: all nine terms by the rule at two rate points", ok_rule, f"{time.time() - t0:.0f} s")
    check("(C) the circle = the generator for all ten terms (7! times the loop's two orientations)", ok_circ)
    check("(C) the first and third centred traces zero for all ten terms", ok_mu)
    check("(C) g^2 alone: the part at g = 2 is four times the part at g = 1", ok_c2)
    check("(C) controls: the k = 1 rule fails on Z_m X_q, the ZZ value on X_m Z_q", ok_ctrl)
    print("ALL PASS" if not FAILS else f"FAILED: {FAILS}")
    return 0 if not FAILS else 1


if __name__ == "__main__":
    sys.exit(main())
