"""Gate: the seventh centred trace at fourth order in the rates on the triangle, the line form of the seventh trace,
and the ninth on equal heights (docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE.md). Integers, every
comparison exact; traces modulo primes p = 1 mod 4 joined by the Chinese remainder theorem.

Setting as in F137 and the transport formula's proof: hopping bonds with ZZ, loss gd_l and gain gu_l per site, no
fields (except in (Z)), no dephasing, s_l = (gd_l + gu_l)/2, omega_ab = gd_a*gu_b - gd_b*gu_a, Im = Im(t01*t12*t20), the loop of the
triangle 0 -> 1 -> 2 -> 0 with t_ab the hop a -> b.

  (F) the part of Tr((L + c/2)^7) of fourth degree in the rates, fitted exactly over all 126 monomials of the gate's
      rates on the unit triangle, has exactly the coefficients of 13440*Im*sum_cyc omega_{l,l+1}*(s_l^2 + s_{l+1}^2
      + 2*s_{l+2}^2); on three other triangles (unequal |t|, other flux, ZZ) it is that form at random rates, and
      the seventh trace split into all eight degrees has only degrees two and four
  (W) the same form by a second road: closed walks on the Pauli letters, one arrow 2|Z><I|, three hops -i*ad_H,
      the heights diag(1, 0, 0, -1) summed as h_3, times 7: an identity on the unit triangle, the 144 walks counted,
      at random rates on the others
  (K) past the triangle: with spectator sites (bonds to the triangle, ZZ to it) and with two triangles, the part of
      fourth degree is the sum over the triangles of Theorem 1's form 4^N*Im*sum_cyc omega_{l,l+1}*(630*|s|^2 - 420*(s_l^2 +
      s_{l+1}^2) - 210*s_{l+2}^2), |s|^2 over every site
  (G) on a line of rate points gu = e + m*gd the whole seventh trace is -e*[3360*Im*(1+m)^2*V(gd) +
      10752*<gd, b>], V the Vandermonde (x0-x1)(x1-x2)(x2-x0), b_l = sum_k beta_lk the flow of Theorem B's beta; on a
      vertical line gd = e it is e*[3360*Im*V(gu) + 10752*<gu, b>]; t01 = t12 = 2+i, t02 = 3-4i with ZZ 2, 2, 3 as an
      example, b = Im*(473/3, 0, -473/3), the constant 7568/15, a point of the cubic curve; F137's 430080 of the
      temperature gradient and the transport proof's 322560 as Theorem 1 and Theorem 2; a line at m = -1, b not zero;
      the shear d -> d + s keeps the fifth and seventh traces and moves the ninth
  (S) a triangle with equal weights, without the full symmetry of the sites (t01 = t12 = 11+3i, t20 = 5, ZZ 21 on (0, 2)): b = 0, and on
      equal heights at S = 4, arrows (3, -1, 2), the fifth and seventh traces zero and the ninth -53828247306240
      and on equal heights the whole ninth trace -6082560*S*(d0 - d2)*Q(S, d), Q an indefinite quadratic
  (E) on the triangle with equal |t| = r and one Delta, on equal heights gd_l + gu_l = 2S with arrows
      d_l = (gd_l - gu_l)/2: Tr((L + c/2)^9) = 36864*Im*(r^2 + 7*Delta^2)*S*V(d), and with two equal rate points the
      seventh and ninth traces are zero (the site-permutation carrier)
  (Z) with Z fields h_l*Z_l (Theorem 4, section 7): F137's three maps as identities of generators with the fields;
      the parts of degree four and six of the seventh trace unchanged by the fields; no part even in the arrows
      at the fifth, seventh and ninth traces, the fifth linear in them; on the triangle without ZZ the seventh's
      part cubic in the arrows is -114688*Re(t01*t12*t20)*(h0 + h1 + h2)*d0*d1*d2, its 224 walk orders counted;
      at flux pi/2 and Delta = 0 the traces equal at F and -F; with ZZ off that form (control, 28672 by site)
      the frame: a uniform field 2i*kappa*d on each coherence order d = p - q, the orders' sixth moments' part
      cubic in the arrows (10752, 768, 0 times Re(loop)*d0*d1*d2) at any fields, the first order in kappa against
      the measured seventh trace, and the split 7/8 : 1/8 of a one-site field's cubic part over d = +-1, +-2
  (Z5) Theorem 5, ZZ and fields: the class-walk sum (walks on the classes I, Z, C, letters as Gaussian integers,
      no generator) against the generator on a bond, three triangles and four graphs of four sites; the bond's,
      the ZZ star's and the triangle's closed forms; the form on any graph by the support of the walks (bonds, two
      bonds at a site, triangles, three ZZ bonds at a site or end to end, and 35 times a third-trace piece times a
      fourth-trace piece on clusters with no site in common) against the generator and the walks, and its pieces, the fourth
      trace's part quadratic in the arrows and the third's linear in them, from the generator; (vi) without hops the
      Kronecker sum on the span of the products with given coherence sites and signs, entry by entry and as the traces
      m = 1..9 against the generator, the generator's traces unchanged when one height changes sign, its part of top degree in the arrows T(m, k)
      for m = 3..11 and against (v), the fourth trace's form and the third's pieces; Theorem 4's third map with Delta,
      and (v)'s loop the only term even in Delta
  (O) the time circle (sections 2 and 3): the hops at their positions on a circle of length 1, the rate part kept
      whole on the arcs, each term a product over the sites of the one-site maps read from the dissipator; one site's
      powers of its rate part Lambda; the triangle's sixteen circle terms against Theorem 1 and the generator; the sites that jump (an
      odd number of hops on the bra) and their groups kappa*omega*(own, own, opp); the averages over the positions and
      r4 and opp/own from them; the touch rule at one site for a hopping bond and a hanging ZZ, and five hops and a ZZ
      taken twice against Theorem B's closed form, the hopping bond counting minus the height's count and 3, a hanging ZZ
      minus the height's count, one with no end on the triangle -3, and two different ZZ bonds not both on the edges nothing;
      the triangle's edges (docs/proofs/PROOF_TOUCH_RULE_EDGES.md): the terms whose odd sites are a pair (l, k) split by
      the circle's two sides, each side's hops a walk between l and k with closed walks beside it (with the loop alone
      the transport proof's direct hop and its detour), against the triangle's terms of its sections 5 and 6 class by
      class with the constant from Theorem B, a ZZ pair by the sides of its two terms, a hopping bond by the hops per
      side; the transport proof's 1/3 as a factor per end failing exactly where both
      ends of a ZZ lie on a side's walk; the hops' fractions additive in the touches except the edge l-k with one hop
      against four, whose terms with the bond's opposite hop alone are the transport proof's word phi_2
      and whose other terms exceed the touch count by the joint term of the two ends' signs, read with the
      amplitude's operators and the ends' arcs
  (V) each integer constant above, moved by one, is noticed by a row

Run: python simulations/seventh_moment_degree_four.py [seed]
"""
import itertools
import math
import random
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import seventh_moment_transport as T  # noqa: E402
g = T.g

FAILS = []


def check(label, ok, detail=""):
    print(("[PASS] " if ok else "[FAIL] ") + label + (f"  ({detail})" if detail else ""))
    if not ok:
        FAILS.append(label)


# ---- exact traces of any power ----------------------------------------------------------------------------

def _primes(count, top=1 << 20):
    out, p = [], top
    while len(out) < count:
        p -= 1
        if p % 4 == 1 and all(p % q for q in range(2, int(p ** 0.5) + 1)):
            out.append(p)
    return out


PR = _primes(40)


def _trace_mod(M, m, p):
    i = T.sqrt_minus_one(p)
    A = ((M.real.astype(np.int64) + i * M.imag.astype(np.int64)) % p).astype(np.float64)
    assert A.shape[0] * (p - 1) ** 2 < 2 ** 53
    R, base, e = None, A, m
    while e:
        if e & 1:
            R = base if R is None else np.mod(R @ base, p)
        e >>= 1
        if e:
            base = np.mod(base @ base, p)
    return int(round(float(np.trace(R)))) % p


def trace_power(M, m):
    """Tr(M^m) of a Gaussian-integer matrix; the CRT over 24 and over 30 primes must agree."""
    assert np.array_equal(M.real, np.round(M.real)) and np.array_equal(M.imag, np.round(M.imag))

    def crt(k):
        x, mod = 0, 1
        for p in PR[:k]:
            r = _trace_mod(M, m, p)
            x += mod * ((r - x) * pow(mod, -1, p) % p)
            mod *= p
        return x - mod if x > mod // 2 else x
    a = crt(24)
    assert a == crt(30)
    return a


def gaussian_trace_power(M, m):
    """Tr(M^m) of a Gaussian-integer matrix whose trace may be complex: (re, im) by the CRT over 24 and over 30
    primes, read through both square roots of -1 (M and its conjugate)."""
    assert np.array_equal(M.real, np.round(M.real)) and np.array_equal(M.imag, np.round(M.imag))

    def crt(k):
        out = []
        for part in (0, 1):
            x, mod = 0, 1
            for p in PR[:k]:
                i = T.sqrt_minus_one(p)
                r1, r2 = _trace_mod(M, m, p), _trace_mod(M.conj(), m, p)
                r = (r1 + r2) * pow(2, -1, p) % p if part == 0 else (r1 - r2) * pow(2 * i, -1, p) % p
                x += mod * ((r - x) * pow(mod, -1, p) % p)
                mod *= p
            out.append(x - mod if x > mod // 2 else x)
        return tuple(out)
    a = crt(24)
    assert a == crt(30)
    return a


def class_walk_sum(N, hops, zz, h, d):
    """Theorem 5: the part of Tr((L + c/2)^7) cubic in the arrows, with Z fields, as a sum over walks of seven steps on
    the classes I, Z, C of the sites (three arrows, one field, three lowering letters of the bonds); no generator is
    built. A coherence letter is a Gaussian integer (X <-> 1, Y <-> i): the field at l multiplies it by 2i*h_l, a ZZ
    letter C_a Z_b -> C_a I_b by 2i*Delta_ab, a hop C_a Z_b -> I_a C_b by -2i*t_ab (the letter moves to b); an arrow
    takes I_k to Z_k with weight 2*d_k. A closed walk gives its arrow weights times 2*Re(z) per cycle of the letters'
    permutation, z the product of the cycle's multipliers. Returns the integer."""
    def mul(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def gint(z):
        z = complex(z)
        assert z.real == int(z.real) and z.imag == int(z.imag)
        return int(z.real), int(z.imag)
    steps = [("A", k) for k in range(N)] + [("F", l, gint(2j * h[l])) for l in range(N) if h[l]]
    for (a, b), D in zz.items():
        if D:
            steps += [("Z", a, b, gint(2j * D)), ("Z", b, a, gint(2j * D))]
    for (a, b), t in hops.items():
        if t:
            steps += [("H", a, b, gint(-2j * complex(t))), ("H", b, a, gint(-2j * complex(t).conjugate()))]
    total = 0
    for start in itertools.product("IZC", repeat=N):
        ids = {}
        st = []
        for site, cl in enumerate(start):
            if cl == "C":
                ids[site] = len(ids)
                st.append(ids[site])
            else:
                st.append(cl)
        st = tuple(st)

        def walk(state, mult, w, na, nf, nb):
            nonlocal total
            if na + nf + nb == 7:
                if na != 3 or nf != 1 or nb != 3:
                    return
                perm = {}
                for x, y in zip(state, st):
                    if isinstance(x, int) != isinstance(y, int) or (not isinstance(x, int) and x != y):
                        return
                    if isinstance(y, int):
                        perm[y] = x
                seen, val = set(), w
                for q0 in perm:
                    if q0 in seen:
                        continue
                    z, q = (1, 0), q0
                    while q not in seen:
                        seen.add(q)
                        z = mul(z, mult[q])
                        q = perm[q]
                    val *= 2 * z[0]
                total += val
                return
            for e in steps:
                if e[0] == "A" and na < 3 and state[e[1]] == "I":
                    s2 = list(state); s2[e[1]] = "Z"
                    walk(tuple(s2), mult, w * 2 * d[e[1]], na + 1, nf, nb)
                elif e[0] == "F" and nf < 1 and isinstance(state[e[1]], int):
                    m2 = dict(mult); q = state[e[1]]; m2[q] = mul(m2[q], e[2])
                    walk(state, m2, w, na, nf + 1, nb)
                elif e[0] in "ZH" and nb < 3 and isinstance(state[e[1]], int) and state[e[2]] == "Z":
                    a, b = e[1], e[2]
                    m2 = dict(mult); q = state[a]; m2[q] = mul(m2[q], e[3])
                    s2 = list(state)
                    if e[0] == "Z":
                        s2[b] = "I"
                    else:
                        s2[b], s2[a] = q, "I"
                    walk(tuple(s2), m2, w, na, nf, nb + 1)
        walk(st, {q: (1, 0) for q in ids.values()}, 1, 0, 0, 0)
    return total


def bond_form(t2, D, ha, hb, da, db, c=None):
    """Theorem 5 (ii): one bond, no spectators."""
    k = (c or C)["bond"]
    return k * D * (D * D * (ha * db ** 3 + hb * da ** 3) + t2 * da * db * (ha * (da + 2 * db) + hb * (db + 2 * da)))


def triangle_form(hops, zz, h, d, c=None):
    """Theorem 5 (iv): the triangle at N = 3, every bond with a hop and a ZZ."""
    c = c or C
    E = {frozenset(e): (complex(t), zz.get(e, zz.get((e[1], e[0]), 0))) for e, t in hops.items()}
    for e, D in zz.items():
        E.setdefault(frozenset(e), (0j, D))
    def t2(a, b):
        t = E.get(frozenset((a, b)), (0j, 0))[0]
        return int(round((t * t.conjugate()).real))
    def Dz(a, b):
        return E.get(frozenset((a, b)), (0j, 0))[1]
    def tt(a, b):
        if (a, b) in hops:
            return complex(hops[(a, b)])
        if (b, a) in hops:
            return complex(hops[(b, a)]).conjugate()
        return 0j
    re_loop = int(round((tt(0, 1) * tt(1, 2) * tt(2, 0)).real))
    total = -c["field3"] * re_loop * sum(h) * d[0] * d[1] * d[2]
    for a, b in ((0, 1), (1, 2), (0, 2)):
        total += 4 * bond_form(t2(a, b), Dz(a, b), h[a], h[b], d[a], d[b], c)
    for l in range(3):
        a, b = [x for x in range(3) if x != l]
        la, lb, ab = Dz(l, a), Dz(l, b), Dz(a, b)
        total += c["cross"] * h[l] * (d[l] * d[a] * d[b] * (t2(l, a) * (c["tri2"] * ab + c["tri3"] * lb) + t2(l, b) * (c["tri3"] * la + c["tri2"] * ab))
                                      + (t2(a, b) + c["tri5"] * la * lb) * d[a] * d[b] * (la * d[a] + lb * d[b])
                                      + ab * ab * (la * d[a] ** 3 + lb * d[b] ** 3))
    return total


class Bonds:
    """A graph of hops t_ab (Gaussian integers) and ZZ Delta_ab (integers) on N sites, read both ways round."""
    def __init__(self, N, hops, zz):
        self.N, self.t, self.D = N, {}, {}
        for (a, b), v in hops.items():
            v = complex(v)
            if v:
                self.t[(a, b)], self.t[(b, a)] = v, v.conjugate()
        for (a, b), v in zz.items():
            if v:
                self.D[(a, b)] = self.D[(b, a)] = v
        self.adj = {l: set() for l in range(N)}
        for a, b in list(self.t) + list(self.D):
            self.adj[a].add(b)
        self.bonds = sorted({tuple(sorted(e)) for e in list(self.t) + list(self.D)})

    def t2(self, a, b):
        v = self.t.get((a, b), 0j)
        return int(round((v * v.conjugate()).real))

    def tt(self, a, b):
        return self.t.get((a, b), 0j)

    def d(self, a, b):
        return self.D.get((a, b), 0)


def two_bonds_form(gr, h, d, l, a, b, c=None):
    """Theorem 5 (v): the walks on the two bonds (l, a) and (l, b) at the site l and on nothing else, at N = 3; the
    cross terms of (iv) grouped by the two bonds they need."""
    c = c or C
    t2, D = gr.t2, gr.d
    at_l = h[l] * (c["tri3"] * (t2(l, a) * D(l, b) + t2(l, b) * D(l, a)) * d[l] * d[a] * d[b]
                   + c["tri5"] * D(l, a) * D(l, b) * d[a] * d[b] * (D(l, a) * d[a] + D(l, b) * d[b]))

    def at_leaf(x, y):
        return h[x] * (c["tri2"] * t2(x, l) * D(l, y) * d[x] * d[l] * d[y] + t2(l, y) * D(x, l) * d[l] ** 2 * d[y]
                       + D(l, y) ** 2 * D(x, l) * d[l] ** 3)
    return c["cross"] * (at_l + at_leaf(a, b) + at_leaf(b, a))


def third_piece(gr, h, d, a, b, c=None):
    """The third trace's part linear in the arrows on the bond (a, b) alone, at N = 2: a field, a ZZ letter, an arrow."""
    return -(c or C)["third"] * gr.d(a, b) * (h[a] * d[b] + h[b] * d[a])


def fourth_bond(gr, d, a, b, c=None):
    """The fourth trace's part quadratic in the arrows on the bond (a, b) alone, at N = 2 (no field enters it)."""
    c = c or C
    return -c["hop4"] * gr.t2(a, b) * d[a] * d[b] - c["zz4"] * gr.d(a, b) ** 2 * (d[a] ** 2 + d[b] ** 2)


def fourth_two(gr, d, l, u, v, c=None):
    """The fourth trace's part quadratic in the arrows that needs both ZZ bonds (l, u) and (l, v) at l, beyond fourth_bond
    on each, at N = 3."""
    return -(c or C)["two4"] * gr.d(l, u) * gr.d(l, v) * d[u] * d[v]


def fourth_form(gr, d, c=None):
    """The fourth trace's part quadratic in the arrows on any graph, at any fields."""
    N = gr.N
    total = sum(4 ** (N - 2) * fourth_bond(gr, d, a, b, c) for a, b in gr.bonds)
    for l in range(N):
        for u, v in itertools.combinations(sorted(gr.adj[l]), 2):
            total += 4 ** (N - 3) * fourth_two(gr, d, l, u, v, c)
    return total


def any_graph_form(gr, h, d, c=None, parts=False):
    """Theorem 5 (v): the part of Tr((L + c/2)^7) cubic in the arrows on any graph, by the support of its walks."""
    c = c or C
    N = gr.N
    out = dict(bond=0, two=0, loop=0, three=0, ends=0, disjoint=0)
    for a, b in gr.bonds:
        out["bond"] += 4 ** (N - 2) * bond_form(gr.t2(a, b), gr.d(a, b), h[a], h[b], d[a], d[b], c)
    for l in range(N):
        for a, b in itertools.combinations(sorted(gr.adj[l]), 2):
            out["two"] += 4 ** (N - 3) * two_bonds_form(gr, h, d, l, a, b, c)
    for a, b, x in itertools.combinations(range(N), 3):
        loop = gr.tt(a, b) * gr.tt(b, x) * gr.tt(x, a)
        out["loop"] -= 4 ** (N - 3) * c["field3"] * int(round(loop.real)) * (h[a] + h[b] + h[x]) * d[a] * d[b] * d[x]
    for l in range(N):
        for u, v, w in itertools.combinations(sorted(gr.adj[l]), 3):
            out["three"] += 4 ** (N - 4) * c["star3"] * h[l] * gr.d(l, u) * gr.d(l, v) * gr.d(l, w) * d[u] * d[v] * d[w]
    for l, k, m, j in itertools.permutations(range(N), 4):
        if l < j and k in gr.adj[l] and m in gr.adj[k] and j in gr.adj[m]:
            out["ends"] += 4 ** (N - 4) * c["zzends"] * c["cross"] * gr.d(l, k) * gr.d(k, m) * gr.d(m, j) * \
                (h[l] * d[k] ** 2 * d[j] + h[j] * d[m] ** 2 * d[l])
    fourth = [((a, b), fourth_bond(gr, d, a, b, c)) for a, b in gr.bonds]
    for l in range(N):
        for u, v in itertools.combinations(sorted(gr.adj[l]), 2):
            fourth.append(((l, u, v), fourth_two(gr, d, l, u, v, c)))
    for a, b in gr.bonds:
        x = third_piece(gr, h, d, a, b, c)
        for S, y in fourth:
            if not set(S) & {a, b}:
                out["disjoint"] += c["joint"] * x * y * 4 ** (N - 2 - len(S))
    return out if parts else sum(out.values())


def _gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def hop_free_traces(N, zz, h, s, d, m, mut=None):
    """Theorem 5 (vi): Tr((L + c/2)^j), j = 0..m, on a graph without hops, by the Kronecker sum. On the span of the
    products with |0><1| (xi_a = +1) or |1><0| (xi_a = -1) at the coherence sites a and I or Z elsewhere, L + c/2 is
    -2i*sum h_a*xi_a plus, on each other site b, Lambda_b = [[s_b, -i*chi_b], [2*d_b - i*chi_b, -s_b]] on (I_b, Z_b),
    columns the images, chi_b = 2*sum_a Delta_ab*xi_a; the traces of a sum of commuting terms on separate sites
    combine binomially. Gaussian integers as pairs; s, d the heights and arrows (integers). mut: a deliberate error for
    the controls ('csign', 'arrow', 'chalf', 'cflip'; 'transpose', Lambda_b transposed, which no trace can see)."""
    D = {}
    for (a, b), v in zz.items():
        D[(a, b)] = D[(b, a)] = v
    total = [(0, 0)] * (m + 1)
    for assign in itertools.product(("P", 1, -1), repeat=N):
        coh = [a for a in range(N) if assign[a] != "P"]
        kap = (0, -2 * sum(h[a] * assign[a] for a in coh))
        seq = [(1, 0)]
        for _ in range(m):
            seq.append(_gmul(seq[-1], kap))
        for b in range(N):
            if assign[b] != "P":
                continue
            c = (1 if mut == "chalf" else 2) * sum(D.get((a, b), 0) * assign[a] for a in coh)
            c = -c if mut == "cflip" else c
            w = d[b] if mut == "arrow" else 2 * d[b]
            Mb = [[(s[b], 0), (0, c if mut == "csign" else -c)], [(w, -c), (-s[b], 0)]]
            if mut == "transpose":
                Mb = [[Mb[0][0], Mb[1][0]], [Mb[0][1], Mb[1][1]]]
            tr, P = [(2, 0)], [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
            for _ in range(m):
                P = [[tuple(x + y for x, y in zip(_gmul(P[i][0], Mb[0][j]), _gmul(P[i][1], Mb[1][j]))) for j in range(2)]
                     for i in range(2)]
                tr.append((P[0][0][0] + P[1][1][0], P[0][0][1] + P[1][1][1]))
            seq = [(sum(math.comb(j, i) * (seq[i][0] * tr[j - i][0] - seq[i][1] * tr[j - i][1]) for i in range(j + 1)),
                    sum(math.comb(j, i) * (seq[i][0] * tr[j - i][1] + seq[i][1] * tr[j - i][0]) for i in range(j + 1)))
                   for j in range(m + 1)]
        total = [(x[0] + y[0], x[1] + y[1]) for x, y in zip(total, seq)]
    return total


def hop_free_arrow_parts(N, zz, h, s, d, m):
    """Tr((L + c/2)^m) without hops at heights s and arrows x*d, split by the degree in x, through hop_free_traces."""
    xs = list(range(-(m // 2) - 1, m - m // 2))
    vals = []
    for x in xs:
        v = hop_free_traces(N, zz, h, s, [x * y for y in d], m)[m]
        assert v[1] == 0
        vals.append(Fraction(v[0]))
    return T.solve([[Fraction(x) ** k for k in range(m + 1)] for x in xs], vals)


def _compositions(r, sites):
    if not sites:
        if r == 0:
            yield {}
        return
    for k in range(r + 1):
        for tail in _compositions(r - k, sites[1:]):
            yield {sites[0]: k, **tail}


def hop_free_top(N, zz, h, d, m, mut=None):
    """Theorem 5 (vi): the part of Tr((L + c/2)^m) of degree k = floor(m/2) in the arrows without hops,
    T(m, k) = m!*(-2i)^(m-k)*2^(N+k)*sum_C E_xi[(sum_{a in C} h_a xi_a)^(m-2k) * sum_n prod_{b not in C} d_b^n_b *
    (sum_{a in C} Delta_ab xi_a)^n_b/(2n_b)!], m - 2k fields (0 or 1), C the coherence sites, the rounds n_b >= 0
    with sum k; zero when m - k is odd. (Inside, r is k and n is m - 2k.)"""
    r = m // 2
    n = m - 2 * r
    D = {}
    for (a, b), v in zz.items():
        D[(a, b)] = D[(b, a)] = v
    acc = Fraction(0)
    for size in range(N + 1):
        for S in itertools.combinations(range(N), size):
            pop = [b for b in range(N) if b not in S]
            inner = Fraction(0)
            for sg in itertools.product((1, -1), repeat=size):
                sgn = dict(zip(S, sg))
                f = sum(h[a] * sgn[a] for a in S) ** n
                if f == 0:
                    continue
                cs = {b: sum(D.get((a, b), 0) * sgn[a] for a in S) for b in pop}
                for k in _compositions(r, pop):
                    term = Fraction(f)
                    for b, kb in k.items():
                        if kb:
                            term *= Fraction((d[b] * cs[b]) ** kb, 1 if mut == "nofact" else math.factorial(2 * kb))
                    inner += term
            acc += inner / 2 ** size
    if (r + n) % 2:
        assert acc == 0
        return Fraction(0)
    return math.factorial(m) * 2 ** (N + 2 * r + n) * (-1) ** ((r + n) // 2) * acc


def hop_free_cells(N, zz, h, s, d, mut=None):
    """Entry by entry: the generator 2L + c on the span of the products with given coherence sites and signs is
    2*(-2i*sum h_a*xi_a + sum_b Lambda_b) in that basis and keeps the span. Returns (holds, number of spans read).
    mut='transpose' puts Lambda_b transposed in the prediction (the arrow from Z to I), which every trace accepts."""
    gen = g.generator(N, with_fields(N, {}, zz, h), [2 * x for x in s], [2 * x for x in d])
    D = {}
    for (a, b), v in zz.items():
        D[(a, b)] = D[(b, a)] = v
    one = {"P0": np.eye(2), "P1": np.diag([1.0, -1.0]), 1: np.array([[0, 1], [0, 0]]), -1: np.array([[0, 0], [1, 0]])}
    read = 0
    for assign in itertools.product(("P", 1, -1), repeat=N):
        coh = [a for a in range(N) if assign[a] != "P"]
        pop = [b for b in range(N) if assign[b] == "P"]
        basis = []
        for bits in itertools.product((0, 1), repeat=len(pop)):
            lab = dict(zip(pop, bits))
            op = np.eye(1)
            for q in range(N):
                op = np.kron(op, one[f"P{lab[q]}"] if q in lab else one[assign[q]])
            basis.append(op.astype(complex))
        k = len(basis)
        got = np.zeros((k, k), dtype=complex)
        for j, B in enumerate(basis):
            img = (gen @ B.reshape(-1)).reshape(B.shape)
            coef = [np.vdot(Bi, img) / 2 ** len(pop) for Bi in basis]
            if not np.array_equal(img, sum(cf * Bi for cf, Bi in zip(coef, basis))):
                return False, read
            got[:, j] = coef
        want = 2 * (-2j * sum(h[a] * assign[a] for a in coh)) * np.eye(k, dtype=complex)
        for i, b in enumerate(pop):
            c = 2 * sum(D.get((a, b), 0) * assign[a] for a in coh)
            Mb = np.array([[s[b], -1j * c], [2 * d[b] - 1j * c, -s[b]]])
            if mut == "transpose":
                Mb = Mb.T
            want = want + 2 * np.kron(np.kron(np.eye(2 ** i), Mb), np.eye(2 ** (len(pop) - i - 1)))
        if not np.array_equal(got, want):
            return False, read
        read += 1
    return True, read


def centred_trace(n, hop, zz, gd, gu, m, scale=1):
    """Tr((L + c/2)^m) at integer gd, gu (and integer hops, ZZ); scale multiplies H and the rates (Tr scales by
    scale^m), so a rational point is reached through integers."""
    H = g.hamiltonian(n, {k: v * scale for k, v in hop.items()}, {k: v * scale for k, v in zz.items()})
    s = [scale * (x + y) for x, y in zip(gd, gu)]
    a = [scale * (x - y) for x, y in zip(gd, gu)]
    return Fraction(trace_power(g.generator(n, H, s, a), m), 2 ** m * scale ** m)


def rate_parts(n, hop, zz, gd, gu, m):
    """Tr((L + c/2)^m) split by degree in the rates (even degrees 0 .. m-1)."""
    degs = list(range(0, m, 2))
    vals = [centred_trace(n, hop, zz, [l * x for x in gd], [l * x for x in gu], m) for l in range(1, len(degs) + 1)]
    sol = T.solve([[l ** d for d in degs] for l in range(1, len(degs) + 1)], vals)
    return dict(zip(degs, sol))


# ---- the closed forms, constants held by name --------------------------------------------------------------

C = dict(field3=114688, frame1=10752, frame2=768, bond=3584, cross=21504, tri2=2, tri3=3, tri5=5, r4=13440, own=1, opp=2, prod=630, kown=420, kopp=210, line4=3360, line2=10752, e9=36864, e9zz=7,
         star3=1290240, zzends=20, joint=35, third=96, hop4=128, zz4=64, two4=768)


def gauss_t(hop, a, b):
    """t_ab as an exact pair (re, im) of Fractions; the hops are Gaussian integers, so the floats are exact."""
    t = g.t_of(hop, a, b)
    t = complex(t)
    assert t.real == int(t.real) and t.imag == int(t.imag)
    return Fraction(int(t.real)), Fraction(int(t.imag))


def gmul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def loop_im(hop):
    """Im(t01*t12*t20), exactly."""
    return gmul(gmul(gauss_t(hop, 0, 1), gauss_t(hop, 1, 2)), gauss_t(hop, 2, 0))[1]


def loop_re(hop):
    """Re(t01*t12*t20), exactly."""
    return gmul(gmul(gauss_t(hop, 0, 1), gauss_t(hop, 1, 2)), gauss_t(hop, 2, 0))[0]


def field_trace(n, H, gd, gu, m):
    """Tr((L + c/2)^m) for any H with Gaussian-integer entries (here with Z fields)."""
    s = [x + y for x, y in zip(gd, gu)]
    a = [x - y for x, y in zip(gd, gu)]
    return Fraction(trace_power(g.generator(n, H, s, a), m), 2 ** m)


def with_fields(n, hop, zz, h):
    H = g.hamiltonian(n, hop, zz)
    for l, x in enumerate(h):
        H = H + x * g.site(g.Z, l, n)
    return H


def maps_with_fields(n, hop, zz, h, s, a):
    """F137's three maps as identities of generators with Z fields F carried along: (Hb, F; s, a) goes to
    (conj Hb, F; -s, a), (conj Hb, -F; s, -a) and (-conj Hb, -F; s, a), Hb the bonds (s and a as in g.generator)."""
    dim = 1 << n
    zn, xn = np.eye(1, dtype=complex), np.eye(1, dtype=complex)
    for _ in range(n):
        zn, xn = np.kron(zn, g.Z), np.kron(xn, g.X)
    Hb = g.hamiltonian(n, hop, zz)
    F = sum(x * g.site(g.Z, l, n) for l, x in enumerate(h))
    I = np.eye(dim)
    M = g.generator(n, Hb + F, s, a)
    neg_s, neg_a = [-x for x in s], [-x for x in a]
    K = g.sup(zn, I)
    first = np.array_equal((K @ M @ K).T, g.generator(n, Hb.conj() + F, neg_s, a))
    Xs = g.sup(xn, xn)
    second = np.array_equal(Xs @ M @ Xs, g.generator(n, Hb.conj() - F, s, neg_a))
    T = np.zeros((dim * dim, dim * dim))
    for i in range(dim):
        for j in range(dim):
            T[j * dim + i, i * dim + j] = 1
    third = np.array_equal(T @ M @ T, g.generator(n, -Hb.conj() - F, s, a))
    return first and second and third


def all_rate_degrees(n, H, gd, gu, m):
    """Tr((L + c/2)^m) split by degree 0 .. m in the rates (with fields the odd degrees appear too)."""
    vals = [field_trace(n, H, [l * x for x in gd], [l * x for x in gu], m) for l in range(1, m + 2)]
    return T.solve([[l ** d for d in range(m + 1)] for l in range(1, m + 2)], vals)


def arrow_degrees(n, H, S, D, m):
    """Tr((L + c/2)^m) at heights S and arrows x*D, split by the degree in x (0 .. m)."""
    xs = list(range(-(m // 2) - 1, m - m // 2))
    vals = [field_trace(n, H, [s + x * d for s, d in zip(S, D)], [s - x * d for s, d in zip(S, D)], m) for x in xs]
    return T.solve([[Fraction(x) ** d for d in range(m + 1)] for x in xs], vals)


def t2(hop, a, b):
    re, im = gauss_t(hop, a, b)
    return re * re + im * im


def omega(gd, gu, a, b):
    return gd[a] * gu[b] - gd[b] * gu[a]


def r4_form(hop, gd, gu, c=C):
    s = [Fraction(x + y, 2) for x, y in zip(gd, gu)]
    return c["r4"] * loop_im(hop) * sum(omega(gd, gu, l, (l + 1) % 3) * (c["own"] * (s[l] ** 2 + s[(l + 1) % 3] ** 2)
                                                                        + c["opp"] * s[(l + 2) % 3] ** 2) for l in range(3))


def triangle_sum_form(n, hop, gd, gu, c=C):
    """The part of fourth degree on any graph: a sum over its triangles (a, b, d), each with the loop a -> b -> d -> a,
    |s|^2 over every site of the graph."""
    s = [Fraction(x + y, 2) for x, y in zip(gd, gu)]
    all2 = sum(x * x for x in s)
    total = Fraction(0)
    for tri in itertools.combinations(range(n), 3):
        if any(t2(hop, tri[i], tri[(i + 1) % 3]) == 0 for i in range(3)):
            continue
        im = gmul(gmul(gauss_t(hop, tri[0], tri[1]), gauss_t(hop, tri[1], tri[2])), gauss_t(hop, tri[2], tri[0]))[1]
        total += im * sum(omega(gd, gu, tri[l], tri[(l + 1) % 3])
                          * (c["prod"] * all2 - c["kown"] * (s[tri[l]] ** 2 + s[tri[(l + 1) % 3]] ** 2)
                             - c["kopp"] * s[tri[(l + 2) % 3]] ** 2) for l in range(3))
    return 4 ** n * total


def flow_per_im(hop, zz):
    """b_l/Im, b_l = sum_k beta_lk the flow of Theorem B's beta on a triangle alone (W + Q per pair, nothing else at
    N = 3), exactly."""
    D = lambda a, b: Fraction(zz.get((a, b), zz.get((b, a), 0)))
    S = t2(hop, 0, 1) + t2(hop, 1, 2) + t2(hop, 0, 2)
    deg = lambda v: sum(t2(hop, v, w) for w in range(3) if w != v)
    b = [Fraction(0)] * 3
    for l in range(3):
        k, j = (l + 1) % 3, (l + 2) % 3
        W = 30 * S - 10 * (deg(l) + deg(k)) - 5 * deg(j) - 2 * t2(hop, l, k)
        Q = 5 * (D(l, j) ** 2 + D(j, k) ** 2) + Fraction(10, 3) * D(l, k) ** 2 + 2 * D(l, j) * D(j, k) - Fraction(8, 3) * D(l, k) * (D(l, j) + D(j, k))
        b[l] += W + Q
        b[k] -= W + Q
    return b


def vandermonde(x):
    return (x[0] - x[1]) * (x[1] - x[2]) * (x[2] - x[0])


def line_form(hop, zz, gd, e, m, c=C):
    bh = flow_per_im(hop, zz)
    return -e * loop_im(hop) * (c["line4"] * (1 + m) ** 2 * vandermonde(gd) + c["line2"] * sum(x * y for x, y in zip(gd, bh)))


def vertical_form(hop, zz, gu, e, c=C):
    bh = flow_per_im(hop, zz)
    return e * loop_im(hop) * (c["line4"] * vandermonde(gu) + c["line2"] * sum(x * y for x, y in zip(gu, bh)))


def ninth_equal_heights(hop, r2, delta, S, arrows, c=C):
    return c["e9"] * loop_im(hop) * (r2 + c["e9zz"] * delta ** 2) * S * vandermonde(arrows)


# ---- (W) the walk sum on the letters ------------------------------------------------------------------------

LET = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]], complex), "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1., -1])}
HEIGHT = {"I": 1, "X": 0, "Y": 0, "Z": -1}
STRINGS = ["".join(p) for p in itertools.product("IXYZ", repeat=3)]


def walks(hop, zz):
    """Every closed walk P -> (arrow at k) -> P' -> Q1 -> Q2 -> P with three steps of -i*ad_H, as (k, strings, amp);
    the matrix entries of -i*ad_H on normalised Pauli strings are Gaussian integers here, read exactly."""
    mats = {p: np.kron(np.kron(LET[p[0]], LET[p[1]]), LET[p[2]]) for p in STRINGS}
    H = g.hamiltonian(3, hop, zz)
    G = {}
    for q in STRINGS:
        img = -1j * (H @ mats[q] - mats[q] @ H)
        for p in STRINGS:
            v = complex(np.trace(mats[p] @ img) / 8)
            assert v.real == round(v.real) and v.imag == round(v.imag)
            if v != 0:
                G[(p, q)] = (int(round(v.real)), int(round(v.imag)))
    succ = {}
    for (p, q), v in G.items():
        succ.setdefault(q, []).append((p, v))
    out = []
    for k in range(3):
        for p in STRINGS:
            if p[k] != "I":
                continue
            p1 = p[:k] + "Z" + p[k + 1:]
            for q1, a1 in succ.get(p1, []):
                for q2, a2 in succ.get(q1, []):
                    a3 = G.get((p, q2))
                    if a3 is not None:
                        out.append((k, (p1, q1, q2, p), gmul(gmul(a3, a2), a1)))
    return out


def h3(vals):
    tot = 0
    for combo in itertools.combinations_with_replacement(range(len(vals)), 3):
        tot += vals[combo[0]] * vals[combo[1]] * vals[combo[2]]
    return tot


def walk_sum(walk_list, s, dl):
    """7 * sum over walks of amp * 2*delta_k * h_3(heights), as (real, imaginary) parts, for any ring of s, dl."""
    eta = lambda p: sum(s[l] * HEIGHT[p[l]] for l in range(3))
    re = im = 0
    for k, path, amp in walk_list:
        w = 7 * 2 * dl[k] * h3([eta(x) for x in path])
        re += amp[0] * w
        im += amp[1] * w
    return re, im


# ---- fitting ------------------------------------------------------------------------------------------------

def solve_exact(A, b):
    """Exact elimination with pivoting on an overdetermined system; every surplus row must be consistent."""
    n = len(A[0])
    M = [[Fraction(v) for v in row] + [Fraction(r)] for row, r in zip(A, b)]
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [v * inv for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [vi - f * vr for vi, vr in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    assert r == n, f"rank {r} < {n}"
    assert all(M[i][n] == 0 for i in range(r, len(M))), "inconsistent rows"
    sol = [Fraction(0)] * n
    for i, c in enumerate(piv):
        sol[c] = M[i][n]
    return sol


MONOS = list(itertools.combinations_with_replacement(range(6), 4))


def fit_degree_four(hop, zz, rnd, npts=140):
    rows, rhs = [], []
    for _ in range(npts):
        gd = [rnd.randint(1, 9) for _ in range(3)]
        gu = [rnd.randint(0, 9) for _ in range(3)]
        s2 = [x + y for x, y in zip(gd, gu)]
        a2 = [x - y for x, y in zip(gd, gu)]
        part = T.rate_degrees(3, g.hamiltonian(3, hop, zz), s2, a2)[4]      # Tr(M^7), M = 2L + c, gate rates
        x = s2 + a2
        rows.append([x[mono[0]] * x[mono[1]] * x[mono[2]] * x[mono[3]] for mono in MONOS])
        rhs.append(part)
    return dict(zip(MONOS, solve_exact(rows, rhs)))


def form_coefficients(hop):
    """The closed form in the gate's rates s' = gd + gu, a' = gd - gu, times 128 (Tr M^7 against Tr((L + c/2)^7)),
    as a dict over MONOS, by exact interpolation of the form itself on the same monomials."""
    import sympy as sp
    sv = sp.symbols("s0:3")
    av = sp.symbols("a0:3")
    gdv = [(sv[i] + av[i]) / 2 for i in range(3)]
    guv = [(sv[i] - av[i]) / 2 for i in range(3)]
    sh = [sv[i] / 2 for i in range(3)]
    li = loop_im(hop)
    im = sp.Rational(li.numerator, li.denominator)
    om = lambda a, b: gdv[a] * guv[b] - gdv[b] * guv[a]
    form = 128 * C["r4"] * im * sum(om(l, (l + 1) % 3) * (C["own"] * (sh[l] ** 2 + sh[(l + 1) % 3] ** 2)
                                                          + C["opp"] * sh[(l + 2) % 3] ** 2) for l in range(3))
    poly = sp.Poly(sp.expand(form), *sv, *av)
    out = {mono: Fraction(0) for mono in MONOS}
    for exps, coef in poly.terms():
        mono = tuple(sorted(sum(([i] * e for i, e in enumerate(exps)), [])))
        out[mono] = Fraction(int(coef.p), int(coef.q))
    return out


# ---- main ---------------------------------------------------------------------------------------------------

# ---- (O) the time circle: the hops at their positions, the rate part kept whole on the arcs --------------------------

CIRC_PAULI = [np.eye(2, dtype=complex), np.array([[0, 1], [1, 0]], dtype=complex),
              np.array([[0, -1j], [1j, 0]], dtype=complex), np.diag([1, -1]).astype(complex)]
CIRC_LOSS = np.array([[0, 1], [0, 0]], dtype=complex)   # |0><1|, the excited state |1> has Z = -1
CIRC_GAIN = CIRC_LOSS.T.copy()


def circ_superop(f):
    """a one-site map as a 4 x 4 matrix on the Pauli letters I, X, Y, Z."""
    return np.array([[np.trace(CIRC_PAULI[i] @ f(CIRC_PAULI[j])) / 2 for j in range(4)] for i in range(4)])


def circ_left(A):
    return circ_superop(lambda Q: A @ Q)


def circ_right(A):
    return circ_superop(lambda Q: Q @ A)


def circ_site_rates(gd, gu):
    """loss gd and gain gu on one site plus their share (gd + gu)/2 of c/2, from the dissipator itself."""
    anti = lambda A, Q: A @ Q + Q @ A
    return circ_superop(lambda Q: gd * (CIRC_LOSS @ Q @ CIRC_GAIN - anti(CIRC_GAIN @ CIRC_LOSS, Q) / 2)
                        + gu * (CIRC_GAIN @ Q @ CIRC_LOSS - anti(CIRC_LOSS @ CIRC_GAIN, Q) / 2) + (gd + gu) / 2 * Q)


# the height and the arrow, read off the dissipator: loss = gain = 1 is s = 1, delta = 0; loss 1, gain 0 is s = delta = 1/2
CIRC_HM = circ_site_rates(1, 1)
CIRC_AM = 2 * circ_site_rates(1, 0) - CIRC_HM


def circ_hop_parts(a, b):
    """the coefficient of t_ab in -i*ad_H, H containing 2*t_ab*sigma+_b*sigma-_a: from the left on both sites with -2i,
    from the right on both with +2i."""
    return [(-2j, {a: circ_left(CIRC_LOSS), b: circ_left(CIRC_GAIN)}), (2j, {a: circ_right(CIRC_LOSS), b: circ_right(CIRC_GAIN)})]


CIRC_Z = np.diag([1, -1]).astype(complex)


def circ_zz_parts(a, b):
    """the coefficient of Delta_ab in -i*ad_H, H containing Delta_ab*Z_a*Z_b: from the left on both sites with -i, from
    the right on both with +i; it changes no state."""
    return [(-1j, {a: circ_left(CIRC_Z), b: circ_left(CIRC_Z)}), (1j, {a: circ_right(CIRC_Z), b: circ_right(CIRC_Z)})]


def circ_fr(z):
    return (Fraction(z.real), Fraction(z.imag))


def circ_gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def circ_gadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def circ_powers(deg):
    """G^k = sum_j s^(k-j) delta^j P[k][j], G = s*H + delta*A."""
    P = {0: {0: np.eye(4, dtype=complex)}}
    for k in range(1, deg + 1):
        P[k] = {}
        for j, M in P[k - 1].items():
            P[k][j] = P[k].get(j, 0) + CIRC_HM @ M
            P[k][j + 1] = P[k].get(j + 1, 0) + CIRC_AM @ M
        P[k] = {j: M for j, M in P[k].items() if np.any(M != 0)}
    return P


def circ_integrate(arc_factors, n):
    """integral over the gap simplex of n gaps (sum 1) of prod (sum_{a in gapset} g_a)^power: Dirichlet,
    prod k_i! / (sum k + n - 1)!."""
    poly = {tuple([0] * n): Fraction(1)}
    for gapset, pw in arc_factors:
        for _ in range(pw):
            new = {}
            for e, c in poly.items():
                for a in gapset:
                    e2 = e[:a] + (e[a] + 1,) + e[a + 1:]
                    new[e2] = new.get(e2, 0) + c
            poly = new
    return sum((c * Fraction(math.prod(math.factorial(k) for k in e), math.factorial(sum(e) + n - 1))
                for e, c in poly.items()), Fraction(0))


def circle(N, deg, inserts, record=None):
    """The coefficient of prod t_ab over the inserted hops in Tr e^{L + c/2}, part of degree deg in the rates, as
    {monomial: (re, im)}, a monomial the exponents of (s_0..s_{N-1}, delta_0..delta_{N-1}). One hop at 0, the others in
    every cyclic order; each term (a side per hop, an order) is recorded as record(sides, order, value). An insert
    ("zz", a, b) is a ZZ term, the coefficient of Delta_ab; the same term inserted twice is counted twice here."""
    P = circ_powers(deg)
    n = len(inserts)
    parts = [circ_zz_parts(x[1], x[2]) if x[0] == "zz" else circ_hop_parts(*x) for x in inserts]
    total = {}
    for rest in itertools.permutations(range(1, n)):
        order = (0,) + rest
        pos = {k: i for i, k in enumerate(order)}
        for sides in itertools.product(range(2), repeat=n):
            coef = (Fraction(1), Fraction(0))
            ops = []
            for k in range(n):
                c, o = parts[k][sides[k]]
                coef = circ_gmul(coef, circ_fr(complex(c)))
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
                        w = Fraction(1, math.prod(math.factorial(k) for k in ks))
                        terms.append((tuple(e), ks, (w * Fraction(tr.real), w * Fraction(tr.imag))))
                new = []
                for m0, af, v0 in acc:
                    for m1, ks, v1 in terms:
                        if sum(m0) + sum(m1) <= deg:
                            new.append((tuple(a + b for a, b in zip(m0, m1)), af + [(arcs[i], ks[i]) for i in range(r) if ks[i]],
                                        circ_gmul(v0, v1)))
                acc = new
            val = {}
            for mm, af, v in acc:
                if sum(mm) == deg:
                    w = circ_integrate(af, n)
                    val[mm] = circ_gadd(val.get(mm, (Fraction(0), Fraction(0))), (w * v[0], w * v[1]))
            val = {k: circ_gmul(coef, v) for k, v in val.items() if v != (0, 0)}
            if record is not None:
                record(sides, order, val)
            for k, v in val.items():
                total[k] = circ_gadd(total.get(k, (Fraction(0), Fraction(0))), v)
    return {k: v for k, v in total.items() if v != (0, 0)}


def circ_eval(val, N, s, d):
    """a circle polynomial at heights s and arrows d (Fractions), as (re, im)."""
    out = (Fraction(0), Fraction(0))
    for mm, v in val.items():
        x = math.prod((s[i] ** mm[i] * d[i] ** mm[N + i] for i in range(N)), start=Fraction(1))
        out = circ_gadd(out, (x * v[0], x * v[1]))
    return out


def circ_odd(N, inserts, sides):
    """the sites with an odd number of hops on the bra (acting from the right); a ZZ term changes no state."""
    return tuple(l for l in range(N) if sum(sides[k] for k in range(len(inserts)) if l in inserts[k] and inserts[k][0] != "zz") % 2)


def circ_omega_poly(N, a, b, weights, scale):
    """scale * omega_ab * sum_m weights[m] * s_m^2 as {monomial: Fraction}, omega_ab = 2*(delta_a*s_b - s_a*delta_b)."""
    out = {}
    for m, wm in weights.items():
        for (x, y, sg) in ((a, b, 1), (b, a, -1)):     # 2*delta_x*s_y*sg
            e = [0] * (2 * N)
            e[N + x] += 1
            e[y] += 1
            e[m] += 2
            out[tuple(e)] = out.get(tuple(e), 0) + 2 * sg * wm * scale
    return {k: v for k, v in out.items() if v != 0}


def circ_free(at0, atw, free_ops, w):
    """One site on the circle of length 1: the loop's maps at 0 and w (or none), the maps free_ops at independent uniform
    positions, nothing between (the rate part enters only as such maps, Duhamel); the integral over the positions of Tr of
    the time-ordered product, exact: each free map on one of the arcs, in an order there, volume arc^k/k! per arc."""
    k = len(free_ops)
    arcs = [w, 1 - w] if at0 is not None else [Fraction(1)]
    tot = Fraction(0)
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
            if tr.imag != 0:
                raise ValueError("a one-site integral with an imaginary part")
            tot += vol * Fraction(tr.real)
    return tot


def circle_rows(seed):
    """(O): the time circle of section 2 and the touch rule of section 3."""
    rr = random.Random(seed + 5)
    loop = [(0, 1), (1, 2), (2, 0)]
    anti = [(1, 0), (2, 1), (0, 2)]
    f7 = math.factorial(7)

    # one site: the height and the arrow read off the dissipator are the letters' diag(1, 0, 0, -1) and 2|Z><I|, and G^k
    site_ok = np.array_equal(CIRC_HM, np.diag([1, 0, 0, -1]).astype(complex))
    arrow = np.zeros((4, 4), dtype=complex)
    arrow[3, 0] = 2
    site_ok &= np.array_equal(CIRC_AM, arrow)
    for _ in range(4):
        gd, gu = rr.randint(0, 9), rr.randint(0, 9)
        sv, dv = Fraction(gd + gu, 2), Fraction(gd - gu, 2)
        Gm = circ_site_rates(gd, gu)
        site_ok &= np.array_equal(Gm, (float(sv) * np.diag([1, 0, 0, -1]) + float(dv) * arrow).astype(complex))
        Pk = np.eye(4)
        for k in range(1, 10):
            Pk = Gm @ Pk
            ref = (float(sv) ** (k - 1) * Gm) if k % 2 else float(sv) ** k * np.diag([1, 0, 0, 1])
            site_ok &= np.array_equal(Pk, ref.astype(complex))
    check("(O) one site: the dissipator of loss and gain plus its share of c/2 is s*diag(1, 0, 0, -1) + 2*delta*|Z><I| on the "
          "letters I, X, Y, Z (the circle's height and arrow are read off it), and its powers Lambda^k = s^k on I, Z for even k, "
          "s^(k-1)*Lambda for odd k (k = 1..9), so e^{x*Lambda} = cosh(xs) + (sinh(xs)/s)*Lambda on the populations and 1 on "
          "the coherences", site_ok)

    # the triangle: 16 circle terms for the loop (and 16 for its reverse), against Theorem 1 and the generator
    groups, cubic_zero, even_ok, n_terms, per_group, term_vals = {}, True, True, 0, {}, {}

    def rec(sides, order, val):
        nonlocal cubic_zero, even_ok, n_terms
        n_terms += 1
        odd = circ_odd(3, loop, sides)
        per_group[odd] = per_group.get(odd, 0) + 1
        term_vals.setdefault(odd, []).append(val)
        g_ = groups.setdefault(odd, {})
        for k, v in val.items():
            g_[k] = circ_gadd(g_.get(k, (Fraction(0), Fraction(0))), v)
            if k[3] + k[4] + k[5] == 3:
                cubic_zero &= v == (0, 0)
            for l in range(3):     # the arrow at l comes with an even power of s_l
                if k[3 + l] == 1 and k[l] % 2 == 1:
                    even_ok &= v == (0, 0)
    c_loop = circle(3, 4, loop, record=rec)
    c_anti = circle(3, 4, anti)
    r4 = {}
    for l in range(3):
        a, b, c = l, (l + 1) % 3, (l + 2) % 3
        for k, v in circ_omega_poly(3, a, b, {a: C["own"], b: C["own"], c: C["opp"]}, Fraction(C["r4"])).items():
            r4[k] = r4.get(k, 0) + v
    thm1 = all(circ_gmul((Fraction(0), Fraction(2)), circ_gmul((Fraction(f7), Fraction(0)), v)) == (r4.get(k, 0), 0)
               for k, v in c_loop.items()) and set(c_loop) == set(r4)
    anti_ok = c_anti == {k: (-v[0], -v[1]) for k, v in c_loop.items()}
    gen_ok, gen_rows = True, 0
    for hop in ({(0, 1): 1 + 0j, (1, 2): 1 + 0j, (2, 0): 1j}, {(0, 1): 2 + 1j, (1, 2): 1 - 1j, (2, 0): 3 + 0j}):
        L = (Fraction(1), Fraction(0))
        for e in loop:
            L = circ_gmul(L, tuple(gauss_t(hop, *e)))
        Lbar = (L[0], -L[1])
        for _ in range(2):
            while True:     # loss and gain apart at each site and the three rate points not on one line
                gd = [rr.randint(0, 6) for _ in range(3)]
                gu = [rr.randint(0, 6) for _ in range(3)]
                if all(x != y for x, y in zip(gd, gu)) and (gd[1] - gd[0]) * (gu[2] - gu[0]) != (gd[2] - gd[0]) * (gu[1] - gu[0]):
                    break
            s_ = [Fraction(x + y, 2) for x, y in zip(gd, gu)]
            d_ = [Fraction(x - y, 2) for x, y in zip(gd, gu)]
            v = circ_gadd(circ_gmul(circ_eval(c_loop, 3, s_, d_), L), circ_gmul(circ_eval(c_anti, 3, s_, d_), Lbar))
            meas = rate_parts(3, hop, {}, gd, gu, 7)[4]
            gen_ok &= v[1] == 0 and f7 * v[0] == meas
            gen_rows += meas != 0
    check("(O) the triangle on the circle, 16 terms (a side for each hop, two cyclic orders): 2i*7! times the loop's "
          "coefficient is Theorem 1's form with the gate's r4, own and opp, the reversed loop's is minus it, and with the "
          "loop and its conjugate it is the generator's part of fourth degree on two triangles",
          thm1 and anti_ok and gen_ok and gen_rows >= 3 and n_terms == 16, f"{gen_rows} rows not zero")

    # grouped by the sites with an odd number of hops on the bra: kappa * omega * (own, own, opp)
    grp_ok, kappas = True, set()
    for odd, val in groups.items():
        val = {k: v for k, v in val.items() if v != (0, 0)}
        if len(odd) != 2:
            grp_ok &= not val
            continue
        a = [l for l in range(3) if l in odd and (l + 1) % 3 in odd][0]
        b, c = (a + 1) % 3, (a + 2) % 3
        form = circ_omega_poly(3, a, b, {a: C["own"], b: C["own"], c: C["opp"]}, Fraction(1))
        ratios = {circ_gmul(v, (Fraction(1) / form[k], Fraction(0))) if k in form else None for k, v in val.items()}
        grp_ok &= set(val) == set(form) and len(ratios) == 1
        kappas |= ratios
    (kap,) = kappas if len(kappas) == 1 else (None,)
    kap_ok = kap is not None and circ_gmul((Fraction(0), Fraction(2 * f7)), kap) == (Fraction(C["r4"]), 0)
    check("(O) grouped by the sites with an odd number of hops on the bra (none or two): the terms with the two at l, l+1 "
          "add up to kappa*omega_{l,l+1}*(s_l^2 + s_{l+1}^2 + 2*s_{l+2}^2), one kappa for the three pairs, 2i*7!*kappa = r4, "
          "the group with none is zero; in every term the arrow at a site comes with an even power of that site's height, "
          "and the part cubic in the arrows is zero term by term",
          grp_ok and kap_ok and cubic_zero and even_ok, f"kappa = {kap}")

    # the averages over the positions, and the constants from the circle's own counts
    moments = set()
    for n_pts in (3, 5):
        e3 = e2 = e1 = Fraction(0)
        for rest in itertools.permutations(range(1, n_pts)):
            order = (0,) + rest
            lo, hi = sorted((order.index(0), order.index(1)))
            w = frozenset(range(lo, hi))
            v = frozenset(range(n_pts)) - w
            e3 += circ_integrate([(w, 3)], n_pts) + circ_integrate([(v, 3)], n_pts)
            e2 += circ_integrate([(w, 2)], n_pts) + circ_integrate([(v, 2)], n_pts)
            e1 += circ_integrate([(w, 1), (v, 1)], n_pts)
        moments.add((e3, e2, e1))
    (e3, e2, e1), = moments if len(moments) == 1 else ((None, None, None),)
    mom_ok = (e3, e2, e1) == (Fraction(1, 2), Fraction(2, 3), Fraction(1, 6))
    pair_terms = {per_group[o] for o in per_group if len(o) == 2}
    hop_mod = {abs(complex(math.prod((circ_hop_parts(0, 1)[x][0], circ_hop_parts(1, 2)[y][0], circ_hop_parts(2, 0)[z][0]))))
               for x, y, z in itertools.product(range(2), repeat=3)}
    area = circ_integrate([], 3)
    keep = Fraction(np.trace(circ_left(CIRC_GAIN) @ circ_left(CIRC_LOSS)).real)
    per_term, per_opp = set(), set()
    for odd, vals in term_vals.items():
        if len(odd) == 2:
            a = [l for l in range(3) if l in odd and (l + 1) % 3 in odd][0]
            for m, bucket in ((a, per_term), ((a + 2) % 3, per_opp)):      # s_l^2 at the site that jumps, s_{l+2}^2 at the third corner
                e = [0] * 6
                e[3 + a] += 1
                e[(a + 1) % 3] += 1
                e[m] += 2
                bucket |= {v.get(tuple(e), (Fraction(0), Fraction(0))) for v in vals}
    one = 8 * area * keep * (e3 / 6) if e3 is not None else None
    one_opp = 8 * area * keep * (e2 / 4) if e2 is not None else None
    const_ok = mom_ok and pair_terms == {4} and hop_mod == {8.0} and len(per_term) == 1 and len(per_opp) == 1 and \
        next(iter(per_term)) == (Fraction(0), -one) and next(iter(per_opp)) == (Fraction(0), -one_opp) and keep == 2 and \
        C["r4"] == f7 * 4 * one and Fraction(C["opp"], C["own"]) == next(iter(per_opp))[1] / next(iter(per_term))[1]
    check("(O) the arc between two of the circle's positions, either side: x^3 + y^3 averages 1/2, x^2 + y^2 2/3, xy 1/6, "
          "for two of three positions and two of five; each of the four terms of a pair of sites that jump carries the same "
          "value on delta_l*s_{l+1}*s_l^2, -2i/3, in modulus the product of |2i|^3 = 8, the volume 1/2 of two ordered positions, the third "
          "corner's leading 2 (its trace) and the average (x^3 + y^3)/6 = 1/12, and r4 = 7! times four of them (the reversed loop's "
          "2i*Im and omega's 2 cancelling); on delta_l*s_{l+1}*s_{l+2}^2 each carries -4i/3, the third corner's average "
          "(x^2 + y^2)/4 = 1/6 in place of 1/12, and opp/own is the ratio of the two read off the terms", const_ok,
          f"averages {e3}, {e2}, {e1}; per term {per_term}, {per_opp}")

    # the touch rule on one site: the height's s^2 part from the rate part's own maps, a bond's two hops, the far site's 1/2
    Lm_, Lp_ = circ_left(CIRC_LOSS), circ_left(CIRC_GAIN)
    Rm_, Rp_ = circ_right(CIRC_LOSS), circ_right(CIRC_GAIN)
    words = [("none", None, None, None), ("both on the ket, sigma- first", Lm_, Lp_, "ket"),
             ("both on the ket, sigma+ first", Lp_, Lm_, "ket"), ("both on the bra", Rm_, Rp_, "bra"),
             ("both on the bra, sigma+ first", Rp_, Rm_, "bra"),
             ("sigma- on the ket, sigma+ on the bra", Lm_, Rp_, "jump"), ("sigma- on the bra, sigma+ on the ket", Rm_, Lp_, "jump"),
             ("sigma+ on the ket first, sigma- on the bra", Lp_, Rm_, "jump"), ("sigma+ on the bra first, sigma- on the ket", Rp_, Lm_, "jump")]
    # the far site q: the bond's two hops on one side of it, both orders, against its 4 without hops
    far_orders = {Fraction(np.trace(Lp_ @ Lm_).real) / 4, Fraction(np.trace(Lm_ @ Lp_).real) / 4}
    far = next(iter(far_orders)) if len(far_orders) == 1 else None
    one_ok, jump_seen, leads = far == Fraction(1, 2), 0, {}
    # a ZZ bond hanging at the site: at q its two terms on one side give z^2 = 1, 4 of 4, on different sides z(ket)*z(bra), 0
    Lz_, Rz_ = circ_left(CIRC_Z), circ_right(CIRC_Z)
    far_zz = {Fraction(np.trace(Lz_ @ Lz_).real) / 4, Fraction(np.trace(Rz_ @ Rz_).real) / 4}
    far_zz_mixed = {Fraction(np.trace(Lz_ @ Rz_).real) / 4, Fraction(np.trace(Rz_ @ Lz_).real) / 4}
    zz_ok, zz_count = far_zz == {1} and far_zz_mixed == {0}, 0
    for (gd, gu), w in itertools.product(((5, 1), (2, 7)), (Fraction(1, 3), Fraction(2, 7), Fraction(5, 11), Fraction(3, 4))):
        sv = Fraction(gd + gu, 2)                       # s = 3, delta = 2 and s = 9/2, delta = -5/2
        Gm = circ_site_rates(gd, gu)
        for name, a0, aw, kind in words:
            jump = [Gm] if kind == "jump" else []     # a site that jumps: its leading term is one jump
            lead = circ_free(a0, aw, jump, w)
            leads.setdefault((gd, gu, name), set()).add(lead)
            if lead == 0:
                one_ok = False
                continue
            n_rate = len(jump) + 2
            height = circ_free(a0, aw, [Gm] * n_rate, w) / math.factorial(n_rate) / lead / sv ** 2
            ket = far * circ_free(a0, aw, jump + [Lm_, Lp_], w) / lead
            bra = far * circ_free(a0, aw, jump + [Rm_, Rp_], w) / lead
            changed = (w ** 2 + (1 - w) ** 2) / 4
            if kind is None:
                one_ok &= height == ket == bra == Fraction(1, 4)
            elif kind == "ket":
                one_ok &= height == ket == changed and bra == Fraction(1, 4)
            elif kind == "bra":
                one_ok &= height == bra == changed and ket == Fraction(1, 4)
            else:
                one_ok &= height == (w ** 3 + (1 - w) ** 3) / 6 and ket == bra == Fraction(1, 6) and lead != 0
                jump_seen += 1
            # the ZZ pair on one side: (-i*Delta)^2 = (i*Delta)^2 = -a^2/4, the two ordered positions half of circ_free's
            # independent ones, q's 1
            zz_k = Fraction(1, 4) * Fraction(1, 2) * circ_free(a0, aw, jump + [Lz_, Lz_], w) / lead
            zz_b = Fraction(1, 4) * Fraction(1, 2) * circ_free(a0, aw, jump + [Rz_, Rz_], w) / lead
            alone, moved = Fraction(1, 8), (2 * w - 1) ** 2 / 8
            want = {None: (alone, alone), "ket": (moved, alone), "bra": (alone, moved)}.get(kind, (Fraction(1, 24), Fraction(1, 24)))
            zz_ok &= (zz_k, zz_b) == want and zz_k == ket - Fraction(1, 8) and zz_b == bra - Fraction(1, 8)
            if kind != "jump":
                zz_ok &= zz_k + zz_b == height
            if kind in (None, "jump"):    # a single Z there adds to zero (over the states, or over the jump's position)
                zz_ok &= circ_free(a0, aw, jump + [Lz_], w) == 0 and circ_free(a0, aw, jump + [Rz_], w) == 0
            zz_count += 1
    check("(O) the touch rule on one site, at four positions x of the loop's second hop (each count a polynomial of degree "
          "at most three in x), at loss 5 and gain 1 and at loss 2 and gain 7: the height's part in s^2 (the rate part's own maps at second order, at "
          "third with a jump) and the bond's two hops on the ket and on the bra (times the far site's 1/2, its trace 2 of 4, "
          "computed), each against the leading term: no hop of the loop, 1/4 each; both on the ket (either order) or both on "
          "the bra, the height and the changed side (x^2 + (1-x)^2)/4 and the other side 1/4; one on each side, the site "
          "jumps: the height (x^3 + (1-x)^3)/6 and 1/6 on each side at every x; all eight placements of the loop's two "
          "hops; the leading term the same at every position, at a site that jumps the rate of its jump, and the far "
          "site's 1/2 in each order", one_ok and jump_seen == 32 and all(len(v) == 1 for v in leads.values()) and
          all(next(iter(leads[(gd, gu, nm)])) in (gd, gu) for (gd, gu, nm) in leads if "on the ket" in nm and "on the bra" in nm))
    check("(O) the touch rule for a ZZ bond hanging at the site, at the same placements, positions and rates: at q its two "
          "terms on one side give 1 (z^2, 4 of 4, computed) and on different sides 0 (z(ket)*z(bra) over q's cells); on one side "
          "the pair carries -a^2/4 and at the site the integral of z*z over its two ordered positions, so against the "
          "leading term (int z)^2/8: 1/8 on a side the loop leaves alone, (2x - 1)^2/8 on one it changes at 0 and x, 1/24 on "
          "each side where the site jumps; on every side the hopping bond's fraction less 1/8, and where the site returns or has "
          "no hop the two sides together the height; a single Z, on either side, zero at a site with no hop or one that jumps", zz_ok and zz_count == 72)

    # five hops: the loop and a bond (0, 3) walked there and back on four sites, part of degree two; Theorem B; h + 3
    q_hop = [(0, 3), (3, 0)]
    b_groups = {}

    def rec5(sides, order, val):
        g_ = b_groups.setdefault(circ_odd(4, loop + q_hop, sides), {})
        for k, v in val.items():
            g_[k] = circ_gadd(g_.get(k, (Fraction(0), Fraction(0))), v)
    c5_loop = circle(4, 2, loop + q_hop, record=rec5)
    c5_anti = circle(4, 2, anti + q_hop)
    anti5_ok = c5_anti == {k: (-v[0], -v[1]) for k, v in c5_loop.items()}
    hop4 = {(0, 1): 1 + 0j, (1, 2): 1 + 0j, (2, 0): 1j, (0, 3): 1 + 0j}
    hop3 = {k: v for k, v in hop4.items() if k != (0, 3)}
    L = (Fraction(1), Fraction(0))      # the unit triangle's loop t01*t12*t20
    for e_ in loop:
        L = circ_gmul(L, tuple(gauss_t(hop4, *e_)))
    tb_ok, tb_rows = True, 0
    for _ in range(6):
        while True:     # loss and gain apart at every site, and Theorem B's part not zero there
            gd_ = [rr.randint(1, 6) for _ in range(4)]
            gu_ = [g_ - rr.choice((-3, -2, -1, 1, 2)) for g_ in gd_]
            gu_ = [abs(x) for x in gu_]
            gu_ = [x if x != y else x + 1 for x, y in zip(gu_, gd_)]
            sg, ag = [x + y for x, y in zip(gd_, gu_)], [x - y for x, y in zip(gd_, gu_)]
            part = T.closed_form(4, hop4, {}, sg, ag) - T.closed_form(4, hop3, {}, sg, ag)
            if part != 0:
                break
        s_ = [Fraction(x + y, 2) for x, y in zip(gd_, gu_)]
        d_ = [Fraction(x - y, 2) for x, y in zip(gd_, gu_)]
        v = circ_gadd(circ_gmul(circ_eval(c5_loop, 4, s_, d_), L), circ_gmul(circ_eval(c5_anti, 4, s_, d_), (L[0], -L[1])))
        tb_ok &= v[1] == 0 and 2 ** 7 * f7 * v[0] == part and all(x != y for x, y in zip(gd_, gu_))
        tb_rows += part != 0
    # the unit: kappa of Theorem 1's form on four sites, 2i*7!*kappa = r4*4^(N-3); a height h_m is coef(d_a s_b s_m^2)/(2 kappa)
    h_groups = {}

    def rec4(sides, order, val):
        g_ = h_groups.setdefault(circ_odd(4, loop, sides), {})
        for k, v in val.items():
            g_[k] = circ_gadd(g_.get(k, (Fraction(0), Fraction(0))), v)
    circle(4, 4, loop, record=rec4)
    kap4 = Fraction(-C["r4"] * 4, 2 * f7)         # kappa = -i*r4*4^(N-3)/(2*7!), its imaginary part

    def per_unit(val, e):
        v = val.get(tuple(e), (Fraction(0), Fraction(0)))
        return v[1] / (2 * kap4) if v[0] == 0 else None

    # every group has the shape of its pair's omega: the bond's c*omega_ab, the heights' kappa*omega_ab*sum_m h_m*s_m^2
    def omega2(a, b, scale):
        out = {}
        for (x, y, sg) in ((a, b, 1), (b, a, -1)):
            e = [0] * 8
            e[4 + x] += 1
            e[y] += 1
            out[tuple(e)] = out.get(tuple(e), 0) + 2 * sg * scale
        return out

    shape_ok = True
    for odd, g_ in b_groups.items():
        g_ = {k: v for k, v in g_.items() if v != (0, 0)}
        if not g_:
            continue
        if len(odd) != 2 or any(v[0] != 0 for v in g_.values()):
            shape_ok = False
            continue
        a, b = odd
        c = next(iter(g_.values()))[1] / omega2(a, b, 1).get(next(iter(g_)), 1)
        shape_ok &= g_ == {k: (Fraction(0), v) for k, v in omega2(a, b, c).items()}
    for odd, g_ in h_groups.items():
        g_ = {k: v for k, v in g_.items() if v != (0, 0)}
        if not g_:
            continue
        if len(odd) != 2:
            shape_ok = False
            continue
        a = [l for l in odd if (l + 1) % 3 in odd][0]
        b, c3 = (a + 1) % 3, (a + 2) % 3
        weights = {a: C["own"], b: C["own"], c3: C["opp"], 3: C["own"] + C["opp"]}
        form = {}
        for m, wm in weights.items():
            for (x, y, sg) in ((a, b, 1), (b, a, -1)):
                e = [0] * 8
                e[4 + x] += 1
                e[y] += 1
                e[m] += 2
                form[tuple(e)] = form.get(tuple(e), 0) + 2 * sg * wm * kap4
        shape_ok &= g_ == {k: (Fraction(0), v) for k, v in form.items()}
    rule_ok, seen = True, []
    for odd in ((0, 1), (1, 2), (0, 2)):
        a = [l for l in odd if (l + 1) % 3 in odd][0]
        b = (a + 1) % 3
        h = {}
        for m in range(4):
            e = [0] * 8
            e[4 + a] += 1
            e[b] += 1
            e[m] += 2
            h[m] = per_unit(h_groups[odd], e)
        e_b = [0] * 8
        e_b[4 + a] += 1
        e_b[b] += 1
        bond = per_unit(b_groups[odd], e_b)
        bond = bond / 4 if bond is not None else None      # per |2t|^2 = 4|t|^2
        rule_ok &= bond is not None and None not in (h[0], h[3]) and bond == -(h[0] + h[3])
        seen.append((odd, h[0], h[3], bond))
    rule_ok &= [x[1] for x in seen] == [1, 2, 1] and all(x[2] == 3 for x in seen) and [x[3] for x in seen] == [-4, -5, -4]
    # a bond with no end on the triangle: the loop and (3, 4) walked there and back on five sites, -(3 + 3) per |2t|^2
    off_groups = {}

    def rec_off(sides, order, val):
        g_ = off_groups.setdefault(circ_odd(5, loop + [(3, 4), (4, 3)], sides), {})
        for k, v in val.items():
            g_[k] = circ_gadd(g_.get(k, (Fraction(0), Fraction(0))), v)
    circle(5, 2, loop + [(3, 4), (4, 3)], record=rec_off)
    kap5 = Fraction(-C["r4"] * 16, 2 * f7)       # kappa at N = 5, its imaginary part
    off_ok = True
    for odd in ((0, 1), (1, 2), (0, 2)):
        a = [l for l in odd if (l + 1) % 3 in odd][0]
        e = [0] * 10
        e[5 + a] += 1
        e[(a + 1) % 3] += 1
        v = off_groups.get(odd, {}).get(tuple(e), (Fraction(0), Fraction(0)))
        off_ok &= v[0] == 0 and v[1] / (2 * kap5) / 4 == -6
    off_ok &= all(not any(v != (0, 0) for v in g_.values()) for o, g_ in off_groups.items() if o not in ((0, 1), (1, 2), (0, 2)))
    borrowed = {}
    for k in (1, 2):
        e = [0] * 8
        e[4 + k] += 1
        e[3] += 1
        val = per_unit(b_groups.get(tuple(sorted((k, 3))), {}), e)
        borrowed[k] = val / 4 if val is not None else None
    others = [o for o, g_ in b_groups.items() if any(v != (0, 0) for v in g_.values()) and o not in ((0, 1), (1, 2), (0, 2), (1, 3), (2, 3))]
    check("(O) five hops on the circle, the loop and the bond (0, 3) walked there and back on four sites: with the reversed "
          "loop it is the |t_03|^2 part of Theorem B's closed form (2^7 * 7! times it, six random rate points with loss and "
          "gain apart at every site and that part not zero); grouped by the sites with an odd number of hops on the bra, each group of the bond is "
          "c*omega of its pair and each group of the heights kappa*omega*(own, own, opp, own + opp) exactly, and in Theorem 1's unit read from r4: the height's count at site 0 is 1, 2, 1 for the "
          "pairs (0,1), (1,2), (2,0) and at site 3 it is 3 (site 3's state changed by nothing, like a side the loop leaves alone), the bond minus their sum, -4, -5, -4 per |2t|^2, and the groups with site 3 "
          "odd Theorem B's borrowed triangle, -3 on omega_13 and +3 on omega_23, nothing else; the reversed loop's polynomial "
          "exactly minus the loop's; a bond (3, 4) with no end on the triangle, on five sites, -(3 + 3) = -6",
          tb_ok and tb_rows == 6 and anti5_ok and shape_ok and rule_ok and borrowed == {1: -3, 2: 3} and not others and off_ok,
          f"(pair, count at 0, count at 3, bond): {[(o, str(x), str(y), str(z)) for o, x, y, z in seen]}, borrowed {borrowed}")

    # a ZZ bond hanging at the triangle, (0, 3) on four sites, and one with no end on it, (3, 4) on five: the term taken
    # twice (counted once, the circle counts its two orders), part of degree two, against Theorem B; -h and -3 per a^2
    zz_rows, zz_counts = True, []
    for N_, bond_, kap_ in ((4, (0, 3), kap4), (5, (3, 4), kap5)):
        z_ins = [("zz",) + bond_, ("zz",) + bond_]
        z_groups = {}

        def rec_zz(sides, order, val, N_=N_, z_ins=z_ins, z_groups=z_groups):
            g_ = z_groups.setdefault(circ_odd(N_, loop + z_ins, sides), {})
            for k, v in val.items():
                g_[k] = circ_gadd(g_.get(k, (Fraction(0), Fraction(0))), (v[0] / 2, v[1] / 2))
        z_loop = {k: (v[0] / 2, v[1] / 2) for k, v in circle(N_, 2, loop + z_ins, record=rec_zz).items()}
        z_anti = {k: (v[0] / 2, v[1] / 2) for k, v in circle(N_, 2, anti + z_ins).items()}
        zz_rows &= bool(z_loop) and z_anti == {k: (-v[0], -v[1]) for k, v in z_loop.items()}
        for _ in range(6):
            while True:     # loss and gain apart at every site, and Theorem B's part not zero there
                gd_ = [rr.randint(1, 6) for _ in range(N_)]
                gu_ = [rr.randint(0, 6) for _ in range(N_)]
                if any(x == y for x, y in zip(gd_, gu_)):
                    continue
                sg, ag = [x + y for x, y in zip(gd_, gu_)], [x - y for x, y in zip(gd_, gu_)]
                part = T.closed_form(N_, hop3, {bond_: 1}, sg, ag) - T.closed_form(N_, hop3, {}, sg, ag)
                if part != 0:
                    break
            s_ = [Fraction(x + y, 2) for x, y in zip(gd_, gu_)]
            d_ = [Fraction(x - y, 2) for x, y in zip(gd_, gu_)]
            v = circ_gadd(circ_gmul(circ_eval(z_loop, N_, s_, d_), L), circ_gmul(circ_eval(z_anti, N_, s_, d_), (L[0], -L[1])))
            zz_rows &= v[1] == 0 and 2 ** 7 * f7 * v[0] == part
        # every group exactly c * omega of its pair, the three pairs only, and c in Theorem 1's unit per a^2 = (2 Delta)^2
        cs = []
        for odd, g_ in z_groups.items():
            g_ = {k: v for k, v in g_.items() if v != (0, 0)}
            if not g_:
                continue
            if odd not in ((0, 1), (1, 2), (0, 2)) or any(v[0] != 0 for v in g_.values()):
                zz_rows = False
                continue
            a_ = [l for l in odd if (l + 1) % 3 in odd][0]
            b_ = (a_ + 1) % 3
            ea, eb = [0] * (2 * N_), [0] * (2 * N_)
            ea[N_ + a_] += 1
            ea[b_] += 1
            eb[N_ + b_] += 1
            eb[a_] += 1
            c_ = g_.get(tuple(ea), (0, 0))[1]
            zz_rows &= g_ == {tuple(ea): (Fraction(0), c_), tuple(eb): (Fraction(0), -c_)}
            cs.append((odd, c_ / (2 * kap_) / 4))
        zz_counts.append((bond_, sorted(cs)))
    # two different ZZ bonds, not both on the edges: sharing their far end, a single Z at two sites of the triangle, one of
    # which jumps; otherwise a single Z at an end off the triangle that the other does not touch
    pairs = [(4, (0, 3), (1, 3)), (4, (0, 3), (2, 3)), (4, (0, 3), (0, 1)), (5, (0, 3), (0, 4)), (5, (0, 3), (3, 4))]
    cross = [circle(N_, 2, lp + [("zz",) + b1, ("zz",) + b2]) for N_, b1, b2 in pairs for lp in (loop, anti)]
    zz_rows &= all(c_ == {} for c_ in cross) and len(cross) == 10
    # minus the height's count at site 0 that the five hops read, and minus 3 at a site off the triangle
    h0 = {o: -x for o, x, _, _ in seen}
    zz_rows &= zz_counts == [((0, 3), sorted(h0.items())), ((3, 4), [((0, 1), -3), ((0, 2), -3), ((1, 2), -3)])]
    check("(O) a ZZ bond on the circle, the term taken twice: (0, 3) hanging at site 0 on four sites and (3, 4) with no end "
          "on the triangle on five; with the reversed loop (its polynomial exactly minus the loop's) it is the Delta^2 part of "
          "Theorem B's closed form (2^7 * 7! times it, six rate points each, loss and gain apart and that part not zero); "
          "grouped by the sites with an odd number of hops on the bra, only the triangle's three pairs, each group exactly "
          "c*omega of its pair, and in Theorem 1's unit per a^2 = (2 Delta)^2 minus the height's count at site 0, -1, -2, -1 "
          "for (0, 1), (1, 2), (2, 0), against the hopping bond's -4, -5, -4 above, and -3 with no end on the triangle; no "
          "borrowed triangle; two different ZZ bonds not both on the edges, (0, 3) with (1, 3), (2, 3), (0, 1), (0, 4) and (3, 4), "
          "nothing", zz_rows, f"{zz_counts}")


def circle_edge_rows(seed):
    """(O) the triangle's edges on the circle (docs/proofs/PROOF_TOUCH_RULE_EDGES.md): for a pair (l, k) the terms whose
    odd sites are l and k are a ket trace times a bra trace (the transport proof's section 2), each side's hops a walk
    between l and k with closed walks beside it, with the loop alone the direct hop on one side and the detour over j on
    the other; split by the sides, the bonds on the edges count as its sections 5 and 6 give."""
    rr = random.Random(seed + 11)
    loop = [(0, 1), (1, 2), (2, 0)]
    anti = [(1, 0), (2, 1), (0, 2)]
    unit = {(0, 1): 1 + 0j, (1, 2): 1 + 0j, (2, 0): 1j}
    L = (Fraction(1), Fraction(0))
    for e_ in loop:
        L = circ_gmul(L, tuple(gauss_t(unit, *e_)))
    P1, P2 = Fraction(1, 6), Fraction(1, 30)      # the y-integrals of P = xy and P^2 at tau = 1

    def mono(N, a, b):
        e = [0] * (2 * N)
        e[a] += 1
        e[N + b] += 1
        return tuple(e)

    def rates(N):
        while True:
            gd = [rr.randint(1, 6) for _ in range(N)]
            gu = [rr.randint(0, 6) for _ in range(N)]
            if all(x != y for x, y in zip(gd, gu)):
                return gd, gu

    def split(N, ins, classify, ident):
        """the circle's terms by the pair (l, k) of their odd sites and a class; stray = a term with other odd sites
        that carries s_l*delta_k or s_k*delta_l of a pair of the triangle."""
        got, stray = {}, [0]

        def rec(sides, order, val):
            odd = set(circ_odd(N, ins, sides))
            for (l, k) in loop:
                keys = (mono(N, l, k), mono(N, k, l))
                if odd != {l, k}:
                    stray[0] += any(val.get(kk, (0, 0)) != (0, 0) for kk in keys)
                    continue
                acc = got.setdefault(((l, k), classify(sides, (l, k))), {})
                for kk, v in val.items():
                    acc[kk] = circ_gadd(acc.get(kk, (Fraction(0), Fraction(0))), (v[0] / ident, v[1] / ident))
        tot = {k: (v[0] / ident, v[1] / ident) for k, v in circle(N, 2, ins, record=rec).items()}
        return got, tot, stray[0]

    def holds(N, got, classes, want_of):
        ok = True
        for (l, k) in loop:
            for cls in classes:
                acc = got.get(((l, k), cls), {})
                w = want_of((l, k), cls)
                ok &= acc.get(mono(N, l, k), (0, 0)) == w and acc.get(mono(N, k, l), (0, 0)) == (-w[0], -w[1])
                ok &= all(v == (0, 0) for kk, v in acc.items() if kk not in (mono(N, l, k), mono(N, k, l)))
        return ok

    def end_to_end(N, tot, tot_anti, cf, deg):
        ok = True
        for _ in range(2):
            gd, gu = rates(N)
            sg, ag = [x + y for x, y in zip(gd, gu)], [x - y for x, y in zip(gd, gu)]
            f = [cf(r, sg, ag) for r in range(deg + 1)]
            part = (f[2] - 2 * f[1] + f[0]) / 2 if deg == 2 else (f[3] - 3 * f[2] + 3 * f[1] - f[0]) / 6
            s_ = [Fraction(x + y, 2) for x, y in zip(gd, gu)]
            d_ = [Fraction(x - y, 2) for x, y in zip(gd, gu)]
            v = circ_gadd(circ_gmul(circ_eval(tot, N, s_, d_), L), circ_gmul(circ_eval(tot_anti, N, s_, d_), (L[0], -L[1])))
            ok &= v[1] == 0 and 2 ** 7 * math.factorial(7) * v[0] == part
        return ok

    def labels(bond, lk):
        l, k = lk
        j = 3 - l - k
        lab = {l: "l", k: "k", j: "j"}
        return frozenset(lab.get(x, "o") for x in bond)

    def zz_pred(cls, e1, e2):
        """the y-integral of F_22 (detour), F_12 (direct) and -F_11*F_21 (mixed) of the transport proof's section 6."""
        lk, lj, jk = frozenset("lk"), frozenset("lj"), frozenset("jk")
        edges, same = {lk, lj, jk}, e1 == e2
        if cls == "detour":
            V = {frozenset([lj]): Fraction(1, 3), frozenset([jk]): Fraction(1, 3), frozenset([lk]): Fraction(1, 3) - 4 * P1 / 3 + 8 * P2 / 3,
                 frozenset([lj, jk]): 4 * P2, frozenset([lj, lk]): -2 * P1 / 3 + 4 * P2 / 3, frozenset([jk, lk]): -2 * P1 / 3 + 4 * P2 / 3}
            if e1 in edges and e2 in edges:
                return V[frozenset([e1, e2])] / (2 if same else 1)
            if not same:
                return Fraction(0)
            return Fraction(1, 6) if e1 & frozenset("lkj") else Fraction(1, 2)   # one end on the detour's walk, or none
        if cls == "direct":
            if same:
                return (1 - 4 * P1) / 2 if e1 == lk else Fraction(1, 6) if ("l" in e1 or "k" in e1) else Fraction(1, 2)
            return 2 * P1 - Fraction(1, 3) if {e1, e2} in ({lj, jk}, {frozenset("lo"), frozenset("ko")}) else Fraction(0)
        if same:
            return 2 * P1 - Fraction(1, 3) - 8 * P2 + 4 * P1 / 3 if e1 == lk else Fraction(0)
        return -(1 - 4 * P1) / 3 if lk in (e1, e2) and ({e1, e2} - {lk}) <= {lj, jk} else Fraction(0)

    # ZZ: two ZZ insertions, classes by their sides relative to the direct hop l-k
    zz_ok, n_zz, control_ok = True, 0, True
    zz_cases = [(3, b1, b2) for b1, b2 in itertools.combinations_with_replacement([(0, 1), (1, 2), (2, 0)], 2)]
    zz_cases += [(4, (2, 3), (2, 3)), (4, (0, 3), (0, 3)), (4, (0, 3), (1, 3)), (4, (0, 1), (0, 3)), (5, (3, 4), (3, 4))]
    for N, b1, b2 in zz_cases:
        ins = loop + [("zz",) + b1, ("zz",) + b2]

        def zz_class(sides, lk):
            r = sides[loop.index(lk)]
            zs = (sides[3], sides[4])
            return "detour" if zs == (1 - r, 1 - r) else "direct" if zs == (r, r) else "mixed"
        got, tot, stray = split(N, ins, zz_class, 2 if b1 == b2 else 1)
        tot_anti = {k: (v[0] / (2 if b1 == b2 else 1), v[1] / (2 if b1 == b2 else 1))
                    for k, v in circle(N, 2, anti + [("zz",) + b1, ("zz",) + b2]).items()}
        zz_ok &= stray == 0 and tot_anti == {k: (-v[0], -v[1]) for k, v in tot.items()}
        zz_ok &= holds(N, got, ("detour", "direct", "mixed"),
                       lambda lk, cls: (Fraction(0), -Fraction(4 ** N, 2) * zz_pred(cls, labels(b1, lk), labels(b2, lk))))

        def cf_zz(r, sg, ag, N=N, b1=b1, b2=b2):
            return T.closed_form(N, unit, {b1: r} if r else {}, sg, ag)
        if b1 == b2:
            zz_ok &= end_to_end(N, tot, tot_anti, cf_zz, 2)
        else:
            for _ in range(2):
                gd, gu = rates(N)
                sg, ag = [x + y for x, y in zip(gd, gu)], [x - y for x, y in zip(gd, gu)]
                part = (T.closed_form(N, unit, {b1: 1, b2: 1}, sg, ag) - T.closed_form(N, unit, {b1: 1}, sg, ag)
                        - T.closed_form(N, unit, {b2: 1}, sg, ag) + T.closed_form(N, unit, {}, sg, ag))
                s_ = [Fraction(x + y, 2) for x, y in zip(gd, gu)]
                d_ = [Fraction(x - y, 2) for x, y in zip(gd, gu)]
                v = circ_gadd(circ_gmul(circ_eval(tot, N, s_, d_), L), circ_gmul(circ_eval(tot_anti, N, s_, d_), (L[0], -L[1])))
                zz_ok &= v[1] == 0 and 2 ** 7 * math.factorial(7) * v[0] == part
        n_zz += 1
        # control: the transport proof's 1/3 taken as a factor per end (1 off the side's walk, 1/3 on it, ends independent)
        if b1 == b2:
            for (l, k) in loop:
                j = 3 - l - k
                for cls, path in (("detour", {l, j, k}), ("direct", {l, k})):
                    per_end = Fraction(1, 2) * math.prod(Fraction(1, 3) if x in path else Fraction(1) for x in b1)
                    read = got.get(((l, k), cls), {}).get(mono(N, l, k), (0, 0))
                    match = read == (Fraction(0), -Fraction(4 ** N, 2) * per_end)
                    control_ok &= match != (set(b1) <= path)     # fails exactly where both ends are on the side's path
    check("(O) the triangle's edges, ZZ: for a pair (l, k) the terms whose odd sites are l and k, sorted by the sides of "
          "their two ZZ against the side of the loop's hop l-k (by parity the two hops over j stand on the other: the "
          "transport proof's direct hop and detour), both on the detour's, both on the direct hop's, one on each, are "
          "at s_l*delta_k exactly -i*4^N/2 (Theorem B's 336*15*4^N/7! per Im(loop), the loop and its reverse "
          "giving 2i*Im) times the y-integrals of its F_22, F_12 and -F_11*F_21, at s_k*delta_l exactly minus, nothing else "
          "in a class and nothing of these monomials with other odd sites; all six pairs of the three edges on three "
          "sites, (2,3)^2, (0,3)^2, (0,3)(1,3), (0,1)(0,3) on four and (3,4)^2 on five, for all three pairs; each against "
          "Theorem B's closed form at random rates (for (0,3)(1,3) and (0,1)(0,3) both are zero)", zz_ok,
          f"{n_zz} pairs of bonds")
    check("(O) the triangle's edges, control: the transport proof's 1/3 (the average of zeta^2 over a hop's point) taken as a factor "
          "per end, a ZZ taken twice counting on each side 1/2 times 1 for an end off that side's walk and 1/3 for an end "
          "on it, fails exactly on the sides where both ends of the bond are on the walk (the three edges on the detour's "
          "side, l-k on the direct hop's) and holds on the others", control_ok)

    # hops: the loop and a bond walked there and back, classes by the number of hops on each side
    frac = {"1|4": {"off": Fraction(1, 8), "lk1": Fraction(1, 12), "j1": Fraction(1, 12), "edge_j": Fraction(1, 24), "edge_lk": Fraction(1, 40)},
            "2|3": {"off": Fraction(1, 8), "lk1": Fraction(1, 12), "j1": Fraction(1, 8), "edge_j": Fraction(1, 12), "edge_lk": Fraction(1, 24)}}

    def position(bond, lk):
        lab = labels(bond, lk)
        if lab == frozenset("lk"):
            return "edge_lk"
        if "o" not in lab:
            return "edge_j"
        return "lk1" if lab & frozenset("lk") else "j1" if "j" in lab else "off"
    hop_ok, read = True, {}
    for N, bond in ((3, (0, 1)), (3, (1, 2)), (3, (2, 0)), (4, (0, 3)), (5, (3, 4))):
        ins = loop + [bond, bond[::-1]]
        ident = 2 if bond in loop else 1
        got, tot, stray = split(N, ins, lambda sides, lk: {1: "1|4", 4: "1|4", 2: "2|3", 3: "2|3"}.get(sum(sides), "0|5"), ident)
        tot_anti = {k: (v[0] / ident, v[1] / ident) for k, v in circle(N, 2, anti + [bond, bond[::-1]]).items()}
        hop_ok &= stray == 0 and tot_anti == {k: (-v[0], -v[1]) for k, v in tot.items()}
        for (l, k) in loop:
            for cls in ("1|4", "2|3"):
                v = got.get(((l, k), cls), {}).get(mono(N, l, k), (0, 0))
                read.setdefault((cls, position(bond, (l, k))), set()).add(Fraction(v[1]) / (-4 * 4 ** N))
        hop_ok &= holds(N, got, ("1|4", "2|3", "0|5"),
                        lambda lk, cls: (Fraction(0), -4 * 4 ** N * frac[cls][position(bond, lk)] if cls in frac else Fraction(0)))
        key = bond if bond in unit else None

        def cf_hop(r, sg, ag, N=N, bond=bond, key=key):
            h = dict(unit)
            if key:
                h[key] = h[key] * r
            else:
                h[bond] = complex(r)
            h = {k: v for k, v in h.items() if v != 0}
            return T.closed_form(N, h, {}, sg, ag)
        hop_ok &= end_to_end(N, tot, tot_anti, cf_hop, 3 if key else 2)
    check("(O) the triangle's edges, hops: the loop with a bond walked there and back, the terms whose odd sites are a "
          "pair (l, k) split by the hops on each side, one against four (the transport proof's g_1 against g_4) and two "
          "against three (g_2 against g_3), are at s_l*delta_k exactly -4i*4^N (Theorem B's 336*120*4^N/7! per Im(loop) "
          "and |t|^2, times 2i*Im) times its section 5's fractions, an edge through j 1/24 and 1/12, the edge l-k 1/40 and "
          "1/24, at s_k*delta_l exactly minus, nothing else in a class, nothing of these monomials from terms whose odd sites "
          "are another pair (all five hops on one side among them, with no odd site); the three "
          "edges for all three pairs, (0, 3) on four sites at 1/12 and 1/12 at l or k, 1/12 and 1/8 at j, and (3, 4) on five "
          "at 1/8 and 1/8; each against "
          "Theorem B's closed form, its part of degree three (edge) or two (hanging) in a scale of the bond", hop_ok)
    # side by side: the fractions read are additive in the touches, off less one decrement per end, except l-k one against four
    one = {key: next(iter(v)) for key, v in read.items() if len(v) == 1}
    add_ok = len(one) == len(read) == 10
    if add_ok:
        dec = lambda c, pos: one[(c, "off")] - one[(c, pos)]
        additive = {(c, "edge_j"): one[(c, "off")] - dec(c, "lk1") - dec(c, "j1") for c in ("1|4", "2|3")}
        additive.update({(c, "edge_lk"): one[(c, "off")] - 2 * dec(c, "lk1") for c in ("1|4", "2|3")})
        add_ok = all(one[key] == additive[key] for key in additive if key != ("1|4", "edge_lk"))
        add_ok &= one[("1|4", "edge_lk")] != additive[("1|4", "edge_lk")]
        add_ok &= 120 * (one[("1|4", "edge_lk")] - additive[("1|4", "edge_lk")]) == -2
    check("(O) the triangle's edges, hops side by side: the fractions read on the circle (a bond off the triangle on five "
          "sites, hanging at l or k and at j on four, the edges on three, each the same for all three pairs) are additive in "
          "the touches, the bond off the triangle less, in each class, the decrement read for each end (at l or k, at j), "
          "for the edges through j in both classes and "
          "for the edge l-k with two hops against three; with one hop against four the edge l-k reads 1/40 against the "
          "additive 1/24, which is all of Theorem B's two less (120 times the difference is -2)", add_ok, f"{sorted(one.items())}")
    # the edge l-k with one hop against four: the terms whose lone hop is the bond's opposite one are the word phi_2
    phi_ok, phi_read = True, []
    for (l, k) in loop:
        ins = loop + [(l, k), (k, l)]
        parts = {"opposite": (Fraction(0), Fraction(0)), "other": (Fraction(0), Fraction(0))}

        def rec_phi(sides, order, val, ins=ins, l=l, k=k, parts=parts):
            if set(circ_odd(3, ins, sides)) != {l, k} or sum(sides) not in (1, 4):
                return
            lone_side = 1 if sum(sides) == 1 else 0
            lone = [i for i in range(5) if sides[i] == lone_side][0]
            v = val.get(mono(3, l, k), (0, 0))
            key = "opposite" if lone == 4 else "other"
            parts[key] = circ_gadd(parts[key], (Fraction(v[0]) / 2, Fraction(v[1]) / 2))
        circle(3, 2, ins, record=rec_phi)
        fr = {key: v[1] / (-4 * 4 ** 3) for key, v in parts.items()}
        phi_read.append(fr)
        phi_ok &= all(v[0] == 0 for v in parts.values())
        phi_ok &= fr == {"opposite": -Fraction(1, 30), "other": Fraction(7, 120)}
    check("(O) the triangle's edges, the word phi_2: on the edge l-k with one hop against four, the terms whose lone hop "
          "is the bond's, opposite in direction to the loop's (the other side then walks l -> k -> j -> l -> k), read "
          "-1/30 = -(1/2)*int(phi_2), the others (1/2)*int(phi_1) = 7/120, for all three edges as the pair's own", phi_ok,
          f"{phi_read[0]}")


def plus_two_rows():
    """(O) the edge l-k's +2 (docs/proofs/PROOF_TOUCH_RULE_EDGES.md section 2): the transport proof's amplitude at order
    four read with its operators, the two ends' arcs integrated exactly, and the joint term of their signs."""
    # polynomials in two variables as {(i, j): Fraction}
    def padd(a, b):
        out = dict(a)
        for kk, vv in b.items():
            out[kk] = out.get(kk, Fraction(0)) + vv
        return {kk: vv for kk, vv in out.items() if vv != 0}

    def pscale(a, c):
        return {kk: vv * c for kk, vv in a.items() if vv * c != 0}

    def pmul(a, b):
        out = {}
        for (i1, j1), c1 in a.items():
            for (i2, j2), c2 in b.items():
                kk = (i1 + i2, j1 + j2)
                out[kk] = out.get(kk, Fraction(0)) + c1 * c2
        return {kk: vv for kk, vv in out.items() if vv != 0}

    def peval(a, xv, yv):
        return sum((c * xv ** i * yv ** j for (i, j), c in a.items()), Fraction(0))

    X1, Y1, ONE = {(1, 0): Fraction(1)}, {(0, 1): Fraction(1)}, {(0, 0): Fraction(1)}

    def ppow(a, n):
        out = ONE
        for _ in range(n):
            out = pmul(out, a)
        return out
    phi1 = padd(pscale(padd(ppow(X1, 4), ppow(Y1, 4)), Fraction(1, 6)),
                pscale(padd(pmul(ppow(X1, 3), Y1), pmul(X1, ppow(Y1, 3))), Fraction(1, 2)))
    phi2 = padd(padd(pscale(padd(ppow(X1, 4), ppow(Y1, 4)), Fraction(1, 12)),
                     pscale(padd(pmul(ppow(X1, 3), Y1), pmul(X1, ppow(Y1, 3))), Fraction(1, 6))),
                pscale(pmul(ppow(X1, 2), ppow(Y1, 2)), Fraction(1, 2)))

    # (1) the operators: three sites, l = 0, k = 1, j = 2, a site's state 1 = excited, the hop a -> b lowers a, raises b
    n3 = 3
    i2 = np.eye(2, dtype=np.int64)
    sp_ = np.array([[0, 0], [1, 0]], dtype=np.int64)
    sm_ = sp_.T.copy()

    def site(op, i):
        m = np.array([[1]], dtype=np.int64)
        for s_ in range(n3):
            m = np.kron(m, op if s_ == i else i2)
        return m

    def hop(a, b):
        return site(sp_, b) @ site(sm_, a)
    l, k, j = 0, 1, 2

    def amplitude(hops):
        """the coefficient of the product of the hops in sum_(p+q=4) Tr(s+_l H^p s-_k H^q) x^p y^q/(p! q!)."""
        out = {}
        for pp in range(len(hops) + 1):
            tot = 0
            for perm in itertools.permutations(range(len(hops))):
                m = site(sp_, l)
                for i in perm[:pp]:
                    m = m @ hops[i]
                m = m @ site(sm_, k)
                for i in perm[pp:]:
                    m = m @ hops[i]
                tot += int(np.trace(m))
            if tot:
                out[(pp, len(hops) - pp)] = Fraction(tot, math.factorial(pp) * math.factorial(len(hops) - pp))
        return out
    op_ok = amplitude([hop(l, j), hop(j, k), hop(l, k), hop(k, l)]) == phi1                # kappa/2 = 1 at N = 3
    op_ok &= amplitude([hop(l, k), hop(l, k), hop(k, j), hop(j, l)]) == pscale(phi2, 2)    # two equal hops: each word twice

    # (2) the arcs: E over u, v of l0 * ly, integrated exactly region by region at rational y
    def integ_u(poly_uv, lo, hi):
        """integrate a polynomial in (u, v) over u from lo to hi, each a Fraction or the string 'v'; a polynomial in v."""
        out = {}
        for (iu, iv), c in poly_uv.items():
            for bound, sgn in ((hi, 1), (lo, -1)):
                c2 = sgn * c / (iu + 1)
                if bound == "v":
                    kk = (0, iv + iu + 1)
                    out[kk] = out.get(kk, Fraction(0)) + c2
                else:
                    kk = (0, iv)
                    out[kk] = out.get(kk, Fraction(0)) + c2 * Fraction(bound) ** (iu + 1)
        return out

    def integ_v(poly_v, lo, hi):
        return sum((c * (Fraction(hi) ** (iv + 1) - Fraction(lo) ** (iv + 1)) / (iv + 1) for (_, iv), c in poly_v.items()),
                   Fraction(0))

    U, V = {(1, 0): Fraction(1)}, {(0, 1): Fraction(1)}

    def arcs(yv):
        total = Fraction(0)
        for vin in "AB":                  # A: v in (0, y); B: v in (y, 1)
            for uin in "AB":
                for order in (("u<v", "v<u") if uin == vin else ("-",)):
                    lo_v, hi_v = (0, yv) if vin == "A" else (yv, 1)
                    lo_u, hi_u = (0, yv) if uin == "A" else (yv, 1)
                    u_lt_v = order == "u<v" if order != "-" else (uin == "A" and vin == "B")
                    l0 = padd(ONE, pscale(V, -1)) if u_lt_v else V
                    fwd = padd(V, {(0, 0): -Fraction(yv)} if vin == "B" else {(0, 0): 1 - Fraction(yv)})
                    u_on_y = (uin == "B" and u_lt_v) if vin == "B" else (uin == "B" or u_lt_v)
                    ly = padd(ONE, pscale(fwd, -1)) if u_on_y else fwd
                    integrand = pmul(l0, ly)
                    if order == "u<v":
                        inner = integ_u(integrand, lo_u, "v")
                    elif order == "v<u":
                        inner = integ_u(integrand, "v", hi_u)
                    else:
                        inner = integ_u(integrand, lo_u, hi_u)
                    total += integ_v(inner, lo_v, hi_v)
        return total
    ys = [Fraction(1, 7), Fraction(1, 3), Fraction(1, 2), Fraction(5, 6), Fraction(2, 9)]
    arc_ok = all(arcs(yv) == peval(phi1, 1 - yv, yv) == ((1 + 2 * yv) * (1 - yv) ** 3 + (3 - 2 * yv) * yv ** 3) / 6
                 for yv in ys)

    # (3) the joint term of the signs: <theta_l theta_k> = 4 phi_1 - 1/3 = (x - y)^2 (1 + 2xy)/3, its integral 2/15, the +2
    joint = padd(pscale(phi1, 4), {(0, 0): -Fraction(1, 3)})
    xmy = padd(X1, pscale(Y1, -1))
    form = pscale(pmul(pmul(xmy, xmy), padd(ONE, pscale(pmul(X1, Y1), 2))), Fraction(1, 3))
    joint_ok = all(peval(joint, 1 - yv, yv) == peval(form, 1 - yv, yv) for yv in ys + [Fraction(0), Fraction(1)])
    integral = sum((c * Fraction(math.factorial(i) * math.factorial(jj), math.factorial(i + jj + 1))
                    for (i, jj), c in joint.items()), Fraction(0))        # int_0^1 x^i y^j dy, x = 1 - y
    joint_ok &= integral == Fraction(2, 15) and integral / 8 * 120 == 2
    # controls: the mean of phi_1 over y is not the 1/9 of two independent ends; the additive 1/12 only at y = 1/2
    def pint(a):
        return sum((c * Fraction(math.factorial(i) * math.factorial(jj), math.factorial(i + jj + 1))
                    for (i, jj), c in a.items()), Fraction(0))
    ctrl = pint(phi1) == Fraction(7, 60)
    ctrl &= [yv for yv in ys if peval(phi1, 1 - yv, yv) == Fraction(1, 12)] == [Fraction(1, 2)]
    ctrl &= pint(joint) - Fraction(1, 9) == Fraction(1, 45)      # what the shared hops add to two independent ends

    # (4) counting the orders of the labelled hops and the two marks on the circle, a word of q hops on the arc y and p
    # on the arc x weighing x^p y^q/(p! q!): each end alternates with chance 1/3, and both with phi_1 here, 1/6 on an
    # edge through j (one hop against four) and (x^3 + y^3)/3 on the edge l-k with two hops against three
    def orders(hops, ends):
        n = len(hops)
        res = {e: {} for e in ends}
        for perm in itertools.permutations(range(n)):
            for q in range(n + 1):
                seq = [(l, +1)] + [h for i in perm[:q] for h in ((hops[i][0], -1), (hops[i][1], +1))] + [(k, -1)] \
                      + [h for i in perm[q:] for h in ((hops[i][0], -1), (hops[i][1], +1))]
                ev = {}
                for s_, sg in seq:
                    ev.setdefault(s_, []).append(sg)
                alt = {s_: all(e[i] != e[(i + 1) % len(e)] for i in range(len(e))) for s_, e in ev.items()}
                w = Fraction(1, math.factorial(q) * math.factorial(n - q))
                for e in ends:
                    if all(alt[s_] for s_ in e):
                        res[e][(n - q, q)] = res[e].get((n - q, q), Fraction(0)) + w
        return res
    def at_every_y(a, b):
        return all(peval(a, 1 - yv, yv) == peval(b, 1 - yv, yv) for yv in ys + [Fraction(0), Fraction(1), Fraction(3, 11)])
    third = {(0, 0): Fraction(1, 3)}
    cube = pscale(padd(ppow(X1, 3), ppow(Y1, 3)), Fraction(1, 3))
    cases = [([(l, j), (j, k), (l, k), (k, l)], (l, k), phi1, 1, form),                       # l-k, one against four
             ([(l, j), (j, k), (l, j), (j, l)], (l, j), {(0, 0): Fraction(1, 6)}, 2, third),    # l-j: l->j twice
             ([(l, j), (j, k), (j, k), (k, j)], (j, k), {(0, 0): Fraction(1, 6)}, 2, third),    # j-k: j->k twice
             ([(l, k), (l, k), (k, l)], (l, k), cube, 2, pmul(xmy, xmy))]                        # l-k, two against three
    ord_ok = True
    for hops_, (e1, e2), both, twice, jt in cases:
        r = orders(hops_, [(e1,), (e2,), (e1, e2)])
        ord_ok &= at_every_y(r[(e1,)], third) and at_every_y(r[(e2,)], third) and at_every_y(r[(e1, e2)], both)
        jterm = padd(pscale(r[(e1, e2)], 4), {(0, 0): -Fraction(1, 3)})
        ord_ok &= at_every_y(jterm, jt)
        if twice == 1:       # control: the two ends of the edge l-k are not independent
            ctrl &= not at_every_y(r[(e1, e2)], pmul(r[(e1,)], r[(e2,)]))
        # the value per the bond off the triangle's 1/8: (1 - 1/3 - 1/3 + joint)/(times the hop stands twice); the touch
        # count 1/3 at every y where the hop stands twice on its side and the joint term is 1/3, after the integral where
        # it is (x - y)^2, and short of the joint term itself where nothing stands twice
        val = pscale(padd(third, jterm), Fraction(1, twice))
        if twice == 2 and jt is third:
            ord_ok &= at_every_y(val, third)
        elif twice == 2:
            ord_ok &= pint(val) == Fraction(1, 3) and not at_every_y(val, third)
        else:
            ord_ok &= pint(val) - Fraction(1, 3) == Fraction(2, 15)
    check("(O) the triangle's edges, the +2 on the edge l-k: the transport proof's amplitude at order four, read with its "
          "operators on three sites, gives the detour with the bond l-k walked there and back as kappa/2 * phi_1 and the "
          "word with the direct hop twice as kappa/2 * phi_2 (each of its words counted twice), at every y; the mean over "
          "the bond's two hops of the product of the two ends' arcs (each the length between its mark and the back hop, "
          "away from the forward hop), integrated exactly region by region at five rational y, is phi_1 and "
          "[(1 + 2y)x^3 + (1 + 2x)y^3]/6; the joint term of the two ends' signs, 4 phi_1 - 1/3, is (x - y)^2 (1 + 2xy)/3 "
          "with integral 2/15, which times the off bond's 1/8 is 2 in 120ths, of it 1/9 what two independent ends give and "
          "1/45 the shared hops; counting the orders of the hops on the circle, each end alternates with chance 1/3 and "
          "both with phi_1 here, 1/6 on the edges through j (one hop against four) and (x^3 + y^3)/3 on the edge l-k with "
          "two against three, joint terms (x - y)^2 (1 + 2xy)/3, 1/3 and (x - y)^2, the halving for the hop that stands "
          "twice giving back the touch count at every y and after the integral, and nothing halving here; controls: the "
          "two ends of the edge l-k are not independent (their joint chance is not the product of theirs), and the "
          "additive 1/12 is phi_1 only at y = 1/2",
          op_ok and arc_ok and joint_ok and ctrl and ord_ok,
          f"operators {op_ok}, arcs {arc_ok}, joint {joint_ok}, controls {ctrl}, orders {ord_ok}")


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    rnd = random.Random(seed)
    unit = {(0, 1): 1 + 0j, (1, 2): 1 + 0j, (2, 0): 1j}
    tris = [("unequal |t|, ZZ", {(0, 1): 2 + 1j, (1, 2): 1 - 1j, (2, 0): 3 + 0j}, {(0, 1): 2, (1, 2): -1, (0, 2): 3}),
            ("equal |t|^2 = 5, ZZ 2", {(0, 1): 2 + 1j, (1, 2): 2 + 1j, (2, 0): 2 + 1j}, {(0, 1): 2, (1, 2): 2, (0, 2): 2}),
            ("a pure DM bond", {(0, 1): 1 + 0j, (1, 2): 2 + 0j, (2, 0): 3j}, {(1, 2): 1})]

    # (F) the fit on the unit triangle, coefficient for coefficient, then the form on other triangles
    fitted = fit_degree_four(unit, {}, rnd)
    want = form_coefficients(unit)
    check("(F) the part of fourth degree on the unit triangle, fitted over all 126 monomials, has exactly the "
          "coefficients of 13440*Im*sum_cyc omega_{l,l+1}*(s_l^2 + s_{l+1}^2 + 2*s_{l+2}^2)",
          fitted == want and any(v != 0 for v in want.values()),
          f"{sum(1 for v in want.values() if v != 0)} nonzero coefficients")
    rows_f = []
    for name, hop, zz in tris:
        ok, seen = True, False
        for _ in range(3):
            gd = [rnd.randint(1, 9) for _ in range(3)]
            gu = [rnd.randint(0, 9) for _ in range(3)]
            meas = rate_parts(3, hop, zz, gd, gu, 7)[4]
            rows_f.append((hop, gd, gu, meas))
            ok &= meas == r4_form(hop, gd, gu)
            seen |= meas != 0
        check(f"(F) {name}: the part of fourth degree is the same form at three random rate points", ok and seen)

    # the degrees the proof takes from F137's maps: all eight degrees 0 .. 7 split by eight scalings, only 2 and 4
    ok = True
    for name, hop, zz in tris:
        gd = [rnd.randint(1, 9) for _ in range(3)]
        gu = [rnd.randint(0, 9) for _ in range(3)]
        vals = [centred_trace(3, hop, zz, [l * x for x in gd], [l * x for x in gu], 7) for l in range(1, 9)]
        parts = T.solve([[l ** d for d in range(8)] for l in range(1, 9)], vals)
        ok &= all(parts[d] == 0 for d in (0, 1, 3, 5, 6, 7)) and parts[2] != 0 and parts[4] != 0
    check("(F) on the three other triangles the seventh trace split into all eight degrees 0 to 7: only degrees two "
          "and four are not zero", ok)

    # (W) the walk sum: as a polynomial on the unit triangle, at random rates on the other three
    import sympy as sp
    sv, dv = sp.symbols("s0:3"), sp.symbols("d0:3")
    wl = walks(unit, {})
    re, im = walk_sum(wl, sv, dv)
    form = 26880 * sum(dv[l] * (sv[(l + 1) % 3] - sv[(l + 2) % 3]) * (sv[0] ** 2 + sv[1] ** 2 + sv[2] ** 2
                                                                      - sv[(l + 1) % 3] * sv[(l + 2) % 3]) for l in range(3))
    site0 = [w for w in wl if w[0] == 0]
    re0, _ = walk_sum(site0, sv, dv)
    check("(W) on the unit triangle the walk sum (one arrow, three hops, h_3 of the heights, times 7) is Theorem 1 as a "
          "polynomial; 144 walks, 48 per arrow site, each of amplitude +-8; the arrow at site 0 alone gives "
          "7*2*8*240*d0*(s1 - s2)(s0^2 + s1^2 + s2^2 - s1*s2)",
          sp.expand(re - form) == 0 and im == 0 and len(wl) == 144 and len(site0) == 48
          and all(abs(a[0]) == 8 and a[1] == 0 for _, _, a in wl)
          and sp.expand(re0 - 7 * 2 * 8 * 240 * dv[0] * (sv[1] - sv[2]) * (sv[0] ** 2 + sv[1] ** 2 + sv[2] ** 2 - sv[1] * sv[2])) == 0)
    ok = True
    for name, hop, zz in tris:
        wl = walks(hop, zz)
        for _ in range(2):
            gd = [rnd.randint(1, 9) for _ in range(3)]
            gu = [rnd.randint(0, 9) for _ in range(3)]
            re, im = walk_sum(wl, [Fraction(x + y, 2) for x, y in zip(gd, gu)], [Fraction(x - y, 2) for x, y in zip(gd, gu)])
            ok &= im == 0 and re == r4_form(hop, gd, gu)
    check("(W) on the three other triangles the walk sum is the form at random rates, the flux-even walks cancelling", ok)

    # (K) the part of fourth degree on graphs past the triangle: spectators, two triangles
    specs = [("a site hanging on corner 0 by a hopping bond, ZZ to corner 2", 4,
              {(0, 1): 1 + 0j, (1, 2): 2 + 1j, (2, 0): 1j, (3, 0): 1 + 1j}, {(0, 1): 1, (2, 3): 2}),
             ("two triangles sharing the edge 0-1, ZZ across", 4,
              {(0, 1): 1 + 1j, (1, 2): 1 + 0j, (2, 0): 2j, (1, 3): 2 + 0j, (3, 0): 1 - 1j}, {(2, 3): 1, (0, 1): 2}),
             ("two spectators, one by hopping, one by ZZ alone", 5,
              {(0, 1): 1 + 1j, (1, 2): 1 + 0j, (2, 0): 2j, (3, 1): 1 + 0j}, {(2, 4): 1, (0, 2): 1})]
    rows_k = []
    for name, n, hop, zz in specs:
        ok, seen = True, False
        for _ in range(2 if n == 5 else 3):
            gd = [rnd.randint(1, 6) for _ in range(n)]
            gu = [rnd.randint(0, 6) for _ in range(n)]
            meas = rate_parts(n, hop, zz, gd, gu, 7)[4]
            rows_k.append((n, hop, gd, gu, meas))
            ok &= meas == triangle_sum_form(n, hop, gd, gu)
            seen |= meas != 0
        ok &= seen
        check(f"(K) {name} (N = {n}): the part of fourth degree is the sum over the triangles of Theorem 1's form, the "
              "spectators' heights in the product alone", ok)

    # (G) the line form and the vertical form, unequal weights included
    rows_g = []
    ok = True
    for name, hop, zz in [("unit", unit, {})] + tris:
        for _ in range(2):
            e, m = rnd.randint(1, 4), rnd.randint(0, 3)
            gd = [rnd.randint(0, 6) for _ in range(3)]
            gu = [e + m * x for x in gd]
            meas = centred_trace(3, hop, zz, gd, gu, 7)
            rows_g.append(("line", hop, zz, gd, e, m, meas))
            ok &= meas == line_form(hop, zz, gd, e, m)
            gu2 = [rnd.randint(0, 6) for _ in range(3)]
            e2 = rnd.randint(1, 4)
            meas2 = centred_trace(3, hop, zz, [e2] * 3, gu2, 7)
            rows_g.append(("vertical", hop, zz, gu2, e2, None, meas2))
            ok &= meas2 == vertical_form(hop, zz, gu2, e2)
    check("(G) on lines gu = e + m*gd and on vertical lines gd = e the seventh trace is the line form, on all four "
          "triangles", ok and any(r[-1] != 0 for r in rows_g))
    old = ({(0, 1): 2 + 1j, (1, 2): 2 + 1j, (0, 2): 3 - 4j}, {(0, 1): 2, (1, 2): 2, (0, 2): 3})
    b = flow_per_im(*old)
    ratio = Fraction(C["line2"]) * b[0] / C["line4"]
    check("(G) t01 = t12 = 2+i, t02 = 3-4i, ZZ 2, 2, 3: b = Im*(473/3, 0, -473/3), and the seventh trace on a line is "
          "a multiple of e*(g0 - g2)*[(1+m)^2*(g0 - g1)(g1 - g2) - 7568/15]",
          b == [Fraction(473, 3), 0, Fraction(-473, 3)] and ratio == Fraction(7568, 15), f"{b}, {ratio}")
    # a point of that curve: m = 0, g1 - g2 = 1, g0 - g1 = 7568/15; scaled by 15 to integers
    gd = [Fraction(7568, 15) + 1, 1, 0]
    gu = [Fraction(1)] * 3
    sc = 15                                  # H and the rates together: the trace scales by 15^7, the zero stays
    hop15 = {k: sc * v for k, v in old[0].items()}
    zz15 = {k: sc * v for k, v in old[1].items()}
    seventh = centred_trace(3, hop15, zz15, [int(sc * x) for x in gd], [int(sc * x) for x in gu], 7)
    off = [int(sc * x) for x in gd]
    off[0] += 1                              # one site moved (moving all three is a translation, along the cylinder)
    near = centred_trace(3, hop15, zz15, off, [int(sc * x) for x in gu], 7)
    along = centred_trace(3, hop15, zz15, [int(sc * x) + 1 for x in gd], [int(sc * x) for x in gu], 7)
    check("(G) on a point of that curve the seventh trace is zero, also after moving every gd by one (the surface is a "
          "cylinder along (1, 1, 1)); moving one site by one, it is not", seventh == 0 and along == 0 and near != 0)

    # two recorded values by Theorem 1 and Theorem 2: F137's temperature gradient, the transport proof's 322560
    tg_gd, tg_gu = [4, 6, 8], [2, 4, 6]
    tg = centred_trace(3, unit, {}, tg_gd, tg_gu, 7)
    check("(G) F137's temperature gradient on the unit triangle (gd = 2(n+1), gu = 2n, n = 1, 2, 3): the seventh trace "
          "is 430080, Theorem 1 at one arrow, and the line form gives it", tg == 430080 == r4_form(unit, tg_gd, tg_gu)
          and tg == line_form(unit, {}, tg_gd, -2, 1), f"{tg}")
    hop322 = {(0, 1): 1 + 0j, (1, 2): 1 + 1j, (2, 0): 2j}
    t322 = centred_trace(3, hop322, {}, [3, 5, 2], [1, 3, 0], 7)
    check("(G) the transport proof's triangle t = 1, 1+i, 2i at gd = (3, 5, 2), gu = gd - 2: the seventh trace is 322560, "
          "the line form with <gd, b> = 0", t322 == 322560 == line_form(hop322, {}, [3, 5, 2], -2, 1), f"{t322}")

    # a line at m = -1 on the unequal triangle, where b is not zero
    hopM, zzM = tris[0][1], tris[0][2]
    gdM = [2, 5, 1]
    lineM = centred_trace(3, hopM, zzM, gdM, [3 - x for x in gdM], 7)
    check("(G) a line gu = 3 - gd (m = -1) on the unequal triangle, b not zero: the seventh trace is the line form",
          lineM == line_form(hopM, zzM, gdM, 3, -1) and lineM != 0 and any(v != 0 for v in flow_per_im(hopM, zzM)),
          f"{lineM}")

    # the shear d -> d + s at every site keeps omega and s: the fifth and seventh traces stay, the ninth moves
    hopH, zzH = tris[0][1], tris[0][2]
    gdH, guH = [5, 3, 6], [1, 3, 2]
    sH = [(x + y) // 2 for x, y in zip(gdH, guH)]
    gdH2, guH2 = [x + v for x, v in zip(gdH, sH)], [y - v for y, v in zip(guH, sH)]
    before = [centred_trace(3, hopH, zzH, gdH, guH, m) for m in (5, 7, 9)]
    after = [centred_trace(3, hopH, zzH, gdH2, guH2, m) for m in (5, 7, 9)]
    check("(G) the shear d_l -> d_l + s_l on the unequal triangle: the fifth and seventh traces unchanged, the ninth "
          "changed", before[:2] == after[:2] and before[1] != 0 and before[2] != after[2], f"{before} -> {after}")

    # (S) a triangle with equal weights, without the full symmetry of the sites: fifth and seventh zero on equal heights, ninth not
    hopS = {(0, 1): 11 + 3j, (1, 2): 11 + 3j, (2, 0): 5 + 0j}
    zzS = {(0, 2): 21}
    bS = flow_per_im(hopS, zzS)
    gdS, guS = [4 + a for a in (3, -1, 2)], [4 - a for a in (3, -1, 2)]
    tS = [centred_trace(3, hopS, zzS, gdS, guS, m) for m in (5, 7, 9)]
    check("(S) t01 = t12 = 11+3i, t20 = 5, ZZ 21 on (0, 2): b = 0, Im = 330; at S = 4, arrows (3, -1, 2) the fifth and "
          "seventh traces are zero and the ninth is -53828247306240",
          bS == [0, 0, 0] and loop_im(hopS) == 330 and tS == [0, 0, -53828247306240], f"{bS}, {tS}")
    # the whole ninth trace of that triangle on equal heights, against its factored form at random integer points
    def ninth_S(S, d):
        q = (2436 * S * S + 4851 * d[0] ** 2 + 5846 * d[0] * d[1] + 2890 * d[0] * d[2] - 260 * d[1] ** 2
             + 5846 * d[1] * d[2] + 4851 * d[2] ** 2 + 2122512)
        return -6082560 * S * (d[0] - d[2]) * q
    ok, seen = True, False
    for _ in range(3):
        S = rnd.randint(2, 9)
        d = [rnd.randint(-S, S) for _ in range(3)]
        meas = centred_trace(3, hopS, zzS, [S + x for x in d], [S - x for x in d], 9)
        ok &= meas == ninth_S(S, d)
        seen |= meas != 0
    check("(S) on equal heights that triangle's ninth trace is -6082560*S*(d0 - d2)*Q(S, d), Q the indefinite quadratic "
          "of the proof's section 6, at three random points", ok and seen and tS[2] == ninth_S(4, [3, -1, 2]))

    # (E) equal heights on equal triangles, and two equal rate points
    eqs = [("unit, Delta = 0", unit, {}, 1, 0), ("unit, Delta = 1", unit, {(0, 1): 1, (1, 2): 1, (0, 2): 1}, 1, 1),
           ("unit, Delta = 3", unit, {(0, 1): 3, (1, 2): 3, (0, 2): 3}, 1, 3),
           ("t = 2+i, Delta = 2", tris[1][1], tris[1][2], 5, 2)]
    rows_e = []
    ok = True
    for name, hop, zz, r2, delta in eqs:
        S = rnd.randint(3, 8)
        arrows = [rnd.randint(-S + 1, S - 1) for _ in range(3)]
        while len(set(arrows)) < 3:
            arrows = [rnd.randint(-S + 1, S - 1) for _ in range(3)]
        gd = [S + a for a in arrows]
        gu = [S - a for a in arrows]
        fifth = centred_trace(3, hop, zz, gd, gu, 5)
        seventh = centred_trace(3, hop, zz, gd, gu, 7)
        ninth = centred_trace(3, hop, zz, gd, gu, 9)
        rows_e.append((hop, r2, delta, S, arrows, ninth))
        ok &= fifth == 0 and seventh == 0 and ninth == ninth_equal_heights(hop, r2, delta, S, arrows) and ninth != 0
    check("(E) equal triangles on equal heights: the fifth and seventh traces are zero and the ninth is "
          "36864*Im*(r^2 + 7*Delta^2)*S*V(d), not zero", ok)
    # the whole ninth trace on equal heights of the unit triangle, every degree, fitted exactly in (S, a0, a1, a2)
    monos9 = {d: list(itertools.combinations_with_replacement(range(4), d)) for d in (2, 4, 6, 8)}
    rows9 = {d: [] for d in monos9}
    rhs9 = {d: [] for d in monos9}
    for _ in range(100):
        S = rnd.randint(3, 12)
        arrows = [rnd.randint(-S + 1, S - 1) for _ in range(3)]
        parts = rate_parts(3, unit, {}, [S + a for a in arrows], [S - a for a in arrows], 9)
        x = [S] + arrows
        for d in monos9:
            rows9[d].append([np.prod([x[i] for i in mono], dtype=object) for mono in monos9[d]])
            rhs9[d].append(parts[d])
    fit9 = {d: dict(zip(monos9[d], solve_exact(rows9[d], rhs9[d]))) for d in (2, 4, 6)}
    want4 = {mono: Fraction(0) for mono in monos9[4]}
    # 36864*S*V(d) = -36864*S*(d0-d1)(d0-d2)(d1-d2) = -36864*S*(d0^2 d1 - d0^2 d2 - d0 d1^2 + d0 d2^2 + d1^2 d2 - d1 d2^2)
    for mono, sign in (((0, 1, 1, 2), 1), ((0, 1, 1, 3), -1), ((0, 1, 2, 2), -1), ((0, 1, 3, 3), 1), ((0, 2, 2, 3), 1), ((0, 2, 3, 3), -1)):
        want4[mono] = Fraction(-36864 * sign)
    check("(E) the ninth trace on equal heights of the unit triangle, fitted in degrees two, four and six: nothing in degree two or "
          "six, none in degree eight at any of the points, and degree four is exactly 36864*S*V(d)",
          all(v == 0 for v in fit9[2].values()) and all(v == 0 for v in fit9[6].values()) and fit9[4] == want4
          and all(v == 0 for v in rhs9[8]))
    ok = True
    for name, hop, zz, r2, delta in eqs:
        gd = [rnd.randint(1, 6) for _ in range(2)]
        gu = [rnd.randint(0, 6) for _ in range(2)]
        gd = [gd[0], gd[1], gd[0]]
        gu = [gu[0], gu[1], gu[0]]
        ok &= centred_trace(3, hop, zz, gd, gu, 7) == 0 and centred_trace(3, hop, zz, gd, gu, 9) == 0
    check("(E) control: equal triangles with two equal rate points (the site-permutation carrier) have seventh and ninth "
          "traces zero", ok)

    # (Z) with Z fields: the part of fourth degree keeps no field; odd traces carry an odd number of arrows; the
    # seventh's cubic part in the arrows on the triangle without ZZ is -114688*Re(loop)*(h0 + h1 + h2)*d0*d1*d2
    zrnd = random.Random(seed + 1)
    rows_z = []
    deg4_same, odd_arrows, fifth_linear, field_word, deg2_moves = True, True, True, True, False
    check("(Z) F137's three maps stay identities of generators with Z fields: (conj Hb, F; -s, d), (conj Hb, -F; s, -d), "
          "(-conj Hb, -F; s, d), on the unequal triangle with ZZ and fields (2, -1, 3)",
          maps_with_fields(3, tris[0][1], tris[0][2], [2, -1, 3], [5, 3, 4], [1, -3, 2]))
    graphs4 = [(3, unit, {})] + [(3, hp, zz) for _, hp, zz in tris] + \
        [(4, {(0, 1): 1 + 0j, (1, 2): 2 + 1j, (2, 0): 1j, (2, 3): 1 + 0j}, {(0, 1): 1, (2, 3): 2})]
    for n, hp, zz in graphs4:
        h = [zrnd.randint(-3, 3) or 1 for _ in range(n)]
        gd = [zrnd.randint(1, 5) for _ in range(n)]
        gu = [zrnd.randint(0, 4) for _ in range(n)]
        bare = all_rate_degrees(n, g.hamiltonian(n, hp, zz), gd, gu, 7)
        lit = all_rate_degrees(n, with_fields(n, hp, zz, h), gd, gu, 7)
        deg4_same &= bare[4] == lit[4] and bare[6] == lit[6] and lit != bare
        deg2_moves |= bare[2] != lit[2]
    check("(Z) with Z fields at random integers, on the four triangles and on the triangle with a pendant site (N = 4): "
          "the parts of degree four and six of the seventh trace are those without fields, the trace itself moves, and the "
          "part of degree two moves on some row", deg4_same and deg2_moves)
    free = [{(0, 1): 1 + 0j, (1, 2): 1 + 0j, (2, 0): 1 + 0j},
            {(0, 1): 2 + 1j, (1, 2): 1 - 1j, (2, 0): 3 + 0j},
            {(0, 1): 1 + 0j, (1, 2): 2 + 0j, (2, 0): 1 + 2j}]
    for hp in free:
        for D in ([1, 1, 1], [2, -1, 3], [1, 2, 0]):
            h = [zrnd.randint(-3, 3) for _ in range(3)]
            S = [zrnd.randint(1, 4) for _ in range(3)]
            H = with_fields(3, hp, {}, h)
            p7 = arrow_degrees(3, H, S, D, 7)
            p5 = arrow_degrees(3, H, S, D, 5)
            p9 = arrow_degrees(3, H, S, D, 9)
            odd_arrows &= all(p[k] == 0 for p in (p5, p7, p9) for k in range(0, len(p), 2))
            fifth_linear &= p5[3] == 0 and p5[5] == 0
            want = -C["field3"] * loop_re(hp) * sum(h) * D[0] * D[1] * D[2]
            field_word &= p7[3] == want and p7[5] == p7[7] == 0
            rows_z.append((hp, h, D, p7[3]))
    for _, hp, zz in tris:
        H = with_fields(3, hp, zz, [2, -1, 3])
        for m, p in ((5, arrow_degrees(3, H, [3, 2, 4], [1, -2, 1], 5)), (7, arrow_degrees(3, H, [3, 2, 4], [1, -2, 1], 7))):
            odd_arrows &= all(p[k] == 0 for k in range(0, m + 1, 2))
            if m == 5:
                fifth_linear &= p[3] == 0 and p[5] == 0 and p[1] != 0
    check("(Z) with Z fields the fifth, seventh and ninth traces have no part even in the arrows (three triangles "
          "without ZZ, three arrow patterns each; the fifth and seventh also on the three triangles with ZZ)", odd_arrows)
    check("(Z) with Z fields the fifth trace stays linear in the arrows", fifth_linear)
    check("(Z) without ZZ the part of the seventh trace cubic in the arrows is -114688*Re(t01*t12*t20)*(h0 + h1 + h2)"
          "*d0*d1*d2 and nothing of degree five or seven in them (nine rows, a pattern with an arrow zero among them)",
          field_word and any(r[3] != 0 for r in rows_z))
    # the constant by the walks: three rounds C -> I (hop out) -> Z (arrow) -> C (hop in), the field at site a while
    # it holds C; every walk weighs -2^3 * 2 * 2^3 = -128 per h*d0*d1*d2, two starting letters, two directions
    def inside(seq, x, lo, hi):
        i, j, k = seq.index(lo), seq.index(hi), seq.index(x)
        return 0 < (k - i) % 7 < (j - i) % 7
    orders = sum(1 for q in itertools.permutations(["H1", "H2", "H3", "Aa", "Ab", "Ac", "F"])
                 if inside(q, "Aa", "H1", "H3") and inside(q, "Ab", "H2", "H1") and inside(q, "Ac", "H3", "H2")
                 and inside(q, "F", "H3", "H1"))
    check("(Z) the constant by the walks: 224 = 7*32 orders of the seven steps, times two letters, two directions "
          "and -128, is -114688", orders == 224 and orders * 2 * 2 * -128 == -C["field3"], f"{orders}")
    hp, zz = {(0, 1): 1 + 0j, (1, 2): 1 + 0j, (2, 0): 1 + 0j}, {(0, 1): 1}
    zz_sites = [arrow_degrees(3, with_fields(3, hp, zz, h), [1, 1, 1], [1, 1, 1], 7)[3]
                for h in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
    check("(Z) control: with ZZ 1 on (0, 1), t = 1 on every bond, arrows (1, 1, 1) the cubic part is 28672 with the "
          "field h = 1 on site 0 or 1 and -28672 on site 2, not that form (ZZ letters lower the count too)",
          zz_sites == [28672, 28672, -28672] and zz_sites[0] != -C["field3"] * loop_re(hp), f"{zz_sites}")
    # at flux pi/2 and Delta = 0 the conjugation and the turns about Z give spec L(H + F) = spec L(H - F) at any rates
    hq = {(0, 1): 1 + 0j, (1, 2): 2 + 0j, (2, 0): 1j}
    gd, gu = [3, 1, 4], [0, 2, 1]
    same = all(field_trace(3, with_fields(3, hq, {}, [3, -2, 5]), gd, gu, m) ==
               field_trace(3, with_fields(3, hq, {}, [-3, 2, -5]), gd, gu, m) for m in (5, 7))
    moved = field_trace(3, with_fields(3, hq, {(0, 1): 1}, [3, -2, 5]), gd, gu, 7) != \
        field_trace(3, with_fields(3, hq, {(0, 1): 1}, [-3, 2, -5]), gd, gu, 7)
    check("(Z) at flux pi/2 and Delta = 0 the fifth and seventh traces at F and at -F are equal at three unequal ratios "
          "(the factor Re(loop) of Theorem 4 (c) is not alone in vanishing there); with ZZ 1 on (0, 1) they differ",
          same and moved)

    # the frame: a uniform field commutes with L and is 2i*kappa*d on the coherence order d = p - q; a profile has
    # trace 2i*d*dim*mean(h) on order d and ZZ trace zero, so the frame mean(h) = 0 is the one with every centroid real
    nq = [bin(i).count("1") for i in range(8)]
    dv = np.array([nq[i] - nq[j] for i in range(8) for j in range(8)])
    orders = {dd: np.where(dv == dd)[0] for dd in range(-3, 4)}

    def gen(hp, zz, h, gd, gu):
        return g.generator(3, with_fields(3, hp, zz, h), [u + v for u, v in zip(gd, gu)], [u - v for u, v in zip(gd, gu)])

    hq = {(0, 1): 2 + 1j, (1, 2): 1 - 1j, (2, 0): 3 + 0j}
    base = gen(hq, {(0, 1): 2, (1, 2): -1}, [0, 0, 0], [3, 1, 4], [1, 2, 0])
    uni = gen(hq, {(0, 1): 2, (1, 2): -1}, [1, 1, 1], [3, 1, 4], [1, 2, 0]) - base      # 2 * (field superoperator)
    prof = gen(hq, {(0, 1): 2, (1, 2): -1}, [3, -1, 7], [3, 1, 4], [1, 2, 0]) - base
    zzop = gen(hq, {(0, 1): 2, (1, 2): -1}, [0, 0, 0], [3, 1, 4], [1, 2, 0]) - gen(hq, {}, [0, 0, 0], [3, 1, 4], [1, 2, 0])
    traces_ok = all(np.array_equal(uni[np.ix_(ix, ix)], 2 * 2j * dd * np.eye(len(ix))) for dd, ix in orders.items())
    traces_ok &= all(np.trace(prof[np.ix_(ix, ix)]) == 2 * 2j * dd * len(ix) * Fraction(3 - 1 + 7, 3) for dd, ix in orders.items())
    traces_ok &= all(np.trace(zzop[np.ix_(ix, ix)]) == 0 for ix in orders.values()) and zzop.any()
    pq10 = [i * 8 + j for i in range(8) for j in range(8) if nq[i] == 1 and nq[j] == 0]
    traces_ok &= np.trace(zzop[np.ix_(pq10, pq10)]) != 0      # not on each joint-popcount block (p, q), here (1, 0)
    check("(Z) the frame: a uniform Z field is 2i*kappa*d on every coherence order d = p - q, a profile of fields has "
          "trace 2i*d*dim*mean(h) there, and ZZ trace zero there though not on the block (p, q) = (1, 0)", traces_ok)

    def order_cubic(hp, h, S, D, m, part):
        """The part cubic in the arrows of Tr(L_d^m) (part 1: Im, 0: Re) for d = -3..3, as Fractions."""
        xs = list(range(-(m // 2) - 1, m - m // 2))
        rows = {dd: [] for dd in orders}
        for x in xs:
            M = gen(hp, {}, h, [s_ + x * d_ for s_, d_ in zip(S, D)], [s_ - x * d_ for s_, d_ in zip(S, D)])
            off = M.copy()
            for ix in orders.values():
                off[np.ix_(ix, ix)] = 0
            assert not off.any()
            for dd, ix in orders.items():
                rows[dd].append(Fraction(gaussian_trace_power(M[np.ix_(ix, ix)], m)[part], 2 ** m))
        return {dd: T.solve([[Fraction(x) ** k for k in range(m + 1)] for x in xs], rows[dd])[3] for dd in rows}

    frame_ok, frame_seen = True, []
    for hp in free[1:]:
        re = loop_re(hp)
        for h, S, D in (([0, 0, 0], [9, 10, 11], [1, -2, 1]), ([3, -5, 2], [9, 10, 11], [1, -2, 1]),
                        ([1, 2, 4], [9, 10, 11], [2, -1, 3]), ([1, 1, 1], [4, 2, 7], [1, -2, 1]),
                        ([3, -5, 2], [9, 10, 11], [1, 2, 0])):
            im6 = order_cubic(hp, h, S, D, 6, 1)
            r = re * D[0] * D[1] * D[2]
            frame_seen.append((im6, r))
            frame_ok &= all(im6[dd] == (C["frame1"] if abs(dd) == 1 else C["frame2"] if abs(dd) == 2 else 0) * r * (1 if dd > 0 else -1)
                            for dd in im6)
        whole = [gaussian_trace_power(gen(hp, {}, [k, k, k], [9, 10, 11], [8, 12, 10])[np.ix_(orders[1], orders[1])], 6)[1]
                 for k in (0, 1)]
        frame_ok &= whole[0] != whole[1]
        im6 = order_cubic(hp, [0, 0, 0], [9, 10, 11], [1, -2, 1], 6, 1)
        for kap in (1, 2):
            measured = arrow_degrees(3, with_fields(3, hp, {}, [kap, kap, kap]), [9, 10, 11], [1, -2, 1], 7)[3]
            frame_ok &= measured == -28 * kap * (im6[1] + 2 * im6[2] + 3 * im6[3]) and measured != 0
        frame_ok &= arrow_degrees(3, with_fields(3, hp, {}, [3, -5, 2]), [9, 10, 11], [1, -2, 1], 7)[3] == 0
    check("(Z) the frame: on two complex triangles without ZZ the part cubic in the arrows of Im Tr(L_d^6) is "
          "Re(loop)*d0*d1*d2 times 10752, 768, 0 at d = 1, 2, 3 (opposite at -d) at fields of mean zero, one and none, "
          "along three arrow directions (one with an arrow zero) and two sets of heights, while the whole Im Tr(L_1^6) "
          "moves with a uniform field; -28*kappa times its weighted sum is the measured seventh trace's cubic part at "
          "kappa = 1, 2; at fields of mean zero that part is zero", frame_ok and len(frame_seen) == 10)
    hp = free[1]
    seven = order_cubic(hp, [1, 0, 0], [9, 10, 11], [1, -2, 1], 7, 0)
    total = -C["field3"] * loop_re(hp) * (1 * -2 * 1)
    check("(Z) the frame: with a field on site 0 the seventh trace's part cubic in the arrows lies 7/8 on d = +-1, "
          "1/8 on d = +-2 and none on d = 0 or +-3, the split 28 : 4 of the walk orders",
          seven[1] + seven[-1] == Fraction(7, 8) * total and seven[2] + seven[-2] == Fraction(1, 8) * total
          and seven[0] == seven[3] == seven[-3] == 0 and total != 0, f"{ {k: str(v) for k, v in seven.items()} }")

    # (Z5) Theorem 5: ZZ and fields, the class-walk sum against the generator, and its closed forms
    zr = random.Random(seed + 2)

    def gi():
        return complex(zr.randint(-2, 2), zr.randint(-2, 2))
    walks_ok, rows_t5, rows_v = True, [], []
    settings = [(2, {(0, 1): 1 + 0j}, {(0, 1): 1}, [1, 0], [1, 2])]
    for _ in range(3):
        settings.append((3, {(0, 1): gi() or 1, (1, 2): gi() or 1, (2, 0): gi() or 1}, {(0, 1): zr.randint(-2, 2) or 1,
                         (1, 2): zr.randint(-2, 2) or 1, (0, 2): zr.randint(-2, 2) or 1}, [zr.randint(-3, 3) for _ in range(3)],
                         [zr.randint(-2, 2) or 1 for _ in range(3)]))
    for E in ([(0, 1), (1, 2), (2, 0), (2, 3)], [(0, 1), (1, 2), (2, 3), (3, 0)], [(0, 1), (0, 2), (0, 3)],
              [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]):
        settings.append((4, {e: gi() or 1 for e in E}, {e: zr.randint(-2, 2) or 1 for e in E}, [zr.randint(-3, 3) for _ in range(4)],
                         [zr.randint(-2, 2) or 1 for _ in range(4)]))
    for n, hp, zz, h, D in settings:
        w = class_walk_sum(n, hp, zz, h, D)
        gen7 = arrow_degrees(n, with_fields(n, hp, zz, h), [3, 5, 4, 6][:n], D, 7)[3]
        walks_ok &= w == gen7
        rows_v.append(("generator", Bonds(n, hp, zz), h, D, gen7))
        if n == 3:
            rows_t5.append((hp, zz, h, D, gen7))
    check("(Z5) Theorem 5: the class-walk sum (no generator) equals the generator's part of the seventh trace cubic in "
          "the arrows, at unequal heights, on a bond, three random triangles with a hop and a nonzero ZZ on every bond and "
          "fields on the sites, and at N = 4 on a triangle with a pendant site, a ring, a star and the complete graph",
          walks_ok and any(r[4] != 0 for r in rows_t5))
    tri_ok = all(triangle_form(hp, zz, h, D) == v for hp, zz, h, D, v in rows_t5)
    for _ in range(100):
        hp = {(0, 1): gi(), (1, 2): gi(), (2, 0): gi()}
        zz = {(0, 1): zr.randint(-3, 3), (1, 2): zr.randint(-3, 3), (0, 2): zr.randint(-3, 3)}
        h, D = [zr.randint(-3, 3) for _ in range(3)], [zr.randint(-3, 3) for _ in range(3)]
        w = class_walk_sum(3, hp, zz, h, D)
        rows_t5.append((hp, zz, h, D, w))
        tri_ok &= triangle_form(hp, zz, h, D) == w
    check("(Z5) Theorem 5 (iv): the triangle's closed form (the loop term, four times the bond terms and the cross terms "
          "in 21504) is the generator's value on the three triangles and the walks' on a hundred random ones", tri_ok)
    bond_ok = True
    for _ in range(4):
        t, D = gi(), zr.randint(-3, 3) or 1
        h2, d2 = [zr.randint(-3, 3) for _ in range(2)], [zr.randint(-2, 2) or 1 for _ in range(2)]
        t2v = int(round((t * t.conjugate()).real))
        bond_ok &= class_walk_sum(2, {(0, 1): t}, {(0, 1): D}, h2, d2) == bond_form(t2v, D, h2[0], h2[1], d2[0], d2[1])
        bond_ok &= class_walk_sum(3, {(0, 1): t}, {(0, 1): D}, h2 + [zr.randint(-3, 3)], d2 + [1]) == \
            4 * bond_form(t2v, D, h2[0], h2[1], d2[0], d2[1])
    t_b, D_b, h_b, d_b = 2 - 1j, 2, [3, -1], [1, 2]
    bond_ok &= arrow_degrees(2, with_fields(2, {(0, 1): t_b}, {(0, 1): D_b}, h_b), [4, 7], d_b, 7)[3] == \
        bond_form(5, D_b, h_b[0], h_b[1], d_b[0], d_b[1]) != 0
    rows_q3 = []
    for hop in ({}, {(0, 1): 2 - 1j}):
        third = arrow_degrees(2, with_fields(2, hop, {(0, 1): 2}, [3, -1]), [3, 4], [1, 2], 3)[1]
        bond_ok &= third == -C["third"] * 2 * (3 * 2 + -1 * 1)
        rows_q3.append((Bonds(2, hop, {(0, 1): 2}), [3, -1], [1, 2], third))
    gen_bond = arrow_degrees(2, with_fields(2, {}, {(0, 1): 2}, [1, -1]), [3, 5], [1, 2], 7)[3]
    check("(Z5) Theorem 5 (ii): one bond is 3584*Delta*[Delta^2*(h_a*d_b^3 + h_b*d_a^3) + |t|^2*d_a*d_b*(h_a*(d_a + "
          "2*d_b) + h_b*(d_b + 2*d_a))], against the walks and four times that with one site beside it, and against the "
          "generator at a complex hop and unequal heights; the third trace's -96*Delta*(h_a*d_b + h_b*d_a) from the "
          "generator at Delta = 2, with and without a hop; in the frame of mean field zero, Ising alone at Delta = 2, "
          "h = (1, -1), arrows (1, 2): 3584*Delta^3*(8 - 1) from the generator", bond_ok and gen_bond == 3584 * 8 * 7,
          f"{gen_bond}")
    star = {(0, 1): 1, (0, 2): 2, (0, 3): 3}
    star_ok = True
    for D in ([0, 1, 1, 0], [0, 2, -1, 1], [1, 1, 1, 1]):
        want = 0
        for nk in itertools.product(range(4), repeat=3):
            if sum(nk) != 3:
                continue
            inter = math.factorial(7) // math.prod(math.factorial(2 * k) for k in nk)
            term = inter * 2 ** sum(1 for k in nk if k) * 256 * 4 ** sum(1 for k in nk if not k)
            for k, (leaf, dz) in zip(nk, ((1, 1), (2, 2), (3, 3))):
                term *= (dz * D[leaf]) ** k
            want += term
        star_ok &= arrow_degrees(4, with_fields(4, {}, star, [1, 0, 0, 0]), [3] * 4, D, 7)[3] == want and want != 0
    check("(Z5) Theorem 5 (iii): a star of ZZ bonds 1, 2, 3 from site 0 with the field there, no hops: the generator's "
          "cubic part is the interleaving count 7!/prod (2 n_k)! * 2^(partners reached) * 256 * 4^(sites untouched), "
          "the (1, 1, 1) term included", star_ok)

    # (Z5) Theorem 5 (v): any graph, by the bonds the walks touch; its random rows drawn from a seed of their own
    vr = random.Random(seed + 3)

    def vgi():
        return complex(vr.randint(-2, 2), vr.randint(-2, 2))
    gen_ok = all(any_graph_form(gr, h, D) == v for _, gr, h, D, v in rows_v)
    rows_v += [("walks", Bonds(3, hp, zz), h, D, w) for hp, zz, h, D, w in rows_t5[3:]]
    gen_ok &= all(any_graph_form(gr, h, D) == v for _, gr, h, D, v in rows_v)
    named = [("three ZZ bonds end to end", 4, {}, {(0, 1): 2, (1, 2): -1, (2, 3): 3}, [2, -1, 1, 3], [1, 2, -1, 2]),
             ("three ZZ bonds at a site", 4, {}, {(0, 1): 2, (0, 2): -1, (0, 3): 3}, [2, -1, 1, 3], [1, 2, -1, 2]),
             ("two bonds with no site in common", 4, {(2, 3): 1 + 2j}, {(0, 1): 2, (2, 3): -1}, [2, -1, 1, 3], [1, 2, -1, 2]),
             ("a ring of four", 4, {(0, 1): 1 - 1j, (1, 2): 2, (2, 3): 1j, (3, 0): -1 + 1j},
              {(0, 1): 1, (1, 2): -2, (2, 3): 1, (3, 0): 2}, [1, -2, 3, 1], [2, 1, -1, 1]),
             ("a bond with no site in common with two ZZ bonds at a site", 5, {(0, 1): 1 + 1j}, {(0, 1): 2, (2, 3): -1, (2, 4): 3},
              [2, -1, 1, 0, 3], [1, 2, -1, 2, 1])]
    named_seen = []
    for name, n, hp, zz, h, D in named:
        gen7 = arrow_degrees(n, with_fields(n, hp, zz, h), [3, 5, 4, 6, 2][:n], D, 7)[3]
        gr = Bonds(n, hp, zz)
        gen_ok &= gen7 == any_graph_form(gr, h, D) == class_walk_sum(n, hp, zz, h, D) != 0
        rows_v.append(("generator", gr, h, D, gen7))
        named_seen.append(f"{name} {gen7}")
    check("(Z5) Theorem 5 (v): the form on any graph (bonds, two bonds at a site, triangles, three ZZ bonds at a site, "
          "three ZZ bonds end to end, and 35 times a third-trace piece times a fourth-trace piece on clusters with no site "
          "in common) is the generator's value on the bond, the three triangles and the four graphs of four sites above, on "
          "three ZZ bonds end to end, three ZZ bonds at a site, two bonds with no site in common and a ring of four, and at "
          "N = 5 on a bond with no site in common with two ZZ bonds at a site, and the walks' value on the hundred triangles",
          gen_ok, "; ".join(named_seen))
    walk_ok, counts, hopped = True, [], 0
    for n, trials in ((4, 30), (5, 5)):
        for i in range(trials):
            E = [e for e in itertools.combinations(range(n), 2) if vr.random() < 0.55]
            hp = {e: vgi() for e in E} if i % 3 else {}
            hopped += any(v != 0 for v in hp.values())
            zz = {e: vr.randint(-2, 2) for e in E}
            h = [vr.randint(-3, 3) for _ in range(n)]
            D = [vr.randint(-2, 2) or 1 for _ in range(n)]
            w = class_walk_sum(n, hp, zz, h, D)
            walk_ok &= any_graph_form(Bonds(n, hp, zz), h, D) == w
            rows_v.append(("walks", Bonds(n, hp, zz), h, D, w))
            counts.append(w != 0)
    six = (6, {(0, 1): 1 + 1j, (2, 3): 2, (4, 5): 1 - 2j}, {(0, 1): 2, (2, 3): -1, (4, 5): 3}, [2, -1, 1, 0, 3, -2],
           [1, 2, -1, 2, 1, -1])
    w6 = class_walk_sum(*six)
    walk_ok &= any_graph_form(Bonds(*six[:3]), six[3], six[4]) == w6 != 0
    rows_v.append(("walks", Bonds(*six[:3]), six[3], six[4], w6))
    seen = {k: sum(1 for _, gr, h, D, _v in rows_v if any_graph_form(gr, h, D, parts=True)[k]) for k in
            ("bond", "two", "loop", "three", "ends", "disjoint")}
    check("(Z5) Theorem 5 (v): the form is the walks' value on 30 random graphs of four sites and 5 of five, twenty or "
          "more of them with a hop, and on three bonds with no site in common at N = 6; each of its six terms is not zero "
          "on some row", walk_ok and all(seen.values()) and hopped >= 20,
          f"{hopped} with a hop; {sum(counts)} of {len(counts)} random rows not zero; rows by term {seen}")
    rows_q4 = []
    for n, hp, zz, h, S, D in ((2, {(0, 1): 1 + 2j}, {}, [2, -1], [2, 3], [1, -2]), (2, {(0, 1): 3}, {}, [0, 0], [1, 4], [2, 1]),
                               (2, {}, {(0, 1): 2}, [1, 3], [3, 1], [1, 2]), (2, {}, {(0, 1): -3}, [0, 0], [2, 2], [2, -1]),
                               (2, {(0, 1): 2 - 1j}, {(0, 1): 3}, [-2, 1], [3, 2], [1, 3]),
                               (2, {(0, 1): 2 - 1j}, {(0, 1): 3}, [0, 0], [3, 2], [1, 3]),
                               (3, {}, {(0, 1): 2, (0, 2): -3}, [0, 0, 0], [3, 4, 5], [1, 2, -1]),
                               (3, {}, {(1, 0): 1, (1, 2): 2}, [2, -1, 3], [3, 4, 5], [2, -1, 3]),
                               (4, {(0, 1): 1j, (1, 2): 2, (2, 3): 1 - 1j, (0, 2): 1}, {(0, 1): 1, (1, 2): -2, (0, 2): 2, (1, 3): 1},
                                [1, -2, 3, 1], [3, 4, 5, 2], [1, 2, -1, 2]),
                               (4, {e: c4 for e, c4 in zip(itertools.combinations(range(4), 2), (1, 1j, 2, 1 - 1j, -1, 2 + 1j))},
                                {e: z4 for e, z4 in zip(itertools.combinations(range(4), 2), (2, -1, 1, 3, -2, 1))},
                                [2, 1, -3, 1], [3, 4, 5, 2], [2, -1, 1, 1])):
        q4 = arrow_degrees(n, with_fields(n, hp, zz, h), S, D, 4)[2]
        rows_q4.append((Bonds(n, hp, zz), D, q4))
    fourth_ok = all(fourth_form(gr, D) == q4 != 0 for gr, D, q4 in rows_q4)
    for hop, zz, h, D in (({}, {(0, 1): 3}, [1, 2], [2, -1]), ({(0, 1): 1j}, {(0, 1): -2}, [-1, 3], [1, 1]),
                          ({(0, 1): 1 + 1j}, {(0, 1): 1}, [2, 3], [-1, 2])):
        third = arrow_degrees(2, with_fields(2, hop, zz, h), [2, 3], D, 3)[1]
        rows_q3.append((Bonds(2, hop, zz), h, D, third))
    third_ok = all(third_piece(gr, h, D, 0, 1) == v != 0 for gr, h, D, v in rows_q3)
    check("(Z5) Theorem 5 (v), its pieces from the generator: the fourth trace's part quadratic in the arrows is "
          "-128*|t|^2*d_a*d_b - 64*Delta^2*(d_a^2 + d_b^2) on a bond (hop alone, ZZ alone, both) and -768*Delta_lu*"
          "Delta_lv*d_u*d_v more on two ZZ bonds at l, each at fields zero and not zero, and on two graphs of four sites "
          "with fields it is the sum over bonds and two ZZ bonds at a site; the third trace's part linear in the arrows on a "
          "bond is -96*Delta*(h_a*d_b + h_b*d_a) at four points, one of them with and without a hop", fourth_ok and third_ok,
          f"fourth {[q for _, _, q in rows_q4]}")

    # (Z5) Theorem 5 (vi): without hops, the Kronecker sum; its random rows drawn from a seed of their own
    kr = random.Random(seed + 4)

    def hop_free_graph(n, p):
        return {e: kr.choice([-3, -2, -1, 1, 2, 3]) for e in itertools.combinations(range(n), 2) if kr.random() < p}
    cells_ok, cells_read = True, 0
    for n in (2, 3, 4):
        for _ in range(2):
            zz = hop_free_graph(n, 0.9)
            h, S, D = ([kr.randint(-3, 3) for _ in range(n)] for _ in range(3))
            ok_, read_ = hop_free_cells(n, zz, h, S, D)
            cells_ok &= ok_
            cells_read += read_
    traces_ok, traces_read = True, 0
    for n, count in ((2, 4), (3, 4), (4, 3)):
        for _ in range(count):
            zz = hop_free_graph(n, 0.8)
            h, S, D = ([kr.randint(-3, 3) for _ in range(n)] for _ in range(3))
            H = with_fields(n, {}, zz, h)
            kt = hop_free_traces(n, zz, h, S, D, 9)
            for m in range(1, 10):
                traces_ok &= kt[m][1] == 0 and Fraction(kt[m][0]) == field_trace(n, H, [x + y for x, y in zip(S, D)],
                                                                                [x - y for x, y in zip(S, D)], m)
                traces_read += 1
    zz5 = hop_free_graph(5, 0.7)
    h5, S5, D5 = ([kr.randint(-2, 2) for _ in range(5)] for _ in range(3))
    t5 = field_trace(5, with_fields(5, {}, zz5, h5), [x + y for x, y in zip(S5, D5)], [x - y for x, y in zip(S5, D5)], 7)
    traces_ok &= hop_free_traces(5, zz5, h5, S5, D5, 7)[7] == (int(t5), 0) and t5.denominator == 1
    zc, hc, Sc, Dc = {(0, 1): 2, (1, 2): -1, (0, 2): 3}, [1, -2, 2], [1, 2, -1], [2, -1, 3]
    tc = field_trace(3, with_fields(3, {}, zc, hc), [x + y for x, y in zip(Sc, Dc)], [x - y for x, y in zip(Sc, Dc)], 7)
    missed = {mt: hop_free_traces(3, zc, hc, Sc, Dc, 7, mt)[7] != (int(tc), 0) for mt in ("csign", "arrow", "chalf", "cflip")}
    relabelled = hop_free_traces(3, zc, [-x for x in hc], Sc, Dc, 7, "cflip")[7] == (int(tc), 0)
    transposed = hop_free_traces(3, zc, hc, Sc, Dc, 9, "transpose") == hop_free_traces(3, zc, hc, Sc, Dc, 9) and \
        not hop_free_cells(3, zc, hc, Sc, Dc, "transpose")[0]
    check("(Z5) Theorem 5 (vi): without hops, on the span of the products with given coherence sites and signs, 2L + c is "
          "2*(-2i*sum h_a*xi_a + sum_b Lambda_b) entry by entry and keeps the span, at N = 2, 3, 4, and on a triangle Lambda_b "
          "transposed, which meets every trace m = 1..9, misses; Tr((L + c/2)^m) by this Kronecker sum is the generator's for m = 1..9 at "
          "N = 2, 3, 4 and m = 7 at N = 5; on a triangle at m = 7 chi_b's sign in one entry, d for 2d, chi_b without its 2 and "
          "chi_b's sign everywhere (Delta -> -Delta) each miss, and chi_b's sign everywhere with the fields reversed meets "
          "(the relabelling xi -> -xi)",
          cells_ok and traces_ok and all(missed.values()) and relabelled and transposed,
          f"{cells_read} spans, {traces_read + 1} traces")
    even_ok, even_rows = True, 0
    for n in (2, 3, 4):
        zz = hop_free_graph(n, 0.8)
        h, S, D = ([kr.randint(-3, 3) for _ in range(n)] for _ in range(3))
        S = [x or 1 for x in S]
        H = with_fields(n, {}, zz, h)

        def gen_traces(heights):
            return [field_trace(n, H, [x + y for x, y in zip(heights, D)], [x - y for x, y in zip(heights, D)], m)
                    for m in range(1, 10)]
        base_t = gen_traces(S)
        for l in range(n):
            even_ok &= gen_traces([-x if q == l else x for q, x in enumerate(S)]) == base_t
            even_rows += 1
    hop3 = {(0, 1): 1 + 2j, (1, 2): 2 - 1j, (0, 2): 1 + 1j}
    H5 = with_fields(3, hop3, {(0, 1): 2}, [1, 0, -1])
    S5, D5h = [2, 3, 1], [1, -1, 2]
    S5f = [-2, 3, 1]
    hop_moves = field_trace(3, H5, [x + y for x, y in zip(S5, D5h)], [x - y for x, y in zip(S5, D5h)], 5) != \
        field_trace(3, H5, [x + y for x, y in zip(S5f, D5h)], [x - y for x, y in zip(S5f, D5h)], 5)
    check("(Z5) Theorem 5 (vi): without hops the generator's traces m = 1..9 are unchanged when one site's height changes "
          "sign, at one rate point on one graph at each of N = 2, 3, 4 (Theorem A's part s_l*d_j zero there); on a triangle "
          "with hops the fifth trace changes",
          even_ok and hop_moves, f"{even_rows} heights turned")
    top_ok, nonzero_tops = True, {}
    for n in (3, 4):
        for _ in range(2):
            zz = hop_free_graph(n, 0.7)
            h, S, D = ([kr.randint(-3, 3) for _ in range(n)] for _ in range(3))
            for m in range(3, 12):
                parts = hop_free_arrow_parts(n, zz, h, S, D, m)
                r = m // 2
                top_ok &= all(x == 0 for x in parts[r + 1:]) and parts[r] == hop_free_top(n, zz, h, D, m)
                top_ok &= parts[r] == 0 if m % 4 in (1, 2) else True
                nonzero_tops[m] = nonzero_tops.get(m, 0) + (parts[r] != 0)
    top_ok &= all(nonzero_tops[m] for m in nonzero_tops if m % 4 in (0, 3))
    check("(Z5) Theorem 5 (vi): for m = 3..11, without hops, the Kronecker trace has no part above degree floor(m/2) in the "
          "arrows, its part of that degree is T(m, k), and it is zero at m = 1, 2 mod 4", top_ok, f"tops not zero, by m: {nonzero_tops}")
    form_ok, seen_vi = True, dict(bond=0, two=0, three=0, ends=0, disjoint=0)
    hop_free_rows = [(4, {(0, 1): 2, (0, 2): -1, (0, 3): 3}, [2, -1, 1, 3], [1, 2, -1, 2]),
                     (4, {(0, 1): 2, (1, 2): -1, (2, 3): 3}, [2, -1, 1, 3], [1, 2, -1, 2]),
                     (5, {(0, 1): 2, (2, 3): -1, (2, 4): 3}, [2, -1, 1, 0, 3], [1, 2, -1, 2, 1])]
    for n in (3, 4, 5, 6):
        for _ in range(6 if n < 6 else 3):
            hop_free_rows.append((n, hop_free_graph(n, 0.6), [kr.randint(-3, 3) for _ in range(n)], [kr.randint(-3, 3) for _ in range(n)]))
    for n, zz, h, D in hop_free_rows:
        gr = Bonds(n, {}, zz)
        T7, T4, T3 = hop_free_top(n, zz, h, D, 7), hop_free_top(n, zz, h, D, 4), hop_free_top(n, zz, h, D, 3)
        form_ok &= T7 == any_graph_form(gr, h, D) and T4 == fourth_form(gr, D) and \
            T3 == sum(4 ** (n - 2) * third_piece(gr, h, D, a, b) for a, b in gr.bonds)
        for k, v in any_graph_form(gr, h, D, parts=True).items():
            if k in seen_vi:
                seen_vi[k] += v != 0
        rows_v.append(("Kronecker", gr, h, D, T7))
        rows_q4.append((gr, D, T4))
    nofact = hop_free_top(4, {(0, 1): 2, (1, 2): -1, (2, 3): 3, (0, 2): 1}, [1, -1, 2, 0], [1, 2, -1, 3], 7, "nofact")
    form_ok &= nofact != any_graph_form(Bonds(4, {}, {(0, 1): 2, (1, 2): -1, (2, 3): 3, (0, 2): 1}), [1, -1, 2, 0], [1, 2, -1, 3])
    check("(Z5) Theorem 5 (vi): T(7, 3), T(4, 2) and T(3, 1) are (v)'s form, the fourth trace's form and the third trace's "
          "pieces without hops, on three ZZ bonds at a site, three end to end, a bond with no site in common with two ZZ bonds "
          "at a site, and twenty-one random graphs of three to six sites, each of (v)'s five terms without hops not zero on "
          "some row; without its 1/(2n)! T(7, 3) misses", form_ok and all(seen_vi.values()), f"rows by term {seen_vi}")
    # Delta: Theorem 4's third map, and the loop the only term of (v) even in Delta
    map_ok, map_rows = True, 0
    for n in (3, 4):
        for _ in range(3):
            hp = {e: complex(kr.randint(-2, 2), kr.randint(-2, 2)) for e in itertools.combinations(range(n), 2) if kr.random() < 0.5}
            zz = hop_free_graph(n, 0.6)
            h, S, D = ([kr.randint(-2, 2) for _ in range(n)] for _ in range(3))
            gd, gu = [x + y for x, y in zip(S, D)], [x - y for x, y in zip(S, D)]
            for m in (5, 7):
                map_ok &= field_trace(n, with_fields(n, hp, zz, h), gd, gu, m) == field_trace(
                    n, with_fields(n, {e: -t.conjugate() for e, t in hp.items()}, {e: -v for e, v in zz.items()}, [-x for x in h]), gd, gu, m)
                map_rows += 1
    hp3, zz3, h3, D3, S3 = {(0, 1): 1 + 2j, (1, 2): 2 - 1j, (0, 2): 1 + 1j}, {(0, 1): 2, (1, 2): -1, (0, 2): 3}, [1, -2, 2], [2, -1, 3], [1, 2, -1]
    gd3, gu3 = [x + y for x, y in zip(S3, D3)], [x - y for x, y in zip(S3, D3)]
    base = field_trace(3, with_fields(3, hp3, zz3, h3), gd3, gu3, 7)
    wrong = [field_trace(3, with_fields(3, hp, zz, hh), gd3, gu3, 7) != base for hp, zz, hh in (
        (hp3, {e: -v for e, v in zz3.items()}, h3), ({e: -t.conjugate() for e, t in hp3.items()}, zz3, [-x for x in h3]),
        ({e: t.conjugate() for e, t in hp3.items()}, {e: -v for e, v in zz3.items()}, [-x for x in h3]))]
    parity_ok, loops = True, 0
    pendant = (4, {(0, 1): 1 + 1j, (1, 2): 2 - 1j, (0, 2): 1j, (2, 3): 1}, {(0, 1): 2, (1, 2): -1, (0, 2): 1, (2, 3): 3},
               [1, -1, 2, 1], [2, 1, -1, 1], [3, 1, 2, 2])
    for n, hp_, zz_, h_, D_, S_ in ((3, hp3, zz3, h3, D3, S3), pendant):
        cubic = {sgn: arrow_degrees(n, with_fields(n, hp_, {e: sgn * v for e, v in zz_.items()}, h_), S_, D_, 7)[3] for sgn in (1, -1)}
        pf = any_graph_form(Bonds(n, hp_, zz_), h_, D_, parts=True)
        parity_ok &= pf["loop"] != 0 and (cubic[1] + cubic[-1]) / 2 == pf["loop"] and (cubic[1] - cubic[-1]) / 2 == sum(
            v for k, v in pf.items() if k != "loop")
    for _, gr, h, D, _v in rows_v:
        flipped = Bonds(gr.N, {e: t for e, t in gr.t.items() if e[0] < e[1]}, {e: -v for e, v in gr.D.items() if e[0] < e[1]})
        p1, p2 = any_graph_form(gr, h, D, parts=True), any_graph_form(flipped, h, D, parts=True)
        parity_ok &= all(p2[k] == (p1[k] if k == "loop" else -p1[k]) for k in p1)
        loops += p1["loop"] != 0
    check("(Z5) Theorem 5 and Theorem 4's third map: the traces at (t, Delta, h) and (-conj t, -Delta, -h) are equal at the "
          "fifth and seventh, and (t, -Delta, h), (-conj t, Delta, -h), (conj t, -Delta, -h) miss; (v)'s loop is even in "
          "Delta and its other terms odd, on every row of (v) (the form's own monomials), and on a triangle and on a triangle "
          "with a pendant site, with hops, ZZ and fields, the even part in Delta of the generator's cubic part is the loop", map_ok and all(wrong) and parity_ok and loops >= 10,
          f"{map_rows} traces, {loops} rows with a loop")

    circle_rows(seed)
    circle_edge_rows(seed)
    plus_two_rows()

    # (V) every constant moved by one is noticed
    unnoticed = []
    for key in C:
        moved = dict(C)
        moved[key] += 1
        hit = any(meas != r4_form(hop, gd, gu, moved) for hop, gd, gu, meas in rows_f) or \
            any(meas != triangle_sum_form(n, hop, gd, gu, moved) for n, hop, gd, gu, meas in rows_k) or \
            any(meas != (line_form(hop, zz, x, e, m, moved) if kind == "line" else vertical_form(hop, zz, x, e, moved))
                for kind, hop, zz, x, e, m, meas in rows_g) or \
            any(ninth != ninth_equal_heights(hop, r2, delta, S, arrows, moved) for hop, r2, delta, S, arrows, ninth in rows_e) or \
            any(c3 != -moved["field3"] * loop_re(hp) * sum(h) * D[0] * D[1] * D[2] for hp, h, D, c3 in rows_z) or \
            any(v[1] != moved["frame1"] * r or v[2] != moved["frame2"] * r for v, r in frame_seen) or \
            any(triangle_form(hp, zz, h, D, moved) != v for hp, zz, h, D, v in rows_t5) or \
            any(any_graph_form(gr, h, D, moved) != v for _, gr, h, D, v in rows_v) or \
            any(fourth_form(gr, D, moved) != q4 for gr, D, q4 in rows_q4) or \
            any(third_piece(gr, h, D, 0, 1, moved) != v for gr, h, D, v in rows_q3)
        if not hit:
            unnoticed.append(key)
    check(f"(V) each of the {len(C)} constants, moved by one, misses a row", not unnoticed,
          f"unnoticed: {unnoticed}" if unnoticed else "")

    print("ALL PASS" if not FAILS else f"{len(FAILS)} FAILED")
    return 0 if not FAILS else 1


if __name__ == "__main__":
    sys.exit(main())
