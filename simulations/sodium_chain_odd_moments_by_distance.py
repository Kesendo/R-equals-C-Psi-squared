"""The sodium chain's first odd moment at more nuclei, set by the distance between a J2 and a J1 nucleus.

Verifier for experiments/nmr/THE_SODIUM_CHAIN.md, the section "The odd moments: what a mirror sees first", the
paragraph "More nuclei". At J0 = 0, each nucleus with the J1 jumps alone, the J2 jumps alone or none, under
a*IzIz + b*(I+I- + I-I+) per bond, every odd p_k = Tr(L - mu)^k below p_(4d+3) vanishes, d the smallest length of
a path from a J2 nucleus to a J1 nucleus over the bonds with b != 0, and p_(4d+3) is never negative at positive
rates, positive where a single shortest path joins some pair at that distance.

Nucleus k is a qubit pair, levels |3/2>, |1/2>, |-1/2>, |-3/2> = |00>, |01>, |10>, |11>; jumps ZX, ZY at 3J1/2 and
XI, YI at 3J2/2; H = sum_k q_k ZZ_k + w_k Iz_k + sum over bonds of a Iz Iz + b (I+ I- + I- I+).

Two routes, both modulo primes p = 1 mod 12 (i and sqrt(3) exist, so the reduction of Z[i, sqrt3, 1/2] is a ring map);
  generator: L on the 16^n operators, built from the spin-3/2 matrices, p_k the trace of a power (n <= 3), read
             modulo one prime at one drawn point;
  words:     the sum over pairs of side words in the 4^n states, H the flip-flop part alone, the ket and bra words
             interleaved within each gap between the three jumps in C(a + b, a) ways. It presupposes the class of
             walks (one J2 jump on u, two J1 jumps on v, 2d flip-flops on each side), so it reads coefficients, not
             zeros; its integers are recovered by the Chinese remainder theorem over three primes and accepted only
             where a fourth agrees.

Default: the pair and three nuclei by both routes (under a minute). --four adds four nuclei by the word route alone:
the chain (d = 3) and the ring, whose two shortest paths make p_11 a quartic in s = b01*b12 and t = b03*b32,
symmetric under s <-> t (the exchange of nuclei 1 and 3), so three points fix it and a fourth checks it
(about forty minutes).
"""
import sys, time, random, itertools
from math import comb
import numpy as np
import scipy.sparse as sps

C = 7838208
C3 = 12209121239040


def find_primes(start, count):
    out, x = [], start
    while len(out) < count:
        x -= 1
        if x % 12 == 1 and all(x % d for d in range(2, int(x ** 0.5) + 1)):
            out.append(x)
    return out


class Field:
    """GF(p) with i and sqrt(3) as z^3 and z + z^-1 of a twelfth root of unity z."""
    def __init__(self, p):
        self.p = p
        g = 2
        while True:
            z = pow(g, (p - 1) // 12, p)
            if pow(z, 6, p) == p - 1 and pow(z, 4, p) != 1:
                break
            g += 1
        self.i, self.s3, self.h = pow(z, 3, p), (z + pow(z, 11, p)) % p, pow(2, -1, p)
        assert self.s3 * self.s3 % p == 3 and self.i * self.i % p == p - 1


def single(F):
    p, i, s3, h = F.p, F.i, F.s3, F.h
    I2, X, Y, Z = [[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, (-i) % p], [i, 0]], [[1, 0], [0, p - 1]]
    k = lambda A, B: np.kron(np.array(A, dtype=object), np.array(B, dtype=object)) % p
    P = {a + b: k(A, B) for a, A in zip('IXYZ', (I2, X, Y, Z)) for b, B in zip('IXYZ', (I2, X, Y, Z))}
    Iz = (P['ZI'] + h * P['IZ']) % p
    Ix = (s3 * h * P['IX'] + h * (P['XX'] + P['YY'])) % p
    Iy = (s3 * h * P['IY'] + h * (P['YX'] - P['XY'])) % p
    return P, Iz, (Ix + i * Iy) % p, (Ix - i * Iy) % p


def embed(op, k, n, p):
    out = np.array([[1]], dtype=object)
    for j in range(n):
        out = np.kron(out, op if j == k else np.eye(4, dtype=object)) % p
    return out


# ===== route 1: the generator =====

def generator(F, n, nuc, bonds):
    """nuc[k] = dict(J1, J2, q, w); bonds = (j, k, a, b). The centred L - mu as a sparse int64 matrix on vec(rho)."""
    p, h = F.p, F.h
    P, Iz, Ip, Im = single(F)
    d = 4 ** n
    H = np.zeros((d, d), dtype=object)
    for k, c in enumerate(nuc):
        H = (H + c['q'] * embed(P['ZZ'], k, n, p) + c['w'] * embed(Iz, k, n, p)) % p
    for (j, k, a, b) in bonds:
        H = (H + a * embed(Iz, j, n, p).dot(embed(Iz, k, n, p))
             + b * (embed(Ip, j, n, p).dot(embed(Im, k, n, p)) + embed(Im, j, n, p).dot(embed(Ip, k, n, p)))) % p
    Id = sps.identity(d, dtype=np.int64, format='csr')
    Id2 = sps.identity(d * d, dtype=np.int64, format='csr')
    # vec row-major: vec(A rho B) = (A kron B^T) vec(rho)
    L = (sps.kron(sps.csr_matrix(H.astype(np.int64)), Id) * ((-F.i) % p)
         + sps.kron(Id, sps.csr_matrix(H.T.astype(np.int64))) * F.i).tocsr()
    L.data %= p
    for k, c in enumerate(nuc):
        for s, r in (('ZX', 3 * c['J1'] * h), ('ZY', 3 * c['J1'] * h), ('XI', 3 * c['J2'] * h), ('YI', 3 * c['J2'] * h)):
            r %= p
            if not r:
                continue
            Pm = embed(P[s], k, n, p)
            K = sps.kron(sps.csr_matrix(Pm.astype(np.int64)), sps.csr_matrix(Pm.T.astype(np.int64))).tocsr()
            K.data = ((K.data % p) * r) % p
            L = (L + K - Id2 * r).tocsr()
            L.data %= p
    mu = int(sum(int(v) for v in L.diagonal())) % p * pow(d * d, -1, p) % p
    A = (L - Id2 * mu).tocsr()
    A.data %= p
    return A


def odd_moments(F, A, kmax):
    p = F.p
    X, out = A.toarray() % p, {}
    for k in range(2, kmax + 1):
        X = np.asarray(A @ X) % p
        if k % 2:
            out[k] = sum(int(v) for v in np.diagonal(X)) % p
    return out


# ===== route 2: the words =====

def word_sum(F, n, bonds, u, v, d):
    """p_(4d+3) as the sum over pairs of side words: J2 on u, two J1 on v, 2d flip-flops on each side, unit rates."""
    p, h = F.p, F.h
    P, Iz, Ip, Im = single(F)
    I64 = lambda M: np.array(M % p, dtype=np.int64)
    mm = lambda A, B: (A @ B) % p
    D = 4 ** n
    H = np.zeros((D, D), dtype=np.int64)
    for (j, k, b) in bonds:
        T = (embed(Ip, j, n, p).dot(embed(Im, k, n, p)) + embed(Im, j, n, p).dot(embed(Ip, k, n, p))) % p
        H = (H + (b % p) * I64(T)) % p
    pw = [np.eye(D, dtype=np.int64)]
    for _ in range(2 * d):
        pw.append(mm(pw[-1], H))
    J2s = [(I64(embed(P[s], u, n, p)), s) for s in ('XI', 'YI')]
    J1s = [(I64(embed(P[s], v, n, p)), s) for s in ('ZX', 'ZY')]
    comps = [c for c in itertools.product(range(2 * d + 1), repeat=4) if sum(c) == 2 * d]
    W = {(a, b): int(np.prod([comb(a[g] + b[g], a[g]) for g in range(4)])) % p for a in comps for b in comps}
    total = 0
    for pos in range(3):
        for l2 in J2s:
            for la in J1s:
                for lb in J1s:
                    it = iter((la, lb))
                    (P1, s1), (P2, s2), (P3, s3) = [l2 if s == pos else next(it) for s in range(3)]
                    # the bra word is the ket word transposed; Y^T = -Y
                    sign = (-1) ** sum('Y' in s for s in (s1, s2, s3))
                    ket = {}
                    for c in comps:
                        a0, a1, a2, a3 = c
                        M = mm(mm(mm(mm(mm(mm(pw[a3], P3), pw[a2]), P2), pw[a1]), P1), pw[a0])
                        ket[c] = sum(int(x) for x in np.diagonal(M)) % p
                    for a in comps:
                        if ket[a]:
                            for b in comps:
                                if ket[b]:
                                    total = (total + W[(a, b)] * ket[a] % p * ket[b] % p * sign) % p
    phase = pow((-F.i) % p, 2 * d, p) * pow(F.i, 2 * d, p) % p
    return total * phase % p * (3 * h % p) % p * pow(3 * h % p, 2, p) % p


def crt(vals, ps):
    x, m = 0, 1
    for v, q in zip(vals, ps):
        x += m * ((v - x) * pow(m, -1, q) % q)
        m *= q
    return x - m if x > m // 2 else x


# ===== the checks =====

FAILS = []


def check(label, ok, detail=''):
    print(('  ok   ' if ok else '  FAIL ') + label + (f'   [{detail}]' if detail else ''), flush=True)
    if not ok:
        FAILS.append(label)


def integer(fn, ps):
    """fn(F) at four primes: CRT over the first three, accepted where the fourth agrees."""
    vals = [fn(Field(q)) for q in ps]
    x = crt(vals[:3], ps[:3])
    return x, x % ps[3] == vals[3]


def main():
    four = '--four' in sys.argv
    big = find_primes(300000000, 3)       # generator route: 25 terms of residues below 2^28.2 fit int64
    small = find_primes(150000000, 4)     # word route: 256-term dot products of residues fit int64
    R = random.Random(20261215)
    F = Field(big[0]); p = F.p
    r = lambda: R.randrange(1, p)
    z = dict(J1=0, J2=0, q=0, w=0)

    print('anchors (generator)')
    A = generator(F, 2, [dict(z, J2=1), dict(z, J1=1)], [(0, 1, 0, 1)])
    m = odd_moments(F, A, 7)
    check('pair, J2 on 0, J1 on 1, unit values: p3 = p5 = 0, p7 = C', m[3] == 0 and m[5] == 0 and m[7] == C % p)

    print('three nuclei, generator, a drawn point with every diagonal term on')
    def nucs(kinds):
        out = []
        for k in kinds:
            c = dict(J1=0, J2=0, q=r(), w=r())
            if k: c[k] = r()
            out.append(c)
        return out
    b01, b12, b02 = r(), r(), r()
    nu = nucs(('J2', None, 'J1'))
    m = odd_moments(F, generator(F, 3, nu, [(0, 1, r(), b01), (1, 2, r(), b12)]), 11)
    check('chain 0-1-2, J2 on 0, J1 on 2, no rate on 1: p3 = p5 = p7 = p9 = 0', all(m[k] == 0 for k in (3, 5, 7, 9)))
    check('the same: p11 = C3*b01^4*b12^4*J2*J1^2',
          m[11] == C3 * pow(b01, 4, p) * pow(b12, 4, p) % p * nu[0]['J2'] % p * nu[2]['J1'] ** 2 % p)
    m = odd_moments(F, generator(F, 3, nu, [(0, 1, r(), b01), (1, 2, r(), b12), (0, 2, r(), b02)]), 7)
    check('triangle: p3 = p5 = 0, p7 = 16*C*b02^4*J2*J1^2',
          m[3] == 0 and m[5] == 0 and m[7] == 16 * C * pow(b02, 4, p) % p * nu[0]['J2'] % p * nu[2]['J1'] ** 2 % p)
    nu = nucs(('J1', 'J2', 'J1'))
    m = odd_moments(F, generator(F, 3, nu, [(0, 1, r(), b01), (1, 2, r(), b12)]), 7)
    check('J2 on 1, J1 on 0 and 2: p7 = 16*C*J2*(b01^4*J1,0^2 + b12^4*J1,2^2), no cross term',
          m[7] == 16 * C * nu[1]['J2'] % p * (pow(b01, 4, p) * nu[0]['J1'] ** 2 + pow(b12, 4, p) * nu[2]['J1'] ** 2) % p)
    nu = nucs(('J2', 'J1', 'J2'))
    m = odd_moments(F, generator(F, 3, nu, [(0, 1, r(), b01), (1, 2, r(), b12)]), 7)
    check('J1 on 1, J2 on 0 and 2: p7 = 16*C*J1^2*(b01^4*J2,0 + b12^4*J2,2)',
          m[7] == 16 * C * nu[1]['J1'] ** 2 % p * (pow(b01, 4, p) * nu[0]['J2'] + pow(b12, 4, p) * nu[2]['J2']) % p)
    nu = nucs(('J2', 'J1', 'J1'))
    m = odd_moments(F, generator(F, 3, nu, [(0, 1, r(), b01), (1, 2, r(), b12)]), 7)
    check('J2 on 0, J1 on 1 and 2: p7 = 16*C*b01^4*J2*J1,1^2, the nearer pair alone',
          m[7] == 16 * C * pow(b01, 4, p) * nu[0]['J2'] % p * nu[1]['J1'] ** 2 % p)
    nu = nucs(('J2', 'J2', None))
    m = odd_moments(F, generator(F, 3, nu, [(0, 1, r(), b01), (1, 2, r(), b12)]), 11)
    check('control, J2 on 0 and 1, no rate on 2 (a turn pairs it): p3 ... p11 = 0', all(v == 0 for v in m.values()))

    print('the word route, against the generator')
    x, ok = integer(lambda G: word_sum(G, 2, [(0, 1, 1)], 0, 1, 1), small)
    check('pair: C by the words', ok and x == C, str(x))
    x, ok = integer(lambda G: word_sum(G, 3, [(0, 1, 1), (1, 2, 1)], 0, 2, 2), small)
    check('chain of three: C3 by the words', ok and x == C3, str(x))

    if not four:
        print(f'\n{len(FAILS)} failed' if FAILS else '\nall passed (--four adds four nuclei)')
        return
    print('four nuclei, the word route alone')
    t = time.time()
    x, ok = integer(lambda G: word_sum(G, 4, [(0, 1, 1), (1, 2, 1), (2, 3, 1)], 0, 3, 3), small)
    check('chain of four, d = 3: p15 at unit values is C4 = 75274023749802393600', ok and x == 75274023749802393600, f'{x}, {time.time() - t:.0f} s')
    ring = lambda b01, b03: [(0, 1, b01), (1, 2, 1), (2, 3, 1), (3, 0, b03)]
    vals = {}
    for (s, tt) in ((1, 1), (-1, 1), (1, 0), (2, 1)):
        x, ok = integer(lambda G: word_sum(G, 4, ring(s, tt), 0, 2, 2), small)
        check(f'ring of four at s = {s}, t = {tt}: read', ok, str(x))
        vals[(s, tt)] = x
    Aq = vals[(1, 0)]
    B2 = vals[(1, 1)] + vals[(-1, 1)] - 4 * Aq          # 2B
    D4 = vals[(1, 1)] - vals[(-1, 1)]                  # 4D
    check('ring: one path cut gives 16*C3 (the chain of three and a nucleus the shortest walks do not touch)', Aq == 16 * C3)
    check('ring: the quartic A(s^4 + t^4) + D(s^3 t + s t^3) + B s^2 t^2 meets s = 2, t = 1',
          B2 % 2 == 0 and D4 % 4 == 0 and 17 * Aq + 10 * (D4 // 4) + 4 * (B2 // 2) == vals[(2, 1)])
    a, dd, b = Aq, D4 // 4, B2 // 2
    # p11 > 0 at every real (s, t) != 0 iff A z^2 + D z + (B - 2A) has no real root with |z| >= 2, z = s/t + t/s
    disc = dd * dd - 4 * a * (b - 2 * a)
    check('ring: A, D, B = 5255331840*(37171, 265050, 546842)', (a, dd, b) == tuple(5255331840 * c for c in (37171, 265050, 546842)))
    check('ring: the quadratic in z has no real root (discriminant < 0), so p11 > 0 at every real (s, t) with st != 0 (on the axes A > 0)', disc < 0, f'A = {a}, D = {dd}, B = {b}')
    print(f'\n{len(FAILS)} failed' if FAILS else '\nall passed')


if __name__ == '__main__':
    main()
