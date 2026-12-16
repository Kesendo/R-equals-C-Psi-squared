"""The sign of the first odd centred power sum: the searches behind the table of
docs/proofs/PROOF_ODD_HALF_OF_THE_TRACE.md §2 (F174).

For L(rho) = -i[H, rho] + sum_j g_j (J_j rho J_j^dag - {J_j^dag J_j, rho}/2) on two or three qubits, H a random
integer-weighted sum of Pauli strings, it finds the first odd k with p_k = Tr(L - mu)^k not zero, mu = Tr L / dim,
and records its sign. Exact: a jump is given as J' with J = J'/sqrt(s), the generator is multiplied by a positive
integer F so that every entry is a Gaussian integer, and the centred power sums are computed in Python integers on
F*dim*(L - mu), which keeps every sign. Seeded, so every count is reproducible.

Rows (premises of F174: (i) sum_j g_j J_j^dag J_j a multiple of 1, (ii) the jump part self-adjoint, (iii) traceless):
  pauli2, pauli3   Pauli strings other than the identity, positive rates              (in the class)
  involution       (P + Q)/sqrt2, P and Q anticommuting strings                       (in the class)
  lossgain1        loss and gain on qubit 0 at one rate                               (in the class)
  hermsum          c1*P + c2*Q, P and Q distinct commuting strings, c1, c2 in {-2,-1,1,2}  (breaks (i): J^2 not a multiple of 1)
  unitary          (P + iQ)/sqrt2, P and Q distinct commuting strings, one or two such jumps, never a jump with its
                   adjoint, (Q + iP)/sqrt2 being i times the adjoint of (P + iQ)/sqrt2            (breaks (ii))
  traced           diag(1, 1, 1, -1) at rate 1, with H = 0 and with random H          (breaks (iii))
  lossgain2        loss on qubit 0 and gain on qubit 1                                (breaks (i) and (ii))

The last line (no_jump_split) splits p_3 by the number of jumps, exact in rationals, under cooling and heating on
random sites of two and three qubits (premises (i) and (ii) broken, (iii) kept): the term without a jump against the
closed form 3d Tr(H^2 K') - (d/4) Tr K'^3 and F137's arrow term, the one-jump term against F137's field term, the
terms with two and three jumps against zero (§2 and §3 of the proof).

Each row prints how many settings have an odd p_k that is not zero up to its order (the settings that test the sign);
the gate asks no negative in the class, at least 20 such settings in every row of the class, and a negative in every
row outside it, the split as said, and at least one negative p_3 among the cooled settings.

Run: python simulations/odd_half_sign_search.py [--full]   (default: seconds; --full: the larger samples, under a minute)
"""
import sys, random, itertools
import numpy as np

SEED = 20261215

L1 = {'I': ((1, 0), (0, 1)), 'X': ((0, 1), (1, 0)), 'Y': ((0, -1j), (1j, 0)), 'Z': ((1, 0), (0, -1))}


def gi(z):
    z = complex(z)
    return (int(z.real), int(z.imag))


def op(s):
    """A Pauli string as a pair (Re, Im) of integer object matrices."""
    re = np.array([[1]], dtype=object); im = np.array([[0]], dtype=object)
    for c in s:
        m = L1[c]
        mr = np.array([[gi(x)[0] for x in r] for r in m], dtype=object)
        mi = np.array([[gi(x)[1] for x in r] for r in m], dtype=object)
        re, im = np.kron(re, mr) - np.kron(im, mi), np.kron(re, mi) + np.kron(im, mr)
    return re, im


def add(a, b, c=(1, 0)):
    cr, ci = c
    return (a[0] + cr * b[0] - ci * b[1], a[1] + cr * b[1] + ci * b[0])


def mul(a, b):
    return (a[0].dot(b[0]) - a[1].dot(b[1]), a[0].dot(b[1]) + a[1].dot(b[0]))


def kron(a, b):
    return (np.kron(a[0], b[0]) - np.kron(a[1], b[1]), np.kron(a[0], b[1]) + np.kron(a[1], b[0]))


def T(a):
    return (a[0].T.copy(), a[1].T.copy())


def conj(a):
    return (a[0].copy(), -a[1])


def dag(a):
    return (a[0].T.copy(), -a[1].T.copy())


def zero(d):
    return (np.zeros((d, d), dtype=object), np.zeros((d, d), dtype=object))


def eye(d):
    return (np.eye(d, dtype=object), np.zeros((d, d), dtype=object))


def generator(n, H, jumps):
    """H: list of (string, integer); jumps: list of (J' as (Re, Im), s, rate) with J = J'/sqrt(s).
    Returns F*L with F = 2*prod(s), a Gaussian-integer superoperator on vec(rho), row-major."""
    d = 2 ** n
    F = 2
    for _, s, _ in jumps:
        F *= s
    Hm = zero(d)
    for st, c in H:
        Hm = add(Hm, op(st), (c, 0))
    I = eye(d)
    A = add(kron(Hm, I), kron(I, T(Hm)), (-1, 0))
    Lr, Li = F * A[1], -F * A[0]                      # F * (-i)(H x 1 - 1 x H^T)
    for J, s, g in jumps:
        f = F // s * g                                 # F * g / s
        JdJ = mul(dag(J), J)
        K = kron(J, conj(J))                           # vec(J rho J^dag) = (J x conj J) vec(rho)
        Ac = add(kron(JdJ, I), kron(I, T(JdJ)))
        Lr = Lr + f * K[0] - (f * Ac[0]) // 2
        Li = Li + f * K[1] - (f * Ac[1]) // 2
    return (Lr, Li)


def first_odd(L, kmax):
    D = L[0].shape[0]
    tr = sum(L[0][i, i] for i in range(D))
    M = (D * L[0] - tr * np.eye(D, dtype=object), D * L[1])
    P = M
    for k in range(2, kmax + 1):
        P = mul(P, M)
        if k % 2:
            t = sum(P[0][i, i] for i in range(D)); ti = sum(P[1][i, i] for i in range(D))
            assert ti == 0, "a power sum of the spectrum came out not real"
            if t != 0:
                return k, t
    return None, 0


def commute(a, b):
    return sum(1 for x, y in zip(a, b) if x != 'I' and y != 'I' and x != y) % 2 == 0


def strings(n):
    return [''.join(t) for t in itertools.product('IXYZ', repeat=n) if set(t) != {'I'}]


def randH(R, S, k=4):
    H = [(R.choice(S), R.randint(-3, 3)) for _ in range(R.randint(1, k))]
    return [(s, c) for s, c in H if c]


def run(name, trials, kmax, setting, R):
    stats = {}
    for _ in range(trials):
        n, H, jumps = setting(R)
        k, v = first_odd(generator(n, H, jumps), kmax)
        key = 'none' if k is None else (k, '+' if v > 0 else '-')
        stats[key] = stats.get(key, 0) + 1
    neg = sum(c for key, c in stats.items() if key != 'none' and key[1] == '-')
    tested = trials - stats.get('none', 0)
    firsts = sorted({key[0] for key in stats if key != 'none' and key[1] == '-'})
    order = sorted((key for key in stats if key != 'none'), key=lambda x: (x[0], x[1]))
    print(f'{name:10s} {trials:5d} settings, {tested} with an odd p_k not zero up to k = {kmax}: negative first odd p_k in {neg}'
          + (f' (first at k = {", ".join(map(str, firsts))})' if neg else '')
          + '; ' + ', '.join(f'k={k}{s}:{stats[(k, s)]}' for k, s in order) + f', none:{stats.get("none", 0)}', flush=True)
    return neg, tested


def main():
    full = '--full' in sys.argv
    R = random.Random(SEED)
    S2, S3 = strings(2), strings(3)
    cz = (np.diag(np.array([1, 1, 1, -1], dtype=object)), np.zeros((4, 4), dtype=object))
    lower = (np.kron(np.array([[0, 1], [0, 0]], dtype=object), np.eye(2, dtype=object)), np.zeros((4, 4), dtype=object))
    raise0 = (np.kron(np.array([[0, 0], [1, 0]], dtype=object), np.eye(2, dtype=object)), np.zeros((4, 4), dtype=object))
    raise1 = (np.kron(np.eye(2, dtype=object), np.array([[0, 0], [1, 0]], dtype=object)), np.zeros((4, 4), dtype=object))

    def pauli(n, S):
        return lambda R: (n, randH(R, S), [(op(R.choice(S)), 1, R.randint(1, 3)) for _ in range(R.randint(1, 3))])

    def involution(R):
        js = []
        for _ in range(R.randint(1, 3)):
            while True:
                p, q = R.choice(S2), R.choice(S2)
                if not commute(p, q):
                    break
            js.append((add(op(p), op(q)), 2, R.randint(1, 3)))
        return 2, randH(R, S2), js

    def hermsum(R):
        js = []
        for _ in range(R.randint(1, 2)):
            while True:
                p, q = R.choice(S2), R.choice(S2)
                if p != q and commute(p, q):
                    break
            c1, c2 = R.choice([-2, -1, 1, 2]), R.choice([-2, -1, 1, 2])
            js.append((add(add(zero(4), op(p), (c1, 0)), op(q), (c2, 0)), 1, R.randint(1, 2)))
        return 2, randH(R, S2, 3), js

    def unitary(R):
        js, pairs = [], []
        for _ in range(R.randint(1, 2)):
            while True:
                p, q = R.choice(S2), R.choice(S2)
                if p != q and commute(p, q) and (q, p) not in pairs:
                    break
            pairs.append((p, q))
            js.append((add(op(p), op(q), (0, 1)), 2, R.randint(1, 3)))
        return 2, randH(R, S2, 3), js

    def lossgain1(R):
        g = R.randint(1, 3)
        return 2, randH(R, S2, 3), [(lower, 1, g), (raise0, 1, g)]

    def lossgain2(R):
        return 2, randH(R, S2, 3), [(lower, 1, R.randint(1, 3)), (raise1, 1, R.randint(1, 3))]

    def traced(R):
        return 2, randH(R, S2, 3), [(cz, 1, 1)]

    big = 3000 if full else 400
    print('in the class (F174 says: no negative first odd p_k)')
    inside = [run('pauli2', big, 15 if full else 11, pauli(2, S2), R),
              run('pauli3', 400 if full else 200, 11, pauli(3, S3), R),
              run('involution', 1500 if full else 400, 11, involution, R),
              run('lossgain1', 400 if full else 200, 11, lossgain1, R)]
    print('one or two premises broken (F174 says: a negative first odd p_k can occur)')
    outside = [run('hermsum', 400, 11, hermsum, R), run('unitary', 400, 11, unitary, R),
               run('traced', 200, 11, traced, R), run('lossgain2', 300, 11, lossgain2, R)]
    k, v = first_odd(generator(2, [], [(cz, 1, 1)]), 3)
    D = 16
    print(f'traced     at H = 0: p3 = {v} / (F*D)^3 with F = 2, D = 16, = {v / (2 * D) ** 3} (expected -15/2)')
    split = no_jump_split(random.Random(SEED + 1), 200 if full else 60)
    ok = (all(n == 0 and t >= 20 for n, t in inside) and all(n > 0 for n, _ in outside)
          and v * 2 == -15 * (2 * D) ** 3 and split)
    print('\nas F174 says' if ok else '\nNOT as F174 says')


def trace(a):
    return (sum(a[0][i, i] for i in range(a[0].shape[0])), sum(a[1][i, i] for i in range(a[1].shape[0])))


def scal(a, c):
    return (c * a[0], c * a[1])


def no_jump_split(R, trials):
    """The third power sum split by the number of jumps, exact. With c = Tr(jump part)/dim zero (premise (iii)),
    L - mu = Le + J, Le the no-jump part rho -> -i(H' rho - rho H'^dag), H' = H - i K'/2, K' = K - Tr K/d, and J the
    jump part, so p3 = Tr Le^3 + 3 Tr(Le^2 J) + 3 Tr(Le J^2) + Tr J^3, the m-th term carried by the histories with m
    jumps. Checks, for cooling and heating on random sites: the no-jump term equals 3d Tr(H^2 K') - (d/4) Tr K'^3 (Tr H = 0) and F137's arrow term -3*2^(N-1)*sum_l (gd_l - gu_l)*Tr(Z_l H^2), the one-jump term is F137's
    field term 12*4^(N-1)*sum_l s_l*(hX_l^2 + hY_l^2), and the terms with two and three jumps vanish."""
    from fractions import Fraction as Fr
    ok, neg_thermal, neg_m0 = True, 0, 0
    for trial in range(trials):
        n = R.choice([2, 3]); d = 2 ** n; S = strings(n)
        H = randH(R, S, 4)
        sites = R.sample(range(n), R.randint(1, n))
        if R.random() < 0.5:                           # a pair of strings whose product is Z_l, which Tr(Z_l H^2) sees
            l = R.choice(sites)
            P = [R.choice('IZ') if k == l else R.choice('IXYZ') for k in range(n)]
            Q = P.copy(); Q[l] = 'Z' if P[l] == 'I' else 'I'
            H = H + [(''.join(P), R.choice([-2, -1, 1, 2])), (''.join(Q), R.choice([-2, -1, 1, 2]))]
            H = [(st, c) for st, c in H if set(st) != {'I'}]
        gd = {l: R.randint(1, 3) for l in sites}; gu = {l: R.randint(0, 3) for l in sites}
        lo, ra = np.array([[0, 1], [0, 0]], dtype=object), np.array([[0, 0], [1, 0]], dtype=object)

        def at(m, l):
            out = np.eye(1, dtype=object)
            for k in range(n):
                out = np.kron(out, m if k == l else np.eye(2, dtype=object))
            return (out, np.zeros((d, d), dtype=object))
        jumps = [(at(lo, l), 1, gd[l]) for l in sites] + [(at(ra, l), 1, gu[l]) for l in sites if gu[l]]
        F = 2; D = d * d
        Hm = zero(d)
        for st, c in H:
            Hm = add(Hm, op(st), (c, 0))
        Id = eye(d)
        Jr, Ji = np.zeros((D, D), dtype=object), np.zeros((D, D), dtype=object)
        FK = zero(d)                                   # F*K
        for J, s, g in jumps:
            f = F // s * g
            Kj = kron(J, conj(J)); Jr, Ji = Jr + f * Kj[0], Ji + f * Kj[1]
            FK = add(FK, mul(dag(J), J), (f, 0))
        FJ = (Jr, Ji)                                  # F * jump part
        L = generator(n, H, jumps)                     # F * L
        tr = trace(L)[0]; trJ = trace(FJ)[0]
        assert trJ == 0                                # premise (iii) for these jumps
        M = (D * L[0] - tr * np.eye(D, dtype=object), D * L[1])     # F*D*(L - mu)
        DJ = scal(FJ, D)                               # F*D*J
        Le = add(M, DJ, (-1, 0))                       # F*D*Le
        Le2 = mul(Le, Le)
        t0 = trace(mul(Le2, Le)); t1 = trace(mul(Le2, DJ)); t2 = trace(mul(mul(Le, DJ), DJ)); t3 = trace(mul(mul(DJ, DJ), DJ))
        m = [t0[0], 3 * t1[0], 3 * t2[0], t3[0]]
        assert all(x[1] == 0 for x in (t0, t1, t2, t3)), 'a power sum came out not real'
        scale = Fr((F * D) ** 3)
        p3 = sum(m)
        assert p3 == trace(mul(mul(M, M), M))[0]
        # the no-jump term in closed form, exact rationals
        trK = trace(FK)[0]
        Kp = (np.array([[Fr(FK[0][i, j]) / F - (Fr(trK, F * d) if i == j else 0) for j in range(d)] for i in range(d)], dtype=object),
              np.array([[Fr(FK[1][i, j]) / F for j in range(d)] for i in range(d)], dtype=object))
        H2 = mul(Hm, Hm)
        closed0 = 3 * d * trace(mul(H2, Kp))[0] - Fr(d, 4) * trace(mul(mul(Kp, Kp), Kp))[0]
        arrow = -3 * 2 ** (n - 1) * sum((gd[l] - gu[l]) * trace(mul(op(''.join('Z' if k == l else 'I' for k in range(n))), H2))[0] for l in sites)
        coef = dict()
        for st, c in H:
            coef[st] = coef.get(st, 0) + c
        def h(letter, l):
            return coef.get(''.join(letter if k == l else 'I' for k in range(n)), 0)
        field = 12 * 4 ** (n - 1) * sum(Fr(gd[l] + gu[l], 2) * (h('X', l) ** 2 + h('Y', l) ** 2) for l in sites)
        good = (Fr(m[0]) / scale == closed0 == arrow and Fr(m[1]) / scale == field and m[2] == 0 and m[3] == 0)
        ok &= good
        if p3 < 0:
            neg_thermal += 1
            neg_m0 += m[0] < 0
    print(f'no-jump split  {trials} cooling-and-heating settings on 2 and 3 qubits: p3 split by jump number exact as said in {"all" if ok else "NOT all"}; '
          f'p3 negative in {neg_thermal}, each with its no-jump term negative: {neg_m0 == neg_thermal}')
    return ok and neg_thermal > 0 and neg_m0 == neg_thermal


if __name__ == '__main__':
    main()
