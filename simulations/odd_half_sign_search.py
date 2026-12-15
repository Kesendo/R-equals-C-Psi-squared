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

Each row prints how many settings have an odd p_k that is not zero up to its order (the settings that test the sign);
the gate asks no negative in the class, at least 20 such settings in every row of the class, and a negative in every
row outside it.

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
    ok = (all(n == 0 and t >= 20 for n, t in inside) and all(n > 0 for n, _ in outside)
          and v * 2 == -15 * (2 * D) ** 3)
    print('\nas F174 says' if ok else '\nNOT as F174 says')


if __name__ == '__main__':
    main()
