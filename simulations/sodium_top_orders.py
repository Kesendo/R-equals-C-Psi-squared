"""Sodium nuclei with the dipolar coupling, flip-flops included: the top coherence orders, one hole.

n spin-3/2 nuclei in Souza et al.'s labelling relax by the quadrupolar Redfield generator at infinite temperature (jumps
T_2m at the rates J0, J1, J1, J2, J2 per nucleus), with offsets w_k I_z, first-order splittings q_k (I_z^2 - 5/4) = q_k ZZ
and, on any graph, a coupling a_jk I_z I_z + b_jk (I+ I- + I- I+); the secular dipolar coupling d (3 I_z I_z - I.I) is
a = 2d, b = -d/2. The total coherence order P is kept. At P = 3n the one cell |3/2 ... 3/2><-3/2 ... -3/2| is an
eigenoperator. At P = 3n - 1 the 2n cells are one hole: one nucleus in a double-quantum coherence, |3/2><-1/2| (the hole
in the bra) or |1/2><-3/2| (the hole in the ket), every other nucleus in the triple quantum. With one offset w and J0,
J1 the same on every nucleus (J2 free), L on these cells, ordered (site, bra hole / ket hole), is

    (C0 - i(3n - 1) w) 1 - 3 J1 (1_n (x) [[1, 1], [1, 1]]) - i K (x) diag(1, -1),
    K = diag(2 q_k) + (3/2) diag(sum_j a_jk) - 3 (b_jk),   C0 = -3 sum_j (J1 + J2)_j + 3 J1 - 3 J0,

one 2 x 2 for each vector of an eigenbasis of the real symmetric K, kappa its eigenvalue, with eigenvalues C0 - i(3n - 1) w - 3 J1 +- sqrt(9 J1^2 -
kappa^2) and an exceptional point at |kappa| = 3 J1 (J1 > 0). K enters only through K (x) diag(1, -1), so K (x) 1
commutes with the block, and each eigenvector of K carries its own 2 x 2 with kappa in place of K.

Part 1, exact: the 2n cells built term by term from the spin operators (Gaussian rationals; the sqrt3 part of the
flip-flop is shown to vanish on every cell, so the rest is rational), entry by entry (==) against the form above, on
seven graphs from two to six nuclei with unequal splittings and couplings of both signs (no leak: the builder keeps P,
the 2n cells being the whole block); the top cell, also at offsets and rates per nucleus; the truncations (secular in
the splittings: at equal splittings the block of the full coupling, at distinct ones the form with b = 0); controls (a
prediction in which H acts on both holes alike, an offset, J0 or J1 per nucleus, and the sqrt3 part on the block of
order 3n - 2).
Part 2, a second route: L from float spin matrices (Kronecker products, the T_2m dissipator as written for one nucleus)
on the 2n cells, its spectrum against the closed form, read as the ratio of the distance to eps ||B|| cond(V), the
bound of a backward-stable eigensolver (Bauer-Fike: the ratio stays below a modest multiple of the dimension), on five
graphs and on a pair tuned toward its exceptional point, where cond(V) grows by decades, with a control (the closed
form without the hop); the spectrum sees kappa only squared, Part 1 its sign. On a ring of six,
kappa = 2q + 3a - 6b cos(2 pi k / n) exactly (characteristic polynomial).
Part 3, the sodium chain's own builder (sodium_chain_mirrors.lindbladian, Pauli strings, the full coupling with its
sqrt3 part): at its parameters at two nuclei the blocks of order +5 and -5 hold four eigenvalues off the centre -54,
with the real parts -54 -+ 6 sqrt3, the four the page reads off U_1's centre; and the open chain of three.
Part 4, spins 1/2: XXZ couplings v_jk (XX + YY)/2 + Delta_jk ZZ on any graph, one field, X and Y jumps at one rate g (T1
at infinite temperature) and Z jumps at g_z: the blocks (1, N) and (0, N - 1), one excitation in the ket or one hole in
the bra of the corner (0, N), are one 2 x 2 per vector of an eigenbasis of K = 2 diag(sum_j Delta_jk) - (v_jk), kappa its eigenvalue, eigenvalues
-2(g + g_z)(N - 1) - 2g +- sqrt(4 g^2 - kappa^2) and the field's phase (exact); with X and Y at unequal rates the blocks
leak (control).

  python simulations/sodium_top_orders.py
"""
import contextlib, io, itertools, sys, time
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
import sympy as sy

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sodium_ising_chain import G, I_, IZ1, IP1, IM1, T2          # noqa: E402  (exact Gaussian rationals; float spin ops)

M = [Fr(3, 2), Fr(1, 2), Fr(-1, 2), Fr(-3, 2)]                     # levels 0..3 = |3/2>, |1/2>, |-1/2>, |-3/2>
CP2 = {0: 0, 1: 3, 2: 4, 3: 3}                                     # c+(m)^2 = 15/4 - m(m+1): I+|m> = c+|m+1>
CM2 = {0: 3, 1: 4, 2: 3, 3: 0}                                     # c-(m)^2 = 15/4 - m(m-1)


def E(a, b):
    R = [[0] * 4 for _ in range(4)]
    R[a][b] = 1
    return R


def add(*Rs):
    return [[sum(R[i][j] for R in Rs) for j in range(4)] for i in range(4)]


def neg(R):
    return [[-x for x in row] for row in R]


# T_2m = sqrt3 R_m (m = +-1, +-2), T_20 = R_0 / sqrt6, R rational: gated against the exact operators below
R = {1: add(neg(E(0, 1)), E(2, 3)), -1: add(E(1, 0), neg(E(3, 2))), 2: add(E(0, 2), E(1, 3)), -2: add(E(2, 0), E(3, 1)),
     0: [[3 if i == j and i in (0, 3) else (-3 if i == j else 0) for j in range(4)] for i in range(4)]}
SCALE = {1: Fr(3), -1: Fr(3), 2: Fr(3), -2: Fr(3), 0: Fr(1, 6)}   # T rho T^dag = SCALE * R rho R^T


def gate_jump_matrices():
    m = [sy.Rational(3, 2), sy.Rational(1, 2), -sy.Rational(1, 2), -sy.Rational(3, 2)]
    Iz = sy.diag(*m)
    Ip = sy.zeros(4, 4)
    for k in range(1, 4):
        Ip[k - 1, k] = sy.sqrt(sy.Rational(15, 4) - m[k] * (m[k] + 1))
    Im = Ip.T
    T = {0: (3 * Iz ** 2 - sy.Rational(15, 4) * sy.eye(4)) / sy.sqrt(6), 1: -(Iz * Ip + Ip * Iz) / 2,
         -1: (Iz * Im + Im * Iz) / 2, 2: Ip * Ip / 2, -2: Im * Im / 2}
    bad = 0
    for mm, Tm in T.items():
        f = 1 / sy.sqrt(6) if mm == 0 else sy.sqrt(3)
        bad += sum(1 for i in range(4) for j in range(4) if sy.simplify(Tm[i, j] - f * R[mm][i][j]) != 0)
    return bad


# ------------------------------------------------------------------ exact action on cells |ket><bra|

def h_ket(state, model):
    """H|state> split into its rational part {state': G} and the count of sqrt3 terms (H_3) acting on it."""
    w, q, edges = model['w'], model['q'], model['edges']
    diag = sum((w[k] * M[s] + q[k] * (M[s] * M[s] - Fr(5, 4)) for k, s in enumerate(state)), Fr(0))
    diag += sum((a * M[state[j]] * M[state[k]] for (j, k, a, b) in edges), Fr(0))
    out = {state: G(diag)} if diag else {}
    root = 0
    for (j, k, a, b) in edges:
        for up, dn in ((j, k), (k, j)):                              # I+ on up, I- on dn
            su, sd = state[up], state[dn]
            if su == 0 or sd == 3 or not b:
                continue
            if model.get('truncate'):                                # secular in the splittings: keep what conserves them
                dq = q[up] * (M[su - 1] ** 2 - M[su] ** 2) + q[dn] * (M[sd + 1] ** 2 - M[sd] ** 2)
                if dq:
                    continue
            c2u, c2d = CP2[su], CM2[sd]
            if c2u != c2d:                                           # sqrt3 * 2: the H_3 part
                root += 1
                continue
            new = list(state); new[up], new[dn] = su - 1, sd + 1
            new = tuple(new)
            out[new] = out.get(new, G()) + G(b * c2u)                # sqrt(c2u) sqrt(c2d) = c2u when equal
    return out, root


def l_cell(ket, bra, model):
    """L(|ket><bra|) exactly as {(ket', bra'): G}, and the number of sqrt3 terms that act on the cell."""
    out = {}

    def put(c, v):
        if v:
            out[c] = out.get(c, G()) + v
    hk, rk = h_ket(ket, model)
    hb, rb = h_ket(bra, model)                                       # <bra| H = (H |bra>)^T, H real
    for s, v in hk.items():
        put((s, bra), -I_ * v)
    for s, v in hb.items():
        put((ket, s), I_ * v)
    for k in range(len(ket)):
        for mm, Rm in R.items():
            rate = model['rates'][k][abs(mm)] * SCALE[mm]
            ik, jk = ket[k], bra[k]
            for a in range(4):
                if Rm[a][ik] == 0:
                    continue
                for b2 in range(4):
                    if Rm[b2][jk] == 0:
                        continue
                    nk = list(ket); nk[k] = a
                    nb = list(bra); nb[k] = b2
                    put((tuple(nk), tuple(nb)), G(rate * Rm[a][ik] * Rm[b2][jk]))
            rtr_k = sum(Rm[a][ik] * Rm[a][ik] for a in range(4))       # (R^T R) is diagonal for these R
            rtr_b = sum(Rm[a][jk] * Rm[a][jk] for a in range(4))
            put((ket, bra), G(-rate * Fr(rtr_k + rtr_b, 2)))
    return out, rk + rb


def order(ket, bra):
    return sum(M[s] for s in ket) - sum(M[s] for s in bra)


def hole_cells(n):
    cells = []
    for k in range(n):
        bra = [3] * n; bra[k] = 2
        cells.append(((0,) * n, tuple(bra)))                        # the hole in the bra: |3/2><-1/2| at k
        ket = [0] * n; ket[k] = 1
        cells.append((tuple(ket), (3,) * n))                         # the hole in the ket: |1/2><-3/2| at k
    return cells


def kmatrix(model):
    n = len(model['q'])
    K = [[Fr(0)] * n for _ in range(n)]
    for k in range(n):
        K[k][k] = 2 * model['q'][k]
    for (j, k, a, b) in model['edges']:
        K[j][j] += Fr(3, 2) * a; K[k][k] += Fr(3, 2) * a
        K[j][k] -= 3 * b; K[k][j] -= 3 * b
    return K


def predicted_block(model, even_h=False):
    """The form of the docstring on the hole cells, {(row cell, column cell): G}."""
    n = len(model['q'])
    J0, J1 = model['rates'][0][0], model['rates'][0][1]
    C0 = -3 * sum(r[1] + r[2] for r in model['rates']) + 3 * J1 - 3 * J0
    phase = -I_ * G((3 * n - 1) * model['w'][0])
    K = kmatrix(model)
    cells = hole_cells(n)
    P = {}
    for r, (k, f) in enumerate(itertools.product(range(n), (0, 1))):
        for c, (k2, f2) in enumerate(itertools.product(range(n), (0, 1))):
            v = G()
            if k == k2:
                v = v + G(-3 * J1)
                if f == f2:
                    v = v + G(C0) + phase
            if f == f2 and K[k][k2]:
                sign = 1 if (f == 0 or even_h) else -1
                v = v + (-I_) * G(sign * K[k][k2])
            if v:
                P[(cells[r], cells[c])] = v
    return P


def computed_block(model, cells):
    B, leak, root = {}, 0, 0
    cellset = set(cells)
    for c in cells:
        out, rt = l_cell(*c, model)
        root += rt
        for d, v in out.items():
            if d in cellset:
                B[(d, c)] = v
            elif v:
                leak += 1
    return B, leak, root


def differing(A, B):
    return sum(1 for key in set(A) | set(B) if not (A.get(key, G()) == B.get(key, G())))


def random_model(n, bonds, rng, offsets_equal=True, j1_equal=True, j0_equal=True):
    r = lambda lo, hi, den=7: Fr(int(rng.integers(lo, hi)), den)
    J0, J1 = r(2, 20), r(2, 20)
    rates = [{0: J0 if j0_equal else r(2, 20), 1: J1 if j1_equal else r(2, 20), 2: r(2, 20)} for _ in range(n)]
    w0 = r(-20, 20)
    return {'w': [w0] * n if offsets_equal else [r(-20, 20) for _ in range(n)],
            'q': [r(1, 30) * (-1) ** int(rng.integers(0, 2)) for _ in range(n)],   # random splittings of both signs
            'edges': [(j, k, r(-20, 21), r(-20, 21)) for (j, k) in bonds],
            'rates': rates}


GRAPHS = {
    'pair': (2, [(0, 1)]),
    'ring of three': (3, [(0, 1), (1, 2), (2, 0)]),
    'open chain of four': (4, [(0, 1), (1, 2), (2, 3)]),
    'ring of four': (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
    'star of four': (4, [(0, 1), (0, 2), (0, 3)]),
    'all-to-all five': (5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
    'ring of six': (6, [(i, (i + 1) % 6) for i in range(6)]),
}


# ------------------------------------------------------------------ floats: the second route

def emb(A, k, n):
    return sp.kron(sp.kron(sp.identity(4 ** k), sp.csr_matrix(A)), sp.identity(4 ** (n - k - 1)), format='csr')


def float_ops(n, w, q, edges, rates):
    H = sum(w[k] * emb(IZ1, k, n) + q[k] * emb(IZ1 @ IZ1 - 1.25 * np.eye(4), k, n) for k in range(n))
    for (j, k, a, b) in edges:
        H = H + a * emb(IZ1, j, n) @ emb(IZ1, k, n) + b * (emb(IP1, j, n) @ emb(IM1, k, n) + emb(IM1, j, n) @ emb(IP1, k, n))
    jumps = []
    for k in range(n):
        for mm, A in T2.items():
            Ak = emb(A, k, n)
            jumps.append((rates[k][abs(mm)], Ak, Ak.conj().T, (Ak.conj().T @ Ak).tocsr()))
    return H.tocsr(), jumps


def float_block(n, H, jumps, cells):
    dim = 4 ** n
    idx = lambda t: int(sum(int(x) * 4 ** (len(t) - 1 - i) for i, x in enumerate(t)))
    pos = {(idx(a), idx(b)): r for r, (a, b) in enumerate(cells)}
    B = np.zeros((len(cells), len(cells)), complex)
    for c, (a, b) in enumerate(cells):
        rho = sp.csr_matrix(([1.0], ([idx(a)], [idx(b)])), shape=(dim, dim))
        out = -1j * (H @ rho - rho @ H)
        for rate, A, Ad, AdA in jumps:
            out = out + rate * (A @ rho @ Ad - 0.5 * (AdA @ rho + rho @ AdA))
        out = out.tocoo()
        for x, y, v in zip(out.row, out.col, out.data):
            assert (x, y) in pos or abs(v) == 0, "the block leaks"
            if (x, y) in pos:
                B[pos[(x, y)], c] += v
    return B


def closed_spectrum(n, w, q, edges, rates):
    K = np.diag(2.0 * np.asarray(q, float))
    for (j, k, a, b) in edges:
        K[j, j] += 1.5 * a; K[k, k] += 1.5 * a; K[j, k] -= 3 * b; K[k, j] -= 3 * b
    J0, J1 = rates[0][0], rates[0][1]
    C = -3 * sum(r[1] + r[2] for r in rates) + 3 * J1 - 3 * J0 - 1j * (3 * n - 1) * w[0] - 3 * J1
    out = []
    for kp in np.linalg.eigvalsh(K):
        root = np.sqrt(complex(9 * J1 ** 2 - kp ** 2))
        out += [C + root, C - root]
    return np.array(out), K


def distance(x, y):
    D = np.abs(x[:, None] - y[None, :])
    r, c = linear_sum_assignment(D)
    return D[r, c].max()


# ------------------------------------------------------------------ spins 1/2

def qubit_l_cell(ket, bra, model):
    """L(|ket><bra|) for spins 1/2: H = sum_e v_e (XX + YY)/2 + D_e ZZ + h sum Z; X and Y jumps at g each, Z jumps at gz."""
    out, leak_rate = {}, model['gx'] != model['gy']

    def put(c, v):
        if v:
            out[c] = out.get(c, G()) + v

    def h_state(s):
        z = [1 - 2 * x for x in s]
        e = model['h'] * sum(z) + sum((D * z[j] * z[k] for (j, k, J, D) in model['edges']), Fr(0))
        res = {s: G(e)} if e else {}
        for (j, k, J, D) in model['edges']:
            if s[j] != s[k] and J:
                t = list(s); t[j], t[k] = s[k], s[j]
                res[tuple(t)] = res.get(tuple(t), G()) + G(J)
        return res
    for s, v in h_state(ket).items():
        put((s, bra), -I_ * v)
    for s, v in h_state(bra).items():
        put((ket, s), I_ * v)
    n = len(ket)
    for k in range(n):
        flip = lambda s: tuple(x ^ 1 if i == k else x for i, x in enumerate(s))
        # X rho X and Y rho Y: Y|x> = i(-1)^x |1-x>, so Y|a><b|Y = (-1)^(a+b) |1-a><1-b| (with the phases i * conj(i))
        sy_ = (-1) ** (ket[k] + bra[k])
        put((flip(ket), flip(bra)), G(model['gx']) + G(model['gy'] * sy_))
        put((ket, bra), G(-model['gx'] - model['gy']))
        zz = (1 - 2 * ket[k]) * (1 - 2 * bra[k])
        put((ket, bra), G(model['gz'] * (zz - 1)))
    return out


def qubit_cells(n):
    cells = []
    for k in range(n):
        bra = [1] * n; bra[k] = 0
        cells.append(((0,) * n, tuple(bra)))                         # the hole in the bra: block (0, N - 1)
        ket = [0] * n; ket[k] = 1
        cells.append((tuple(ket), (1,) * n))                         # the hole in the ket: block (1, N)
    return cells


def qubit_predicted(model):
    n = model['n']
    g, gz, h = model['gx'], model['gz'], model['h']
    K = [[Fr(0)] * n for _ in range(n)]
    for (j, k, J, D) in model['edges']:
        K[j][j] += 2 * D; K[k][k] += 2 * D
        K[j][k] -= J; K[k][j] -= J
    const = G(-2 * (g + gz) * (n - 1)) + (-I_) * G(2 * h * (n - 1))
    cells = qubit_cells(n)
    P = {}
    for r, (k, f) in enumerate(itertools.product(range(n), (0, 1))):
        for c, (k2, f2) in enumerate(itertools.product(range(n), (0, 1))):
            v = G()
            if k == k2:
                v = v + G(-2 * g if f == f2 else 2 * g)
                if f == f2:
                    v = v + const
            if f == f2 and K[k][k2]:
                v = v + (-I_) * G((1 if f == 0 else -1) * K[k][k2])
            if v:
                P[(cells[r], cells[c])] = v
    return P


def qubit_block(model):
    cells = qubit_cells(model['n'])
    cellset = set(cells)
    B, leak = {}, 0
    for c in cells:
        for d, v in qubit_l_cell(*c, model).items():
            if d in cellset:
                B[(d, c)] = v
            elif v:
                leak += 1
    return B, leak


if __name__ == '__main__':
    t_start = time.time()
    rng = np.random.default_rng(3)

    print("Part 1. The cells of order 3n - 1 term by term against one 2 x 2 per vector of an eigenbasis of K, exactly")
    bad = gate_jump_matrices()
    print(f"  T_2m = sqrt3 R_m and T_20 = R_0/sqrt6 with the rational R used here: entries that differ {bad}")
    assert bad == 0, "the rational jump matrices are not the T_2m"
    n_enum = {2: None, 3: None, 4: None}
    for n in n_enum:
        cnt = sum(1 for ket in itertools.product(range(4), repeat=n) for bra in itertools.product(range(4), repeat=n)
                  if order(ket, bra) == 3 * n - 1)
        assert cnt == 2 * n, "the cells of order 3n - 1 are not the 2n holes"
    print("  the cells of order 3n - 1 are the 2n holes (enumerated at n = 2, 3, 4)")
    for name, (n, bonds) in GRAPHS.items():
        model = random_model(n, bonds, rng)
        cells = hole_cells(n)
        B, leak, root = computed_block(model, cells)
        nd = differing(B, predicted_block(model))
        ne = differing(B, predicted_block(model, even_h=True))
        print(f"  {name:20s} n = {n}: leak {leak}, sqrt3 terms acting {root}, entries that differ {nd}; "
              f"control with H acting on both holes alike: {ne}")
        assert leak == 0 and root == 0 and nd == 0 and ne > 0, name
        top = ((0,) * n, (3,) * n)
        out, rt = l_cell(*top, model)
        lam = G(-3 * sum(r[1] + r[2] for r in model['rates'])) + (-I_) * G(3 * n * model['w'][0])
        assert rt == 0 and list(out) == [top] and out[top] == lam, "the top cell is not an eigenoperator as read"
    print("  the top cell of order 3n is an eigenoperator at -3 sum (J1 + J2) - 3 i n w on every graph above")
    n, bonds = GRAPHS['ring of four']
    for label, kw in (('offsets per nucleus', dict(offsets_equal=False)), ('J0 per nucleus', dict(j0_equal=False)),
                      ('J1 per nucleus', dict(j1_equal=False))):
        model = random_model(n, bonds, rng, **kw)
        B, leak, root = computed_block(model, hole_cells(n))
        nd = differing(B, predicted_block(model))
        top = ((0,) * n, (3,) * n)
        out, rt = l_cell(*top, model)
        lam = G(-3 * sum(r[1] + r[2] for r in model['rates'])) + (-I_) * G(3 * sum(model['w']))
        top_ok = rt == 0 and list(out) == [top] and out[top] == lam
        print(f"  control, ring of four with {label}: leak {leak}, entries that differ from the form {nd}; "
              f"the top cell still an eigenoperator at -3 sum (J1 + J2) - 3i sum w: {top_ok}")
        assert leak == 0 and nd > 0 and top_ok, label
    n, bonds = GRAPHS['ring of four']
    model = random_model(n, bonds, rng)
    model['q'] = [model['q'][0]] * n                                  # identical splittings
    full, _, _ = computed_block(model, hole_cells(n))
    trunc, leak, root = computed_block(dict(model, truncate=True), hole_cells(n))
    print(f"  ring of four, equal splittings: the truncation's block against the full coupling's, entries that differ "
          f"{differing(trunc, full)} (leak {leak})")
    assert differing(trunc, full) == 0 and leak == 0
    model = random_model(n, bonds, rng)
    model['q'] = [model['q'][0] + Fr(k, 3) for k in range(n)]        # distinct splittings
    trunc, leak, root = computed_block(dict(model, truncate=True), hole_cells(n))
    full, _, _ = computed_block(model, hole_cells(n))
    ising = dict(model, edges=[(j, k, a, Fr(0)) for (j, k, a, b) in model['edges']])
    nd = differing(trunc, predicted_block(ising))
    print(f"  ring of four, distinct splittings: the truncation's block against the form with b = 0, entries that differ "
          f"{nd}; against the full coupling's {differing(trunc, full)}")
    assert nd == 0 and leak == 0 and differing(trunc, full) > 0
    model = random_model(3, GRAPHS['ring of three'][1], rng)
    root2 = sum(l_cell(ket, bra, model)[1] for ket in itertools.product(range(4), repeat=3)
                for bra in itertools.product(range(4), repeat=3) if order(ket, bra) == 3 * 3 - 2)
    print(f"  control, order 3n - 2 on the ring of three: sqrt3 terms acting {root2}")
    assert root2 > 0, "the sqrt3 count cannot see the sqrt3 part"

    print("\nPart 2. Float spin matrices on the 2n cells against the closed spectrum, as a ratio to the error model")
    eps = np.finfo(float).eps

    def ratio(B, ev, cs):
        """The distance to the closed form over eps ||B||_2 cond(V): Bauer-Fike for a backward-stable eigensolver,
        whose computed eigenvalues are exact for B + E with ||E|| a modest multiple of eps ||B||."""
        V = np.linalg.eig(B)[1]
        return distance(ev, cs) / (eps * np.linalg.norm(B, 2) * np.linalg.cond(V))

    def float_case(n, bonds, scale=1.0):
        w = [scale * rng.uniform(-1, 1)] * n
        q = list(scale * rng.uniform(-2, 2, n))
        edges = [(j, k, scale * rng.uniform(-1.5, 1.5), scale * rng.uniform(-1.5, 1.5)) for (j, k) in bonds]
        J0, J1 = scale * rng.uniform(.2, 1), scale * rng.uniform(.2, 1)
        rates = [{0: J0, 1: J1, 2: scale * rng.uniform(.2, 1)} for _ in range(n)]
        H, jumps = float_ops(n, w, q, edges, rates)
        B = float_block(n, H, jumps, hole_cells(n))
        return B, np.linalg.eigvals(B), w, q, edges, rates, J1
    for name in ('ring of three', 'open chain of four', 'star of four', 'all-to-all five', 'ring of six'):
        n, bonds = GRAPHS[name]
        B, ev, w, q, edges, rates, J1 = float_case(n, bonds)
        cs, K = closed_spectrum(n, w, q, edges, rates)
        rt = ratio(B, ev, cs)
        hopless = closed_spectrum(n, w, q, [(j, k, a, 0.0) for (j, k, a, b) in edges], rates)[0]
        rc = ratio(B, ev, hopless)
        print(f"  {name:20s}: distance / (eps ||B|| cond V) = {rt:.2f}; control without the hop {rc:.1e}; "
              f"modes past the exceptional point {int(sum(abs(np.linalg.eigvalsh(K)) > 3 * J1))} of {n}")
        assert rt < 2 * n and rc > 1e6, name
    w, q, edges = [0.3, 0.3], [0.8, 1.1], [(0, 1, 0.9, -0.6)]   # a pair; J1 tuned toward |kappa_max| / 3
    kmax = abs(np.linalg.eigvalsh(closed_spectrum(2, w, q, edges, [{0: 1, 1: 1, 2: 1}] * 2)[1])).max()
    rows = []
    for delta in (1e-1, 1e-3, 1e-5):
        J1 = kmax * (1 + delta) / 3
        rates = [{0: 0.5, 1: J1, 2: 0.7}, {0: 0.5, 1: J1, 2: 0.4}]
        H, jumps = float_ops(2, w, q, edges, rates)
        B = float_block(2, H, jumps, hole_cells(2))
        ev = np.linalg.eigvals(B)
        rows.append((np.linalg.cond(np.linalg.eig(B)[1]), ratio(B, ev, closed_spectrum(2, w, q, edges, rates)[0])))
    print('  a pair tuned toward its exceptional point, 3 J1 = |kappa| (1 + delta), delta = 1e-1, 1e-3, 1e-5: '
          + '; '.join(f'cond V {c:.0e}, ratio {r:.2f}' for c, r in rows))
    assert rows[-1][0] > 10 * rows[0][0] and max(r for _, r in rows) < 4
    n = 6
    a, b, q0 = Fr(7, 10), Fr(-2, 5), Fr(9, 10)
    Kq = sy.zeros(n, n)
    for (j, k) in GRAPHS['ring of six'][1]:
        Kq[j, j] += sy.Rational(3, 2) * a; Kq[k, k] += sy.Rational(3, 2) * a; Kq[j, k] -= 3 * b; Kq[k, j] -= 3 * b
    Kq += 2 * q0 * sy.eye(n)
    x = sy.Symbol('x')
    cosines = [1, sy.Rational(1, 2), -sy.Rational(1, 2), -1, -sy.Rational(1, 2), sy.Rational(1, 2)]   # cos(2 pi k / 6)
    want = sy.expand(sy.prod([x - (2 * q0 + 3 * a - 6 * b * c) for c in cosines]))
    same = sy.expand(Kq.charpoly(x).as_expr() - want) == 0
    print(f"  ring of six, uniform a, b, q: the characteristic polynomial of K equals the product over "
          f"2q + 3a - 6b cos(2 pi k/6), exactly: {same}")
    assert same

    print("\nPart 3. The sodium chain's own builder (Pauli strings, the full coupling with its sqrt3 part)")
    import sodium_chain_mirrors as scm
    with contextlib.redirect_stdout(io.StringIO()):
        rational, root = scm.gate_dictionary()
    for n, qb, wb, J in ((2, (0,), (5,), (6, 4, 2)), (3, (1, 2, 3), (5,), (6, 4, 2))):
        L, _ = scm.lindbladian(n, rational, J, q=qb, w=wb, root=root, r3=np.sqrt(3))
        nq, dim = 2 * n, 4 ** n
        Mtot = sum(np.diag(scm.string(scm.place(nq, 2 * k, 'ZI'))).real
                   + 0.5 * np.diag(scm.string(scm.place(nq, 2 * k, 'IZ'))).real for k in range(n))
        # the builder's units: splitting 4q ZZ, offset 4w I_z, the coupling dict = 4 (3 I_z I_z - I.I): a = 8, b = -2
        rates = [{0: J[0], 1: J[1], 2: J[2]}] * n
        edges = [(k, k + 1, 8.0, -2.0) for k in range(n - 1)]
        qs = [4 * qb[k % len(qb)] for k in range(n)]
        cs, K = closed_spectrum(n, [4 * wb[0]] * n, qs, edges, rates)
        real_parts = []
        for sign in ((1, -1) if n == 2 else (1,)):                  # order -P is the adjoint: conjugate eigenvalues
            idx = [i * dim + j for i in range(dim) for j in range(dim)
                   if abs(Mtot[i] - Mtot[j] - sign * (3 * n - 1)) < 1e-9]
            Bb = L[np.ix_(idx, idx)]
            ev = np.linalg.eigvals(Bb)
            rt = ratio(Bb, ev, cs if sign == 1 else cs.conj())
            print(f"  n = {n} (open chain, q = {qb}): block of order {sign * (3 * n - 1)}, {len(idx)} cells, "
                  f"distance / (eps ||B|| cond V) = {rt:.2f}; kappa = {np.round(np.linalg.eigvalsh(K), 6)}, "
                  f"3 J1 = {3 * J[1]}")
            assert len(idx) == 2 * n and rt < 2 * n
            real_parts += list(ev.real)
        if n == 2:
            off = sorted(x for x in real_parts if abs(x + 54) > 5)      # the gap is 6 sqrt3 = 10.4; the model ~1e-13
            near = [x for x in real_parts if abs(x + 54) <= 5]
            print(f"  n = 2, orders +5 and -5: off the centre -54: {np.round(off, 6)} against -54 -+ 6 sqrt3; "
                  f"on it: {len(near)} (largest distance {max(abs(x + 54) for x in near):.1e})")
            assert len(off) == 4                                       # their values are the closed form's, gated above

    print("\nPart 4. Spins 1/2: the blocks (1, N) and (0, N - 1) under X and Y jumps, exactly")
    for name, (n, bonds) in (('ring of three', GRAPHS['ring of three']), ('star of four', GRAPHS['star of four']),
                             ('ring of six', GRAPHS['ring of six'])):
        r = lambda lo, hi: Fr(int(rng.integers(lo, hi)), 5)
        g = r(1, 20)
        model = {'n': n, 'h': r(-10, 10), 'gx': g, 'gy': g, 'gz': r(0, 20),
                 'edges': [(j, k, r(-10, 11), r(-10, 11)) for (j, k) in bonds]}
        B, leak = qubit_block(model)
        nd = differing(B, qubit_predicted(model))
        corner = ((0,) * n, (1,) * n)
        out = qubit_l_cell(*corner, model)
        lam = G(-2 * (g + model['gz']) * n) + (-I_) * G(2 * model['h'] * n)
        corner_ok = list(out) == [corner] and out[corner] == lam
        print(f"  {name:20s} N = {n}: leak {leak}, entries that differ from one 2 x 2 per vector of an eigenbasis of K {nd}; "
              f"the corner cell an eigenoperator at -2(g + g_z)N - 2ihN: {corner_ok}")
        assert leak == 0 and nd == 0 and corner_ok, name
    model['gy'] = model['gx'] + 1
    B, leak = qubit_block(model)
    print(f"  control, X and Y jumps at unequal rates: entries that leave the blocks {leak}")
    assert leak > 0
    print(f"\nall parts passed ({time.time() - t_start:.0f} s)")
