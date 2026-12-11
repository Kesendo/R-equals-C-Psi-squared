"""Sodium nuclei with an Ising coupling: the generator as a sum of one-bit problems.

n spin-3/2 nuclei, each on two qubits in Souza et al.'s labelling (|3/2>, |1/2>, |-1/2>, |-3/2> = |00>, |01>, |10>,
|11>, the first bit the high one), relax by the quadrupolar Redfield generator at infinite temperature (jumps T_2m at
the rates J0, J1, J1, J2, J2, per nucleus), with a Hamiltonian made of Z strings on one or two qubits: offsets,
quadrupolar splittings, Ising couplings I_z I_z on any graph. In the operator basis {I, Z, s+, s-} on every qubit the
generator keeps each qubit's coherence order, and on every block it is a Kronecker sum of 2 x 2 matrices, one for each
qubit in a population letter (I or Z): the qubit's two heights on the diagonal, and off it the conditional shift that
the qubits in a coherence letter it shares a Z term with put on it. Every eigenvalue is a constant of the block plus
one of two eigenvalues for each such qubit, at every n.

Part 1, exact: the jumps as Pauli dephasing (ZZ at 3J0/2, ZX and ZY at 3J1/2, XI and YI at 3J2/2) are the T_2m
dissipator of one nucleus, entry by entry in sympy.
Part 2, exact: the generator built term by term from those strings in the basis {I, Z, s+, s-} equals the Kronecker sum
entry by entry (Gaussian rationals, ==), at two and three nuclei, with a Z term on every pair of qubits and on every
qubit, rates per nucleus; the control (bit 2's heights without the dressing by bit 1) fails, and a Z string on three
qubits swaps two population letters at once. On every block the real part of the constant and the 2 x 2s' midpoints
add up to -s_B exactly, the ladder's centre.
Part 3, a second route: the dense generator built from spin matrices, with the physical Hamiltonian, against the closed
form of the spectrum, on the chain and the triangle of three nuclei; the control (the closed form without the couplings
between nuclei) misses by orders of magnitude more. (Bit 2's dressing swaps a 2 x 2's diagonal, which no spectrum sees;
Part 2 reads it.)
Part 4, the reach: the free induction decay as a product of one factor per qubit, against the dense propagation on the
chain and the triangle of three nuclei and the star of four (the control without the neighbours' factors misses), then
evaluated for a chain of a thousand.
Part 5, where it ends: the central-transition flip-flop, the equal-splitting truncation and the full flip-flop each move
at least two qubits in one entry (the count, over cells, reads one on the Ising generator,
whose jumps flip one qubit, so it can see a one-qubit move); the full coupling keeps the total
coherence order exactly and mixes the qubits' own orders.

  python simulations/sodium_ising_chain.py
"""
import itertools, time
from fractions import Fraction as Fr
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import linear_sum_assignment
import sympy as sy


class G:
    """A Gaussian rational, exact."""
    __slots__ = ('re', 'im')

    def __init__(self, re=0, im=0):
        self.re, self.im = Fr(re), Fr(im)

    def __add__(self, o):
        o = o if isinstance(o, G) else G(o)
        return G(self.re + o.re, self.im + o.im)
    __radd__ = __add__

    def __neg__(self):
        return G(-self.re, -self.im)

    def __mul__(self, o):
        o = o if isinstance(o, G) else G(o)
        return G(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    __rmul__ = __mul__

    def __eq__(self, o):
        o = o if isinstance(o, G) else G(o)
        return self.re == o.re and self.im == o.im

    def __bool__(self):
        return self.re != 0 or self.im != 0


I_ = G(0, 1)
PAULI = {'I': np.eye(2, dtype=complex), 'X': np.array([[0, 1], [1, 0]], complex),
         'Y': np.array([[0, -1j], [1j, 0]]), 'Z': np.diag([1, -1]).astype(complex)}
ONE = [np.eye(2, dtype=complex), np.diag([1, -1]).astype(complex),            # I, Z, s+ = |0><1|, s- = |1><0|
       np.array([[0, 1], [0, 0]], complex), np.array([[0, 0], [1, 0]], complex)]


def decompose(M):
    """A 2 x 2 with dyadic Gaussian entries on I, Z, s+, s-, exactly."""
    a, b, c, d = M[0, 0], M[0, 1], M[1, 0], M[1, 1]
    co = [(a + d) / 2, (a - d) / 2, b, c]
    return {k: G(Fr(x.real), Fr(x.imag)) for k, x in enumerate(co) if x != 0}


def single(M):
    terms = decompose(M)
    assert len(terms) == 1, "not a single basis element"
    return next(iter(terms.items()))


SAND = {P: [single(PAULI[P] @ ONE[b] @ PAULI[P]) for b in range(4)] for P in 'IXYZ'}
LEFTZ = [single(PAULI['Z'] @ ONE[b]) for b in range(4)]
RIGHTZ = [single(ONE[b] @ PAULI['Z']) for b in range(4)]
SIGN = {2: 1, 3: -1}                       # Z s+ = s+, Z s- = -s-
JUMPS = (('ZZ', 0), ('ZX', 1), ('ZY', 1), ('XI', 2), ('YI', 2))   # the Pauli strings and which density they carry


def build_exact(n, rates, alpha, beta, zstrings=None):
    """The generator on the basis {I, Z, s+, s-} of 2n qubits, term by term: {label: {image label: coefficient}}."""
    L = {}
    for t in itertools.product(range(4), repeat=2 * n):
        out = {}

        def add(lbl, c):
            out[lbl] = out.get(lbl, G()) + c
        for k in range(n):
            for s, which in JUMPS:
                r = Fr(3, 2) * rates[k][which]
                new, coef = list(t), G(r)
                for bit, P in zip((2 * k, 2 * k + 1), s):
                    new[bit], c2 = SAND[P][t[bit]]
                    coef = coef * c2
                add(tuple(new), coef)
                add(t, G(-r))
        for a, al in alpha.items():                      # -i alpha [Z_a, .]
            for table, sgn in ((LEFTZ, 1), (RIGHTZ, -1)):
                new = list(t); new[a], c2 = table[t[a]]
                add(tuple(new), (-I_) * G(sgn * al) * c2)
        for (a, b), be in beta.items():                  # -i beta [Z_a Z_b, .]
            for table, sgn in ((LEFTZ, 1), (RIGHTZ, -1)):
                new = list(t); new[a], ca = table[t[a]]; new[b], cb = table[t[b]]
                add(tuple(new), (-I_) * G(sgn * be) * ca * cb)
        for bits, ga in (zstrings or {}).items():        # -i gamma [Z_S, .] for a longer Z string
            for table, sgn in ((LEFTZ, 1), (RIGHTZ, -1)):
                new, coef = list(t), (-I_) * G(sgn * ga)
                for a in bits:
                    new[a], ca = table[t[a]]; coef = coef * ca
                add(tuple(new), coef)
        L[t] = {k: v for k, v in out.items() if v}
    return L


def heights(n, rates, t, dressed=True):
    """The block's constant height and, for each qubit in a population letter, its heights on I and on Z."""
    const, h = Fr(0), {}
    for k in range(n):
        b1, b2 = 2 * k, 2 * k + 1
        J0, J1, J2 = (rates[k][i] for i in range(3))
        c1, c2 = t[b1] >= 2, t[b2] >= 2
        if not c1 and not c2:
            h[b1], h[b2] = (0, 6 * J2), (0, 6 * J1)
        elif not c1:
            const += 3 * J0 + 3 * J1; h[b1] = (0, 6 * J2)
        elif not c2:
            const += 3 * J0 + 3 * J2; h[b2] = (6 * J1, 0) if dressed else (0, 6 * J1)
        else:
            const += 3 * J1 + 3 * J2
    return const, h


def predicted(n, rates, alpha, beta, t, dressed=True):
    """The Kronecker-sum form for label t: its diagonal entry and its moves (qubit, coefficient)."""
    const, h = heights(n, rates, t, dressed)
    diag = G(-const)
    for a, al in alpha.items():
        if t[a] >= 2:
            diag = diag + (-I_) * G(2 * al * SIGN[t[a]])
    for b, (hI, hZ) in h.items():
        diag = diag + G(-(hI if t[b] == 0 else hZ))
    shift = {}
    for (a, b), be in beta.items():
        if (t[a] >= 2) != (t[b] >= 2):
            coh, pop = (a, b) if t[a] >= 2 else (b, a)
            shift[pop] = shift.get(pop, Fr(0)) + 2 * be * SIGN[t[coh]]
    return diag, {b: (-I_) * G(f) for b, f in shift.items() if f}, const, h


def predicted_matrix(n, rates, alpha, beta, dressed=True):
    P = {}
    for t in itertools.product(range(4), repeat=2 * n):
        diag, moves, _, _ = predicted(n, rates, alpha, beta, t, dressed)
        row = {t: diag} if diag else {}
        for b, c in moves.items():
            t2 = list(t); t2[b] = 1 - t2[b]
            row[tuple(t2)] = row.get(tuple(t2), G()) + c
        P[t] = row
    return P


def differ(A, B):
    return sum(1 for t in A for k in set(A[t]) | set(B[t]) if not (A[t].get(k, G()) == B[t].get(k, G())))


# --- spin matrices for the second route
m_ = np.array([1.5, 0.5, -0.5, -1.5]); IZ1 = np.diag(m_)
IP1 = np.zeros((4, 4))
for k_ in range(1, 4):
    IP1[k_ - 1, k_] = np.sqrt(3.75 - m_[k_] * (m_[k_] + 1))
IM1 = IP1.T
T2 = {0: (3 * IZ1 @ IZ1 - 3.75 * np.eye(4)) / np.sqrt(6), 1: -(IZ1 @ IP1 + IP1 @ IZ1) / 2,
      -1: (IZ1 @ IM1 + IM1 @ IZ1) / 2, 2: IP1 @ IP1 / 2, -2: IM1 @ IM1 / 2}


def physical(n, edges, rng):
    """Random physical parameters (floats): offsets, splittings, Ising couplings, densities per nucleus."""
    om, q = rng.uniform(-1, 1, n), rng.uniform(.3, 2, n)
    d = rng.uniform(.3, 1.5, len(edges))
    rates = [{0: rng.uniform(.2, 1), 1: rng.uniform(.2, 1), 2: rng.uniform(.2, 1)} for _ in range(n)]
    alpha, beta = {}, {}
    for k in range(n):
        alpha[2 * k] = alpha.get(2 * k, 0) + om[k]; alpha[2 * k + 1] = alpha.get(2 * k + 1, 0) + om[k] / 2
        beta[(2 * k, 2 * k + 1)] = q[k]                                  # q (I_z^2 - 5/4) = q ZZ
    for e, (k, l) in enumerate(edges):                                     # d I_z^k I_z^l
        for a, wa in ((2 * k, 1), (2 * k + 1, .5)):
            for b, wb in ((2 * l, 1), (2 * l + 1, .5)):
                beta[(a, b)] = beta.get((a, b), 0) + d[e] * wa * wb
    return om, q, d, rates, alpha, beta


def dense_generator(n, edges, om, q, d, rates):
    dim = 4 ** n

    def emb(A, k):
        return sp.kron(sp.kron(sp.identity(4 ** k), sp.csr_matrix(A)), sp.identity(4 ** (n - k - 1)), format='csr')
    H = sum(om[k] * emb(IZ1, k) + q[k] * emb(IZ1 @ IZ1 - 1.25 * np.eye(4), k) for k in range(n))
    H = H + sum(d[e] * emb(IZ1, k) @ emb(IZ1, l) for e, (k, l) in enumerate(edges))
    Id = sp.identity(dim, format='csr')
    L = -1j * (sp.kron(H, Id) - sp.kron(Id, H.T))
    for k in range(n):
        for mm, A in T2.items():
            Ak = emb(A, k); AdA = Ak.conj().T @ Ak
            L = L + rates[k][abs(mm)] * (sp.kron(Ak, Ak.conj()) - 0.5 * sp.kron(AdA, Id) - 0.5 * sp.kron(Id, AdA.T))
    return L.tocsr()


def closed_spectrum(n, rates, alpha, beta, dressed=True):
    vals = []
    for v in itertools.product((0, 2, 3), repeat=2 * n):
        diag, moves, const, h = predicted(n, rates, alpha, beta, v, dressed)
        base = complex(float(diag.re), float(diag.im)) + sum(float(hI) for hI, _ in h.values())
        out = [base]
        for b in sorted(h):
            c = moves.get(b, G())
            cf = complex(float(c.re), float(c.im))
            mu = np.linalg.eigvals(np.array([[-float(h[b][0]), cf], [cf, -float(h[b][1])]]))
            out = [x + y for x in out for y in mu]
        vals += out
    return np.array(vals)


def phi(c, hZ, t):
    """The (I, I) entry of exp(t [[0, c], [c, -hZ]]), a qubit with heights 0 and hZ under the conditional shift c."""
    M = np.array([[0, c], [c, -hZ]], complex)
    w, V = np.linalg.eig(M)
    return (V @ np.diag(np.exp(w * t)) @ np.linalg.inv(V))[0, 0]


def fid_product(n, edges, om, q, d, rates, t):
    """Tr(I_-,tot e^{tL} I_+,tot) / Tr(I_-,tot I_+,tot) as a product of one factor per qubit."""
    nbr = {k: [] for k in range(n)}
    for e, (k, l) in enumerate(edges):
        nbr[k].append(e); nbr[l].append(e)
    total = 0j
    for k in range(n):
        J0, J1, J2 = rates[k][0], rates[k][1], rates[k][2]
        env = 1 + 0j
        for e in nbr[k]:
            j = edges[e][1] if edges[e][0] == k else edges[e][0]
            env *= phi(-1j * d[e], 6 * rates[j][2], t) * phi(-1j * d[e] / 2, 6 * rates[j][1], t)   # shifts d and d/2
        sat = 6 * np.exp((-3 * (J0 + J1) - 1j * om[k]) * t) * phi(-2j * q[k], 6 * J2, t)
        cen = 4 * np.exp((-3 * (J1 + J2) - 1j * om[k]) * t)
        total += (sat + cen) * env
    return total / (10 * n)


if __name__ == '__main__':
    print("Part 1. One nucleus: the T_2m dissipator against Pauli dephasing by ZZ, ZX, ZY, XI, YI, exactly")
    J0s, J1s, J2s = sy.symbols('J0 J1 J2', positive=True)
    mz = [sy.Rational(3, 2), sy.Rational(1, 2), -sy.Rational(1, 2), -sy.Rational(3, 2)]
    Izs = sy.diag(*mz); Ips = sy.zeros(4)
    for k in range(1, 4):
        Ips[k - 1, k] = sy.sqrt(sy.Rational(15, 4) - mz[k] * (mz[k] + 1))
    Ims = Ips.T
    Ts = {0: (3 * Izs ** 2 - sy.Rational(15, 4) * sy.eye(4)) / sy.sqrt(6), 1: -(Izs * Ips + Ips * Izs) / 2,
          -1: (Izs * Ims + Ims * Izs) / 2, 2: Ips ** 2 / 2, -2: Ims ** 2 / 2}
    Js = {0: J0s, 1: J1s, 2: J2s}
    Ps = {c: sy.Matrix(PAULI[c].real.astype(int)) + sy.I * sy.Matrix(PAULI[c].imag.astype(int)) for c in 'IXYZ'}
    bad = 0
    for i in range(4):
        for j in range(4):
            E = sy.zeros(4); E[i, j] = 1
            DT = sum((Js[abs(q_)] * (A * E * A.H - (A.H * A * E + E * A.H * A) / 2) for q_, A in Ts.items()), sy.zeros(4))
            DP = sum((sy.Rational(3, 2) * Js[w] * (sy.kronecker_product(Ps[s[0]], Ps[s[1]]) * E
                      * sy.kronecker_product(Ps[s[0]], Ps[s[1]]) - E) for s, w in JUMPS), sy.zeros(4))
            bad += sum(1 for x in (DT - DP) if sy.simplify(x) != 0)
    print(f"  entries that differ over the 16 cells: {bad}")
    assert bad == 0, "the Pauli form is not the T_2m dissipator"

    print("\nPart 2. The generator term by term against the Kronecker sum of 2 x 2s, exactly (Gaussian rationals)")
    rng = np.random.default_rng(5)
    fr = lambda: Fr(int(rng.integers(1, 30)), int(rng.integers(1, 12)))
    sfr = lambda: Fr(int(rng.integers(-30, 31)), int(rng.integers(1, 12)))
    for n in (2, 3):
        rates = [{0: fr(), 1: fr(), 2: fr()} for _ in range(n)]
        alpha = {a: sfr() for a in range(2 * n)}
        beta = {(a, b): sfr() for a in range(2 * n) for b in range(a + 1, 2 * n)}   # a Z term on every pair
        t0 = time.time()
        Lx = build_exact(n, rates, alpha, beta)
        if n == 2:
            rates2, alpha2, beta2 = rates, alpha, beta
        nd = differ(Lx, predicted_matrix(n, rates, alpha, beta))
        nc = differ(Lx, predicted_matrix(n, rates, alpha, beta, dressed=False))
        print(f"  n = {n}: {len(Lx)} labels, entries that differ: {nd}; control without the dressing: {nc}"
              f" ({time.time() - t0:.0f} s)")
        assert nd == 0 and nc > 0, "the generator is not the Kronecker sum as read, or the control cannot fail"
        centre_miss = 0
        for v in itertools.product((0, 2, 3), repeat=2 * n):
            const, h = heights(n, rates, v)
            sB = sum(3 * (rates[k][1] + rates[k][2]) for k in range(n)) + \
                sum(3 * rates[k][0] for k in range(n) if (v[2 * k] >= 2) != (v[2 * k + 1] >= 2))
            if -const - sum(Fr(hI + hZ, 2) for hI, hZ in h.values()) != -sB:
                centre_miss += 1
        print(f"  blocks whose real constant plus 2 x 2 midpoints is not -s_B: {centre_miss} of {3 ** (2 * n)}")
        assert centre_miss == 0, "a block whose centre is not the ladder's"
    Lz = build_exact(2, rates2, alpha2, beta2, zstrings={(0, 2, 3): Fr(5, 3)})
    two = sum(1 for t, row in Lz.items() for u in row if sum(1 for i in range(4) if u[i] != t[i]) >= 2)
    nz = differ(Lz, predicted_matrix(2, rates2, alpha2, beta2))
    print(f"  n = 2 with a Z string on three qubits (Z0 Z2 Z3) added: entries that differ {nz}, entries that change two"
          f" letters at once {two}")
    assert two > 0, "a Z string on three qubits that keeps the one-qubit form"

    print("\nPart 3. The dense generator from spin matrices against the closed form of its spectrum (three nuclei)")
    for name, edges in (('chain', [(0, 1), (1, 2)]), ('triangle', [(0, 1), (1, 2), (0, 2)])):
        om, q, d, rates, alpha, beta = physical(3, edges, np.random.default_rng(11))
        Ld = dense_generator(3, edges, om, q, d, rates).toarray()
        dense = np.linalg.eigvals(Ld)
        rq = [{i: Fr(r[i]) for i in r} for r in rates]
        aq, bq = {a: Fr(v) for a, v in alpha.items()}, {k: Fr(v) for k, v in beta.items()}
        within = {k: v for k, v in bq.items() if k[0] // 2 == k[1] // 2}      # the control: no coupling between nuclei
        dists = []
        for bb in (bq, within):
            cl = closed_spectrum(3, rq, aq, bb)
            C = np.abs(cl[:, None] - dense[None, :]); r_, c_ = linear_sum_assignment(C)
            dists.append(C[r_, c_].max())
        match, control = dists
        scale = np.abs(dense).max()
        print(f"  {name:8s}: 4096 eigenvalues, largest distance {match:.1e} (largest |eigenvalue| {scale:.1f});"
              f" control without the couplings between nuclei {control:.1e}")
        assert match < 1e-9 * scale and control > 1e-2 * scale, "the closed spectrum does not meet the dense one as read"

    print("\nPart 4. The free induction decay Tr(I_- e^{tL} I_+) / Tr(I_- I_+), one factor per qubit")

    def fid_dense(n, edges, om, q, d, rates, times):
        Ls = dense_generator(n, edges, om, q, d, rates)
        def emb1(A, k):
            return np.kron(np.kron(np.eye(4 ** k), A), np.eye(4 ** (n - k - 1)))
        Ipt = sum(emb1(IP1, k) for k in range(n)); Imt = Ipt.T
        vecs = expm_multiply(Ls, Ipt.reshape(-1), start=times[0], stop=times[-1], num=len(times), endpoint=True)
        dim = 4 ** n
        return [np.trace(Imt @ v.reshape(dim, dim)) / np.trace(Imt @ Ipt) for v in vecs]
    times = np.linspace(0, 3, 7)
    for name, n, edges, seed in (('chain of three', 3, [(0, 1), (1, 2)], 3), ('triangle', 3, [(0, 1), (1, 2), (0, 2)], 6),
                                 ('star of four', 4, [(0, 1), (0, 2), (0, 3)], 8)):
        om, q, d, rates, alpha, beta = physical(n, edges, np.random.default_rng(seed))
        fd = fid_dense(n, edges, om, q, d, rates, times)
        miss = max(abs(a - fid_product(n, edges, om, q, d, rates, t)) for a, t in zip(fd, times))
        ctrl = max(abs(a - fid_product(n, [], om, q, d, rates, t)) for a, t in zip(fd, times))   # no neighbours
        print(f"  {name:14s}: product against the dense propagation, t = 0 to 3, largest difference {miss:.1e};"
              f" control without the neighbours' factors {ctrl:.1e}")
        assert miss < 1e-10 and ctrl > 1e-3, "the product form misses the propagated decay, or its control cannot fail"
    nbig = 1000
    edges = [(k, k + 1) for k in range(nbig - 1)]
    om, q, d, rates, _, _ = physical(nbig, edges, np.random.default_rng(4))
    t0 = time.time()
    vals = [fid_product(nbig, edges, om, q, d, rates, t) for t in (0.0, 0.5, 1.0, 2.0)]
    print(f"  evaluated for a chain of {nbig} nuclei (generator dimension 16^{nbig}): |F| at t = 0, 0.5, 1, 2: "
          + ', '.join(f"{abs(x):.4f}" for x in vals) + f", {time.time() - t0:.2f} s")

    print("\nPart 5. Where it ends: flip-flops between two nuclei")
    om, q, d, rates, alpha, beta = physical(2, [(0, 1)], np.random.default_rng(2))
    base = dense_generator(2, [(0, 1)], om, q, d, rates).toarray()
    def emb2(A, k):
        return np.kron(np.kron(np.eye(4 ** k), A), np.eye(4 ** (2 - k - 1)))
    Ix1, Iy1 = (IP1 + IM1) / 2, (IP1 - IM1) / 2j
    Ixc = np.zeros((4, 4)); Ixc[1, 2] = Ixc[2, 1] = 1                     # the central transition's part of I_x
    Iyc = np.zeros((4, 4), complex); Iyc[1, 2], Iyc[2, 1] = -1j, 1j
    full = -d[0] * (emb2(Ix1, 0) @ emb2(Ix1, 1) + emb2(Iy1, 0) @ emb2(Iy1, 1))
    central = -d[0] * (emb2(Ixc, 0) @ emb2(Ixc, 1) + emb2(Iyc, 0) @ emb2(Iyc, 1))
    split = np.diag(np.diag(emb2(IZ1 @ IZ1, 0) + emb2(IZ1 @ IZ1, 1)))    # equal splittings: keep each energy shell
    shells = np.unique(np.round(np.diag(split).real, 9))
    trunc = sum(np.diag((np.abs(np.diag(split).real - e) < 1e-9).astype(float)) @ full @
                np.diag((np.abs(np.diag(split).real - e) < 1e-9).astype(float)) for e in shells)
    cells = [(x, y) for x in range(16) for y in range(16)]
    moved = lambda c1, c2: sum(1 for i in range(4) if (((c1[0] >> (3 - i)) & 1), ((c1[1] >> (3 - i)) & 1))
                               != (((c2[0] >> (3 - i)) & 1), ((c2[1] >> (3 - i)) & 1)))
    ising_counts = sorted({moved(cells[a], cells[b]) for a, b in zip(*np.nonzero(np.abs(base) > 1e-12)) if a != b})
    print(f"  the count on the Ising generator itself, whose jumps flip one qubit: qubits moved in one entry {ising_counts}")
    assert ising_counts == [1], "the count does not see a one-qubit move"
    for name, Hff in (('central-transition flip-flop', central), ('equal-splitting truncation', trunc),
                      ('full flip-flop', full)):
        LH = -1j * (np.kron(Hff, np.eye(16)) - np.kron(np.eye(16), Hff.T))
        counts = sorted({moved(cells[a], cells[b]) for a, b in zip(*np.nonzero(np.abs(LH) > 1e-12)) if a != b})
        print(f"  {name:28s}: qubits moved in one entry {counts}")
        assert counts and min(counts) >= 2, "a flip-flop entry that moves a single qubit"
    # the secular dipolar coupling 2d I_z I_z - d(I_x I_x + I_y I_y): base holds d I_z I_z, full the flip-flop
    Hdip = full + d[0] * emb2(IZ1, 0) @ emb2(IZ1, 1)
    Lff = base - 1j * (np.kron(Hdip, np.eye(16)) - np.kron(np.eye(16), Hdip.T))
    mm = lambda x: m_[x >> 2] + m_[x & 3]
    bitorder = lambda c: tuple(((c[0] >> (3 - i)) & 1) - ((c[1] >> (3 - i)) & 1) for i in range(4))
    across_total = [Lff[b, a] for a in range(256) for b in range(256)
                    if mm(cells[a][0]) - mm(cells[a][1]) != mm(cells[b][0]) - mm(cells[b][1])]
    across_bits = max(abs(Lff[b, a]) for a in range(256) for b in range(256) if bitorder(cells[a]) != bitorder(cells[b]))
    print(f"  full coupling: entries between different total orders all exactly zero: {all(x == 0 for x in across_total)};"
          f" largest entry between different orders of the qubits {across_bits:.2f}")
    assert all(x == 0 for x in across_total) and across_bits > 0.1, "the full coupling keeps orders otherwise than read"
