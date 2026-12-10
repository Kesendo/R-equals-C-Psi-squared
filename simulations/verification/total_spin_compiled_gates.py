"""The total spin as a check: noise inside the compiled gates.

A brickwork ring of n qubits (layer 1 the bonds (0,1), (2,3), ...; layer 2 the bonds (1,2), ..., (n-1,0)), each
bond exp(-i theta (XX + YY + ZZ)), theta = 0.25, no field, compiled by Qiskit (optimization level 1) into native
rzz, sx and rz: three factors, each an rzz between single-qubit basis changes. The programmed light is Z dephasing
that keeps e^(-l) of every transverse letter per step, one layer at the end of the step. Durations assumed: 68 ns
per rzz, 32 ns per sx, rz virtual (0 ns); one step takes 600 ns.

Part 1, T1 inside the compiled bond. Amplitude damping p = duration / T1 on each qubit after each native gate it
takes (T1 = 200 us); as a control, pure dephasing in its place (T_phi = 200 us). One full step read exactly as a map on the operators (Heisenberg picture), applied to the sums
X_tot, Y_tot and decomposed by least squares on (X_tot, Y_tot, Z_tot, 1): the coefficients, the constant term, and
the residual relative to the norm of the image (the page's measure). Then the zero-sum start |+>, |-> on alternate
sites, whose sums the law puts at zero for every error that keeps the form and adds no constant term.

Part 2, the start and its negation. From |+>, |+i> on alternate sites and from its image under Z^n (|->, |-i>),
twelve steps exactly as a density matrix, at light l = 0 and l = 0.1 per step, with T1 inside the compiled bond.
The even part (S+ + S-)/2 is what the circuit feeds into the sums from the part of the start that Z^n conjugation
keeps; half the difference (S+ - S-)/2 holds none of it. Read as a dose response: a fit of
A e^(-lambda k) (cos(w k + f), sin(w k + f)) to steps 0, 2, ..., 12 for each light, and the difference of the two
fitted lambdas against 0.1.

Part 3, static ZZ crosstalk. zeta (kHz) on every ring bond, H = (2 pi zeta 1e-3 / 4) Z_a Z_b rad/us. Once as one
layer of the step's whole angle at the end of the step, once timed through the step moment by moment (the sx
moments and the rzz moments of every bond of the layer, ZZ on every ring bond in each). Read as in part 1, the
residual off (X_tot, Y_tot, Z_tot, 1), and as the dose response of part 2 from |+>, |+i>; and the timed crosstalk on
the bonds gated in each layer alone and on the others alone. The crosstalk of an sx moment acts after the sx, a
lump in the frame of the rzz that follows, not spread through the pulse.

Part 4, the step whole. At light 0, the one-step map on (X_tot, Y_tot, Z_tot, 1) under T1 and under pure dephasing
(200 us each), per site, at theta 0.1, 0.25 and 0.4 (n = 4) and at n = 4, 6, 8 (theta 0.25): the constant, the three
diagonal entries, the symmetric and the antisymmetric off-diagonal parts, and each row's residual. T1 from the
frames alone (n = 4, light 0), for each of the six orders in which the three terms can be handed to the transpiler
(theta 0.25): the pair sums carried through the compiled bond and read after each timed gate on each qubit it takes,
the time each sits on Z at that qubit and the time it is off the identity there, and the first order of the damping
split into its heights and its arrow I -> Z. The heights cost half the time on Z plus half the time off the
identity; with every rz a multiple of pi/2 and the same single-qubit gates on both qubits, the carried pair turns
XX, YY, ZZ give the three pair sums three different characters, so the heights give nothing off the diagonal and the
arrow nothing on it, both printed and asserted gate by gate (the conditions asserted for each compile; between the
two qubits' gates of a moment damping on one qubit commutes with a gate on the other and with an rz on its own).
Against the exact map on all nine entries, the gap falling as 1/T1^2 (T1 = 0.2, 0.63, 2 ms, the change per half
decade falling by sqrt 10, the next order), the exact diagonal entries with their spread and the eigenvalues of the 3 x 3 part,
whether the frames and the exact map agree on which orders give one diagonal entry for all three sums, and the exact
symmetric part per order; for XYZ the constants from the arrow's identity component and the off-diagonal entries
from the arrow and from the heights beside the exact ones, and the diagonal under pure dephasing from the same
frames (a transverse letter decays, a Z does not); the frames of XYZ at theta 0.1 and 0.4; and the couplings of
the pair sums against the forms the windows give (each sum two-site only between the two rzz that mix it), with their
signs, for the six orders at three theta and four pairs of durations, and gate by gate where the arrow couples them;
and, from the same windows, the weights on Z and off the identity at each timed gate and the times per bond; the
couplings' signs against the letters' rule, every frame's letter on +Z, and the sx count on each qubit against the
letter changes on Z, at five theta; the constants from the same windows; and loss against gain (sigma+), and
loss and gain at half the rate each as one channel, at T1 200 us and 2 ms. The damping is p =
duration/T1 per gate, lumped after the gate, and the readings belong to that placement; beside it, for XYZ at theta
0.25, n = 4, T1 200 us and light 0, the exact map with T1 placed before each gate and after each of 64 equal slices of
it (a constant generator through each gate). The even part
of a start under Z^n (half the sum of the start and its image), n = 4, T1 200 us, light 0 and 0.1, twelve steps
exactly, against the projected map fed by <Z_tot> alone, for named and random starts, and the map with its off-
diagonal entries set to zero. Two arms, light 0.1 against light 0, from the maximally mixed start (n = 4): the ratio
of the sums X, exact and from the map, with T1 at 100 and 200 us and with pure dephasing of 200 and 50 us added, the
ratio from the constant on X_tot and the diagonal entry alone, and the variance of the sum X and <Z_tot> after twelve
steps; the
light is one layer at the end of the step, so it multiplies the X and Y rows, constants included, by exactly
e^(-0.1), and leaves Z_tot alone.

Runs in about half a minute. Needs Qiskit (the transpiler only)."""
import numpy as np
import scipy.linalg as sla
from scipy.optimize import least_squares
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Operator

THETA = 0.25
D2Q, D1Q = 68e-9, 32e-9
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2, dtype=complex)
ZZ = np.kron(Z, Z)


def compiled_bond(order='XYZ', theta=None):
    """The compiled bond as (name, qubits, matrix) with kron(first, second) ordering; checked against the exact bond.
    order: the order in which the three terms are handed to the transpiler; theta defaults to THETA."""
    theta = THETA if theta is None else theta
    key = (order, theta)
    if key in _BONDS:
        return _BONDS[key]
    qc = QuantumCircuit(2)
    for c in order:
        getattr(qc, 'r' + 2 * c.lower())(2 * theta, 0, 1)
    t = transpile(qc, basis_gates=['rzz', 'sx', 'rz', 'x'], optimization_level=1, seed_transpiler=1)
    ops = []
    for ins in t.data:
        qs = [t.find_bit(q).index for q in ins.qubits]
        M = Operator(ins.operation).data
        if len(qs) == 2:
            M = M.reshape(2, 2, 2, 2).transpose(1, 0, 3, 2).reshape(4, 4)
        ops.append((ins.operation.name, qs, M))
    U = np.eye(4, dtype=complex)
    for name, qs, M in ops:
        if len(qs) == 2:
            G = M if qs == [0, 1] else M.reshape(2, 2, 2, 2).transpose(1, 0, 3, 2).reshape(4, 4)
        else:
            G = np.kron(M, I2) if qs[0] == 0 else np.kron(I2, M)
        U = G @ U
    T = sla.expm(-1j * theta * (np.kron(X, X) + np.kron(Y, Y) + ZZ))
    ph = np.vdot(T.reshape(-1), U.reshape(-1)); ph /= abs(ph)
    assert np.abs(U - ph * T).max() < 1e-12, "the compiled bond is not the bond"
    if order == 'XYZ':
        names = [o[0] for o in ops if o[0] != 'rz']
        assert names == ['sx', 'sx', 'rzz'] * 3, f"another compilation than the one read on the page: {names}"
    _BONDS[key] = ops
    return ops


_BONDS = {}


def duration(name, qs):
    return 0.0 if name == 'rz' else (D2Q if len(qs) == 2 else D1Q)


def moments(bond):
    """The compiled bond grouped into moments (start, duration) -> ops, as the ASAP schedule runs it."""
    t = [0.0, 0.0]; slots = {}
    for name, qs, M in bond:
        d = duration(name, qs); s = max(t[q] for q in qs)
        slots.setdefault((s, d), []).append((name, qs, M))
        for q in qs:
            t[q] = s + d
    return sorted(slots.items())


def amp(p):
    return [np.array([[1, 0], [0, np.sqrt(1 - p)]], complex), np.array([[0, np.sqrt(p)], [0, 0]], complex)]


def gain(p):
    """The mirror of amp: |0> pumped to |1> with probability p (sigma+ in place of sigma-)."""
    return [np.array([[np.sqrt(1 - p), 0], [0, 1]], complex), np.array([[0, 0], [np.sqrt(p), 0]], complex)]


def loss_and_gain(p):
    """Loss and gain at equal rates p/2 as one channel, half amp(p) and half gain(p): no arrow."""
    return [K / np.sqrt(2) for K in amp(p) + gain(p)]


def light(ell):
    pp = (1 - np.exp(-ell)) / 2
    return [np.sqrt(1 - pp) * I2, np.sqrt(pp) * Z]


def dephase(p):
    return [np.sqrt(1 - p) * I2, np.sqrt(p) * Z]


def step(n, ell, T1=None, zeta=0.0, timed=False, Tphi=None, bonds='all', order='XYZ', theta=None, place='after', Tup=None, Tmix=None):
    """One step as a list of ('U', matrix, qubits) and ('K', kraus list, qubits), in time order. T1 (or Tphi, pure
    dephasing) acts on each qubit after each timed gate it takes (place 'after'), before it ('before'), or, with place
    an integer m, after each of m equal slices of the gate (the m-th root of its matrix); timed crosstalk acts after each moment's gates, on
    every ring bond, or only on the bonds gated in that layer ('gated') or only on the others ('idle'). Tup is a gain at
    the same places (sigma+, after the loss where both act); Tmix is loss and gain at half the rate each as one channel."""
    bond = compiled_bond(order, theta); mom = moments(bond)
    rate = 2 * np.pi * zeta * 1e-3 / 4 * 1e6
    layers = [[(k, k + 1) for k in range(0, n, 2)], [(k, (k + 1) % n) for k in range(1, n, 2)]]
    ring = [(k, (k + 1) % n) for k in range(n)]
    ops = []; total = 0.0
    for L in layers:
        for (s, d), group in mom:
            for b in L:
                for name, qs, M in group:
                    gq = [b[q] for q in qs]
                    m = place if isinstance(place, int) and d > 0 else 1
                    G = M if m == 1 else sla.expm(sla.logm(M) / m)
                    noise = []
                    if T1 is not None and d > 0:
                        noise += [('K', amp(d / m / T1), [q]) for q in gq]
                    if Tup is not None and d > 0:
                        noise += [('K', gain(d / m / Tup), [q]) for q in gq]
                    if Tmix is not None and d > 0:
                        noise += [('K', loss_and_gain(d / m / Tmix), [q]) for q in gq]
                    if Tphi is not None and d > 0:
                        noise += [('K', dephase((1 - np.exp(-d / m / Tphi)) / 2), [q]) for q in gq]
                    for _ in range(m):
                        ops += (noise if place == 'before' else []) + [('U', G, gq)] + ([] if place == 'before' else noise)
            total += d
            if zeta and timed and d > 0:
                ops += [('U', sla.expm(-1j * rate * d * ZZ), list(e)) for e in ring
                        if bonds == 'all' or (bonds == 'gated') == (e in L)]
    if zeta and not timed:
        ops += [('U', sla.expm(-1j * rate * total * ZZ), list(e)) for e in ring]
    ops += [('K', light(ell), [k]) for k in range(n)]
    return ops


class Tensor:
    """An operator on n qubits as a tensor (out_0..out_{n-1}, in_0..in_{n-1})."""
    def __init__(self, n, M):
        self.n = n; self.T = M.reshape((2,) * (2 * n))

    def sandwich(self, A, B, qs):
        """T -> A T B on the qubits qs (A, B on len(qs) qubits)."""
        n, k = self.n, len(qs)
        At = A.reshape((2,) * (2 * k)); Bt = B.reshape((2,) * (2 * k))
        self.T = np.moveaxis(np.tensordot(At, self.T, axes=(list(range(k, 2 * k)), list(qs))), list(range(k)), list(qs))
        inn = [n + q for q in qs]
        self.T = np.moveaxis(np.tensordot(self.T, Bt, axes=(inn, list(range(k)))), list(range(2 * n - k, 2 * n)), inn)

    def matrix(self):
        return self.T.reshape(2 ** self.n, 2 ** self.n)


def apply_adjoint(O, ops):
    """Heisenberg picture: O -> E^dagger(O) for the step, walked backward."""
    for kind, A, qs in reversed(ops):
        if kind == 'U':
            O.sandwich(A.conj().T, A, qs)
        else:
            T0 = O.T; acc = 0
            for K in A:
                O.T = T0.copy(); O.sandwich(K.conj().T, K, qs); acc = acc + O.T
            O.T = acc


def apply_forward(R, ops):
    """Schroedinger picture: rho -> E(rho) for the step."""
    for kind, A, qs in ops:
        if kind == 'U':
            R.sandwich(A, A.conj().T, qs)
        else:
            T0 = R.T; acc = 0
            for K in A:
                R.T = T0.copy(); R.sandwich(K, K.conj().T, qs); acc = acc + R.T
            R.T = acc


def total(n, P):
    return sum(np.kron(np.kron(np.eye(2 ** k), P), np.eye(2 ** (n - k - 1))) for k in range(n))


def one_step_map(n, ops):
    """Coefficients of E^dagger(X_tot) on (X_tot, Y_tot, Z_tot, 1) and the relative residual, for X_tot and Y_tot."""
    B = [total(n, X), total(n, Y), total(n, Z), np.eye(2 ** n, dtype=complex)]
    out = {}
    for lab, O0 in (('X', B[0]), ('Y', B[1])):
        O = Tensor(n, O0.copy()); apply_adjoint(O, ops); M = O.matrix()
        c = [np.real(np.vdot(b, M) / np.vdot(b, b)) for b in B]
        R = M - sum(ci * b for ci, b in zip(c, B))
        out[lab] = (c, np.linalg.norm(R) / np.linalg.norm(M))
    return out


def product_start(n, a, b):
    psi = np.array([1.0 + 0j])
    for k in range(n):
        psi = np.kron(psi, a if k % 2 == 0 else b)
    return np.outer(psi, psi.conj())


def sums(n, ops, rho0, steps=12, read=range(0, 13, 2)):
    XT, YT = total(n, X), total(n, Y)
    R = Tensor(n, rho0.copy()); out = []
    for st in range(steps + 1):
        if st in read:
            M = R.matrix(); out.append((np.real(np.trace(XT @ M)), np.real(np.trace(YT @ M))))
        if st == steps:
            break
        apply_forward(R, ops)
    return np.array(out)


def fit_rate(S, read=np.arange(0, 13, 2.0)):
    def res(p):
        A, lam, w, f = p
        return np.concatenate([S[:, 0] - A * np.exp(-lam * read) * np.cos(w * read + f),
                               S[:, 1] - A * np.exp(-lam * read) * np.sin(w * read + f)])
    A0 = np.hypot(*S[0]); f0 = np.arctan2(S[0, 1], S[0, 0])
    best = min((least_squares(res, [A0, l0, w0, f0], xtol=1e-14, ftol=1e-14)
                for l0 in (0.01, 0.1) for w0 in (-0.2, 0.0, 0.2)), key=lambda r: r.cost)
    return best.x[1]


def affine_map(n, ops):
    """E^dagger(X_tot), E^dagger(Y_tot), E^dagger(Z_tot) projected on (X_tot, Y_tot, Z_tot, 1): the 3 x 4 matrix of
    coefficients and each row's residual relative to the norm of its image."""
    B = [total(n, X), total(n, Y), total(n, Z), np.eye(2 ** n, dtype=complex)]
    A = np.zeros((3, 4)); res = np.zeros(3)
    for i in range(3):
        O = Tensor(n, B[i].copy()); apply_adjoint(O, ops); M = O.matrix()
        A[i] = [np.real(np.vdot(b, M) / np.vdot(b, b)) for b in B]
        res[i] = np.linalg.norm(M - sum(a * b for a, b in zip(A[i], B))) / np.linalg.norm(M)
    return A, res


LETTERS = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}
STRINGS = [(a + b, np.kron(LETTERS[a], LETTERS[b])) for a in 'IXYZ' for b in 'IXYZ']
P1 = np.diag([0.0, 1.0]).astype(complex)
LOWER = np.array([[0, 0], [1, 0]], complex)


def embed(M, qs):
    if len(qs) == 2:
        return M if qs == [0, 1] else M.reshape(2, 2, 2, 2).transpose(1, 0, 3, 2).reshape(4, 4)
    return np.kron(M, I2) if qs[0] == 0 else np.kron(I2, M)


def damping_derivative(F, q):
    """d/dp at p = 0 of the adjoint amplitude damping on qubit q of a two-qubit operator F:
    A -> -(P1 A + A P1)/2 + |1><0| A |0><1|, so X -> -X/2, Y -> -Y/2, Z -> I - Z."""
    T4 = F.reshape(2, 2, 2, 2); out = np.zeros_like(T4)
    for i in range(2):
        for k in range(2):
            if q == 0:
                A = T4[:, i, :, k]
                out[:, i, :, k] = -0.5 * (P1 @ A + A @ P1) + LOWER @ A @ LOWER.conj().T
            else:
                A = T4[i, :, k, :]
                out[i, :, k, :] = -0.5 * (P1 @ A + A @ P1) + LOWER @ A @ LOWER.conj().T
    return out.reshape(4, 4)


def frame_first_order(order='XYZ', theta=None):
    """The first order in 1/T1 of one compiled bond on the pair sums, read from the frames of the unitary gates alone.
    The whole bond keeps the pair's total spin, so the gates after a point pull a pair sum back to what the gates
    before it make of it: the frame at a gate is the prefix applied to P_a + P_b. After each timed gate, on each
    qubit q it takes, the damping's derivative is split into its heights (diagonal on the letters at q: X and Y -1/2,
    Z -1) and its arrow (Z at q -> I at q), and checked against damping_derivative. Returns, per bond and in seconds:
    the time the carried P_a + P_b sits on Z at the damped qubit and the time it is off the identity there (each a
    weight times a duration, summed over the gates and both qubits), and the 3 x 3 matrices of the heights and of the
    arrow, entry [i, j] the first-order coefficient of the j-th pair sum in the image of the i-th (times T1); and,
    gate by gate, the largest arrow on the diagonal and the largest height off it (per unit time); and the arrow's
    coefficient of the identity in the image of each pair sum (times T1), which per site and step is the constant."""
    pairs = [np.kron(P, I2) + np.kron(I2, P) for P in (X, Y, Z)]
    expand = dict(STRINGS); height = {'I': 0.0, 'X': -0.5, 'Y': -0.5, 'Z': -1.0}
    on_z = np.zeros(3); off_identity = np.zeros(3); H = np.zeros((3, 3)); Ar = np.zeros((3, 3)); worst = [0.0, 0.0]
    const = np.zeros(3)
    U = np.eye(4, dtype=complex)
    for name, qs, M in compiled_bond(order, theta):
        U = embed(M, qs) @ U
        d = duration(name, qs)
        if d == 0:
            continue
        F = [U @ O @ U.conj().T for O in pairs]
        for q in qs:
            for i in range(3):
                c = {lab: np.vdot(S, F[i]) / 4 for lab, S in STRINGS}
                norm = sum(abs(v) ** 2 for v in c.values())
                on_z[i] += d * sum(abs(v) ** 2 for lab, v in c.items() if lab[q] == 'Z') / norm
                off_identity[i] += d * sum(abs(v) ** 2 for lab, v in c.items() if lab[q] != 'I') / norm
                Fh = sum(height[lab[q]] * v * expand[lab] for lab, v in c.items())
                Fa = sum(v * expand[lab[:q] + 'I' + lab[q + 1:]] for lab, v in c.items() if lab[q] == 'Z')
                assert np.abs(Fh + Fa - damping_derivative(F[i], q)).max() < 1e-14, "heights and arrow are not the derivative"
                const[i] += d * np.real(np.trace(Fa)) / 4
                for j in range(3):
                    nj = np.real(np.vdot(F[j], F[j]))
                    h, a = np.real(np.vdot(F[j], Fh)) / nj, np.real(np.vdot(F[j], Fa)) / nj
                    H[i, j] += d * h; Ar[i, j] += d * a
                    if i == j:
                        worst[0] = max(worst[0], abs(a))
                    else:
                        worst[1] = max(worst[1], abs(h))
    return on_z, off_identity, H, Ar, worst, const


def same_clifford_gates(order='XYZ', theta=None):
    """Whether every rz of the compiled bond is a multiple of pi/2 and both qubits take the same single-qubit gates
    between the rzz (the conditions of the character reading in Part 4)."""
    qc = QuantumCircuit(2)
    theta = THETA if theta is None else theta
    for c in order:
        getattr(qc, 'r' + 2 * c.lower())(2 * theta, 0, 1)
    t = transpile(qc, basis_gates=['rzz', 'sx', 'rz', 'x'], optimization_level=1, seed_transpiler=1)
    seq = {0: [], 1: []}; quarter = True
    for ins in t.data:
        qs = [t.find_bit(q).index for q in ins.qubits]
        if ins.operation.name == 'rz':
            k = float(ins.operation.params[0]) / (np.pi / 2)
            quarter = quarter and abs(k - round(k)) < 1e-12
        if len(qs) == 1:
            seq[qs[0]].append((ins.operation.name, tuple(round(float(x), 12) for x in ins.operation.params)))
        else:
            seq[0].append('rzz'); seq[1].append('rzz')
    return quarter and seq[0] == seq[1]


def even_part(n, rho):
    """The part of rho that conjugation by Z^n keeps: half the sum of rho and its Z^n image."""
    Zn = np.diag([(-1.0) ** bin(i).count('1') for i in range(2 ** n)]).astype(complex)
    return (rho + Zn @ rho @ Zn) / 2


def sum_x(n, ops, rho0, steps=12):
    XT = total(n, X); R = Tensor(n, rho0.copy()); out = []
    for st in range(steps + 1):
        out.append(np.real(np.trace(XT @ R.matrix())))
        if st < steps:
            apply_forward(R, ops)
    return np.array(out)


def affine_sum_x(A, z0, steps=12):
    """Sum X after each step from the projected map alone, starting from (0, 0, z0): an even part has no
    transverse sums."""
    v = np.array([0.0, 0.0, z0]); out = [0.0]
    for _ in range(steps):
        v = A[:, :3] @ v + A[:, 3]; out.append(v[0])
    return np.array(out)


if __name__ == '__main__':
    s2 = 1 / np.sqrt(2)
    plus, minus = np.array([s2, s2], complex), np.array([s2, -s2], complex)
    plus_i, minus_i = np.array([s2, 1j * s2], complex), np.array([s2, -1j * s2], complex)
    import qiskit
    print("Qiskit", qiskit.__version__, "compiled bond:", [o[0] for o in compiled_bond()])

    print("\nPart 1. T1 (or pure dephasing) inside the compiled bond, light 0.1 per step, one step on the operators")
    for n in (4, 6, 8):
        for lab, kw in (('no T1', {}), ('T1 200 us', {'T1': 200e-6}), ('Tphi 200us', {'Tphi': 200e-6})):
            m = one_step_map(n, step(n, 0.1, **kw))
            cX, rX = m['X']; cY, rY = m['Y']
            print(f"  n={n} {lab:9s} X_tot -> {cX[0]:.8f} X_tot {cX[1]:+.1e} Y_tot, constant {cX[3]:+.3e}, residual {rX:.1e} | "
                  f"Y_tot -> {cY[1]:.8f} Y_tot, constant {cY[3]:+.3e}, residual {rY:.1e}")
        S0 = sums(n, step(n, 0.1, T1=200e-6), product_start(n, plus, minus), steps=12, read=[12])
        print(f"  n={n} zero-sum start |+>,|-> after 12 steps with T1 200 us and light 0.1: sum X {S0[0][0]:+.3e}, sum Y {S0[0][1]:+.3e}")

    print("\nPart 2. The start and its negation, T1 = 200 us inside the compiled bond, dose 0 and 0.1 per step")
    for n in (4, 6):
        rho_p, rho_m = product_start(n, plus, plus_i), product_start(n, minus, minus_i)
        lam = {}
        for ell in (0.0, 0.1):
            ops = step(n, ell, T1=200e-6)
            Sp, Sm = sums(n, ops, rho_p), sums(n, ops, rho_m)
            even = (Sp + Sm) / 2
            lam[ell] = (fit_rate(Sp), fit_rate((Sp - Sm) / 2), np.abs(even).max())
        print(f"  n={n} largest even part {max(lam[0.0][2], lam[0.1][2]):.3e} (each start sum is {n / 2:g})")
        print(f"  n={n} dose response, fitted lambda(0.1) - lambda(0) - 0.1: start alone {(lam[0.1][0]-lam[0.0][0]-0.1):+.2e}, "
              f"half the difference {(lam[0.1][1]-lam[0.0][1]-0.1):+.2e}")

    print("\nPart 3. Static ZZ crosstalk on every ring bond, no T1, light 0.1 per step; dose response from |+>,|+i> alone")
    for n in (4, 6):
        for zeta in (4.0, 16.0):
            for lab, timed in (('one layer at the end', False), ('timed through the step', True)):
                m = one_step_map(n, step(n, 0.1, zeta=zeta, timed=timed))
                rho_p = product_start(n, plus, plus_i)
                d = (fit_rate(sums(n, step(n, 0.1, zeta=zeta, timed=timed), rho_p))
                     - fit_rate(sums(n, step(n, 0.0, zeta=zeta, timed=timed), rho_p)) - 0.1)
                print(f"  n={n} zeta {zeta:4.1f} kHz, {lab:24s} residual off (X_tot, Y_tot, Z_tot, 1): "
                      f"X_tot {m['X'][1]:.1e}, Y_tot {m['Y'][1]:.1e}; dose response {d:+.2e}")
            for bonds in ('gated', 'idle'):
                m = one_step_map(n, step(n, 0.1, zeta=zeta, timed=True, bonds=bonds))
                print(f"  n={n} zeta {zeta:4.1f} kHz, timed, only on the {bonds:5s} bonds residual: X_tot {m['X'][1]:.1e}, Y_tot {m['Y'][1]:.1e}")

    print("\nPart 4. The step whole, light 0: the map on (X_tot, Y_tot, Z_tot, 1), per site, with each row's residual")
    for theta in (0.1, 0.25, 0.4):
        for n in ((4, 6, 8) if theta == THETA else (4,)):
            for lab, kw in (('T1 200 us', {'T1': 200e-6}), ('Tphi 200us', {'Tphi': 200e-6})):
                A, res = affine_map(n, step(n, 0.0, theta=theta, **kw)); T = A[:, :3]
                S, K = (T + T.T) / 2, (T - T.T) / 2
                print(f"  theta {theta} n={n} {lab}: constant/site X {A[0,3]/n:.3e} Y {A[1,3]/n:.3e} Z {A[2,3]/n:.3e}; "
                      f"factors {T[0,0]:.6f} {T[1,1]:.6f} {T[2,2]:.6f}; symmetric XY {S[0,1]:+.1e} XZ {S[0,2]:+.1e} YZ {S[1,2]:+.1e}; "
                      f"antisymmetric XY {K[0,1]:+.1e} XZ {K[0,2]:+.1e} YZ {K[1,2]:+.1e}; residual {res[0]:.1e} {res[1]:.1e} {res[2]:.1e}")

    print("\n  T1 from the frames alone, per term order (n=4; times in ns per bond; first order against the exact map;"
          " a step is two layers, each pair passing one bond in each)")
    for order in ('XYZ', 'XZY', 'YXZ', 'YZX', 'ZXY', 'ZYX'):
        shape = ''.join({'sx': 's', 'rzz': 'R', 'x': 'x'}[o[0]] for o in compiled_bond(order) if o[0] != 'rz')
        assert same_clifford_gates(order), "a compile outside the character reading"
        on_z, off_id, H, Ar, worst, const = frame_first_order(order)
        loss = -np.diag(H + Ar)
        print(f"  {order} {shape:12s} " + '  '.join(f"{lab}: on Z {on_z[k]*1e9:.3f}, off the identity {off_id[k]*1e9:.3f}, "
                                                   f"loss x T1 {loss[k]*1e9:.3f}" for k, lab in enumerate('XYZ')))
        # the heights cost half the time on Z plus half the time off the identity; the arrow adds nothing on the diagonal
        assert np.abs(-np.diag(H) - (on_z + off_id) / 2).max() < 1e-21
        print(f"      the arrow on the diagonal {np.abs(np.diag(Ar)).max():.1e} s, at any one gate {worst[0]:.1e}; "
              f"the heights off the diagonal {np.abs(H - np.diag(np.diag(H))).max():.1e} s, at any one gate {worst[1]:.1e}")
        # zero by the characters; what is left is the rounding of 4 x 4 products
        assert worst[0] < 1e-14 and worst[1] < 1e-14, "the characters do not select as read"
        gaps = []
        for T1 in (200e-6, 200e-6 * np.sqrt(10), 2e-3):
            A, _ = affine_map(4, step(4, 0.0, T1=T1, order=order))
            gaps.append((A[:, :3] - (np.eye(3) + 2 * (H + Ar) / T1)) * T1 ** 2)
        gaps = np.array(gaps)
        d1, d2 = np.abs(gaps[0] - gaps[1]).max(), np.abs(gaps[1] - gaps[2]).max()
        A, _ = affine_map(4, step(4, 0.0, T1=200e-6, order=order)); f = np.diag(A[:, :3])
        ev = np.linalg.eigvals(A[:, :3])
        print(f"      exact factors at T1 200 us {f[0]:.6f} {f[1]:.6f} {f[2]:.6f} (spread {np.ptp(f):.1e}; eigenvalues of the 3 x 3 part "
              f"{', '.join(f'{e.real:.6f}{e.imag:+.2e}i' for e in ev)}); (exact - first order) x T1^2, all nine entries, "
              f"largest {np.abs(gaps[-1]).max():.2e} s^2, change per half decade of T1 {d1:.1e} then {d2:.1e}, ratio {d1 / d2:.4f} (the next order, 1/T1^3, gives sqrt 10 = {np.sqrt(10):.4f})")
        assert abs(d1 / d2 / np.sqrt(10) - 1) < 0.01, "the map does not approach the frames' first order as 1/T1^2"
        assert (np.ptp(loss) < 1e-21) == (np.ptp(f) < 1e-6), "the frames and the exact map disagree on one factor"
        Sym = (A[:, :3] + A[:, :3].T) / 2
        print(f"      exact symmetric part XY {Sym[0,1]:+.1e} XZ {Sym[0,2]:+.1e} YZ {Sym[1,2]:+.1e}")
        if order == 'XYZ':
            print(f"      constant per site and step from the frames {const[0]/200e-6:.4e} {const[1]/200e-6:.4e} {const[2]/200e-6:.4e} "
                  f"(Y/X {const[1]/const[0]:.5f}, cos 2theta {np.cos(2 * THETA):.5f}); exact {A[0,3]/4:.4e} {A[1,3]/4:.4e} {A[2,3]/4:.4e}")
            for i, j in ((0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)):
                print(f"      entry {'XYZ'[i]} <- {'XYZ'[j]}: arrow {2*Ar[i,j]/200e-6:+.3e}, heights {2*H[i,j]/200e-6:+.1e}, exact {A[i,j]:+.3e}")
            for Tphi in (200e-6,):
                Ad, _ = affine_map(4, step(4, 0.0, Tphi=Tphi, order=order))
                print(f"      pure dephasing {Tphi*1e6:.0f} us: 1 - 2 x (time off the identity - time on Z)/Tphi "
                      + ' '.join(f"{1 - 2 * (off_id[k] - on_z[k]) / Tphi:.6f}" for k in range(3))
                      + "; exact " + ' '.join(f"{Ad[k, k]:.6f}" for k in range(3)))

    for theta in (0.1, 0.4):
        assert same_clifford_gates('XYZ', theta), "a compile outside the character reading"
        on_z, off_id, H, Ar, worst, const = frame_first_order('XYZ', theta)
        assert worst[0] < 1e-14 and worst[1] < 1e-14, "the characters do not select as read"
        print(f"  XYZ at theta {theta}: constant per site from the frames, Y/X {const[1]/const[0]:.5f} against cos 2theta "
              f"{np.cos(2 * theta):.5f}, X {const[0]/200e-6:.4e}, Z {const[2]/200e-6:.4e} at T1 200 us")
        print(f"  XYZ at theta {theta}: " + '  '.join(f"{lab}: on Z {on_z[k]*1e9:.3f}, off the identity {off_id[k]*1e9:.3f}, "
                                                   f"loss x T1 {-(H + Ar)[k, k]*1e9:.3f}" for k, lab in enumerate('XYZ')))

    print("\n  The couplings of the pair sums from the frames (first order, damping after each gate, per step, times T1)"
          " against the windows' forms; first f, middle m, last l term, A[i,j] the coefficient of the j-th sum in the image of the i-th")
    pairs = [np.kron(P, I2) + np.kron(I2, P) for P in (X, Y, Z)]; two_site = [lab for lab, _ in STRINGS if 'I' not in lab]
    for order in ('XYZ', 'XZY', 'YXZ', 'YZX', 'ZXY', 'ZYX'):
        for theta in (0.1, 0.25, 0.4):
            f, m, l = ('XYZ'.index(c) for c in order); U = np.eye(4, dtype=complex); k = 0; rows = []
            for name, qs, M in compiled_bond(order, theta):
                U = embed(M, qs) @ U; k += name == 'rzz'
                if duration(name, qs) == 0:
                    continue
                w = []
                for i in range(3):
                    F = U @ pairs[i] @ U.conj().T; c = {lab: abs(np.vdot(S, F) / 4) ** 2 for lab, S in STRINGS}
                    w.append(sum(c[lab] for lab in two_site) / sum(c.values()))
                window = {f: k == 2, m: k in (1, 2), l: k == 1}
                assert all(abs(w[i] - (np.sin(2 * theta) ** 2 if window[i] else 0.0)) < 1e-14 for i in range(3)), \
                    "a pair sum is two-site outside the window read"
                s, c2 = np.sin(2 * theta), np.cos(2 * theta)
                if name == 'rzz':
                    expect = {1: {(m, l): s * c2 / 2, (l, m): s * c2 / 2}, 2: {(f, l): s / 2}}.get(k, {})
                else:
                    expect = {1: {(l, f): s / 2}, 2: {(f, m): s * c2 / 2, (m, f): s * c2 / 2}}.get(k, {})
                F = [U @ O @ U.conj().T for O in pairs]
                on_letter = 'XYZ'.index(order[k] if name == 'sx' and k < 3 else order[k - 1] if name == 'rzz' else 'Z')
                for q in qs:
                    for i in range(3):
                        cf = {lab: np.vdot(S, F[i]) / 4 for lab, S in STRINGS}
                        nz = sum(abs(v) ** 2 for v in cf.values())
                        zq = sum(abs(v) ** 2 for lab, v in cf.items() if lab[q] == 'Z') / nz
                        oq = sum(abs(v) ** 2 for lab, v in cf.items() if lab[q] != 'I') / nz
                        assert abs(oq - (0.5 + w[i] / 2)) < 1e-14 and \
                            abs(zq - ((1 - w[i]) / 2 if i == on_letter else w[i] / 2)) < 1e-14, "the weights at the damped qubit are not as read"
                        Fa = sum(v * dict(STRINGS)[lab[:q] + 'I' + lab[q + 1:]] for lab, v in cf.items() if lab[q] == 'Z')
                        for j in range(3):
                            if j != i:
                                a = 0.0 if np.isscalar(Fa) else abs(np.real(np.vdot(F[j], Fa)) / 8)
                                assert abs(a - expect.get((i, j), 0.0)) < 1e-14, "an arrow coupling at a gate other than read"
                rows.append(f"{name}{''.join(map(str, qs))}: {w[f]:.3f} {w[m]:.3f} {w[l]:.3f}")
            if (order, theta) == ('XYZ', THETA):
                print(f"   two-site weight of the first, middle and last sum after each timed gate, XYZ at theta 0.25 (sin^2 2theta = "
                      f"{np.sin(2 * theta) ** 2:.3f}): " + ', '.join(rows))
    print("   each sum two-site, at weight sin^2 2theta, exactly between the two rzz that mix it (last: first to middle, first: "
          "middle to last, middle: first to last); the arrow, per unit time on each damped qubit, couples the middle and last "
          "sums both ways at the first rzz and the first and middle sums at the two sx before the last rzz, each sin 2theta cos "
          "2theta / 2, the first into the last at the middle rzz and the last into the first at the two sx before it, each "
          "sin 2theta / 2, and nothing else; checked gate by gate for the six orders at the three theta")
    D2Q0, D1Q0 = D2Q, D1Q; worst = 0.0; worst_t = 0.0; worst_c = 0.0
    for D2Q, D1Q in ((68e-9, 32e-9), (50e-9, 40e-9), (90e-9, 20e-9), (30e-9, 60e-9)):
        for order in ('XYZ', 'XZY', 'YXZ', 'YZX', 'ZXY', 'ZYX'):
            for theta in (0.1, 0.25, 0.4):
                *_, H, Ar, _, _ = frame_first_order(order, theta)
                A = 2 * (H + Ar); f, m, l = ('XYZ'.index(c) for c in order)
                forms = {(f, l): 2 * np.sin(2 * theta) * D2Q, (l, f): 2 * np.sin(2 * theta) * D1Q,
                         (m, l): np.sin(4 * theta) * D2Q, (l, m): np.sin(4 * theta) * D2Q,
                         (f, m): np.sin(4 * theta) * D1Q, (m, f): np.sin(4 * theta) * D1Q}
                worst = max(worst, max(abs(abs(A[i, j]) - v) / v for (i, j), v in forms.items()))
                T = D2Q + D1Q; s2 = np.sin(2 * theta) ** 2
                on_z, off_id = frame_first_order(order, theta)[:2]
                ez = np.full(3, T * (1 + s2)); ez[m] = T; eo = np.full(3, T * (3 + s2)); eo[m] = T * (3 + 2 * s2)
                if len([g for g in compiled_bond(order, theta) if g[0] != 'rz']) == 11:
                    ez['XYZ'.index('Z')] += D1Q; eo += D1Q
                worst_t = max(worst_t, np.abs(on_z - ez).max() / T, np.abs(off_id - eo).max() / T)
                const = frame_first_order(order, theta)[5]
                ec = np.full(3, 2 * T); ec[m] = 2 * T * np.cos(2 * theta)
                if len([g for g in compiled_bond(order, theta) if g[0] != 'rz']) == 11:
                    ec['XYZ'.index('Z')] += 2 * D1Q
                worst_c = max(worst_c, np.abs(const - ec).max() / T)
                assert A[f, l] * A[l, f] > 0 and A[m, l] * A[l, m] < 0 and A[f, m] * A[m, f] < 0, \
                    "the signs of the couplings are not those read from the windows"
                if (D2Q, D1Q, order, theta) == (68e-9, 32e-9, 'XYZ', THETA):
                    print(f"   XYZ, theta 0.25, 68/32 ns: A[f,l] {A[f,l]*1e9:+.4f} A[l,f] {A[l,f]*1e9:+.4f} ns (2 sin 2theta x 68, 32: "
                          f"{2*np.sin(2*theta)*68:.4f}, {2*np.sin(2*theta)*32:.4f}); A[m,l] {A[m,l]*1e9:+.4f} A[l,m] {A[l,m]*1e9:+.4f} "
                          f"(sin 4theta x 68: {np.sin(4*theta)*68:.4f}); A[f,m] {A[f,m]*1e9:+.4f} A[m,f] {A[m,f]*1e9:+.4f} "
                          f"(sin 4theta x 32: {np.sin(4*theta)*32:.4f})")
    D2Q, D1Q = D2Q0, D1Q0
    print(f"   six orders, theta 0.1, 0.25, 0.4, durations rzz/sx 68/32, 50/40, 90/20, 30/60 ns: |A[f,l]| = 2 sin 2theta t_rzz, "
          f"|A[l,f]| = 2 sin 2theta t_sx (same sign), |A[m,l]| = |A[l,m]| = sin 4theta t_rzz and |A[f,m]| = |A[m,f]| = sin 4theta t_sx "
          f"(opposite signs); largest relative deviation {worst:.1e} ({worst / np.finfo(float).eps:.0f} roundings)")
    assert worst < 1e-12, "the couplings are not the windows' forms"
    print(f"   times per bond at the damped qubits (two qubits, T = t_rzz + t_sx): the first and the last sum on Z T(1 + sin^2 2theta) "
          f"and off the identity T(3 + sin^2 2theta), the middle sum on Z T and off the identity T(3 + 2 sin^2 2theta), the closing sx "
          f"pair of an eleven-gate compile adding t_sx to Z's time on Z and to every sum's time off the identity; at each timed gate "
          f"off the identity 1/2 + w/2 and on Z (1 - w)/2 for the sum whose letter is on Z, w/2 for the others (w the two-site "
          f"weight); six orders, three theta, four pairs of durations, largest deviation {worst_t:.1e} of T")
    assert worst_t < 1e-12, "the times are not the windows' forms"
    print(f"   constants per bond from the arrow on a one-site Z (two qubits, times T1): 2T for the first and the last sum, 2T cos 2theta "
          f"for the middle sum, whose own letter is on Z only inside its window, and 2 t_sx more for Z in an eleven-gate compile; "
          f"largest deviation {worst_c:.1e} of T")
    assert worst_c < 1e-12, "the constants are not the windows' forms"
    eps = lambda a, b_, c: ('XYZ'.index(a) - 'XYZ'.index(b_)) * ('XYZ'.index(b_) - 'XYZ'.index(c)) * ('XYZ'.index(c) - 'XYZ'.index(a)) / 2
    checked = 0; plus_z = 0
    for order in ('XYZ', 'XZY', 'YXZ', 'YZX', 'ZXY', 'ZYX'):
        for theta in (0.1, 0.25, 0.4, 1.0, -0.25):
            assert same_clifford_gates(order, theta), "a compile outside the character reading"
            U = np.eye(4, dtype=complex); W = np.eye(4, dtype=complex); k = 0
            for name, qs, M in compiled_bond(order, theta):
                U = embed(M, qs) @ U
                if name == 'rzz':
                    P = LETTERS[order[k]]; W = sla.expm(-1j * theta * np.kron(P, P)) @ W; k += 1
                if duration(name, qs) == 0:
                    continue
                C = U @ W.conj().T; on = order[k] if name == 'sx' and k < 3 else order[k - 1] if name == 'rzz' else 'Z'
                for q in qs:
                    img = C @ embed(LETTERS[on], [q]) @ C.conj().T
                    assert abs(np.real(np.trace(embed(Z, [q]) @ img)) / 4 - 1) < 1e-12, "a frame that puts its letter on -Z"
                    plus_z += 1
            *_, H, Ar, _, _ = frame_first_order(order, theta); A = 2 * (H + Ar); f, m, l = order
            c2 = np.cos(2 * theta)
            for i, j, z, case, landed in ((m, l, f, 1, c2), (l, m, f, 1, c2), (f, m, l, -1, c2), (m, f, l, -1, c2), (l, f, m, -1, 1.0), (f, l, m, 1, 1.0)):
                assert np.sign(A['XYZ'.index(i), 'XYZ'.index(j)]) == np.sign(case * eps(i, j, z) * np.sin(2 * theta) * landed), \
                    "a coupling's sign is not the letters' rule"
                checked += 1
            const = frame_first_order(order, theta)[5]; ec = np.full(3, 2e-7); ec['XYZ'.index(m)] = 2e-7 * np.cos(2 * theta)
            if len([g for g in compiled_bond(order, theta) if g[0] != 'rz']) == 11:
                ec['XYZ'.index('Z')] += 2 * D1Q
            assert np.abs(const - ec).max() < 1e-12 * 1e-7, "the constants are not the windows' forms at this theta"
            changes = sum(a != b_ for a, b_ in zip('Z' + order, order + 'Z'))
            for q in (0, 1):
                assert sum(1 for g in compiled_bond(order, theta) if g[0] == 'sx' and g[1] == [q]) == changes, \
                    "an sx count that is not the number of letter changes on Z"
    print(f"   signs: a term PP carries a one-site Q into eps(P,Q,R) sin 2theta R(x)P; the arrow passes that sign on, landing on R's sum "
          f"where P is on +Z and on P's sum where R is, times the amplitude landed on; {checked} couplings, six "
          f"orders at theta 0.1, 0.25, 0.4, 1.0 (cos 2theta < 0) and -0.25 (sin 2theta < 0); every frame puts its letter on +Z "
          f"({plus_z} gate-qubit slots); the constants' forms hold there too (68/32 ns); sx on each qubit = letter changes along Z, first, middle, last, Z (3, or 4 when Z is the "
          f"middle term) in every one of these compiles")

    print("\n  Where the damping sits in a gate (XYZ, theta 0.25, n=4, T1 200 us, light 0): the exact map with the damping after"
          " each gate, before it, and after each of 64 equal slices of it")
    for place in ('after', 'before', 64):
        A, res = affine_map(4, step(4, 0.0, T1=200e-6, place=place)); T = A[:, :3]
        S, K = (T + T.T) / 2, (T - T.T) / 2
        print(f"   {str(place):6s} constant/site X {A[0,3]/4:.4e} Y {A[1,3]/4:.4e} Z {A[2,3]/4:.4e}; factors {T[0,0]:.6f} {T[1,1]:.6f} "
              f"{T[2,2]:.6f} (spread {np.ptp(np.diag(T)):.1e}); symmetric XY {S[0,1]:+.2e} XZ {S[0,2]:+.2e} YZ {S[1,2]:+.2e}; antisymmetric XY {K[0,1]:+.2e} "
              f"XZ {K[0,2]:+.2e} YZ {K[1,2]:+.2e}; residual {res.max():.1e}")

    print("\n  Loss against gain (XYZ, theta 0.25, n=4, light 0, damping after each gate): T1 alone, the same rate as gain alone"
          " (sigma+), and loss and gain at half the rate each as one channel")
    res = {}
    for Tr in (200e-6, 2e-3):
        Al, _ = affine_map(4, step(4, 0.0, T1=Tr)); Ag, _ = affine_map(4, step(4, 0.0, Tup=Tr))
        Am, _ = affine_map(4, step(4, 0.0, Tmix=Tr))
        offd = lambda A: A[:, :3][~np.eye(3, dtype=bool)]
        res[Tr] = (np.abs(offd(Ag) + offd(Al)).max(), np.abs(Ag[:, 3] + Al[:, 3]).max(), np.abs(np.diag(Ag[:, :3]) - np.diag(Al[:, :3])).max(),
                   max(np.abs(offd(Am)).max(), np.abs(Am[:, 3]).max()), np.abs(offd(Al)).min(), np.abs(Al[:, 3]).max())
        if Tr == 200e-6:
            Kl, Kg = (Al[:, :3] - Al[:, :3].T) / 2, (Ag[:, :3] - Ag[:, :3].T) / 2
            print(f"   T1 200 us: antisymmetric XY XZ YZ under loss {Kl[0,1]:+.2e} {Kl[0,2]:+.2e} {Kl[1,2]:+.2e}, under gain {Kg[0,1]:+.2e} "
                  f"{Kg[0,2]:+.2e} {Kg[1,2]:+.2e}; constant/site X under loss {Al[0,3]/4:+.3e}, under gain {Ag[0,3]/4:+.3e}; factors "
                  f"{Al[0,0]:.6f} and {Ag[0,0]:.6f}")
    r1, r2 = res[200e-6], res[2e-3]
    print(f"   loss + gain, entry by entry: off-diagonal {r1[0]:.1e} (the smallest under loss {r1[4]:.1e}), constants {r1[1]:.1e} summed over "
          f"the four sites (under loss up to {r1[5]:.1e}); the diagonal, gain against loss {r1[2]:.1e}; falling by {r1[0]/r2[0]:.1f}, "
          f"{r1[1]/r2[1]:.1f} and {r1[2]/r2[2]:.0f} from T1 200 us to 2 ms (second order 100, third order 1000); loss and gain as one "
          f"channel: off-diagonal entries and constants {r1[3]:.1e}")
    assert 95 < r1[0] / r2[0] < 105 and 95 < r1[1] / r2[1] < 105 and 950 < r1[2] / r2[2] < 1050, "gain does not turn the arrow's parts as read"
    assert r1[3] < 1e-14, "loss and gain as one channel leave an arrow"
    assert r1[0] < 1e-2 * r1[4] and r1[1] < 1e-2 * r1[5], "the entries do not turn sign under gain"

    print("\n  The even part of a start (half the sum of the start and its Z^n image), n=4, T1 200 us: sum X after 12 steps")
    rng = np.random.default_rng(7)
    def random_qubit():
        v = rng.normal(size=2) + 1j * rng.normal(size=2); return v / np.linalg.norm(v)
    def random_product():
        psi = np.array([1.0 + 0j])
        for k in range(4):
            psi = np.kron(psi, random_qubit())
        return np.outer(psi, psi.conj())
    G = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); rho_random = G @ G.conj().T / np.trace(G @ G.conj().T)
    zero, one = np.array([1, 0], complex), np.array([0, 1], complex)
    starts = [('|+>,|+i>', product_start(4, plus, plus_i)), ('|+>,|->', product_start(4, plus, minus)),
              ('maximally mixed', np.eye(16, dtype=complex) / 16), ('|0101>', product_start(4, zero, one)),
              ('|0000>', product_start(4, zero, zero)), ('|1111>', product_start(4, one, one))]
    starts += [(f'random product {i}', random_product()) for i in range(3)] + [('random state', rho_random)]
    ZT4 = total(4, Z)
    for ell in (0.0, 0.1):
        ops = step(4, ell, T1=200e-6); A, _ = affine_map(4, ops)
        print(f"   light {ell}:")
        for name, rho in starts:
            e = even_part(4, rho); z0 = np.real(np.trace(ZT4 @ e))
            ex, af = sum_x(4, ops, e), affine_sum_x(A, z0)
            print(f"     {name:17s} <Z_tot> {z0:+.3f}: exact {ex[12]:.6f}, from the map and <Z_tot> alone {af[12]:.6f}, "
                  f"largest difference over the 12 steps {np.abs(ex - af).max():.1e}")
        A0 = A.copy(); A0[:, :3] = np.diag(np.diag(A[:, :3]))
        print(f"     |0000> from the map with its off-diagonal entries set to zero: {affine_sum_x(A0, 4.0)[12]:.6f}")

    print("\n  Two arms, light 0.1 against light 0, from the maximally mixed start (n=4): the ratio of the sums X")
    for lab, kw in (('T1 200 us', {'T1': 200e-6}), ('T1 100 us', {'T1': 100e-6}),
                    ('T1 200 us, Tphi 200 us', {'T1': 200e-6, 'Tphi': 200e-6}), ('T1 200 us, Tphi 50 us', {'T1': 200e-6, 'Tphi': 50e-6})):
        arms = {}
        for ell in (0.0, 0.1):
            ops = step(4, ell, **kw); A, _ = affine_map(4, ops)
            arms[ell] = (sum_x(4, ops, np.eye(16, dtype=complex) / 16), affine_sum_x(A, 0.0), A[0, 3], A[0, 0])
        print(f"   {lab:22s} constants bright/dark {arms[0.1][2]/arms[0.0][2]:.6f} (e^-0.1 = {np.exp(-0.1):.6f}); ratio at k = 4, 8, 12: "
              + ', '.join(f"exact {arms[0.1][0][k]/arms[0.0][0][k]:.5f} map {arms[0.1][1][k]/arms[0.0][1][k]:.5f}" for k in (4, 8, 12)))
        if lab == 'T1 200 us':
            XT4 = total(4, X); ZT4 = total(4, Z)
            for ell in (0.0, 0.1):
                R = Tensor(4, np.eye(16, dtype=complex) / 16); ops = step(4, ell, **kw)
                for _ in range(12):
                    apply_forward(R, ops)
                M = R.matrix(); m1 = np.real(np.trace(XT4 @ M))
                print(f"   {'':22s} variance of sum X after 12 steps at light {ell}: {np.real(np.trace(XT4 @ XT4 @ M)) - m1 ** 2:.4f}; "
                      f"<Z_tot> {np.real(np.trace(ZT4 @ M)):.5f}")
        geo = lambda c, f, k: c * (1 - f ** k) / (1 - f)
        print(f"   {'':22s} the constant on X_tot and the diagonal entry alone, no Z_tot fed back, at k = 12: "
              f"{geo(arms[0.1][2], arms[0.1][3], 12) / geo(arms[0.0][2], arms[0.0][3], 12):.5f}")
