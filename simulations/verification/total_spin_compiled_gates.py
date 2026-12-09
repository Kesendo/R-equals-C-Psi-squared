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

Runs in about twenty seconds. Needs Qiskit (the transpiler only)."""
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


def compiled_bond():
    """The compiled bond as (name, qubits, matrix) with kron(first, second) ordering; checked against the exact bond."""
    qc = QuantumCircuit(2)
    qc.rxx(2 * THETA, 0, 1); qc.ryy(2 * THETA, 0, 1); qc.rzz(2 * THETA, 0, 1)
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
    T = sla.expm(-1j * THETA * (np.kron(X, X) + np.kron(Y, Y) + ZZ))
    ph = np.vdot(T.reshape(-1), U.reshape(-1)); ph /= abs(ph)
    assert np.abs(U - ph * T).max() < 1e-12, "the compiled bond is not the bond"
    names = [o[0] for o in ops if o[0] != 'rz']
    assert names == ['sx', 'sx', 'rzz'] * 3, f"another compilation than the one read on the page: {names}"
    return ops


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


def light(ell):
    pp = (1 - np.exp(-ell)) / 2
    return [np.sqrt(1 - pp) * I2, np.sqrt(pp) * Z]


def dephase(p):
    return [np.sqrt(1 - p) * I2, np.sqrt(p) * Z]


def step(n, ell, T1=None, zeta=0.0, timed=False, Tphi=None, bonds='all'):
    """One step as a list of ('U', matrix, qubits) and ('K', kraus list, qubits), in time order. T1 (or Tphi, pure
    dephasing) acts on each qubit after each timed gate it takes; timed crosstalk acts after each moment's gates, on
    every ring bond, or only on the bonds gated in that layer ('gated') or only on the others ('idle')."""
    bond = compiled_bond(); mom = moments(bond)
    rate = 2 * np.pi * zeta * 1e-3 / 4 * 1e6
    layers = [[(k, k + 1) for k in range(0, n, 2)], [(k, (k + 1) % n) for k in range(1, n, 2)]]
    ring = [(k, (k + 1) % n) for k in range(n)]
    ops = []; total = 0.0
    for L in layers:
        for (s, d), group in mom:
            for b in L:
                for name, qs, M in group:
                    gq = [b[q] for q in qs]
                    ops.append(('U', M, gq))
                    if T1 is not None and d > 0:
                        ops += [('K', amp(d / T1), [q]) for q in gq]
                    if Tphi is not None and d > 0:
                        ops += [('K', dephase((1 - np.exp(-d / Tphi)) / 2), [q]) for q in gq]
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
