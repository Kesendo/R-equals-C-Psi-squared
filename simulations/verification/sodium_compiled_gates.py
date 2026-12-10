"""The total spin as a check, with the spin: two sodium nuclei through compiled gates.

Two spin-3/2 nuclei on four qubits (|00> = m = +3/2, the first bit the high one), the longitudinal step of the
page: offsets and splittings on each nucleus, the secular dipolar coupling d (2 IzSz - IxSx - IySy), dt = 0.05,
then the nuclei's quadrupolar relaxation as an exact channel at densities (1/12, 1/12, 1/12), on the line J1 = J2
where I_z,tot is a mode. The gates are compiled by Qiskit (optimization level 1) and device T1 acts inside them.

Part 1, the strings: I_z = ZI + IZ/2, I_x = (sqrt 3/2) IX + (XX + YY)/2, I_y = (sqrt 3/2) IY + (YX - XY)/2, and
I.S as 22 Pauli strings in five groups (the four ZZ strings; the flip-flops of the outer transitions, carried by the
low bit, with each other, of the outer with the middle |01> <-> |10>, both ways, and of the middle with the middle),
each group commuting within itself and with I_z,tot and none with I_x,tot, the dipolar coupling the zz group twice
less the four others.
Part 2, the compiles: the coupling as one unitary (generic, cz basis) and group by group (structured, cz and rzz
bases), the gate counts and the time each qubit is busy (68 ns per cz or rzz, 32 ns per sx, rz virtual).
Part 3, the exact step on {I_z,tot, 1}: T1 = 200 us as one layer equal on every qubit, as one layer at each qubit's
busy time, after each timed gate on its qubits, and after each timed gate on every qubit (gates one after another,
the idle qubits decaying too); the residual off the span bends the law.
Part 4, why: to first order, factor by factor, the damping split into its heights (X and Y -1/2, Z -1) and its arrow
(Z -> I on the operators) in the frames the gates set, every qubit decaying through every gate, native rzz. Each
factor keeps I_z,tot, so after a whole factor the frame is I_z,tot again; only frames inside a factor can bend. The
diagonal factors (rz and rzz alone) leave nothing off the span; the flip-flop groups bend, by heights and arrow.
Against the exact map the first order is checked as a law. Part 1 also reads why the satellite-central groups cannot
be compiled from gates on one or two qubits that each commute with I_z,tot. T1 is linear per gate (p = t/T1); 'after
each gate, every qubit' runs the gates one after another, with the idle qubits decaying too.
Runs in about two minutes.

  python simulations/verification/sodium_compiled_gates.py
"""
import itertools
import numpy as np, scipy.linalg as sla
from total_spin_model import Iz, Ix, Iy, E4, superop_relax, kraus_from_superop, apply_local, embed, embed2
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import PauliEvolutionGate, UnitaryGate
from qiskit.quantum_info import SparsePauliOp, Operator

N_NUC, D, DT, U_DENS = 2, 16, 0.05, 1 / 12
_rng = np.random.default_rng(0)
OFFS, SPLIT, DIP = _rng.uniform(-1, 1, N_NUC), _rng.uniform(0.5, 2, N_NUC), _rng.uniform(0.5, 1.5, N_NUC - 1)
IZT = sum(embed(Iz, k, N_NUC) for k in range(N_NUC))
IXT = sum(embed(Ix, k, N_NUC) for k in range(N_NUC))
IYT = sum(embed(Iy, k, N_NUC) for k in range(N_NUC))
ID = np.eye(D)
DUR = {'cz': 68e-9, 'rzz': 68e-9, 'sx': 32e-9, 'x': 32e-9}
PAULI = {'I': np.eye(2), 'X': np.array([[0, 1], [1, 0]], complex), 'Y': np.array([[0, -1j], [1j, 0]]),
         'Z': np.diag([1.0, -1.0]).astype(complex)}
LABELS = [''.join(t) for t in itertools.product('IXYZ', repeat=4)]
GROUPS = {'zz': ['IZIZ', 'IZZI', 'ZIIZ', 'ZIZI'], 'low-low': ['IXIX', 'IYIY'],
          'low-mid': ['IXXX', 'IXYY', 'IYXY', 'IYYX'], 'mid-low': ['XXIX', 'XYIY', 'YXIY', 'YYIX'],
          'mid-mid': ['XXXX', 'XXYY', 'XYXY', 'XYYX', 'YXXY', 'YXYX', 'YYXX', 'YYYY']}
DIP_WEIGHT = {'zz': 2.0, 'low-low': -1.0, 'low-mid': -1.0, 'mid-low': -1.0, 'mid-mid': -1.0}


def mat(lab):
    out = np.array([[1.0]])
    for c in lab:
        out = np.kron(out, PAULI[c])
    return out


MATS = {lab: mat(lab) for lab in LABELS}


def strings(M, n_q):
    out = {}
    for lab in (''.join(t) for t in itertools.product('IXYZ', repeat=n_q)):
        c = np.trace(mat(lab).conj().T @ M) / 2 ** n_q
        if abs(c) > 1e-12:
            out[lab] = c
    return out


def emb_q(M, qs, n_q=4):
    """M on the qubits qs (kron(qs[0], qs[1], ...)) in n_q qubits, qubit 0 the most significant."""
    k = len(qs); rest = [q for q in range(n_q) if q not in qs]
    full = np.kron(M, np.eye(2 ** (n_q - k))).reshape([2] * (2 * n_q)); order = list(qs) + rest
    perm = [order.index(q) for q in range(n_q)]
    return full.transpose(perm + [n_q + p for p in perm]).reshape(2 ** n_q, 2 ** n_q)


def from_circuit(t):
    """Qiskit's instructions as (name, our qubits, matrix in kron(our qubits)) with our qubit j = Qiskit's qubit j."""
    ops = []
    for ins in t.data:
        qq = [t.find_bit(q).index for q in ins.qubits]; M = Operator(ins.operation).data
        if len(qq) == 2:
            M = M.reshape(2, 2, 2, 2).transpose(1, 0, 3, 2).reshape(4, 4)
        ops.append((ins.operation.name, qq, M))
    return ops


def check_compile(ops, T):
    U = np.eye(D, dtype=complex)
    for name, qs, M in ops:
        U = emb_q(M, qs) @ U
    ph = np.vdot(T.reshape(-1), U.reshape(-1)); ph /= abs(ph)
    assert np.abs(U - ph * T).max() < 1e-9, "the compile is not the gate"
    return ops


def compile_paulis(terms, time, basis):
    """exp(-i time sum c P) for commuting Pauli strings (our labels, qubit 0 first)."""
    op = SparsePauliOp([lab[::-1] for lab, c in terms], [c for lab, c in terms])
    qc = QuantumCircuit(4); qc.append(PauliEvolutionGate(op, time=time), [0, 1, 2, 3])
    t = transpile(qc, basis_gates=basis, optimization_level=1, seed_transpiler=1)
    return check_compile(from_circuit(t), sla.expm(-1j * time * sum(c * MATS[lab] for lab, c in terms)))


def compile_unitary(T, basis):
    qc = QuantumCircuit(4); qc.append(UnitaryGate(T), [3, 2, 1, 0])   # Qiskit's qargs[0] is the least significant
    t = transpile(qc, basis_gates=basis, optimization_level=1, seed_transpiler=1)
    return check_compile(from_circuit(t), T)


def nucleus_terms(k):
    lab = (lambda two: two + 'II') if k == 0 else (lambda two: 'II' + two)
    return [(lab('ZI'), OFFS[k]), (lab('IZ'), OFFS[k] / 2), (lab('ZZ'), SPLIT[k])]   # offset I_z, splitting I_z^2 - 5/4


def amp(p):
    return [np.array([[1, 0], [0, np.sqrt(1 - p)]], complex), np.array([[0, np.sqrt(p)], [0, 0]], complex)]


def apply_q(rho, kraus, q):
    return sum(emb_q(K, [q]) @ rho @ emb_q(K, [q]).conj().T for K in kraus)


def busy_of(factors):
    b = np.zeros(4)
    for ops in factors:
        for name, qs, M in ops:
            for q in qs:
                b[q] += DUR.get(name, 0.0)
    return b


def make_step(factors, mode, T1=200e-6):
    relax = kraus_from_superop(sla.expm(superop_relax((U_DENS,) * 3) * DT), 4); busy = busy_of(factors)

    def f(rho):
        for ops in factors:
            for name, qs, M in ops:
                E = emb_q(M, qs); rho = E @ rho @ E.conj().T
                d = DUR.get(name, 0.0)
                if d and mode in ('gate', 'all'):
                    for q in (qs if mode == 'gate' else range(4)):
                        rho = apply_q(rho, amp(d / T1), q)
        if mode in ('equal', 'busy'):
            for q in range(4):
                rho = apply_q(rho, amp((busy.max() if mode == 'equal' else busy[q]) / T1), q)
        for k in range(N_NUC):
            rho = apply_local(rho, relax, k, [4] * N_NUC)
        return rho
    return f


def residual_off_span(f):
    """Exact one-step map: S^dag(I_z,tot) projected on {I_z,tot, 1}; coefficients and the relative residual."""
    S = np.zeros((D * D, D * D), complex)
    for a in range(D):
        for b in range(D):
            E = np.zeros((D, D), complex); E[a, b] = 1; S[:, a * D + b] = f(E).reshape(-1)
    M = S.conj().T @ IZT.reshape(-1)
    B = np.array([IZT.reshape(-1), ID.reshape(-1)]).T
    c, *_ = np.linalg.lstsq(B, M, rcond=None)
    return c.real, np.linalg.norm(M - B @ c) / np.linalg.norm(M)


HEIGHT = {'I': 0.0, 'X': -0.5, 'Y': -0.5, 'Z': -1.0}


def split_damping(F, q):
    """The adjoint damping's derivative at qubit q on F: its heights and its arrow (Z -> I at q)."""
    c = {lab: np.trace(MATS[lab].conj().T @ F) / 16 for lab in LABELS}
    Fh = sum((HEIGHT[lab[q]] * v * MATS[lab] for lab, v in c.items() if abs(v) > 1e-14), np.zeros((D, D), complex))
    Fa = sum((v * MATS[lab[:q] + 'I' + lab[q + 1:]] for lab, v in c.items() if abs(v) > 1e-14 and lab[q] == 'Z'),
             np.zeros((D, D), complex))
    return Fh, Fa


def off_span(G):
    B = np.array([IZT.reshape(-1), ID.reshape(-1)]).T
    c, *_ = np.linalg.lstsq(B, G.reshape(-1), rcond=None)
    return np.linalg.norm(G.reshape(-1) - B @ c) / np.linalg.norm(IZT), c.real


if __name__ == '__main__':
    import qiskit
    print("Qiskit", qiskit.__version__)

    print("\nPart 1. The strings")
    for name, M in (('I_z', Iz), ('I_x', Ix), ('I_y', Iy), ('I_z^2 - 5/4', Iz @ Iz - 1.25 * E4)):
        print(f"  {name}: " + ', '.join(f"{lab} {c.real:+.4f}" for lab, c in strings(M, 2).items()))
    IS = strings(sum(embed2(A, A, 0, 1, N_NUC) for A in (Ix, Iy, Iz)), 4)
    assert sorted(IS) == sorted(sum(GROUPS.values(), [])), "the five groups are not the strings of I.S"
    for g, labs in GROUPS.items():
        G = sum(IS[lab] * MATS[lab] for lab in labs)
        inner = max(np.abs(MATS[a] @ MATS[b] - MATS[b] @ MATS[a]).max() for a in labs for b in labs)
        assert inner == 0 and np.abs(G @ IZT - IZT @ G).max() < 1e-12, "a group that does not commute as read"
        kx = np.abs(G @ IXT - IXT @ G).max() < 1e-12
        print(f"  {g:8s} {len(labs)} strings, weight {sum(c != 'I' for c in labs[0])}, commuting within the group and with I_z,tot;"
              f" with I_x,tot: {kx}")
        assert not kx, "a group that keeps I_x,tot by itself"
    Hdip = sum(DIP_WEIGHT[g] * IS[lab] * MATS[lab] for g, labs in GROUPS.items() for lab in labs)
    assert np.abs(Hdip - (2 * embed2(Iz, Iz, 0, 1, N_NUC) - embed2(Ix, Ix, 0, 1, N_NUC) - embed2(Iy, Iy, 0, 1, N_NUC))).max() < 1e-12
    print("  the secular dipolar coupling is twice the zz group less the four flip-flop groups (checked)")
    NH, NL = MATS['ZIII'] + MATS['IIZI'], MATS['IZII'] + MATS['IIIZ']      # the high bits' and the low bits' counts
    WEIGHTS = [np.real(np.trace(IZT @ MATS['I' * q + 'Z' + 'I' * (3 - q)])) / 16 for q in range(4)]   # read off I_z,tot
    dims = {}
    for a, c_ in itertools.combinations(range(4), 2):
        local = WEIGHTS[a] * np.kron(PAULI['Z'], PAULI['I']) + WEIGHTS[c_] * np.kron(PAULI['I'], PAULI['Z'])
        mult = np.unique(np.round(np.diag(local).real, 12), return_counts=True)[1]
        dims[(a, c_)] = int(np.sum(mult ** 2))              # the dimension of the gates on a, c that commute with it
        assert dims[(a, c_)] == (6 if WEIGHTS[a] == WEIGHTS[c_] else 4), "a pair whose commutant is not as read"
    print(f"  weights of the four bits in I_z,tot {WEIGHTS}; the gates on two qubits that commute with I_z,tot span "
          + ', '.join(f"{k}: {v}" for k, v in dims.items()) + " dimensions: diagonal, and for two equally weighted bits"
          " (both high or both low) also free on |01> and |10>; every such gate keeps the high bits' count Z0 + Z2 and the"
          " low bits' count Z1 + Z3 apart")
    for g, labs in GROUPS.items():
        G = sum(IS[lab] * MATS[lab] for lab in labs)
        Ug = sla.expm(-1j * DT * DIP[0] * DIP_WEIGHT[g] * G)
        cnt = max(np.abs(Ug @ NH - NH @ Ug).max(), np.abs(Ug @ NL - NL @ Ug).max())
        keeps = cnt < 1e-12
        print(f"  {g:8s} its factor in the step keeps both counts: {keeps} (largest commutator entry {cnt:.1e})")
        assert keeps == (g in ('zz', 'low-low', 'mid-mid')), "a group that keeps the counts otherwise than read"
    print("  so the satellite-central groups (the sodium chain's sqrt 3 strings) cannot be built from gates on one or two"
          " qubits that each commute with I_z,tot; for the central transitions' group this is not decided here")
    Ugroups = np.eye(D, dtype=complex)
    for g in GROUPS:
        Ugroups = sla.expm(-1j * DT * DIP[0] * sum(DIP_WEIGHT[g] * IS[lab] * MATS[lab] for lab in GROUPS[g])) @ Ugroups
    split = np.abs(Ugroups - sla.expm(-1j * DT * DIP[0] * Hdip)).max()
    print(f"  the groups do not all commute: the product of the five group factors differs from the dipolar step by {split:.1e}"
          " (largest entry), a Trotter split of the coupling")
    assert split > 1e-6, "the group product is the coupling's exponential"

    print("\nPart 2. The compiles of one longitudinal step (the nuclei's own gates, then the coupling)")
    cz, rzz = ['cz', 'sx', 'rz', 'x'], ['rzz', 'sx', 'rz', 'x']
    Udip = sla.expm(-1j * DT * DIP[0] * Hdip)
    factors = {}
    for label, basis in (('generic, cz', cz), ('structured, cz', cz), ('structured, rzz', rzz)):
        nuc = [compile_paulis(nucleus_terms(k), DT, basis) for k in range(N_NUC)]
        if label.startswith('generic'):
            factors[label] = nuc + [compile_unitary(Udip, basis)]
        else:
            factors[label] = nuc + [compile_paulis([(lab, DIP_WEIGHT[g] * DIP[0] * IS[lab].real) for lab in GROUPS[g]], DT, basis)
                                    for g in GROUPS]
        tq = sum(sum(o[0] in ('cz', 'rzz') for o in ops) for ops in factors[label])
        sx = sum(sum(o[0] == 'sx' for o in ops) for ops in factors[label])
        print(f"  {label:16s} two-qubit gates {tq:3d}, sx {sx:3d}, busy per qubit "
              + ' '.join(f"{b * 1e9:.0f}" for b in busy_of(factors[label])) + " ns")

    print("\nPart 3. The exact step on {I_z,tot, 1}, T1 = 200 us: coefficient on I_z,tot, constant, residual off the span")
    res = {}
    for label, fac in factors.items():
        for mode, text in (('none', 'no T1'), ('equal', 'one layer, equal'), ('busy', "one layer, each qubit's busy time"),
                           ('gate', 'after each gate, its qubits'), ('all', 'after each gate, every qubit')):
            if label != 'structured, rzz' and mode in ('none',):
                continue
            c, r = residual_off_span(make_step(fac, mode))
            res[(label, mode)] = r
            print(f"  {label:16s} {text:34s} {c[0]:.8f} {c[1]:+.3e} residual {r:.1e}")
    assert res[('structured, rzz', 'none')] < 1e-12 and res[('structured, rzz', 'equal')] < 1e-12, \
        "the structured step or an equal layer bends the law"
    assert min(res[(lab, m)] for lab in factors for m in ('busy', 'gate', 'all')) > 1e-4, "a compiled T1 that does not bend as read"

    print("\nPart 4. To first order, factor by factor (structured, rzz; every qubit decaying through every gate):"
          " heights and arrow off {I_z,tot, 1}, in ns per step (divide by T1)")
    names = ['nucleus 0', 'nucleus 1'] + list(GROUPS)
    U = np.eye(D, dtype=complex); total = np.zeros((D, D), complex)
    for name, ops in zip(names, factors['structured, rzz']):
        fh = np.zeros((D, D), complex); fa = np.zeros((D, D), complex)
        for g, qs, M in ops:
            U = emb_q(M, qs) @ U; d = DUR.get(g, 0.0)
            if not d:
                continue
            F = U @ IZT @ U.conj().T
            for q in range(4):
                Fh, Fa = split_damping(F, q)
                fh += d * (U.conj().T @ Fh @ U); fa += d * (U.conj().T @ Fa @ U)
        assert np.abs(U @ IZT @ U.conj().T - IZT).max() < 1e-12, "a factor that does not give I_z,tot back"
        rh, ch = off_span(fh); ra, ca = off_span(fa)
        print(f"  {name:10s} heights off the span {rh * 1e9:8.2f}, arrow off the span {ra * 1e9:8.2f}; arrow's constant {ca[1] * 1e9:+8.2f}")
        if name.startswith('nucleus') or name == 'zz':
            assert rh * 1e9 < 1e-9 and ra * 1e9 < 1e-9, "a diagonal factor that bends"
        else:
            assert rh * 1e9 > 1.0 and ra * 1e9 > 1.0, "a flip-flop group that does not bend as read"
        total += fh + fa
    r1, _ = off_span(total)
    print(f"  all factors: {r1 * 1e9:.1f} ns off the span per step")
    gaps = []
    for T1 in (200e-6, 2e-3):
        c, r = residual_off_span(make_step(factors['structured, rzz'], 'all', T1))
        gaps.append(r * T1)
    ratio = (r1 - gaps[0]) / (r1 - gaps[1])
    print(f"  exact residual x T1 at T1 200 us and 2 ms: {gaps[0] * 1e9:.1f} and {gaps[1] * 1e9:.1f} ns, approaching the first"
          f" order's {r1 * 1e9:.1f} ns; the gap falls by {ratio:.1f} per decade (the next order: 10)")
    assert 5 < ratio < 20, "the exact map does not approach the frames' first order"
