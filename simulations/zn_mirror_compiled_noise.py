#!/usr/bin/env python3
"""The Z⊗N mirror flight's circuits with relaxation, ZZ and detuning between their gates.

The flight of data/ibm_zn_mirror_april2026 ran |+−+⟩ and its Z⊗N image |−+−⟩
through three Trotter steps of the Heisenberg chain (N = 3, J = 1, t = 0.8, a
PauliEvolutionGate per step, transpiled at optimization level 3 on
ibm_marrakesh, path [48, 49, 50]) and read the 16 two-site Pauli expectations
on (q0, q2) from nine tomography bases. The Z⊗N partnership
(experiments/mirror/Z_N_PARTNERSHIP.md) says that for a Lindblad generator
whose terms and dissipators keep Z⊗N, among them T₁, Z dephasing, ZZ and detunings,
the two runs are partners: ⟨P⟩_b = (−1)^n_XY(P) ⟨P⟩_a for every string P.

In a circuit each jump and each static term acts as the gates before it carry
it into the logical frame. Whole Trotter factors exp(−iθ P⊗P) commute with
Z⊗N; native gates need not: an sx pulse carries σ⁻ to letters of both n_XY
parities and a static Z term to an odd letter. Such carried letters are read
for other windows in experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md and
experiments/hardware/REALITY_WINDOW_HARDWARE_PREDICTION.md §7.

This script compiles the flight's 18 circuits again (the flown circuits were
not stored; the runner set no seed) against FakeMarrakesh on the same path,
for the gates and their durations (sx 36 ns, cz 68 ns, rz none), and
propagates each on the path's three qubits: every qubit on its own clock, each
gate as early (asap) or as late (alap) as it can go, acting at the middle of
its duration, and the noise acting on all three qubits through every interval
between gates; in the cases marked sx pulses an sx acts as eight slices spread
over its duration, so that the noise acts during it too, and in the case marked
not in own cz a cz absorbs its own bond's static ZZ while it runs. The channels
are exact; their placement is the model. The cases: amplitude damping and pure dephasing
at the T₁ and T₂ that data/ibm_history/results/ibm_marrakesh_history.csv holds
for qubits 48 to 50 on the flight's day (its time of day not recorded; T₂ an
echo value); a static ZZ of −3.9 kHz on both bonds, the conditional shift of
experiments/hardware/PRICE_PAIR_HARDWARE_PREDICTION.md (its model
(πζ/2)·Z Z); a detuning of 10 kHz on one qubit at a time. Not in the model:
shots, readout, the readout time, coherent gate errors, qubits off the path.
A readout map diagonal in Z, the same in both runs, leaves every string
without X or Y letters partnered, Z,Z among them, so Z,Z is the string to
compare with the flight.

Run: python simulations/zn_mirror_compiled_noise.py   (seconds)
"""
import csv
import itertools
import sys
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, ClassicalRegister, transpile
from qiskit.circuit.library import PauliEvolutionGate, RXGate
from qiskit.converters import circuit_to_dag
from qiskit.quantum_info import Operator, SparsePauliOp
from qiskit_ibm_runtime.fake_provider import FakeMarrakesh

N, J, T, STEPS = 3, 1.0, 0.8, 3
PATH = [48, 49, 50]
SEED = 11
FLIGHT_DAY = '2026-04-29'
PULSE_SLICES = 8
HISTORY = Path(__file__).resolve().parent.parent / 'data' / 'ibm_history' / 'results' / 'ibm_marrakesh_history.csv'

PAULI = {'I': np.eye(2), 'X': np.array([[0, 1], [1, 0]]),
         'Y': np.array([[0, -1j], [1j, 0]]), 'Z': np.diag([1.0, -1.0])}


def hamiltonian():
    labels = []
    for (i, j) in [(0, 1), (1, 2)]:
        for a in 'XYZ':
            ch = ['I'] * N
            ch[N - 1 - i] = a
            ch[N - 1 - j] = a
            labels.append(''.join(ch))
    return SparsePauliOp(labels, coeffs=np.full(len(labels), J))


def flight_circuit(state, b0, b2):
    """The runner's circuit: prep, three PauliEvolutionGate steps, basis change, measure."""
    qc = QuantumCircuit(N)
    qc.add_register(ClassicalRegister(2, 'meas'))
    for q in range(N):
        qc.h(q)
        if (q % 2 == 1) == (state == 'a'):
            qc.z(q)
    gate = PauliEvolutionGate(hamiltonian(), time=T / STEPS)
    for _ in range(STEPS):
        qc.append(gate, range(N))
    for q, b in ((0, b0), (2, b2)):
        if b == 'X':
            qc.h(q)
        elif b == 'Y':
            qc.sdg(q)
            qc.h(q)
    qc.measure(0, 0)
    qc.measure(2, 1)
    return qc


def embed(op, q):
    ops = [np.eye(2)] * N
    ops[N - 1 - q] = op
    m = np.eye(1)
    for o in ops:
        m = np.kron(m, o)
    return m


def relax(rho, q, dt, t1, tphi):
    """Amplitude damping for dt at T₁, then pure dephasing for dt at T_φ."""
    if t1 is not None:
        p = 1 - np.exp(-dt / t1)
        k0 = embed(np.array([[1, 0], [0, np.sqrt(1 - p)]]), q)
        k1 = embed(np.array([[0, np.sqrt(p)], [0, 0]]), q)
        rho = k0 @ rho @ k0.conj().T + k1 @ rho @ k1.conj().T
    if tphi is not None:
        lam = 1 - np.exp(-dt / tphi)          # coherence factor e^(−dt/T_φ)
        z = embed(PAULI['Z'], q)
        rho = (1 - lam / 2) * rho + (lam / 2) * z @ rho @ z
    return rho


def static_phase(dt, detune, zeta, bonds=((0, 1), (1, 2))):
    """Diagonal of exp(−iH dt) for H = Σ_q π δ_q Z_q + Σ_bonds (2π ζ/4) Z_a Z_b.

    δ_q is qubit q's frequency offset in Hz, ζ the conditional shift of the
    always-on coupling in Hz on the bonds (0, 1) and (1, 2), the convention of
    experiments/hardware/PRICE_PAIR_HARDWARE_PREDICTION.md.
    """
    diag = np.zeros(2 ** N)
    for k in range(2 ** N):
        z = [1 - 2 * ((k >> q) & 1) for q in range(N)]      # qubit q on bit q
        e = sum(np.pi * detune[q] * z[q] for q in range(N))
        e += sum(2 * np.pi * zeta / 4 * z[a] * z[b] for a, b in bonds)
        diag[k] = e
    return np.exp(-1j * diag * dt)


def timeline(tqc, backend, schedule, pulses=False):
    """The path's gates with their times, each qubit on its own clock.

    Every gate starts as soon as its qubits are free (asap), or ends as late
    as the circuit allows (alap); a gate acts at the middle of its duration,
    rz taking none. With pulses, an sx acts instead as PULSE_SLICES equal
    slices spread over its duration, so that noise acts during it. Returns
    [(time, op, path qubits, duration)], sorted, and the end time.
    """
    phys = {p: i for i, p in enumerate(PATH)}
    ops = []
    for ins in tqc.data:
        if ins.operation.name in ('measure', 'barrier'):
            continue
        qs = [tqc.find_bit(x).index for x in ins.qubits]
        assert all(q in phys for q in qs), f"gate off the path: {ins.operation.name} {qs}"
        d = backend.target[ins.operation.name][tuple(qs)].duration or 0.0
        ops.append((ins.operation, [phys[q] for q in qs], d))

    def asap(seq):
        ready = [0.0] * N
        starts = []
        for _, qs, d in seq:
            s = max(ready[q] for q in qs)
            starts.append(s)
            for q in qs:
                ready[q] = s + d
        return starts, max(ready)

    starts, end = asap(ops)
    if schedule == 'alap':
        rev, _ = asap(ops[::-1])
        starts = [end - (s + d) for s, (_, _, d) in zip(rev[::-1], ops)]
    events = []
    for k, (s, (op, qs, d)) in enumerate(zip(starts, ops)):
        if pulses and op.name == 'sx':
            piece = RXGate(np.pi / 2 / PULSE_SLICES)        # sx up to a global phase
            for j in range(PULSE_SLICES):
                events.append((s + (j + 0.5) * d / PULSE_SLICES, k, piece, qs, d))
        else:
            events.append((s + d / 2, k, op, qs, d))
    events.sort(key=lambda e: (e[0], e[1]))
    return [(t, op, qs, d) for t, _, op, qs, d in events], end


def propagate(tqc, backend, noise):
    """Noise on all three qubits through every interval between gates; gates instantaneous."""
    t1s, tphis = noise['t1'], noise['tphi']
    detune, zeta = noise.get('detune', [0.0] * N), noise.get('zeta', 0.0)
    coherent = any(detune) or zeta
    psi = np.zeros(2 ** N, dtype=complex)
    psi[0] = 1
    rho = np.outer(psi, psi)

    def idle(rho, dt):
        if dt <= 0:
            return rho
        for q in range(N):
            rho = relax(rho, q, dt, t1s[q], tphis[q])
        if coherent:
            d = static_phase(dt, detune, zeta)
            rho = d[:, None] * rho * d.conj()[None, :]
        return rho

    events, end = timeline(tqc, backend, noise.get('schedule', 'asap'), noise.get('pulses', False))
    now = 0.0
    for t, op, qs, d in events:
        rho = idle(rho, t - now)
        now = t
        sub = QuantumCircuit(N)
        sub.append(op, qs)
        u = Operator(sub).data
        rho = u @ rho @ u.conj().T
        if zeta and op.name == 'cz' and noise.get('zz_off_in_cz'):
            # The calibrated cz absorbs its own bond's static ZZ: take back what idle()
            # gave that bond during the gate (all of it diagonal, so the order is free).
            back = static_phase(-d, [0.0] * N, zeta, bonds=[tuple(sorted(qs))])
            rho = back[:, None] * rho * back.conj()[None, :]
    return idle(rho, end - now)


def expectations(rhos):
    """The runner's reconstruction, exact: rhos[(b0, b2)] is the state before measurement."""
    def zz(rho, s0, s2):
        return float(np.real(np.trace(rho @ (embed(PAULI[s0], 0) @ embed(PAULI[s2], 2)))))
    e = {}
    for b0, b2 in itertools.product('XYZ', repeat=2):
        e[(b0, b2)] = zz(rhos[(b0, b2)], 'Z', 'Z')
    for b in 'XYZ':
        e[(b, 'I')] = zz(rhos[(b, 'Z')], 'Z', 'I')
        e[('I', b)] = zz(rhos[('Z', b)], 'I', 'Z')
    return e


def violations(ea, eb):
    out = []
    for key in ea:
        sign = (-1) ** sum(c in 'XY' for c in key)
        out.append((abs(eb[key] - sign * ea[key]), ','.join(key)))
    return sorted(out, reverse=True)


def prediction_fields():
    """The April prediction's model, read on the strings the flight measured.

    simulations/zn_mirror_hardware_prediction.py propagated the Heisenberg chain
    (J = 1, t = 0.8, Z dephasing γ = 0.05) continuously with
    fw.propagate_with_hardware_noise and took fw.zn_mirror_diagnostic's maximum
    over all 64 three-qubit strings. The flight measured the 15 strings on
    (q0, q2). Here the same model, read both ways.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import warnings
    warnings.simplefilter('ignore')
    import framework as fw
    plus = np.array([1, 1], dtype=complex) / np.sqrt(2)
    minus = np.array([1, -1], dtype=complex) / np.sqrt(2)
    psi_a = np.kron(np.kron(plus, minus), plus)
    psi_b = np.kron(np.kron(minus, plus), minus)
    chain = fw.ChainSystem(N=N, J=J, gamma_0=0.05)
    terms = [('X', 'X'), ('Y', 'Y'), ('Z', 'Z')]
    out = {}
    for name, noise in (("h_y = 0.05", dict(h_y_l=[0.05] * N)), ("h_x = 0.05", dict(h_x_l=[0.05] * N))):
        ra = fw.propagate_with_hardware_noise(chain, np.outer(psi_a, psi_a.conj()), t=T, terms=terms, **noise)
        rb = fw.propagate_with_hardware_noise(chain, np.outer(psi_b, psi_b.conj()), t=T, terms=terms, **noise)
        full = fw.zn_mirror_diagnostic(chain, ra, rb, tol=1e-9)
        two = {}
        for s0, s2 in itertools.product('IXYZ', repeat=2):
            if s0 == s2 == 'I':
                continue
            p = np.kron(np.kron(PAULI[s0], np.eye(2)), PAULI[s2])
            sign = (-1) ** sum(c in 'XY' for c in (s0, s2))
            two[f"{s0},{s2}"] = abs(np.real(np.trace(rb @ p)) - sign * np.real(np.trace(ra @ p)))
        top = sorted(two.items(), key=lambda kv: -kv[1])[:3]
        print(f"  {name}: all 64 strings, largest {full['max_violation']:.4f} on {full['worst_string']};"
              f" the 15 measured, largest {', '.join(f'{k} {v:.4f}' for k, v in top)};"
              f" Z,Z {two['Z,Z']:.1e}, Y,Z {two['Y,Z']:.1e}, Y,Y {two['Y,Y']:.1e}, Z,Y {two['Z,Y']:.1e}")
        out[name] = two
    return out


def main():
    backend = FakeMarrakesh()
    rows = {int(r['qubit']): r for r in csv.DictReader(open(HISTORY, encoding='utf-8'))
            if r['date'] == FLIGHT_DAY and int(r['qubit']) in PATH}
    t1 = [float(rows[q]['T1_us']) * 1e-6 for q in PATH]
    t2 = [float(rows[q]['T2_us']) * 1e-6 for q in PATH]
    tphi = [1 / (1 / b - 1 / (2 * a)) for a, b in zip(t1, t2)]
    print(f"T1, T2 of {FLIGHT_DAY} from {HISTORY.name}; gates and durations from FakeMarrakesh; path {PATH}")
    for q, a, b, c in zip(PATH, t1, t2, tphi):
        print(f"  qubit {q}: T1 = {a * 1e6:6.1f} us, T2 = {b * 1e6:6.1f} us, Tphi = {c * 1e6:6.1f} us")

    compiled = {}
    for s in 'ab':
        for b0, b2 in itertools.product('XYZ', repeat=2):
            compiled[(s, b0, b2)] = transpile(flight_circuit(s, b0, b2), backend,
                                              optimization_level=3, initial_layout=PATH,
                                              seed_transpiler=SEED)
    for key, tqc in compiled.items():
        assert tqc.layout.final_layout is None or all(
            tqc.layout.final_layout[tqc.qubits[q]] == q for q in PATH), f"routing permuted {key}"
    ops = dict(compiled[('a', 'Z', 'Z')].count_ops())
    print(f"compiled (level 3, seed {SEED}), state a in Z,Z: {ops}")

    none = [None] * N
    cases = []
    for sched in ('asap', 'alap'):
        cases += [
            (f"no noise, {sched}", dict(t1=none, tphi=none, schedule=sched)),
            (f"pure dephasing, {sched}", dict(t1=none, tphi=tphi, schedule=sched)),
            (f"T1, {sched}", dict(t1=t1, tphi=none, schedule=sched)),
            (f"T1 and dephasing, {sched}", dict(t1=t1, tphi=tphi, schedule=sched)),
            (f"pure dephasing, sx pulses, {sched}", dict(t1=none, tphi=tphi, schedule=sched, pulses=True)),
            (f"T1, sx pulses, {sched}", dict(t1=t1, tphi=none, schedule=sched, pulses=True)),
            (f"ZZ -3.9 kHz, {sched}", dict(t1=none, tphi=none, zeta=-3.9e3, schedule=sched)),
            (f"ZZ -3.9 kHz, not in own cz, {sched}", dict(t1=none, tphi=none, zeta=-3.9e3, schedule=sched,
                                                          zz_off_in_cz=True)),
        ] + [(f"10 kHz on q{q}, {sched}", dict(t1=none, tphi=none, schedule=sched,
                                              detune=[1e4 if k == q else 0.0 for k in range(N)]))
             for q in range(N)]
    result = {}
    for name, noise in cases:
        e = {}
        for s in 'ab':
            rhos = {(b0, b2): propagate(compiled[(s, b0, b2)], backend, noise)
                    for b0, b2 in itertools.product('XYZ', repeat=2)}
            e[s] = expectations(rhos)
        v = violations(e['a'], e['b'])
        result[name] = dict((lab, val) for val, lab in v)
        top = ', '.join(f"{lab} {val:.2e}" for val, lab in v[:3])
        print(f"{name:34s} Z,Z {result[name]['Z,Z']:.2e};  largest: {top}")

    ends = [timeline(compiled[(st, 'Z', 'Z')], backend, 'asap')[1] for st in 'ab']
    print(f"duration of the compiled Z,Z circuits a, b: {ends[0] * 1e6:.3f}, {ends[1] * 1e6:.3f} us;"
          f" over the shortest T1: {max(ends) / min(t1):.4f}")

    # Without noise the two runs are partners exactly; what is left is the
    # rounding of products of about a hundred 8×8 unitaries, a few eps.
    eps = np.finfo(float).eps
    for sched in ('asap', 'alap'):
        assert max(result[f"no noise, {sched}"].values()) < 100 * eps, sched
        # Pure dephasing between the gates keeps the pair exactly on these compiles.
        assert max(result[f"pure dephasing, {sched}"].values()) < 100 * eps, sched
        # T₁ and the coherent Z terms keep Z⊗N in the generator; here each breaks it.
        for name in ("T1", "ZZ -3.9 kHz", "10 kHz on q0"):
            assert result[f"{name}, {sched}"]['Z,Z'] > 1e-4, (name, sched)
    print("the April prediction's model (continuous, logical frame), on all strings and on the measured ones:")
    fields = prediction_fields()
    # A static Y field leaves the flight's four largest strings exactly partnered; an X field lights them.
    for key in ('Z,Z', 'Y,Z', 'Y,Y', 'Z,Y'):
        assert fields["h_y = 0.05"][key] < 100 * eps, key
        assert fields["h_x = 0.05"][key] > 1e-4, key
    print("the flight read 0.182 on Z,Z, 0.156 on Y,Z, 0.141 on Y,Y, 0.113 on Z,Y"
          " (data/ibm_zn_mirror_april2026/README.md)")
    return 0


if __name__ == '__main__':
    sys.exit(main())
