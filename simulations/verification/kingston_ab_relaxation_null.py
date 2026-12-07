"""Relaxation null model for the no_dd arm of the Kingston ab_test flight (2026-07-05).

The Heisenberg Trotter circuit of kingston_ab_full_weight.py is transpiled for a Heron device (FakeFez gate
durations, linear layout 0-4, optimization level 1), ALAP-scheduled with explicit idles, and every gate and
every idle is followed by thermal relaxation at the T1 and T2 of the chain [50, 51, 58, 71, 72] (run 3's
chain_info). No coherent error. Expectation values from the density matrix.
The exact zero of <Y^5> holds when local noise acts between gates that each keep Y^5 (the Trotter gates). Inside
the compiled cz/rz decomposition that argument does not apply; the null leaves a small residual with T1 on and
none (rounding) with T1 removed, printed in full; why dephasing inside the compiled gates keeps the zero is not
derived here.

Scope: Markovian relaxation at FakeFez durations on a generic layout, not Kingston's actual schedule.
Needs qiskit, qiskit_aer and qiskit_ibm_runtime (for FakeFez).

  python kingston_ab_relaxation_null.py            the null model
  python kingston_ab_relaxation_null.py --t2only   the same with T1 removed (pure dephasing)
  python kingston_ab_relaxation_null.py --inject   positive control: rz(-0.12) on every qubit after every step
"""
import sys
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import ALAPScheduleAnalysis, PadDelay
from qiskit_aer import AerSimulator
from qiskit_aer.noise import thermal_relaxation_error
from qiskit.quantum_info import SparsePauliOp
from qiskit_ibm_runtime.fake_provider import FakeFez

mode = sys.argv[1] if len(sys.argv) > 1 else ""
T1 = np.array([306.97, 227.65, 268.79, 212.70, 268.35]) * 1e-6
T2 = np.array([276.96, 203.75, 176.40, 170.89, 174.98]) * 1e-6
if mode == "--t2only":
    T1 = np.full(5, np.inf)
T2 = np.minimum(T2, 2 * T1)  # T2 <= 2 T1; with T1 infinite T2 is kept
INJECT = -0.12 if mode == "--inject" else 0.0

backend = FakeFez()
layout = [0, 1, 2, 3, 4]
dt = backend.dt


def heisenberg(n_trot, theta=1.0):
    qc = QuantumCircuit(5)
    qc.h(range(5)); qc.barrier()
    for s in range(n_trot):
        for q in range(4):
            qc.rxx(theta, q, q + 1); qc.ryy(theta, q, q + 1); qc.rzz(theta, q, q + 1)
        if INJECT:
            for q in range(5):
                qc.rz(INJECT, q)
        if s < n_trot - 1:
            qc.barrier()
    qc.barrier()
    return qc


def with_relaxation(sched):
    phys = {p: i for i, p in enumerate(layout)}
    out = QuantumCircuit(5)
    for inst in sched.data:
        op = inst.operation
        qs = [sched.find_bit(q).index for q in inst.qubits]
        if op.name == "barrier":
            continue
        if any(q not in phys for q in qs):
            assert op.name == "delay", (op.name, qs)  # idles padded onto the device's other qubits
            continue
        loc = [phys[q] for q in qs]
        if op.name == "delay":
            assert op.unit in ("dt", "s"), op.unit
            dur = op.duration * (dt if op.unit == "dt" else 1)
        else:
            out.append(op, loc)
            dur = backend.target[op.name][tuple(qs)].duration or 0.0
        if dur > 0:
            for q in loc:
                out.append(thermal_relaxation_error(T1[q], T2[q], dur).to_instruction(), [q])
    return out


strings = {"X5": "XXXXX", "Y5": "YYYYY", "XYXYX": "XYXYX", "YXYXY": "YXYXY"}
sim = AerSimulator(method="density_matrix")
print(f"mode: {mode or 'null (T1 + T2)'}")
for n in (2, 4, 6, 8, 10):
    tc = transpile(heisenberg(n), backend, initial_layout=layout, optimization_level=1, seed_transpiler=1)
    sc = PassManager([ALAPScheduleAnalysis(target=backend.target), PadDelay(target=backend.target)]).run(tc)
    nc = with_relaxation(sc)
    nc.save_density_matrix()
    rho = sim.run(nc).result().data()["density_matrix"]
    # SparsePauliOp labels are little-endian: the rightmost letter is qubit 0
    vals = {k: float(np.real(rho.expectation_value(SparsePauliOp(s[::-1])))) for k, s in strings.items()}
    ncz = sum(1 for i in tc.data if i.operation.name == "cz")
    print(f"  step {n:2d}: " + "  ".join(f"{k}={v:+.3e}" for k, v in vals.items()) + f"   (cz = {ncz})")
