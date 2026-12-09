"""Concentrator reloaded's arm 0 departs from the vacuum and one excitation: read against that day's calibration.

Data: data/ibm_concentrator_reloaded_july2026/reloaded_hardware_20260711_221840.json (ibm_kingston, 2026-07-11,
chain [109, 108, 107, 106, 105], job d99a970tcv6s73dn2atg; arm 0, no injected sink) and
data/ibm_concentrator_reloaded_july2026/ibm_kingston_properties_20260711.json, the backend's calibration as IBM
served it for that day: 'before' is the snapshot last updated 21:54 (+02:00), 22 minutes before the job, whose T1
values are the ones the flight file stores; 'day' is the snapshot of 11:44.

The circuit (experiments/hardware/IBM_CONCENTRATOR_RELOADED.md, its runner's build_reloaded_skeleton): |+> on position
2, |0> elsewhere; per step rxx, ryy, rzz(0.1) on the bonds (0,1), (1,2), (2,3), (3,4) in turn; transpiled at
optimization level 1. The flown transpiled circuit was not stored; rebuilt here on a line of five qubits in the
basis cz, sx, rz, x at level 1, each factor compiles alone, six CZ per bond and 24 per step.

Part 1, the counts alone, readout corrected per qubit (CAL0, CAL1 of the same job), X and Y circuits pooled for the
four other sites (read in Z in both): the probability that both sites of a pair read 1, against the programmed
state (zero) and against the programmed state with independent flips at each site matched to its measured
excitation; and the same pairs in the CAL0 circuit (every qubit prepared in |0>).
Part 2, the circuit rebuilt with noise from the 'before' snapshot alone, nothing fitted: two-qubit depolarizing on
each CZ at the reported error r (parameter 4r/3), one-qubit depolarizing on each sx and x at the reported error
(parameter 2r), and T1, T2 relaxation over each step on every qubit (a step taken as 24 CZ of 68 ns, the length
the calibration gives, and 19 sx of 32 ns, the 38 sx taken two in parallel and the length assumed; T2 capped at
2 T1). The CZ error is the one the backend serves (whether IBM benchmarks it alone or in a layer is not read here); the job ran
with the sampler's defaults, no dynamical decoupling and no twirling. Readout ideal, compared with the corrected counts: the share with two or more of
the four other sites excited, the excitation per site, two pairs, and the phase of the payload's coherence.
Part 3, the share with two or more at steps 1 and 8 under other noise: the CZ and sx errors halved and doubled
(T1 and T2 kept); at the same average error r per CZ (checked with average_gate_fidelity), two independent
one-qubit depolarizing channels, only the twelve Paulis with an X or Y letter, only the Z-type Paulis, each placed
right after the CZ, inside the compiled factor, where the frame is changed by the basis changes around it, the sx
noise and the relaxation kept in each; the same without CZ noise; and the 'day' snapshot.
Part 4, the phase of <X> + i<Y> on the start site: the programmed circuit, with the hopping halved and with no ZZ;
the Part 2 model, and the model with the ZZ factor at 0.6 of its angle, with a Z turn of -0.08 rad per step on the
start qubit alone, or with a Z turn of -0.075 rad per step on every qubit (0.6, -0.08 and -0.075 chosen to match the
first steps); against the measured phase.

Page: experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md

  python simulations/verification/reloaded_departure_reading.py
"""
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import DensityMatrix, SparsePauliOp, Statevector
from qiskit.transpiler import CouplingMap
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error, pauli_error, thermal_relaxation_error

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/ibm_concentrator_reloaded_july2026"
d = json.loads((DATA / "reloaded_hardware_20260711_221840.json").read_text(encoding="utf-8"))
props = json.loads((DATA / "ibm_kingston_properties_20260711.json").read_text(encoding="utf-8"))
CHAIN = [109, 108, 107, 106, 105]
N, PAY, OTH = 5, 2, [0, 1, 3, 4]
TH, BONDS, DEPTHS = 0.1, [(0, 1), (1, 2), (2, 3), (3, 4)], [1, 2, 3, 4, 6, 8]
CZ_NS, SX_NS = 68e-9, 32e-9


def bit(s, q):
    return int(s[::-1][q])          # Qiskit bit order: qubit q is the q-th character from the right


def p1(counts, q):
    return sum(c for s, c in counts.items() if bit(s, q)) / sum(counts.values())


cal0, cal1 = d["raw_counts"]["cal"]["CAL0"], d["raw_counts"]["cal"]["CAL1"]
e01 = [p1(cal0, q) for q in range(N)]
e10 = [1 - p1(cal1, q) for q in range(N)]
MINV = {q: np.linalg.inv(np.array([[1 - e01[q], e10[q]], [e01[q], 1 - e10[q]]])) for q in range(N)}


def corrected(counts, qs):
    P = np.zeros((2,) * len(qs))
    for s, c in counts.items():
        P[tuple(bit(s, q) for q in qs)] += c
    tot = P.sum()
    P /= tot
    for ax, q in enumerate(qs):
        P = np.moveaxis(np.tensordot(MINV[q], np.moveaxis(P, ax, 0), axes=(1, 0)), 0, ax)
    return P, tot


def marg(P, keep):
    return P.sum(axis=tuple(k for k in range(P.ndim) if k not in keep))


def pooled(k):
    c = {}
    for b in "XY":
        for s, v in d["raw_counts"]["science"]["0"][str(k)][b][0].items():
            c[s] = c.get(s, 0) + v
    return c


def zc(counts, q):
    return ((1 - 2 * p1(counts, q)) - (e10[q] - e01[q])) / (1 - e01[q] - e10[q])


def logical(k):
    qc = QuantumCircuit(N)
    qc.h(PAY)
    for _ in range(k):
        for a, b in BONDS:
            qc.rxx(TH, a, b); qc.ryy(TH, a, b); qc.rzz(TH, a, b)
    return qc


def ideal_others(k):
    P = np.zeros((2,) * 4)
    for key, v in Statevector(logical(k)).probabilities_dict().items():
        P[tuple(int(key[::-1][q]) for q in OTH)] += v
    return P


def flips(P, f):
    for ax in range(4):
        F = np.array([[1 - f[ax], f[ax]], [f[ax], 1 - f[ax]]])
        P = np.moveaxis(np.tensordot(F, np.moveaxis(P, ax, 0), axes=(1, 0)), 0, ax)
    return P


PAIRS = list(itertools.combinations(range(4), 2))
print("Part 1. Both sites of a pair read 1 (percent), readout corrected: measured +- shot error | programmed | programmed"
      " with independent flips matched to each site's excitation")
for k in DEPTHS:
    P, tot = corrected(pooled(k), OTH)
    Pi = ideal_others(k)
    m = [marg(P, [i])[1] for i in range(4)]
    f = [brentq(lambda x, i=i: marg(flips(Pi, [x if j == i else 0 for j in range(4)]), [i])[1] - m[i], -0.2, 0.5)
         for i in range(4)]
    Pf = flips(Pi, f)
    row = []
    for i, j in PAIRS:
        pm = marg(P, [i, j])[1, 1]
        row.append(f"({OTH[i]},{OTH[j]}) {pm * 100:.2f}+-{np.sqrt(max(pm, 1e-5) / tot) * 100:.2f}|"
                   f"{marg(Pi, [i, j])[1, 1] * 100:.2f}|{marg(Pf, [i, j])[1, 1] * 100:.2f}")
    print(f"  step {k}: " + "  ".join(row))
t0 = sum(cal0.values())
print("  CAL0, every qubit in |0>, shots with both sites read 1: " + ", ".join(
    f"({a},{b}) {sum(c for s, c in cal0.items() if bit(s, a) and bit(s, b))} of {t0}" for a, b in [(0, 1), (3, 4)]))

# ---------------------------------------------------------------- Part 2: the circuit with the calibrated noise
cz_err, qprop = {}, {}
for snap in ("before", "day"):
    cz_err[snap], qprop[snap] = {}, {}
    for key, v in props[snap]["cz"].items():
        if key.startswith("cz"):
            a, b = (int(x) for x in key[3:-1].split(","))
            cz_err[snap][(CHAIN.index(a), CHAIN.index(b))] = v["gate_error"][0]
    for key, v in props[snap]["q"].items():
        qprop[snap][CHAIN.index(int(key))] = v
step_qc = QuantumCircuit(N)
for a, b in BONDS:
    step_qc.rxx(TH, a, b); step_qc.ryy(TH, a, b); step_qc.rzz(TH, a, b)
BLOCK = transpile(step_qc, basis_gates=["cz", "sx", "rz", "x"], coupling_map=CouplingMap.from_line(N),
                  initial_layout=list(range(N)), optimization_level=1, seed_transpiler=20260711)
ops = BLOCK.count_ops()
T_STEP = ops["cz"] * CZ_NS + ops["sx"] / 2 * SX_NS


def noise_model(snap="before", shape="depol", scale=1.0):
    nm = NoiseModel()
    for (a, b), r in cz_err[snap].items():
        r *= scale
        p = 1.25 * r                                   # total Pauli probability of the depolarizing channel at error r
        if shape == "depol":
            e = depolarizing_error(4 * r / 3, 2)
        elif shape == "local":                         # parameter 5r/6 per qubit: the product has average error r
            e1 = depolarizing_error(5 * r / 6, 1)
            e = e1.tensor(e1)
        elif shape == "xy":                            # the Paulis with an X or Y letter, at the CZ
            ps = [x + y for x in "IXYZ" for y in "IXYZ" if (x in "XY" or y in "XY")]
            e = pauli_error([(s, p / len(ps)) for s in ps] + [("II", 1 - p)])
        elif shape == "none":
            continue
        elif shape == "ztype":
            e = pauli_error([("IZ", p / 3), ("ZI", p / 3), ("ZZ", p / 3), ("II", 1 - p)])
        nm.add_quantum_error(e, "cz", [a, b])
    for q in range(N):
        nm.add_quantum_error(depolarizing_error(2 * qprop[snap][q]["sx"] * scale, 1), ["sx", "x"], [q])
    return nm


def noisy(k, snap="before"):
    qc = QuantumCircuit(N)
    qc.h(PAY)
    for _ in range(k):
        qc.compose(BLOCK, inplace=True)
        for q in range(N):
            T1 = qprop[snap][q]["T1"]
            qc.append(thermal_relaxation_error(T1, min(qprop[snap][q]["T2"], 2 * T1), T_STEP).to_instruction(), [q])
    qc.save_density_matrix()
    return qc


def readings(rho):
    pr = np.real(np.diag(rho.data))
    P = np.zeros((2,) * N)
    for idx, v in enumerate(pr):
        P[tuple((idx >> q) & 1 for q in range(N))] += v
    P4 = marg(P, OTH)
    ge2 = sum(P4[i] for i in itertools.product((0, 1), repeat=4) if sum(i) >= 2)
    x = rho.expectation_value(SparsePauliOp("IIXII")).real
    y = rho.expectation_value(SparsePauliOp("IIYII")).real
    return ge2, [marg(P4, [i])[1] for i in range(4)], marg(P4, [0, 1])[1, 1], marg(P4, [2, 3])[1, 1], np.degrees(np.arctan2(y, x))


def measured(k):
    P, _ = corrected(pooled(k), OTH)
    ge2 = sum(P[i] for i in itertools.product((0, 1), repeat=4) if sum(i) >= 2)
    cx, cy = d["raw_counts"]["science"]["0"][str(k)]["X"][0], d["raw_counts"]["science"]["0"][str(k)]["Y"][0]
    return ge2, [marg(P, [i])[1] for i in range(4)], marg(P, [0, 1])[1, 1], marg(P, [2, 3])[1, 1], \
        np.degrees(np.arctan2(zc(cy, PAY), zc(cx, PAY)))


def run(k, nm, snap="before"):
    res = AerSimulator(method="density_matrix", noise_model=nm).run(noisy(k, snap)).result()
    return readings(DensityMatrix(res.data()["density_matrix"]))


print(f"\nPart 2. The rebuilt step: {dict(ops)}; a step taken as {T_STEP * 1e6:.2f} us. CZ errors (before): "
      + ", ".join(f"({CHAIN[a]},{CHAIN[b]}) {r * 100:.3f} %" for (a, b), r in cz_err["before"].items() if a < b))
print("  step | two or more of the other four: measured, model | excitation of sites 0, 1, 3, 4: measured / model"
      " | pair (0,1), pair (3,4): measured / model | payload phase (deg): measured, model, programmed")
NM = noise_model()
for k in DEPTHS:
    mg, mp, m01, m34, mph = measured(k)
    sg, sp, s01, s34, sph = run(k, NM)
    ideal = Statevector(logical(k))
    iph = np.degrees(np.arctan2(ideal.expectation_value(SparsePauliOp("IIYII")).real,
                                ideal.expectation_value(SparsePauliOp("IIXII")).real))
    _, totk = corrected(pooled(k), OTH)
    print(f"  {k}    | {mg * 100:5.2f}+-{np.sqrt(mg * (1 - mg) / totk) * 100:.2f} {sg * 100:5.2f} | " + " ".join(f"{a * 100:5.2f}/{b * 100:5.2f}" for a, b in zip(mp, sp))
          + f" | {m01 * 100:.2f}/{s01 * 100:.2f} {m34 * 100:.2f}/{s34 * 100:.2f} | {mph:5.1f} {sph:5.1f} {iph:5.1f}")

print("\nPart 3. Two or more of the other four (percent) at steps 1 and 8, measured "
      f"{measured(1)[0] * 100:.2f} and {measured(8)[0] * 100:.2f}, under other noise:")
for name, kw, snap in [("depolarizing on each CZ (Part 2)", {}, "before"), ("rates halved", {"scale": 0.5}, "before"),
                       ("rates doubled", {"scale": 2.0}, "before"),
                       ("two independent one-qubit channels per CZ", {"shape": "local"}, "before"),
                       ("only Paulis with an X or Y letter", {"shape": "xy"}, "before"),
                       ("only Z-type Paulis", {"shape": "ztype"}, "before"),
                       ("no CZ noise (sx noise and relaxation only)", {"shape": "none"}, "before"),
                       ("the 11:44 snapshot", {}, "day")]:
    nm = noise_model(snap, **kw)
    print(f"  {name:44s} {run(1, nm, snap)[0] * 100:5.2f} {run(8, nm, snap)[0] * 100:6.2f}")

for shape in ("depol", "local", "xy", "ztype"):
    from qiskit.quantum_info import average_gate_fidelity
    r0 = cz_err["before"][(0, 1)]
    e = noise_model("before", shape)._local_quantum_errors["cz"][(0, 1)]
    assert abs((1 - average_gate_fidelity(e)) / r0 - 1) < 1e-3, (shape, (1 - average_gate_fidelity(e)) / r0)


def block(zz=1.0):
    q = QuantumCircuit(N)
    for a, b in BONDS:
        q.rxx(TH, a, b); q.ryy(TH, a, b); q.rzz(TH * zz, a, b)
    return transpile(q, basis_gates=["cz", "sx", "rz", "x"], coupling_map=CouplingMap.from_line(N),
                     initial_layout=list(range(N)), optimization_level=1, seed_transpiler=20260711)


def phase_model(k, zz=1.0, zturn=0.0, common=0.0):
    """The phase of <X> + i<Y> on the start site in the Part 2 model, with the ZZ factor scaled, a Z turn on the
    start qubit after each step, or a Z turn on every qubit after each step."""
    B = block(zz)
    qc = QuantumCircuit(N)
    qc.h(PAY)
    for _ in range(k):
        qc.compose(B, inplace=True)
        if zturn:
            qc.rz(zturn, PAY)
        if common:
            for q in range(N):
                qc.rz(common, q)
        for q in range(N):
            T1 = qprop["before"][q]["T1"]
            qc.append(thermal_relaxation_error(T1, min(qprop["before"][q]["T2"], 2 * T1), T_STEP).to_instruction(), [q])
    qc.save_density_matrix()
    rho = DensityMatrix(AerSimulator(method="density_matrix", noise_model=NM).run(qc).result().data()["density_matrix"])
    return np.degrees(np.arctan2(rho.expectation_value(SparsePauliOp("IIYII")).real,
                                 rho.expectation_value(SparsePauliOp("IIXII")).real))


def phase(k, hop=1.0, zz=1.0):
    qc = QuantumCircuit(N)
    qc.h(PAY)
    for _ in range(k):
        for a, b in BONDS:
            qc.rxx(TH * hop, a, b); qc.ryy(TH * hop, a, b); qc.rzz(TH * zz, a, b)
    s = Statevector(qc)
    return np.degrees(np.arctan2(s.expectation_value(SparsePauliOp("IIYII")).real,
                                 s.expectation_value(SparsePauliOp("IIXII")).real))


print("\nPart 4. Phase of <X> + i<Y> on the start site (deg) at steps 1, 2, 4, 8:")
meas = [measured(k)[4] for k in (1, 2, 4, 8)]
print("  measured                              " + " ".join(f"{v:6.1f}" for v in meas))
for name, kw in [("programmed", {}), ("programmed, hopping halved", {"hop": 0.5}),
                 ("programmed, no ZZ", {"zz": 0.0})]:
    print(f"  {name:37s} " + " ".join(f"{phase(k, **kw):6.1f}" for k in (1, 2, 4, 8)))
base = [phase_model(k) for k in (1, 2, 4, 8)]
print(f"  {'model (Part 2)':37s} " + " ".join(f"{v:6.1f}" for v in base)
      + "   measured / model: " + " ".join(f"{m / b:.2f}" for m, b in zip(meas, base)))
for name, kw in [("model, ZZ factor at 0.6", {"zz": 0.6}), ("model, Z turn -0.08 per step on the start", {"zturn": -0.08}),
                 ("model, Z turn -0.075 per step on all", {"common": -0.075})]:
    print(f"  {name:37s} " + " ".join(f"{phase_model(k, **kw):6.1f}" for k in (1, 2, 4, 8)))
