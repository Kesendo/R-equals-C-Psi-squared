"""The free counts of concentrator reloaded's arm 0 read as the coherence of one excitation, against the programmed
circuit: does the compiled step keep the state on the vacuum and one excitation?

Data: data/ibm_concentrator_reloaded_july2026/reloaded_hardware_20260711_221840.json (ibm_kingston, 2026-07-11,
chain [109, 108, 107, 106, 105], job d99a970tcv6s73dn2atg; experiments/hardware/IBM_CONCENTRATOR_RELOADED.md). Arm 0
has no injected sink: |+> on position 2, |0> elsewhere, per Trotter step rxx, ryy, rzz(0.1) on the bonds (0,1),
(1,2), (2,3), (3,4) in turn, i.e. exp(-i 0.05 (XX + YY + ZZ)) per bond; depths 1, 2, 3, 4, 6, 8; position 2 read in X
and in Y with measure_all, so every other qubit is read in Z. Readout corrected per qubit from the CAL0 and CAL1
circuits of the same job. The programmed run is the same circuit in the span of the vacuum and one excitation,
where the excitation of the four other sites can reach at most the start's 1/2.

Page: experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md

  python simulations/verification/reloaded_one_excitation_room.py
"""
import json
from pathlib import Path
import numpy as np
from one_excitation_coherence import bond_gate

ROOT = Path(__file__).resolve().parents[2]
d = json.loads((ROOT / "data/ibm_concentrator_reloaded_july2026/reloaded_hardware_20260711_221840.json").read_text(encoding="utf-8"))
n, pay = 5, 2
cal0, cal1 = d["raw_counts"]["cal"]["CAL0"], d["raw_counts"]["cal"]["CAL1"]


def bit(s, q):
    return int(s[::-1][q])          # Qiskit bit order: qubit q is the q-th character from the right


def p1(counts, q):
    return sum(c for s, c in counts.items() if bit(s, q)) / sum(counts.values())


e01 = [p1(cal0, q) for q in range(n)]
e10 = [1 - p1(cal1, q) for q in range(n)]


def z(counts, q):
    return ((1 - 2 * p1(counts, q)) - (e10[q] - e01[q])) / (1 - e01[q] - e10[q])


U = np.eye(n + 1, dtype=complex)
for b in range(n - 1):
    U = bond_gate(n, b, b + 1, 0.05, 1.0) @ U
psi = np.zeros(n + 1, complex); psi[0] = psi[pay + 1] = 1 / np.sqrt(2)
rho = np.outer(psi, psi.conj())
ideal = {}
for k in range(1, 9):
    rho = U @ rho @ U.conj().T
    ideal[k] = (rho[pay + 1, 0], [rho[j + 1, j + 1].real for j in range(n)])

others = [q for q in range(n) if q != pay]


def two_or_more_readout_only(pi):
    """P(two or more of the other four read 1) for the programmed state, which holds at most one excitation among them,
    under the measured per-qubit readout errors alone."""
    from itertools import product
    cases = [(None, 1 - sum(pi[q] for q in others))] + [(q, pi[q]) for q in others]
    tot = 0.0
    for exc, w in cases:
        for bits in product((0, 1), repeat=len(others)):
            pr = w
            for q, b in zip(others, bits):
                p_one = (1 - e10[q]) if q == exc else e01[q]
                pr *= p_one if b else 1 - p_one
            if sum(bits) >= 2:
                tot += pr
    return tot
print("depth | arg c: device, programmed (deg) | |c|: device, programmed | excitation of the other four: device, programmed"
      " | shots with two or more of them read 1: device (raw), programmed with readout errors")
for k in (1, 2, 3, 4, 6, 8):
    cx = d["raw_counts"]["science"]["0"][str(k)]["X"][0]
    cy = d["raw_counts"]["science"]["0"][str(k)]["Y"][0]
    c = (z(cx, pay) + 1j * z(cy, pay)) / 2
    pops = sum((1 - 0.5 * (z(cx, q) + z(cy, q))) / 2 for q in others)
    ci, pi = ideal[k]
    both = {**cx}
    for s_, c_ in cy.items():
        both[s_] = both.get(s_, 0) + c_
    raw2 = sum(c_ for s_, c_ in both.items() if sum(bit(s_, q) for q in others) >= 2) / sum(both.values())
    print(f"  {k}   | {np.degrees(np.angle(c)):6.1f} {np.degrees(np.angle(ci)):6.1f} | {abs(c):.3f} {abs(ci):.3f} | "
          f"{pops:.3f} {sum(pi[q] for q in others):.3f} | {raw2:.4f} {two_or_more_readout_only(pi):.4f}")
