"""The Kingston receiver run (2026-04-24) read at its precision and against its own circuit.

Reads data/ibm_receiver_engineering_april2026/ (the hardware run, two Aer runs with
the Kingston T1/T2 model, the calibration of the day) and data/ibm_k_partnership_april2026/
(the Marrakesh run of the next day). The run's own stored values (MI, entropy, purity)
and the page's calibration line come from the files; of the derived numbers the page,
its registry entry and their copies state, all are printed here except the PeakMI
ratios 1.39 and 4.59, which come from experiments/gamma/RECEIVER_VS_GAMMA_SACRIFICE.md.

  1. The stored states reproduce the stored MI: in each file the states and the
     summary numbers belong together.
  2. Shot noise: parametric bootstrap from the stored states, 9 bases x 8192 shots,
     linear inversion and a projection to the nearest density matrix (the stored
     states are linear-inversion values: their letters times 8192, or 3 x 8192 for
     one-site letters, are integers). Gate: the ratio's 2.5th percentile is above 1.
     The same gate fed two copies of one state goes red.
  3. Like for like at t = 0.8: the noiseless 3-step Trotter circuit and the exact
     Heisenberg evolution. Gate: of five candidate circuits, the Aer state (Qiskit,
     transpiled, independent code) lies nearest in trace distance to the 3-step
     circuit in the pipeline's bond order, for both receivers.
  4. Letters the circuit cannot write. Every gate of the evolution commutes with the
     parity Z^5 and both prepared states have definite parity, so the end pair's eight
     parity-odd letters (IX IY XI YI XZ YZ ZX ZY) vanish, and dephasing, damping and
     depolarising between any two gates keep them zero. Exactly zero in the noiseless
     circuit, small in Aer, large on Kingston. Gates: the circuit written gate by gate
     with dephasing, damping or depolarising on every qubit after every RXX, RYY and
     RZZ keeps the length exactly zero, and damping turned into the H frame writes it
     (red); the hardware length exceeds every draw of a shot-noise null built from the
     hardware state with those letters removed (the state averaged with its Z0 Z4
     image). Read beside it: the two
     letters across the pair's excitation numbers that the noiseless circuit also
     keeps at zero (XX - YY, XY + YX), which noise between the XX and YY rotations of
     one bond can write; the readout offsets of the two end qubits from the
     calibration of the day and the length they write on a parity-even state; the ZZ
     letters; the MI and ratio of the averaged states in the frame the qubits were
     read in. Gate: in that reading the ordering stays, at 95%.
  5. The Marrakesh run (XX + YY, bonding:1..5): noiseless circuit MI against hardware
     MI and the length of the parity-odd letters. Gate: each length exceeds every draw
     of its shot-noise null.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "ibm_receiver_engineering_april2026"
HW = DATA / "receiver_engineering_hardware_20260424_154006.json"
AER = DATA / "receiver_engineering_simulate_20260424_152939.json"
AER_T2STAR = DATA / "receiver_engineering_simulate_20260424_153002.json"
MARRAKESH = ROOT / "data" / "ibm_k_partnership_april2026" / "k_partnership_marrakesh_20260425_140913.json"
CALIBRATION = DATA / "ibm_kingston_calibrations_2026-04-24T12_03_54Z.csv"
END_QUBITS = {"q0": "31", "q4": "35"}      # the run's path [31, 32, 33, 34, 35]

N, T_EVOL, N_STEPS, SHOTS = 5, 0.8, 3, 8192
I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1.0, -1.0]).astype(complex)
P = [I2, X, Y, Z]
LETTERS = "IXYZ"
ODD = [(0, 1), (0, 2), (1, 0), (2, 0), (1, 3), (2, 3), (3, 1), (3, 2)]
RNG = np.random.default_rng(20261212)


# ---- Qiskit convention: qubit q is bit q of the basis index (qubit 0 the rightmost factor).
def op(ops: dict) -> np.ndarray:
    m = np.array([[1.0]], dtype=complex)
    for q in reversed(range(N)):
        m = np.kron(m, ops.get(q, I2))
    return m


def bond_h(b: int, xx_only: bool) -> np.ndarray:
    h = op({b: X, b + 1: X}) + op({b: Y, b + 1: Y})
    return h if xx_only else h + op({b: Z, b + 1: Z})


def trotter(n_steps: int, order, xx_only: bool = False) -> np.ndarray:
    """RXX, RYY (and RZZ) at angle 2 dt on each bond, bonds in the given order, n_steps times."""
    dt = T_EVOL / n_steps
    u = np.eye(2 ** N, dtype=complex)
    for _ in range(n_steps):
        for b in order:
            u = expm(-1j * dt * bond_h(b, xx_only)) @ u
    return u


def exact(xx_only: bool = False) -> np.ndarray:
    return expm(-1j * T_EVOL * sum(bond_h(b, xx_only) for b in range(N - 1)))


def alt_z_bits() -> np.ndarray:
    v = np.zeros(2 ** N, dtype=complex)
    v[(1 << 1) | (1 << 3)] = 1.0          # X on qubits 1 and 3
    return v


def bonding(k: int) -> np.ndarray:
    """The pipeline's |psi_k>: site j at index 1 << (N-1-j), i.e. on qubit N-1-j."""
    v = np.zeros(2 ** N, dtype=complex)
    for j in range(N):
        v[1 << (N - 1 - j)] = np.sqrt(2 / (N + 1)) * np.sin(np.pi * k * (j + 1) / (N + 1))
    return v


def ends(psi: np.ndarray) -> np.ndarray:
    """Reduced state of qubits 0 and N-1, in Qiskit order (index = 2*q_{N-1} + q_0)."""
    t = psi.reshape(2, 2 ** (N - 2), 2)     # axes: q_{N-1}, the middle qubits, q_0
    r = np.einsum("amb,cmd->abcd", t, t.conj())   # trace over the middle qubits
    return r.reshape(4, 4)


def entropy(r: np.ndarray) -> float:
    ev = np.linalg.eigvalsh(r)
    ev = ev[ev > 1e-12]
    return float(-(ev * np.log2(ev)).sum())


def mi(r: np.ndarray) -> float:
    r4 = r.reshape(2, 2, 2, 2)
    return entropy(np.einsum("ijkj->ik", r4)) + entropy(np.einsum("ijil->jl", r4)) - entropy(r)


def letters(r: np.ndarray) -> np.ndarray:
    return np.array([[np.real(np.trace(r @ np.kron(P[a], P[b]))) for b in range(4)] for a in range(4)])


def from_letters(t: np.ndarray) -> np.ndarray:
    return sum(t[a, b] * np.kron(P[a], P[b]) for a in range(4) for b in range(4)) / 4


def odd_length(r: np.ndarray) -> float:
    t = letters(r)
    return float(np.sqrt(sum(t[a, b] ** 2 for a, b in ODD)))


def trace_distance(r: np.ndarray, s: np.ndarray) -> float:
    return 0.5 * float(np.abs(np.linalg.eigvalsh(r - s)).sum())


def nearest_density_matrix(r: np.ndarray) -> np.ndarray:
    """Smolin, Gambetta, Smith: the closest density matrix in the 2-norm."""
    r = (r + r.conj().T) / 2
    ev, v = np.linalg.eigh(r)
    ev, v = ev[::-1], v[:, ::-1]
    lam, acc, i = ev.copy(), 0.0, len(ev) - 1
    while i >= 0 and lam[i] + acc / (i + 1) < 0:
        acc += lam[i]
        lam[i] = 0.0
        i -= 1
    lam[: i + 1] += acc / (i + 1)
    return (v * lam) @ v.conj().T


def rotation(p: int) -> np.ndarray:
    if p == 1:
        return np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
    if p == 2:
        return np.array([[1, -1j], [1, 1j]], dtype=complex) / np.sqrt(2)
    return I2


SIGN_A, SIGN_B = np.array([1, 1, -1, -1]), np.array([1, -1, 1, -1])


def resample(r: np.ndarray) -> np.ndarray:
    """One tomography of r: 9 bases, SHOTS each, linear inversion, nearest density matrix."""
    t = np.zeros((4, 4))
    t[0, 0] = 1.0
    for a in (1, 2, 3):
        for b in (1, 2, 3):
            rot = np.kron(rotation(a), rotation(b))
            p = np.clip(np.real(np.diag(rot @ r @ rot.conj().T)), 0, None)
            f = RNG.multinomial(SHOTS, p / p.sum()) / SHOTS
            t[a, b] += f @ (SIGN_A * SIGN_B)
            t[a, 0] += f @ SIGN_A / 3
            t[0, b] += f @ SIGN_B / 3
    return nearest_density_matrix(from_letters(t))


def load(path: Path) -> dict:
    d = json.loads(path.read_text(encoding="utf-8"))
    return {n: (np.array(v["rho_2q_real"]) + 1j * np.array(v["rho_2q_imag"]), v) for n, v in d["receivers"].items()}


H1 = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)


def kraus(kind: str, p: float = 0.05, frame: np.ndarray | None = None) -> list:
    if kind == "dephasing":
        ks = [np.sqrt(1 - p) * I2, np.sqrt(p) * Z]
    elif kind == "damping":
        ks = [np.diag([1.0, np.sqrt(1 - p)]).astype(complex), np.sqrt(p) * np.array([[0, 1], [0, 0]], dtype=complex)]
    else:
        ks = [np.sqrt(1 - 3 * p / 4) * I2] + [np.sqrt(p / 4) * m for m in (X, Y, Z)]
    return ks if frame is None else [frame @ k @ frame.conj().T for k in ks]


def gate_by_gate(psi: np.ndarray, kind: str, frame: np.ndarray | None = None) -> np.ndarray:
    """The circuit as the pipeline writes it, RXX, RYY, RZZ one by one, a channel on every qubit after every gate."""
    dt = T_EVOL / N_STEPS
    rho = np.outer(psi, psi.conj())
    ks = kraus(kind, frame=frame)
    for _ in range(N_STEPS):
        for b in range(N - 1):
            for m in (X, Y, Z):
                u = expm(-1j * dt * op({b: m, b + 1: m}))
                rho = u @ rho @ u.conj().T
                for qb in range(N):
                    kk = [op({qb: k}) for k in ks]
                    rho = sum(k @ rho @ k.conj().T for k in kk)
    t = rho.reshape(2, 2 ** (N - 2), 2, 2, 2 ** (N - 2), 2)
    return np.einsum("ambcmd->abcd", t).reshape(4, 4)


def readout_length(r: np.ndarray, offsets: dict, scales: dict) -> float:
    """Parity-odd letters that readout alone writes on a parity-even state with the one-site Z letters of r.

    A measured sign is scale * true + offset on each qubit, so X and Y of a qubit pick up its offset,
    and XZ (YZ) picks up offset_q0 * (offset_q4 + scale_q4 * <Z_q4>), ZX (ZY) the mirror of it."""
    t = letters(r)
    z4, z0 = t[3, 0], t[0, 3]
    c0, c4, d0, d4 = offsets["q0"], offsets["q4"], scales["q0"], scales["q4"]
    one_site = 2 * c0 ** 2 + 2 * c4 ** 2
    two_site = 2 * (c4 * (c0 + d0 * z0)) ** 2 + 2 * (c0 * (c4 + d4 * z4)) ** 2
    return float(np.sqrt(one_site + two_site))


def parity_average(r: np.ndarray) -> np.ndarray:
    """Remove the parity-odd letters: the average of r and Z0 Z4 r Z0 Z4."""
    zz = np.kron(Z, Z)
    return (r + zz @ r @ zz) / 2


def main() -> None:
    hw, aer, aer2 = load(HW), load(AER), load(AER_T2STAR)
    names = ("alt-z-bits", "bonding:2")
    pipeline = list(range(N - 1))
    u3 = trotter(N_STEPS, pipeline)
    psi0 = {"alt-z-bits": alt_z_bits(), "bonding:2": bonding(2)}
    noiseless = {n: ends(u3 @ psi0[n]) for n in names}
    ex = {n: ends(exact() @ psi0[n]) for n in names}
    r_noiseless = mi(noiseless["bonding:2"]) / mi(noiseless["alt-z-bits"])

    print("1. Stored states against stored MI")
    for label, src in (("hardware", hw), ("Aer", aer), ("Aer T2*", aer2)):
        for n in names:
            r, v = src[n]
            res = abs(mi(r) - v["mi_end_to_end"])
            assert res < 1e-12, (label, n, res)      # two routes to one MI; rounding may differ
            print(f"   {label:9s} {n:11s} MI {mi(r):.4f}  purity {np.real(np.trace(r @ r)):.3f}"
                  f"  smallest eigenvalue {np.linalg.eigvalsh(r)[0]:+.4f}  |MI - stored| {res:.1e}")
    m_hw = {n: mi(hw[n][0]) for n in names}
    print(f"   hardware ratio {m_hw['bonding:2'] / m_hw['alt-z-bits']:.4f}")

    print("2. Shot noise (parametric bootstrap, 2000 draws, seed 20261212)")
    draws = {n: [resample(hw[n][0]) for _ in range(2000)] for n in names}
    mis = {n: np.array([mi(r) for r in draws[n]]) for n in names}
    ratio = mis["bonding:2"] / mis["alt-z-bits"]
    for n in names:
        lo, hi = np.percentile(mis[n], [16, 84])
        print(f"   {n:11s} MI median {np.median(mis[n]):.4f}, 68% [{lo:.4f}, {hi:.4f}]")
    q = np.percentile(ratio, [2.5, 16, 50, 84, 97.5])
    print(f"   ratio median {q[2]:.3f}, 68% [{q[1]:.3f}, {q[3]:.3f}], 95% [{q[0]:.3f}, {q[4]:.3f}]")
    assert q[0] > 1.0, "the ordering is not beyond shot noise"
    print(f"   draws at or below the noiseless circuit's ratio {r_noiseless:.4f}: {np.mean(ratio <= r_noiseless):.1%}")
    print(f"   bonding:2 draws below 0.2: {np.mean(mis['bonding:2'] < 0.2):.1%}")
    same = np.array([mi(resample(hw["alt-z-bits"][0])) for _ in range(500)]) / mis["alt-z-bits"][:500]
    c = np.percentile(same, 2.5)
    assert c < 1.0, "the ordering gate must go red on two copies of one state"
    print(f"   the same gate on two copies of the alt-z-bits state: 2.5th percentile {c:.3f} (red)")

    print("3. Like for like at t = 0.8")
    for n in names:
        print(f"   {n:11s} exact {mi(ex[n]):.6f}  noiseless circuit {mi(noiseless[n]):.6f}"
              f"  Aer {mi(aer[n][0]):.6f} (retention {mi(aer[n][0]) / mi(noiseless[n]):.1%})"
              f"  Aer T2* {mi(aer2[n][0]):.6f}  Kingston {m_hw[n]:.6f}"
              f" ({m_hw[n] / mi(noiseless[n]):.1%} of the noiseless circuit)")
    for label, d in (("exact evolution", ex), ("noiseless circuit", noiseless),
                     ("Aer", {n: aer[n][0] for n in names}), ("Aer T2*", {n: aer2[n][0] for n in names})):
        print(f"   ratio, {label:17s} {mi(d['bonding:2']) / mi(d['alt-z-bits']):.4f}")
    print(f"   operator norm of U_Trotter - U at t = 0.8: {np.linalg.norm(u3 - exact(), 2):.4f}")
    candidates = {
        "3 steps, pipeline order": u3,
        "3 steps, reversed order": trotter(N_STEPS, pipeline[::-1]),
        "2 steps, pipeline order": trotter(2, pipeline),
        "4 steps, pipeline order": trotter(4, pipeline),
        "exact evolution": exact(),
    }
    for n in names:
        dist = {k: trace_distance(ends(u @ psi0[n]), aer[n][0]) for k, u in candidates.items()}
        best = min(dist, key=dist.get)
        print(f"   {n:11s} trace distance to the Aer state: "
              + ", ".join(f"{k} {v:.3f}" for k, v in dist.items()))
        assert best == "3 steps, pipeline order", (n, best)

    print("4. Letters the circuit cannot write (the end pair's parity-odd letters)")
    for n in names:
        # Exact: every gate keeps the parity blocks of the state vector, whose
        # off-block entries stay exact zeros through every product.
        assert odd_length(noiseless[n]) == 0.0, n
        t, t0 = letters(hw[n][0]), letters(noiseless[n])
        print(f"   {n:11s} length: noiseless {odd_length(noiseless[n]):.1e}  Aer {odd_length(aer[n][0]):.4f}"
              f"  Aer T2* {odd_length(aer2[n][0]):.4f}  Kingston {odd_length(hw[n][0]):.3f}")
        print("      Kingston letters:", "  ".join(f"{LETTERS[a]}{LETTERS[b]} {t[a, b]:+.3f}" for a, b in ODD))
        assert t0[1, 1] - t0[2, 2] == 0.0 and t0[1, 2] + t0[2, 1] == 0.0, n
        print(f"      across the excitation numbers (noiseless {t0[1, 1] - t0[2, 2]:+.1f}, {t0[1, 2] + t0[2, 1]:+.1f}):"
              f" Kingston XX - YY {t[1, 1] - t[2, 2]:+.3f}, XY + YX {t[1, 2] + t[2, 1]:+.3f}")
        null = np.array([odd_length(resample(parity_average(hw[n][0]))) for _ in range(1000)])
        print(f"      shot-noise null (odd letters removed, 1000 draws): median {np.median(null):.4f},"
              f" 99% {np.percentile(null, 99):.4f}, max {null.max():.4f}")
        assert odd_length(hw[n][0]) > null.max(), n
    for n in names:
        lengths = {kind: odd_length(gate_by_gate(psi0[n], kind)) for kind in ("dephasing", "damping", "depolarising")}
        for kind, v in lengths.items():
            assert v == 0.0, (n, kind, v)   # exact: every gate and channel keeps the parity blocks
        red = odd_length(gate_by_gate(psi0[n], "damping", frame=H1))
        assert red > 0.1, (n, red)
        print(f"   {n:11s} p = 0.05 after every RXX, RYY and RZZ on every qubit: dephasing, damping, depolarising"
              f" leave the length at {max(lengths.values())!r}; damping in the H frame writes {red:.3f} (red)")
        td = letters(gate_by_gate(psi0[n], "dephasing"))
        print(f"      the same dephasing writes the letters across the excitation numbers:"
              f" XX - YY {td[1, 1] - td[2, 2]:+.4f}, XY + YX {td[1, 2] + td[2, 1]:+.4f}")
    rows = {r["Qubit"]: r for r in csv.DictReader(CALIBRATION.open(encoding="utf-8"))}
    offsets, scales = {}, {}
    for tag, phys in END_QUBITS.items():
        p01, p10 = float(rows[phys]["Prob meas0 prep1"]), float(rows[phys]["Prob meas1 prep0"])
        offsets[tag], scales[tag] = p01 - p10, 1 - p01 - p10
        print(f"   readout offset of {tag} (physical {phys}), p(0|1) - p(1|0): {offsets[tag]:+.4f},"
              f" the same in every basis and in both circuits")
    for n in names:
        print(f"   {n:11s} parity-odd length readout writes on a parity-even state: {readout_length(hw[n][0], offsets, scales):.4f}")
    print(f"   X letter of q0: alt-z-bits {letters(hw['alt-z-bits'][0])[0, 1]:+.3f},"
          f" bonding:2 {letters(hw['bonding:2'][0])[0, 1]:+.3f}")
    for n in names:
        print(f"   {n:11s} ZZ letter: noiseless {letters(noiseless[n])[3, 3]:+.3f}, Aer {letters(aer[n][0])[3, 3]:+.3f},"
              f" Kingston {letters(hw[n][0])[3, 3]:+.3f}; MI averaged {mi(parity_average(hw[n][0])):.4f} against {m_hw[n]:.4f}")
    m_p = {n: mi(parity_average(hw[n][0])) for n in names}
    print(f"   odd letters removed, lab frame: MI alt-z-bits {m_p['alt-z-bits']:.4f},"
          f" bonding:2 {m_p['bonding:2']:.4f}, ratio {m_p['bonding:2'] / m_p['alt-z-bits']:.4f}")
    p_ratio = (np.array([mi(parity_average(b)) for b in draws["bonding:2"]])
               / np.array([mi(parity_average(a)) for a in draws["alt-z-bits"]]))
    qp = np.percentile(p_ratio, [2.5, 16, 50, 84, 97.5])
    print(f"   its bootstrap (the draws of section 2, averaged): median {qp[2]:.3f},"
          f" 68% [{qp[1]:.3f}, {qp[3]:.3f}], 95% [{qp[0]:.3f}, {qp[4]:.3f}]")
    assert qp[0] > 1.0, "the ordering does not survive removing the odd letters"

    print("5. Marrakesh, 2026-04-25 (XX+YY, 3 steps, t = 0.8)")
    mk = load(MARRAKESH)
    u_xx = trotter(N_STEPS, pipeline, xx_only=True)
    for k in range(1, N + 1):
        r_hw = mk[f"bonding:{k}"][0]
        r_0 = ends(u_xx @ bonding(k))
        null = np.array([odd_length(resample(parity_average(r_hw))) for _ in range(300)])
        assert odd_length(r_hw) > null.max(), k
        print(f"   bonding:{k}  noiseless circuit MI {mi(r_0):.4f}  Marrakesh MI {mi(r_hw):.4f}"
              f"  parity-odd length {odd_length(r_hw):.3f} (shot-noise null, 300 draws: 99% {np.percentile(null, 99):.3f},"
              f" max {null.max():.3f})")


if __name__ == "__main__":
    main()
