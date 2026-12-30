#!/usr/bin/env python3
"""
CROSS-TERM ANISOTROPY SCAN

Does the cross-term formula R(N) = sqrt((N-2)/(N*4^(N-1))) hold beyond
Heisenberg XXX? Test:
  - XXZ with anisotropy Delta in [0, 2] (Delta=0: XY, Delta=1: XXX)
  - Pure Ising (ZZ only)
  - Pure XY (XX+YY only)
  - Words of two different letters (DM = XY - YX, XY, XZ, YZ)

Analytical prediction (docs/proofs/PROOF_CROSS_TERM_FORMULA.md): the bond-sum
rule w_XY(a)+w_XY(b)=2 holds for every word with both letters in {X, Y} or both
Z, XY and the DM term included. It breaks for one Z beside an X or Y, where
N-2 becomes N-1 (docs/proofs/PROOF_CROSS_TERM_CROSSING.md).

Output: simulations/results/cross_term_anisotropy/
"""

import numpy as np
import json
import os
import sys
from datetime import datetime

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT_DIR = os.path.join(REPO, "simulations", "results", "cross_term_anisotropy")
LOG_PATH = os.path.join(OUT_DIR, "cross_term_anisotropy.txt")
JSON_PATH = os.path.join(OUT_DIR, "cross_term_anisotropy.json")
os.makedirs(OUT_DIR, exist_ok=True)

_log = open(LOG_PATH, "w", encoding="utf-8", buffering=1)

def log(msg=""):
    print(msg, flush=True)
    _log.write(msg + "\n")


# ============================================================
# PAULI HELPERS
# ============================================================
I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)

def site_op(op, k, N):
    ops = [I2] * N
    ops[k] = op
    result = ops[0]
    for o in ops[1:]:
        result = np.kron(result, o)
    return result

def chain_bonds(N):
    return [(i, i + 1) for i in range(N - 1)]


# ============================================================
# GENERAL HAMILTONIAN BUILDER
# ============================================================
def build_hamiltonian_general(N, bonds, terms):
    """
    Build H from a list of (coefficient, op_i, op_j) per bond.
    terms: list of (coeff, pauli_i, pauli_j) tuples.
    Example: Heisenberg = [(1, SX, SX), (1, SY, SY), (1, SZ, SZ)]
    """
    d = 2 ** N
    H = np.zeros((d, d), dtype=complex)
    for i, j in bonds:
        for coeff, Pi, Pj in terms:
            H += coeff * site_op(Pi, i, N) @ site_op(Pj, j, N)
    return H


def build_LH(H):
    d = H.shape[0]
    Id = np.eye(d, dtype=complex)
    return -1j * (np.kron(H, Id) - np.kron(Id, H.T))


def build_LD(N, gamma):
    d = 2 ** N
    Id = np.eye(d, dtype=complex)
    L_D = np.zeros((d * d, d * d), dtype=complex)
    for k in range(N):
        Lk = site_op(SZ, k, N)
        LkdLk = Lk.conj().T @ Lk
        L_D += gamma * (np.kron(Lk, Lk.conj())
                        - 0.5 * (np.kron(LkdLk, Id)
                                 + np.kron(Id, LkdLk.T)))
    return L_D


def compute_rel_ortho(L_H, L_D, N, gamma):
    d2 = L_H.shape[0]
    Sg = N * gamma
    L_Dc = L_D + Sg * np.eye(d2, dtype=complex)
    anticomm = L_H @ L_Dc + L_Dc @ L_H
    norm_cross = np.linalg.norm(anticomm)
    norm_LH = np.linalg.norm(L_H)
    norm_LDc = np.linalg.norm(L_Dc)
    denom = norm_LH * norm_LDc
    return norm_cross / denom if denom > 0 else 0.0


def formula_B(N):
    if N < 2:
        return 0.0
    return np.sqrt((N - 2) / (N * 4.0 ** (N - 1)))


def formula_crossing(N):
    """F49c: one Z beside an X or Y."""
    return np.sqrt((N - 1) / (N * 4.0 ** (N - 1)))


# ============================================================
# COUPLING TYPES
# ============================================================
def heisenberg_terms(J=1.0):
    return [(J, SX, SX), (J, SY, SY), (J, SZ, SZ)]

def xxz_terms(J=1.0, delta=0.5):
    return [(J, SX, SX), (J, SY, SY), (J * delta, SZ, SZ)]

def xy_terms(J=1.0):
    return [(J, SX, SX), (J, SY, SY)]

def ising_terms(J=1.0):
    return [(J, SZ, SZ)]

def dm_terms(J=1.0):
    """Dzyaloshinskii-Moriya: X_i*Y_j - Y_i*X_j (cross-Pauli)."""
    return [(J, SX, SY), (-J, SY, SX)]

def xx_only(J=1.0):
    return [(J, SX, SX)]

def yy_only(J=1.0):
    return [(J, SY, SY)]


# ============================================================
# MAIN
# ============================================================
GAMMA = 0.05
N_VALUES = [3, 4]
ROUNDING = 1e-14            # the largest deviation measured is 2.2e-16, on values near 0.1

log("=" * 90)
log("CROSS-TERM ANISOTROPY SCAN")
log(f"Date: {datetime.now()}")
log(f"gamma = {GAMMA}")
log("=" * 90)

# ============================================================
# PART 1: Diagonal couplings (should all match formula)
# ============================================================
log()
log("=" * 90)
log("PART 1: DIAGONAL COUPLINGS (J_X*XX + J_Y*YY + J_Z*ZZ)")
log("Prediction: all match R(N) = sqrt((N-2)/(N*4^(N-1)))")
log("=" * 90)

diagonal_models = [
    ("Heisenberg (1,1,1)", heisenberg_terms()),
    ("XXZ Delta=0.5", xxz_terms(delta=0.5)),
    ("XXZ Delta=0.25", xxz_terms(delta=0.25)),
    ("XXZ Delta=1.5", xxz_terms(delta=1.5)),
    ("XXZ Delta=2.0", xxz_terms(delta=2.0)),
    ("XY model (1,1,0)", xy_terms()),
    ("Ising, ZZ only (0,0,1)", ising_terms()),
    ("XX only (1,0,0)", xx_only()),
    ("YY only (0,1,0)", yy_only()),
]

results = []

for N in N_VALUES:
    bonds = chain_bonds(N)
    L_D = build_LD(N, GAMMA)
    predicted = formula_B(N)

    log(f"\n  N = {N}, predicted R = {predicted:.10f}")
    log(f"  {'Model':>25}  {'Measured':>14}  {'Deviation':>12}  {'Match':>6}")
    log(f"  {'-' * 65}")

    for name, terms in diagonal_models:
        H = build_hamiltonian_general(N, bonds, terms)
        L_H = build_LH(H)
        # Skip if H = 0
        if np.linalg.norm(L_H) < 1e-15:
            log(f"  {name:>25}  {'(L_H = 0)':>14}  {'---':>12}  {'SKIP':>6}")
            continue
        rel = compute_rel_ortho(L_H, L_D, N, GAMMA)
        dev = abs(rel - predicted)
        match = "YES" if dev < ROUNDING else "NO"
        log(f"  {name:>25}  {rel:>14.10f}  {dev:>12.2e}  {match:>6}")
        results.append({"N": N, "model": name, "type": "diagonal",
                         "rel_ortho": float(rel), "predicted": float(predicted),
                         "deviation": float(dev), "match": bool(dev < ROUNDING)})

# ============================================================
# PART 2: Words of two different letters
# ============================================================
log()
log("=" * 90)
log("PART 2: WORDS OF TWO DIFFERENT LETTERS")
log("Prediction: XY and DM match as in PART 1; XZ and YZ follow sqrt((N-1)/(N*4^(N-1)))")
log("=" * 90)

cross_models = [
    ("DM (XY - YX)", dm_terms(), formula_B),
    ("XY only", [(1, SX, SY)], formula_B),
    ("XZ only", [(1, SX, SZ)], formula_crossing),
    ("YZ only", [(1, SY, SZ)], formula_crossing),
]

for N in N_VALUES:
    bonds = chain_bonds(N)
    L_D = build_LD(N, GAMMA)

    log(f"\n  N = {N}")
    log(f"  {'Model':>25}  {'Measured':>14}  {'Predicted':>14}  {'Deviation':>12}  {'Match':>6}")
    log(f"  {'-' * 81}")

    for name, terms, formula in cross_models:
        predicted = formula(N)
        H = build_hamiltonian_general(N, bonds, terms)
        L_H = build_LH(H)
        if np.linalg.norm(L_H) < 1e-15:
            log(f"  {name:>25}  {'(L_H = 0)':>14}  {'---':>12}  {'SKIP':>6}")
            continue
        rel = compute_rel_ortho(L_H, L_D, N, GAMMA)
        dev = abs(rel - predicted)
        match = "YES" if dev < ROUNDING else "NO"
        log(f"  {name:>25}  {rel:>14.10f}  {predicted:>14.10f}  {dev:>12.2e}  {match:>6}")
        results.append({"N": N, "model": name, "type": "two letters",
                         "rel_ortho": float(rel), "predicted": float(predicted),
                         "deviation": float(dev), "match": bool(dev < ROUNDING)})

# ============================================================
# PART 3: XXZ Delta sweep (continuous)
# ============================================================
log()
log("=" * 90)
log("PART 3: XXZ DELTA SWEEP (N=3)")
log("Prediction: the PART 1 value at every Delta")
log("=" * 90)

deltas = [0.0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 5.0, 10.0]
N = 3
bonds = chain_bonds(N)
L_D = build_LD(N, GAMMA)
predicted = formula_B(N)

log(f"\n  N = {N}, predicted R = {predicted:.10f}")
log(f"  {'Delta':>10}  {'Measured':>14}  {'Deviation':>12}  {'Match':>6}")
log(f"  {'-' * 50}")

delta_sweep = []
for delta in deltas:
    terms = xxz_terms(delta=delta)
    H = build_hamiltonian_general(N, bonds, terms)
    L_H = build_LH(H)
    rel = compute_rel_ortho(L_H, L_D, N, GAMMA)
    dev = abs(rel - predicted)
    match = "YES" if dev < ROUNDING else "NO"
    log(f"  {delta:>10.2f}  {rel:>14.10f}  {dev:>12.2e}  {match:>6}")
    delta_sweep.append({"delta": delta, "rel_ortho": float(rel),
                         "deviation": float(dev), "match": bool(dev < ROUNDING)})

# ============================================================
# VERDICT
# ============================================================
log()
log("=" * 90)
log("VERDICT")
log("=" * 90)

diag_all_match = all(r["match"] for r in results if r["type"] == "diagonal")
two_letters_all_match = all(r["match"] for r in results if r["type"] == "two letters")
sweep_all_match = all(r["match"] for r in delta_sweep)

log(f"\n  Diagonal couplings (XX, YY, ZZ), the {len(diagonal_models)} sets of coefficients of PART 1:")
log(f"    All match formula: {'YES' if diag_all_match else 'NO'}")

log(f"\n  Words of two different letters (DM and XY; XZ and YZ), each against its own formula:")
log(f"    All match: {'YES' if two_letters_all_match else 'NO'}")

log(f"\n  XXZ Delta sweep, {len(delta_sweep)} values from {min(deltas):g} to {max(deltas):g}:")
log(f"    All match: {'YES' if sweep_all_match else 'NO'}")

if diag_all_match and two_letters_all_match and sweep_all_match:
    log(f"\n  RESULT: R(N) = sqrt((N-2)/(N*4^(N-1))) holds for every model here whose")
    log(f"  words have both letters in {{X, Y}} or both Z: XXZ, XY model, Ising, pure")
    log(f"  single-axis, XY and the DM term. One Z beside an X or Y gives")
    log(f"  sqrt((N-1)/(N*4^(N-1))) instead.")

# ============================================================
# SAVE
# ============================================================
output = {
    "metadata": {"date": str(datetime.now()), "gamma": GAMMA},
    "results": results,
    "delta_sweep": delta_sweep,
    "diagonal_all_match": bool(diag_all_match),
    "two_letters_all_match": bool(two_letters_all_match),
    "delta_sweep_all_match": bool(sweep_all_match),
}
with open(JSON_PATH, "w", encoding="utf-8") as jf:
    json.dump(output, jf, indent=2)
log(f"\nSaved: {os.path.relpath(JSON_PATH, REPO)}")

log()
log("=" * 90)
log("DONE")
log("=" * 90)
_log.close()
sys.exit(0 if diag_all_match and two_letters_all_match and sweep_all_match else 1)
