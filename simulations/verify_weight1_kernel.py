"""
The weight-1 kernel of the chain against the sums T_c: dim(ker([H,·]|_{w=1})) = 2N
==================================================================================
Reads the operators of XY-weight 1 that commute with the Heisenberg chain from singular
values, N = 2 to 7, and compares them with the 2N sums of
docs/proofs/PROOF_WEIGHT1_DEGENERACY.md, Steps 2 to 4. That nothing else commutes on any
connected graph with equal bonds but the triangle is docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md.

V1: The kernel has dimension 2N, and each individual SWAP fixes each kernel vector
V2: The vectors that every SWAP fixes are 2N in number
V3: Orbit transitivity under nearest-neighbor SWAPs
V4: The T_c span the kernel, and for N = 2 to 6 the Liouvillian's stored eigenvectors
    at -2γ, which have no part at another weight

Output: simulations/results/verify_proof_weight1.txt
"""

import numpy as np
from pathlib import Path
import sys
import os

if sys.platform == "win32":
    os.environ.setdefault("PYTHONIOENCODING", "utf-8")
    sys.stdout.reconfigure(encoding="utf-8")

RESULTS_DIR = Path(__file__).parent / "results"
TOL = 1e-10

# ─────────────────────────────────────────────
# Pauli matrices and Hamiltonian (same as kommutator_kern_analysis.py)
# ─────────────────────────────────────────────

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULIS = [I2, X, Y, Z]
PAULI_LABELS = ['I', 'X', 'Y', 'Z']


def kron_chain(ops):
    result = ops[0]
    for op in ops[1:]:
        result = np.kron(result, op)
    return result


def heisenberg_chain(N, J=1.0):
    d = 2**N
    H = np.zeros((d, d), dtype=complex)
    for i in range(N - 1):
        for P in [X, Y, Z]:
            ops = [I2] * N
            ops[i] = P
            ops[i + 1] = P
            H += J * kron_chain(ops)
    return H


# ─────────────────────────────────────────────
# Weight-1 basis with label-based SWAP
# ─────────────────────────────────────────────

def enumerate_w1(N):
    """Enumerate all weight-1 Pauli strings. Returns list of labels."""
    basis = []
    for pos in range(N):
        for typ in ['X', 'Y']:
            for z_cfg in range(2**(N - 1)):
                chars = []
                z_idx = 0
                for q in range(N):
                    if q == pos:
                        chars.append(typ)
                    else:
                        bit = (z_cfg >> z_idx) & 1
                        chars.append('Z' if bit else 'I')
                        z_idx += 1
                basis.append(''.join(chars))
    return basis


def z_count(label):
    """Number of Z characters in a Pauli string label."""
    return label.count('Z')


def active_type(label):
    """Return 'X' or 'Y' for a weight-1 label."""
    for c in label:
        if c in ('X', 'Y'):
            return c
    return None


def apply_swap_label(label, s):
    """Apply SWAP_{s,s+1} to a Pauli string label (swap chars at positions s and s+1)."""
    chars = list(label)
    chars[s], chars[s + 1] = chars[s + 1], chars[s]
    return ''.join(chars)


def build_swap_permutation(w1_basis, label_to_idx, s):
    """Build permutation matrix for SWAP_{s,s+1} acting on w=1 basis."""
    n = len(w1_basis)
    P = np.zeros((n, n), dtype=complex)
    for i, label in enumerate(w1_basis):
        new_label = apply_swap_label(label, s)
        j = label_to_idx[new_label]
        P[j, i] = 1.0
    return P


# ─────────────────────────────────────────────
# Commutator kernel (reuse logic)
# ─────────────────────────────────────────────

def commutator_kernel(N):
    d = 2**N
    d2 = d * d
    H = heisenberg_chain(N)
    w1_labels = enumerate_w1(N)
    n_w1 = len(w1_labels)

    # Build w=1 basis matrices
    w1_matrices = []
    for label in w1_labels:
        ops = []
        for c in label:
            ops.append({'I': I2, 'X': X, 'Y': Y, 'Z': Z}[c])
        w1_matrices.append(kron_chain(ops))

    # Commutator matrix
    M = np.zeros((d2, n_w1), dtype=complex)
    for t in range(n_w1):
        comm = H @ w1_matrices[t] - w1_matrices[t] @ H
        M[:, t] = comm.ravel()

    U, S, Vh = np.linalg.svd(M, full_matrices=False)
    rank = np.sum(S > TOL)
    kernel_vectors = Vh[rank:]  # rows are kernel basis vectors in w=1 coords

    return kernel_vectors, w1_labels


# ─────────────────────────────────────────────
# Analytical T_c basis construction
# ─────────────────────────────────────────────

def build_tc_basis(N, w1_labels, label_to_idx):
    """Build the 2N analytical T_c^{(a)} vectors in w=1 basis coordinates."""
    n_w1 = len(w1_labels)
    tc_vectors = []

    for typ in ['X', 'Y']:
        for c in range(N):
            v = np.zeros(n_w1, dtype=complex)
            for i, label in enumerate(w1_labels):
                if active_type(label) == typ and z_count(label) == c:
                    v[i] = 1.0
            norm = np.linalg.norm(v)
            if norm > TOL:
                v /= norm
            tc_vectors.append(v)

    return np.array(tc_vectors)


# ─────────────────────────────────────────────
# Load eigenvector CSV
# ─────────────────────────────────────────────

def load_eigvec_csv(N, w1_labels, label_to_idx):
    path = RESULTS_DIR / f"eigvec_at_minus_gamma_N{N}.csv"
    if not path.exists():
        return None

    data = {}
    with open(path) as f:
        f.readline()
        for line in f:
            parts = line.strip().split('\t')
            idx = int(parts[0])
            label = parts[3]
            abs_c = float(parts[5])
            phase = float(parts[6])
            coeff = abs_c * np.exp(1j * phase)
            if idx not in data:
                data[idx] = {}
            data[idx][label] = coeff

    n_eig = len(data)
    n_w1 = len(w1_labels)
    eig_vecs = np.zeros((n_eig, n_w1), dtype=complex)
    elsewhere = 0.0  # the largest coefficient at a weight other than 1
    for ei, pauli_dict in data.items():
        for label, coeff in pauli_dict.items():
            if label in label_to_idx:
                eig_vecs[ei, label_to_idx[label]] = coeff
            else:
                elsewhere = max(elsewhere, abs(coeff))

    return eig_vecs, elsewhere


def rank_of(rows):
    return int(np.sum(np.linalg.svd(rows, compute_uv=False) > TOL))


# ─────────────────────────────────────────────
# Main verification
# ─────────────────────────────────────────────

output_lines = []
def log(msg=""):
    print(msg)
    output_lines.append(msg)


log("=" * 70)
log("THE WEIGHT-1 KERNEL OF THE CHAIN: dim(ker([H,·]|_{w=1})) = 2N")
log("=" * 70)
log()

overall_pass = True

for N in range(2, 8):
    log("=" * 70)
    log(f"N = {N}")
    log("=" * 70)

    # Setup
    kernel_vectors, w1_labels = commutator_kernel(N)
    n_w1 = len(w1_labels)
    n_ker = len(kernel_vectors)
    label_to_idx = {label: i for i, label in enumerate(w1_labels)}
    n_bonds = N - 1

    # Build SWAP permutation matrices
    swaps = []
    for s in range(n_bonds):
        P = build_swap_permutation(w1_labels, label_to_idx, s)
        swaps.append(P)

    # ─── V1: Each SWAP fixes each kernel vector ───
    log(f"\n  V1: Each SWAP_{'{i,i+1}'} fixes each kernel vector")
    log(f"    Kernel dim: {n_ker} (expected {2*N})")
    v1_pass = n_ker == 2 * N
    max_diff = 0.0
    for ki in range(n_ker):
        v = kernel_vectors[ki]
        for si in range(n_bonds):
            sv = swaps[si] @ v
            diff = np.linalg.norm(sv - v)
            max_diff = max(max_diff, diff)
            if diff > TOL:
                v1_pass = False
                log(f"    FAIL: kernel #{ki}, bond ({si},{si+1}): ||SWAP(v)-v|| = {diff:.2e}")

    status = "PASS" if v1_pass else "FAIL"
    if not v1_pass:
        overall_pass = False
    log(f"    {n_ker} vectors × {n_bonds} bonds = {n_ker * n_bonds} checks")
    log(f"    Max ||SWAP(v)-v||: {max_diff:.2e}")
    log(f"    V1: [{status}]")

    # ─── V2: The vectors that every SWAP fixes ───
    log(f"\n  V2: The vectors that every SWAP fixes")

    # Stack (I - SWAP_i) for all bonds → tall matrix, compute kernel
    stacked = np.zeros((n_bonds * n_w1, n_w1), dtype=complex)
    for si in range(n_bonds):
        stacked[si * n_w1:(si + 1) * n_w1, :] = np.eye(n_w1) - swaps[si]

    _, S_stacked, Vh_stacked = np.linalg.svd(stacked, full_matrices=False)
    rank_stacked = np.sum(S_stacked > TOL)
    dim_invariant = n_w1 - rank_stacked

    v2_pass = dim_invariant == 2 * N
    if not v2_pass:
        overall_pass = False

    status = "PASS" if v2_pass else "FAIL"
    log(f"    Stacked (I-SWAP) matrix: {n_bonds * n_w1} × {n_w1}")
    log(f"    Rank: {rank_stacked}, invariant subspace dim: {dim_invariant} (expected {2*N})")
    log(f"    V2: [{status}]")

    # ─── V3: Orbit transitivity ───
    log(f"\n  V3: Orbit transitivity under nearest-neighbor SWAPs")
    v3_pass = True

    for typ in ['X', 'Y']:
        for c in range(N):
            # Collect all w=1 strings with this type and z-count
            orbit_labels = [l for l in w1_labels if active_type(l) == typ and z_count(l) == c]
            orbit_size = len(orbit_labels)

            if orbit_size == 0:
                continue

            # BFS from first element
            visited = {orbit_labels[0]}
            queue = [orbit_labels[0]]
            while queue:
                current = queue.pop(0)
                for s in range(n_bonds):
                    neighbor = apply_swap_label(current, s)
                    if neighbor in visited:
                        continue
                    if neighbor in set(orbit_labels):
                        visited.add(neighbor)
                        queue.append(neighbor)

            reachable = len(visited)
            if reachable != orbit_size:
                v3_pass = False
                log(f"    FAIL: typ={typ}, c={c}: reachable {reachable}/{orbit_size}")

    if not v3_pass:
        overall_pass = False
    status = "PASS" if v3_pass else "FAIL"
    log(f"    All (type, Z-count) orbits transitive: [{status}]")

    # ─── V4: the T_c span the kernel and the eigenvector subspace ───
    log(f"\n  V4: Analytical T_c basis vs the kernel and the numerical eigenvectors")

    tc_basis = build_tc_basis(N, w1_labels, label_to_idx)
    ranks = [rank_of(tc_basis), rank_of(np.vstack([tc_basis, kernel_vectors.conj()]))]
    log(f"    rank(T_c) = {ranks[0]}, rank(T_c ∪ kernel) = {ranks[1]} (expected {2*N} each)")

    elsewhere = 0.0
    stored = load_eigvec_csv(N, w1_labels, label_to_idx)
    if stored is not None:
        eig_vecs, elsewhere = stored
        ranks += [rank_of(eig_vecs), rank_of(np.vstack([tc_basis, eig_vecs]))]
        log(f"    rank(eigvecs) = {ranks[2]}, rank(T_c ∪ eigvecs) = {ranks[3]} (expected {2*N} each)")
        log(f"    Largest eigenvector coefficient off weight 1: {elsewhere:.2e}")
    else:
        log(f"    No eigenvectors stored for N={N}")

    v4_pass = all(r == 2 * N for r in ranks) and elsewhere < TOL and (stored is not None or N == 7)
    if not v4_pass:
        overall_pass = False
    log(f"    V4: [{'PASS' if v4_pass else 'FAIL'}]")

    log()

# ─────────────────────────────────────────────
# Summary
# ─────────────────────────────────────────────

log("=" * 70)
log("OVERALL RESULT")
log("=" * 70)
log(f"  All verifications passed: {'✓ YES' if overall_pass else '✗ NO'}")
log()
if overall_pass:
    log("  V1 (SWAP fixpoint):      the kernel has dimension 2N, every SWAP fixes all of it")
    log("  V2 (SWAP invariants):    2N vectors are fixed by every SWAP")
    log("  V3 (orbit transitivity): all (type, Z-count) orbits transitive")
    log("  V4 (the T_c):            they span the kernel and the stored eigenvectors at -2γ")
else:
    log("  At least one check failed, see the lines marked FAIL.")

# Save
out_path = RESULTS_DIR / "verify_proof_weight1.txt"
with open(out_path, 'w', encoding='utf-8') as f:
    f.write('\n'.join(output_lines))
print(f"\n>>> Results saved to: {out_path}")
sys.exit(0 if overall_pass else 1)
